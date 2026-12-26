"""splicecraft_ledger — tamper-evident provenance ledger (layer L1).

An append-only, hash-chained record of what changed, when, and who asked.
See ``[INV-250]``.

WHAT THIS IS
------------
Each entry carries the SHA-256 of the entry before it, so altering or removing
any past entry invalidates every hash after it. `verify_chain` recomputes the
whole chain and reports the first entry that does not check out. That is a
*tamper-evidence* property: it makes silent edits detectable.

WHAT THIS IS NOT, AND THE DISTINCTION MATTERS
---------------------------------------------
**This does not prove time.** Every `ts` here is this machine's own clock, which
the machine's owner can set to anything. A hash chain proves ORDER and
INTEGRITY — that entry N came before N+1 and that neither has been altered
since — and proves nothing whatever about the wall-clock moment either one
happened. Making a timestamp mean something to a third party requires an
external anchor (an RFC 3161 timestamp authority, or committing the chain head
into a public ledger), which this module deliberately does not do.

So: no function here returns anything like "verified", "certified", "proven" or
"valid". `verify_chain` answers "the chain is intact over N entries" or "it
breaks at entry K", and stops there. Interpreting that is the reader's job; the
wording is kept plain so nothing the software emits can be quoted back as a
stronger claim than it measured. A test holds a deny-list of overclaiming words
and checks the outputs against it.

WHY ITS OWN WRITER
------------------
`_safe_save_json` is the right engine for every other data file and the wrong
one here: it rewrites a whole file atomically through a temp + `os.replace`.
A ledger must only ever be APPENDED to — rewriting it is precisely the
operation the format exists to make detectable — so entries go out through
`O_APPEND` + `fsync` as single JSON lines (JSONL). One line per entry means a
torn final write costs the last entry and nothing before it, and `verify_chain`
reports that as a malformed tail rather than a broken chain.

Appending is INTERNAL on purpose. There is no agent endpoint that writes an
arbitrary entry: an actor that can author its own ledger entries can author its
own alibi, which would leave the record worth less than no record at all.
Agents read and verify; the write happens in the paths that actually mutate.
"""
from __future__ import annotations

import hashlib
import json
import os
import threading
from pathlib import Path

import splicecraft_state as _state
from splicecraft_logging import _log
from splicecraft_persistence import _refuse_unauthorized_write
from splicecraft_util import _now

# A 64-char run of zeros, i.e. "there is no previous entry". Using a sentinel
# the same SHAPE as a real hash keeps the canonical form uniform, so the
# genesis entry hashes by the identical code path as every other one.
GENESIS_PREV = "0" * 64

LEDGER_DIRNAME = "provenance"
LEDGER_FILENAME = "ledger.jsonl"

# The fields that are hashed, in the order they are serialised. Adding a field
# to an entry WITHOUT adding it here would leave it unprotected — present in
# the file, absent from the hash, editable without detection — so the hashed
# tuple is asserted against the written keys by a test.
_HASHED_FIELDS = ("seq", "ts", "actor", "op", "target", "target_id",
                  "content_hash", "meta", "prev")

_ACTORS = ("human", "agent", "system")

# A single entry is capped so one malformed `meta` cannot make the file
# unreadable line-by-line. 64 KiB is far above any real entry.
MAX_ENTRY_BYTES = 64 * 1024

# Reading the whole ledger to find its last entry makes `append` O(n) and the
# ledger O(n²) to build — and `append` runs on every agent write, so the cost
# lands on exactly the workload that grows the file. The head is read from the
# last chunk instead; a full scan is the fallback when that window holds no
# well-formed line.
_HEAD_SCAN_BYTES = 64 * 1024

# Serialises read-head-then-append WITHIN this process. The agent API server is
# a `ThreadingMixIn`, so two concurrent writes could otherwise read the same
# head, compute the same `seq` and `prev`, and both append — a forked chain
# produced by ordinary use, which `verify_chain` would then report as
# corruption. Cross-process safety is already covered: the data-dir lock stops
# a second SpliceCraft from attaching to the same directory at all.
_APPEND_LOCK = threading.Lock()


def ledger_path() -> Path:
    """`<data dir>/provenance/ledger.jsonl`.

    Resolved from `_state._PROVENANCE_DIR` when it is set, so the ledger lives
    where the user-data registry says it does — that constant is what puts the
    directory in `_USER_DATA_DIR_ATTRS`, i.e. what makes Master Delete wipe it
    along with everything else. Deriving the path independently here would let
    the two drift and leave a "clean slate" with a file still in it."""
    base = getattr(_state, "_PROVENANCE_DIR", None)
    if base is None:
        base = Path(_state._DATA_DIR) / LEDGER_DIRNAME
    return Path(base) / LEDGER_FILENAME


def canonical_bytes(entry: dict) -> bytes:
    """The exact bytes an entry's hash is taken over.

    This is part of the on-disk contract: a third party re-verifying the chain
    must reproduce these bytes exactly, so the rules are fixed and documented
    rather than left to whatever `json.dumps` defaults happen to be.

      * only `_HASHED_FIELDS`, in that order (an unknown field cannot silently
        enter the hash, and `hash` itself is never part of its own input);
      * `sort_keys=True` — applies to nested `meta`, whose key order must not
        change the hash;
      * `separators=(",", ":")` — no incidental whitespace;
      * `ensure_ascii=False` + UTF-8 — a plasmid name with a non-ASCII
        character hashes as the text it is, not as an escape sequence.
    """
    ordered = {k: entry.get(k) for k in _HASHED_FIELDS}
    text = json.dumps(ordered, sort_keys=True, separators=(",", ":"),
                      ensure_ascii=False)
    return text.encode("utf-8")


def entry_hash(entry: dict) -> str:
    return hashlib.sha256(canonical_bytes(entry)).hexdigest()


def content_hash(text: "str | bytes | None") -> "str | None":
    """SHA-256 of a record's own content, or None when there is none.

    Deliberately the same construction the blob store already uses for
    `gb_ref`, so a ledger entry about a saved plasmid carries the SAME hash
    the blob is filed under and the two can be matched without a lookup table.
    """
    if text is None:
        return None
    raw = text.encode("utf-8") if isinstance(text, str) else bytes(text)
    return hashlib.sha256(raw).hexdigest()


def _read_lines() -> "list[str]":
    path = ledger_path()
    try:
        with open(path, "r", encoding="utf-8") as fh:
            return fh.read().splitlines()
    except FileNotFoundError:
        return []
    except OSError:
        _log.exception("ledger: read failed for %s", path)
        raise


def read_entries(limit: "int | None" = None) -> "list[dict]":
    """Parsed entries, oldest first. A malformed line is returned as
    ``{"_malformed": <raw text>, "seq": None}`` rather than dropped: a line
    this module cannot parse is exactly what a reader needs to SEE, and
    silently skipping it would hide the damage the format exists to reveal."""
    out: list[dict] = []
    for raw in _read_lines():
        if not raw.strip():
            continue
        try:
            obj = json.loads(raw)
        except ValueError:
            out.append({"_malformed": raw[:400], "seq": None})
            continue
        out.append(obj if isinstance(obj, dict)
                   else {"_malformed": raw[:400], "seq": None})
    if limit is not None and limit >= 0:
        return out[-limit:] if limit else []
    return out


def _tail_lines(n_bytes: int = _HEAD_SCAN_BYTES) -> "list[str]":
    """The last `n_bytes` of the ledger, split into lines.

    When the read starts mid-file the FIRST line is dropped: it is whatever
    remained of a line the window cut through, and admitting it would let a
    fragment parse as something it is not."""
    path = ledger_path()
    try:
        size = os.path.getsize(path)
        start = max(0, size - n_bytes)
        with open(path, "rb") as fh:
            fh.seek(start)
            chunk = fh.read()
    except FileNotFoundError:
        return []
    except OSError:
        _log.exception("ledger: tail read failed for %s", path)
        return []
    lines = chunk.decode("utf-8", errors="replace").splitlines()
    return lines[1:] if start > 0 and lines else lines


def head() -> "dict | None":
    """The newest well-formed entry, or None on an empty/absent ledger.

    Reads the tail rather than the whole file (see `_HEAD_SCAN_BYTES`), with a
    full scan as the fallback so a ledger whose last window is all junk still
    finds its real head rather than silently starting a second chain."""
    for raw in reversed(_tail_lines()):
        if not raw.strip():
            continue
        try:
            obj = json.loads(raw)
        except ValueError:
            continue
        if isinstance(obj, dict) and obj.get("hash"):
            return obj
    for obj in reversed(read_entries()):
        if "_malformed" not in obj and obj.get("hash"):
            return obj
    return None


def head_hash() -> str:
    """The current chain head's hash — the 64 characters that commit to the
    entire history before it. This is the one value worth recording somewhere
    outside this machine: anyone holding an earlier copy of the ledger can
    check it still leads here."""
    last = head()
    return str(last.get("hash")) if last else GENESIS_PREV


def append(op: str, *, actor: str = "system", target: str = "",
           target_id: str = "", content: "str | bytes | None" = None,
           content_sha: "str | None" = None,
           meta: "dict | None" = None) -> dict:
    """Append one entry and return it. INTERNAL — not reachable from an agent
    endpoint (see the module docstring).

    `content` is hashed here; pass `content_sha` instead when the caller
    already holds the hash (a blob's `gb_ref`), so a multi-megabyte record is
    not re-read and re-hashed just to be mentioned.
    """
    if not isinstance(op, str) or not op.strip():
        raise ValueError("ledger op must be a non-empty string")
    if actor not in _ACTORS:
        raise ValueError(f"ledger actor must be one of {_ACTORS}, got {actor!r}")
    if content is not None and content_sha is not None:
        raise ValueError("pass content or content_sha, not both")
    # Refuse un-serialisable `meta` HERE, with the key named. Left to
    # `json.dumps` inside the hasher it surfaces as a bare TypeError from a
    # stack frame the caller has no reason to recognise.
    try:
        json.dumps(dict(meta or {}), sort_keys=True, ensure_ascii=False)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"ledger meta must be JSON-serialisable: {exc}") from exc

    with _APPEND_LOCK:
        return _append_locked(op, actor, target, target_id, content,
                              content_sha, meta)


def _append_locked(op, actor, target, target_id, content, content_sha, meta):
    """The body of `append`, run under `_APPEND_LOCK`. Reading the head and
    writing the entry that chains to it must be one atomic step."""
    last = head()
    prev = str(last.get("hash")) if last else GENESIS_PREV
    try:
        seq = int(last.get("seq", 0)) + 1 if last else 1
    except (TypeError, ValueError):
        seq = len(read_entries()) + 1

    entry: dict = {
        "seq": seq,
        # tz-aware via util's single time source (INV-78). Recorded in full,
        # offset included: a bare local time is ambiguous twice a year.
        "ts": _now().isoformat(),
        "actor": actor,
        "op": op.strip(),
        "target": str(target or ""),
        "target_id": str(target_id or ""),
        "content_hash": content_sha if content_sha is not None
                        else content_hash(content),
        "meta": dict(meta or {}),
        "prev": prev,
    }
    entry["hash"] = entry_hash(entry)

    line = json.dumps(entry, sort_keys=True, separators=(",", ":"),
                      ensure_ascii=False) + "\n"
    raw = line.encode("utf-8")
    if len(raw) > MAX_ENTRY_BYTES:
        raise ValueError(
            f"ledger entry is {len(raw)} bytes, over the "
            f"{MAX_ENTRY_BYTES}-byte cap; put bulk data in a blob and "
            f"reference its hash")

    path = ledger_path()
    # Same L2 chokepoint as every other data-dir write: an unsandboxed probe
    # must not be able to write here either.
    _refuse_unauthorized_write(path, "provenance ledger")
    path.parent.mkdir(parents=True, exist_ok=True)

    # If the file does not end in a newline, the previous append was torn
    # (crash / full disk) and `O_APPEND` would weld THIS entry onto that
    # fragment, producing one unparseable line and silently destroying the
    # entry being written now. Terminate the fragment first: the torn bytes
    # become their own malformed line, which `verify_chain` reports and steps
    # over, and the new entry starts clean. A torn write must cost the entry
    # it tore, never the one after it.
    lead = b""
    try:
        size = os.path.getsize(path)
        if size:
            with open(path, "rb") as fh:
                fh.seek(size - 1)
                if fh.read(1) != b"\n":
                    lead = b"\n"
    except FileNotFoundError:
        pass
    except OSError:
        _log.exception("ledger: could not check the tail of %s", path)
    raw = lead + raw
    # O_APPEND so concurrent writers interleave whole lines rather than
    # overwriting each other at a stale offset, and so the file is never
    # opened in a mode that could truncate it.
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_APPEND, 0o600)
    try:
        os.write(fd, raw)
        os.fsync(fd)
    finally:
        os.close(fd)
    return entry


def verify_chain() -> dict:
    """Recompute the chain and report where (if anywhere) it stops checking out.

    Returns ``{ok, n_entries, head, first_broken_seq, reason, malformed_tail}``.

    The wording is deliberately flat. `ok` means every entry's recorded hash
    matches a recomputation over its own canonical bytes AND its `prev` equals
    the previous entry's hash AND `seq` increases by one. It does NOT mean the
    history is true, complete, or that the timestamps are real — see the module
    docstring.
    """
    lines = _read_lines()
    result: dict = {
        "ok": True, "n_entries": 0, "head": GENESIS_PREV,
        "first_broken_seq": None, "reason": "", "malformed_tail": False,
        "malformed_lines": [],
    }
    prev = GENESIS_PREV
    expect_seq = 1
    last_idx = len(lines) - 1
    for idx, raw in enumerate(lines):
        if not raw.strip():
            continue
        try:
            obj = json.loads(raw)
            if not isinstance(obj, dict):
                raise ValueError("not an object")
        except ValueError:
            # A line this module cannot parse is REPORTED, not treated as
            # tampering on its own. The integrity guarantee rests on hash
            # LINKAGE between well-formed entries, which an unparseable line
            # cannot fake: deleting or garbling a real entry still leaves the
            # next entry's `prev` pointing at a hash that is no longer there,
            # and that IS caught below.
            #
            # Judging a malformed line fatal by itself was wrong in a way that
            # mattered: a crash mid-append leaves a torn line, the next append
            # writes past it, and from then on the ledger reported "broken
            # chain" forever — a provenance tool accusing its user of forgery
            # because the laptop lost power once.
            result["malformed_lines"].append(idx + 1)
            if idx == last_idx:
                result["malformed_tail"] = True
            continue
        if obj.get("hash") != entry_hash(obj):
            result.update(ok=False, first_broken_seq=obj.get("seq"),
                          head=prev,
                          reason="entry content does not match its own hash")
            return result
        if obj.get("prev") != prev:
            result.update(ok=False, first_broken_seq=obj.get("seq"),
                          head=prev,
                          reason="entry does not link to the previous hash "
                                 "(an entry was altered or removed)")
            return result
        if obj.get("seq") != expect_seq:
            result.update(ok=False, first_broken_seq=expect_seq, head=prev,
                          reason=f"sequence jumped to {obj.get('seq')!r}, "
                                 f"expected {expect_seq}")
            return result
        prev = str(obj.get("hash"))
        expect_seq += 1
        result["n_entries"] += 1
    result["head"] = prev
    return result
