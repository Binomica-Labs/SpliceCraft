"""splicecraft_util — pure cross-cutting helpers (Phase D, layer L0).

Domain-agnostic utilities with no SpliceCraft dependencies (stdlib only): natural
sort, label sanitising, a DataTable cursor-row-key reader, file-extension
predicates, and an export-path splitter. Extracted from the hub so the modal /
screen / widget siblings can import them instead of calling them bare on the hub
(which would be an import cycle). Re-exported by the hub so `sc.<name>` + every
existing call site resolves unchanged.
"""
from __future__ import annotations

import math as _math
import re
import platform
import threading as _threading
import functools as _functools
import time as _time_mod
from datetime import datetime as _datetime
from typing import Any as _Any
from pathlib import Path

from splicecraft_logging import _log, _log_event


# Snapshot the runtime platform string ONCE at import (INV-36). On some OSes
# `platform.platform()` shells out via `subprocess.run`; tests that monkeypatch
# `subprocess.run` (e.g. the `splicecraft update` command capture) would
# otherwise re-trigger it and crash on the mock. Read this constant rather than
# re-invoking `platform.platform()` in any hot path. Lives in L0 util so the hub
# and the backup sibling share one cached value; re-exported as `sc._RUNTIME_PLATFORM`.
try:
    _RUNTIME_PLATFORM: str = platform.platform()
except Exception:  # pragma: no cover — defensive against weird platforms
    _RUNTIME_PLATFORM = "?"


def _sanitize_path(p: "str | None") -> "Path | None":
    """Resolve a user-supplied path with `~` expansion. Returns None
    on empty / None / non-string input. Doesn't reject any specific
    paths — the user owns their filesystem and the agent runs with
    their permissions, so OS-level file mode controls trust. We just
    normalize so a relative path lands at CWD rather than a surprise
    location, and reject non-string types so a JSON ``{"path": {}}``
    can't smuggle a dict's str() into a Path constructor.

    Refuses ``~user`` syntax (where ``user`` is anything other than
    the empty current user). `Path.expanduser` will happily resolve
    ``~daemon/.bashrc`` to /var/lib/daemon/... and similar — combined
    with `_h_load_file`'s 404 vs 400 distinction this would be a
    user-enumeration oracle for an agent caller. Only ``~`` (current
    user, no trailing identifier) is allowed.
    """
    if not isinstance(p, str) or not p:
        return None
    if "\x00" in p:
        # A NUL makes every downstream syscall raise a bare ValueError
        # ("embedded null character in path") from inside os.stat / open,
        # which escapes the callers' `except (OSError, ValueError)` shapes and
        # surfaced as a 500 with a Python message instead of a 400.
        return None
    if p.startswith("~") and len(p) > 1 and p[1] not in ("/", "\\"):
        return None
    return Path(p).expanduser()


_NATURAL_SORT_RE = re.compile(r"(\d+)")

_NATURAL_SORT_KEY_CACHE: "dict[str, tuple]" = {}

_NATURAL_SORT_CACHE_CAP: int = 4096

_FASTA_EXTS: frozenset[str] = frozenset({
    ".fa", ".fasta", ".fna", ".ffn", ".frn", ".fas", ".mpfa", ".faa",
})

_SEQ_ZIP_EXTS: frozenset[str] = frozenset({".zip"})

# Raster image suffixes. Lives at L0 because THREE layers need the same
# answer and a mirrored copy would drift: the hub's notebook attach picker
# + blob writer, and the experiments L1 exporters, which must emit
# `![...]` / `<img>` for an image and a plain link for a trace or a
# datasheet (an image tag around a `.ab1` renders as a broken-image box).
_IMAGE_EXTS: tuple = (".png", ".jpg", ".jpeg", ".gif", ".bmp", ".webp",
                      ".tiff", ".tif")


def _is_image_path(path: object) -> bool:
    """True when `path` (str / Path / anything with `.suffix`) names a
    raster image by extension. Extension-only on purpose — the callers
    are deciding how to RENDER a reference, not validating bytes."""
    try:
        suffix = getattr(path, "suffix", None)
        if suffix is None:
            suffix = Path(str(path)).suffix
    except (TypeError, ValueError):
        return False
    return str(suffix).lower() in _IMAGE_EXTS

_CONTROL_CHARS_RE = re.compile(
    # C0 + DEL/C1 + surrogates + line/para separators AND the Unicode
    # DIRECTIONAL format controls - bidi embeddings/overrides (U+202A-202E),
    # isolates (U+2066-2069), LRM/RLM (U+200E/200F), BOM/ZWNBSP (U+FEFF). A
    # name carrying U+202E (RIGHT-TO-LEFT OVERRIDE) visually reorders DataTable
    # cells + `.gb` qualifiers (Trojan-Source-style spoofing) and has no
    # legitimate use in a plasmid / feature name. ZWNJ/ZWJ (U+200C/200D) are
    # deliberately LEFT intact - they legitimately join scripts + emoji.
    # U+FFFE/U+FFFF are Unicode noncharacters and XML 1.0 forbids them: a name
    # holding one made every SVG map / .dna file it reached unreadable (audit
    # 2026-09-22).
    r"[\x00-\x1f\x7f-\x9f\u200e\u200f\u2028-\u202e\u2066-\u2069\ufeff"
    r"\ud800-\udfff\ufffe\uffff]+"
)

# Characters XML 1.0 forbids outright: C0 controls other than TAB / LF / CR,
# the surrogates, and the noncharacters U+FFFE / U+FFFF. A document holding one
# is not well-formed, and a conforming reader refuses the WHOLE file — so every
# XML writer (the .dna packets, the SVG map) passes its text through
# `_xml_legal_text` first. (`xml.sax.saxutils.escape` escapes markup only.)
_XML_ILLEGAL_CHARS_RE = re.compile(
    "[\x00-\x08\x0b\x0c\x0e-\x1f\ud800-\udfff\ufffe\uffff]")


def _xml_legal_text(text: str) -> str:
    """``text`` with every XML-illegal character (and CR) replaced by a space,
    so a value the writer emits can always be read back."""
    return _XML_ILLEGAL_CHARS_RE.sub(" ", text).replace("\r", " ")


def _natural_sort_key(s: str) -> tuple:
    """Return a tuple suitable for natural / human-friendly sorting.

    Splits `s` into alternating text and integer runs so that
    `pBin2` sorts before `pBin10`, instead of the lexicographic
    `pBin1 < pBin10 < pBin2 < pBin20`. Tuples carry `(0, str)` for
    text runs and `(1, int)` for digit runs so Python's tuple
    comparison never tries to order an `int` against a `str` (which
    raises in Py3) — that mixed comparison is the gotcha that bites
    the naïve `(int_or_str, ...)` formulation when a name starts
    with a digit (like `"5kb_backbone"` vs `"pBin1"`).

    Cached: identical input strings (the common case across re-sort
    calls when filter keystrokes only change the predicate, not the
    underlying library) reuse the previously computed tuple.
    """
    cached = _NATURAL_SORT_KEY_CACHE.get(s)
    if cached is not None:
        return cached
    out: list[tuple[int, "int | str"]] = []
    for part in _NATURAL_SORT_RE.split(s.lower()):
        if not part:
            continue
        if part.isdigit():
            # `\d+` (str-mode) captures ASCII + Unicode Nd digits, all
            # int()-able. But a *text* run can ALSO be `.isdigit()`-True for
            # No-category chars (superscripts ²³⁴, category No) that `int()`
            # REJECTS — a plasmid / collection / file name like "10²" would
            # otherwise raise ValueError and take down every sort routed
            # through this key (library panel, pickers, file browser). Guard it.
            try:
                out.append((1, int(part)))
            except ValueError:
                out.append((0, part))
        else:
            out.append((0, part))
    result = tuple(out)
    if len(_NATURAL_SORT_KEY_CACHE) >= _NATURAL_SORT_CACHE_CAP:
        # Bounded cache: drop oldest insertion when at cap. dict
        # preserves insertion order, so popping the first key is the
        # cheapest FIFO eviction we can do without a full LRU dance.
        try:
            first = next(iter(_NATURAL_SORT_KEY_CACHE))
            del _NATURAL_SORT_KEY_CACHE[first]
        except StopIteration:
            pass
    _NATURAL_SORT_KEY_CACHE[s] = result
    return result


def _sanitize_label(s: "str | None", *, max_len: int = 200) -> str:
    """Clean a feature label / qualifier value: strip control chars,
    collapse to single line, trim, cap length. Empty / None / non-
    string input → empty string (callers decide the default).

    Type-strict: a dict / list / int payload value is treated as
    "missing" rather than coerced via ``str()`` — coercion would
    silently accept a JSON ``{"name": {"x": 1}}`` and store
    ``"{'x': 1}"`` as the label. Wrong by design.
    """
    if not isinstance(s, str) or not s:
        return ""
    s = _CONTROL_CHARS_RE.sub("", s).strip()
    return s[:max_len]


def _cursor_row_key(table) -> "str | None":
    """Return the value of a DataTable's cursor row key, or None when
    the table is empty or the cursor is out of bounds.

    Centralises the boilerplate `list(t.rows.keys())` + bounds-check
    that was open-coded at ~10 sites (library panel buttons, picker
    modals, primer table). Always pair with the empty-table branch in
    the caller — this helper is read-only.
    """
    if table.row_count == 0:
        return None
    row_keys = list(table.rows.keys())
    if not (0 <= table.cursor_row < len(row_keys)):
        return None
    rk = row_keys[table.cursor_row]
    return rk.value if rk else None


def _is_fasta_path(path) -> bool:
    """True if ``path`` looks like a FASTA file by extension. Accepts
    anything with a ``suffix`` attribute (``pathlib.Path`` or ``DirEntry``)
    or a plain string."""
    try:
        suffix = getattr(path, "suffix", None)
        if suffix is None:
            suffix = Path(str(path)).suffix
    except Exception:
        return False
    return suffix.lower() in _FASTA_EXTS


def _is_seq_zip_path(path) -> bool:
    """True if `path` looks like a sequencing-data archive by extension.
    Currently a `.zip` check; if vendors start shipping `.tar.gz` /
    `.7z` we add them here."""
    try:
        suffix = getattr(path, "suffix", None)
        if suffix is None:
            suffix = Path(str(path)).suffix
    except Exception:
        return False
    return suffix.lower() in _SEQ_ZIP_EXTS


def _split_default_export_path(default_path: str, fallback_filename: str
                                  ) -> "tuple[str, str]":
    """Split `default_path` into ``(parent_dir, filename)`` for the
    "save as" modals. Falls back to `Path.home()` for the dir and
    `fallback_filename` for the filename when either component is
    missing or unreadable. Centralised so each export modal handles
    a missing default the same way."""
    try:
        p = Path(default_path).expanduser() if default_path else None
    except (OSError, ValueError):
        p = None
    if p is not None and p.name:
        parent = p.parent
        filename = p.name
    else:
        parent = Path.home()
        filename = fallback_filename
    try:
        if not parent.is_dir():
            parent = Path.home()
    except OSError:
        parent = Path.home()
    return (str(parent), filename)


# ── Save-failure notifier + display formatters (moved from hub, Phase D) ────
def _notify_save_failure(app, label: str, exc: BaseException,
                          *, severity: str = "error") -> None:
    """Surface a save failure to the user via the app's notify channel.
    Wraps every `_save_*` call site that needs to recover gracefully
    when disk-full / RO-mount / EACCES bubbles out of `_safe_save_json`.

    Per sacred invariant #7, `_safe_save_json` re-raises on failure so
    callers can notify; this helper makes the notify pattern uniform
    rather than each call site composing its own message.

    `app` may be `None` (test contexts that don't run an App). Falls
    back to logging only.

    Emits a structured `save.failed` event so AI parsers of bug-report
    log dumps can correlate the failure target + exception class
    without regex-scraping the human-readable `Save failed for X` log
    line. Sweep #5 — pre-fix, 30+ save sites went through this helper
    silently from a structured-event perspective.
    """
    _log.exception("Save failed for %s", label)
    _log_event("save.failed", target=label,
                exc_type=type(exc).__name__,
                exc_msg=str(exc))
    msg = f"{label} save failed: {exc}"
    if app is None:
        return
    try:
        app.notify(msg, severity=severity, timeout=12)
    except Exception:
        # If notify itself fails (no app, no screen mounted yet) we've
        # already logged via _log.exception — that's enough.
        pass


def _format_identity_pct(pct: "float | int | None", *,
                         decimals: int = 1) -> str:
    """Format an alignment identity percentage for a compact table cell
    such that a value below 100% NEVER renders as ``"100%"``.

    The naïve ``f"{v:.1f}%"`` rounds 99.99% up to ``"100.0%"`` — which
    then reads as a perfect alignment even though `_identity_pct_color`
    (strict ``>= 100.0`` → light-blue) correctly keeps the cell *green*.
    The user flagged exactly that contradiction ("says 100% but it's
    green") for a one-bp mismatch in an 18 kb plasmid. Here, when
    rounding at ``decimals`` places would land on "100", precision is
    escalated one place at a time (capped at 4) until the rendered
    number is strictly < 100, so the same alignment shows e.g.
    ``"99.99%"`` instead. A genuine 100.0 (``n_matches == aligned_cols``)
    still renders the clean ``"100%"`` — no decimals — so a true perfect
    match is visually distinct from a near-perfect one at a glance.

    A value pathologically close to but below 100 (e.g. 99.999999, which
    rounds to "100.0000" even at 4 places) renders ``"<100%"`` rather
    than implying perfection. Non-numeric / None → ``"—"`` (no tier
    implied — matches `_identity_pct_color`'s neutral handling).
    """
    if pct is None:
        return "—"
    try:
        v = float(pct)
    except (TypeError, ValueError):
        return "—"
    if not _math.isfinite(v):
        # `inf` (a divide-by-zero-derived identity) sailed through the
        # `>= 100.0` fast path and rendered as "100%" — the exact lie this
        # function exists to prevent — and `nan` rendered as "<100%".
        return "—"
    # Use the SAME strict ``>= 100.0`` boundary as `_identity_pct_color`
    # so the number and the colour can never disagree about perfection.
    if v >= 100.0:
        return "100%"
    d = max(0, int(decimals))
    for places in range(d, 5):
        s = f"{v:.{places}f}"
        try:
            shown = float(s)
        except ValueError:
            break
        if shown < 100.0:
            return f"{s}%"
    return "<100%"


def _sanitize_plasmid_name(raw: str, *,
                            fallback: str = "assembly",
                            max_len: int = 60) -> str:
    """Clean a user-entered plasmid name for safe storage in the
    library / parts bin and for use as a SeqRecord ``id`` / ``name``.

    Strips control chars (including NUL — would break C-string-style
    handling in downstream tools), trims whitespace, and truncates
    to ``max_len`` chars to keep DataTable rows from blowing the
    row width. Empty / whitespace-only input falls back to
    ``fallback`` so the caller never gets a zero-length string.

    Forbidden character set is conservative: only printable ASCII +
    Unicode letters / digits / a small punctuation set (``_-+. ·:``).
    Colons are kept because the constructor uses them in source
    annotations (``constructor:gid:role``); slashes and backslashes
    are dropped because they look like paths and tools commonly
    interpret them as such.
    """
    if not isinstance(raw, str):
        raw = str(raw or "")
    # Whitespace control chars (\t \n \r \v \f) become spaces FIRST so
    # they don't silently fuse adjacent words after the control-strip
    # pass. e.g. ``"foo\tbar"`` becomes ``"foo bar"``, not ``"foobar"``.
    # This MUST run before the control-character strip below, which would
    # otherwise delete the tab outright and glue the words together.
    for ch in "\t\n\r\v\f":
        raw = raw.replace(ch, " ")
    # Then strip the bidi overrides / C1 / zero-width characters
    # `_sanitize_label` already removes. A stored name carrying U+202E
    # visually REORDERS the DataTable cell and the `.gb` qualifier it is
    # written into (Trojan-Source-style spoofing) and has no legitimate use
    # in a plasmid name — the two sanitisers had drifted, and this one's
    # docstring described an allowlist it did not implement.
    raw = _CONTROL_CHARS_RE.sub("", raw)
    # Drop NUL + remaining C0 control chars (\x00–\x1F + \x7F) — these
    # never belong in a user-facing identifier and break naive
    # C-string handling in some downstream tools.
    cleaned = "".join(
        ch for ch in raw
        if (ord(ch) >= 0x20 and ord(ch) != 0x7F)
    )
    # Drop path-like separators outright — a name like
    # ``../../etc/passwd`` becomes ``etc passwd`` after this filter,
    # so even a malicious agent prompt can't escape into a file path
    # via the library-save flow downstream.
    for ch in "/\\":
        cleaned = cleaned.replace(ch, " ")
    # Normalise whitespace runs to single spaces; lots of tools
    # render multiple spaces awkwardly in TUI tables.
    cleaned = " ".join(cleaned.split())
    cleaned = cleaned.strip()
    if not cleaned:
        return fallback
    if len(cleaned) > max_len:
        cleaned = cleaned[:max_len].rstrip()
    return cleaned or fallback


# ── More pure helpers (moved from hub, Phase D) ─────────────────────────────
# SpliceCraft's dict-model feature strands. 1 forward, -1 reverse, 0
# arrowless (a real value — a ligation overhang, a cloning scar), 2 double
# (◀▶). BioPython holds only ±1 / 0, so 2 rides in a `SpliceCraft_strand`
# qualifier — see `_biopython_strand`.
_FEATURE_STRANDS = (-1, 0, 1, 2)


def _coerce_feature_strand(value, default: int = 1) -> int:
    """One of -1 / 0 / 1 / 2 from a dict-model feature's ``strand``.

    Exists because `int(f.get("strand", 1) or 1)` was written at a dozen
    record-building call sites, and `or` treats strand **0** as absent: every
    arrowless feature — the overhang and scar features the cloning simulators
    emit — was stored pointing FORWARD. Only ``None`` / ``""`` / an
    unparseable or out-of-range value falls back to `default`.
    """
    if value is None or value == "":
        return int(default)
    try:
        s = int(value)
    except (TypeError, ValueError):
        return int(default)
    return s if s in _FEATURE_STRANDS else int(default)


def _biopython_strand(strand) -> int:
    """The BioPython ``location.strand`` for a dict-model strand.

    2 (double) has no BioPython equivalent — `FeatureLocation(strand=2)`
    RAISES — so it stores as 0 and the ◀▶ arrowheads are recovered from the
    `SpliceCraft_strand: ["double"]` qualifier (`_double_strand_qualifiers`).
    0 rather than None deliberately: None is the one strand GenBank cannot
    round-trip.
    """
    s = _coerce_feature_strand(strand)
    return s if s in (-1, 1) else 0


def _double_strand_qualifiers(quals: dict, strand) -> dict:
    """Set or clear the `SpliceCraft_strand` marker on `quals` in place, so a
    double-stranded feature survives a rebuild through BioPython."""
    if _coerce_feature_strand(strand) == 2:
        quals["SpliceCraft_strand"] = ["double"]
    else:
        quals.pop("SpliceCraft_strand", None)
    return quals


def _feature_location(start: int, end: int, total: int, strand):
    """Build the BioPython location for a dict-model feature `(start, end,
    strand)` on a molecule of `total` bp — the INVERSE of `_feat_bounds`.

    `end < start` is the dict convention for an origin-spanning (wrap)
    feature, which becomes a two-part `CompoundLocation`. Everything else
    is a plain `FeatureLocation`. Returns `None` for a degenerate span
    (`end == start`, which would be zero-length or the whole molecule with
    no break point — callers already refuse those).

    **Why this exists — the part ORDER of a wrap on the minus strand.**
    BioPython concatenates a `CompoundLocation`'s parts in STORED order when
    it extracts, and writes `complement(join(...))` by reversing them, so the
    stored order *is* the 5'→3' reading order. For a plus-strand wrap that is
    `[(start, total), (0, end)]` — read the tail, then the head. For a MINUS
    strand it is the other way round: the feature reads from `end - 1` down to
    `start`, so the head piece `(0, end)` comes FIRST. Emitting the ascending
    order for both (which every wrap-building call site used to do) is
    invisible inside SpliceCraft — `_feat_bounds` recovers `(start, end)`
    from either order, and `_translate_cds` works off those numbers — but it
    exports `complement(join(1..end, start+1..total))`, which BioPython,
    SnapGene, Benchling and NCBI all read as `rc(tail) + rc(head)`: the right
    bases in the wrong order, i.e. a CYCLICALLY ROTATED protein for any
    reverse-strand CDS that crosses the origin. Route every wrap through here
    so there is one definition of "which half comes first".

    `strand` is passed through untouched (BioPython wants ±1 / 0 / None);
    SpliceCraft's `2` = double-stranded convention must be mapped by the
    caller before it gets here.
    """
    from Bio.SeqFeature import CompoundLocation, FeatureLocation
    start, end, total = int(start), int(end), int(total)
    if end > start:
        return FeatureLocation(start, end, strand=strand)
    if end == start:
        # Degenerate span — checked FIRST. Tested after the ends-on-origin
        # case below, `(0, 0)` fell into it and returned the WHOLE molecule,
        # contradicting this function's own documented contract. `(50, 50)`
        # returned None correctly, so the two disagreed.
        return None
    if end == 0 and start < total:
        # Ends exactly ON the origin: a wrap with an empty head half.
        # `CompoundLocation` refuses a zero-length part, and the tail alone
        # already describes every base.
        return FeatureLocation(start, total, strand=strand)
    tail = FeatureLocation(start, total, strand=strand)
    head = FeatureLocation(0, end, strand=strand)
    return CompoundLocation([head, tail] if strand == -1 else [tail, head])


def _feature_location_spans(spans, total: int, strand):
    """Build the Biopython location for a feature carrying explicit exon
    `spans` (forward-traversal order) — the INVERSE of `_feat_spans`' ``parts``
    and the multi-exon sibling of `_feature_location`.

    One span (or one left after dropping degenerate ones) delegates to
    `_feature_location`, so the wrap encoding, the ends-on-origin collapse
    and the degenerate-span refusal keep living in exactly one place.

    **Stored order is READING order** — the rule `_feature_location` exists to
    enforce, applied to N parts instead of two: Biopython concatenates a
    `CompoundLocation`'s parts in stored order and writes
    ``complement(join(...))`` by reversing them, so a minus-strand feature's
    parts are stored DESCENDING. Emitting forward order for both strands is
    invisible inside SpliceCraft (`_feature_traversal` recovers the reading
    order from either) but exports a `join()` that Biopython, SnapGene,
    Benchling and NCBI all read with the exons in the wrong order — a
    cyclically rotated protein, the `[INV-182]` fault. Route every
    multi-exon build through here."""
    from Bio.SeqFeature import CompoundLocation, FeatureLocation
    total = int(total)
    clean = [(int(a), int(b)) for a, b in (spans or []) if int(b) > int(a)]
    if not clean:
        return None
    if len(clean) == 1:
        return _feature_location(clean[0][0], clean[0][1], total, strand)
    locs = [FeatureLocation(a, b, strand=strand) for a, b in clean]
    return CompoundLocation(list(reversed(locs)) if strand == -1 else locs)


def _feature_location_for_dict(fd, total: int, strand):
    """The Biopython location for an engine-dict feature, honouring ``parts``.

    The one call every dict → `SeqFeature` builder should make: it uses the
    exon list when the feature carries one and falls back to
    `_feature_location`'s ``(start, end)`` reading otherwise, so a builder
    cannot accidentally emit a spliced feature as one contiguous block (which
    is how a carried two-exon CDS came out translating through its intron,
    premature stop and all). A `parts` list that fails to build falls back the
    same way rather than losing the feature."""
    parts = fd.get("parts") if isinstance(fd, dict) else None
    if isinstance(parts, (list, tuple)) and len(parts) > 1:
        loc = _feature_location_spans(parts, total, strand)
        if loc is not None:
            return loc
    try:
        s, e = int(fd.get("start", 0)), int(fd.get("end", 0))
    except (TypeError, ValueError, AttributeError):
        return None
    return _feature_location(s, e, total, strand)


def _record_is_circular(record) -> bool:
    """Topology of a Biopython record, read from its ``topology`` annotation.

    Only an EXPLICIT ``linear`` annotation means linear — an unannotated
    record keeps the circular default the whole app assumes for plasmids.
    Pass the result as `_feat_bounds(..., circular=…)` so a two-part join on
    a linear record reads as a SPLICE rather than an origin wrap."""
    return str(
        (getattr(record, "annotations", {}) or {}).get("topology", "")
    ).strip().lower() != "linear"


_MARKUP_BACKSLASH_BEFORE_BRACKET_RE = re.compile(r"\\(?=\[|$)")


def _markup_escape(text) -> str:
    """Escape user / file-derived text for a Rich/Textual MARKUP string.

    A plasmid, collection or feature name is data, but interpolated into a
    markup template it becomes markup: ``Cloning [old]`` rendered as
    "Cloning ", ``Lab stock [/b]`` raised MarkupError at render time and
    closed the app, and ``[@click=app.…]`` made a clickable action (audit
    2026-09-22).

    EVERY ``[`` is escaped, not only the tag-shaped ones Textual's own
    `escape` handles: Textual 8's parser also swallows ``[ y ]`` and
    ``[3' end]``. And a backslash cannot be escaped at all — the parser
    reads any ``[`` after a backslash as literal and never un-doubles
    ``\\\\`` — so a backslash that would touch a ``[`` (a name ending in
    one, then the template's closing tag) gets an invisible U+200B after
    it instead. Both parsers (Textual `Content` and Rich `Text`) read the
    result the same way."""
    s = str(text if text is not None else "")
    s = _MARKUP_BACKSLASH_BEFORE_BRACKET_RE.sub("\\\\\u200b", s)
    return s.replace("[", "\\[")


# A bracketed run, for `_markup_escape_unstyled`.
_MARKUP_TAG_RE = re.compile(r"\[([^\[\]\n]*)\]")
# A `$variable` in a style tag (`[$accent]`, `[b $error]`) — the theme's
# colours, which resolve only inside a running App.
_MARKUP_VAR_RE = re.compile(r"\$[A-Za-z_][\w-]*")


@_functools.lru_cache(maxsize=1024)
def _markup_tag_is_style(body: str) -> bool:
    """True when ``[body]`` is a style tag TEXTUAL will apply — the app's own
    `[green]`, `[b $error]`, `[not bold]` — and not bracketed text.

    Asked of Textual's own parser, because Textual is what renders these
    strings. Rich's was used first and disagrees both ways: it rejects the
    theme's `$variables` (so `[b $error]⚠ PHYSICAL ROBOT MOTION[/]` showed
    its markup), and it lower-cases style words while Textual does not (so
    `[R]` passed as Rich's "reverse" and a primer named ``Primer [R]`` lost
    its ``[R]``). A `$variable` cannot resolve outside a running App, so
    there the rest of the tag is judged with a stand-in colour. Never a
    style: an action or link (`@click=…`, anything with ``=``), or a tag that
    parses to NO style at all (`[50%]`), or a tag holding a quote: Textual's
    style parser skips a quoted word (`b 'x'` is bold) but its markup
    tokenizer does not take ``[b 'x']`` for a tag, so keeping it unescaped
    left the rest of the message's tags unmatched (round-2 hardening)."""
    body = body.strip()
    if (not body or body.startswith("@") or "=" in body
            or "'" in body or '"' in body):
        return False
    try:
        from textual.markup import parse_style
    except ImportError:                          # pragma: no cover
        return False
    try:
        style = parse_style(body)
    except Exception:
        if not _MARKUP_VAR_RE.search(body):
            return False
        try:
            style = parse_style(_MARKUP_VAR_RE.sub("red", body))
        except Exception:
            return False
    if getattr(style, "link", None) or getattr(style, "meta", None):
        return False
    return bool(style)


def _markup_escape_unstyled(text: str, *, validate: bool = True) -> "str | None":
    """`text` with every ``[`` that does not open or close a real style tag
    escaped.

    For a message the app has ALREADY built by pasting a name into its own
    markup — ``f"[green]Imported {name}[/green]"`` — where escaping the name
    is too late. A name like ``pUC19 [v2]`` parsed as a style tag called
    ``v2`` and its text vanished from the toast (audit 2026-09-22); sending
    the whole message as plain text instead would show ``[green]`` too.
    Kept: tags `_markup_tag_is_style` accepts, and closing tags that close
    one of them. EVERY other ``[`` is escaped — not only the bracketed runs:
    in ``[[x]]`` escaping just the inner ``[x]`` left the outer ``[`` to open
    a broken tag, which showed a stray backslash. A ``[`` already escaped by
    the caller (a backslash before it) is left alone.

    Returns None when the result still does not parse (``validate``), so the
    caller can fall back to plain text. A name that is itself a style word
    (``[red]``) is indistinguishable from markup here — escape it at the call
    site."""
    keep: "set[int]" = set()
    stack: "list[str]" = []
    # How many of each tag are open: a closer that matches none is answered
    # without walking the stack, which made thousands of them quadratic.
    open_n: "dict[str, int]" = {}

    def _norm(tag: str) -> str:
        return " ".join(tag.split())

    for m in _MARKUP_TAG_RE.finditer(text):
        start = m.start()
        if start and text[start - 1] == "\\":
            continue                           # already escaped by the caller
        body = m.group(1).strip()
        if body.startswith("/"):
            name = _norm(body[1:])
            if stack and not name:
                open_n[stack.pop()] -= 1
                keep.add(start)
            elif name and open_n.get(name):
                k = len(stack) - 1             # the innermost open one
                while stack[k] != name:
                    k -= 1
                del stack[k]
                open_n[name] -= 1
                keep.add(start)
        elif _markup_tag_is_style(body):
            name = _norm(body)
            stack.append(name)
            open_n[name] = open_n.get(name, 0) + 1
            keep.add(start)
    out: "list[str]" = []
    for i, ch in enumerate(text):
        if (ch == "[" and i not in keep
                and not (i and text[i - 1] == "\\")):
            out.append("\\[")
        else:
            out.append(ch)
    res = "".join(out)
    if validate and not _markup_parses(res):
        return None
    return res


def _markup_parses(text: str) -> bool:
    """True when ``text`` is valid Textual markup (what a toast renders)."""
    try:
        from textual.content import Content
        Content.from_markup(text)
        return True
    except Exception:
        return False


def _read_rotation_in_rows(result) -> int:
    """How far the read is rotated inside ``result["aligned_q"]``: the
    rotation the picker gave the READ before aligning it (``query_rotation``,
    a query-rotation pick) plus the one a target-rotation pick's column cut
    applied afterwards (``query_frame_shift``). `_phred_in_alignment_frame`
    composes exactly these two, so every caller locating the read's ENDS in
    the rows must as well: reading only the frame shift put a query-rotated
    partial read's own seam in the middle of its extent, and the plasmid it
    never reached came back as a 999 bp deletion ([INV-213])."""
    if not isinstance(result, dict):
        return 0
    total = 0
    for key in ("query_rotation", "query_frame_shift"):
        try:
            total += int(result.get(key) or 0)
        except (TypeError, ValueError, OverflowError):   # a stored `inf`
            pass
    return total


def _phred_in_alignment_frame(phred, result) -> list:
    """A read's per-base Phred array re-ordered into the frame of
    ``result["aligned_q"]`` — the read AS ALIGNED.

    The rotation picker may reverse-complement the read (``query_rc``) and/or
    rotate it (``query_rotation``) before aligning; every quality lookup
    indexes the aligned read, but the Phred array arrives in the read's OWN
    orientation. Using it raw read an unrelated base's quality for every
    call on a reverse or rotated read — a Q50 SNP read as noise and a Q4 one
    as "1 real change", a true 50/50 mixture came out clonal (audit
    2026-09-22)."""
    q = list(phred or [])
    if not q or not isinstance(result, dict):
        return q
    if result.get("query_rc"):
        q.reverse()
    try:
        rot = int(result.get("query_rotation") or 0)
    except (TypeError, ValueError, OverflowError):   # a stored `inf`
        rot = 0
    if rot:
        rot %= len(q)
        q = q[rot:] + q[:rot]
    # A LOCAL alignment keeps the read's clipped ends out of its rows (soft
    # clips): only the aligned stretch `local_q_span` has columns.
    span = result.get("local_q_span")
    if (isinstance(span, (list, tuple)) and len(span) == 2
            and all(isinstance(v, int) for v in span)):
        q0, q1 = span
        if 0 <= q0 <= q1 <= len(q):
            q = q[q0:q1]
    if not q:
        return q
    try:
        shift = int(result.get("query_frame_shift") or 0)
    except (TypeError, ValueError, OverflowError):   # a stored `inf`
        shift = 0
    if shift:
        # A target-rotation pick cut the alignment's columns back into the
        # plasmid frame, which rotates the read inside `aligned_q` too.
        shift %= len(q)
        q = q[shift:] + q[:shift]
    return q


def _feature_traversal(loc, total: int, *,
                       circular: "bool | None" = None):
    """Forward-traversal geometry of a (possibly compound) Biopython location.

    Returns ``(start, end, parts)`` — ``parts`` are the ``(s, e)`` spans in
    FORWARD-strand traversal order beginning at ``start``, and ``end < start``
    means the traversal crosses the origin — or ``None`` when a coordinate
    doesn't resolve.

    **Declared part order is reading order** (INSDC, and what Biopython's
    `extract()` does): a plus-strand ``join(933..1113,50..233)`` on a circle
    reads exon 1 at 933, runs through the origin, then exon 2 at 50. The old
    shape-only readers sorted the parts, so any spliced gene whose transcript
    crosses bp 0 — every one a re-origin inside the gene or its intron
    produces — was flattened across the whole backbone or read with its exons
    swapped: a wrong protein, and residue edits landing on the wrong codon
    (audit 2026-09-22). Minus-strand parts are stored in reading order too
    (descending), so their forward traversal is the reversed list.

    Kept exactly as before, deliberately:
      * a TWO-part location on a circle whose parts touch bp 0 and bp
        ``total`` is the origin WRAP whatever its stored order — SpliceCraft
        wrote minus-strand wraps ascending before [INV-183], and libraries
        still hold them;
      * linear records, mixed strands, and orders that would lap the circle
        more than once fall back to the sorted outer bounds.
    """
    if loc is None:
        return None
    raw_parts = getattr(loc, "parts", None) or [loc]
    try:
        decl = [(int(p.start), int(p.end), getattr(p, "strand", None))
                for p in raw_parts]
    except (TypeError, ValueError):
        return None
    spans_sorted = sorted((s, e) for s, e, _ in decl)
    if len(decl) == 1:
        s, e, _ = decl[0]
        return s, e, [(s, e)]
    is_circ = circular is not False
    # Legacy origin wrap (see docstring) — order-independent on purpose.
    if (is_circ and total > 0 and len(decl) == 2
            and spans_sorted[0][0] == 0 and spans_sorted[-1][1] == total
            and spans_sorted[0][1] < spans_sorted[-1][0]):
        head, tail = spans_sorted[0], spans_sorted[-1]
        return tail[0], head[1], [tail, head]
    fallback = (spans_sorted[0][0], spans_sorted[-1][1], spans_sorted)
    strands = {st for _, _, st in decl}
    if len(strands) > 1 or not is_circ or total <= 0:
        return fallback
    fwd = [(s, e) for s, e, _ in decl]
    if strands == {-1}:
        fwd.reverse()
    backs = [i for i in range(len(fwd) - 1) if fwd[i + 1][0] < fwd[i][0]]
    if not backs:
        return fwd[0][0], fwd[-1][1], fwd
    if len(backs) != 1:
        return fallback
    cut = backs[0] + 1
    # One lap only: everything after the origin crossing must lie before
    # the first part, else the order describes overlapping laps.
    if max(e for _, e in fwd[cut:]) > fwd[0][0]:
        return fallback
    return fwd[0][0], fwd[-1][1], fwd


def _traversal_bounds(trav, total: int, feat_type: object = None):
    """``(start, end)`` of a `_feature_traversal` result for the dict model.

    A whole-molecule feature written as an origin-wrap join —
    ``join(50..100,1..49)`` on 100 bp — traverses contiguously from bp 49 all
    the way back to bp 49, so its bounds are ``(49, 49)``: ZERO length to
    `_feat_len`. The feature vanished from the map, the digest and every
    carried product (audit 2026-10-23). It is the whole molecule, so it reads
    as ``(0, total)`` — what `_rotate_seq_record` already makes of a
    whole-record feature.

    A CDS keeps its bounds: its start IS its reading frame, and reading it
    from bp 0 would turn an obviously empty CDS into a confident wrong
    protein. Its parts, which every translation reads, are untouched."""
    start, end, parts = trav
    if (start == end and total > 0 and len(parts) >= 2
            and str(feat_type or "").upper() != "CDS"
            and sum(int(b) - int(a) for a, b in parts) == total
            and all(parts[i][1] == parts[i + 1][0]
                    or (parts[i][1] == total and parts[i + 1][0] == 0)
                    for i in range(len(parts) - 1))):
        return 0, total
    return start, end


def _restrand_location(loc, strand, total: int, *,
                       circular: "bool | None" = None):
    """Rebuild ``loc`` on ``strand`` (±1 / 0) keeping its GEOMETRY.

    A compound location's stored order is its reading order, and the reading
    order of the same exons is REVERSED on the other strand. The feature
    editors used to swap the strand on every part in place, so flipping a
    three-exon gene + → − left its parts ascending on the minus strand — a
    different molecule to Biopython, every exporter and (via
    `_feature_traversal`) SpliceCraft itself (audit 2026-09-22). Parts are
    re-emitted from the forward traversal: reversed for −, as-is otherwise
    (exactly how `_feature_location` orders a plain origin wrap).

    The position OBJECTS survive: a `BeforePosition` / `AfterPosition` is a
    `<` / `>` partial end, and rebuilding from int() ends dropped them — a
    label-only edit in the feature editor (which always sends the strand)
    silently turned `<11..>60` into `11..60` (audit 2026-10-23, W9). Each
    traversal span is matched back to the part it came from; never sorted."""
    from Bio.SeqFeature import CompoundLocation, FeatureLocation
    parts = getattr(loc, "parts", None) or [loc]
    if len(parts) < 2:
        return FeatureLocation(loc.start, loc.end, strand=strand)
    trav = _feature_traversal(loc, total, circular=circular)
    ordered = None
    if trav:
        pool, ordered = list(parts), []
        for a, b in trav[2]:
            j = next((i for i, p in enumerate(pool)
                      if int(p.start) == a and int(p.end) == b), None)
            if j is None:            # the traversal re-cut a part
                ordered = None
                break
            ordered.append(pool.pop(j))
    if ordered is not None:
        if strand == -1:
            ordered.reverse()
        return CompoundLocation(
            [FeatureLocation(p.start, p.end, strand=strand) for p in ordered],
            operator=getattr(loc, "operator", "join") or "join")
    spans = list(trav[2]) if trav else sorted(
        (int(p.start), int(p.end)) for p in parts)
    if strand == -1:
        spans.reverse()
    return CompoundLocation(
        [FeatureLocation(a, b, strand=strand) for a, b in spans],
        operator=getattr(loc, "operator", "join") or "join")


def _feat_bounds(feat, total: int, *,
                 circular: "bool | None" = None) -> "tuple[int, int, int] | None":
    """Wrap-aware extraction of `(start, end, strand)` from a Biopython
    `SeqFeature`. The returned `(start, end)` follows the dict-feature
    convention: `end < start` signals an origin-spanning wrap; otherwise
    `end > start`. Returns `None` if the location has non-integer coords
    (UnknownPosition / BetweenPosition).

    For a `CompoundLocation` of exactly two parts whose outer bounds are
    `[0, ..)` and `[.., total)`, re-encodes as `(tail_start, head_end)`
    so callers can slice with `_slice_circular` and length with `_feat_len`.
    Other compound shapes flatten to outer bounds.

    ``circular`` — pass ``False`` when the record's topology is known to be
    LINEAR and the wrap re-encoding is skipped entirely. A linear molecule
    has no origin to wrap around, so that same two-part shape is a SPLICED
    feature: ``join(1..6,13..30)`` on a 30 bp linear record is exon1 +
    exon2, and re-encoding it as ``(12, 6)`` made every consumer read exon2
    before exon1 — a cyclically rotated protein. Pass ``None`` (the
    default) when topology isn't known, which keeps the historical
    circular reading. On a genuine circle the two shapes are ambiguous and
    SpliceCraft's convention (see `_wrap_location`, which writes the INSDC
    tail-first order) is that this shape IS the wrap.

    Callers that read `int(feat.location.start)` / `int(feat.location.end)`
    directly silently flatten wrap features (Biopython returns `min(part.start)`
    for a CompoundLocation), so any code that later does `seq[s:e]` returns
    the BACKBONE GAP rather than the feature. Always route through this
    helper instead. See sacred invariant #9.
    """
    loc = getattr(feat, "location", None)
    if loc is None:
        return None
    # Preserve `loc.strand == None` (BioPython's "no strand info") as
    # 0 (arrowless) rather than coercing to 1. See `PlasmidMap._parse`
    # for the same fix and rationale.
    try:
        _raw_strand = getattr(loc, "strand", None)
        strand = int(_raw_strand) if _raw_strand is not None else 0
    except (TypeError, ValueError):
        strand = 0
    try:
        from Bio.SeqFeature import CompoundLocation
    except ImportError:
        CompoundLocation = None
    if CompoundLocation is not None and isinstance(loc, CompoundLocation):
        # Origin wrap → (tail_start, head_end) so end < start; a spliced
        # feature whose DECLARED part order crosses the origin is a wrap too
        # (see `_feature_traversal`); other compound shapes → outer bounds.
        trav = _feature_traversal(loc, total, circular=circular)
        if trav is None:
            return None
        s, e = _traversal_bounds(trav, total, getattr(feat, "type", None))
        return s, e, strand
    try:
        return int(loc.start), int(loc.end), strand
    except (TypeError, ValueError):
        return None


def _span_len_wrapaware(start: int, end: int, total: int) -> int:
    """Wrap-aware span length — `(total - start) + end` when `end < start`.

    Deliberately a MIRROR of biology L0's `_feat_len` rather than an import:
    `splicecraft_biology` imports this module, so importing it back would
    make a cycle. The two formulas must never drift, and
    `tests/test_introns.py::test_util_span_len_matches_feat_len` fails if they
    do (same drift-guard pattern as mapimage's `_FALLBACK_PALETTE`).
    See sacred invariant #8."""
    start, end, total = int(start), int(end), int(total)
    return (total - start) + end if end < start else end - start


def _wrap_spans_onto_circle(spans, total: int) -> "list[list[int]]":
    """Express spans given in UNWRAPPED coordinates on a circle of `total`.

    A span running past `total` is SPLIT into the piece before the wrap and
    the piece after it, in that order — forward-traversal order, which is the
    only thing distinguishing an origin crossing from an intron ([INV-221]).
    Never sort the result.

    This is the circular counterpart of biology's `_clip_spans`, and the
    difference is not cosmetic: CLIPPING an origin-crossing exon list to
    `[0, total)` deletes every exon past the wrap, and once `parts` collapses
    to a single span `_feat_dict_set_spans` drops it altogether — so the
    gene's own intron then reads as coding, because ABSENT is the contract
    for "contiguous". Measured on a Gibson product whose spliced gene crossed
    the product origin: a 2-exon gene with 45 bp of exon came back claiming
    25 bp, its second exon truncated at the wrap. [INV-237]
    """
    out: "list[list[int]]" = []
    total = int(total)
    if total <= 0:
        return out
    for p in (spans or []):
        try:
            a, b = int(p[0]), int(p[1])
        except (TypeError, ValueError, IndexError, KeyError):
            continue
        if b <= a:
            continue
        length = b - a
        if length >= total:
            # Laps the whole circle — one span says it, and anything else
            # would be a second, disagreeing description.
            out.append([0, total])
            continue
        a %= total
        if a + length <= total:
            out.append([a, a + length])
        else:
            out.append([a, total])
            out.append([0, a + length - total])
    return out


def _feat_spans(feat, total: int, *, circular: "bool | None" = None):
    """`_feat_bounds` PLUS the exon spans — ``(start, end, strand, parts)``.

    ``parts`` is the feature's spans in FORWARD-TRAVERSAL order, or ``None``
    when the feature is contiguous and the ``(start, end)`` pair already says
    everything. It is emitted ONLY when the feature has INTRONS, decided by
    measurement rather than by shape: exonic length (the sum of the parts)
    strictly less than the traversal span (`_feat_len(start, end, total)`).

    **Why measurement and not `len(parts) > 1`.** An origin-WRAPPING feature
    is a two-part `CompoundLocation` exactly like a spliced one (sacred
    invariant #9), and the dict model has always encoded that wrap as
    ``end < start`` — so reporting its two halves as exons would invent an
    intron spanning the whole backbone. The length test separates them with
    no special case, and it keeps being right for the awkward third kind: a
    feature that BOTH wraps and is spliced, where neither the part count nor
    the `end < start` test alone can tell you which gaps are introns.

    A compound whose parts overlap (malformed, or a hand-edited file) measures
    exonic >= span and so reads as contiguous — deliberately fail-safe: the
    outer bounds are the answer `_feat_bounds` has always given.

    This is the producer half of the engine's intron contract; `_feat_dict_spans`
    reads it back off a dict and `_feature_location_spans` turns it into a
    Biopython location. See `[INV-221]`."""
    loc = getattr(feat, "location", None)
    if loc is None:
        return None
    bounds = _feat_bounds(feat, total, circular=circular)
    if bounds is None:
        return None
    s, e, strand = bounds
    trav = _feature_traversal(loc, total, circular=circular)
    if trav is None or not trav[2]:
        return s, e, strand, None
    parts = [[int(ps), int(pe)] for ps, pe in trav[2] if int(pe) > int(ps)]
    if len(parts) < 2:
        return s, e, strand, None
    exonic = sum(pe - ps for ps, pe in parts)
    if total > 0 and s == e:
        # **The traversal LAPS the circle** — it leaves bp `s` and arrives
        # back at `s` — so the bounds PAIR cannot describe this feature at
        # all: `_span_len_wrapaware(s, s, total)` is 0, and so is `_feat_len`,
        # because `end < start` is the only wrap the dict model encodes and
        # `end == start` is indistinguishable from an empty feature. `parts`
        # is therefore the ONLY surviving description, and is kept here
        # whatever `exonic` compares to.
        #
        # Dropping it (the arithmetic below can never be true against a span
        # of 0) is how a `join(121..240,1..120)` CDS read off a third-party
        # file became a ZERO-length feature in the map and the digest, and
        # was DELETED outright by `_feature_location_for_dict` — which
        # rebuilds from `parts` and gets `None` from a (k, k) bounds pair
        # (audit 2026-11-09). It also contradicted `_traversal_bounds`, which
        # deliberately keeps a lapping CDS's (k, k) bounds — "its start IS
        # its reading frame" — precisely BECAUSE its parts carry the truth.
        #
        # This is not a loosening of the intron contract but an application
        # of its actual rule: `parts` is present exactly when `(start, end)`
        # does not already say everything. For a lap it says 0 bp, which is
        # the one thing the feature certainly is not. See `[INV-221]`.
        return s, e, strand, parts
    span = _span_len_wrapaware(s, e, total) if total > 0 else (e - s)
    return s, e, strand, (parts if exonic < span else None)


def _feat_dict_spans(fd, total: int) -> "list[list[int]]":
    """The exon spans of an ENGINE-DICT feature, forward-traversal order.

    One reader for every site in the digest → ligate chain, so "what bases
    does this feature cover" has a single answer. Returns at least one span.

    * ``parts`` present and usable → those spans.
    * no ``parts`` → the single ``[start, end)`` span, split at the origin
      into ``[start, total)`` + ``[0, end)`` when the feature wraps
      (``end < start``), which is the shape the rest of the chain expects.

    **Never raises and never returns ``[]``.** A malformed ``parts`` (not a
    list, wrong arity, non-integer, every span degenerate) falls back to the
    single span, because reading as "not spliced" is the behaviour this code
    had before introns existed — whereas an exception here would take down a
    digest over one bad annotation, and an empty list would silently delete
    the feature. Same rule `_tx_usable_features` applies, for the same
    reason."""
    try:
        s = int(fd.get("start", 0))
        e = int(fd.get("end", 0))
    except (TypeError, ValueError, AttributeError):
        return [[0, 0]]
    raw = fd.get("parts") if isinstance(fd, dict) else None
    if isinstance(raw, (list, tuple)) and len(raw) > 1:
        spans: "list[list[int]]" = []
        ok = True
        for p in raw:
            try:
                ps, pe = int(p[0]), int(p[1])
            except (TypeError, ValueError, IndexError, KeyError):
                ok = False
                break
            if pe > ps:
                spans.append([ps, pe])
        if ok and len(spans) > 1:
            return spans
    if e < s and total > 0:
        out = [[s, total]] if total > s else []
        if e > 0:
            out.append([0, e])
        return out or [[s, e]]
    return [[s, e]]


def _feat_dict_set_spans(fd: dict, spans, total: int) -> dict:
    """Write exon `spans` back onto an engine-dict feature, in place.

    Keeps ``start``/``end`` as the outer traversal bounds (so every consumer
    that never heard of introns is unaffected) and carries ``parts`` ONLY
    while the spans are genuinely discontiguous. Adjacent spans are merged
    first, which is what makes a cut through an intron collapse back to a
    contiguous feature instead of leaving a phantom zero-width intron behind.

    Removes a stale ``parts`` key when the spans have become contiguous —
    the absence of the key is the contract for "no introns", so leaving a
    one-span `parts` behind would be a second, disagreeing truth."""
    clean = [[int(a), int(b)] for a, b in (spans or []) if int(b) > int(a)]
    if not clean:
        fd.pop("parts", None)
        return fd
    # **Order is information and must NOT be sorted.** `spans` arrive in
    # FORWARD-TRAVERSAL order, where a descending step means the traversal
    # crosses the origin. Sorting them throws that away, and the two readings
    # are then indistinguishable: on a 400 bp circle the spans
    # `[[0,40],[360,400]]` are either ONE 80 bp feature crossing the origin or
    # a two-exon gene with a 320 bp intron, and only the order says which.
    # (Sorting first is how the first cut of this helper turned every
    # whole-span spliced gene into a wrap.) Merge only spans that are
    # adjacent or overlapping IN ORDER, so a collapsed intron closes up
    # without an origin crossing ever being merged away.
    merged: "list[list[int]]" = [clean[0]]
    for ps, pe in clean[1:]:
        last = merged[-1]
        if last[0] <= ps <= last[1]:
            last[1] = max(last[1], pe)
        else:
            merged.append([ps, pe])
    fd["start"], fd["end"] = merged[0][0], merged[-1][1]
    exonic = sum(pe - ps for ps, pe in merged)
    if len(merged) > 1 and total > 0 and fd["start"] == fd["end"]:
        # The spans LAP the circle (last ends where the first begins), so the
        # bounds pair reads as ZERO length and `parts` is the only description
        # left — the same blind spot `_feat_spans` has, reached from the dict
        # side. Rotating a whole-molecule `[0, total)` annotation produces
        # exactly this shape, and dropping `parts` turned an 80 bp feature
        # into 0 bp (audit 2026-11-09).
        fd["parts"] = merged
        return fd
    span = (_span_len_wrapaware(fd["start"], fd["end"], total) if total > 0
            else fd["end"] - fd["start"])
    if len(merged) > 1 and exonic < span:
        fd["parts"] = merged
    else:
        fd.pop("parts", None)
    return fd


def _name_modal_result(result: "_Any",
                       default_collection: str) -> "tuple[str, str] | None":
    """Normalise a `NamePlasmidModal` dismiss payload into
    ``(name, collection)`` — or ``None`` for cancel / empty.

    Accepts BOTH the collection-mode dict ``{"name", "collection"}`` and a
    bare name ``str`` (legacy callers + direct-dismiss tests), so the
    universal save callbacks stay robust regardless of how the modal was
    dismissed. ``collection`` defaults to ``default_collection`` when the
    payload doesn't carry one."""
    if isinstance(result, dict):
        nm = (result.get("name") or "").strip()
        if not nm:
            return None
        coll = (result.get("collection") or "").strip() or default_collection
        return (nm, coll)
    if isinstance(result, str):
        nm = result.strip()
        return (nm, default_collection) if nm else None
    return None


# ── Export/collection/color/DNA-normalise pure helpers (moved, Phase D) ─────
_IUPAC_NUC_CHARS = frozenset("ACGTUMRWSYKVHDBN")


_IUPAC_NUC_PATTERN = re.compile(r"^[ACGTUMRWSYKVHDBN]+$")


_FASTA_HEADER_PATTERN = re.compile(r"^>[^\n]*\n?", re.MULTILINE)


_SCRUB_PATTERN     = re.compile(r"[\s\d]+")


_HEX_COLOR_RE = re.compile(r"^#[0-9A-Fa-f]{6}$|^#[0-9A-Fa-f]{3}$")


_MAX_COLLECTION_NAME_LEN = 200


def _normalize_dna_for_align(seq: str) -> str:
    """Scrub FASTA header lines + whitespace + digits from ``seq``,
    uppercase, map ``U`` → ``T`` (so RNA pasted into a DNA field
    aligns instead of every base mismatching), and validate that every
    remaining character is an IUPAC nucleotide code
    (``ACGTMRWSYKVHDBN`` after the U-mapping).

    Covers the common bad-paste failure modes upstream of the C-loop:

      * FASTA pasted as-is — ``>name`` line gets stripped along with
        the embedded newlines, leaving only the sequence body.
      * GenBank ``ORIGIN`` block — leading bp position numbers, line
        wraps, spaces between every 10 bp.
      * Protein pasted in a DNA-only field — would have ``EFILPQ`` etc.
        Pre-fix Biopython chewed through these and produced a
        "no alignment" result with no clue why.
      * RNA consensus pasted into a DNA target — every ``U`` used to
        mismatch ``T`` for ~0% identity with no hint. Now mapped to
        ``T`` so the alignment is biologically meaningful.

    Returns the cleaned string. Raises ``ValueError`` on a foreign
    character (with the offending char(s) named in the message so
    the user can find them in the source).
    """
    if not seq:
        return ""
    # Two-pass scrub: FASTA headers first (line-anchored), then
    # whitespace/digits across the whole string. Order matters —
    # stripping `\n` first would let the header text leak into the
    # body and trip the IUPAC check on a leading "MYPLASMID" etc.
    s = _FASTA_HEADER_PATTERN.sub("", seq)
    s = _SCRUB_PATTERN.sub("", s).upper()
    if not s:
        return ""
    # 2026-05-27: silent RNA→DNA. The IUPAC alphabet still admits
    # ``U`` syntactically (frozenset includes it) but the aligner +
    # state classification work on DNA bases — leaving ``U`` would
    # mismatch every paired ``T``. The remap is post-uppercase so
    # both ``u`` and ``U`` in the source collapse to ``T``.
    if "U" in s:
        s = s.replace("U", "T")
    if not _IUPAC_NUC_PATTERN.match(s):
        bad = sorted(set(s) - _IUPAC_NUC_CHARS)
        raise ValueError(
            f"sequence contains non-IUPAC nucleotide character(s): "
            f"{', '.join(repr(c) for c in bad[:6])}"
            f"{' (truncated)' if len(bad) > 6 else ''}"
        )
    return s


def _safe_color_for_picker(raw) -> "str | None":
    """Filter a raw color value to something ColorPickerModal can
    safely consume. The picker assigns the value to
    `styles.background` which raises `StyleValueError` on palette
    references like `color(39)` and on malformed hex strings like
    `#OLDCOL`. Members / library entries CAN carry these
    (canvas `_parse` stamps palette refs at load time, hand-
    edited `.gb` files can carry garbage in `ApEinfo_fwdcolor`),
    so we normalize on the way INTO the picker — None means
    "Auto" / no starting color, and the picker presents its full
    palette fresh.

    Validation: must match `#RGB` or `#RRGGBB`. Anything else
    (palette refs, named colours, mangled hex) → None.

    Sweep #30 (2026-05-26 hardening): defends against the
    `StyleValueError: Invalid color value '...'` crash reported
    when opening per-row color picker on a feature that had a
    palette-ref color or a malformed hex."""
    if not isinstance(raw, str):
        return None
    raw = raw.strip()
    if not raw:
        return None
    if _HEX_COLOR_RE.match(raw) is None:
        return None
    return raw


# ── xterm-256 palette (moved from widgets L3 so the L0 colour validators can
# reach it — a pure index→hex formula has no widget dependency; widgets
# re-exports it so `ColorPickerModal` / `_XtermColorGrid` call sites are
# unchanged). ────────────────────────────────────────────────────────────────
_ANSI16_HEX: list[str] = [
    "#000000", "#800000", "#008000", "#808000",
    "#000080", "#800080", "#008080", "#C0C0C0",
    "#808080", "#FF0000", "#00FF00", "#FFFF00",
    "#0000FF", "#FF00FF", "#00FFFF", "#FFFFFF",
]


@_functools.lru_cache(maxsize=256)
def _xterm_index_to_hex(idx: int) -> str:
    """Convert an xterm-256 color index (0..255) to the closest 24-bit RGB
    hex. Matches the xterm default palette — terminals may remap these but
    the vast majority follow the spec. Cube levels use the canonical
    ``[0, 95, 135, 175, 215, 255]`` ramp; grayscale uses
    ``8 + 10 * k`` for k in 0..23.

    LRU-cached at maxsize=256 (entire palette) — `_XtermColorGrid.render`
    calls this 256x per mount and the output is deterministic."""
    idx = max(0, min(255, int(idx)))
    if idx < 16:
        return _ANSI16_HEX[idx]
    if idx < 232:
        n = idx - 16
        levels = (0, 95, 135, 175, 215, 255)
        r = levels[(n // 36) % 6]
        g = levels[(n // 6)  % 6]
        b = levels[ n        % 6]
        return f"#{r:02X}{g:02X}{b:02X}"
    v = 8 + 10 * (idx - 232)
    return f"#{v:02X}{v:02X}{v:02X}"


_PALETTE_REF_RE = re.compile(r"^color\(\s*(\d{1,3})\s*\)$", re.IGNORECASE)


def _safe_color_for_write(raw) -> "str | None":
    """Filter a raw colour for a WRITE path (agent `add-feature` /
    `add-features` / `edit-feature` / `set-feature-color`), returning hex or
    None when the value is unusable.

    Wider than `_safe_color_for_picker` on purpose: it also accepts the
    terminal-palette form ``color(N)`` (0..255) and normalises it to the
    equivalent xterm hex. The reader (`list-features`) emits whatever the
    record stores, and a GUI-drawn feature stores a palette ref — so a
    hex-only writer refused the reader's own output, and the natural "read
    the features, write them onto the other record" loop lost exactly the
    GUI-drawn features while succeeding for the `.dna`-imported ones in the
    same batch (agent field report, 2026-09-12). Whatever the reader emits,
    the writer takes.

    Normalising to hex rather than storing the ref verbatim keeps ONE colour
    vocabulary downstream (`.dna` export, SVG/PNG map export, GenBank
    `ApEinfo_fwdcolor`) and makes the round-trip STABLE: the next
    `list-features` reports hex, which writes back byte-identically."""
    if not isinstance(raw, str):
        return None
    raw = raw.strip()
    if not raw:
        return None
    m = _PALETTE_REF_RE.match(raw)
    if m is not None:
        idx = int(m.group(1))
        if 0 <= idx <= 255:
            return _xterm_index_to_hex(idx)
        return None
    return _safe_color_for_picker(raw)


def _check_export_extension(path: Path, allowed: "tuple[str, ...]",
                              fmt: str) -> "str | None":
    """Enforce an extension whitelist on agent export targets. Without
    this an agent can write `/home/user/.bashrc` as GenBank text (which
    starts with `LOCUS` — not executable but visually hostile / footgun-
    y) or write a `.sh` extension that the user later double-clicks by
    accident. Matches the GUI ExportModal's "save as <FMT>" behaviour
    where the user can't pick an arbitrary extension."""
    suffix = path.suffix.lower()
    if suffix in allowed:
        return None
    return (
        f"refusing to write {fmt} to {path.name!r}: extension must be "
        f"one of {allowed}"
    )


def _normalize_collection_name(s: "str | None") -> "str | None":
    """Trim, strip control chars, cap length, reject blank. Returns
    None on empty input so the caller can 400 the request."""
    name = _sanitize_label(s, max_len=_MAX_COLLECTION_NAME_LEN)
    return name or None


# ── Feature-label + note-sanitise pure helpers (moved from hub, Phase D) ────
_FEAT_LABEL_DISPLAY_MAX = 28


_NOTE_CTRL_RE = re.compile(
    r"[\x00-\x08\x0b-\x1f\x7f-\x9f\u2028\u2029\ud800-\udfff]+"
)


def _feat_label_full(feat) -> str:
    """Canonical, UNtruncated feature label — the value the feature data
    model (`PlasmidMap._parse`) stores and that cloning / export / the
    agent API carry forward. Whitespace is collapsed and a generic
    "unnamed protein product; <gene>" note is reduced to <gene>.

    DISPLAY callers truncate to their own width (the map + seq-panel via
    `_feat_decorated_label`, the sidebar via its own `[:14]`); `_feat_label`
    is the `_FEAT_LABEL_DISPLAY_MAX`-char display wrapper. Baking that cap
    in here used to corrupt persisted data — a lifted operon's six genes
    ("…; luxC" … "…; luxG") all collapsed to the identical
    "unnamed protein product; lux" because the gene letter sits at char 29,
    past the cap, so the cloned plasmid stored six indistinguishable CDS
    bars (user-reported)."""
    for q in ("label", "gene", "product", "standard_name", "note", "bound_moiety"):
        if q in feat.qualifiers:
            v = feat.qualifiers[q]
            # Biopython normally wraps qualifier values in a 1+ element
            # list, but malformed GenBank files can produce empty lists
            # or bare strings. Guard both.
            if isinstance(v, list):
                if not v:
                    continue
                s = v[0]
            else:
                s = v
            if not isinstance(s, str):
                continue
            # Collapse whitespace characters (newline, tab, vertical tab)
            # into single spaces so a multi-line /note="…" qualifier
            # doesn't break the sidebar row or clobber the map label.
            # Then drop every remaining control / bidi character: a label
            # is painted straight to the terminal (map, sidebar, sequence
            # lanes), so an ESC in a file's /label was a live escape
            # sequence — `ESC ] 52 ; c ; …` wrote attacker text to the
            # user's clipboard on OSC-52 terminals (audit 2026-10-23).
            # Then strip and fall through if the result is empty.
            s = _CONTROL_CHARS_RE.sub("", " ".join(s.split())).strip()
            if s:
                return _surface_placeholder_gene(s)
    t = getattr(feat, "type", "")
    return _CONTROL_CHARS_RE.sub("", t) if isinstance(t, str) else str(t)


def _feat_label(feat) -> str:
    """Display label: `_feat_label_full` truncated to the map / sidebar
    width cap (`_FEAT_LABEL_DISPLAY_MAX`). Tested at 28 chars by
    `test_real_label_truncates_at_28`."""
    return _feat_label_full(feat)[:_FEAT_LABEL_DISPLAY_MAX]


def _sanitize_note(s: "str | None", *, max_len: int = 8000) -> str:
    """Clean a feature ``/note`` body: strip dangerous control bytes
    (preserves `\\t` and `\\n` so multi-paragraph Markdown survives),
    cap at `max_len` characters, trim trailing whitespace.

    Type-strict like `_sanitize_label` — a JSON dict / int payload
    becomes empty rather than `str()`-coerced. Empty / None / non-
    string input → empty string. The 8 KB cap matches typical
    GenBank ``/note`` conventions and prevents adversarial / accidental
    pasted blobs from bloating `.gb` exports or stalling the Markdown
    parser. Callers split on blank-line paragraphs after sanitizing,
    so the cap applies to the combined note body, not per-line.
    """
    if not isinstance(s, str) or not s:
        return ""
    s = _NOTE_CTRL_RE.sub("", s).rstrip()
    return s[:max_len]


# ── Placeholder-gene helper (completes the _feat_label closure, Phase D) ────
_GENERIC_PRODUCT_PLACEHOLDERS: tuple[str, ...] = (
    "unnamed protein product",
)


def _surface_placeholder_gene(s: str) -> str:
    """Reduce a generic ``"unnamed protein product; luxC"`` placeholder to
    its trailing identifier (``"luxC"``). A bare placeholder with nothing
    meaningful after it is returned unchanged. Case-insensitive match on
    the placeholder; the surfaced remainder keeps its original case."""
    low = s.lower()
    for ph in _GENERIC_PRODUCT_PLACEHOLDERS:
        if low.startswith(ph):
            rest = s[len(ph):].lstrip(" \t;:,-/|")
            return rest if rest else s
    return s


# ── primer3 access: every SpliceCraft call goes through these two ───────────
# primer3-py is not thread-safe, in two separate ways, and an agent request runs
# on its own thread right next to the Textual workers, so both can happen:
#
#  1. Its thermodynamic alignment (`thal` — hairpin, homodimer, heterodimer,
#     3'-end stability, and the same checks Primer3 runs inside
#     `design_primers`) keeps its dynamic-programming tables in C STATIC
#     globals and runs with the GIL RELEASED. Two threads in it at once corrupt
#     each other's tables: six threads mixing hairpin and homodimer calls on
#     60-mers got ~20 % WRONG ΔG back (primer3-py 2.3.1, 2026-09-30), silently.
#  2. The module functions (`primer3.calc_tm(seq, mv_conc=…)`) write their
#     conditions onto ONE shared ThermoAnalysis object and THEN compute, so a
#     thread asking for different conditions in between gets its answer under
#     the other thread's — the moment Tm profiles made per-request conditions
#     possible, that stopped being hypothetical.
#
# Tm (`calc_tm` → oligotm) keeps no C state of its own, so `_p3_tm` needs only
# its own ThermoAnalysis per THREAD, and no lock — which keeps the UI-thread Tm
# readouts from ever waiting behind a background design. The alignment has to
# be serialised: `_p3_thermo` holds `_PRIMER3_LOCK`, as must any direct
# `design_primers` call (`_design_detection_primers`). Both helpers import
# primer3 on EVERY call — a cached module would defeat the tests that hide
# primer3 to exercise the fallbacks — and raise exactly what primer3 raises.
_PRIMER3_LOCK = _threading.RLock()
_P3_TLS = _threading.local()
_P3_THERMO: "list[_Any]" = []          # the lock-guarded alignment instance
# The keywords the module functions take — `primer3.calc_tm` and
# `calc_hairpin` / `calc_homodimer` / `calc_heterodimer` /
# `calc_end_stability`. `ThermoAnalysis.set_thermo_args` swallows ANY keyword
# (`**kwargs`), so a misspelt condition would silently compute under the
# default for it; the module function raised TypeError, and so do these.
_P3_TM_KWARGS = frozenset({
    "mv_conc", "dv_conc", "dntp_conc", "dna_conc", "dmso_conc", "dmso_fact",
    "formamide_conc", "annealing_temp_c", "max_nn_length", "tm_method",
    "salt_corrections_method"})
_P3_THERMO_KWARGS = frozenset({
    "mv_conc", "dv_conc", "dntp_conc", "dna_conc", "temp_c", "max_loop"})


def _p3_check_kwargs(conditions: dict, allowed: frozenset) -> None:
    unknown = sorted(set(conditions) - allowed)
    if unknown:
        raise TypeError(f"unexpected primer3 condition(s): {unknown}")


def _p3_tm(seq: str, **conditions) -> float:
    """primer3's nearest-neighbour Tm (°C) of `seq` under `conditions`
    (primer3 `calc_tm` keywords; any left out take primer3's defaults, reset
    on every call). Thread-safe. Raises ImportError when primer3 is missing,
    ValueError for a non-ACGT base and TypeError for an unknown keyword, like
    `primer3.calc_tm`."""
    _p3_check_kwargs(conditions, _P3_TM_KWARGS)
    from primer3 import thermoanalysis as _ta  # pyright: ignore[reportAttributeAccessIssue]
    inst = getattr(_P3_TLS, "tm", None)
    if inst is None:
        inst = _P3_TLS.tm = _ta.ThermoAnalysis()
    inst.set_thermo_args(**conditions)
    return float(inst.calc_tm(seq))


def _p3_thermo(kind: str, seq1: str, seq2: str = "", *,
               structure: bool = False, **conditions):
    """One primer3 thermodynamic alignment, serialised under `_PRIMER3_LOCK`.
    `kind`: ``hairpin`` / ``homodimer`` (`seq1`), ``heterodimer`` /
    ``end_stability`` (`seq1` against `seq2`; the latter anchors `seq1`'s 3'
    end). Returns primer3's ThermoResult — ΔG in CAL/mol, `.tm` in °C —
    identical to the module function of the same name; `structure=True` also
    fills its `ascii_structure_lines` (hairpin and dimers). Raises ImportError
    when primer3 is missing, RuntimeError when it refuses the input (e.g.
    both strands over 60 nt), ValueError on an unknown `kind` and TypeError
    for an unknown keyword."""
    _p3_check_kwargs(conditions, _P3_THERMO_KWARGS)
    from primer3 import thermoanalysis as _ta  # pyright: ignore[reportAttributeAccessIssue]
    with _PRIMER3_LOCK:
        if not _P3_THERMO:
            _P3_THERMO.append(_ta.ThermoAnalysis())
        inst = _P3_THERMO[0]
        inst.set_thermo_args(**conditions)
        # `.check_exc()` raises primer3's own error (a refused input comes
        # back as a RESULT carrying a message, not an exception) — exactly what
        # the module functions do; without it a refusal read as a number.
        if kind == "hairpin":
            return inst.calc_hairpin(seq1, structure).check_exc()
        if kind == "homodimer":
            return inst.calc_homodimer(seq1, structure).check_exc()
        if kind == "heterodimer":
            return inst.calc_heterodimer(seq1, seq2, structure).check_exc()
        if kind == "end_stability":
            return inst.calc_end_stability(seq1, seq2).check_exc()
    raise ValueError(f"unknown primer3 alignment kind {kind!r}")


# ── Primer-Tm + single-record-pick pure helpers (moved, Phase D) ────────────
# Nearest-neighbour Tm is undefined for a degenerate oligo — primer3 refuses
# any non-ACGT base — but the oligo is really a MIX, and its members' Tms are
# bracketed by the weakest member (every ambiguity resolved to its A/T choice
# where it has one) and the strongest (resolved to G/C). Anneal is set by the
# weakest member, so that is the one number a caller should use. Until
# 2026-09-22 a degenerate oligo fell through to the 2(A+T)+4(G+C) rule and was
# reported as its Tm — ~8-12 °C away from any member's real Tm.
_IUPAC_DEGENERATE = "NRYSWKMBDHV"
_IUPAC_WEAKEST_BASE = str.maketrans(_IUPAC_DEGENERATE, "AATGATATAAA")
_IUPAC_STRONGEST_BASE = str.maketrans(_IUPAC_DEGENERATE, "GGCCTGCGGCG")
_IUPAC_DNA_CHARS = frozenset("ACGT" + _IUPAC_DEGENERATE)


def _degenerate_tm_bracket(seq: str, **conditions) -> "tuple[float, float] | None":
    """``(weakest, strongest)`` nearest-neighbour Tm of the members of a
    DEGENERATE oligo, under primer3's defaults unless ``conditions`` override
    them. ``None`` when ``seq`` is plain ACGT (use the ordinary Tm), carries a
    non-IUPAC character, or primer3 is unavailable / refuses it."""
    s = (seq or "").upper()
    if not s or not (set(s) <= _IUPAC_DNA_CHARS) or set(s) <= set("ACGT"):
        return None
    try:
        lo = _p3_tm(s.translate(_IUPAC_WEAKEST_BASE), **conditions)
        hi = _p3_tm(s.translate(_IUPAC_STRONGEST_BASE), **conditions)
    except (ImportError, OSError, ValueError, RuntimeError, TypeError):
        return None
    return (min(lo, hi), max(lo, hi))


@_functools.lru_cache(maxsize=512)
def _primer_tm_safe(seq: str) -> "float | None":
    """Memoized, defensive primer3 Tm calculation. Returns None if
    primer3 is unavailable, the seq is outside the calc's useful
    range (5..200 bp), or the underlying call raises. Caller
    renders a `—` placeholder for None.

    Cached because `PrimerEditModal._seq_changed` repaints the
    stats line on every keystroke — a user typing/backspacing
    re-hits the same intermediate strings, and the nearest-
    neighbor thermodynamics is the slow part of the path.
    """
    s = (seq or "").upper()
    if not (5 <= len(s) <= 200):
        return None
    try:
        return _p3_tm(s)
    except (ImportError, OSError, ValueError, RuntimeError, TypeError):
        return None


class _MultipleRecordsError(ValueError):
    """A file that holds several records where one was expected. A
    ValueError like every other "cannot load this" answer, so existing
    handlers keep working; its own class so File > Open can tell it apart
    and import the records as a collection instead — without parsing every
    single-record file twice to find out (it used to count the records with
    one full parse, then load with another)."""

    def __init__(self, message: str, count: int):
        super().__init__(message)
        self.count = count


def _pick_single_record(records: list, source: str):
    """Given a list of SeqRecords, return the single one if there's exactly
    one, else raise ValueError with a user-friendly message — a
    `_MultipleRecordsError` when there are several. Used by both NCBI fetch
    and file load so the error text is consistent.
    """
    if not records:
        raise ValueError(
            f"{source} contained no GenBank records. Is it a valid .gb/.gbk file?"
        )
    if len(records) > 1:
        ids = ", ".join(r.id for r in records[:3])
        more = f" (and {len(records) - 3} more)" if len(records) > 3 else ""
        raise _MultipleRecordsError(
            f"{source} contains {len(records)} records — SpliceCraft loads "
            f"one plasmid at a time. Split the file or extract a single "
            f"record first (found: {ids}{more}).",
            len(records),
        )
    return records[0]


# ── Identity-color + path-scrub pure helpers (moved from hub, Phase D) ──────
def _scrub_path(text: str) -> str:
    """Replace home-directory paths with `~` so a snapshot/bundle is
    safe to share without exposing the user's username. Best-effort:
    if `Path.home()` is unset (rare), the input is returned as-is.

    Always returns a string. Multi-platform — handles Linux/Mac
    (`/home/<user>`, `/Users/<user>`) and Windows
    (`C:\\Users\\<user>`, `%USERPROFILE%`).
    """
    if not isinstance(text, str):
        return str(text)
    try:
        home = str(Path.home())
    except (RuntimeError, OSError):
        return text
    if not home:
        return text
    out = text.replace(home, "~")
    # Cross-OS: if the user runs the bundle command on a different
    # filesystem layout from where the log was written (rare but
    # possible: WSL / network home dirs), the literal /home/<user>
    # pattern may still appear. Fall back to a regex scrub.
    try:
        out = re.sub(r"(?:/home|/Users)/[A-Za-z0-9_.\-]+", "~", out)
        # Windows: handle both forward and back slashes.
        out = re.sub(
            r"[A-Za-z]:[\\/]Users[\\/][A-Za-z0-9_.\-]+",
            "~",
            out,
        )
    except re.error:
        pass
    return out


def _identity_pct_color(pct: "float | int | None") -> str:
    """Map an alignment identity percentage to a Rich color name for
    table cells. Tiers picked 2026-05-27 to match the user's
    sequencing-QC color grading:

      * **100.0% (strict)** → ``bright_cyan`` (light blue). No
        rounding-up — a 99.999% identity does NOT promote to light
        blue; only a literal 100.0 from the pairwise aligner counts.
      * **>= 90%** → ``green``
      * **>= 80%** → ``yellow``
      * **>= 51%** → ``dark_orange``
      * **>= 11%** → ``red``
      * **<= 10%** → ``grey50`` (gray; "barely aligned" indicator)
      * Non-numeric / None → ``white`` (neutral; surface raw to avoid
        accidentally implying a quality tier the value doesn't carry)

    Used by `AlignmentManagerModal._repopulate` and
    `VerificationReportModal._add_row`. Pure function — testable
    without spinning up a screen.
    """
    if pct is None:
        return "white"
    try:
        v = float(pct)
    except (TypeError, ValueError):
        return "white"
    # Use `>= 100.0` (strict). pairwise-align computes
    # identity_pct = 100.0 * n_matches / aligned_len, which lands
    # on exactly 100.0 only when n_matches == aligned_len; any
    # mismatch / gap pushes below 100.0 even by a fractional bp,
    # so this guard isn't subject to float drift in practice.
    if v >= 100.0:
        return "bright_cyan"
    if v >= 90.0:
        return "green"
    if v >= 80.0:
        return "yellow"
    if v >= 51.0:
        return "dark_orange"
    if v >= 11.0:
        return "red"
    return "grey50"


# ── Status/fuzzy/gel/feat sanitisers (moved from hub, Phase D) ──────────────
_GEL_ID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._\-]{0,63}$")


_PLASMID_STATUS_VALUES: tuple[str, ...] = (
    "DESIGNING", "CLONING", "SEQUENCING", "VERIFIED", "ERROR",
)


def _fuzzy_match(query: str, name: str) -> bool:
    """Case-insensitive subsequence match: True if every char of `query`
    appears in `name` in order (not necessarily contiguous). Empty query
    matches everything. Used by LibraryPanel's search filter and by
    `_search_collections_library` (cross-collection search).

    Performance: O(len(query) * len(name)) worst case via repeated
    `str.find`. Early-rejects when ``len(query) > len(name)`` (no
    subsequence can be longer than its container) — saves the
    full lower() + scan on huge libraries where most names are
    shorter than a typical fuzzy query. The lower() call is the hot
    spot for very long names; the early reject runs on the original
    strings before any allocation.
    """
    if not query:
        return True
    if not name:
        return False
    # Subsequence membership requires `len(query) <= len(name)`. Skip
    # the lower() + scan entirely when impossible. This is the hot
    # exit on huge libraries where typical names are short and the
    # user's filter has 5+ chars.
    if len(query) > len(name):
        return False
    q, n = query.lower(), name.lower()
    i = 0
    for ch in q:
        i = n.find(ch, i)
        if i < 0:
            return False
        i += 1
    return True


def _sanitize_gel_id(raw: object) -> "str | None":
    """Mirror `_sanitize_experiment_id` — a gel id is filesystem-safe
    (it shows up in tag tokens + JSON path keys + log events).
    Rejects empty / NUL / `..` / `/` / `\\` / >64 chars."""
    if not isinstance(raw, str) or not raw:
        return None
    if "\x00" in raw or ".." in raw or "/" in raw or "\\" in raw:
        return None
    if not _GEL_ID_RE.match(raw):
        return None
    return raw


def _sanitize_feat_type(s: "str | None", *,
                         max_len: int = 50,
                         default: str = "misc_feature") -> str:
    """Clean a GenBank feature-type string. Empty / None / non-string
    input → ``default``. INSDC types are short alpha words with
    underscore — non-strict here (we accept anything printable) since
    users may legitimately add custom types not in the curated list."""
    if not isinstance(s, str) or not s:
        return default
    s = _CONTROL_CHARS_RE.sub("", s).strip()
    return (s or default)[:max_len]


def _sanitize_plasmid_status(s) -> str:
    """Type-strict acceptance of the four canonical workflow status
    strings. Anything else — including None, empty string, dicts,
    leading/trailing whitespace variants of recognised values, or
    case mismatches — collapses to empty (the "no status" sentinel).

    Strict matching is intentional: a hand-edited library JSON with
    `"status": "Designing"` (mixed case) silently degrades to no
    status rather than being normalised, because we want the on-
    disk value to round-trip through this function exactly. Callers
    that want lenient parsing should upper-case + strip themselves
    before passing through.
    """
    if not isinstance(s, str):
        return ""
    return s if s in _PLASMID_STATUS_VALUES else ""


# ── Group-member validation (moved from hub, Phase D) ──────────────────────
_MAX_GROUP_MEMBERS = 64


_MAX_GROUP_LABEL_LEN = 200


_MAX_GROUP_COLOR_LEN = 32


def _validate_group_members(
    members: list,
    sequence_len: int,
) -> "list[dict]":
    """Normalise + validate a group entry's `members` list. Returns
    a fresh list of well-formed member dicts in `rel_start` order
    (stable sort, so duplicate-start members preserve input order).

    Raises `ValueError` for unrecoverable shape errors so the save
    / load paths surface a clear error to the user rather than
    persisting a half-broken entry that later trips the annotate
    path with a NoneType / KeyError deep in the rendering call
    stack.

    Validation rules:
      * `members` must be a non-empty list of dicts.
      * Each member needs int `rel_start`, `rel_end` with
        `0 <= rel_start < rel_end <= sequence_len`. The closed-open
        half-interval matches the existing single-feature
        convention used by `_annotate_with_feature_impl`.
      * `feature_type` defaults to `"misc_feature"` if missing /
        empty (matches `_annotate_with_feature_impl`).
      * `strand` defaults to 1, clamped to `{-1, 0, 1, 2}`.
      * `color` defaults to `None` (Auto / palette fallback);
        non-hex strings are passed through unmodified for
        forward-compat (Rich may accept named colours).
      * `qualifiers` defaults to `{}`; non-dict values are
        replaced with `{}` rather than raising.
      * `label` defaults to `""`; non-str values are stringified.
      * `description` defaults to `""`; same coercion.

    Members CAN overlap (rare but legitimate — e.g. a parent CDS
    with a sub-feature like an active site marker) and CAN leave
    gaps (= unannotated bases inside the group's sequence). The
    validator deliberately does NOT enforce tiling so the user
    can model real biology."""
    if not isinstance(members, list) or not members:
        raise ValueError(
            "group entry must have a non-empty `members` list"
        )
    if len(members) > _MAX_GROUP_MEMBERS:
        # Hardening (2026-05-26): defends against pasted JSON /
        # textarea content with thousands of rows. A real Golden
        # Gate adapter has 4 members; biology rarely exceeds 8.
        # `_MAX_GROUP_MEMBERS = 64` leaves comfortable headroom.
        raise ValueError(
            f"too many members ({len(members)} > "
            f"{_MAX_GROUP_MEMBERS}) — split into multiple groups "
            "or raise `_MAX_GROUP_MEMBERS` if you really need "
            "this many sub-features"
        )
    if not isinstance(sequence_len, int) or sequence_len < 1:
        raise ValueError(
            f"group sequence_len must be a positive int "
            f"(got {sequence_len!r})"
        )
    out: list[dict] = []
    for i, m in enumerate(members):
        if not isinstance(m, dict):
            raise ValueError(
                f"member {i} must be a dict (got {type(m).__name__})"
            )
        rs_raw = m.get("rel_start")
        re_raw = m.get("rel_end")
        if rs_raw is None or re_raw is None:
            raise ValueError(
                f"member {i}: rel_start / rel_end must be ints "
                f"(missing)"
            )
        try:
            rs = int(rs_raw)
            re = int(re_raw)
        except (TypeError, ValueError) as exc:
            raise ValueError(
                f"member {i}: rel_start / rel_end must be ints "
                f"({exc})"
            )
        if not (0 <= rs < re <= sequence_len):
            raise ValueError(
                f"member {i}: rel_start={rs}, rel_end={re} not in "
                f"[0, {sequence_len}] half-open"
            )
        raw_strand = m.get("strand", 1)
        try:
            strand = int(raw_strand)
        except (TypeError, ValueError):
            strand = 1
        if strand not in (-1, 0, 1, 2):
            strand = 1
        # Sweep #29 hardening (2026-05-26): every user-supplied
        # string field is scrubbed of control chars + length-
        # capped. Paste of a binary blob or ANSI-escape-laden
        # text can't smuggle escape sequences into Rich Text /
        # `.gb` qualifier values via the group library route.
        raw_ftype = m.get("feature_type") or ""
        if not isinstance(raw_ftype, str):
            raw_ftype = str(raw_ftype) if raw_ftype is not None else ""
        ftype = _sanitize_feat_type(raw_ftype) or "misc_feature"
        color = m.get("color")
        if not isinstance(color, str):
            color = None
        else:
            color = _CONTROL_CHARS_RE.sub("", color).strip()
            if not color:
                color = None
            elif len(color) > _MAX_GROUP_COLOR_LEN:
                # Suspiciously long "colour" → drop, palette
                # fallback applies at render time.
                color = None
        raw_label = m.get("label")
        if not isinstance(raw_label, str):
            raw_label = str(raw_label) if raw_label is not None else ""
        label = _sanitize_label(raw_label, max_len=_MAX_GROUP_LABEL_LEN)
        raw_desc = m.get("description")
        if not isinstance(raw_desc, str):
            raw_desc = str(raw_desc) if raw_desc is not None else ""
        desc = _sanitize_note(raw_desc)
        quals = m.get("qualifiers")
        if not isinstance(quals, dict):
            quals = {}
        # Sanitize qualifier values too — they round-trip to
        # `.gb` exports, so a control char in a value would
        # corrupt the file. Keys are not user-input in practice
        # (they come from GenBank spec / the library JSON)
        # but we cap their length defensively.
        clean_quals: dict = {}
        for qk, qv in quals.items():
            if not isinstance(qk, str):
                continue
            qk_clean = _CONTROL_CHARS_RE.sub("", qk).strip()
            if not qk_clean or len(qk_clean) > 64:
                continue
            if isinstance(qv, (list, tuple)):
                clean_vals = []
                for v in qv:
                    if isinstance(v, str):
                        cv = _CONTROL_CHARS_RE.sub("", v)
                        if len(cv) > 8192:
                            cv = cv[:8192]
                        clean_vals.append(cv)
                clean_quals[qk_clean] = clean_vals
            elif isinstance(qv, str):
                cv = _CONTROL_CHARS_RE.sub("", qv)
                if len(cv) > 8192:
                    cv = cv[:8192]
                clean_quals[qk_clean] = [cv]
        out.append({
            "rel_start":    rs,
            "rel_end":      re,
            "feature_type": ftype,
            "label":        label,
            "color":        color,
            "strand":       strand,
            "qualifiers":   clean_quals,
            "description":  desc,
        })
    out.sort(key=lambda m: (m["rel_start"], m["rel_end"]))
    return out


# ── Markdown-escape + circular-topology pure helpers (moved, Phase D) ───────
def _gb_text_is_circular(gb_text: "str | None") -> bool:
    """Cheap topology read from a GenBank record's LOCUS line, for the
    origin-history helpers. Returns False only when the LOCUS line
    explicitly says ``linear`` (PCR amplicons, synthesis fragments);
    defaults to circular for the common plasmid case + unmarked text.

    Topology is a LOCUS FIELD, so it is matched as a whole token — a
    substring test also matched the plasmid's own NAME, and an entry called
    `pLinear2` (or `pUC19-linearized`) reported itself linear, which turns
    the origin-wrap scan off (sacred #6) and mis-draws every primer that
    binds across the origin. `_topology_from_gb_text` (record L1) is the same
    rule; this one stays here because L0 cannot import L1."""
    if not gb_text:
        return True
    return _locus_topology(gb_text) != "linear"


def _locus_topology(gb_text) -> "str | None":
    """``"linear"`` / ``"circular"`` as the LOCUS line's TOPOLOGY FIELD says,
    or None when there is no LOCUS line or no such field.

    The field follows the length unit — ``LOCUS <name> <len> bp <mol>
    <topology> <division> <date>`` — so only tokens AFTER the unit are read.
    Reading every token on the line let the NAME answer: a plasmid called
    `linear` (or `Circular`) set its own topology (audit 2026-09-22, FM11).
    One rule for `_gb_text_is_circular` here and record L1's
    `_topology_from_gb_text`."""
    if not isinstance(gb_text, str) or not gb_text:
        return None
    line = gb_text[:200].lstrip().split("\n", 1)[0]
    if line[:5].upper() != "LOCUS":
        return None
    low = [t.lower() for t in line.split()]
    # The unit is never the keyword or the name (indices 0 and 1).
    unit = next((i for i, t in enumerate(low) if i >= 2
                 and t in ("bp", "aa", "rc")), None)
    tail = low[unit + 1:] if unit is not None else low[2:]
    if "linear" in tail:
        return "linear"
    if "circular" in tail:
        return "circular"
    return None


def _esc_md(s: str) -> str:
    """Local helper — escape markup metachars so a hostile / odd file path
    or error string can't inject styling into Static updates in this modal.
    `_markup_escape`, not `rich.markup.escape`, which leaves Textual's
    `[$var]` tags alone."""
    return _markup_escape(s)


def _now_iso() -> str:
    """ISO-8601 timestamp with local-timezone offset, e.g.
    `2026-05-18T14:30:00-07:00`. Used for entry `created_at` /
    `updated_at`. Timezone-aware so a user roaming across timezones
    still gets unambiguous timestamps."""
    return _datetime.now().astimezone().isoformat(timespec="seconds")


# ── Feature-type default colours (relocated from widgets, fileio .dna prereq) ──
# Pure data: feature_type -> hex colour. Read by widgets `_resolve_feature_color`,
# a feature-colour modal, and the .dna writer's feature-packet builder. Lives at
# L0 so the L2 fileio .dna codec can reach it without an upward widgets import.
_DEFAULT_TYPE_COLORS: dict[str, str] = {
    "CDS":             "#FFA500",
    "gene":            "#FFD700",
    "mRNA":            "#FFA07A",
    "tRNA":            "#FF69B4",
    "rRNA":            "#FF1493",
    "ncRNA":           "#DA70D6",
    "misc_RNA":        "#BA55D3",
    "promoter":        "#00CED1",
    "terminator":      "#DC143C",
    "RBS":             "#00FF7F",
    "polyA_signal":    "#FF6347",
    "regulatory":      "#7FFFD4",
    "5'UTR":           "#87CEEB",
    "3'UTR":           "#4682B4",
    "intron":          "#A9A9A9",
    "exon":            "#90EE90",
    "operon":          "#DDA0DD",
    "primer_bind":     "#00BFFF",
    "protein_bind":    "#F08080",
    "misc_binding":    "#FF8C00",
    "repeat_region":   "#CD853F",
    "LTR":             "#8B4513",
    "mobile_element":  "#8B008B",
    "rep_origin":      "#9370DB",
    "oriT":            "#BA55D3",
    "sig_peptide":     "#ADFF2F",
    "mat_peptide":     "#9ACD32",
    "transit_peptide": "#7CFC00",
    "propeptide":      "#6B8E23",
    "misc_feature":    "#20B2AA",
    "misc_recomb":     "#48D1CC",
    "stem_loop":       "#FF4500",
    "variation":       "#800080",
}


# ── XML-security parse primitive (relocated from hub, [PIT-19]) ──────────────
# Pure stdlib (lazy io + xml.etree). Defangs billion-laughs / XXE / deep-nesting.
# Shared by NCBI fetch, BLAST XML, .dna history XML — an L0 security leaf.
def _safe_xml_parse(xml_data: str, *, allow_dtd: bool = False):
    """Parse XML with defense against billion-laughs / XXE tricks.

    Python's stdlib ET (expat) already refuses to fetch external entities
    since 3.7.1, so the remaining attack surface is DTD-declared entity
    expansion. Pre-fix we substring-matched `<!doctype` / `<!entity` only
    in the FIRST 4096 chars — exploitable with a long whitespace /
    comment prefix that pushes the DOCTYPE past the window.

    Replaced with a streaming prologue scan: skip leading whitespace +
    comments + processing instructions and inspect the first non-trivial
    declaration. If it's a DOCTYPE / ENTITY, refuse before handing to
    expat. NCBI / Kazusa / .dna history XML have no legitimate DTD, so
    this never false-positives.

    ``allow_dtd=True`` opts a caller into permitting an **external** DTD
    reference — e.g. NCBI BLAST's ``FORMAT_TYPE=XML`` output, which opens
    with ``<!DOCTYPE BlastOutput PUBLIC ... NCBI_BlastOutput.dtd>``. A
    standalone ``<!ENTITY>`` and any DOCTYPE carrying an internal subset
    (``[ … ]`` — where billion-laughs entity definitions live) are still
    refused. expat never fetches the external DTD (no network since
    3.7.1) and there are no entities to expand, so this stays XXE-safe.
    Default ``False`` keeps every existing caller's strict behaviour.
    """
    import io
    import xml.etree.ElementTree as ET
    # Streaming prologue scan: advance past whitespace, comments, and
    # processing instructions to find the first non-trivial declaration.
    i = 0
    n = len(xml_data)
    while i < n:
        c = xml_data[i]
        # U+FEFF too: a BOM-prefixed document skipped straight past this
        # prologue scan and reached expat with its DOCTYPE intact, so the
        # DTD/ENTITY refusal below never ran. `_CONTROL_CHARS_RE` in this
        # same module already treats U+FEFF as a control character — the
        # two sanitisers had drifted.
        if c in " \t\r\n\ufeff":
            i += 1
            continue
        # Comment: <!-- ... -->
        if xml_data.startswith("<!--", i):
            end = xml_data.find("-->", i + 4)
            if end == -1:
                # Unterminated comment — defer to expat for the parse
                # error so the user sees the proper diagnostic.
                break
            i = end + 3
            continue
        # Processing instruction: <?xml version="1.0"?> etc.
        if xml_data.startswith("<?", i):
            end = xml_data.find("?>", i + 2)
            if end == -1:
                break
            i = end + 2
            continue
        # DOCTYPE / ENTITY declaration — refuse (or, with allow_dtd, permit
        # only an external-DTD reference). Case-insensitive check on the
        # next ~16 chars (case-folding the WHOLE document is expensive on
        # multi-MB inputs).
        head = xml_data[i:i + 16].lower()
        if head.startswith("<!entity"):
            raise ET.ParseError(
                "XML contains a standalone ENTITY declaration — refusing"
            )
        if head.startswith("<!doctype"):
            if not allow_dtd:
                raise ET.ParseError(
                    "XML contains DTD/ENTITY — refusing to parse"
                )
            # Permit an external-DTD reference but refuse any internal
            # subset (`[ … ]`), which is where entity-expansion attacks live.
            # Find the DOCTYPE's terminating `>` QUOTE-AWARELY: a SYSTEM/PUBLIC
            # literal can legally contain a `>` (e.g. `SYSTEM "a>b"`), so a naive
            # first-`>` scan would stop INSIDE the literal and miss a trailing
            # `[ … ]` subset — a billion-laughs bypass. Walk char-by-char,
            # skipping quoted spans, and stop at the first UNquoted `[` (subset →
            # refuse) or `>` (clean external ref → skip past it).
            j = i + len("<!doctype")
            quote = ""
            close = -1
            saw_bracket = False
            n_xml = len(xml_data)
            while j < n_xml:
                ch = xml_data[j]
                if quote:
                    if ch == quote:
                        quote = ""
                elif ch in ("'", '"'):
                    quote = ch
                elif ch == "[":
                    saw_bracket = True
                    break
                elif ch == ">":
                    close = j
                    break
                j += 1
            if saw_bracket:
                raise ET.ParseError(
                    "XML DOCTYPE has an internal subset — refusing to parse"
                )
            if close == -1:
                break  # malformed / unterminated — let expat surface it
            i = close + 1
            continue
        # Reached a normal start tag — safe to hand off to expat.
        break
    # 2026-05-27 (audit-3 M6): cap nesting depth via iterparse so a
    # 10k-deep `<Node><Node>...</Node></Node>` chain can't blow the
    # Python stack in downstream consumers (HistoryTree walkers,
    # qualifier readers). 256 levels is more than any legitimate
    # plasmid annotation tree ever produces.
    #
    # Parse ONCE: iterparse builds the tree while we check depth, so we capture
    # and RETURN its root instead of re-running `ET.fromstring` over the same
    # document. The old form parsed twice — a full iterparse tree for the depth
    # scan, then a second full `fromstring` build — doubling CPU and peak memory
    # on multi-MB XML (the amplifier behind the .dna packet-parse OOM).
    # 500 (the depth the HISTORY MODEL accepts, `_HISTORY_NODE_MAX_DEPTH`) plus
    # room for the document's own wrapper elements. A `.dna` construction history
    # nests ONE level per save, so a 256 ceiling refused the whole document after
    # ~254 saves — the provenance of the most-worked-on plasmids, the ones most
    # worth keeping, was exactly what stopped loading (audit 2026-09-22). The
    # guard is about BOUNDEDNESS, not this particular number, and the walk here
    # is iterative (`iterparse`), so raising the ceiling costs no stack.
    _MAX_DEPTH = 600
    depth = 0
    root = None
    for event, elem in ET.iterparse(
            io.StringIO(xml_data), events=("start", "end"),
    ):
        if event == "start":
            depth += 1
            if depth > _MAX_DEPTH:
                raise ET.ParseError(
                    f"XML nesting exceeds {_MAX_DEPTH} levels "
                    f"(unbounded recursion guard)"
                )
        else:  # "end"
            depth -= 1
            if depth == 0:
                root = elem   # the document root's end event fires last
    if root is None:
        # Empty / element-less input — defer to fromstring for the canonical
        # "no element found" ParseError so callers see the same diagnostic.
        return ET.fromstring(xml_data)
    return root


# ── Windows-reserved-filename guard (relocated from hub, blob/export prereq) ──
# Shared by every sanitiser that emits an on-disk filename (_dna_sidecar_path
# in fileio, _safe_export_filename + _safe_snapshot_token in the hub) — an L0
# filename-safety leaf so the L2 blob store can reach it without importing up.
# Windows reserved device names (case-insensitive). NTFS refuses to
# open any file whose stem matches one of these, so every sanitiser
# that produces an on-disk filename must rewrite a matching stem.
# Hoisted to module scope so the three sanitisers (`_dna_sidecar_path`,
# `_safe_export_filename`, `_safe_snapshot_token`) share one set and a
# new sanitiser added later can't accidentally drift to a stale list.
_WIN_RESERVED_FILENAMES: frozenset = frozenset({
    "con", "prn", "aux", "nul",
    *(f"com{i}" for i in range(1, 10)),
    *(f"lpt{i}" for i in range(1, 10)),
})


def _is_windows_reserved_stem(name: str) -> bool:
    """True if `name`'s first dot-separated segment is a Windows
    reserved device name (CON, PRN, AUX, NUL, COM1-9, LPT1-9). Case-
    insensitive; matches the Win32 namespace rules."""
    if not name:
        return False
    return name.split(".")[0].lower() in _WIN_RESERVED_FILENAMES


def _strip_fasta_headers(text: str) -> str:
    """Drop FASTA header lines (lines whose first non-whitespace char is
    ``>``) so a paste of a ``>id\\nATG…`` blob becomes just the body.
    Preserves the rest of the text — `_detect_query_program` then
    handles whitespace + alphabet.

    Tolerant to leading whitespace on the header so a copy-pasted
    FASTA from a wrapped editor or e-mail still gets cleaned. A line
    that's just ``>`` with nothing after it is also dropped (defends
    against misformatted multi-FASTA pastes).
    """
    if ">" not in (text or ""):
        return text or ""
    out = []
    for line in (text or "").splitlines():
        if line.lstrip().startswith(">"):
            continue
        out.append(line)
    return "\n".join(out)


# ── Single time source (INV-78, sweep #27) ────────────────────────────
# Every wall-clock and monotonic-clock read in the codebase routes through
# these two helpers (relocated here from the hub during the modularization so
# the siblings can import them at L0 instead of calling them bare on the hub).
# Reasons: (1) a monkeypatch on `_now` / `_monotonic` covers every callsite at
# once; (2) `_now()` is always tz-aware, avoiding silent DST off-by-hours bugs;
# (3) a future "freeze the clock for this transaction" need lands in one place.
def _iso_instant(stamp: object) -> float:
    """POSIX seconds for an ISO-8601 stamp — the key to ORDER stamps by time.

    `_now_iso` writes the local UTC offset, so as STRINGS stamps sort by wall
    clock rather than by time: across a DST fall-back `01:10-05:00` (the
    later edit) sorts before `01:30-04:00`, and a notebook kept while
    travelling interleaves its time zones. A stamp without an offset (older
    files) is read as local time; one that does not parse sorts oldest."""
    if not isinstance(stamp, str) or not stamp.strip():
        return float("-inf")
    s = stamp.strip()
    if s[-1:] in ("Z", "z"):             # `fromisoformat` takes it from 3.11
        s = s[:-1] + "+00:00"
    try:
        return _datetime.fromisoformat(s).timestamp()
    except (ValueError, OverflowError, OSError):
        return float("-inf")


def _now() -> _datetime:
    """Current wall-clock as a tz-aware datetime in the user's local
    zone. Use this everywhere instead of `datetime.now()`."""
    return _datetime.now().astimezone()


def _monotonic() -> float:
    """Monotonic clock reading in seconds. Use for elapsed-time
    measurements; `_now()` for absolute timestamps."""
    return _time_mod.monotonic()


# ── Citation metadata (Zenodo DOI) ────────────────────────────────────
# SpliceCraft is archived on Zenodo: every GitHub Release is snapshotted and
# stamped with its own version DOI, and one CONCEPT DOI (below) always resolves
# to the newest archived version. The concept DOI is what a paper should cite
# when the exact version doesn't matter; `--citation` prints the running
# version alongside it so a methods section can be precise.
#
# This is the CONCEPT DOI, minted with the first archived release (v1.2.53,
# 2026-08-15) and shared by every version since; the per-version DOIs sit one
# id higher and upward (v1.2.53 is 10.5281/zenodo.21960401) and are listed on
# the record. The formatters below fall back to the GitHub URL when this is
# empty rather than printing a placeholder that looks like a real identifier.
# tests/test_citation.py enforces that README.md, CITATION.cff, and
# docs/citation.md all carry the SAME string (all-or-nothing — a half-wired
# DOI can't ship).
_ZENODO_CONCEPT_DOI = "10.5281/zenodo.21960400"

# GitHub's numeric repository id for Binomica-Labs/SpliceCraft. Zenodo's badge
# endpoints are keyed on it (`zenodo.org/badge/<id>.svg` renders the badge,
# `zenodo.org/badge/latestdoi/<id>` 302s to the newest version DOI), which is
# how the README badge can be wired up before any DOI exists.
_ZENODO_GITHUB_REPO_ID = "1190666059"

_CITATION_TITLE = (
    "SpliceCraft: a terminal-native plasmid workbench for molecular cloning"
)
# BibTeX styles that title-case (plain / unsrt / abbrv run the title through
# `"t" change.case$`) lowercase every letter but the first, rendering
# "SpliceCraft" as "Splicecraft" in the bibliography. Wrapping the program name
# in its own brace group pins the capitalisation; the braces themselves do not
# render. Derived from the title above so the two can never drift.
_CITATION_TITLE_BIBTEX = _CITATION_TITLE.replace("SpliceCraft", "{SpliceCraft}", 1)

_CITATION_AUTHOR_APA = "Cocioba, S."
_CITATION_AUTHOR_BIBTEX = "Cocioba, Sebastian"
_CITATION_REPO_URL = "https://github.com/Binomica-Labs/SpliceCraft"


def _citation_doi_url() -> str:
    """Resolver URL for the concept DOI, or "" when none is minted yet."""
    return f"https://doi.org/{_ZENODO_CONCEPT_DOI}" if _ZENODO_CONCEPT_DOI else ""


def _citation_year(released: str) -> str:
    """Publication year for a citation, taken from a ``YYYY-MM-DD`` release
    date. Falls back to the current year when the stamp is missing or
    malformed — a citation with a wrong-ish year still resolves; one with a
    crashed formatter doesn't."""
    # `str(...)` so a caller handing over a `date` (or anything else with a
    # sane `__str__`) degrades to the fallback instead of raising mid-citation.
    # ASCII-only: `"\u0662\u0660\u0662\u0666".isdigit()` is True, and a year in
    # Arabic-Indic digits would sail into a bibliography unnoticed.
    head = str(released or "").strip()[:4]
    if len(head) == 4 and head.isascii() and head.isdigit():
        return head
    return str(_now().year)


def _citation_apa(version: str, released: str) -> str:
    """One-line APA-7 software reference for *version*."""
    where = _citation_doi_url() or _CITATION_REPO_URL
    publisher = "Zenodo. " if _ZENODO_CONCEPT_DOI else ""
    return (
        f"{_CITATION_AUTHOR_APA} ({_citation_year(released)}). "
        f"{_CITATION_TITLE} (Version {version}) [Computer software]. "
        f"{publisher}{where}"
    )


def _citation_bibtex(version: str, released: str) -> str:
    """BibTeX ``@software`` entry for *version*."""
    lines = [
        "@software{splicecraft,",
        f"  author    = {{{_CITATION_AUTHOR_BIBTEX}}},",
        f"  title     = {{{_CITATION_TITLE_BIBTEX}}},",
        f"  version   = {{{version}}},",
        f"  year      = {{{_citation_year(released)}}},",
    ]
    if _ZENODO_CONCEPT_DOI:
        lines.append("  publisher = {Zenodo},")
        lines.append(f"  doi       = {{{_ZENODO_CONCEPT_DOI}}},")
        lines.append(f"  url       = {{{_citation_doi_url()}}}")
    else:
        lines.append("  publisher = {GitHub},")
        lines.append(f"  url       = {{{_CITATION_REPO_URL}}}")
    lines.append("}")
    return "\n".join(lines)


def _citation_text(version: str, released: str) -> str:
    """The full block printed by ``splicecraft --citation`` and shown in the
    in-app help: a plain-text APA reference plus a BibTeX entry, both pinned to
    the version that is actually running."""
    out = [
        f"SpliceCraft {version} — how to cite",
        "",
        _citation_apa(version, released),
        "",
        _citation_bibtex(version, released),
        "",
    ]
    if _ZENODO_CONCEPT_DOI:
        out.append(
            f"The DOI above ({_ZENODO_CONCEPT_DOI}) is the concept DOI and always "
            f"resolves to the\nnewest release. To cite this exact version instead, "
            f"open the record and pick\nv{version} from its version list."
        )
    else:
        out.append(
            "A Zenodo DOI is being minted for the next release; until then cite "
            "the\nrepository URL above."
        )
    return "\n".join(out)


# ── INSDC 7-bit ASCII transliteration (GenBank / EMBL file export) ───────────
#
# GenBank and EMBL flat files are 7-bit ASCII: the INSDC Feature Table
# definition fixes the legal character set for free text, and NCBI's own
# submission tooling rejects anything outside it. SpliceCraft's *storage*
# (JSON + the `gb_text` blob) is UTF-8 and must stay that way — a note the
# user typed as "grow at 37 °C" should read back exactly like that in the
# app. But the moment that record becomes a `.gb` / `.embl` FILE for another
# tool, every non-ASCII byte is a liability: a reader that opens the file as
# ASCII or Latin-1 either throws or silently mangles the text, and a
# fixed-column reader miscounts the 80-character line (UTF-8 spends 2-4 bytes
# on one character).
#
# Real, not hypothetical: the `.dna` files in `tests/` carry a `®` in a
# feature note, straight from the commercial editor that wrote them.
#
# So the export path transliterates. `_ASCII_SUBSTITUTIONS` covers the symbols
# that actually show up in molecular-biology annotation (µ, °, ±, Greek letters
# used for gene/protein names, the typographic dashes and quotes every word
# processor inserts); everything else goes through NFKD decomposition (which
# turns "é" into "e" + a combining accent, then drops the accent) and, failing
# that, becomes "?" so the loss is VISIBLE rather than silent.
_ASCII_SUBSTITUTIONS: dict = {
    "µ": "u", "μ": "u",           # micro sign / Greek mu
    "°": " deg ", "±": "+/-",
    "×": "x", "÷": "/",
    "–": "-", "—": "-", "−": "-",   # en/em dash, minus
    "‘": "'", "’": "'", "‚": "'",
    "“": '"', "”": '"', "„": '"',
    "…": "...", "•": "*", "·": ".",
    "®": "(R)", "©": "(C)", "™": "(TM)",
    "½": "1/2", "¼": "1/4", "¾": "3/4",
    "′": "'", "″": '"',           # prime / double prime (5', 3')
    " ": " ", " ": " ", " ": " ", "​": "",
    "→": "->", "←": "<-", "⇒": "=>",
    "≤": "<=", "≥": ">=", "≠": "!=", "≈": "~",
    "Α": "Alpha", "α": "alpha", "Β": "Beta", "β": "beta",
    "Γ": "Gamma", "γ": "gamma", "Δ": "Delta", "δ": "delta",
    "Ε": "Epsilon", "ε": "epsilon", "Ζ": "Zeta", "ζ": "zeta",
    "Η": "Eta", "η": "eta", "Θ": "Theta", "θ": "theta",
    "Ι": "Iota", "ι": "iota", "Κ": "Kappa", "κ": "kappa",
    "Λ": "Lambda", "λ": "lambda", "Μ": "Mu",
    "Ν": "Nu", "ν": "nu", "Ξ": "Xi", "ξ": "xi",
    "Π": "Pi", "π": "pi", "Ρ": "Rho", "ρ": "rho",
    "Σ": "Sigma", "σ": "sigma", "ς": "sigma",
    "Τ": "Tau", "τ": "tau", "Φ": "Phi", "φ": "phi",
    "Χ": "Chi", "χ": "chi", "Ψ": "Psi", "ψ": "psi",
    "Ω": "Omega", "ω": "omega",
}


def _to_ascii_text(s: object) -> str:
    """Transliterate *s* to the 7-bit ASCII an INSDC flat file may carry.

    Also folds TAB / CR / other C0 control characters to a space — a literal
    tab inside a GenBank qualifier value is off-spec and breaks any reader
    that counts columns.

    Idempotent, and a no-op (returns the input unchanged) for text that is
    already plain ASCII, which is the overwhelmingly common case. Non-string
    input is coerced with ``str()`` so a caller mapping over mixed qualifier
    values never has to pre-check.
    """
    if not isinstance(s, str):
        s = "" if s is None else str(s)
    if s.isascii() and not any(c < " " or c == "\x7f" for c in s):
        return s
    import unicodedata as _ud
    out: list = []
    # A few substitutions pad themselves with spaces so they read as words
    # ("°" -> " deg "). When the text already had a space on that side, the
    # padding would double it — "37 °C" becoming "37  deg C". Collapse only
    # the space the substitution itself introduced; spacing the user typed
    # elsewhere is left exactly as it is.
    pad_pending = False

    def _emit(chunk: str) -> None:
        nonlocal pad_pending
        if pad_pending and chunk.startswith(" "):
            chunk = chunk.lstrip(" ")
        elif chunk.startswith(" ") and out and out[-1].endswith(" "):
            chunk = chunk.lstrip(" ")
        if chunk:
            out.append(chunk)
            pad_pending = chunk.endswith(" ")

    for ch in s:
        if ch == "\n":
            # Preserved: `_split_multiline_qualifiers` turns a newline into
            # separate qualifier entries BEFORE serialisation, so a newline
            # surviving to here means the caller wants it kept (e.g. the
            # COMMENT block, which the writer re-wraps itself).
            out.append(ch)
            pad_pending = False
            continue
        if ch < " " or ch == "\x7f":
            _emit(" ")
            continue
        if ch.isascii():
            _emit(ch)
            continue
        sub = _ASCII_SUBSTITUTIONS.get(ch)
        if sub is not None:
            _emit(sub)
            continue
        folded = _ud.normalize("NFKD", ch)
        folded = "".join(c for c in folded if not _ud.combining(c))
        folded = folded.encode("ascii", "ignore").decode("ascii")
        _emit(folded if folded else "?")
    return "".join(out)


def _variant_group_key(v: dict) -> tuple:
    """The key two reads' variants must share to count as the SAME variant.

    Uses the left-normalised position when there is one, so a deletion an
    aligner placed at three different offsets inside one homopolymer groups as
    one event with three reads behind it rather than three events with one each.
    """
    if not isinstance(v, dict):
        return ("?", 0, "", "")
    kind = str(v.get("type") or "")
    if "norm_pos" in v:
        return (kind, int(v.get("norm_pos") or 0),
                str(v.get("norm_ref") or ""), str(v.get("norm_alt") or ""))
    return (kind, int(v.get("target_pos") or 0),
            str(v.get("ref") or ""), str(v.get("alt") or ""))
