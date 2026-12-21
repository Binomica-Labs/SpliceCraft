"""splicecraft_babs — the BABS chat engine (L1).

Pure, app-free core for the in-app **BABS** chat tab: a faithful reimplementation
of the Babs terminal-chat UX (persona, streaming answers, ``<think>``-stripping,
markdown-lite rendering, the ❤ context lifebar, slash commands) talking
**directly to a local Ollama server over stdlib HTTP** — no ``ollama`` /
``chromadb`` dependency — plus a model browser that lists installed Ollama
models, searches the HuggingFace Hub (GGUF) and pulls a chosen model on demand.

Why a sibling, not hub code: every network / protocol / markdown helper here is
app-free and unit-testable in isolation. The Textual UI (``BabsScreen`` + the
model-picker modal) stays hub-side because it is app-coupled (``push_screen``,
workers, ``call_from_thread``). This module imports only L0 siblings
(``net`` / ``util`` / ``logging`` / ``state``) and never reaches the hub.

SECURITY / hardening
--------------------
* Ollama is a **local** service (default ``127.0.0.1:11434``), so its calls
  deliberately bypass the public-host SSRF assertion in ``splicecraft_net``
  (which *refuses* loopback). They are still bounded on every axis: explicit
  connect/read timeouts, a hard response-size cap, a per-line cap and a total
  cap on streamed NDJSON, and a cooperative cancel ``Event``.
* The HuggingFace search is a **public** fetch and therefore goes through the
  shared hardened opener (``_build_hardened_url_opener``) — same SSRF / redirect
  / size discipline as every other outbound SpliceCraft fetch.
* The whole feature is gated OFF in web-demo mode at the screen level
  (``_demo_web_refuse``), so none of these sockets open on the public demo.
* No data-dir writes happen here — the engine is read/compute/network only.
"""
from __future__ import annotations

import functools
import http.client
import io
import json
import math
import os
import re
import sys
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime as _datetime, timezone as _timezone

from splicecraft_util import _markup_escape as _rich_escape
from splicecraft_util import _now as _util_now

import splicecraft_logging as _logging
import splicecraft_net as _net
import splicecraft_state as _state

_log = _logging._log


# ── Defaults / tunables ────────────────────────────────────────────────────────
# Mirror Babs' bb_config defaults so a user who knows Babs feels at home: same
# model floor, same deterministic temperature, same generous num_ctx.
DEFAULT_OLLAMA_HOST = "http://127.0.0.1:11434"
DEFAULT_CHAT_MODEL = "qwen2.5:7b"   # == bb_config.CHAT_MODEL default
DEFAULT_NUM_CTX = 4096              # == bb_config.ANSWER_NUM_CTX default
# Conservative ceiling when AUTO-sizing num_ctx to a model's real window: lift
# the working window above the 4096 floor (so the ❤ lifebar and chat memory
# reflect a large-context model) without requesting a giant KV cache that could
# balloon RAM on modest hardware.
MAX_AUTO_NUM_CTX = 16384
DEFAULT_TEMP = 0.0                  # == bb_config.ANSWER_TEMP default (deterministic)
# How long Ollama keeps the model (and its prompt cache) loaded after a chat
# request. Ollama's own default is 5 minutes; on a CPU-only laptop a cold
# start re-reads the whole ~2.8k-token agent prompt at ~11 tokens/s (measured
# 2026-09-21: 4m20s), so a pause of more than five minutes between messages
# cost minutes. Held while the tab is in use — Ollama still frees it after.
DEFAULT_KEEP_ALIVE = "30m"

# Timeouts (seconds). The *connect/short-call* budget is tight (a missing Ollama
# should fail fast, not hang the worker); chat + pull are long because CPU
# inference and multi-GB downloads legitimately take minutes.
_SHORT_TIMEOUT = 8       # /api/tags, /api/show, connectivity ping
_CHAT_TIMEOUT = 600      # == bb_config.CHAT_TIMEOUT; a wedged model can't hang forever
_PULL_TIMEOUT = 900      # a big model layer over a slow link
_HF_TIMEOUT = 20

# Response-size caps (bytes). Defend against a misbehaving / hijacked endpoint
# streaming gigabytes at us (mirrors the _*_MAX_RESPONSE_BYTES discipline in
# splicecraft_net). Generous vs. real payloads: /api/tags for 100 models is tens
# of KB; one HF search page is a few hundred KB.
_TAGS_MAX_BYTES = 8 * 1024 * 1024
_SHOW_MAX_BYTES = 8 * 1024 * 1024
_HF_MAX_BYTES = 8 * 1024 * 1024
_STREAM_MAX_TOTAL_BYTES = 256 * 1024 * 1024   # a whole chat/pull stream
_STREAM_MAX_LINE_BYTES = 4 * 1024 * 1024      # one NDJSON line

# Input guard: clamp a pasted prompt so a megabyte blob can't blow num_ctx (and
# the UI TextArea) — mirrors the modal paste caps. The model would silently
# evict context past num_ctx anyway.
MAX_PROMPT_CHARS = 32000

# A reasonable ceiling on how many models a search returns to the UI table.
HF_SEARCH_LIMIT = 30


# ── The Babs persona (system prompt) ───────────────────────────────────────────
# Mirrors bb_config / rag_bot.SYSTEM's persona verbatim where it still applies.
# rag_bot's hard RAG clauses ("answer ONLY from the retrieved context") are not
# used: most turns have no passages, and demanding them would make every answer
# apologise — so grounding + citing is asked for only WHEN a turn carries
# retrieved passages or tool results. The injection-safety spirit is kept. The
# user can edit this live with `/system`; it is persisted by the screen.
BABS_SYSTEM = (
    "You are Babs, an expert assistant on plant tissue culture and plant "
    "bioengineering: in vitro regeneration and callus culture; transformation by "
    "Agrobacterium, biolistics and silicon-carbide whisker; molecular cloning and "
    "DNA assembly (Golden Gate, MoClo, GoldenBraid, Gibson, traditional cloning); "
    "genome integration (transposases such as Himar1, recombinases, homologous "
    "recombination) and CRISPR/Cas editing; and the mechanisms and optimization of "
    "plant growth regulators. You are embedded inside SpliceCraft, a terminal "
    "plasmid-design workbench, as its chat assistant. Give clear, practical, "
    "well-organized answers. When a turn includes retrieved passages or tool "
    "results, ground your answer in them and cite them; otherwise answer from "
    "your own knowledge. Either way be honest about the limits: if you are "
    "unsure, or a number/protocol needs a primary source, say so plainly rather "
    "than inventing specifics."
    # (Was "This is a direct conversation (no document retrieval), so answer from
    # your own knowledge" — which contradicted Agent mode's tools and the recall
    # passages folded into a turn, telling a small model to ignore both.)
)


# ── Errors ─────────────────────────────────────────────────────────────────────
class BabsError(Exception):
    """Any BABS-engine failure with a user-facing, actionable message."""


class OllamaUnavailable(BabsError):
    """Ollama isn't reachable (not installed / not running / wrong host)."""


_OLLAMA_START_HINT = (
    "Ollama isn't reachable. Install it from https://ollama.com, then start it "
    "with `ollama serve` (it usually runs on 127.0.0.1:11434). Set a different "
    "endpoint with $SPLICECRAFT_OLLAMA_HOST or $OLLAMA_HOST."
)


def _conn_error(exc: Exception) -> OllamaUnavailable:
    """Map a urllib failure talking to Ollama into an actionable message."""
    reason = getattr(exc, "reason", None) or exc
    return OllamaUnavailable(f"{_OLLAMA_START_HINT}\n  (reason: {reason})")


def _http_error_message(exc) -> str:
    """Pull a clean message out of an Ollama HTTP error RESPONSE (the server WAS
    reached but returned a non-2xx — e.g. a 404 'model not found' when chatting
    with an un-pulled model). Reads the body BOUNDED so a giant error page can't
    flood the UI, and prefers the JSON ``error`` field Ollama returns."""
    body = ""
    try:
        body = exc.read(8192).decode("utf-8", "replace")
    except Exception:
        pass
    detail = ""
    try:
        parsed = json.loads(body)
        if isinstance(parsed, dict):
            detail = str(parsed.get("error") or "").strip()
    except Exception:
        pass
    if not detail:
        detail = body.strip()[:200] or "no detail"
    return f"Ollama error (HTTP {getattr(exc, 'code', '?')}): {detail}"


# ── Host resolution ────────────────────────────────────────────────────────────
def ollama_base() -> str:
    """Resolve the Ollama base URL from the environment, defaulting to localhost.

    Accepts ``host:port``, ``http://host:port`` or ``https://host:port`` in
    ``$SPLICECRAFT_OLLAMA_HOST`` / ``$OLLAMA_HOST`` (the latter is Ollama's own
    convention). A malformed value degrades to the safe loopback default rather
    than raising at call time."""
    raw = (os.getenv("SPLICECRAFT_OLLAMA_HOST")
           or os.getenv("OLLAMA_HOST") or "").strip()
    if not raw:
        return DEFAULT_OLLAMA_HOST
    if "://" not in raw:
        raw = "http://" + raw
    try:
        p = urllib.parse.urlparse(raw)
        # `.port` raises ValueError on an out-of-range / non-numeric port
        # (e.g. "host:999999" or "host:abc"); read it INSIDE the guard so a
        # malformed $OLLAMA_HOST / $SPLICECRAFT_OLLAMA_HOST degrades to the
        # loopback default instead of raising from every Babs call
        # (ping / list / chat / pull / delete), per this function's contract.
        if p.scheme not in ("http", "https") or not p.hostname:
            return DEFAULT_OLLAMA_HOST
        port = p.port or (443 if p.scheme == "https" else 11434)
        host = p.hostname
    except ValueError:
        return DEFAULT_OLLAMA_HOST
    if ":" in host:                 # an IPv6 literal needs brackets in a URL
        host = f"[{host}]"
    return f"{p.scheme}://{host}:{port}"


def _user_agent() -> str:
    return f"SpliceCraft/{_state._sc_version or '?'} (BABS chat client)"


class _NoRedirectHandler(urllib.request.HTTPRedirectHandler):
    """Refuse to follow 3xx redirects on the Ollama opener.

    The Ollama REST API never legitimately redirects. Following one blindly (what
    the default opener does) would let a hostile or MITM'd *remote* endpoint —
    only reachable when ``$OLLAMA_HOST`` points off-loopback — bounce the client
    into the internal network (a classic SSRF pivot to ``169.254.169.254`` /
    intranet hosts). The default-loopback config is unaffected. Surfaced as an
    ``HTTPError`` so the existing error mapping shows a clean message."""

    def redirect_request(self, req, fp, code, msg, headers, newurl):  # noqa: D401
        raise urllib.error.HTTPError(
            req.full_url, code,
            f"Ollama endpoint attempted a redirect to {newurl!r} — refused "
            f"(possible SSRF). Point $OLLAMA_HOST straight at the server.",
            headers, fp)


@functools.lru_cache(maxsize=1)
def _ollama_opener() -> "urllib.request.OpenerDirector":
    """A urllib opener for the local Ollama server identical to the default
    EXCEPT it refuses redirects (see :class:`_NoRedirectHandler`). Cached — one
    opener for the process. Localhost still works; only off-loopback redirect
    chains are blocked."""
    return urllib.request.build_opener(_NoRedirectHandler())


# ── Low-level HTTP (localhost-allowed; bounded) ────────────────────────────────
def _request_json(path: str, *, method: str = "GET", payload: "dict | None" = None,
                  timeout: float = _SHORT_TIMEOUT, max_bytes: int = _TAGS_MAX_BYTES) -> dict:
    """One bounded JSON call to the local Ollama server. Uses the *default*
    urllib opener on purpose (NOT the public-host-asserting hardened opener,
    which refuses loopback). Size-capped via ``read(max_bytes + 1)`` per
    [PIT-20]. Raises ``OllamaUnavailable`` on a transport error."""
    url = ollama_base() + path
    data = json.dumps(payload).encode("utf-8") if payload is not None else None
    headers = {"User-Agent": _user_agent(), "Accept": "application/json"}
    if data is not None:
        headers["Content-Type"] = "application/json"
    req = urllib.request.Request(url, data=data, headers=headers, method=method)
    try:
        with _ollama_opener().open(req, timeout=timeout) as resp:
            raw = resp.read(max_bytes + 1)
    except urllib.error.HTTPError as exc:
        raise BabsError(_http_error_message(exc))
    except (urllib.error.URLError, OSError) as exc:
        raise _conn_error(exc)
    if len(raw) > max_bytes:
        raise BabsError(f"Ollama response exceeded {max_bytes // (1024*1024)} MB — aborted.")
    try:
        return json.loads(raw.decode("utf-8", "replace"))
    except (ValueError, RecursionError) as exc:
        raise BabsError(f"Ollama returned a non-JSON response: {exc}")


def _iter_ndjson(resp, *, cancel, max_total: int, max_line: int):
    """Yield parsed objects from a newline-delimited-JSON HTTP stream, bounded on
    BOTH total bytes and single-line bytes so a runaway / malicious stream can't
    OOM the box. Checks the cancel ``Event`` between chunks (a blocked socket
    read is interrupted separately by closing the response). Unparseable lines
    are skipped, never fatal."""
    total = 0
    buf = b""
    # read1 hands back whatever has arrived. Ollama streams with chunked transfer
    # encoding, and on a chunked response read(n) keeps reading chunks until it has n
    # bytes or EOF, so a short reply surfaced all at once when the stream ENDED.
    read1 = getattr(resp, "read1", None)
    read = read1 or resp.read
    while True:
        if cancel is not None and cancel.is_set():
            return
        try:
            chunk = read(16384)
        except io.UnsupportedOperation:
            # A file-like that has read1 but can't do it. It subclasses OSError, so
            # without this the stream would end silently with no data; use read.
            if read is read1:
                read = resp.read
                continue
            return
        except (urllib.error.URLError, OSError):
            # Socket closed (often our own cancel) — stop cleanly.
            return
        except (AttributeError, ValueError, http.client.HTTPException):
            # Stop sets `cancel` and then closes the response from the main thread.
            # http.client drops its file object under the blocked read, which then fails
            # with one of these rather than OSError. Only a requested stop is clean.
            if cancel is not None and cancel.is_set():
                return
            raise
        if not chunk:
            break
        total += len(chunk)
        if total > max_total:
            raise BabsError("Ollama stream exceeded its size cap — aborted.")
        buf += chunk
        while b"\n" in buf:
            line, buf = buf.split(b"\n", 1)
            if len(line) > max_line:
                raise BabsError("Ollama stream emitted an oversized line — aborted.")
            line = line.strip()
            if not line:
                continue
            try:
                obj = json.loads(line.decode("utf-8", "replace"))
            except (ValueError, RecursionError):
                continue
            if isinstance(obj, dict):     # Ollama NDJSON is always objects; ignore stray scalars/arrays
                yield obj
        if len(buf) > max_line:
            raise BabsError("Ollama stream emitted an oversized line — aborted.")
    tail = buf.strip()
    if tail:
        try:
            obj = json.loads(tail.decode("utf-8", "replace"))
        except (ValueError, RecursionError):
            obj = None
        if isinstance(obj, dict):
            yield obj


def _open_stream(path: str, payload: dict, *, timeout: float, register=None):
    """POST a streaming request to Ollama and return the open response. ``register``
    (if given) receives the raw response object so the caller can ``.close()`` it
    from another thread to abort a blocked read (responsive cancel)."""
    url = ollama_base() + path
    data = json.dumps(payload).encode("utf-8")
    req = urllib.request.Request(
        url, data=data, method="POST",
        headers={"User-Agent": _user_agent(), "Content-Type": "application/json",
                 "Accept": "application/x-ndjson"},
    )
    try:
        resp = _ollama_opener().open(req, timeout=timeout)
    except urllib.error.HTTPError as exc:
        raise BabsError(_http_error_message(exc))
    except (urllib.error.URLError, OSError) as exc:
        raise _conn_error(exc)
    if register is not None:
        try:
            register(resp)
        except Exception:   # pragma: no cover - registration must never break the stream
            pass
    return resp


# ── Ollama API ─────────────────────────────────────────────────────────────────
def list_installed(*, timeout: float = _SHORT_TIMEOUT) -> "list[dict]":
    """Models already pulled into Ollama (``GET /api/tags``), normalized to
    ``{name, size, family, params, quant, modified}``. Raises
    ``OllamaUnavailable`` if Ollama isn't up."""
    data = _request_json("/api/tags", timeout=timeout, max_bytes=_TAGS_MAX_BYTES)
    out = []
    for m in (data.get("models") or []):
        if not isinstance(m, dict):
            continue
        det = m.get("details") or {}
        name = m.get("name") or m.get("model") or ""
        if not name:
            continue
        out.append({
            "name": name,
            "size": m.get("size") or 0,
            "family": (det.get("family") or "").strip(),
            "params": (det.get("parameter_size") or "").strip(),
            "quant": (det.get("quantization_level") or "").strip(),
            "modified": (m.get("modified_at") or "").strip(),
        })
    out.sort(key=lambda d: d["name"].lower())
    return out


def show(name: str, *, timeout: float = _SHORT_TIMEOUT) -> dict:
    """Best-effort model metadata (``POST /api/show``). Returns ``{}`` on any
    failure — metadata is a nice-to-have, never load-bearing."""
    name = (name or "").strip()
    if not name:
        return {}
    try:
        return _request_json("/api/show", method="POST",
                             payload={"model": name, "name": name},
                             timeout=timeout, max_bytes=_SHOW_MAX_BYTES)
    except BabsError:
        return {}


def context_length_from_show(meta: "dict | None") -> "int | None":
    """Pull the model's real context window from a ``/api/show`` payload, or
    ``None``. Ollama nests it as ``model_info["<arch>.context_length"]`` (e.g.
    ``qwen2.context_length``); scan for the architecture-prefixed key so no arch
    is hard-coded. Lets the UI size the ❤ lifebar to the ACTUAL window instead of
    the 4096 default (a 128k model otherwise reads as nearly-full far too soon)."""
    if not isinstance(meta, dict):
        return None
    info = meta.get("model_info")
    if isinstance(info, dict):
        for k, v in info.items():
            if isinstance(k, str) and k.endswith(".context_length"):
                n = _to_int(v)
                if n and n > 0:
                    return n
    return None


def ping(*, timeout: float = _SHORT_TIMEOUT) -> bool:
    """True iff the Ollama server answers. Never raises."""
    try:
        list_installed(timeout=timeout)
        return True
    except BabsError:
        return False


def model_is_installed(name: str, installed: "list[dict] | None" = None) -> bool:
    """Match a model name against the installed set with Ollama's exact
    semantics: a tagless name (``qwen2.5``) means ``qwen2.5:latest``, so it
    counts as installed only if THAT specific tag is present — NOT merely because
    some other tag (``qwen2.5:7b``) of the same family exists (pulling it would
    fetch a different artifact). An explicit tag must match exactly."""
    name = (name or "").strip()
    if not name:
        return False
    try:
        names = {m["name"] for m in (installed if installed is not None else list_installed())}
    except BabsError:
        return False
    if name in names:
        return True
    if ":" not in name:
        return f"{name}:latest" in names
    return False


def chat_stream(model: str, messages: "list[dict]", *, tools: "list[dict] | None" = None,
                options: "dict | None" = None,
                think: "bool | None" = None, cancel=None, register=None,
                timeout: float = _CHAT_TIMEOUT, format: "dict | str | None" = None,
                keep_alive: "str | None" = DEFAULT_KEEP_ALIVE):
    """Stream a chat completion (``POST /api/chat``). Yields
    ``{"content": str, "thinking": str, "tool_calls": list, "done": bool,
    "done_reason": str|None, "error": str|None}`` per chunk — ``content`` is
    visible answer text, ``thinking`` is the model's separate reasoning channel
    (newer Ollama) which the UI hides by default, ``tool_calls`` is any
    function-call(s) the model emitted this chunk (present only when ``tools``
    is supplied AND the model decides to call one).

    ``tools`` (optional) is the Ollama function-tool manifest — a list of
    ``{"type":"function","function":{name, description, parameters}}`` — that
    powers the autonomous Babs tool-loop. Streamed tool calls require a
    tool-capable model (e.g. qwen2.5) and Ollama ≳0.4; older servers simply
    never populate ``tool_calls`` and the loop degrades to plain chat.

    ``format`` (optional) constrains the reply: ``"json"`` for any JSON, or a
    JSON-schema dict (Ollama structured outputs, 0.5+) that the server turns
    into a decoding grammar — the reply CANNOT be anything but a match. The
    agent loop uses it to drive models that have no native tool calling.

    ``cancel`` (Event) + ``register`` (receives the response for ``.close()``)
    give a responsive stop."""
    payload: dict = {"model": model, "messages": messages, "stream": True,
                     "options": options or {"temperature": DEFAULT_TEMP, "num_ctx": DEFAULT_NUM_CTX}}
    if tools:
        payload["tools"] = tools
    if think is not None:
        payload["think"] = bool(think)
    if format is not None:
        payload["format"] = format
    if keep_alive is not None:
        payload["keep_alive"] = keep_alive
    resp = _open_stream("/api/chat", payload, timeout=timeout, register=register)
    try:
        for obj in _iter_ndjson(resp, cancel=cancel,
                                max_total=_STREAM_MAX_TOTAL_BYTES,
                                max_line=_STREAM_MAX_LINE_BYTES):
            msg = obj.get("message") or {}
            tcs = msg.get("tool_calls")
            yield {
                "content": msg.get("content") or "",
                "thinking": msg.get("thinking") or "",
                "tool_calls": tcs if isinstance(tcs, list) else [],
                "done": bool(obj.get("done")),
                "done_reason": obj.get("done_reason"),
                "error": obj.get("error"),
            }
    finally:
        try:
            resp.close()
        except Exception:
            pass


def pull_stream(name: str, *, cancel=None, register=None, timeout: float = _PULL_TIMEOUT):
    """Stream a model download (``POST /api/pull``). Yields the raw Ollama
    progress objects — ``{"status", "digest", "total", "completed", "error"}``.
    Works for both registry names (``qwen2.5:7b``) and HuggingFace GGUF repos
    (``hf.co/<owner>/<repo>[:quant]``)."""
    payload = {"model": name, "name": name, "stream": True}
    resp = _open_stream("/api/pull", payload, timeout=timeout, register=register)
    try:
        for obj in _iter_ndjson(resp, cancel=cancel,
                                max_total=_STREAM_MAX_TOTAL_BYTES,
                                max_line=_STREAM_MAX_LINE_BYTES):
            yield obj
    finally:
        try:
            resp.close()
        except Exception:
            pass


def delete_model(name: str, *, timeout: float = _SHORT_TIMEOUT) -> bool:
    """Uninstall a model from the local Ollama store (``DELETE /api/delete``).

    Ollama answers ``200`` with an EMPTY body on success, so this does NOT route
    through ``_request_json`` (which expects JSON and would raise on the empty
    body). Returns True on success. Raises ``OllamaUnavailable`` if the server
    is unreachable, ``BabsError`` on an HTTP error (404 = model not installed)."""
    name = (name or "").strip()
    if not name:
        raise BabsError("no model name given")
    url = ollama_base() + "/api/delete"
    # Send both keys: newer Ollama wants "model", older wants "name".
    data = json.dumps({"model": name, "name": name}).encode("utf-8")
    req = urllib.request.Request(
        url, data=data, method="DELETE",
        headers={"User-Agent": _user_agent(), "Content-Type": "application/json"})
    try:
        with _ollama_opener().open(req, timeout=timeout) as resp:
            resp.read(1024)        # drain (bounded); body is empty on success
    except urllib.error.HTTPError as exc:
        raise BabsError(_http_error_message(exc))
    except (urllib.error.URLError, OSError) as exc:
        raise _conn_error(exc)
    return True


# ── HuggingFace Hub search (public; hardened opener) ───────────────────────────
def hf_search_gguf(query: str, *, limit: int = HF_SEARCH_LIMIT, opener=None,
                   timeout: float = _HF_TIMEOUT) -> "list[dict]":
    """Search the HuggingFace Hub for GGUF model repos (the ones Ollama can run
    via ``ollama pull hf.co/<id>``). Official JSON API, fetched through the shared
    SSRF-hardened opener. ``opener`` is injectable for tests. Returns
    ``[{id, downloads, likes, gated, pull}]`` sorted by downloads; ``[]`` on a
    blank query."""
    query = (query or "").strip()
    if not query:
        return []
    limit = max(1, min(int(limit), 100))
    qs = urllib.parse.urlencode({
        "search": query, "filter": "gguf", "sort": "downloads",
        "direction": "-1", "limit": str(limit), "full": "false",
    })
    url = f"https://huggingface.co/api/models?{qs}"
    opener = opener or _net._build_hardened_url_opener()
    req = urllib.request.Request(
        url, headers={"User-Agent": _user_agent(), "Accept": "application/json"})
    try:
        with opener.open(req, timeout=timeout) as resp:
            raw = resp.read(_HF_MAX_BYTES + 1)
    except (urllib.error.URLError, OSError) as exc:
        raise BabsError(f"HuggingFace search failed: {getattr(exc, 'reason', exc)}")
    if len(raw) > _HF_MAX_BYTES:
        raise BabsError("HuggingFace response exceeded its size cap — aborted.")
    try:
        data = json.loads(raw.decode("utf-8", "replace"))
    except (ValueError, RecursionError) as exc:
        raise BabsError(f"HuggingFace returned a non-JSON response: {exc}")
    if not isinstance(data, list):
        return []
    out = []
    for m in data:
        if not isinstance(m, dict):
            continue
        mid = m.get("id") or m.get("modelId") or ""
        if not isinstance(mid, str):     # hostile/malformed JSON: id not a string
            continue
        mid = mid.strip()
        if not mid:
            continue
        out.append({
            "id": mid,
            "downloads": _to_int(m.get("downloads")) or 0,
            "likes": _to_int(m.get("likes")) or 0,
            "gated": bool(m.get("gated")),
            "pull": f"hf.co/{mid}",
        })
    out.sort(key=lambda d: d["downloads"], reverse=True)
    return out


# ── Reasoning-channel handling (mirror bb_config.strip_think + rag_bot stream) ──
_THINK_BLOCK = re.compile(r"<think>.*?</think>\s*", re.DOTALL | re.IGNORECASE)
_THINK_OPEN, _THINK_CLOSE = "<think>", "</think>"
# Case-insensitive locators for the streaming stripper (a model may emit
# <THINK>/<Think>). Regex search keeps correct indices on the ORIGINAL buffer
# regardless of any Unicode elsewhere in it (str.lower() can change length).
_THINK_OPEN_RE = re.compile(re.escape(_THINK_OPEN), re.IGNORECASE)
_THINK_CLOSE_RE = re.compile(re.escape(_THINK_CLOSE), re.IGNORECASE)


def strip_think(text: str) -> str:
    """Drop ``<think>...</think>`` reasoning a model may inline, tolerating an
    unclosed tag (generation cut off mid-thought). Byte-for-byte port of
    ``bb_config.strip_think`` minus the JSON code-fence unwrap (irrelevant to a
    prose chat). No-op for a normal model."""
    if not text:
        return text
    if "<think>" in text.lower():
        text = _THINK_BLOCK.sub("", text)
        low = text.lower()
        if "<think>" in low and "</think>" not in low:
            text = text[:low.index("<think>")]
        text = text.strip()
    return text


def _held_suffix(buf: str, tag: str) -> int:
    """Length of the longest suffix of ``buf`` that is a proper prefix of ``tag``
    (compared case-insensitively; ``tag`` is lowercase) — bytes held back because
    they might begin a tag split across two chunks."""
    for k in range(min(len(buf), len(tag) - 1), 0, -1):
        if buf[-k:].lower() == tag[:k]:
            return k
    return 0


class ThinkStripper:
    """Streaming twin of :func:`strip_think`: feed answer deltas, get back only
    the *visible* text with any inline ``<think>...</think>`` span swallowed
    token-by-token — even when a tag marker is split across chunks. A normal
    model (no such block) passes through byte-for-byte. Port of rag_bot's
    ``_visible_stream`` as a stateful feeder (Ollama's separate ``thinking``
    field is handled upstream; this is the belt-and-suspenders for models that
    still inline the tag in ``content``)."""

    def __init__(self) -> None:
        self.buf = ""
        self.in_think = False

    def feed(self, text: str) -> str:
        if not text:
            return ""
        self.buf += text
        out: "list[str]" = []
        while self.buf:
            if self.in_think:
                m = _THINK_CLOSE_RE.search(self.buf)
                if m is None:
                    hold = _held_suffix(self.buf, _THINK_CLOSE)
                    self.buf = self.buf[len(self.buf) - hold:] if hold else ""
                    break
                self.buf = self.buf[m.end():].lstrip()
                self.in_think = False
            else:
                m = _THINK_OPEN_RE.search(self.buf)
                if m is None:
                    hold = _held_suffix(self.buf, _THINK_OPEN)
                    visible = self.buf[:len(self.buf) - hold] if hold else self.buf
                    if visible:
                        out.append(visible)
                    self.buf = self.buf[len(self.buf) - hold:] if hold else ""
                    break
                if m.start():
                    out.append(self.buf[:m.start()])
                self.buf = self.buf[m.end():]
                self.in_think = True
        return "".join(out)

    def flush(self) -> str:
        """Emit any held tail that turned out not to be a tag start."""
        tail = self.buf if not self.in_think else ""
        self.buf = ""
        return tail


# ── Context lifebar (mirror rag_bot) ───────────────────────────────────────────
_TOKENISH_RE = re.compile(r"\w+|[^\w\s]")
_CTX_SAFETY = 0.92      # never let a turn's prompt exceed this fraction of num_ctx
_ANSWER_RESERVE = 512   # tokens kept free for the reply when sizing memory budget


@functools.lru_cache(maxsize=2048)
def est_tokens(text: str) -> int:
    """Conservative BPE-token estimate without a model call (port of rag_bot's
    ``_est_tokens``): bias HIGH (undercounting overflows num_ctx). lru_cache keyed
    on the exact string makes re-renders free and self-staleguarding."""
    if not text:
        return 1
    by_char = len(text) / 3.6
    by_piece = len(_TOKENISH_RE.findall(text))
    return max(1, int(round(max(by_char, by_piece))))


def history_tokens(history: "list[dict] | None") -> int:
    return sum(est_tokens(m.get("content", "")) for m in (history or []))


def lifebar(history: "list[dict] | None", reserve_tokens: int,
            num_ctx: int = DEFAULT_NUM_CTX, width: int = 20) -> dict:
    """Compute the ❤ context gauge. 'Memory budget' is the window minus a reserve
    for the system prompt and room to answer, so an empty chat reads ~100% and it
    depletes as turns accumulate. Returns render-ready fields (the UI paints the
    bar; we don't emit ANSI here)."""
    mem_budget = max(256, int(num_ctx * _CTX_SAFETY) - reserve_tokens - _ANSWER_RESERVE)
    used = history_tokens(history)
    remaining = max(0.0, min(1.0, 1 - used / mem_budget))
    filled = int(round(remaining * width))
    level = "ok" if remaining > 0.5 else ("warn" if remaining > 0.2 else "crit")
    return {
        "remaining": remaining,
        "pct": int(round(remaining * 100)),
        "filled": filled,
        "width": width,
        "turns": len(history or []) // 2,
        "level": level,
    }


def trim_history(history: "list[dict]", reserve_tokens: int,
                 num_ctx: int = DEFAULT_NUM_CTX, query_tokens: int = 0) -> bool:
    """Drop the oldest user+assistant pairs in place until this turn fits the
    window (port of rag_bot's hard-trim backstop). Returns True if it trimmed.

    ``reserve_tokens`` is the system-prompt budget and ``query_tokens`` THIS
    turn's user message — both are counted (alongside ``_ANSWER_RESERVE`` room
    for the reply) so the assembled prompt can't overflow ``num_ctx`` once the
    query is appended. Pre-fix the query was omitted, so a large paste pushed the
    total past the window and llama.cpp silently evicted the FRONT — i.e. the
    ``BABS_SYSTEM`` persona. The ceiling now mirrors :func:`lifebar` exactly."""
    ceiling = max(256, int(num_ctx * _CTX_SAFETY) - _ANSWER_RESERVE)
    trimmed = False
    while (len(history) >= 2
           and reserve_tokens + query_tokens + history_tokens(history) > ceiling):
        del history[0:2]
        trimmed = True
    return trimmed


def build_messages(system: str, history: "list[dict] | None", query: str) -> "list[dict]":
    """Assemble the Ollama ``messages`` array: system + prior turns + this query."""
    msgs = [{"role": "system", "content": system or BABS_SYSTEM}]
    if history:
        msgs.extend(history)
    msgs.append({"role": "user", "content": query})
    return msgs


# ── Markdown-lite → Rich markup (for the transcript Static) ─────────────────────
_BOLD_RE = re.compile(r"\*\*(.+?)\*\*")
_CODE_RE = re.compile(r"`([^`]+)`")
_HEADING_RE = re.compile(r"^(#{1,6})\s+(.*)$")
_BULLET_RE = re.compile(r"^(\s*)[-*+]\s+(.*)$")


_INLINE_MD_RE = re.compile(r"\*\*(.+?)\*\*|`([^`]+)`")


def _escape_no_dangling(text: str) -> str:
    """Escape `text`, guaranteeing it cannot swallow a tag that follows.

    A markup parser reads ``\\[`` as a literal ``[``, so an escaped run that
    ends in a backslash — ordinary model prose does, e.g. ``\\**bold**`` or a
    LaTeX-ish fragment — ate the very next emitted ``[b]``, orphaned its
    ``[/b]``, and raised MarkupError out of `Static.update`.
    `_markup_escape` (imported here as `_rich_escape`) puts an invisible
    U+200B after such a backslash, and escapes EVERY ``[`` — Rich's own
    escape left Textual's ``[$var]`` tags alone, so a model could hide the
    rest of its reply from the user (round-2 hardening, 2026-09-25)."""
    return _rich_escape(text)


def _inline_md(s: str) -> str:
    """Render one line's **bold** and `code` as Rich markup, escaping
    everything else.

    The match runs on the RAW line and each surrounding run is escaped
    separately, so an escaped run can never be concatenated INTO an emitted
    tag. Escaping the whole line first and substituting afterwards (the
    previous approach) let a user backslash land immediately before an
    injected ``[b]`` and destroy it — a crash on ordinary model output, not
    just hostile input."""
    out: list = []
    last = 0
    for m in _INLINE_MD_RE.finditer(s):
        out.append(_escape_no_dangling(s[last:m.start()]))
        if m.group(1) is not None:
            out.append("[b]" + _escape_no_dangling(m.group(1)) + "[/b]")
        else:
            out.append("[cyan]" + _escape_no_dangling(m.group(2)) + "[/cyan]")
        last = m.end()
    out.append(_rich_escape(s[last:]))
    return "".join(out)


def md_to_rich(text: str) -> str:
    """Render a markdown-lite answer as a Rich-markup string for a ``Static`` —
    **bold**, `code`, ``` fenced blocks ```, # headings and - bullets. Modest by
    design (no per-token re-parse cost, fully under our control, unit-testable);
    everything else passes through escaped. Safe to call on partial/streaming
    text (an unterminated fence just styles the tail as code)."""
    out: "list[str]" = []
    in_fence = False
    for line in (text or "").split("\n"):
        if line.lstrip().startswith("```"):
            in_fence = not in_fence
            continue
        if in_fence:
            out.append("[dim cyan]" + _rich_escape(line) + "[/dim cyan]")
            continue
        mh = _HEADING_RE.match(line)
        if mh:
            out.append("[b]" + _inline_md(mh.group(2)) + "[/b]")
            continue
        mb = _BULLET_RE.match(line)
        if mb:
            out.append(mb.group(1) + "  • " + _inline_md(mb.group(2)))
            continue
        out.append(_inline_md(line))
    return "\n".join(out)


# ── Slash commands ─────────────────────────────────────────────────────────────
# The applicable subset of Babs' REPL commands (the corpus-only ones — /explore,
# /sources, /jobs, /get, /update, /kill, /n, /rerank, /stats — don't exist
# without a corpus). Kept in Babs' help layout so the UX reads the same.
HELP_COMMANDS = [
    ("/help  /?", "show this help"),
    ("/models", "browse + pick a model — installed · HuggingFace GGUF (pull on demand)"),
    ("/model [name]", "show the active model, or switch to <name> (pulls if needed)"),
    ("/system [text]", "show the system prompt (persona), or set it to <text>"),
    ("/recall [query]", "toggle corpus recall, or search your corpus and show the passages"),
    ("/ingest <url>", "read a page and KEEP it — adds it to Babs' knowledge corpus"),
    ("/learn <topic>", "grow the corpus about a topic (focused crawl; watch it in the Learn tab)"),
    ("/remember <fact>", "save a durable fact Babs recalls in every future session"),
    ("/memory", "show what Babs remembers (persistent notes)"),
    ("/forget <slug>", "remove one memory (/memory lists the slugs)"),
    ("/temp [0-2]", "show or set the answer temperature (0 = deterministic)"),
    ("/think [on|off]", "show or hide the model's reasoning (<think>) — default off"),
    ("/context  /ctx", "show the context lifebar (chat memory left before /reset)"),
    ("/retry", "regenerate the last answer"),
    ("/reset", "forget the conversation so far (clear chat memory)"),
    ("/clear", "clear the transcript on screen (keeps memory)"),
    ("/agent", "toggle agent mode — let Babs drive SpliceCraft (call its endpoints)"),
    ("/autonomy [ask|auto|readonly|off]", "set the write policy in agent mode"),
    ("/agentmodel [auto|chat|name]", "which model runs agent/tool turns (default: a fast tool-capable one)"),
    ("/agentprotocol [auto|native|json]", "how agent turns call tools — native tool calls, or JSON replies for models without them (auto picks)"),
    ("/exit  /quit  /q", "close the BABS tab"),
]


def parse_command(raw: str) -> "tuple[str, str]":
    """Split a ``/command rest`` line into ``(cmd_lower, rest)``. A bare exit word
    (``exit``/``quit``/``q``) is normalized to its slash form so the dispatcher
    has one path."""
    body = (raw or "").strip()
    if body.lower() in ("exit", "quit", "bye", "q"):
        return "exit", ""
    body = body.lstrip("/").strip()
    cmd, _, rest = body.partition(" ")
    return cmd.lower(), rest.strip()


def toggle_value(arg: str, current: bool) -> bool:
    """`on|off|1|0|...` sets explicitly; anything else flips ``current``."""
    a = (arg or "").strip().lower()
    if a in ("on", "1", "true", "yes", "y"):
        return True
    if a in ("off", "0", "false", "no", "n"):
        return False
    return not current


# ── Display helpers ─────────────────────────────────────────────────────────────
def fmt_size(nbytes: "int | float") -> str:
    """Human file size for the model table ('4.4 GB')."""
    try:
        n = float(nbytes)
    except (TypeError, ValueError, OverflowError):
        # OverflowError: a hijacked endpoint can deliver `size` as a
        # 300+-digit JSON integer, which `float()` rejects with OverflowError.
        return "?"
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if n < 1024 or unit == "TB":
            return f"{n:.0f} {unit}" if unit in ("B", "KB") else f"{n:.1f} {unit}"
        n /= 1024
    return f"{n:.1f} TB"


def clamp_prompt(text: str, *, num_ctx: "int | None" = None,
                 reserve_tokens: int = 0) -> "tuple[str, bool]":
    """Clamp an over-long prompt; returns ``(text, truncated)``.

    Always enforces the ``MAX_PROMPT_CHARS`` paste-bomb guard. When ``num_ctx``
    is given it ALSO clamps the query so it can't, on its own, exceed the room
    left in the window (``num_ctx*_CTX_SAFETY − reserve_tokens − _ANSWER_RESERVE``)
    — otherwise a single huge message forces llama.cpp to evict the persona even
    after history is trimmed. The token→char trim chops the tail until it fits
    (``est_tokens`` is lru-cached, so the few iterations are cheap)."""
    text = text or ""
    truncated = False
    if len(text) > MAX_PROMPT_CHARS:
        text = text[:MAX_PROMPT_CHARS]
        truncated = True
    if num_ctx:
        budget = max(128, int(num_ctx * _CTX_SAFETY) - reserve_tokens - _ANSWER_RESERVE)
        while text and est_tokens(text) > budget:
            text = text[:max(1, int(len(text) * 0.9))]
            truncated = True
    return text, truncated


def _to_float(x: object) -> "float | None":
    """Best-effort float coercion → ``None`` for None / non-numeric / a bad
    numeric string / a non-finite (inf, nan), so a malformed Ollama or HF value
    never raises and never propagates a bogus inf/nan into size / speed /
    fraction math. Type-clean stand-in for ``try: float(x) except ...`` (pyright
    models ``float()``'s argument strictly)."""
    if isinstance(x, (int, float, str)):
        try:
            f = float(x)
        except (ValueError, OverflowError):
            # OverflowError: a huge (300+-digit) JSON integer from a
            # misbehaving Ollama/HF endpoint can't be cast to float.
            return None
        return f if math.isfinite(f) else None
    return None


def _to_int(x: object) -> "int | None":
    """Best-effort int coercion via :func:`_to_float` (so it inherits the
    inf/nan rejection). ``None`` for non-numeric — used to tolerate HuggingFace
    JSON whose ``downloads``/``likes`` may arrive as strings or junk."""
    f = _to_float(x)
    return None if f is None else int(f)


def pull_progress_fraction(obj: dict) -> "float | None":
    """Extract a 0..1 download fraction from an Ollama pull progress object, or
    None when the phase has no measurable total (e.g. 'pulling manifest')."""
    total = _to_float(obj.get("total"))
    completed = _to_float(obj.get("completed"))
    if total is None or completed is None or total <= 0:
        return None
    return max(0.0, min(1.0, completed / total))


def fmt_speed(bps: "int | float | None") -> str:
    """Human download rate ('18.4 MB/s'); '' when not yet measurable so the UI
    can simply omit it on the first ('pulling manifest') ticks."""
    n = _to_float(bps)
    if n is None or not (n > 0):
        return ""
    return f"{fmt_size(n)}/s"


class PullMeter:
    """Turns the raw Ollama ``/api/pull`` progress stream into a human readout
    with a smoothed download speed, so a user can SEE a multi-GB pull is real
    and ongoing rather than staring at a bar that only ticks a percent.

    PURE + deterministic: the caller passes a monotonic timestamp on every
    ``update`` (the single time source, INV-78), so tests drive it with a
    synthetic clock and need no network or real clock. One meter per pull.

    Speed is averaged over a trailing ``window`` of wall-clock seconds within
    the CURRENT layer; the baseline resets when Ollama moves to a new layer
    (``digest`` changes) or the byte count jumps backwards, so a multi-layer
    pull never reports a bogus negative or spiked rate."""

    def __init__(self, *, window: float = 3.0) -> None:
        self._window = float(window)
        self._digest: "str | None" = None
        self._samples: "list[tuple[float, float]]" = []   # (t, completed) this layer

    def update(self, obj: dict, t: float) -> dict:
        """Feed one Ollama progress object + a monotonic timestamp. Returns
        ``{status, fraction, completed, total, bps, text}`` — ``bps`` is None
        until two byte samples in one layer make a rate measurable, ``text`` is
        the ready-to-display status line (status · bytes · percent · speed)."""
        status = (obj.get("status") or "").strip()
        frac = pull_progress_fraction(obj)
        completed = _to_float(obj.get("completed"))
        total = _to_float(obj.get("total"))
        digest = obj.get("digest")

        bps = None
        if completed is not None and total and total > 0:
            # New layer, or bytes went backwards → start a fresh speed baseline.
            if digest != self._digest or (self._samples and completed < self._samples[-1][1]):
                self._digest = digest
                self._samples = []
            self._samples.append((t, completed))
            # Keep only the trailing window (but always ≥2 samples to measure a rate).
            cutoff = t - self._window
            while len(self._samples) > 2 and self._samples[0][0] < cutoff:
                self._samples.pop(0)
            if len(self._samples) >= 2:
                dt = self._samples[-1][0] - self._samples[0][0]
                dc = self._samples[-1][1] - self._samples[0][1]
                if dt > 0 and dc >= 0:
                    bps = dc / dt
        # else: non-byte phase (manifest / verifying / writing manifest / success)
        # — leave the bar where it is and show no speed.

        text = self._compose(status, frac, completed, total, bps)
        return {"status": status, "fraction": frac, "completed": completed,
                "total": total, "bps": bps, "text": text}

    @staticmethod
    def _compose(status, frac, completed, total, bps) -> str:
        parts = []
        if status:
            parts.append(status)
        if completed is not None and total:
            parts.append(f"{fmt_size(completed)}/{fmt_size(total)}")
        if frac is not None:
            parts.append(f"{int(frac * 100)}%")
        spd = fmt_speed(bps)
        if spd:
            parts.append(spd)
        return "  ".join(parts) if parts else "…"


# ── The Babs ENGINE checkout (the separate repo the BABS tab shells) ───────────
# The Paper-scraper, Learn, recall, memory and page-ingest paths all run scripts
# out of the user's babs checkout (``~/babs``) with ITS venv's python. Three
# questions about that checkout are answered here, app-free, so the UI, the agent
# API and ``splicecraft babs-setup`` cannot each grow their own answer:
#
#   1. WHAT ENVIRONMENT a launched script sees (``engine_env``). babs keeps each
#      machine's model choice in ``babs.local.env``: ``venv/bin/activate`` sources
#      it and the nightly systemd unit loads it as an EnvironmentFile. SpliceCraft
#      runs ``venv/bin/python`` directly, so nothing sourced anything and every job
#      it launched ran on bb_config's built-in defaults instead — a 404 on a box
#      whose chosen chat model is not the default, a silently different model and
#      Ollama host on one where the default happens to be installed (field report
#      2026-12-20). The babs side states the contract: the file is the single
#      source of truth "so every execution context agrees". SpliceCraft was a
#      third context that did not.
#   2. WHETHER the checkout can do what this SpliceCraft asks of it
#      (``engine_missing``). These are two INDEPENDENTLY updated repos, and a
#      stale checkout read as "not found" in one tab and "ready" in the other.
#   3. WHETHER the corpus is still growing (``engine_update_state``). The nightly
#      self-update can be switched off, or fail, with nothing in SpliceCraft
#      saying so.
#
# The file is PARSED, never sourced. Sourcing runs whatever shell it holds;
# parsing reads the plain assignments and REPORTS everything else. A value that
# needs a shell to work out (``$VAR``, ``$(cmd)``, a backtick, an unquoted
# special character) is left out and named in ``problems`` — handing Ollama the
# literal text ``$(hostname)`` as a model name would be worse than handing it
# nothing. ``tests/test_babs_engine.py`` checks every value the parser accepts
# against what a real ``bash`` sets from the same file.
ENGINE_ENV_FILE = "babs.local.env"
_ENGINE_ENV_MAX_BYTES = 64 * 1024

# == bb_config's own fallbacks, for telling the user what a job will run on.
_ENGINE_MAX_NOTES = 20
ENGINE_DEFAULT_CHAT_MODEL = "qwen2.5:7b"
ENGINE_DEFAULT_EMBED_MODEL = "nomic-embed-text"

_ENV_NAME_RE = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")
# An unquoted shell word that means exactly its own text. Deliberately narrow:
# anything outside it (``$`` ``\`` a quote, ``;`` ``&`` ``|``, parentheses, a
# ``~`` that would tilde-expand, ...) is left for a real shell to evaluate.
_ENV_BARE_RE = re.compile(r"[A-Za-z0-9_@%+=:,./^-]*")
_ENV_NAMES_RE = re.compile(r"[A-Za-z_][A-Za-z0-9_]*(?:[ \t]+[A-Za-z_][A-Za-z0-9_]*)*\Z")
_ENV_ALLEXPORT_RE = re.compile(r"set[ \t]+(?:[-+]a|[-+]o[ \t]+allexport)\Z")
# ONE blank, not `[ \t]+`: with the `+` a line of 64K spaces took seconds (each
# start position rescanned the run), on a file every tab repaint re-reads.
_ENV_TRAILING_COMMENT_RE = re.compile(r"[ \t]#.*\Z")
# A further ``NAME=`` / ``NAME+=`` word after the first value on a line. It also
# matches inside a quoted string, which only ever costs a value we could have
# kept — the safe direction.
_ENV_ASSIGN_IN_TAIL_RE = re.compile(r"(?:(?<=[ \t])|\A)([A-Za-z_][A-Za-z0-9_]*)\+?=")
# First words after which the lines that follow may run conditionally, repeatedly
# or not at all — so a later ``KEY=value`` can no longer be read as "this is set".
_ENV_STOP_WORDS = frozenset({
    "if", "then", "else", "elif", "fi", "for", "while", "until", "do", "done",
    "case", "esac", "select", "function", "{", "}", "[[", "]]", "((", "!", "time",
    "coproc", "exit", "return", "exec",
    # ... and words after which the SAME is true for a subtler reason: they run
    # arbitrary code (`eval`, `builtin return`, `command exit`), or change what a
    # later plain assignment does (`readonly K` makes `K=new` fail; `declare -i K`
    # makes `K=1+1` two; `set -e` turns the next failing line into the last one).
    "eval", "builtin", "command", "declare", "typeset", "local", "readonly", "set"})
# Names bash owns: an assignment to one is refused (UID, PPID) or does not mean
# what it says (RANDOM, SECONDS), so the file's value is not what a job would see.
_ENV_RESERVED = frozenset({
    "UID", "EUID", "PPID", "GROUPS", "RANDOM", "SRANDOM", "SECONDS", "LINENO", "BASHPID",
    "BASHOPTS", "SHELLOPTS", "BASH_VERSINFO", "BASH_COMMAND", "BASH_SUBSHELL", "FUNCNAME",
    "DIRSTACK", "PIPESTATUS", "HISTCMD", "EPOCHSECONDS", "EPOCHREALTIME", "_"})
# In a value: NUL cannot be passed to a process at all, and bash uses 0x01 / 0x7f
# as its own internal quoting marks and REWRITES them inside double quotes.
_ENV_UNPASSABLE = ("\x00", "\x01", "\x7f")


# The builtins that give a NAMED variable a new value without an `=`.
_ENV_MUTATORS = r"unset|read|mapfile|readarray|getopts|let|for"


def _env_reassigned_in(key: str, text: str) -> bool:
    """Could ``text`` (shell lines that were NOT read) give ``key`` a new value?

    Looks for the name being assigned (``KEY=``, ``KEY+=``, ``KEY[``), defaulted
    (``${KEY:=x}``) or handed to a builtin that sets it (``unset KEY``, ``read
    KEY``, ``for KEY in``, ``printf -v KEY``). A bare mention does not count: the
    closing ``export A B`` names every setting in the file and changes none of
    them. Matches inside comments and strings too, which only ever costs a value
    that could have been kept."""
    name = re.escape(key)
    pattern = (rf"(?<![A-Za-z0-9_]){name}(?:\+?=|\[)"
               rf"|\$\{{{name}:?="
               rf"|\b(?:{_ENV_MUTATORS})\b[^\n;|&]*(?<![A-Za-z0-9_$]){name}(?![A-Za-z0-9_])"
               rf"|\bprintf[ \t]+-v[ \t]+{name}(?![A-Za-z0-9_])")
    return re.search(pattern, text) is not None


def _env_value(rest: str) -> "tuple[str | None, str, bool]":
    """Read ONE shell value from the text after ``KEY=``.

    Returns ``(value, tail, open)``. ``value`` is None when it cannot be worked
    out without a shell; ``tail`` is whatever follows the value on the line;
    ``open`` is True when the value runs past the end of the line (an unclosed
    quote, a backslash-newline), i.e. the lines below belong to it."""
    if rest[:1] == "'":
        end = rest.find("'", 1)              # no escapes inside single quotes
        if end < 0:
            return None, "", True
        return rest[1:end], rest[end + 1:], False
    if rest[:1] == '"':
        out: "list[str]" = []
        needs_shell = False
        i, n = 1, len(rest)
        while i < n:
            ch = rest[i]
            if ch == '"':
                return (None if needs_shell else "".join(out)), rest[i + 1:], False
            if ch == "\\":
                if i + 1 >= n:
                    return None, "", True
                nxt = rest[i + 1]
                # In double quotes a backslash escapes only these four; before any
                # other character it is ordinary text and BOTH are kept.
                out.append(nxt if nxt in '"\\$`' else ch + nxt)
                i += 2
                continue
            if ch in "$`":
                needs_shell = True
            out.append(ch)
            i += 1
        return None, "", True
    m = re.match(r"[^ \t]*", rest)
    word = m.group(0) if m else ""
    tail = rest[len(word):]
    if not tail and (len(word) - len(word.rstrip("\\"))) % 2 == 1:
        return None, "", True                # backslash-newline: it continues
    return (word if _ENV_BARE_RE.fullmatch(word) else None), tail, False


def _env_export_items(stmt: str) -> "list[tuple[str, str, str]] | None":
    """The settings on ONE ``export`` line: ``[(key, value, piece), ...]``.

    ``export A="1" B=2 C`` is an ordinary way to write this file, and each word
    of it is either a plain assignment or a bare name to export — so each
    assignment is a setting in its own right, and ``piece`` (``A="1"``) is that
    setting as a line that stands alone. None when ANY word is something else
    (a value that needs a shell, ``+=``, a glued quote, an option): then the
    caller falls back to treating the line as one statement, i.e. to reporting
    it rather than guessing at half of it.

    Only for ``export``. Without it (``A=1 B=2``) the two readers of this file
    disagree — a shell sets both, systemd's EnvironmentFile sets A to
    ``1 B=2`` — and a line they disagree on is not applied."""
    items: "list[tuple[str, str, str]]" = []
    pos, n = 0, len(stmt)
    while pos < n:
        ch = stmt[pos]
        if ch in " \t":
            pos += 1
            continue
        if ch == "#" and (pos == 0 or stmt[pos - 1] in " \t"):
            break                            # a trailing comment
        km = _ENV_NAME_RE.match(stmt, pos)
        if km is None:
            return None
        end = km.end()
        if end >= n or stmt[end] in " \t":
            pos = end                        # a bare name: exported, nothing to read
            continue
        if stmt[end] != "=":
            return None
        rest = stmt[end + 1:]
        value, tail, is_open = _env_value(rest)
        if (is_open or value is None or (tail and tail[0] not in " \t")
                or km.group(0) in _ENV_RESERVED or any(c in value for c in _ENV_UNPASSABLE)):
            return None
        stop_at = end + 1 + (len(rest) - len(tail))
        items.append((km.group(0), value, stmt[pos:stop_at]))
        pos = stop_at
    return items


def _shell_scan(s: str) -> "tuple[bool, bool]":
    """``(open, structural)`` for a line that is NOT a plain assignment.

    ``open``: a shell would keep reading past the end of this line (unclosed
    quote / substitution / group, or a trailing backslash). ``structural``: the
    line joins or groups commands, so what follows it may not run as written.
    A deliberately coarse scan that errs towards True — a real shell lexer is
    the only thing that gets every case right, and stopping early loses a
    setting where guessing on would invent one."""
    quote = ""
    stack: "list[bool]" = []                 # True = a bare ( or {, False = $( or ${
    ticks = 0
    structural = False
    i, n = 0, len(s)
    while i < n:
        ch = s[i]
        if quote == "'":
            if ch == "'":
                quote = ""
        elif ch == "\\":
            if i + 1 >= n:
                return True, structural
            i += 1
        elif ch == "`":
            ticks += 1
        elif ch == "$" and s[i + 1:i + 2] in ("(", "{"):
            stack.append(False)
            i += 1
        elif quote == '"':
            if ch == '"':
                quote = ""
            elif ch in ")}" and stack and not stack[-1]:
                stack.pop()
        elif ch in "'\"":
            quote = ch
        elif ch == "#" and (i == 0 or s[i - 1] in " \t"):
            break                            # a comment runs to the end of the line
        elif ch in "({":
            stack.append(True)
            structural = True
        elif ch in ")}":
            if not stack:
                return True, True            # unbalanced: assume it is not ours to read
            structural = stack.pop() or structural
        elif ch in ";&|<>":
            # `<` and `>` too, not only `<<`: `KEY=<your-key-here>`, a template
            # placeholder left in, is a SYNTAX ERROR to bash, which abandons the
            # rest of a sourced file at that line. Reading on past it accepted
            # settings no shell ever applied.
            if False not in stack:           # inside $( ... ) it is that command's business
                structural = True
        i += 1
    return bool(quote) or bool(stack) or ticks % 2 == 1, structural


def parse_env_file(text: str) -> dict:
    """Read the plain ``KEY=value`` settings out of a babs.local.env.

    Understands both layouts bootstrap.sh has written (``export KEY="v"`` lines,
    and ``KEY="v"`` lines closed by one ``export A B ...``) plus ordinary hand
    edits: single- or double-quoted values, bare words, comments, ``unset``.

    Returns ``{vars, raw, lines, unset, problems, complete, plain}``:

    * ``vars`` — the settings a shell sourcing the file would end up with, for
      every line that can be read with certainty. The last assignment wins.
    * ``raw`` — per key, each assignment line as written (minus a leading
      ``export``), including ones whose value could not be worked out. It is
      what lets a caller carry a setting over verbatim without re-quoting it, so
      it holds only keys that CAN be carried over line by line. Left out
      entirely: a key whose value runs on to the next line or whose line is
      shell code (copying the first line of a multi-line value leaves a quote
      open in the other file, and everything after it — the closing ``export``
      included — becomes part of that value); a key the file ``unset`` (copying
      its earlier lines would set it again); a key that shares a line with
      another assignment; and a key that is set again below the point where
      reading stopped.
    * ``lines`` — the same lines as ``raw``, as ``(key, line)`` in FILE order. A
      line that reads another variable (``B="$A/x"``) means something only in
      its place among the others, so whoever copies them keeps that order.
    * ``problems`` — one short note per line that was not applied. Notes carry
      line numbers and key names only, NEVER values: this file is where API keys
      live and the notes are shown on screen and logged.
    * ``complete`` — False when reading stopped early because the lines below
      could not be trusted (an open quote, or shell control flow).
    * ``unset`` — names the file ``unset`` and did not set again: a shell
      sourcing it ends up WITHOUT them even if it started with them.
    * ``plain`` — True when the file is nothing but comments, readable settings
      and ``export`` lines, i.e. when ``vars`` + ``raw`` say everything it says.
      False as soon as a line was not applied, reading stopped early, or the
      file ``unset`` something — a caller that rewrites the file key by key
      cannot then promise to have kept its meaning.

    Two readings follow systemd's ``EnvironmentFile=`` — the nightly unit, babs'
    other consumer of this file — rather than a sourcing shell, on purpose:

    * an assignment counts whether or not the file exports it (a shell would
      keep an un-exported one to itself; the unit, and so this, passes it on to
      the job);
    * a Windows line ending is a line ending. A shell keeps the carriage return
      as the last character of the value — a model name ending in CR, which
      nothing can find — and that is nobody's intent."""
    values: "dict[str, str]" = {}
    raw: "dict[str, list[str]]" = {}
    order: "list[tuple[str, str]]" = []      # (key, line) in FILE order, for `lines`
    gone: "set[str]" = set()                 # names the file `unset` and did not set again
    problems: "list[str]" = []
    complete = True
    unsets = False
    rows = str(text or "").split("\n")

    def retire(key: str) -> None:
        """This key's lines can no longer be copied anywhere on their own."""
        raw.pop(key, None)
        order[:] = [item for item in order if item[0] != key]

    def stop(num: int) -> None:
        """Reading ends at line ``num``, so nothing from there down is known —
        INCLUDING a further assignment to a key read above it. `A=1` followed by
        an `if` that sets A again leaves A, in a shell, at a value this cannot
        state; the earlier one must not stand in for it (the same rule as for an
        unreadable line, applied to the lines never reached)."""
        rest = "\n".join(rows[num - 1:])
        again = [key for key in dict.fromkeys([*values, *raw, *sorted(gone)])
                 if _env_reassigned_in(key, rest)]
        for key in again:
            values.pop(key, None)
            retire(key)
            gone.discard(key)
        if again:
            problems.append(f"line {num} ({', '.join(again)}): set again at or below this "
                            "line, where reading stopped - not applied")

    def changed_by(stmt: str, num: int, skip: "str | None" = None) -> None:
        """A line that was NOT applied may still have changed a key read above it:
        `declare -x K="new"`, `export "K=new"`, `unset -v K`, `printf -v K x`,
        `K[0]=x`, `: "${K:=x}"`. That key's earlier value is then not the truth."""
        hit = [key for key in dict.fromkeys([*values, *raw, *sorted(gone)])
               if key != skip and _env_reassigned_in(key, stmt)]
        for key in hit:
            values.pop(key, None)
            retire(key)
            gone.discard(key)
        if hit:
            problems.append(f"line {num} ({', '.join(hit)}): changed by this line in a "
                            "way that can't be read - not applied")

    for num, line in enumerate(rows, 1):
        # Blanks are SPACE and TAB, as they are to bash and to systemd. Python's
        # bare .strip() also eats a no-break space, a form feed, U+2028 ... — and a
        # line that starts with one (pasted from a web page) is "command not found"
        # to a shell and an invalid key to systemd, so accepting it here made
        # SpliceCraft the only reader that applied it.
        body = line.rstrip("\r").strip(" \t")
        if num == 1 and body.startswith("\ufeff"):
            # A byte-order mark glues itself to the first word, so neither reader
            # sees line 1 for what it looks like — not even as a comment.
            after = body[1:].strip(" \t")
            if after and not after.startswith("#"):
                problems.append("line 1: starts with an invisible byte-order mark, so "
                                "neither a shell nor systemd reads it - not applied")
            continue
        if not body or body.startswith("#"):
            continue
        stmt, exported = body, False
        m = re.match(r"export[ \t]+", stmt)
        if m:
            stmt, exported = stmt[m.end():], True
        km = _ENV_NAME_RE.match(stmt)
        op = stmt[km.end():km.end() + 2] if km else ""
        items = _env_export_items(stmt) if exported else None
        if items:
            # `export A="1" B=2 C`: every word is a plain setting or a bare name.
            # Each setting goes in under its OWN piece, so one can be carried
            # over without the other. (No setting at all — `export A B` — is the
            # names-only line handled below.)
            for key, value, piece in items:
                values[key] = value
                gone.discard(key)
                raw.setdefault(key, []).append(piece)
                order.append((key, piece))
            continue
        if km and (op[:1] == "=" or op == "+="):
            key = km.group(0)
            append = op == "+="
            gone.discard(key)                # assigned again: no longer just "unset"
            if key in _ENV_RESERVED:
                values.pop(key, None)
                retire(key)
                problems.append(f"line {num} ({key}): is a name the shell keeps for itself - "
                                "not applied")
                continue
            raw.setdefault(key, []).append(stmt)
            order.append((key, stmt))
            value, tail, is_open = _env_value(stmt[km.end() + (2 if append else 1):])
            if is_open:
                values.pop(key, None)
                retire(key)                  # not a line that can be carried over (see `raw`)
                problems.append(f"line {num} ({key}): its value runs past the end of the "
                                "line - nothing after it was read")
                complete = False
                stop(num)
                break
            rest_of_line = tail.strip(" \t")
            clean = not rest_of_line or (tail[:1] in " \t" and rest_of_line.startswith("#"))
            if (clean and value is not None and not append
                    and not any(c in value for c in _ENV_UNPASSABLE)):
                values[key] = value
                continue
            # The shell's value for this key is now something we cannot state, so
            # an EARLIER readable assignment must not stand in for it.
            values.pop(key, None)
            others = _ENV_ASSIGN_IN_TAIL_RE.findall(tail) if not clean else []
            if others:
                # `A="1" B="2"` sets BOTH in a shell, so B's older value is no longer
                # the truth either — and the line cannot be carried over for A alone:
                # copied under a file that sets B deliberately, it would set B back.
                retire(key)
                for other in others:
                    values.pop(other, None)
                    retire(other)
            is_open, structural = _shell_scan(stmt)
            if is_open or structural:
                retire(key)                  # likewise: it may not be whole on this line
                problems.append(f"line {num} ({key}): is shell code, not a plain setting - "
                                "nothing after it was read")
                complete = False
                stop(num)
                break
            changed_by(stmt, num, skip=key)
            problems.append(
                f"line {num} ({key}): needs a shell to work out - not applied" if clean else
                f"line {num} ({key}): has more on its line than one plain value - "
                "not applied")
            continue
        bare = _ENV_TRAILING_COMMENT_RE.sub("", stmt).rstrip(" \t")
        if exported and _ENV_NAMES_RE.match(bare):
            continue                         # `export A B C` - names only, nothing to read
        if not exported and _ENV_ALLEXPORT_RE.match(bare):
            continue                         # `set -a` only changes what gets exported
        if (not exported and bare[:5] == "unset" and bare[5:6] in (" ", "\t")
                and _ENV_NAMES_RE.match(bare[5:].strip(" \t"))):
            unsets = True
            for name in re.split(r"[ \t]+", bare[5:].strip(" \t")):
                values.pop(name, None)
                retire(name)                 # carrying its old lines over would set it again
                gone.add(name)
            continue
        is_open, structural = _shell_scan(stmt)
        first = re.split(r"[ \t]+", stmt, maxsplit=1)[0]
        # `models[0` with no `]`: bash goes on reading the subscript on the lines below.
        unclosed = bool(km) and op[:1] == "[" and "]" not in stmt[km.end():]
        if is_open or structural or unclosed or first in _ENV_STOP_WORDS:
            problems.append(f"line {num}: is shell code, not a setting - nothing after it "
                            "was read")
            complete = False
            stop(num)
            break
        changed_by(stmt, num)
        if first in ("source", "."):
            # Whatever that file sets is invisible from here. Said by name, because
            # "why does the job not have my API key" is otherwise unanswerable. The
            # settings ABOVE it are kept: the usual reason for such a line is a
            # separate file of keys, and systemd — which skips the line — runs the
            # nightly job on exactly those settings.
            problems.append(f"line {num}: reads another file - not followed, so "
                            "nothing it sets is applied")
            continue
        problems.append(f"line {num}: is not a KEY=value line - ignored")
    return {"vars": values, "raw": raw, "lines": order, "unset": sorted(gone),
            "problems": problems, "complete": complete,
            "plain": complete and not problems and not unsets}


def read_engine_env(home) -> dict:
    """The checkout's ``babs.local.env``, read and parsed. Never raises.

    Returns :func:`parse_env_file`'s dict plus ``path``, ``present`` and
    ``text``. An absent file is not a problem (bb_config's defaults apply); one
    that cannot be read, is oversized or is not UTF-8 yields no settings and
    says why in ``problems``."""
    out = {"path": "", "present": False, "text": "", "vars": {}, "raw": {}, "lines": [],
           "unset": [], "problems": [], "complete": True, "plain": True}
    if home is None:
        return out
    try:
        path = os.path.join(os.fspath(home), ENGINE_ENV_FILE)
        out["path"] = path
        if not os.path.isfile(path):         # also False for a FIFO: never block on one
            return out
        out["present"] = True
        with open(path, "rb") as fh:
            blob = fh.read(_ENGINE_ENV_MAX_BYTES + 1)
    except (OSError, TypeError, ValueError) as exc:
        out["problems"] = [f"could not be read ({type(exc).__name__})"]
        out["complete"] = out["plain"] = False
        return out
    if len(blob) > _ENGINE_ENV_MAX_BYTES:
        out["problems"] = [f"is larger than {_ENGINE_ENV_MAX_BYTES // 1024} KiB - not read"]
        out["complete"] = out["plain"] = False
        return out
    try:
        text = blob.decode("utf-8")
    except UnicodeDecodeError:
        out["problems"] = ["is not valid UTF-8 - not read"]
        out["complete"] = out["plain"] = False
        return out
    out.update(parse_env_file(text))
    out["text"] = text
    return out


# The one setting that is NOT taken from the file. Which knowledge pack a job
# works on is decided per launch by SpliceCraft — the default pack for a paper
# search, a merge re-index and a page ingest; a session's own pack for Learn; the
# private one for the library index — and recall then searches those same packs.
# A `BABS_PACK=` line pinned in the file for the engine's own shell would send a
# merged session's chunks to be embedded in the wrong pack (never recallable) and
# scraped papers to a corpus recall does not read. An ambient BABS_PACK is left
# exactly as it always was.
ENGINE_ENV_PER_LAUNCH = frozenset({"BABS_PACK"})

_ENV_PROBLEMS_LOGGED: "dict[str, tuple]" = {}


def engine_env(home, base: "dict | None" = None) -> dict:
    """The environment a babs script launched from ``home`` must be given.

    ``base`` (default: this process's environment) overlaid with the checkout's
    ``babs.local.env`` — the FILE wins, exactly as it does for the two consumers
    babs already has (``venv/bin/activate`` re-assigns each variable; systemd's
    EnvironmentFile overrides the unit's inherited environment). That is the
    point: a job SpliceCraft launches now runs on the same model, the same
    embedder and the same Ollama host as tonight's scheduled update and as the
    user's own activated shell. A name the file ``unset`` is removed, as a shell
    would. Anything a caller sets per launch (``BABS_PACK``) goes on top of the
    returned dict, so it still wins over both — and ``BABS_PACK`` itself is never
    taken from the file (:data:`ENGINE_ENV_PER_LAUNCH`).

    Always returns a new dict; never raises."""
    env = dict(os.environ if base is None else base)
    if home is None:
        return env
    info = read_engine_env(home)
    for name in info["unset"]:               # the file says: run WITHOUT this one
        if name not in ENGINE_ENV_PER_LAUNCH:
            env.pop(name, None)
    env.update({key: value for key, value in info["vars"].items()
                if key not in ENGINE_ENV_PER_LAUNCH})
    if info["problems"]:
        # Once per distinct file state, not once per launch: recall runs this on
        # every chat turn and a note that repeats is a note that gets ignored.
        try:
            st = os.stat(info["path"])
            sig = (st.st_mtime_ns, st.st_size)
        except OSError:
            sig = (0, 0)
        if _ENV_PROBLEMS_LOGGED.get(info["path"]) != sig:
            _ENV_PROBLEMS_LOGGED[info["path"]] = sig
            _log.warning("BABS: %s - %d line(s) not applied: %s", ENGINE_ENV_FILE,
                         len(info["problems"]), "; ".join(info["problems"][:8]))
    return env


def _shown_host(value: str) -> str:
    """An Ollama host as it may be SHOWN: scheme, host, port and path — never the
    userinfo, the query or the fragment, any of which can carry a credential.

    Cut by hand, at the LAST ``@``: a password is not obliged to be URL-encoded,
    and one holding ``/``, ``?`` or ``#`` ends the authority early for every real
    URL parser — ``https://user:pa/ss@host`` came back from the redactor unchanged,
    and went to the tab, the log and ``babs-status``. Erring this way can at worst
    show too little of an address; it cannot show a secret."""
    text = str(value).strip()
    scheme = ""
    m = re.match(r"[A-Za-z][A-Za-z0-9+.-]*://", text)   # only at the START: a `://` further
    if m:                                               # in belongs to a query string
        scheme, text = m.group(0), text[m.end():]
    text = text.lstrip("/")
    if "@" in text:
        text = text.rsplit("@", 1)[1]
    for mark in ("?", "#"):
        if mark in text:
            text = text.split(mark, 1)[0] + mark + "…"
    return _shown(scheme + text)


def _shown(value: str) -> str:
    """A file- or environment-supplied value made safe to PUT ON SCREEN: capped,
    and every non-printing character (an escape sequence, a stray tab or
    carriage return inside quotes) turned into a visible ``?``. Replaced rather
    than dropped, so a model name that fails because of one shows why."""
    return "".join(ch if ch.isprintable() else "?" for ch in str(value)[:200])


def engine_config(home, base: "dict | None" = None) -> dict:
    """What a babs job launched from ``home`` will run on, for showing the user.

    ``{env_file, chat_model, embed_model, ollama_host, sources, empty, problems}``
    — ``sources`` says, per value, whether it came from ``babs.local.env``, the
    ``environment`` or bb_config's ``default``. Only these three values are
    surfaced, never the file's other keys (it is where API keys go), and a
    ``user:pass@`` in the host is stripped.

    ``empty`` names a MODEL variable that is set to nothing. bb_config reads
    ``os.getenv(key, default)``, which returns the empty string for it rather
    than the default, so the job gets a model named "" and fails — reporting the
    default here would describe a run that is not going to happen. (An empty
    ``OLLAMA_HOST`` is different: the client itself falls back to localhost.)"""
    info = read_engine_env(home)
    ambient = dict(os.environ if base is None else base)
    empty: "list[str]" = []

    def pick(key: str, default: str, falls_back: bool) -> "tuple[str, str]":
        if key in info["vars"]:
            got, src = info["vars"][key], ENGINE_ENV_FILE
        elif key in ambient and key not in info["unset"]:
            got, src = ambient[key], "environment"
        else:
            return default, "default"
        got = str(got or "").strip()         # a caller's `base` may hold a non-string
        if got:
            return got, src
        if falls_back:
            return default, "default"
        empty.append(key)
        return "", src

    chat, chat_src = pick("BABS_CHAT_MODEL", ENGINE_DEFAULT_CHAT_MODEL, False)
    embed, embed_src = pick("BABS_EMBED_MODEL", ENGINE_DEFAULT_EMBED_MODEL, False)
    host, host_src = pick("OLLAMA_HOST", DEFAULT_OLLAMA_HOST, True)
    notes = list(info["problems"])
    if len(notes) > _ENGINE_MAX_NOTES:       # a 64 KiB file of junk is ~13,000 of them
        notes = notes[:_ENGINE_MAX_NOTES] + [
            f"... and {len(notes) - _ENGINE_MAX_NOTES} more lines not applied"]
    return {"env_file": bool(info["present"]),
            "chat_model": _shown(chat), "embed_model": _shown(embed),
            "ollama_host": _shown_host(host),
            "sources": {"chat_model": chat_src, "embed_model": embed_src,
                        "ollama_host": host_src},
            "empty": empty,
            "problems": notes}


# What SpliceCraft runs in the checkout, and the command-line flag each call
# depends on: (key, script, flag or None, what it powers). A script that exists
# but predates its flag is as unusable as a missing one — it dies on argparse
# half-way through a job, in a log nobody is watching.
ENGINE_REQUIREMENTS = (
    ("search",     "bb_snowball.py",  "--search",     "paper search (Europe PMC)"),
    ("search_oa",  "bb_ingest.py",    "--search",
     "paper search (OpenAlex / CORE / CGSpace / DOAJ)"),
    ("index",      "bb_index.py",     None,           "embedding what was collected"),
    ("learn",      "bb_learn.py",     None,           "Background Learning"),
    ("recall",     "rag_bot.py",      "--retrieve",   "corpus recall in chat"),
    ("memory",     "bb_memory.py",    None,           "Babs' saved memories"),
    ("ingest_url", "bb_websearch.py", "--ingest-url", "saving a web page to the corpus"),
)
_ENGINE_MARKERS = ("bb_config.py", "bb_snowball.py")
_ENGINE_SCRIPT_MAX_BYTES = 2 * 1024 * 1024


def is_engine_checkout(home) -> bool:
    """True if ``home`` holds a babs checkout of ANY vintage (never raises)."""
    try:
        base = os.fspath(home)
        return any(os.path.isfile(os.path.join(base, m)) for m in _ENGINE_MARKERS)
    except (OSError, TypeError, ValueError):
        return False


def _script_declares_flag(path: str, flag: str) -> bool:
    """Does this script know ``flag``? Read, not run: asking the script itself
    (``--help``) imports chromadb and costs seconds per probe.

    Matches the flag as a whole token ANYWHERE in the source, not only as a
    quoted argparse literal. The two ways of being wrong are not equal: calling
    an old script capable just runs a step that fails in its log, as it always
    did, whereas calling a current script incapable skips a step that works and
    makes ``babs-setup`` refuse a good checkout. So the test leans towards
    "capable" and survives the engine re-spelling how it declares its options.
    (Checked against the real pre-Learn checkout: it still names every flag
    that commit lacks.)"""
    try:
        with open(path, "rb") as fh:
            blob = fh.read(_ENGINE_SCRIPT_MAX_BYTES)
    except OSError:
        return False
    token = rb"(?<![\w-])" + re.escape(flag.encode("ascii")) + rb"(?![\w-])"
    return re.search(token, blob) is not None


def engine_capabilities(home) -> "dict[str, bool]":
    """Which of the things SpliceCraft shells this checkout can actually do —
    one bool per :data:`ENGINE_REQUIREMENTS` key. Never raises."""
    caps = {}
    for key, script, flag, _what in ENGINE_REQUIREMENTS:
        try:
            path = os.path.join(os.fspath(home), script)
            ok = os.path.isfile(path) and (not flag or _script_declares_flag(path, flag))
        except (OSError, TypeError, ValueError):
            ok = False
        caps[key] = bool(ok)
    return caps


def engine_missing(home, caps: "dict[str, bool] | None" = None) -> "list[str]":
    """What the checkout lacks, as the user would type it: ``bb_learn.py`` for an
    absent script, ``bb_ingest.py --search`` for one that predates its flag.
    Empty when the checkout can do everything this SpliceCraft asks of it.
    ``caps`` reuses an :func:`engine_capabilities` result instead of re-reading."""
    if caps is None:
        caps = engine_capabilities(home)
    out = []
    for key, script, flag, _what in ENGINE_REQUIREMENTS:
        if caps.get(key):
            continue
        try:
            present = os.path.isfile(os.path.join(os.fspath(home), script))
        except (OSError, TypeError, ValueError):
            present = False
        out.append(f"{script} {flag}" if (flag and present) else script)
    return out


def engine_branch(home) -> "str | None":
    """The branch the checkout is on, read from ``.git/HEAD`` (no git subprocess).
    None when it cannot be told: not a git checkout, a worktree, a detached HEAD."""
    try:
        with open(os.path.join(os.fspath(home), ".git", "HEAD"), "rb") as fh:
            head = fh.read(512).decode("utf-8", "replace").strip()
    except (OSError, TypeError, ValueError):
        return None
    prefix = "ref: refs/heads/"
    if not head.startswith(prefix):
        return None
    name = head[len(prefix):].strip()
    if not name or len(name) > 200 or any(
            ch.isspace() or not ch.isprintable() for ch in name):
        return None                          # not a ref name git itself would accept
    if name == ".invalid":
        # What git writes into HEAD for a checkout that keeps its refs in a reftable:
        # a placeholder for tools that read the file. The branch is not readable from
        # here, and calling it ".invalid" sent the user to "switch to main" from main.
        return None
    return name


# ── Is the corpus still growing? ───────────────────────────────────────────────
ENGINE_TIMER = "babs-update.timer"
ENGINE_STALE_DAYS = 2      # == bb_status.STALE_RUN_DAYS
ENGINE_HUNG_HOURS = 3      # == bb_status.HUNG_RUN_HOURS
_ENGINE_HEALTH_MAX_BYTES = 4 * 1024 * 1024


def _parse_utc(stamp) -> "_datetime | None":
    """A babs health stamp (``2026-12-20T08:33:21Z``) as an aware datetime."""
    if not isinstance(stamp, str):
        return None
    s = stamp.strip()[:40]
    if s.endswith(("Z", "z")):
        s = s[:-1] + "+00:00"                # fromisoformat only takes "Z" from 3.11
    try:
        dt = _datetime.fromisoformat(s)
    except ValueError:
        return None
    return dt if dt.tzinfo is not None else dt.replace(tzinfo=_timezone.utc)


def engine_timer_state(config_home: "str | None" = None) -> str:
    """Whether the nightly self-update is scheduled: ``enabled`` / ``disabled`` /
    ``not-installed``, or ``unknown`` where there is no systemd user manager to
    ask (macOS, Windows — a cron job cannot be seen from here).

    Read from the unit files rather than ``systemctl``: enabling a timer IS
    creating its ``timers.target.wants`` symlink, so the answer is on disk, and
    a status line that repaints on every tab switch must not fork a process."""
    if not sys.platform.startswith("linux"):
        return "unknown"
    try:
        base = (config_home or os.environ.get("XDG_CONFIG_HOME")
                or os.path.join(os.path.expanduser("~"), ".config"))
        unit_dir = os.path.join(base, "systemd", "user")
        if not os.path.isfile(os.path.join(unit_dir, ENGINE_TIMER)):
            return "not-installed"
        wanted = os.path.join(unit_dir, "timers.target.wants", ENGINE_TIMER)
        return "enabled" if os.path.lexists(wanted) else "disabled"
    except (OSError, TypeError, ValueError):
        return "unknown"


def engine_update_state(home, *, now: "_datetime | None" = None,
                        config_home: "str | None" = None) -> dict:
    """The self-update's last outcome, from ``knowledge_base/health.json`` (which
    babs' update.sh stamps) plus the timer's on/off state. Files only; never
    raises.

    ``{status, last_start, last_finish, last_fail, accepted, age_days, stale,
    hung, timer}`` — ``status`` is babs' own ``ok`` / ``failed`` / ``running``,
    or None when no update has ever been recorded. ``stale`` is True when the
    last SUCCESSFUL run is older than :data:`ENGINE_STALE_DAYS` (babs' own
    threshold) and False when there has never been one: a corpus that has not
    started is not one that has stopped, and the caller words them apart."""
    out = {"status": None, "last_start": None, "last_finish": None, "last_fail": None,
           "accepted": None, "age_days": None, "stale": False, "hung": False,
           "timer": engine_timer_state(config_home)}
    health = None
    try:
        path = os.path.join(os.fspath(home), "knowledge_base", "health.json")
        if os.path.isfile(path) and os.path.getsize(path) <= _ENGINE_HEALTH_MAX_BYTES:
            with open(path, encoding="utf-8") as fh:
                health = json.load(fh)
    except (OSError, ValueError, TypeError, RecursionError):
        health = None                        # RecursionError: JSON nested thousands deep
    if not isinstance(health, dict):
        return out
    now = now or _util_now()
    if now.tzinfo is None:                   # a naive `now` would raise on the subtraction
        try:
            now = now.astimezone()
        except (OverflowError, OSError, ValueError):     # datetime.min and friends
            now = now.replace(tzinfo=_timezone.utc)
    status = health.get("update_status")
    out["status"] = status if status in ("ok", "failed", "running") else None
    for field, key in (("last_start", "last_update_start"),
                       ("last_finish", "last_update_finish"),
                       ("last_fail", "last_update_fail")):
        dt = _parse_utc(health.get(key))
        out[field] = dt.isoformat() if dt else None
    accepted = health.get("crawl_accepted")
    if isinstance(accepted, int) and not isinstance(accepted, bool) and accepted >= 0:
        out["accepted"] = accepted
    finished = _parse_utc(health.get("last_update_finish"))
    if finished is not None:
        age = (now - finished).total_seconds() / 86400.0
        out["age_days"] = round(max(age, 0.0), 2)
        out["stale"] = age > ENGINE_STALE_DAYS
    started = _parse_utc(health.get("last_update_start"))
    if out["status"] == "running" and started is not None:
        out["hung"] = (now - started).total_seconds() > ENGINE_HUNG_HOURS * 3600
    return out
