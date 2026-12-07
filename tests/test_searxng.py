"""SearXNG — the open, self-hosted web-search provider (issue #33).

A vendor proposed adding their commercial API as an optional web-search
backend. They had aimed correctly: `_web_search` already was one provider in
front of a narrow `{title, url, snippet}` contract. The seam was real, so it
got filled with something OPEN instead — AGPL, self-hosted, keyless, and the
query never leaves a box the user runs.

**The load-bearing test class here is `TestSearxngRefusesAnSsrfPivot`.** A
self-hosted instance is loopback or LAN by nature, so this provider cannot go
through `_build_hardened_url_opener` (which asserts a PUBLIC host). Two things
replace that guard, and both are asserted below:

  1. `searxng_base_url` is NOT in `_AGENT_SETTINGS_ALLOWLIST` — an agent that
     could set it would aim it at `169.254.169.254` and read the cloud-metadata
     reply back out of `results`.
  2. Redirects are refused outright. A SearXNG never legitimately 3xx's a
     search, and following one is exactly the pivot that turns a trusted local
     URL into a fetch of somewhere else.
"""
from __future__ import annotations

import http.server
import json
import threading

import pytest

import splicecraft as sc
import splicecraft_search as _search


# ── A fake SearXNG, so nothing in this file touches the network ──────────────
class _Handler(http.server.BaseHTTPRequestHandler):
    """Scripted responses. `mode` is set per-server by the fixture."""

    mode = "ok"
    # Set by a test to serve one exact body, for response shapes that have no
    # business being a named `mode`.
    payload_override = None

    # Signature matches `BaseHTTPRequestHandler.log_message` exactly —
    # `*a` made `format` position-only and tripped pyright's
    # reportIncompatibleMethodOverride, which is a release gate.
    def log_message(self, format, *args):   # noqa: A002  (base class name)
        """Swallow the per-request log line; keeps pytest output clean."""

    def do_GET(self):                   # noqa: N802  (stdlib casing)
        if type(self).payload_override is not None:
            body = type(self).payload_override
            self.send_response(200)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)
            return
        m = type(self).mode
        if m == "403":
            self.send_error(403, "format not enabled")
            return
        if m == "redirect":
            # The SSRF pivot: bounce to the cloud-metadata endpoint.
            self.send_response(302)
            self.send_header("Location",
                             "http://169.254.169.254/latest/meta-data/")
            self.end_headers()
            return
        if m == "html":
            body = b"<html><body>not json</body></html>"
            ctype = "text/html"
        elif m == "huge":
            body = b'{"results": []}' + b" " * (
                _search._SEARXNG_MAX_RESPONSE_BYTES + 10)
            ctype = "application/json"
        elif m == "junk_rows":
            body = json.dumps({"results": [
                "a string, not a dict",
                None,
                {"title": "real", "url": "https://e.test/1",
                 "content": "snip"},
            ]}).encode()
            ctype = "application/json"
        elif m == "no_results_key":
            body = json.dumps({"query": "x"}).encode()
            ctype = "application/json"
        else:
            body = json.dumps({"results": [
                {"title": "First <b>hit</b>", "url": "https://e.test/1",
                 "content": "snippet <i>one</i>"},
                {"title": "Second", "url": "https://e.test/2",
                 "snippet": "via the snippet key"},
                {"title": "Third", "url": "https://e.test/3",
                 "content": "three"},
            ]}).encode()
            ctype = "application/json"
        self.send_response(200)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)


@pytest.fixture
def searxng():
    """Start a fake SearXNG on loopback; yields a `set_mode -> base_url`."""
    srv = http.server.HTTPServer(("127.0.0.1", 0), _Handler)
    t = threading.Thread(target=srv.serve_forever, daemon=True)
    t.start()

    def _base(mode: str = "ok") -> str:
        _Handler.mode = mode
        return f"http://127.0.0.1:{srv.server_address[1]}"

    try:
        yield _base
    finally:
        srv.shutdown()
        srv.server_close()


class TestSearxngUrlNormalisation:
    """A malformed setting must DEGRADE to "unset", never raise — the
    `ollama_base()` contract. Raising would make every search blow up on a
    typo instead of falling through to the next provider."""

    @pytest.mark.parametrize("raw,want", [
        ("", ""),
        ("   ", ""),
        (None, ""),
        ("localhost:8080", "http://localhost:8080"),
        ("http://localhost:8080", "http://localhost:8080"),
        ("http://localhost:8080/", "http://localhost:8080"),
        # a URL pasted out of a browser carries /search; appending the
        # endpoint again would give /search/search
        ("http://localhost:8080/search", "http://localhost:8080"),
        ("https://searx.example.test", "https://searx.example.test:443"),
        # reverse-proxied under a path prefix
        ("https://e.test/searxng", "https://e.test:443/searxng"),
        ("https://e.test/searxng/search", "https://e.test:443/searxng"),
        ("[::1]:8080", "http://[::1]:8080"),
        ("host:99999", ""),          # .port raises ValueError
        ("host:abc", ""),
        ("ftp://host", ""),
        ("file:///etc/passwd", ""),
    ])
    def test_normalises_or_degrades(self, raw, want):
        assert sc._searxng_base(raw) == want


class TestProviderPrecedence:
    def test_searxng_wins_over_brave(self):
        """It keeps the query on the user's own box, so it goes first."""
        assert _search._web_search_provider(
            "a-brave-key", "http://localhost:8080") == "SearXNG (self-hosted)"

    def test_brave_when_no_searxng(self):
        assert _search._web_search_provider("a-brave-key", "") == "Brave"

    def test_duckduckgo_is_the_floor(self):
        assert _search._web_search_provider("", "") == (
            "DuckDuckGo (best-effort)")

    def test_a_malformed_searxng_url_falls_through_rather_than_winning(self):
        """The failure mode that matters: a typo must not silently disable
        the provider the user DID configure correctly."""
        assert _search._web_search_provider(
            "a-brave-key", "host:99999") == "Brave"

    def test_the_reported_provider_matches_the_one_web_search_uses(self,
                                                                  searxng):
        """One source of truth. Three surfaces answering one question three
        ways is what issue #34 was; `_web_search_provider` exists so the
        agent response, Settings and these tests cannot drift apart."""
        base = searxng("ok")
        assert _search._web_search_provider("k", base) == "SearXNG (self-hosted)"
        hits = _search._web_search("q", 10, "k", base)
        # It really did use SearXNG: these titles only exist on the fake.
        assert [h["title"] for h in hits][:1] == ["First hit"]


class TestSearxngResults:
    def test_results_map_onto_the_shared_contract(self, searxng):
        hits = _search._searxng_search("plasmid", 10, searxng("ok"))
        assert len(hits) == 3
        assert hits[0] == {"title": "First hit",
                           "url": "https://e.test/1",
                           "snippet": "snippet one"}

    def test_html_is_stripped_from_titles_and_snippets(self, searxng):
        hits = _search._searxng_search("q", 10, searxng("ok"))
        for h in hits:
            assert "<" not in (h["title"] or "")
            assert "<" not in (h["snippet"] or "")

    def test_either_content_or_snippet_key_is_accepted(self, searxng):
        """SearXNG emits `content`; some versions/engines emit `snippet`."""
        hits = _search._searxng_search("q", 10, searxng("ok"))
        assert hits[1]["snippet"] == "via the snippet key"

    def test_max_hits_is_honoured(self, searxng):
        assert len(_search._searxng_search("q", 2, searxng("ok"))) == 2

    def test_non_dict_rows_are_dropped_not_crashed_on(self, searxng):
        hits = _search._searxng_search("q", 10, searxng("junk_rows"))
        assert [h["title"] for h in hits] == ["real"]

    def test_a_response_with_no_results_key_is_empty_not_an_error(self,
                                                                 searxng):
        assert _search._searxng_search("q", 10, searxng("no_results_key")) == []


class TestSearxngFailuresAreNamed:
    """Every refusal carries the number or the fix — never a bare falsehood
    and never a silent empty list, which would read as "no results"."""

    def test_403_names_the_actual_misconfiguration(self, searxng):
        """The single most likely mistake: SearXNG's JSON API is OFF by
        default and a disabled format answers 403."""
        with pytest.raises(RuntimeError) as exc:
            _search._searxng_search("q", 10, searxng("403"))
        msg = str(exc.value)
        assert "403" in msg
        assert "formats" in msg and "settings.yml" in msg

    def test_html_instead_of_json_says_so(self, searxng):
        with pytest.raises(RuntimeError, match="did not return JSON"):
            _search._searxng_search("q", 10, searxng("html"))

    def test_an_oversized_response_is_capped(self, searxng):
        with pytest.raises(RuntimeError, match="cap"):
            _search._searxng_search("q", 10, searxng("huge"))

    def test_an_unreachable_instance_is_named_not_silent(self):
        # Port 1 on loopback: nothing listens, connection refused fast.
        with pytest.raises(RuntimeError, match="cannot reach"):
            _search._searxng_search("q", 10, "http://127.0.0.1:1")


class TestSearxngRefusesAnSsrfPivot:
    """The load-bearing class. See the module docstring."""

    def test_a_redirect_is_refused(self, searxng):
        """A SearXNG never legitimately redirects a search. Following one
        would let a trusted local URL fetch `169.254.169.254` — the classic
        pivot — and hand the reply back inside `results`."""
        with pytest.raises(RuntimeError) as exc:
            _search._searxng_search("q", 10, searxng("redirect"))
        # Surfaced as an HTTP failure, and the metadata host is NEVER fetched.
        assert "302" in str(exc.value) or "redirect" in str(exc.value).lower()

    def test_the_opener_has_a_redirect_refusing_handler(self):
        """Asserted structurally too, because the behavioural test above
        would also pass if the fake server simply stopped redirecting."""
        import urllib.request
        opener = _search._searxng_opener()
        handlers = [type(h).__name__ for h in opener.handlers]
        assert any("NoRedirect" in n for n in handlers), handlers
        # And it must NOT be the plain stdlib redirect handler.
        for h in opener.handlers:
            if isinstance(h, urllib.request.HTTPRedirectHandler):
                assert type(h).__name__ != "HTTPRedirectHandler", (
                    "the stdlib redirect handler would follow the pivot")

    def test_the_setting_is_not_agent_writable(self):
        """THE control that makes the loopback carve-out acceptable: only a
        human sets this URL. An agent able to set it has an SSRF primitive.
        Same rule as `allow_online_lookups` and the API keys."""
        import splicecraft_agent as _ag
        assert "searxng_base_url" not in _ag._AGENT_SETTINGS_ALLOWLIST

    def test_the_setting_is_a_known_settings_key(self):
        """It must still validate + persist like any other setting, or it
        would be dropped on load as unknown."""
        assert "searxng_base_url" in sc._SETTINGS_SCHEMA

    def test_the_url_is_not_treated_as_a_secret(self):
        """Deliberate, and the same call `ot2_host` gets: it is a URL, not a
        credential, and redacting it would make a typo undebuggable in a
        diagnostic bundle. Asserted so the choice is visible rather than
        accidental."""
        import splicecraft_dataaccess as _da
        assert "searxng_base_url" not in _da._SENSITIVE_SETTING_KEYS
        # ...while the things that ARE credentials still are.
        assert "brave_search_api_key" in _da._SENSITIVE_SETTING_KEYS


class TestSearxngHardening:
    """Self-audit of this provider before it shipped. Every case below was a
    crash, a silent substitution or a credential leak when first written."""

    # ── A hostile / wrong-shaped response must refuse, never crash ───────
    @pytest.mark.parametrize("mode,payload", [
        ("dict", b'{"results": {"a": 1}}'),
        ("string", b'{"results": "nope"}'),
        ("int", b'{"results": 7}'),
        ("toplevel_list", b'[1, 2, 3]'),
    ])
    def test_a_non_list_results_is_refused_not_crashed_on(
            self, searxng, mode, payload):
        """`(results or [])[:n]` slices whatever it is handed: a dict raised
        `KeyError: slice(None, 5, None)` and an int `TypeError: not
        subscriptable`. Both are an unhandled 500 out of the endpoint rather
        than a named refusal."""
        base = searxng("ok")
        _Handler.payload_override = payload
        try:
            with pytest.raises(RuntimeError) as exc:
                _search._searxng_search("q", 5, base)
        finally:
            _Handler.payload_override = None
        assert "results" in str(exc.value).lower()

    def test_a_null_results_is_simply_empty(self, searxng):
        """Distinct from the above: `null` legitimately means no hits."""
        base = searxng("ok")
        _Handler.payload_override = b'{"results": null}'
        try:
            assert _search._searxng_search("q", 5, base) == []
        finally:
            _Handler.payload_override = None

    def test_a_row_without_a_url_is_dropped(self, searxng):
        """A hit with no URL is unusable to every caller, and returning
        `{"url": None}` pushes the None downstream into Babs' citations."""
        base = searxng("ok")
        _Handler.payload_override = (
            b'{"results":[{"title":"no url","content":"c"},'
            b'{"title":"good","url":"https://e.test/1","content":"c"}]}')
        try:
            hits = _search._searxng_search("q", 5, base)
        finally:
            _Handler.payload_override = None
        assert [h["title"] for h in hits] == ["good"]
        assert all(h["url"] for h in hits)

    # ── URL parsing ─────────────────────────────────────────────────────
    def test_port_zero_is_refused_not_silently_defaulted(self):
        """`port = p.port or DEFAULT` is the `or` trap: port 0 is falsy, so
        `host:0` became `host:8080` — a DIFFERENT target than the user named,
        chosen silently. The same bug class `_coerce_feature_strand` exists
        to prevent."""
        assert sc._searxng_base("host:0") == ""
        assert sc._searxng_base("http://host:0") == ""

    def test_embedded_credentials_are_refused_with_a_reason(self):
        """Refused rather than stripped. This setting is deliberately NOT in
        `_SENSITIVE_SETTING_KEYS` (it is a URL, not a credential), so a
        password pasted into it would ride out in plaintext in a diagnostic
        bundle and the Settings screen — the `[INV-147]` leak class.
        Silently dropping the userinfo is just as bad: basic auth then fails
        with an unexplained 401."""
        base, problem = _search._searxng_resolve(
            "http://user:pass@searx.example.test:8080")
        assert base == ""
        assert "credential" in problem.lower() or "password" in problem.lower()
        # ...and the reason must not quote the secret back into a message that
        # lands in the Settings screen and the log.
        assert "user:pass" not in problem
        assert "pass@" not in problem

    def test_an_absurdly_long_url_is_refused(self):
        assert sc._searxng_base("http://" + "a" * 5000 + ".test") == ""

    def test_resolve_and_base_never_disagree(self):
        """One parse, one truth: `_searxng_base` is defined as
        `_searxng_resolve(...)[0]`, so a case cannot normalise one way for
        the search path and another for the Settings validator."""
        # UNSET is not a problem — it means the provider does not apply, and
        # the next one in the chain answers. So it is the one input that
        # yields neither a base nor a complaint.
        for blank in ["", "   ", None]:
            assert _search._searxng_resolve(blank) == ("", "")
            assert sc._searxng_base(blank) == ""
        # For anything actually typed, exactly one of the two is set.
        for raw in ["localhost:8080", "host:0", "host:abc", "ftp://x",
                    "http://u:p@h:1/x", "http://h:8080/search",
                    "https://e.test/searxng", "http://" + "a" * 5000]:
            base, problem = _search._searxng_resolve(raw)
            assert sc._searxng_base(raw) == base
            assert bool(base) != bool(problem), (raw, base, problem)

    def test_every_refusal_carries_a_reason(self):
        """A problem string is what the Settings screen shows, so an empty
        one would be a dialog that refuses without saying why."""
        for raw in ["host:0", "host:abc", "ftp://x", "file:///etc/passwd",
                    "http://u:p@h:1", "http://" + "a" * 5000]:
            _, problem = _search._searxng_resolve(raw)
            assert problem and len(problem) > 15, (raw, problem)
