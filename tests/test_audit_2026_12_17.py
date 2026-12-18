"""test_audit_2026_12_17 — the cosmetic + agentic-side-door audit.

Two unrelated classes, both found by scanning registries and by driving the real UI
rather than by reading prose:

1. **A wholesale settings restore was a side door around the human-only settings
   gate.** `_AGENT_SETTINGS_ALLOWLIST` deliberately omits the egress gates
   (`allow_online_*`), the SSRF-shaped `searxng_base_url`, `hmm_db_allow_http` and
   every API credential, and says so in as many words: "The credential / egress keys
   ... stay OUT on purpose", "only the human ... can arm it, so an autonomous agent
   can't flip it on itself". But `_AGENT_BACKUP_LABELS` maps `"settings"` to
   `_SETTINGS_FILE`, and settings.json uses the same `{"key","value"}` entries
   envelope as every other data file — so `restore-backup` wrote a whole previous
   generation over the live one and re-armed every one of those keys, with a 200 and
   no warning. The GUI does not even offer settings restore
   (`RestoreFromBackupModal._TARGETS` excludes it).

   The same trust question was already answered once, for an archive someone can SEND
   you (`_import_migrate_archive`): keep THIS machine's values for the keys that decide
   where code runs, which robot is driven and which egress is open. That rule is reused
   here rather than respun — and the key set it is built from had drifted, missing
   `searxng_base_url` (added three weeks earlier, in v1.3.22, as a documented SSRF
   vector) and every credential.

2. **Input placeholders that render clipped.** Textual crops a placeholder with no
   ellipsis, so an incomplete hint is indistinguishable from a complete one. Worst is
   the OT-2 host example, which clipped to `opentrons.l` — a plausible WRONG hostname,
   the same shape as a coordinate range clipped mid-number.
"""
from __future__ import annotations

import pytest

import splicecraft as sc
# The trust-key set lives in the backup sibling and is NOT re-exported on the hub
# (`tests/public_surface_baseline.json` pins that surface byte-for-byte), so it is
# imported from where it actually lives rather than through `sc.`.
import splicecraft_backup as sc_backup
# The real-HTTP fixture lives with the agent-API suite; `/tools` has to be
# driven through the server, because calling the handler directly is what
# hid the first version of the dropped-parameter bug.
from tests.test_agent_api import http_server, tiny_app  # noqa: F401

# Keys whose own source comments declare them human-only for a SECURITY reason:
# egress gates, an SSRF-shaped URL, and credentials.
_EGRESS_AND_CREDENTIAL_KEYS = (
    "allow_online_search",
    "allow_online_lookups",
    "searxng_base_url",
    "hmm_db_allow_http",
    "brave_search_api_key",
    "patentsview_api_key",
    "plasmidsaurus_client_id",
    "plasmidsaurus_client_secret",
)


def _h(name):
    return sc._state._AGENT_HANDLERS[name][0]


def _two_generations(armed: dict, disarmed: dict) -> str:
    """Write `armed`, then `disarmed`, and return a source_path for the armed one.

    The second `_save_settings` rotates the first generation to a backup, which is
    exactly the state an agent finds: the human turned something off, and the old
    value is still sitting in a `.bak` the agent may restore.
    """
    sc._save_settings(armed)
    sc._save_settings(disarmed)
    rows = _h("list-backups")(None, {"label": "settings"})
    body = rows[0] if isinstance(rows, tuple) else rows
    backups = body.get("backups") or []
    assert backups, "no settings backup generations were produced"
    return str(backups[0]["source_path"])


class TestSettingsRestoreIsNotASideDoor:
    """`restore-backup` must not hand an agent a key the allowlist withholds."""

    def test_the_keys_really_are_withheld_from_the_agent(self):
        """Control: this is the gate the rest of the class is about."""
        for key in _EGRESS_AND_CREDENTIAL_KEYS:
            assert key not in sc._AGENT_SETTINGS_ALLOWLIST, (
                f"{key} is agent-settable; this test's premise is stale")

    def test_restore_cannot_rearm_an_egress_gate(self):
        src = _two_generations(
            {"allow_online_search": True, "allow_online_lookups": True},
            {"allow_online_search": False, "allow_online_lookups": False},
        )
        resp = _h("restore-backup")(None, {"label": "settings",
                                           "source_path": src})
        body = resp[0] if isinstance(resp, tuple) else resp
        assert body.get("ok") or body.get("error"), body
        assert sc._get_setting("allow_online_search") is not True, (
            "an agent re-armed the online-BLAST egress gate through a backup "
            "restore")
        assert sc._get_setting("allow_online_lookups") is not True

    def test_restore_cannot_repoint_the_searxng_url(self):
        """The v1.3.22 comment names this exact risk: an agent that can set this
        key could aim it at the cloud-metadata endpoint and read the reply out of
        the search results."""
        src = _two_generations(
            {"searxng_base_url": "http://169.254.169.254"},
            {"searxng_base_url": ""},
        )
        _h("restore-backup")(None, {"label": "settings", "source_path": src})
        assert sc._get_setting("searxng_base_url") in ("", None), (
            "an agent repointed the web-search backend through a backup restore")

    def test_restore_cannot_reinstate_a_credential(self):
        src = _two_generations(
            {"brave_search_api_key": "BSA-old-key",
             "plasmidsaurus_client_secret": "secret-old"},
            {"brave_search_api_key": "", "plasmidsaurus_client_secret": ""},
        )
        _h("restore-backup")(None, {"label": "settings", "source_path": src})
        assert sc._get_setting("brave_search_api_key") in ("", None)
        assert sc._get_setting("plasmidsaurus_client_secret") in ("", None)

    def test_the_response_says_which_keys_it_kept(self):
        """Silence would be the wrong refusal: the caller must be able to tell a
        restore that landed whole from one that was partly withheld."""
        src = _two_generations(
            {"allow_online_search": True, "show_restr": True},
            {"allow_online_search": False, "show_restr": False},
        )
        resp = _h("restore-backup")(None, {"label": "settings",
                                           "source_path": src})
        body = resp[0] if isinstance(resp, tuple) else resp
        kept = body.get("kept_local_settings")
        assert kept, f"restore did not report withheld keys: {body}"
        assert "allow_online_search" in kept

    def test_an_ordinary_setting_still_restores(self):
        """Control — the fix must withhold the trust keys, not break the feature."""
        src = _two_generations(
            {"show_restr": True, "restr_min_len": 4},
            {"show_restr": False, "restr_min_len": 6},
        )
        _h("restore-backup")(None, {"label": "settings", "source_path": src})
        assert sc._get_setting("show_restr") is True, (
            "a non-sensitive setting was not restored")
        assert sc._get_setting("restr_min_len") == 4

    def test_other_labels_are_untouched_by_the_settings_special_case(self):
        """Control — the library label must still restore entries normally."""
        sc._save_library([{"name": "p1", "gb": "", "added": "2026-01-01"}])
        sc._save_library([])
        rows = _h("list-backups")(None, {"label": "plasmid_library"})
        body = rows[0] if isinstance(rows, tuple) else rows
        backups = body.get("backups") or []
        if not backups:
            pytest.skip("no library backup generation produced")
        resp = _h("restore-backup")(None, {"label": "plasmid_library",
                                           "source_path": str(backups[0]["source_path"])})
        out = resp[0] if isinstance(resp, tuple) else resp
        assert out.get("ok"), out
        assert out.get("entries_restored") == 1


class TestTrustKeySetDoesNotDrift:
    """A guard that silently stops covering a new key is indistinguishable from a
    clean tree — the `test_sweep27` lesson. These assert the RELATIONSHIP, so the
    next egress or credential setting cannot drift out of the trust set."""

    def test_every_secret_is_trust_protected(self):
        missing = sorted(set(sc._SENSITIVE_SETTING_KEYS)
                         - set(sc_backup._MIGRATE_TRUST_SETTING_KEYS))
        assert not missing, (
            "a settings key is redacted as a secret but a sent migrate archive "
            f"(or a restored backup) can still decide it: {missing}")

    def test_every_declared_egress_and_credential_key_is_trust_protected(self):
        missing = [k for k in _EGRESS_AND_CREDENTIAL_KEYS
                   if k not in sc_backup._MIGRATE_TRUST_SETTING_KEYS]
        assert not missing, (
            "these keys are withheld from the agent allowlist for a security "
            f"reason but are not in the trust set: {missing}")

    def test_no_trust_key_is_agent_settable(self):
        """The two registries must not contradict each other."""
        overlap = sorted(set(sc_backup._MIGRATE_TRUST_SETTING_KEYS)
                         & set(sc._AGENT_SETTINGS_ALLOWLIST))
        assert not overlap, (
            f"a key is both trust-protected and agent-settable: {overlap}")


class TestSettingsSchemaCoversWhatIsPersisted:
    """`_SETTINGS_SCHEMA` is the documented contract for what is persisted, and it
    is what type-validates a hand-edited or downgrade-round-tripped settings.json.
    A key an agent may WRITE and the Settings screen may TOGGLE, but the schema does
    not know, is outside that validation."""

    def test_every_agent_settable_key_is_in_the_schema(self):
        missing = sorted(set(sc._AGENT_SETTINGS_ALLOWLIST)
                         - set(sc._SETTINGS_SCHEMA))
        assert not missing, (
            f"agent-settable keys absent from _SETTINGS_SCHEMA: {missing}")


class TestAnAffirmationGateDoesNotReadARefusalAsConsent:
    """Once Babs has offered to save something, `_babs_effective_request`
    appends her own question to the user's next message when it opens with a
    yes — that is what lets a bare "yes" reach the save gate. But `please` was
    in the affirmation set, and the negation strip runs per clause, so BOTH
    "please check the GC content" and "please don't save them" re-injected a
    save verb the user never asked for. An explicit refusal read as consent."""

    OFFER = "Here are the primers. Would you like me to save them to your library?"

    def _intent(self, msg: str) -> str:
        return sc._babs_effective_request(msg, self.OFFER)

    def test_an_explicit_refusal_does_not_reinject_the_offer(self):
        got = self._intent("please don't save them")
        assert "Yes to:" not in got, (
            f"a refusal was turned into consent: {got!r}")

    def test_a_yes_followed_by_a_refusal_does_not_reinject_the_offer(self):
        got = self._intent("yes, but don't save them")
        assert "Yes to:" not in got, got

    def test_politeness_alone_is_not_an_affirmation(self):
        got = self._intent("please check the GC content of the forward one")
        assert "Yes to:" not in got, (
            f"a polite unrelated request was read as a yes: {got!r}")

    def test_a_real_yes_still_reaches_the_gate(self):
        """Control — the whole reason the re-injection exists. These must keep
        working: a bare yes to her offer was refused before it was added."""
        for msg in ("yes", "yes please", "sure, go ahead", "ok", "do it"):
            got = self._intent(msg)
            assert "Yes to:" in got, f"{msg!r} no longer reaches the gate: {got!r}"


class TestEgressingReadsAreGatedOnceaTurnIsTainted:
    """`_BABS_URL_EGRESS_ENDPOINTS`' own comment gives the rule — "reads are
    exactly how a steered model would carry data OUT ... and taint only ever
    gated writes" — and then applies it to two endpoints. The eleven that
    actually ship content (`blast-online` ships the SEQUENCE) were reads, so
    the `if write:` gate never saw them, and were not URL fetches, so the
    egress gate never saw them either: they ran unprompted in every autonomy
    mode, read-only included."""

    async def _rig(self, pilot, app, monkeypatch, mode="auto"):
        """The real dispatcher and the real gate; only `_agent_invoke` — the
        I/O boundary — is stubbed, so the logic under test actually runs."""
        from tests.test_babs import _babs_screen
        scr = await _babs_screen(pilot, app)
        scr._autonomy = mode
        prompts: list = []
        monkeypatch.setattr(
            scr, "_ask_tool_approval",
            lambda ep, body, *, physical=False, tainted=False, egress=False:
            prompts.append((ep, tainted, egress)) or False)
        monkeypatch.setattr(
            sc, "_agent_invoke",
            lambda app_, ep, body, source=None: ({"ok": True, "ep": ep}, 200))
        return scr, prompts

    async def test_blast_online_asks_once_the_turn_has_read_other_text(
            self, monkeypatch):
        from tests.test_babs import _babs_hermetic, _TERM
        _babs_hermetic(monkeypatch)
        app = sc.PlasmidApp()
        async with app.run_test(size=_TERM) as pilot:
            await pilot.pause()
            scr, prompts = await self._rig(pilot, app, monkeypatch)
            # Untainted: the user's own lookup runs straight through, and
            # tains the turn (blast-online is in _BABS_TAINTING_ENDPOINTS).
            assert scr._dispatch_agent_endpoint(
                "blast-online", {"query": "ACGT"})["status"] == 200
            assert prompts == [], "an untainted lookup must not nag"
            assert scr._turn_tainted is True
            # Tainted: shipping the sequence out now asks first.
            out = scr._dispatch_agent_endpoint("blast-online",
                                                {"query": "ACGT"})
            assert prompts == [("blast-online", True, True)], prompts
            assert "declined" in out.get("error", ""), out

    async def test_a_query_string_lookup_is_gated_too(self, monkeypatch):
        from tests.test_babs import _babs_hermetic, _TERM
        _babs_hermetic(monkeypatch)
        app = sc.PlasmidApp()
        async with app.run_test(size=_TERM) as pilot:
            await pilot.pause()
            scr, prompts = await self._rig(pilot, app, monkeypatch)
            scr._dispatch_agent_endpoint("read-url", {})   # taints, no url
            assert scr._turn_tainted is True
            prompts.clear()
            scr._dispatch_agent_endpoint("web-search", {"query": "x"})
            assert prompts == [("web-search", True, True)], prompts

    async def test_read_only_mode_is_gated_as_well(self, monkeypatch):
        """Reads are allowed in read-only mode, so this is the mode where an
        unguarded egressing read was most clearly wrong — `read-url`'s comment
        already says the URL question applies "read-only included"."""
        from tests.test_babs import _babs_hermetic, _TERM
        _babs_hermetic(monkeypatch)
        app = sc.PlasmidApp()
        async with app.run_test(size=_TERM) as pilot:
            await pilot.pause()
            scr, prompts = await self._rig(pilot, app, monkeypatch,
                                            mode="readonly")
            scr._dispatch_agent_endpoint("recall-knowledge", {"query": "x"})
            assert scr._turn_tainted is True
            prompts.clear()
            scr._dispatch_agent_endpoint("uniprot-search", {"query": "x"})
            assert prompts == [("uniprot-search", True, True)], prompts

    async def test_an_untainted_turn_is_never_gated(self, monkeypatch):
        """Control — the gate keys on taint, so an ordinary user-initiated
        session must run every lookup without a single question."""
        from tests.test_babs import _babs_hermetic, _TERM
        _babs_hermetic(monkeypatch)
        app = sc.PlasmidApp()
        async with app.run_test(size=_TERM) as pilot:
            await pilot.pause()
            scr, prompts = await self._rig(pilot, app, monkeypatch)
            for name in ("uniprot-search", "genbank-search", "taxon-search"):
                scr._turn_tainted = False
                scr._dispatch_agent_endpoint(name, {"query": "x"})
            assert prompts == [], prompts


class TestEveryFixedRowHasAHeightAndEveryDialogHasABox:
    """The v1.2.25 lesson, twice. A `Horizontal` with no CSS height inside a
    flex parent takes `1fr`: at 120x36 the Sequencing button rows collapsed to
    one row, and a Button is 3 rows, so "Fetch by item code" and "View
    verification report" rendered as a bare line with no label. And
    `SelectionExportModal` (issue #29) shipped with no CSS at all, so it
    painted full-bleed with no border and four different button widths."""

    async def _screen(self, size):
        sc.PlasmidApp._skip_seed = True
        app = sc.PlasmidApp()
        app._preload_record = None
        app._preload_demo_record = sc._make_demo_record()
        return app

    @pytest.mark.parametrize("size", [(160, 48), (120, 36), (100, 30)])
    async def test_the_sequencing_button_rows_can_hold_a_button(self, size):
        app = await self._screen(size)
        async with app.run_test(size=size) as pilot:
            await pilot.pause()
            await pilot.pause(0.25)
            app.action_open_sequencing()
            await pilot.pause()
            await pilot.pause(0.5)
            for wid in ("#psaurus-api-fetch-row", "#general-report-btns"):
                row = app.screen.query_one(wid)
                assert row.region.height >= 3, (
                    f"{wid} is {row.region.height} rows at {size}; a Button "
                    f"needs 3, so its label does not render")

    async def test_the_selection_export_dialog_is_a_bounded_centred_box(self):
        size = (120, 40)
        app = await self._screen(size)
        async with app.run_test(size=size) as pilot:
            await pilot.pause()
            await pilot.pause(0.25)
            app.push_screen(sc.SelectionExportModal(
                label="GFP CDS", bp=720, span_text="1,200..1,920",
                has_cds=True))
            await pilot.pause()
            await pilot.pause(0.4)
            box = app.screen.query_one("#sel-export-box")
            assert box.region.width < size[0], "dialog is full-bleed"
            assert box.region.height < size[1], "dialog fills the terminal"
            assert box.region.x > 0, "dialog is not centred"
            widths = {b.region.width for b in app.screen.query("Button")}
            assert len(widths) == 1, (
                f"the chooser's buttons are ragged: {sorted(widths)}")


class TestToolsReadsItsPostBody:
    """`/tools` is served pre-dispatch and built its payload from the QUERY
    STRING whatever the method, so `POST /tools {"filter": "primer"}` — the
    form the route's own comment recommends, and what
    `splicecraft-cli call tools --json` sends — dropped the filter and
    returned the whole ~150 KB catalogue. That is the `[INV-202]` budget
    failure the filter exists to prevent, surviving in the half of the route
    nobody had driven. Tested through real HTTP: calling the handler directly
    is exactly what hid the first version of this bug."""

    def test_post_honours_filter(self, http_server):
        from tests.test_agent_api import _http
        base, token, _app = http_server
        status, payload = _http(f"{base}/tools", method="POST",
                                body={"filter": "primer"}, token=token)
        assert status == 200, payload
        assert payload.get("filter") == "primer", (
            f"POST /tools dropped its own filter: keys={sorted(payload)}")
        assert "total_matches" in payload, payload
        assert len(payload.get("tools") or []) <= 25, (
            f"filter ignored: {len(payload.get('tools') or [])} tools back")

    def test_get_still_honours_the_query_string(self, http_server):
        """Control — the working half must keep working."""
        from tests.test_agent_api import _http
        base, token, _app = http_server
        status, payload = _http(f"{base}/tools?filter=primer", token=token)
        assert status == 200, payload
        assert payload.get("filter") == "primer", payload

    def test_a_malformed_post_body_is_a_clean_400(self, http_server):
        import urllib.error
        import urllib.request
        base, token, _app = http_server
        req = urllib.request.Request(f"{base}/tools", data=b"{not json",
                                     method="POST")
        req.add_header("Authorization", f"Bearer {token}")
        req.add_header("Content-Type", "application/json")
        try:
            with urllib.request.urlopen(req, timeout=5) as resp:
                status = resp.status
        except urllib.error.HTTPError as exc:
            status = exc.code
        assert status == 400, status


class TestExportRegionDescribesItselfTheSameWayTwice:
    """`start == n` and `start == 0` name the same base on a circle. Both
    returned the right bases, but one reported `wraps: true` and a defline
    reading `301..5` on a 300 bp molecule. The 2026-12-06 fix covered the
    EMPTY case (`start == n, end == 0`); the non-empty one was left."""

    def _rec(self, n=300):
        from Bio.Seq import Seq
        from Bio.SeqRecord import SeqRecord
        rec = SeqRecord(Seq("GAAGT" * (n // 5)), id="CANVASPL",
                        name="CANVASPL")
        rec.annotations["topology"] = "circular"
        return rec

    class _App:
        _unsaved = False

    def _call(self, rec, start, end):
        app = self._App()
        app._current_record = rec
        return _h("export-region")(app, {"start": start, "end": end,
                                         "kind": "nt"})

    def test_both_spellings_of_the_same_region_agree(self):
        rec = self._rec()
        a = self._call(rec, 300, 5)
        b = self._call(rec, 0, 5)
        a = a[0] if isinstance(a, tuple) else a
        b = b[0] if isinstance(b, tuple) else b
        assert a.get("ok") and b.get("ok"), (a, b)
        assert a["wraps"] == b["wraps"] is False, (a["wraps"], b["wraps"])
        assert a["start_1based"] == b["start_1based"] == 1, (
            f"start=300 on a 300 bp molecule reported base "
            f"{a['start_1based']}")
        assert a["bp"] == b["bp"] == 5

    def test_a_genuine_wrap_still_says_so(self):
        """Control — the flag must still be true when the span really does
        run past the origin."""
        out = self._call(self._rec(), 295, 10)
        out = out[0] if isinstance(out, tuple) else out
        assert out.get("ok"), out
        assert out["wraps"] is True, out
        assert out["bp"] == 15, out

    def test_a_tail_ending_at_the_last_base_does_not_wrap(self):
        """Control — `end == n` means 'through the last base', so it must not
        be folded to 0 and relabelled as a wrap."""
        out = self._call(self._rec(), 295, 300)
        out = out[0] if isinstance(out, tuple) else out
        assert out.get("ok"), out
        assert out["wraps"] is False, out
        assert out["bp"] == 5, out


class TestAutoDetectEntryVectorsRefusesWhatItCannotScan:
    """The only 5xx in ~7,700 hostile-payload calls, plus its quiet twin: an
    unknown grammar id answered `{"ok": true, "summary": ""}` — the same
    answer as "nothing to detect", so a typo read as a clean scan.
    `check-acceptor-vector` 404s the same bad id."""

    def test_an_unhashable_grammar_id_is_a_400_not_a_500(self):
        for bad in ([{"a": 1}], [["gb_l0"]], [1, 2, 3]):
            resp = _h("auto-detect-entry-vectors")(None, {"grammar_ids": bad})
            assert isinstance(resp, tuple), f"{bad!r} did not refuse: {resp}"
            assert resp[1] == 400, (bad, resp)

    def test_an_unknown_grammar_id_is_refused_not_silently_clean(self):
        resp = _h("auto-detect-entry-vectors")(
            None, {"grammar_ids": ["no_such_grammar_xyz"]})
        assert isinstance(resp, tuple), f"answered clean: {resp}"
        assert resp[1] == 404, resp
        assert "no_such_grammar_xyz" in str(resp[0]), resp

    def test_a_real_scan_reports_what_it_scanned(self):
        """Control — a legitimate call still works, and now says what it
        looked at so an empty summary is distinguishable from no scan."""
        resp = _h("auto-detect-entry-vectors")(None, {})
        body = resp[0] if isinstance(resp, tuple) else resp
        assert body.get("ok"), body
        assert "entries_scanned" in body and "grammar_ids" in body, body


class TestADestinationPickerCanTellItsRowsApart:
    """A DataTable cell given a bare `str` is parsed as Rich markup, and a
    bracket run that happens to name a STYLE is swallowed. `Archive [2026]`
    survives; `Lab stock [red]` and `Lab stock [green]` both paint as
    `Lab stock `. Colour words in brackets are the normal way to name
    fluorophore constructs, so this is a real naming shape — and here it chose
    the destination of a MOVE between two rows the user cannot tell apart."""

    async def test_two_style_named_collections_do_not_paint_alike(self):
        from textual.widgets import DataTable
        names = ["Lab stock [red]", "Lab stock [green]", "Archive [2026]"]
        app = sc.PlasmidApp()
        app._skip_seed = True
        async with app.run_test(size=(120, 40)) as pilot:
            await pilot.pause()
            await pilot.pause(0.2)
            app.push_screen(sc._PrimerMoveCopyModal("move", names, 2))
            await pilot.pause()
            await pilot.pause(0.3)
            t = app.screen.query_one("#pmove-table", DataTable)
            # `get_row` hands back what was STORED, so comparing those would
            # pass on the broken tree and prove nothing. The mangling happens
            # when DataTable paints a bare `str` through
            # `default_cell_formatter`, so run the cell through the same
            # function the table does and compare what the user would see.
            from textual.widgets._data_table import default_cell_formatter
            painted = []
            for rk in t.rows:
                shown = default_cell_formatter(t.get_row(rk)[0])
                painted.append(shown.plain if hasattr(shown, "plain")
                               else str(shown))
            assert len(set(painted)) == len(names), (
                f"rows paint identically: {painted}")
            for want in names:
                assert want in painted, f"{want!r} lost its tag: {painted}"


class TestTheOperatorSeesTheTokenWarning:
    """`--workbench-dir` publishes the bearer token to anything that can
    connect. The code said "Say so once, out loud" and then used `_log`, which
    has one RotatingFileHandler and `propagate = False` — so the one
    security-relevant line of the three printed at launch was the only one the
    operator could not see."""

    def test_the_warning_reaches_stderr(self, monkeypatch, capsys, tmp_path):
        from tests.test_workbench import _main_with
        root = tmp_path / "ui"
        root.mkdir()
        (root / "index.html").write_text("<html><head></head></html>",
                                          encoding="utf-8")
        app = _main_with(monkeypatch, ["splicecraft",
                                       "--workbench-dir", str(root)])
        assert app is not None
        err = capsys.readouterr().err
        assert "bearer token" in err, (
            f"the token warning never reached the operator: {err!r}")


class TestPlaceholdersFitTheirInput:
    """A clipped placeholder is a silent instruction. `from bp` rendered as
    `from b`, and the OT-2 host example `192.168.1.56 / opentrons.local` rendered
    as `192.168.1.56 / opentrons.l` — a plausible WRONG hostname."""

    @pytest.mark.parametrize("opener,screen_name", [
        ("open_crispr",    "CrisprGuideModal"),
        ("open_synthesis", "SynthesisScreen"),
        ("open_autolab",   "AutolabScreen"),
    ])
    async def test_no_placeholder_is_clipped(self, opener, screen_name):
        sc.PlasmidApp._skip_seed = True
        app = sc.PlasmidApp()
        app._preload_record = None
        app._preload_demo_record = sc._make_demo_record()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.25)
            getattr(app, f"action_{opener}")()
            await pilot.pause()
            await pilot.pause(0.45)
            clipped = []
            for inp in app.screen.query("Input"):
                ph = getattr(inp, "placeholder", "") or ""
                room = inp.content_size.width
                if ph and room and len(ph) > room:
                    clipped.append((inp.id, room, ph, ph[:room]))
            assert not clipped, (
                f"{screen_name}: placeholder(s) render clipped with no ellipsis: "
                + "; ".join(f"{i} fits {r} but is {p!r} -> renders {s!r}"
                            for i, r, p, s in clipped))
