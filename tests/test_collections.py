"""
test_collections — plasmid collection persistence + CollectionsModal flows.

Covers:
  * `_load_collections` / `_save_collections` envelope round-trip + legacy
    bare-list back-compat (matches sacred invariant #7).
  * CollectionsModal: save current library as a new collection, load
    (replace), delete, name-collision rejection.
  * Auto-load of the first library entry on PlasmidApp startup.
"""
from __future__ import annotations

import json
import os

import pytest
import splicecraft as sc


# ── Persistence round-trip ─────────────────────────────────────────────────────

class TestCollectionsPersistence:
    def test_empty_load(self):
        # Fresh tmp file → no collections yet.
        assert sc._load_collections() == []

    def test_save_load_round_trip(self):
        # Test data uses `id == sanitize(name)` so the embedded-
        # plasmid id-name backfill (PIT-36) is a no-op on reload.
        sample = [
            {"name": "yeast", "description": "S. cerevisiae plasmids",
             "plasmids": [{"id": "P1", "name": "P1", "size": 100,
                           "gb_text": "FAKE"}]},
            {"name": "ecoli", "description": "E. coli toolkit",
             "plasmids": []},
        ]
        sc._save_collections(sample)
        sc._state._collections_cache = None  # force a cold reload from disk
        sc._state._collections_backfill_done = False
        out = sc._load_collections()
        assert len(out) == 2
        assert out[0]["name"] == "yeast"
        assert out[0]["plasmids"][0]["id"] == "P1"
        assert out[1]["name"] == "ecoli"

    def test_envelope_schema_on_disk(self):
        sc._save_collections([{"name": "t", "plasmids": []}])
        raw = json.loads(sc._state._COLLECTIONS_FILE.read_text())
        assert raw.get("_schema_version") == 1
        assert isinstance(raw.get("entries"), list)

    def test_legacy_bare_list_loads(self):
        """Pre-envelope save format must still load (sacred invariant #7)."""
        sc._state._COLLECTIONS_FILE.write_text(
            json.dumps([{"name": "legacy", "plasmids": []}])
        )
        sc._state._collections_cache = None
        out = sc._load_collections()
        assert len(out) == 1
        assert out[0]["name"] == "legacy"

    def test_non_dict_entries_dropped(self):
        sc._state._COLLECTIONS_FILE.write_text(json.dumps({
            "_schema_version": 1,
            "entries": [{"name": "ok", "plasmids": []}, "garbage", 42, None],
        }))
        sc._state._collections_cache = None
        out = sc._load_collections()
        assert len(out) == 1
        assert out[0]["name"] == "ok"


# ── Modal flows ────────────────────────────────────────────────────────────────

class TestCollectionsModalFlows:
    async def test_save_current_library_as_collection(self):
        # Seed a non-empty library. App startup auto-creates a "Main
        # Collection" wrapping it, then the modal Save adds "myset"
        # alongside.
        sc._save_library([{"id": "X", "name": "X", "size": 10,
                           "gb_text": "GB"}])
        app = sc.PlasmidApp()
        async with app.run_test(size=(140, 50)) as pilot:
            await pilot.pause()
            await app.push_screen(sc.CollectionsModal())
            await pilot.pause(0.3)
            modal = app.screen
            modal.query_one("#coll-save-name").value = "myset"
            modal.query_one("#btn-coll-save").action_press()
            await pilot.pause(0.2)
            colls = sc._load_collections()
            myset = [c for c in colls if c.get("name") == "myset"]
            assert len(myset) == 1
            assert len(myset[0]["plasmids"]) == 1
            assert myset[0]["plasmids"][0]["id"] == "X"
            # Main Collection is also present — auto-created on app start.
            assert any(c.get("name") == sc._DEFAULT_COLLECTION_NAME for c in colls)
            app.exit()

    async def test_save_rejects_duplicate_name(self):
        sc._save_collections([{"name": "dup", "plasmids": []}])
        app = sc.PlasmidApp()
        async with app.run_test(size=(140, 50)) as pilot:
            await pilot.pause()
            await app.push_screen(sc.CollectionsModal())
            await pilot.pause(0.3)
            modal = app.screen
            modal.query_one("#coll-save-name").value = "dup"
            modal.query_one("#btn-coll-save").action_press()
            await pilot.pause(0.2)
            # Still only the original collection — no new row.
            assert len(sc._load_collections()) == 1
            app.exit()

    async def test_save_rejects_blank_name(self):
        app = sc.PlasmidApp()
        async with app.run_test(size=(140, 50)) as pilot:
            await pilot.pause()
            await app.push_screen(sc.CollectionsModal())
            await pilot.pause(0.3)
            modal = app.screen
            before = sc._load_collections()
            modal.query_one("#coll-save-name").value = "   "
            modal.query_one("#btn-coll-save").action_press()
            await pilot.pause(0.2)
            # Same set as before — blank name was rejected. Main Collection
            # may have been auto-created on startup but no new entry should
            # have been added.
            after = sc._load_collections()
            assert [c.get("name") for c in after] == [c.get("name") for c in before]
            app.exit()

    async def test_load_replaces_library(self):
        # Library starts with one record; collection holds two different
        # records — Load must end with the library == collection's plasmids.
        # Test data uses `id == name` so the post-2026-05-24 id-name
        # backfill (PIT-36) is a no-op and lookup-by-id stays stable.
        sc._save_library([{"id": "old", "name": "old", "size": 1,
                           "gb_text": "GB"}])
        sc._save_collections([{
            "name": "newset",
            "plasmids": [
                {"id": "A", "name": "A", "size": 100, "gb_text": "GB"},
                {"id": "B", "name": "B", "size": 200, "gb_text": "GB"},
            ],
        }])
        app = sc.PlasmidApp()
        async with app.run_test(size=(140, 50)) as pilot:
            await pilot.pause()
            await app.push_screen(sc.CollectionsModal())
            await pilot.pause(0.3)
            modal = app.screen
            t = modal.query_one("#coll-table")
            t.move_cursor(row=0)
            modal.query_one("#btn-coll-load").action_press()
            await pilot.pause(0.3)
            lib = sc._load_library()
            ids = {e.get("id") for e in lib}
            assert ids == {"A", "B"}
            app.exit()

    async def test_delete_collection(self):
        sc._save_collections([
            {"name": "keep", "plasmids": []},
            {"name": "drop", "plasmids": []},
        ])
        app = sc.PlasmidApp()
        async with app.run_test(size=(140, 50)) as pilot:
            await pilot.pause()
            await app.push_screen(sc.CollectionsModal())
            await pilot.pause(0.3)
            modal = app.screen
            t = modal.query_one("#coll-table")
            # Cursor row 1 = "drop" (collection order on save).
            t.move_cursor(row=1)
            modal.query_one("#btn-coll-del").action_press()
            await pilot.pause(0.2)
            # Two confirmations, as in the library panel (hardening 2026-09-25).
            app.screen.query_one("#btn-colldel-yes").action_press()
            await pilot.pause(0.2)
            app.screen.query_one("#btn-scarydel-yes").action_press()
            await pilot.pause(0.2)
            names = {c["name"] for c in sc._load_collections()}
            assert names == {"keep"}
            app.exit()


# ── Auto-load first library entry on startup ──────────────────────────────────

class TestStartupAutoLoad:
    """If the library is non-empty, PlasmidApp.on_mount must call
    _apply_record on the first entry so the canvas isn't blank."""

    @pytest.fixture(autouse=True)
    def _no_seed(self, monkeypatch):
        # Suppress the first-run seed worker so it can't mask our assertions.
        monkeypatch.setattr(sc.PlasmidApp, "_seed_default_library",
                            lambda self: None)

    async def test_first_entry_loaded(self, tiny_record):
        from io import StringIO
        from Bio import SeqIO
        buf = StringIO()
        SeqIO.write(tiny_record, buf, "genbank")
        sc._save_library([{
            "id":   tiny_record.id,
            "name": tiny_record.name,
            "size": len(tiny_record.seq),
            "gb_text": buf.getvalue(),
        }])
        app = sc.PlasmidApp()
        async with app.run_test(size=(140, 50)) as pilot:
            await pilot.pause()
            await pilot.pause(0.3)
            assert app._current_record is not None
            assert app._current_record.id == tiny_record.id
            app.exit()

    async def test_empty_library_no_record(self):
        # Library empty + seed-worker patched out → canvas stays blank.
        app = sc.PlasmidApp()
        async with app.run_test(size=(140, 50)) as pilot:
            await pilot.pause()
            await pilot.pause(0.3)
            assert app._current_record is None
            app.exit()

    async def test_unparseable_first_entry_does_not_crash(self):
        sc._save_library([{
            "id":   "BROKEN",
            "name": "broken",
            "size": 0,
            "gb_text": "this is not GenBank text",
        }])
        app = sc.PlasmidApp()
        async with app.run_test(size=(140, 50)) as pilot:
            await pilot.pause()
            await pilot.pause(0.3)
            # App still up; current record falls back to None.
            assert app._current_record is None
            app.exit()

    async def test_oversized_first_entry_is_skipped(self):
        """Size guard (2026-05-22): a natural-sort-first entry above
        `_AUTOLOAD_MAX_BP` must NOT auto-load — it'd block cold start
        for multiple seconds on chloroplast / mitochondrial / BAC-
        sized records. User can still pick the row manually.

        Test contract: synthesise a stub entry with `size` over the cap
        but a small placeholder `gb_text`. If the guard didn't fire the
        parse would succeed and `_current_record` would be set; the
        guard must keep the canvas blank.
        """
        from Bio.Seq import Seq
        from Bio.SeqRecord import SeqRecord
        from io import StringIO
        from Bio import SeqIO
        # Build a tiny SeqRecord but advertise a huge `size` so the
        # natural-sort comparator picks it up and the size guard fires
        # without paying the cost of a real 100+ kb GenBank parse.
        rec = SeqRecord(Seq("A" * 100), id="HUGE", name="HUGE",
                        annotations={"molecule_type": "DNA",
                                     "topology": "circular"})
        buf = StringIO()
        SeqIO.write(rec, buf, "genbank")
        sc._save_library([{
            "id":      "HUGE",
            "name":    "HUGE",
            # 1 bp over the cap — guard must still fire.
            "size":    sc.PlasmidApp._AUTOLOAD_MAX_BP + 1,
            "gb_text": buf.getvalue(),
        }])
        app = sc.PlasmidApp()
        async with app.run_test(size=(140, 50)) as pilot:
            await pilot.pause()
            await pilot.pause(0.3)
            assert app._current_record is None, (
                "size-guarded entry must not auto-load; expected blank "
                f"canvas, got {getattr(app._current_record, 'id', '?')!r}"
            )
            app.exit()

    async def test_oversized_skip_picks_smaller_neighbor_only_if_listed_first(
            self):
        """The guard does NOT walk past an oversized first entry to
        the next sort-position. If the user's natural-sort-first row
        is oversized, the canvas stays blank — they explicitly chose
        the sort order by naming. Walking past would surprise users
        who expect the panel and canvas to share a row.

        Test: library has HUGE (over cap, natural-sort first) and
        AAA (small, natural-sort second). Canvas must stay blank.
        AAA gets loaded only when the user clicks it.
        """
        from Bio.Seq import Seq
        from Bio.SeqRecord import SeqRecord
        from io import StringIO
        from Bio import SeqIO
        recs = []
        entries = []
        for name, n in (("HUGE", 100), ("AAA", 50)):
            rec = SeqRecord(Seq("A" * n), id=name, name=name,
                            annotations={"molecule_type": "DNA",
                                         "topology": "circular"})
            recs.append(rec)
            buf = StringIO()
            SeqIO.write(rec, buf, "genbank")
            # Advertise HUGE as oversized, AAA as in-bounds.
            size = (sc.PlasmidApp._AUTOLOAD_MAX_BP + 1 if name == "HUGE"
                    else n)
            entries.append({
                "id": name, "name": name, "size": size,
                "gb_text": buf.getvalue(),
            })
        # AAA is natural-sort first ('A' < 'H'). HUGE is second.
        # Swap so the GUARDED entry is at sort position 1: natural
        # sort puts 'AAA' first, so HUGE doesn't trigger the guard.
        # Instead test the OPPOSITE: rename AAA to ZZZ so HUGE sorts
        # first.
        for entry in entries:
            if entry["name"] == "AAA":
                entry["name"] = "ZZZ"
                entry["id"]   = "ZZZ"
        sc._save_library(entries)
        app = sc.PlasmidApp()
        async with app.run_test(size=(140, 50)) as pilot:
            await pilot.pause()
            await pilot.pause(0.3)
            # HUGE sorts first ('H' < 'Z'), guard fires, canvas blank.
            assert app._current_record is None, (
                "guard must not walk past an oversized first entry; "
                f"got {getattr(app._current_record, 'id', '?')!r}"
            )
            app.exit()


# ── Main Collection migration ─────────────────────────────────────────────────

class TestMainCollectionMigration:
    """First-run behaviour: an existing library gets wrapped in
    'Main Collection' the first time the new code sees it. Active
    collection is auto-pointed at it so library writes start mirroring
    immediately."""

    @pytest.fixture(autouse=True)
    def _no_seed(self, monkeypatch):
        monkeypatch.setattr(sc.PlasmidApp, "_seed_default_library",
                            lambda self: None)

    def test_ensure_default_creates_main_with_existing_library(self):
        # Library has content, collections.json doesn't exist yet.
        # Test data uses `id == sanitize(name)` so the post-2026-05-24
        # id-name backfill (PIT-36) is a no-op on the seeded entry.
        sc._save_library([{"id": "A", "name": "A", "size": 1, "gb_text": "GB"}])
        assert sc._load_collections() == []
        sc._ensure_default_collection()
        colls = sc._load_collections()
        assert len(colls) == 1
        assert colls[0]["name"] == sc._DEFAULT_COLLECTION_NAME
        assert colls[0]["plasmids"][0]["id"] == "A"
        assert sc._get_active_collection_name() == sc._DEFAULT_COLLECTION_NAME

    def test_ensure_default_idempotent(self):
        sc._save_collections([{"name": "Existing", "plasmids": []}])
        sc._set_active_collection_name("Existing")
        sc._ensure_default_collection()
        # Did not add Main Collection; active unchanged.
        assert [c["name"] for c in sc._load_collections()] == ["Existing"]
        assert sc._get_active_collection_name() == "Existing"

    def test_ensure_default_sets_active_when_missing(self):
        # Collections present but no active set → first one becomes active.
        sc._save_collections([{"name": "First", "plasmids": []},
                              {"name": "Second", "plasmids": []}])
        # Explicitly clear any active that may have been set by save_collections
        sc._set_active_collection_name(None)
        assert sc._get_active_collection_name() is None
        sc._ensure_default_collection()
        assert sc._get_active_collection_name() == "First"

    def test_app_startup_creates_main(self):
        # Empty everything → app boot should leave a Main Collection on disk.
        assert sc._load_collections() == []
        app = sc.PlasmidApp()
        async def go():
            async with app.run_test(size=(140, 50)) as pilot:
                await pilot.pause()
                await pilot.pause(0.1)
                colls = sc._load_collections()
                assert any(c.get("name") == sc._DEFAULT_COLLECTION_NAME
                           for c in colls)
                assert sc._get_active_collection_name() == sc._DEFAULT_COLLECTION_NAME
                app.exit()
        import asyncio
        asyncio.run(go())


# ── Library/collection sync ───────────────────────────────────────────────────

class TestLibraryCollectionSync:
    """Every library mutation must mirror into the active collection so
    the two on-disk files don't drift."""

    def test_save_library_mirrors_to_active(self):
        sc._save_collections([{"name": "Active", "plasmids": []}])
        sc._set_active_collection_name("Active")
        new_entries = [{"id": "P1", "name": "p1", "size": 100, "gb_text": "GB"}]
        sc._save_library(new_entries)
        # Active collection on disk now holds the same entries.
        coll = next(c for c in sc._load_collections()
                    if c.get("name") == "Active")
        assert len(coll["plasmids"]) == 1
        assert coll["plasmids"][0]["id"] == "P1"

    def test_save_library_silent_with_no_active(self):
        # No active collection → library writes don't crash; collection
        # file stays empty.
        sc._set_active_collection_name(None)
        sc._save_library([{"id": "X", "name": "x", "size": 1, "gb_text": "GB"}])
        # No collection should have been touched.
        assert sc._load_collections() == []

    def test_save_library_with_deleted_active_no_crash(self):
        # Active points at a name that no longer exists — should silently
        # skip the mirror, never raise.
        sc._save_collections([{"name": "Stale", "plasmids": []}])
        sc._set_active_collection_name("Stale")
        sc._save_collections([])  # delete it directly
        sc._save_library([{"id": "P", "name": "p", "size": 1, "gb_text": "GB"}])
        assert sc._load_collections() == []  # still empty


# ── LibraryPanel two-mode flows ──────────────────────────────────────────────

class TestLibraryPanelModes:
    """The redesigned panel toggles between collections and plasmids
    views. Click a collection → plasmids view; ← → collections view."""

    @pytest.fixture(autouse=True)
    def _no_seed(self, monkeypatch):
        monkeypatch.setattr(sc.PlasmidApp, "_seed_default_library",
                            lambda self: None)

    async def test_starts_in_plasmids_view_when_active_set(self):
        sc._save_collections([{"name": "Pre", "plasmids": []}])
        sc._set_active_collection_name("Pre")
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.05)
            lib = app.query_one("#library", sc.LibraryPanel)
            assert lib._view_mode == "plasmids"
            assert lib.query_one("#lib-table").display is True
            assert lib.query_one("#lib-coll-table").display is False
            app.exit()

    async def test_back_button_returns_to_collections_view(self):
        sc._save_collections([{"name": "X", "plasmids": []}])
        sc._set_active_collection_name("X")
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.05)
            lib = app.query_one("#library", sc.LibraryPanel)
            assert lib._view_mode == "plasmids"
            lib.query_one("#btn-lib-back").action_press()
            await pilot.pause(0.1)
            assert lib._view_mode == "collections"
            assert lib.query_one("#lib-coll-table").display is True
            assert lib.query_one("#lib-table").display is False
            app.exit()

    async def test_back_clears_search_filter_so_collections_visible(self):
        """Regression guard for 2026-05-10 fix: typing a query in the
        plasmid-view search bar then pressing the back button used to
        carry the filter into the collections view via the shared
        ``_filter_text`` field — `_repopulate_collections` would then
        hide every collection that didn't fuzzy-match the leftover
        plasmid query, leaving the user staring at an empty collections
        panel."""
        sc._save_collections([
            {"name": "Project Alpha", "plasmids": []},
            {"name": "Project Beta",  "plasmids": []},
            {"name": "Backbones",     "plasmids": []},
        ])
        sc._set_active_collection_name("Project Alpha")
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.05)
            lib = app.query_one("#library", sc.LibraryPanel)
            # In plasmids view, simulate the user submitting a search
            # for a query that doesn't match any collection name.
            assert lib._view_mode == "plasmids"
            lib._filter_text = "thisQueryMatchesNoCollection"
            search = lib.query_one("#lib-search", sc.Input)
            search.value = "thisQueryMatchesNoCollection"
            await pilot.pause()
            # Press back.
            lib.query_one("#btn-lib-back").action_press()
            await pilot.pause(0.1)
            assert lib._view_mode == "collections"
            # The fix: filter is cleared on view-mode switch, so every
            # collection appears.
            assert lib._filter_text == ""
            assert search.value == sc._SearchInput.PREFILL
            t = lib.query_one("#lib-coll-table", sc.DataTable)
            assert t.row_count == 3, (
                f"expected 3 collections, got {t.row_count} — search "
                f"filter leaked across the view-mode switch"
            )
            app.exit()

    async def test_collection_pick_clears_search_filter_to_plasmids(self):
        """Symmetric to the back-clears-filter case: a query typed in
        the collections-view search bar must NOT carry into the plasmid
        view when the user activates a collection. Same root cause
        (shared `_filter_text` field), so the fix in `_apply_view_mode`
        covers both directions."""
        sc._save_collections([
            {"name": "OnlyOne", "plasmids": [
                {"id": "p1", "name": "p1", "size": 100,
                 "gb_text": "GB"},
                {"id": "p2", "name": "p2", "size": 200,
                 "gb_text": "GB"},
            ]},
        ])
        sc._set_active_collection_name("OnlyOne")
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.05)
            lib = app.query_one("#library", sc.LibraryPanel)
            # Force collections view + stale filter, then drive the
            # collections → plasmids transition that the view-mode
            # switch fix should sanitise.
            lib._view_mode = "collections"
            lib._apply_view_mode()
            await pilot.pause()
            lib._filter_text = "Backbones"
            search = lib.query_one("#lib-search", sc.Input)
            search.value = "Backbones"
            await pilot.pause()
            lib._view_mode = "plasmids"
            lib._apply_view_mode()
            lib._repopulate_plasmids()
            await pilot.pause(0.1)
            assert lib._filter_text == ""
            assert search.value == sc._SearchInput.PREFILL
            t = lib.query_one("#lib-table", sc.DataTable)
            # Both plasmids visible — filter didn't leak in.
            assert t.row_count == 2
            app.exit()

    async def test_clicking_collection_loads_on_single_click(self):
        """Sweep 2026-05-21: the prior double-click arm/disarm was
        dropped; single-click commits the collection switch. The
        unsaved-edits modal is the only safety belt now (and it's
        not triggered here — clean canvas, no dirty record)."""
        sc._save_collections([
            {"name": "A", "plasmids": [
                {"id": "p1", "name": "p1", "size": 1, "gb_text": "GB"}]},
            {"name": "B", "plasmids": []},
        ])
        sc._set_active_collection_name(None)
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.05)
            lib = app.query_one("#library", sc.LibraryPanel)
            lib._view_mode = "collections"
            lib._apply_view_mode()
            lib._repopulate_collections()
            t = lib.query_one("#lib-coll-table")
            t.move_cursor(row=0)  # "A"
            t.action_select_cursor()  # single-click commits
            await pilot.pause(0.2)
            assert lib._view_mode == "plasmids"
            assert sc._get_active_collection_name() == "A"
            assert [e["id"] for e in sc._load_library()] == ["p1"]
            app.exit()

    async def test_clicking_different_collection_switches_immediately(self):
        """Single-click on B (when A is active) commits the swap
        directly — there is no longer an arm/disarm dance."""
        sc._save_collections([
            {"name": "A", "plasmids": [
                {"id": "pA", "name": "pA", "size": 1, "gb_text": "GB"}]},
            {"name": "B", "plasmids": [
                {"id": "pB", "name": "pB", "size": 1, "gb_text": "GB"}]},
        ])
        sc._set_active_collection_name(None)
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.05)
            lib = app.query_one("#library", sc.LibraryPanel)
            lib._view_mode = "collections"
            lib._apply_view_mode()
            lib._repopulate_collections()
            t = lib.query_one("#lib-coll-table")
            t.move_cursor(row=1)
            t.action_select_cursor()  # commit B directly
            await pilot.pause(0.2)
            assert sc._get_active_collection_name() == "B"
            app.exit()


class TestPanelCollectionCRUD:
    """Add / remove / rename a collection from the panel."""

    @pytest.fixture(autouse=True)
    def _no_seed(self, monkeypatch):
        monkeypatch.setattr(sc.PlasmidApp, "_seed_default_library",
                            lambda self: None)

    async def test_add_collection_via_panel(self):
        sc._save_collections([{"name": "Existing", "plasmids": []}])
        sc._set_active_collection_name(None)  # start in collections view
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.05)
            lib = app.query_one("#library", sc.LibraryPanel)
            lib._view_mode = "collections"
            lib._apply_view_mode()
            lib._repopulate_collections()
            lib.query_one("#btn-coll-add").action_press()
            await pilot.pause(0.2)
            modal = app.screen
            assert isinstance(modal, sc.NewCollectionModal)
            modal.query_one("#newcoll-name").value = "MyNew"
            modal.query_one("#btn-newcoll-ok").action_press()
            await pilot.pause(0.2)
            names = [c["name"] for c in sc._load_collections()]
            assert "MyNew" in names
            app.exit()

    async def test_add_collection_rejects_duplicate(self):
        sc._save_collections([{"name": "Same", "plasmids": []}])
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.05)
            lib = app.query_one("#library", sc.LibraryPanel)
            lib._view_mode = "collections"
            lib._apply_view_mode()
            lib.query_one("#btn-coll-add").action_press()
            await pilot.pause(0.2)
            modal = app.screen
            modal.query_one("#newcoll-name").value = "Same"
            modal.query_one("#btn-newcoll-ok").action_press()
            await pilot.pause(0.2)
            # Still only one — duplicate rejected.
            same = [c for c in sc._load_collections() if c.get("name") == "Same"]
            assert len(same) == 1
            app.exit()

    async def test_rename_collection_via_panel(self):
        sc._save_collections([{"name": "OldName", "plasmids": []}])
        sc._set_active_collection_name("OldName")
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.05)
            lib = app.query_one("#library", sc.LibraryPanel)
            lib._view_mode = "collections"
            lib._apply_view_mode()
            lib._repopulate_collections()
            t = lib.query_one("#lib-coll-table")
            t.move_cursor(row=0)
            lib.query_one("#btn-coll-rename").action_press()
            await pilot.pause(0.2)
            modal = app.screen
            assert isinstance(modal, sc.CollectionNameModal)
            modal.query_one("#collname-input").value = "NewName"
            modal.query_one("#btn-collname-ok").action_press()
            await pilot.pause(0.2)
            names = [c["name"] for c in sc._load_collections()]
            assert names == ["NewName"]
            # Active pointer follows the rename.
            assert sc._get_active_collection_name() == "NewName"
            app.exit()

    async def test_delete_collection_via_panel(self):
        sc._save_collections([
            {"name": "Keep", "plasmids": []},
            {"name": "Drop", "plasmids": []},
        ])
        sc._set_active_collection_name("Keep")
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.05)
            lib = app.query_one("#library", sc.LibraryPanel)
            lib._view_mode = "collections"
            lib._apply_view_mode()
            lib._repopulate_collections()
            t = lib.query_one("#lib-coll-table")
            # Collections list natural-sorts since 0.5.5.3 — "Drop"
            # sorts before "Keep" alphabetically, so cursor row=0 is
            # "Drop". Look it up by name in case the sort changes.
            for r, row_key in enumerate(t.rows):
                if row_key.value == "Drop":
                    t.move_cursor(row=r)
                    break
            lib.query_one("#btn-coll-del").action_press()
            await pilot.pause(0.2)
            # Stage 1: friendly confirm
            assert isinstance(app.screen, sc.CollectionDeleteConfirmModal)
            app.screen.query_one("#btn-colldel-yes").action_press()
            await pilot.pause(0.2)
            # Stage 2: scary red second confirm
            assert isinstance(app.screen, sc.ScaryDeleteConfirmModal)
            await pilot.pause()   # drain mount messages so the modal's buttons
            await pilot.pause()   # exist before we query them (flakes under -n auto)
            app.screen.query_one("#btn-scarydel-yes").action_press()
            await pilot.pause(0.2)
            names = [c["name"] for c in sc._load_collections()]
            assert names == ["Keep"]
            app.exit()

    async def test_collection_delete_first_no_keeps_collection(self):
        """Cancel at the friendly stage — collection stays."""
        sc._save_collections([{"name": "Stay", "plasmids": []}])
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.05)
            lib = app.query_one("#library", sc.LibraryPanel)
            lib._view_mode = "collections"
            lib._apply_view_mode()
            lib._repopulate_collections()
            t = lib.query_one("#lib-coll-table")
            t.move_cursor(row=0)
            lib.query_one("#btn-coll-del").action_press()
            await pilot.pause(0.2)
            assert isinstance(app.screen, sc.CollectionDeleteConfirmModal)
            app.screen.query_one("#btn-colldel-no").action_press()
            await pilot.pause(0.2)
            assert [c["name"] for c in sc._load_collections()] == ["Stay"]
            app.exit()

    async def test_collection_delete_second_no_keeps_collection(self):
        """Yes through the friendly stage but No on the scary stage —
        the collection still survives. Belt + suspenders confirm pattern."""
        sc._save_collections([{"name": "Saved", "plasmids": []}])
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.05)
            lib = app.query_one("#library", sc.LibraryPanel)
            lib._view_mode = "collections"
            lib._apply_view_mode()
            lib._repopulate_collections()
            t = lib.query_one("#lib-coll-table")
            t.move_cursor(row=0)
            lib.query_one("#btn-coll-del").action_press()
            await pilot.pause(0.2)
            app.screen.query_one("#btn-colldel-yes").action_press()
            await pilot.pause(0.2)
            assert isinstance(app.screen, sc.ScaryDeleteConfirmModal)
            app.screen.query_one("#btn-scarydel-no").action_press()
            await pilot.pause(0.2)
            assert [c["name"] for c in sc._load_collections()] == ["Saved"]
            app.exit()

    async def test_delete_active_collection_clears_active(self):
        sc._save_collections([{"name": "Going", "plasmids": []}])
        sc._set_active_collection_name("Going")
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.05)
            lib = app.query_one("#library", sc.LibraryPanel)
            lib._view_mode = "collections"
            lib._apply_view_mode()
            lib._repopulate_collections()
            t = lib.query_one("#lib-coll-table")
            t.move_cursor(row=0)
            lib.query_one("#btn-coll-del").action_press()
            await pilot.pause(0.2)
            app.screen.query_one("#btn-colldel-yes").action_press()
            await pilot.pause(0.2)
            app.screen.query_one("#btn-scarydel-yes").action_press()
            await pilot.pause(0.2)
            assert sc._load_collections() == []
            assert sc._get_active_collection_name() is None
            app.exit()


class TestBulkImportFolder:
    """`_bulk_import_folder` walks a folder, loads every supported file,
    and returns (entries, failures) without touching disk state.
    Uses the CommercialSaaS fixtures shipped in tests/ (see test_genbank_io)."""

    @staticmethod
    def _fixtures_dir():
        from pathlib import Path
        return Path(__file__).parent

    def test_imports_all_dna_fixtures(self):
        folder = self._fixtures_dir()
        # Skip if the FFE fixtures are missing (fresh-clone case).
        if not list(folder.glob("FFE*.dna")):
            pytest.skip("No FFE .dna fixtures present")
        entries, failures = sc._bulk_import_folder(folder)
        assert failures == [], f"unexpected failures: {failures}"
        # All fixtures should round-trip — sequences are non-empty, sizes
        # are sane plasmid sizes (1-10 kb).
        assert len(entries) >= 5
        for e in entries:
            assert 100 < e["size"] < 100_000
            assert e["n_feats"] > 0
            assert e["gb_text"]

    def test_display_name_preserves_filename_spaces(self):
        folder = self._fixtures_dir()
        if not list(folder.glob("FFE 1*.dna")):
            pytest.skip("No FFE .dna fixtures present")
        entries, _ = sc._bulk_import_folder(folder)
        names = [e["name"] for e in entries]
        # Filename was "FFE 1 ENTRY UPD.dna" — spaces must survive into
        # the display name even though record.id is sanitized.
        assert any(" " in n and "FFE" in n for n in names), \
            f"expected a space-containing display name in {names}"
        # Meanwhile id stays LOCUS-safe (no spaces).
        for e in entries:
            assert " " not in e["id"]

    def test_dedup_by_id_with_suffix(self, tmp_path):
        # Two files with the same stem (and so same backfilled record.id
        # for CommercialSaaS) must end up with distinct ids (`_2` suffix).
        from Bio import SeqIO
        from Bio.Seq import Seq
        from Bio.SeqRecord import SeqRecord
        rec = SeqRecord(Seq("ATGAAA"), id="dup", name="dup",
                        annotations={"molecule_type": "DNA"})
        # Two GenBank files in subfolders sharing stems
        a = tmp_path / "shared.gb"
        b = tmp_path / "shared.gbk"
        SeqIO.write(rec, a, "genbank")
        SeqIO.write(rec, b, "genbank")
        entries, failures = sc._bulk_import_folder(tmp_path)
        assert failures == []
        ids = sorted(e["id"] for e in entries)
        assert ids[0] != ids[1]
        assert ids[1].endswith("_2")

    def test_one_corrupt_file_does_not_abort_batch(self, tmp_path):
        from Bio import SeqIO
        from Bio.Seq import Seq
        from Bio.SeqRecord import SeqRecord
        good = tmp_path / "good.gb"
        rec = SeqRecord(Seq("ATGAAA"), id="g", name="g",
                        annotations={"molecule_type": "DNA"})
        SeqIO.write(rec, good, "genbank")
        bad = tmp_path / "broken.dna"
        bad.write_bytes(b"not a commercialsaas file")
        entries, failures = sc._bulk_import_folder(tmp_path)
        assert len(entries) == 1
        assert len(failures) == 1
        assert failures[0][0].name == "broken.dna"


class TestBulkImportHardening:
    """Robustness against hostile / weird inputs.
    Each test mounts a synthetic attack and asserts the importer
    surfaces a friendly failure rather than crashing or accepting
    garbage."""

    def test_nonexistent_folder_returns_failure_not_crash(self, tmp_path):
        bogus = tmp_path / "does_not_exist"
        entries, failures = sc._bulk_import_folder(bogus)
        assert entries == []
        assert len(failures) == 1
        assert failures[0][0] == bogus
        assert "could not read folder" in failures[0][1].lower()

    def test_unreadable_folder_returns_failure_not_crash(self, tmp_path):
        import os
        locked = tmp_path / "locked"
        locked.mkdir()
        os.chmod(locked, 0)
        try:
            entries, failures = sc._bulk_import_folder(locked)
            assert entries == []
            assert len(failures) == 1
            assert "could not read folder" in failures[0][1].lower()
        finally:
            os.chmod(locked, 0o755)  # so pytest cleanup can remove it

    def test_oversized_file_skipped_with_reason(self, tmp_path,
                                                  monkeypatch):
        # Lower the cap so the test doesn't have to write 50 MB to disk
        monkeypatch.setattr(sc, "_BULK_IMPORT_MAX_BYTES", 100)
        big = tmp_path / "big.gb"
        big.write_bytes(b"x" * 500)
        entries, failures = sc._bulk_import_folder(tmp_path)
        assert entries == []
        assert len(failures) == 1
        assert "too large" in failures[0][1]

    def test_empty_sequence_skipped_with_reason(self, tmp_path):
        # Hand-craft a 0-bp GenBank record (Biopython would refuse to
        # WRITE one with a length-0 LOCUS, so build the text directly).
        zero = tmp_path / "zerolen.gb"
        zero.write_text(
            "LOCUS       zerolen                    0 bp    DNA     "
            "circular SYN 01-JAN-2026\n"
            "DEFINITION  zero.\n"
            "ACCESSION   zero\n"
            "FEATURES             Location/Qualifiers\n"
            "ORIGIN\n"
            "//\n"
        )
        entries, failures = sc._bulk_import_folder(tmp_path)
        assert entries == []
        assert len(failures) == 1
        assert "empty sequence" in failures[0][1]

    def test_filename_markup_chars_sanitized_in_display_name(self, tmp_path):
        # Filename with literal Rich markup tags (no path separator).
        from Bio import SeqIO
        from Bio.Seq import Seq
        from Bio.SeqRecord import SeqRecord
        evil = tmp_path / "[red]EVIL[reset].gb"
        rec = SeqRecord(Seq("ATGAAA"), id="r", name="r",
                        annotations={"molecule_type": "DNA"})
        SeqIO.write(rec, evil, "genbank")
        entries, failures = sc._bulk_import_folder(tmp_path)
        assert failures == []
        assert len(entries) == 1
        # The display name keeps the literal characters — no auto-strip.
        # Markup-injection prevention happens at render time (Text() in
        # the panel, markup=False on notify), not here.
        assert "[red]" in entries[0]["name"]
        # Control chars: a filename with literal newlines must be
        # neutered so the panel can't be split by an injected line.
        ctrl = tmp_path / ("ctrl_" + "x" + ".gb")
        ctrl.write_text(evil.read_text())
        # Now write a record with a name containing newline-like bytes
        # — the import path strips control chars from display_name.
        # We approximate by passing a record through directly:
        from pathlib import Path
        synth = SeqRecord(Seq("ATGAAA"), id="x",
                          annotations={"molecule_type": "DNA"})
        # synthesise a path stem with a literal NUL (filesystems forbid
        # this but the helper might still see it from elsewhere)
        fake = Path("ev\nil")
        entry = sc._record_to_library_entry(synth, fake)
        assert "\n" not in entry["name"]
        assert "_" in entry["name"]  # newline replaced

    def test_long_filename_truncated_to_cap(self):
        # Filesystems cap filenames at 255 bytes, so we can't actually
        # write a 4 KB-stem file. Test the helper directly with a
        # synthetic Path — the cap protects against any path-like input
        # including ones constructed in code from external sources.
        from pathlib import Path
        from Bio.Seq import Seq
        from Bio.SeqRecord import SeqRecord
        rec = SeqRecord(Seq("ATGAAA"), id="r", name="r",
                        annotations={"molecule_type": "DNA"})
        long_path = Path("a" * 4000 + ".gb")
        entry = sc._record_to_library_entry(rec, long_path)
        assert len(entry["name"]) <= sc._BULK_IMPORT_MAX_NAME_LEN

    def test_struct_error_on_truncated_dna_rewrapped_as_value_error(
        self, tmp_path
    ):
        # Truncated .dna file — Biopython raises struct.error when
        # the binary header doesn't add up. load_genbank must rewrap as
        # ValueError so callers get the friendly message.
        truncated = tmp_path / "truncated.dna"
        truncated.write_bytes(b"\x09\x00not enough bytes")
        with pytest.raises(ValueError, match=r"popular commercial plasmid editor"):
            sc.load_genbank(str(truncated))

    def test_repopulate_uses_text_so_markup_in_name_renders_literal(self):
        """Plasmid display name with Rich markup must render literally,
        not inject style. Cell stored as Text(...) — the rich `Text`
        wrapper is opaque to markup parsing, so the brackets stay."""
        from rich.text import Text
        sc._save_collections([{"name": "[red]EVIL[reset]", "plasmids": []}])
        # The actual rendering check is hard to do headlessly without
        # the App harness; verify the storage shape: the collection name
        # round-trips with brackets intact, and adding a Text-wrapped
        # cell to a DataTable doesn't expand markup.
        cell = Text("[red]EVIL[reset]")
        # A bare string would render as styled text via Console; the
        # Text wrapper preserves the literal characters.
        from rich.console import Console
        from io import StringIO
        cap = Console(file=StringIO(), width=40, force_terminal=False,
                      no_color=True)
        cap.print(cell)
        out = cap.file.getvalue()
        # The literal "[red]" stays in the rendered output; if Rich
        # interpreted it, the substring would be stripped.
        assert "[red]" in out


_MIN_GB = (
    "LOCUS       OK      10 bp ds-DNA  circular SYN 01-JAN-2026\n"
    "FEATURES             Location/Qualifiers\n"
    "ORIGIN\n"
    "        1 acgtacgtac\n"
    "//\n"
)


class TestBulkImportReportsSkippedSubfolders:
    """Regression guard for issue #31 (2026-11-15): `_bulk_import_folder`
    enumerates ONE level and dropped directories with a bare `continue`
    in the pre-filter, so a folder whose records all sat one level down
    created a collection with 0 plasmids and 0 failures and said nothing
    about why. Every other skip in that function is reported (oversized
    files, zero-length records, per-file lstat failures, the entry cap).

    The refusal is still correct — import stays non-recursive. Only the
    SILENCE was the bug, so these tests assert on the message.

    The report is deliberately conditional on the subfolder actually
    holding importable files: `test_subfolder_with_nothing_importable_*`
    is the anti-noise half, and it is load-bearing because
    `TestBulkImportFolder::test_imports_all_dna_fixtures` scans the real
    `tests/` directory (which carries a `__pycache__`) and asserts
    `failures == []`.
    """

    def test_subfolder_holding_records_is_reported(self, tmp_path):
        # The issue's exact repro: the only importable file is one level
        # down, so nothing imports.
        (tmp_path / "sub").mkdir()
        (tmp_path / "sub" / "pUC19.gb").write_text(_MIN_GB)
        entries, failures = sc._bulk_import_folder(tmp_path)
        assert entries == []
        assert len(failures) == 1
        path, reason = failures[0]
        # Folder-level failure: keyed on the scanned folder itself.
        assert path == tmp_path
        # Says what was missed, where, and what to do about it.
        assert "not recursive" in reason
        assert "sub" in reason
        assert "1 importable file" in reason
        assert "individually" in reason

    def test_subfolder_with_nothing_importable_stays_silent(self, tmp_path):
        # A `__pycache__` / `.git` / `backup/` with no importable files
        # must NOT produce a failure — a bare "1 subfolder skipped" count
        # would cry wolf on nearly every real folder.
        (tmp_path / "__pycache__").mkdir()
        (tmp_path / "__pycache__" / "x.pyc").write_bytes(b"\x00\x01")
        (tmp_path / "notes.txt").write_text("not a plasmid")
        (tmp_path / "top.gb").write_text(_MIN_GB)
        entries, failures = sc._bulk_import_folder(tmp_path)
        assert len(entries) == 1
        assert failures == []

    def test_records_nested_deeper_than_one_level_are_found(self, tmp_path):
        # The probe walks, so a record two levels down is still reported
        # — and attributed to the TOP-level subfolder, because that is
        # the one the user has to select.
        deep = tmp_path / "sub" / "deeper"
        deep.mkdir(parents=True)
        (deep / "a.gb").write_text(_MIN_GB)
        (deep / "b.gb").write_text(_MIN_GB)
        entries, failures = sc._bulk_import_folder(tmp_path)
        assert entries == []
        assert len(failures) == 1
        reason = failures[0][1]
        assert "2 importable file(s)" in reason
        assert "1 subfolder(s)" in reason
        assert "(sub)" in reason

    def test_top_level_still_imports_with_a_reported_subfolder(self, tmp_path):
        # Mixed case: the top level imports normally AND the notice fires.
        (tmp_path / "top.gb").write_text(_MIN_GB)
        (tmp_path / "sub").mkdir()
        (tmp_path / "sub" / "more.gb").write_text(_MIN_GB)
        entries, failures = sc._bulk_import_folder(tmp_path)
        assert len(entries) == 1
        assert len(failures) == 1
        assert failures[0][0] == tmp_path
        assert "not recursive" in failures[0][1]

    def test_control_selecting_the_subfolder_imports_it(self, tmp_path):
        # The issue's control case: selecting the subfolder directly
        # imports the record, which isolates the defect to the subfolder
        # level rather than to the file.
        (tmp_path / "sub").mkdir()
        (tmp_path / "sub" / "pUC19.gb").write_text(_MIN_GB)
        entries, failures = sc._bulk_import_folder(tmp_path / "sub")
        assert len(entries) == 1
        assert failures == []

    def test_all_importable_extensions_count_in_the_probe(self, tmp_path):
        # The probe must use the same extension set as the import, not a
        # hardcoded .gb/.dna subset — a folder of FASTA or AB1 traces one
        # level down is exactly as skipped.
        (tmp_path / "sub").mkdir()
        (tmp_path / "sub" / "x.fasta").write_text(">a\nACGT\n")
        (tmp_path / "sub" / "y.EMBL").write_text("ID   x; ; circular;\n//\n")
        entries, failures = sc._bulk_import_folder(tmp_path)
        assert entries == []
        assert "2 importable file(s)" in failures[0][1]

    def test_unreadable_subfolder_is_reported_not_assumed_empty(
            self, tmp_path):
        # "Could not check" is not "nothing there". Collapsing the two
        # would restore the silence the fix removes.
        import os
        locked = tmp_path / "locked"
        locked.mkdir()
        (locked / "hidden.gb").write_text(_MIN_GB)
        os.chmod(locked, 0)
        try:
            if os.access(locked, os.R_OK):
                pytest.skip("running as root; chmod 0 is not enforced")
            entries, failures = sc._bulk_import_folder(tmp_path)
            assert entries == []
            assert len(failures) == 1
            assert "could not be read to check" in failures[0][1]
            assert "locked" in failures[0][1]
        finally:
            os.chmod(locked, 0o755)   # so pytest cleanup can remove it

    def test_peek_budget_truncation_is_declared(self, tmp_path, monkeypatch):
        # When the probe runs out of budget it must say the check was
        # truncated rather than implying the rest was checked and clean.
        monkeypatch.setattr(sc, "_BULK_IMPORT_SUBDIR_PEEK_DIRS", 1)
        for n in range(3):
            d = tmp_path / f"sub{n}"
            d.mkdir()
            (d / "x.gb").write_text(_MIN_GB)
        entries, failures = sc._bulk_import_folder(tmp_path)
        assert entries == []
        joined = " ".join(r for _, r in failures)
        assert "Stopped checking" in joined or "only the first" in joined

    def test_probe_never_imports_anything(self, tmp_path):
        # The probe is reporting-only: it must not pull nested records
        # into the batch (that would silently make import recursive).
        (tmp_path / "sub").mkdir()
        (tmp_path / "sub" / "a.gb").write_text(_MIN_GB)
        entries, _ = sc._bulk_import_folder(tmp_path)
        assert entries == []


class TestBulkImportSubfolderProbeSecurity:
    """The probe must not weaken the Sweep #10 (2026-05-20) posture:
    symlinks are refused, and the probe must not be walkable out of the
    folder the user picked."""

    def test_symlinked_directory_is_not_descended(self, tmp_path):
        # A `sub -> <elsewhere>` symlink must not be enumerated: with
        # `followlinks=True` a `sub -> /` would walk the filesystem.
        outside = tmp_path / "outside"
        outside.mkdir()
        (outside / "secret.gb").write_text(_MIN_GB)
        folder = tmp_path / "import"
        folder.mkdir()
        try:
            (folder / "sub").symlink_to(outside, target_is_directory=True)
        except (OSError, NotImplementedError):
            pytest.skip("symlinks not supported on this platform")
        entries, failures = sc._bulk_import_folder(folder)
        assert entries == []
        # Not reported as a subfolder holding records — it is a symlink,
        # so it was never descended.
        joined = " ".join(r for _, r in failures)
        assert "not recursive" not in joined
        assert "secret" not in joined

    def test_symlinked_importable_file_refused_and_reported(self, tmp_path):
        # Hardening beside the fix: Sweep #10 refuses a symlinked `.gb`
        # for real security reasons (a `.gb -> /dev/zero` passed the size
        # cap and read until OOM), but it did so silently — so a user who
        # symlinked their records into one folder got 0 imports and no
        # explanation, the same defect as the subfolder case.
        real = tmp_path / "real.gb"
        real.write_text(_MIN_GB)
        folder = tmp_path / "import"
        folder.mkdir()
        try:
            (folder / "linked.gb").symlink_to(real)
        except (OSError, NotImplementedError):
            pytest.skip("symlinks not supported on this platform")
        entries, failures = sc._bulk_import_folder(folder)
        # Still refused — the security contract is unchanged.
        assert entries == []
        assert len(failures) == 1
        assert failures[0][0] == folder
        assert "not a regular file" in failures[0][1]
        assert "linked.gb" in failures[0][1]

    def test_unrelated_symlink_stays_quiet(self, tmp_path):
        # Only an IMPORTABLE extension is worth flagging; a folder's
        # ordinary symlinks (a README, a tarball) must not produce noise.
        real = tmp_path / "README.md"
        real.write_text("hi")
        folder = tmp_path / "import"
        folder.mkdir()
        (folder / "top.gb").write_text(_MIN_GB)
        try:
            (folder / "README.md").symlink_to(real)
        except (OSError, NotImplementedError):
            pytest.skip("symlinks not supported on this platform")
        entries, failures = sc._bulk_import_folder(folder)
        assert len(entries) == 1
        assert failures == []


class TestBulkImportNoticeReachesTheToast:
    """The whole point of issue #31 is what the USER sees, so the toast
    branch is tested through the real modal flow, not just the helper.

    Two branches are new: "imported N, and here is what was skipped"
    (previously impossible — a notice could only arrive as a counted
    failure) and the nothing-imported branch leading with the folder
    reason instead of "N file(s) failed to import"."""

    async def _run_import(self, folder, coll_name):
        sc._save_collections([])
        sc._set_active_collection_name(None)
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.05)
            lib = app.query_one("#library", sc.LibraryPanel)
            lib._view_mode = "collections"
            lib._apply_view_mode()
            lib._repopulate_collections()
            lib.query_one("#btn-coll-add").action_press()
            await pilot.pause(0.2)
            modal = app.screen
            assert isinstance(modal, sc.NewCollectionModal)
            modal.query_one("#newcoll-name").value = coll_name
            modal._selected_folder = folder
            modal.query_one("#btn-newcoll-ok").action_press()
            for _ in range(50):
                await pilot.pause(0.1)
                if any(n for n in app._notifications):
                    break
            toasts = [n.message for n in app._notifications]
            sevs = [n.severity for n in app._notifications]
            app.exit()
            return toasts, sevs

    async def test_imported_some_and_says_what_was_skipped(self, tmp_path):
        (tmp_path / "top.gb").write_text(_MIN_GB)
        (tmp_path / "sub").mkdir()
        (tmp_path / "sub" / "more.gb").write_text(_MIN_GB)
        toasts, sevs = await self._run_import(tmp_path, "Mixed")
        joined = " ".join(toasts)
        assert "Imported 1" in joined, toasts
        assert "not recursive" in joined, toasts
        # A notice is not a failure: it must not print as "failed 1",
        # and must certainly not name the folder as a failed file.
        assert "failed 1" not in joined, toasts
        assert "warning" in sevs, sevs

    async def test_nothing_imported_leads_with_the_folder_reason(
            self, tmp_path):
        (tmp_path / "sub").mkdir()
        (tmp_path / "sub" / "pUC19.gb").write_text(_MIN_GB)
        toasts, _ = await self._run_import(tmp_path, "AllNested")
        joined = " ".join(toasts)
        assert "Import failed" in joined, toasts
        assert "not recursive" in joined, toasts
        assert "individually" in joined, toasts
        # Not the pre-fix dead end, which said nothing at all.
        assert "file(s) failed to import" not in joined, toasts


class TestBulkImportSubfoldersOnRequest:
    """Issue #31, round 2 (funnirudh, 2026-12-17): the notice said exactly
    which subfolders held records and how many, and nothing would import
    them. `recursive=True` is the explicit opt-in. It stays OFF by default,
    so a `__pycache__` / `.git` / `backup/` still imports nothing unasked,
    and it walks the way the notice's probe does (`followlinks=False`, the
    same directory budget), so it imports what the notice counted."""

    @staticmethod
    def _tree(root):
        # The reporter's layout: nothing at the top, five records in sub1/
        # and five more two levels down in sub2/deeper/.
        for d in ("sub1", "sub2/deeper"):
            (root / d).mkdir(parents=True)
        for i in range(5):
            (root / "sub1" / f"a{i}.gb").write_text(_MIN_GB)
            (root / "sub2" / "deeper" / f"b{i}.gb").write_text(_MIN_GB)

    def test_default_is_still_the_top_level_only(self, tmp_path):
        self._tree(tmp_path)
        entries, failures = sc._bulk_import_folder(tmp_path)
        assert entries == []
        (path, reason), = failures
        assert path == tmp_path
        assert "10 importable file(s) in 2 subfolder(s)" in reason
        # The notice now names the switch that would import them.
        assert "Include subfolders" in reason

    def test_recursive_imports_what_the_notice_counted(self, tmp_path):
        self._tree(tmp_path)
        entries, failures = sc._bulk_import_folder(tmp_path, recursive=True)
        assert len(entries) == 10
        assert failures == []
        # Every file holds the same record: ids must still be unique.
        assert len({e["id"] for e in entries}) == 10

    def test_recursive_never_follows_a_symlinked_subfolder(self, tmp_path):
        outside = tmp_path / "outside"
        outside.mkdir()
        (outside / "elsewhere.gb").write_text(_MIN_GB)
        folder = tmp_path / "import"
        folder.mkdir()
        (folder / "top.gb").write_text(_MIN_GB)
        try:
            (folder / "link").symlink_to(outside, target_is_directory=True)
        except (OSError, NotImplementedError):
            pytest.skip("symlinks not supported on this platform")
        entries, _ = sc._bulk_import_folder(folder, recursive=True)
        assert len(entries) == 1, "walked out of the chosen folder"

    def test_recursive_refuses_a_symlinked_file_and_says_so(self, tmp_path):
        real = tmp_path / "real.gb"
        real.write_text(_MIN_GB)
        folder = tmp_path / "import"
        (folder / "sub").mkdir(parents=True)
        (folder / "sub" / "ok.gb").write_text(_MIN_GB)
        try:
            (folder / "sub" / "linked.gb").symlink_to(real)
        except (OSError, NotImplementedError):
            pytest.skip("symlinks not supported on this platform")
        entries, failures = sc._bulk_import_folder(folder, recursive=True)
        assert len(entries) == 1
        assert "linked.gb" in " ".join(r for _, r in failures)

    def test_recursive_says_when_the_directory_budget_ran_out(
            self, tmp_path, monkeypatch):
        monkeypatch.setattr(sc, "_BULK_IMPORT_SUBDIR_PEEK_DIRS", 2)
        for i in range(4):
            (tmp_path / f"d{i}").mkdir()
            (tmp_path / f"d{i}" / "x.gb").write_text(_MIN_GB)
        entries, failures = sc._bulk_import_folder(tmp_path, recursive=True)
        assert 0 < len(entries) < 4
        notes = " ".join(r for p, r in failures if p == tmp_path)
        assert "may not have been imported" in notes, failures

    def test_recursive_says_when_the_file_cap_was_hit(
            self, tmp_path, monkeypatch):
        monkeypatch.setattr(sc, "_BULK_IMPORT_MAX_FILES", 3)
        (tmp_path / "s").mkdir()
        for i in range(5):
            (tmp_path / "s" / f"x{i}.gb").write_text(_MIN_GB)
        entries, failures = sc._bulk_import_folder(tmp_path, recursive=True)
        assert len(entries) == 3
        notes = " ".join(r for p, r in failures if p == tmp_path)
        assert "only the first 3" in notes, failures

    def test_recursive_reports_an_unreadable_subfolder(self, tmp_path):
        import os
        if hasattr(os, "geteuid") and os.geteuid() == 0:
            pytest.skip("root reads a chmod-000 folder anyway")
        (tmp_path / "top.gb").write_text(_MIN_GB)
        locked = tmp_path / "locked"
        locked.mkdir()
        (locked / "hidden.gb").write_text(_MIN_GB)
        locked.chmod(0)
        try:
            entries, failures = sc._bulk_import_folder(
                tmp_path, recursive=True)
        finally:
            locked.chmod(0o755)
        assert len(entries) == 1
        notes = " ".join(r for p, r in failures if p == tmp_path)
        assert "could not be read" in notes and "locked" in notes, failures


class TestNewCollectionDialogNothingImported:
    """The dialog committed the collection on EVERY path, so a folder that
    imported nothing left an empty collection behind, and trying again
    with the same name was refused as "already exists". The agent's
    `bulk-import-folder` stopped doing this on 2026-09-22; the dialog kept
    it (issue #31, round 2)."""

    async def _create(self, app, pilot, folder, name, recursive=None):
        from textual.widgets import Checkbox
        lib = app.query_one("#library", sc.LibraryPanel)
        before = len(app._notifications)
        lib.query_one("#btn-coll-add").action_press()
        await pilot.pause(0.2)
        modal = app.screen
        assert isinstance(modal, sc.NewCollectionModal)
        modal.query_one("#newcoll-name").value = name
        modal._selected_folder = folder
        if recursive is not None:
            modal.query_one("#newcoll-recursive", Checkbox).value = recursive
        modal.query_one("#btn-newcoll-ok").action_press()
        for _ in range(60):
            await pilot.pause(0.1)
            if len(app._notifications) > before:
                break
        return [n.message for n in list(app._notifications)[before:]]

    async def _app(self):
        sc._save_collections([])
        sc._set_active_collection_name(None)
        return sc.PlasmidApp()

    @staticmethod
    def _names():
        return [c["name"] for c in sc._load_collections()]

    async def test_nothing_imported_creates_nothing(self, tmp_path):
        (tmp_path / "sub").mkdir()
        (tmp_path / "sub" / "p.gb").write_text(_MIN_GB)
        app = await self._app()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            lib = app.query_one("#library", sc.LibraryPanel)
            lib._view_mode = "collections"
            lib._apply_view_mode()
            toasts = await self._create(app, pilot, tmp_path, "Retry Me")
            assert "Retry Me" not in self._names(), toasts
            joined = " ".join(toasts).lower()
            assert "no collection was created" in joined, toasts
            app.exit()

    async def test_the_same_name_can_be_retried(self, tmp_path):
        """The reporter's exact path: nothing imports, then the same name
        again with subfolders included."""
        (tmp_path / "sub").mkdir()
        (tmp_path / "sub" / "p.gb").write_text(_MIN_GB)
        app = await self._app()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            lib = app.query_one("#library", sc.LibraryPanel)
            lib._view_mode = "collections"
            lib._apply_view_mode()
            await self._create(app, pilot, tmp_path, "Retry Me")
            toasts = await self._create(app, pilot, tmp_path, "Retry Me",
                                        recursive=True)
            assert not any("already exists" in t for t in toasts), toasts
            (coll,) = [c for c in sc._load_collections()
                       if c["name"] == "Retry Me"]
            assert len(coll["plasmids"]) == 1
            app.exit()

    async def test_an_empty_collection_without_a_folder_still_works(self):
        app = await self._app()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            lib = app.query_one("#library", sc.LibraryPanel)
            lib._view_mode = "collections"
            lib._apply_view_mode()
            lib.query_one("#btn-coll-add").action_press()
            await pilot.pause(0.2)
            modal = app.screen
            modal.query_one("#newcoll-name").value = "Deliberately Empty"
            modal.query_one("#btn-newcoll-ok").action_press()
            await pilot.pause(0.3)
            assert "Deliberately Empty" in self._names()
            app.exit()

    async def test_include_subfolders_is_off_by_default(self):
        from textual.widgets import Checkbox
        app = await self._app()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            lib = app.query_one("#library", sc.LibraryPanel)
            lib._view_mode = "collections"
            lib._apply_view_mode()
            lib.query_one("#btn-coll-add").action_press()
            await pilot.pause(0.2)
            box = app.screen.query_one("#newcoll-recursive", Checkbox)
            assert box.value is False
            app.exit()

    async def test_the_folder_tree_keeps_its_rows_on_a_small_terminal(self):
        """As a stock 3-row checkbox it left a 30-row terminal with a folder
        tree of border only. One row, on the selected-folder line, costs
        the tree nothing."""
        from textual.widgets import Checkbox, DirectoryTree
        app = await self._app()
        async with app.run_test(size=(100, 30)) as pilot:
            await pilot.pause()
            lib = app.query_one("#library", sc.LibraryPanel)
            lib._view_mode = "collections"
            lib._apply_view_mode()
            lib.query_one("#btn-coll-add").action_press()
            await pilot.pause(0.3)
            modal = app.screen
            box = modal.query_one("#newcoll-recursive", Checkbox)
            tree = modal.query_one("#newcoll-tree", DirectoryTree)
            assert box.region.height == 1, box.region
            assert tree.region.height >= 4, tree.region
            app.exit()

    async def test_include_subfolders_imports_the_nested_records(
            self, tmp_path):
        TestBulkImportSubfoldersOnRequest._tree(tmp_path)
        app = await self._app()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            lib = app.query_one("#library", sc.LibraryPanel)
            lib._view_mode = "collections"
            lib._apply_view_mode()
            toasts = await self._create(app, pilot, tmp_path, "Nested",
                                        recursive=True)
            (coll,) = [c for c in sc._load_collections()
                       if c["name"] == "Nested"]
            assert len(coll["plasmids"]) == 10, toasts
            app.exit()


class TestBulkImportRound2Hardening:
    """Found by an independent review of the round-2 change and each
    reproduced before it was fixed (`[INV-242]`). The headline: the
    not-recursive notice told users to tick Include subfolders, and in
    several ordinary folders the recursive import could not take what the
    notice had counted."""

    def test_the_probe_budget_bounds_leaf_folders_too(
            self, tmp_path, monkeypatch):
        # Its stop fired only when the CURRENT folder had children, so 10
        # leaf folders were all listed and counted against a budget of 3.
        monkeypatch.setattr(sc, "_BULK_IMPORT_SUBDIR_PEEK_DIRS", 3)
        for i in range(10):
            leaf = tmp_path / "data" / f"leaf{i:02d}"
            leaf.mkdir(parents=True)
            (leaf / "x.gb").write_text(_MIN_GB)
        _, failures = sc._bulk_import_folder(tmp_path)
        (reason,) = [r for p, r in failures if p == tmp_path]
        assert "Stopped checking" in reason, reason
        assert int(reason.split(" importable file")[0]) <= 3, reason

    def test_notice_and_recursive_import_count_the_same_files(
            self, tmp_path, monkeypatch):
        # A `.git` of objects, sorted first, used up the recursive file cap
        # (it counted EVERY file): the notice said 3, recursion took 0.
        monkeypatch.setattr(sc, "_BULK_IMPORT_MAX_FILES", 5)
        objects = tmp_path / ".git" / "objects"
        objects.mkdir(parents=True)
        for i in range(20):
            (objects / f"o{i:02d}").write_text("x")
        (tmp_path / ".git" / "stray.gb").write_text(_MIN_GB)  # hidden: skipped
        (tmp_path / "plasmids").mkdir()
        for i in range(3):
            (tmp_path / "plasmids" / f"p{i}.gb").write_text(_MIN_GB)
        _, failures = sc._bulk_import_folder(tmp_path)
        (reason,) = [r for p, r in failures if p == tmp_path]
        assert reason.startswith("3 importable file(s)"), reason
        entries, failures = sc._bulk_import_folder(tmp_path, recursive=True)
        assert len(entries) == 3, failures
        assert failures == []

    def test_appledouble_forks_and_macosx_folders_are_skipped(self, tmp_path):
        (tmp_path / "sub").mkdir()
        (tmp_path / "sub" / "real.gb").write_text(_MIN_GB)
        (tmp_path / "sub" / "._real.gb").write_bytes(b"\x00\x05\x16\x07fork")
        mac = tmp_path / "__MACOSX" / "sub"
        mac.mkdir(parents=True)
        (mac / "._real.gb").write_bytes(b"\x00\x05\x16\x07fork")
        entries, failures = sc._bulk_import_folder(tmp_path, recursive=True)
        assert len(entries) == 1
        assert failures == []

    def test_a_symlinked_subfolder_is_named_not_silently_skipped(
            self, tmp_path):
        store = tmp_path / "store"
        store.mkdir()
        for i in range(2):
            (store / f"r{i}.gb").write_text(_MIN_GB)
        projects = tmp_path / "projects"
        projects.mkdir()
        try:
            (projects / "current").symlink_to(store, target_is_directory=True)
        except (OSError, NotImplementedError):
            pytest.skip("symlinks not supported on this platform")
        for recursive in (False, True):
            entries, failures = sc._bulk_import_folder(
                projects, recursive=recursive)
            assert entries == []
            notes = " ".join(r for p, r in failures if p == projects)
            assert "symlinked folder" in notes, (recursive, failures)
            assert "current" in notes, (recursive, failures)
            # ...so "nothing imported" no longer reads as "nothing there".
            assert "no importable files" not in sc._bulk_import_nothing_reason(
                projects, failures)

    def test_nested_entries_say_which_subfolder_they_came_from(self, tmp_path):
        for d in ("a", "b"):
            (tmp_path / d).mkdir()
            (tmp_path / d / "dup.gb").write_text(_MIN_GB)
        entries, _ = sc._bulk_import_folder(tmp_path, recursive=True)
        assert sorted(e["source"] for e in entries) == [
            "file:a/dup.gb", "file:b/dup.gb"]

    def test_recursive_mode_never_says_it_is_not_recursive(
            self, tmp_path, monkeypatch):
        # A listed FILE replaced by a folder mid-import reached the
        # subfolder branch and printed "folder import is not recursive".
        (tmp_path / "sub" / "x.gb").mkdir(parents=True)
        (tmp_path / "sub" / "x.gb" / "inner.gb").write_text(_MIN_GB)
        real = sc._bulk_import_walk

        def walk_that_saw_a_file(folder):
            return real(folder)._replace(paths=[folder / "sub" / "x.gb"])
        monkeypatch.setattr(sc, "_bulk_import_walk", walk_that_saw_a_file)
        _, failures = sc._bulk_import_folder(tmp_path, recursive=True)
        assert "not recursive" not in " ".join(r for _, r in failures)

    def test_a_file_that_now_resolves_outside_the_folder_is_refused(
            self, tmp_path, monkeypatch):
        # `followlinks=False` holds while WALKING; a subfolder swapped for a
        # symlink afterwards let a file from elsewhere be loaded, because
        # the per-file lstat checks only the last path component.
        outside = tmp_path / "outside"
        outside.mkdir()
        (outside / "x.gb").write_text(_MIN_GB)
        folder = tmp_path / "import"
        folder.mkdir()
        try:
            (folder / "sub").symlink_to(outside, target_is_directory=True)
        except (OSError, NotImplementedError):
            pytest.skip("symlinks not supported on this platform")
        real = sc._bulk_import_walk

        def walk_from_before_the_swap(f):
            return real(f)._replace(paths=[f / "sub" / "x.gb"])
        monkeypatch.setattr(sc, "_bulk_import_walk", walk_from_before_the_swap)
        entries, failures = sc._bulk_import_folder(folder, recursive=True)
        assert entries == []
        assert any("outside the chosen folder" in r for _, r in failures)

    def test_never_imports_from_spliceCraft_own_data_folder(self, tmp_path,
                                                             monkeypatch):
        # The scanned folder must be PRIVATE to this test. `_DATA_DIR` is
        # pytest's own `tmp_path` (conftest `_protect_user_data`), so the
        # earlier `_bulk_import_folder(data.parent, …)` walked
        # `/tmp/pytest-of-<user>/pytest-N` — the basetemp EVERY test in the
        # run shares. Under `-n auto` that recursively scanned thousands of
        # other tests' temp directories while eight workers wrote into them,
        # and it imported a `looks_like_a_plasmid.gb` another test had just
        # written, failing the first assertion below. Reproduced
        # deterministically 2026-12-27 with two tests in one session.
        root = tmp_path / "scan_root"
        data = root / "splicecraft"
        data.mkdir(parents=True)
        monkeypatch.setattr(sc._state, "_DATA_DIR", data)
        assert sc._bulk_import_data_real() == os.path.realpath(data)
        (data / "looks_like_a_plasmid.gb").write_text(_MIN_GB)
        entries, failures = sc._bulk_import_folder(root, recursive=True)
        assert not any("looks_like" in e.get("source", "") for e in entries)
        assert any("own data folder" in r for _, r in failures), failures
        # Nothing from outside the private root can reach the result now.
        assert all(str(root) in e.get("source", "") or "looks_like" not in
                   e.get("source", "") for e in entries)

    def test_a_hostile_subfolder_name_is_scrubbed_in_failure_reasons(
            self, tmp_path):
        bad = tmp_path / "ok\x1b[31mRED\u202eTXT"
        try:
            bad.mkdir()
        except OSError:
            pytest.skip("filesystem refuses control characters in names")
        (bad / "bad.gb").write_text("not a GenBank record " * 400)
        _, failures = sc._bulk_import_folder(tmp_path, recursive=True)
        bad_files, _ = sc._bulk_import_split_failures(tmp_path, failures)
        (item,) = sc._bulk_import_failures_json(tmp_path, bad_files)
        for text in (item["path"], item["reason"]):
            assert "\x1b" not in text and "\u202e" not in text, text
        assert len(item["reason"]) <= sc._BULK_IMPORT_REASON_MAX


class TestImportNeverOverwritesAnotherPlasmidsOriginal:
    """A `.dna` file's original bytes are stored under its entry id, and the
    import wrote them BEFORE any caller decided to keep the collection. So an
    import refused as "already exists", or cancelled, overwrote the original
    of a plasmid already in the library whose id matched — unrecoverably,
    since sidecars have no `.bak`. Subfolder imports make same-named `.dna`
    files routine (an independent review, issue #31 round 2)."""

    @staticmethod
    def _fixture(tmp_path):
        import shutil
        from pathlib import Path
        src = sorted(Path(__file__).parent.glob("*.dna"))[0]
        folder = tmp_path / "in"
        folder.mkdir()
        shutil.copy(src, folder / src.name)
        return folder, (folder / src.name).read_bytes()

    def test_an_id_owning_different_original_bytes_is_not_reused(
            self, tmp_path):
        folder, ours = self._fixture(tmp_path)
        (first,), _ = sc._bulk_import_folder(folder)
        eid = first["id"]
        theirs = b"ANOTHER PLASMID'S ORIGINAL .dna BYTES"
        assert sc._save_dna_original(eid, theirs)   # another entry owns it
        (again,), _ = sc._bulk_import_folder(folder)
        assert again["id"] != eid
        assert sc._load_dna_original(eid) == theirs, "overwrote it"
        assert sc._load_dna_original(again["id"]) == ours

    def test_the_same_file_imported_again_keeps_its_id(self, tmp_path):
        folder, ours = self._fixture(tmp_path)
        (first,), _ = sc._bulk_import_folder(folder)
        (again,), _ = sc._bulk_import_folder(folder)
        assert again["id"] == first["id"]
        assert sc._load_dna_original(first["id"]) == ours


class TestImportedIdsSurviveTheNextLoad:
    """[INV-244] Folder import created `.gb` entries as id = LOCUS name,
    name = filename stem. That breaks [PIT-36]'s id == sanitize(name), so the
    next load in ANY process (the app's next launch, the script's next run,
    an agent) re-keyed them, leaving whatever had pointed at the old id
    pointing at nothing. Entries are now created exactly as that backfill
    would leave them, so it has nothing to change."""

    @staticmethod
    def _rekeys(entries) -> int:
        import copy
        return sc._backfill_library_ids_match_names(copy.deepcopy(entries))[1]

    def test_a_gb_whose_locus_differs_from_its_filename(self, tmp_path):
        (tmp_path / "a.gb").write_text(_MIN_GB)          # LOCUS is "OK"
        (entry,), _ = sc._bulk_import_folder(tmp_path)
        assert entry["id"] == "a"
        assert self._rekeys([entry]) == 0

    def test_awkward_names_all_come_out_canonical(self, tmp_path):
        stems = ("pUC19 (a)", "pUC19-a", "DEMO 27 ", "x  y", "Δ-vector", "+++")
        for stem in stems:
            (tmp_path / f"{stem}.gb").write_text(_MIN_GB)
        entries, failures = sc._bulk_import_folder(tmp_path)
        assert len(entries) == len(stems), failures
        assert self._rekeys(entries) == 0
        assert len({e["id"] for e in entries}) == len(stems)
        assert all(e["name"] == e["name"].strip() for e in entries)

    def test_subfolder_duplicates_come_out_canonical(self, tmp_path):
        for d in ("a", "b", "c"):
            (tmp_path / d).mkdir()
            (tmp_path / d / "dup.gb").write_text(_MIN_GB)
        entries, _ = sc._bulk_import_folder(tmp_path, recursive=True)
        assert sorted(e["id"] for e in entries) == ["dup", "dup_2", "dup_3"]
        assert self._rekeys(entries) == 0

    def test_a_dna_original_stays_under_the_id_its_entry_keeps(self, tmp_path):
        import shutil
        from pathlib import Path
        for f in sorted(Path(__file__).parent.glob("*.dna"))[:3]:
            shutil.copy(f, tmp_path / f.name)
        entries, _ = sc._bulk_import_folder(tmp_path)
        assert entries
        assert self._rekeys(entries) == 0
        for e in entries:
            assert sc._load_dna_original(e["id"]) is not None, e["id"]


class TestBulkImportReasonStringHardening:
    """The folder-level reason strings carry names that came off the
    FILESYSTEM (possibly from an unzipped archive) into a Textual toast
    and into agent JSON a CLI client prints. Length and control
    characters are both bounded."""

    def test_pathological_name_length_is_capped(self, tmp_path):
        # A 255-byte directory name (the usual OS limit) must not become
        # a 255-byte toast.
        long_dir = tmp_path / ("A" * 255)
        long_dir.mkdir()
        (long_dir / "x.gb").write_text(_MIN_GB)
        _, failures = sc._bulk_import_folder(tmp_path)
        reason = failures[0][1]
        assert len(reason) < 250, len(reason)
        assert "…" in reason          # truncation is visible, not silent
        assert "not recursive" in reason   # the actionable half survives

    def test_many_names_are_summarised_not_listed(self, tmp_path):
        for n in range(40):
            d = tmp_path / f"sub{n:02d}"
            d.mkdir()
            (d / "x.gb").write_text(_MIN_GB)
        _, failures = sc._bulk_import_folder(tmp_path)
        reason = failures[0][1]
        assert "+37 more" in reason
        assert len(reason) < 300, len(reason)

    @pytest.mark.parametrize("name,banned", [
        ("we\tird\nname",            ["\t", "\n"]),
        ("evil\x1b[31mRED\x1b[0m",   ["\x1b"]),
        ("data‮gb.txt",         ["‮"]),
        ("﻿plasmids",           ["﻿"]),
        ("a\x85b",                   ["\x85"]),
    ])
    def test_control_chars_scrubbed_from_reason(self, tmp_path, name, banned):
        """A raw ESC would reach the user's terminal, and U+202E
        (RIGHT-TO-LEFT OVERRIDE) would visually reorder the message —
        Trojan-Source-style — so "NOT imported" need not read as what it
        says. `markup=False` at the render sites stops Rich tags, not
        these. Same `_CONTROL_CHARS_RE` the remote BLAST/HMM hit text
        and the agent's writable name fields go through."""
        try:
            d = tmp_path / name
            d.mkdir()
        except (OSError, ValueError):
            pytest.skip(f"filesystem refuses the name {name!r}")
        (d / "x.gb").write_text(_MIN_GB)
        _, failures = sc._bulk_import_folder(tmp_path)
        reason = failures[0][1]
        for ch in banned:
            assert ch not in reason, f"{ch!r} survived into: {reason!r}"
        assert "not recursive" in reason

    def test_name_list_helper_is_pure_and_bounded(self):
        from pathlib import Path
        assert sc._bulk_import_name_list([]) == ""
        many = [Path(f"/x/f{i}") for i in range(10)]
        out = sc._bulk_import_name_list(many, limit=2)
        assert out == "f0, f1, … (+8 more)"
        # Cap applies per name.
        one = [Path("/x/" + "z" * 400)]
        assert len(sc._bulk_import_name_list(one)) <= \
            sc._BULK_IMPORT_REASON_NAME_MAX


class TestBulkImportSplitFailures:
    """`_bulk_import_split_failures` is what keeps a folder-level notice
    from being counted and phrased as an unreadable FILE — the "`ok` is
    not what happened" class of answer `[INV-207]` removed from this very
    code path."""

    def test_splits_on_the_folder_key(self, tmp_path):
        from pathlib import Path
        failures = [
            (tmp_path / "a.gb", "empty sequence (no bases)"),
            (tmp_path, "3 importable file(s) in 1 subfolder(s) …"),
            (Path(tmp_path) / "b.dna", "file too large"),
        ]
        bad_files, notes = sc._bulk_import_split_failures(tmp_path, failures)
        assert [p.name for p, _ in bad_files] == ["a.gb", "b.dna"]
        assert len(notes) == 1
        assert notes[0][0] == tmp_path

    def test_empty_in_empty_out(self, tmp_path):
        assert sc._bulk_import_split_failures(tmp_path, []) == ([], [])

    def test_entry_cap_notice_is_folder_level(self, tmp_path, monkeypatch):
        # The pre-existing `_BULK_IMPORT_MAX_FILES` notice is keyed on
        # the folder too, so it classifies as a notice without any
        # special-casing.
        monkeypatch.setattr(sc, "_BULK_IMPORT_MAX_FILES", 2)
        for n in range(4):
            (tmp_path / f"f{n}.gb").write_text(_MIN_GB)
        _, failures = sc._bulk_import_folder(tmp_path)
        bad_files, notes = sc._bulk_import_split_failures(tmp_path, failures)
        assert any("only the first" in r for _, r in notes)
        assert bad_files == []


class TestNewCollectionModalFlow:
    """End-to-end: clicking + on collections view → NewCollectionModal →
    submit name+folder → collection populated with imports."""

    async def test_create_empty_collection_no_folder(self):
        sc._save_collections([])
        sc._set_active_collection_name(None)
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.05)
            lib = app.query_one("#library", sc.LibraryPanel)
            lib._view_mode = "collections"
            lib._apply_view_mode()
            lib._repopulate_collections()
            lib.query_one("#btn-coll-add").action_press()
            await pilot.pause(0.2)
            modal = app.screen
            assert isinstance(modal, sc.NewCollectionModal)
            modal.query_one("#newcoll-name").value = "Empty"
            modal.query_one("#btn-newcoll-ok").action_press()
            await pilot.pause(0.2)
            colls = sc._load_collections()
            empty = [c for c in colls if c["name"] == "Empty"]
            assert len(empty) == 1
            assert empty[0]["plasmids"] == []
            app.exit()

    async def test_create_collection_with_bulk_import(self):
        from pathlib import Path
        fixtures_dir = Path(__file__).parent
        if not list(fixtures_dir.glob("FFE*.dna")):
            pytest.skip("No FFE .dna fixtures present")
        sc._save_collections([])
        sc._set_active_collection_name(None)
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.05)
            lib = app.query_one("#library", sc.LibraryPanel)
            lib._view_mode = "collections"
            lib._apply_view_mode()
            lib._repopulate_collections()
            lib.query_one("#btn-coll-add").action_press()
            await pilot.pause(0.2)
            modal = app.screen
            assert isinstance(modal, sc.NewCollectionModal)
            modal.query_one("#newcoll-name").value = "FFE Trial"
            # Bypass the DirectoryTree click → set the selection directly.
            modal._selected_folder = fixtures_dir
            modal.query_one("#btn-newcoll-ok").action_press()
            # Poll instead of fixed pause: bulk-import worker walks the
            # fixtures dir, parses each file, and only then dispatches
            # the dismiss callback that writes the collection. Wall
            # time is filesystem-dependent so a fixed 0.5 s flaked
            # under CI load. Cap at ~5 s.
            for _ in range(50):
                await pilot.pause(0.1)
                if any(c["name"] == "FFE Trial"
                        for c in sc._load_collections()):
                    break
            colls = sc._load_collections()
            ffe = [c for c in colls if c["name"] == "FFE Trial"]
            assert len(ffe) == 1
            # All fixtures imported with non-empty sequences
            assert len(ffe[0]["plasmids"]) >= 5
            for e in ffe[0]["plasmids"]:
                assert e["size"] > 0 and e["gb_text"]
            app.exit()

    async def test_clear_folder_button_deselects(self):
        from pathlib import Path
        fixtures_dir = Path(__file__).parent
        sc._save_collections([])
        sc._set_active_collection_name(None)
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.05)
            lib = app.query_one("#library", sc.LibraryPanel)
            lib._view_mode = "collections"
            lib._apply_view_mode()
            lib._repopulate_collections()
            lib.query_one("#btn-coll-add").action_press()
            await pilot.pause(0.2)
            modal = app.screen
            modal._selected_folder = fixtures_dir
            assert modal._selected_folder is not None
            modal.query_one("#btn-newcoll-clear").action_press()
            await pilot.pause(0.05)
            assert modal._selected_folder is None
            app.exit()


class TestBackButtonUnsavedPrompt:
    """Pressing the Back button must check for unsaved edits and prompt
    the user. Save → save then leave; Discard → revert + leave; Cancel
    → stay in plasmids view."""

    @pytest.fixture(autouse=True)
    def _no_seed(self, monkeypatch):
        monkeypatch.setattr(sc.PlasmidApp, "_seed_default_library",
                            lambda self: None)

    async def test_back_button_visible_in_plasmids_view(self, tiny_record):
        sc._save_collections([{"name": "C", "plasmids": []}])
        sc._set_active_collection_name("C")
        app = sc.PlasmidApp()
        app._preload_record = tiny_record
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.05)
            lib = app.query_one("#library", sc.LibraryPanel)
            assert lib._view_mode == "plasmids"
            btn = lib.query_one("#btn-lib-back")
            # The back button lives in the bottom button row (it took
            # over the slot the old ◈ annotate button used). Label is
            # the universal "←" back arrow.
            assert lib.query_one("#lib-btns").display is True
            assert "←" in str(btn.label)
            app.exit()

    async def test_back_button_hidden_in_collections_view(self):
        sc._save_collections([{"name": "C", "plasmids": []}])
        sc._set_active_collection_name(None)  # force collections view
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.05)
            lib = app.query_one("#library", sc.LibraryPanel)
            lib._view_mode = "collections"
            lib._apply_view_mode()
            # In collections view the whole plasmid-button row hides,
            # which carries the back button along with it.
            assert lib.query_one("#lib-btns").display is False
            app.exit()

    async def test_back_with_no_unsaved_goes_back_directly(self, tiny_record):
        sc._save_collections([{"name": "C", "plasmids": []}])
        sc._set_active_collection_name("C")
        app = sc.PlasmidApp()
        app._preload_record = tiny_record
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.1)
            assert app._unsaved is False
            lib = app.query_one("#library", sc.LibraryPanel)
            lib.query_one("#btn-lib-back").action_press()
            await pilot.pause(0.1)
            # No modal — went straight to collections view.
            assert lib._view_mode == "collections"
            assert type(app.screen).__name__ != "UnsavedNavigateModal"
            app.exit()

    async def test_back_with_unsaved_pushes_modal(self, tiny_record):
        sc._save_collections([{"name": "C", "plasmids": []}])
        sc._set_active_collection_name("C")
        app = sc.PlasmidApp()
        app._preload_record = tiny_record
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.1)
            app._mark_dirty()  # simulate an unsaved edit
            await pilot.pause(0.05)
            lib = app.query_one("#library", sc.LibraryPanel)
            assert lib._view_mode == "plasmids"
            lib.query_one("#btn-lib-back").action_press()
            await pilot.pause(0.2)
            # Modal pushed; still in plasmids view.
            assert isinstance(app.screen, sc.UnsavedNavigateModal)
            assert lib._view_mode == "plasmids"
            app.exit()

    async def test_modal_cancel_keeps_plasmids_view(self, tiny_record):
        sc._save_collections([{"name": "C", "plasmids": []}])
        sc._set_active_collection_name("C")
        app = sc.PlasmidApp()
        app._preload_record = tiny_record
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.1)
            app._mark_dirty()
            await pilot.pause(0.05)
            lib = app.query_one("#library", sc.LibraryPanel)
            lib.query_one("#btn-lib-back").action_press()
            await pilot.pause(0.2)
            assert isinstance(app.screen, sc.UnsavedNavigateModal)
            app.screen.query_one("#btn-navunsv-cancel").action_press()
            await pilot.pause(0.1)
            assert lib._view_mode == "plasmids"
            assert app._unsaved is True  # state preserved
            app.exit()

    async def test_modal_discard_reverts_and_goes_back(self, tiny_record):
        sc._save_collections([{"name": "C", "plasmids": []}])
        sc._set_active_collection_name("C")
        app = sc.PlasmidApp()
        app._preload_record = tiny_record
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.2)  # let preload save to library
            app._mark_dirty()
            await pilot.pause(0.05)
            lib = app.query_one("#library", sc.LibraryPanel)
            lib.query_one("#btn-lib-back").action_press()
            await pilot.pause(0.2)
            app.screen.query_one("#btn-navunsv-discard").action_press()
            await pilot.pause(0.2)
            # Switched view, dirty cleared.
            assert lib._view_mode == "collections"
            assert app._unsaved is False
            app.exit()

    async def test_modal_save_persists_and_goes_back(self, tiny_record):
        sc._save_collections([{"name": "C", "plasmids": []}])
        sc._set_active_collection_name("C")
        app = sc.PlasmidApp()
        app._preload_record = tiny_record
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.2)
            app._mark_dirty()
            await pilot.pause(0.05)
            lib = app.query_one("#library", sc.LibraryPanel)
            lib.query_one("#btn-lib-back").action_press()
            await pilot.pause(0.2)
            app.screen.query_one("#btn-navunsv-save").action_press()
            await pilot.pause(0.3)
            # Saved → marked clean → switched to collections view.
            assert app._unsaved is False
            assert lib._view_mode == "collections"
            app.exit()


class TestPlasmidDeleteConfirmFlow:
    """The plasmid `−` button and the Delete key both go through
    LibraryDeleteConfirmModal (default focus on No) so a stray click
    or keypress can't silently nuke a saved plasmid."""

    @pytest.fixture(autouse=True)
    def _no_seed(self, monkeypatch):
        monkeypatch.setattr(sc.PlasmidApp, "_seed_default_library",
                            lambda self: None)

    async def test_button_pushes_confirm_modal(self, tiny_record):
        sc._save_collections([{"name": "C", "plasmids": []}])
        sc._set_active_collection_name("C")
        app = sc.PlasmidApp()
        app._preload_record = tiny_record
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.2)  # let preload save
            lib = app.query_one("#library", sc.LibraryPanel)
            t = lib.query_one("#lib-table")
            t.move_cursor(row=0)
            lib.query_one("#btn-lib-del").action_press()
            await pilot.pause(0.2)
            assert isinstance(app.screen, sc.LibraryDeleteConfirmModal)
            # Default focus is on No; cancel dismisses without deleting.
            app.screen.query_one("#btn-libdel-no").action_press()
            await pilot.pause(0.2)
            assert any(e.get("id") == tiny_record.id
                       for e in sc._load_library())
            app.exit()

    async def test_button_yes_deletes(self, tiny_record):
        sc._save_collections([{"name": "C", "plasmids": []}])
        sc._set_active_collection_name("C")
        app = sc.PlasmidApp()
        app._preload_record = tiny_record
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.2)
            lib = app.query_one("#library", sc.LibraryPanel)
            lib.query_one("#lib-table").move_cursor(row=0)
            lib.query_one("#btn-lib-del").action_press()
            await pilot.pause(0.2)
            app.screen.query_one("#btn-libdel-yes").action_press()
            await pilot.pause(0.2)
            assert all(e.get("id") != tiny_record.id
                       for e in sc._load_library())
            app.exit()

    async def test_delete_key_routes_through_same_confirm(self, tiny_record):
        sc._save_collections([{"name": "C", "plasmids": []}])
        sc._set_active_collection_name("C")
        app = sc.PlasmidApp()
        app._preload_record = tiny_record
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.2)
            lib = app.query_one("#library", sc.LibraryPanel)
            lib.query_one("#lib-table").focus()
            lib.query_one("#lib-table").move_cursor(row=0)
            await pilot.pause(0.05)
            app.action_delete_feature()
            await pilot.pause(0.2)
            assert isinstance(app.screen, sc.LibraryDeleteConfirmModal)
            app.exit()


class TestCollectionDeleteKeyFlow:
    """The Delete key in collections view triggers the same two-stage
    confirm as the `−` button — friendly modal then loud red modal."""

    @pytest.fixture(autouse=True)
    def _no_seed(self, monkeypatch):
        monkeypatch.setattr(sc.PlasmidApp, "_seed_default_library",
                            lambda self: None)

    async def test_delete_key_in_collections_view_pushes_first_confirm(self):
        sc._save_collections([{"name": "Doomed", "plasmids": []}])
        sc._set_active_collection_name(None)
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.05)
            lib = app.query_one("#library", sc.LibraryPanel)
            lib._view_mode = "collections"
            lib._apply_view_mode()
            lib._repopulate_collections()
            t = lib.query_one("#lib-coll-table")
            t.focus()
            t.move_cursor(row=0)
            await pilot.pause(0.05)
            app.action_delete_feature()
            await pilot.pause(0.2)
            assert isinstance(app.screen, sc.CollectionDeleteConfirmModal)
            app.exit()

    async def test_delete_key_full_two_stage_flow(self):
        sc._save_collections([{"name": "Doomed", "plasmids": []}])
        sc._set_active_collection_name(None)
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.05)
            lib = app.query_one("#library", sc.LibraryPanel)
            lib._view_mode = "collections"
            lib._apply_view_mode()
            lib._repopulate_collections()
            t = lib.query_one("#lib-coll-table")
            t.focus()
            t.move_cursor(row=0)
            await pilot.pause(0.05)
            app.action_delete_feature()
            await pilot.pause(0.2)
            app.screen.query_one("#btn-colldel-yes").action_press()
            await pilot.pause(0.2)
            assert isinstance(app.screen, sc.ScaryDeleteConfirmModal)
            await pilot.pause()   # drain mount messages so the modal's buttons
            await pilot.pause()   # exist before we query them (flakes under -n auto)
            app.screen.query_one("#btn-scarydel-yes").action_press()
            await pilot.pause(0.2)
            assert sc._load_collections() == []
            app.exit()


class TestSaveLoadedPlasmidToCollection:
    """The '+' button in plasmids view writes the current record into the
    active collection (via _save_library → _sync_active_collection_plasmids)."""

    @pytest.fixture(autouse=True)
    def _no_seed(self, monkeypatch):
        monkeypatch.setattr(sc.PlasmidApp, "_seed_default_library",
                            lambda self: None)

    async def test_add_record_lands_in_active_collection(self, tiny_record):
        sc._save_collections([{"name": "MyCol", "plasmids": []}])
        sc._set_active_collection_name("MyCol")
        app = sc.PlasmidApp()
        app._preload_record = tiny_record
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.2)  # let preload + add_entry settle
            coll = next(c for c in sc._load_collections()
                        if c.get("name") == "MyCol")
            ids = [p.get("id") for p in coll["plasmids"]]
            assert tiny_record.id in ids
            app.exit()


class TestSearchCollectionsLibrary:
    """Pure helper test for `_search_collections_library` — fuzzy matches
    plasmid names across every collection on disk. The agent endpoint
    (`_h_search_library`) is covered separately in test_agent_api.py."""

    def test_empty_query_returns_everything(self):
        sc._save_collections([
            {"name": "A", "plasmids": [
                {"id": "x", "name": "x", "size": 1, "gb_text": "x"},
                {"id": "y", "name": "y", "size": 1, "gb_text": "y"},
            ]},
            {"name": "B", "plasmids": [
                {"id": "z", "name": "z", "size": 1, "gb_text": "z"},
            ]},
        ])
        out = sc._search_collections_library("")
        assert {(m["collection"], m["name"]) for m in out} == {
            ("A", "x"), ("A", "y"), ("B", "z"),
        }

    def test_fuzzy_match_filters_across_collections(self):
        sc._save_collections([
            {"name": "A", "plasmids": [
                {"id": "p1", "name": "pUC19_alpha", "size": 1,
                 "gb_text": "x"},
                {"id": "p2", "name": "pET28b",     "size": 1,
                 "gb_text": "x"},
            ]},
            {"name": "B", "plasmids": [
                {"id": "p3", "name": "pUC19_beta",  "size": 1,
                 "gb_text": "x"},
            ]},
        ])
        out = sc._search_collections_library("puc19")
        names = {(m["collection"], m["name"]) for m in out}
        assert names == {("A", "pUC19_alpha"), ("B", "pUC19_beta")}

    def test_limit_caps_results(self):
        sc._save_collections([
            {"name": "Big", "plasmids": [
                {"id": str(i), "name": f"p{i}", "size": 1, "gb_text": "x"}
                for i in range(20)
            ]},
        ])
        out = sc._search_collections_library("", limit=7)
        assert len(out) == 7

    def test_skips_non_dict_entries(self):
        """A corrupted collection with stray non-dict members must
        not crash the iterator."""
        sc._save_collections([
            {"name": "Ugly", "plasmids": [
                {"id": "good", "name": "good", "size": 1, "gb_text": "x"},
                "not-a-dict",  # type: ignore[list-item]
                42,            # type: ignore[list-item]
            ]},
        ])
        out = sc._search_collections_library("")
        assert [m["name"] for m in out] == ["good"]

    def test_skips_entries_without_id(self):
        """Regression guard for 2026-05-06: entries with no `id` would
        round-trip a `("collection", "")` payload that the loader then
        aliased to whichever entry it happened to find first. Helper
        now skips them outright."""
        sc._save_collections([
            {"name": "X", "plasmids": [
                {"id": "real", "name": "real", "size": 1, "gb_text": "x"},
                {"name": "no-id-here", "size": 1, "gb_text": "y"},
                {"id": "", "name": "blank-id", "size": 1, "gb_text": "z"},
            ]},
        ])
        out = sc._search_collections_library("")
        assert [m["name"] for m in out] == ["real"]


class TestActionFindPlasmid:
    """`PlasmidApp.action_find_plasmid` opens `LibrarySearchModal` and,
    on row pick, switches to the match's collection and loads the
    plasmid via the existing `_apply_record` flow."""

    @pytest.fixture(autouse=True)
    def _no_seed(self, monkeypatch):
        monkeypatch.setattr(sc.PlasmidApp, "_seed_default_library",
                            lambda self: None)

    async def test_action_pushes_search_modal(self):
        sc._save_collections([{"name": "C", "plasmids": []}])
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.05)
            app.action_find_plasmid()
            await pilot.pause(0.1)
            assert isinstance(app.screen, sc.LibrarySearchModal)
            app.exit()

    async def test_pick_switches_collection_and_loads(self, tiny_record):
        # Two collections; the target plasmid lives in the non-active one.
        sc._save_collections([
            {"name": "Active", "plasmids": []},
            {"name": "OtherCol", "plasmids": [{
                "id":      tiny_record.id,
                "name":    tiny_record.name,
                "size":    len(tiny_record.seq),
                "n_feats": 0,
                "gb_text": sc._record_to_gb_text(tiny_record),
            }]},
        ])
        sc._set_active_collection_name("Active")
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.05)
            # Synthesise the modal-dismiss callback directly — pilot
            # row clicks on a freshly composed DataTable inside a modal
            # are flake-prone (cf. the bulk-import test fix).
            app.action_find_plasmid()
            await pilot.pause(0.1)
            modal = app.screen
            assert isinstance(modal, sc.LibrarySearchModal)
            modal.dismiss(("OtherCol", tiny_record.id))
            await pilot.pause(0.2)
            assert sc._get_active_collection_name() == "OtherCol"
            assert app._current_record is not None
            assert app._current_record.id == tiny_record.id
            app.exit()


# ── Content-aware collision rename ([INV-167]) ────────────────────────────────

class TestCopyVsAltRename:
    """A name-collision suffix is a CLAIM about the entry, so it has to
    be true.

    2026-07-25 incident: a cross-collection move landed three fragments
    whose names already existed in the target. Each was renamed
    "<name> COPY" purely because the NAME matched — but all three held
    different sequences. The user read "COPY", concluded they were
    redundant duplicates, and deleted them. They were distinct
    constructs; the data was only recovered from the daily snapshot.

    Rule: " COPY" only when the sequence (`gb_ref`) genuinely matches,
    " ALT" when the name collides but the content differs.
    """

    @staticmethod
    def _commit(name, gb_ref, collection="T"):
        sc._commit_library_entry_to_collection(
            {"id": sc._sanitize_name_for_id(name) if hasattr(
                sc, "_sanitize_name_for_id") else name,
             "name": name, "size": 10, "n_feats": 0,
             "gb_ref": gb_ref, "gb_text": "FAKE"},
            collection,
        )

    @staticmethod
    def _names(collection="T"):
        colls = sc._load_collections()
        c = next(x for x in colls if x.get("name") == collection)
        return [p.get("name") for p in c.get("plasmids", [])]

    def test_same_sequence_is_labelled_copy(self):
        self._commit("frag", "ref-identical")
        self._commit("frag", "ref-identical")
        # Same gb_ref → genuinely a copy, so say so.
        assert self._names() == ["frag", "frag COPY"]

    def test_different_sequence_is_labelled_alt_not_copy(self):
        self._commit("frag", "ref-aaa")
        self._commit("frag", "ref-bbb")
        names = self._names()
        assert names == ["frag", "frag ALT"], names
        # The regression that caused the incident: never claim "COPY"
        # for a different sequence.
        assert "frag COPY" not in names

    def test_unknown_ref_keeps_the_legacy_copy_label(self):
        # " ALT" is a claim too, and it needs proof. Without a gb_ref on
        # both sides we cannot show the sequences differ, so the legacy
        # " COPY" stands — calling a genuine duplicate "ALT" would be
        # its own lie (the duplicate-in-place flow is exactly that case).
        # Real entries always carry a gb_ref once dehydrated, so the
        # proof is available wherever it actually matters.
        self._commit("frag", "")
        self._commit("frag", "")
        assert self._names() == ["frag", "frag COPY"]

    def test_alt_needs_every_collider_to_be_known(self):
        # One collider with an unknown ref → difference is unprovable →
        # fall back to " COPY" rather than guess.
        self._commit("frag", "")
        self._commit("frag", "ref-known")
        assert self._names() == ["frag", "frag COPY"]

    def test_suffix_numbering_stays_per_kind(self):
        self._commit("frag", "ref-same")
        self._commit("frag", "ref-same")   # frag COPY
        self._commit("frag", "ref-other")  # frag ALT
        self._commit("frag", "ref-same")   # frag COPY 2
        names = self._names()
        assert names == ["frag", "frag COPY", "frag ALT", "frag COPY 2"], names

    def test_suffix_uses_spaces_never_underscore(self):
        # [feedback_no_underscores_in_names] — display names stay
        # underscore-free.
        self._commit("frag", "ref-x")
        self._commit("frag", "ref-y")
        assert all("_" not in n for n in self._names())


class TestDeleteConfirmLastCopyWarning:
    """[INV-167] The delete confirm must answer "am I about to lose this
    sequence?" — the question the user actually has. A NAME can never
    settle it (the 2026-07-25 incident deleted distinct constructs that
    merely shared a name), so the modal reports how many other entries
    carry the same `gb_ref`.
    """

    @staticmethod
    def _msg(modal) -> str:
        raw = modal.query_one("#libdel-msg").render()
        return getattr(raw, "plain", None) or str(raw)

    async def _render(self, dup_count):
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            app.push_screen(
                sc.LibraryDeleteConfirmModal("frag", 100, "frag", dup_count)
            )
            await pilot.pause(0.2)
            out = self._msg(app.screen)
            app.exit()
        return out

    async def test_sole_copy_is_flagged_loudly(self):
        msg = await self._render(0)
        assert "ONLY entry" in msg
        assert "loses it" in msg

    async def test_redundant_copy_is_reassuring(self):
        msg = await self._render(2)
        assert "identical sequence" in msg
        assert "2 other entries" in msg
        assert "ONLY entry" not in msg

    async def test_singular_grammar(self):
        msg = await self._render(1)
        assert "1 other entry" in msg
        assert "other entries" not in msg

    async def test_bracketed_name_is_not_swallowed_as_markup(self):
        """[INV-167] The message Static renders with markup=True. An
        unescaped `pUC19 [old]` has the bracketed part parsed as a style
        tag and SILENTLY DROPPED, so the dialog asks you to confirm
        deleting "pUC19" — the wrong name, in the one dialog where
        showing the wrong name is worst. Bracketed text is routine in
        NCBI-derived names (`[Candida] glabrata`)."""
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            app.push_screen(sc.LibraryDeleteConfirmModal(
                "pUC19 [old]", 100, "e1", 0))
            await pilot.pause(0.2)
            msg = self._msg(app.screen)
            app.exit()
        assert "pUC19 [old]" in msg, msg

    async def test_unknown_stays_neutral(self):
        # Primer library + other non-plasmid callers pass no count and
        # must keep the original wording (no false reassurance, no
        # false alarm).
        msg = await self._render(None)
        assert "ONLY entry" not in msg
        assert "identical sequence" not in msg
        assert "Undo with Ctrl+Z" in msg


class TestDeleteConfirmCountsAcrossCollections:
    """[INV-167] The count that drives the warning must span EVERY
    collection, not just the active one — a sequence still referenced
    from another collection genuinely survives the delete (and its blob
    won't be GC'd), while one referenced nowhere else is gone for good.
    """

    @pytest.fixture(autouse=True)
    def _no_seed(self, monkeypatch):
        monkeypatch.setattr(sc.PlasmidApp, "_seed_default_library",
                            lambda self: None)

    @staticmethod
    def _entry(eid, ref):
        return {"id": eid, "name": eid, "size": 10, "n_feats": 0,
                "gb_ref": ref, "gb_text": "FAKE"}

    async def _dup_count_for(self, collections, target_id):
        sc._save_collections(collections)
        sc._set_active_collection_name("A")
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.1)
            lib = app.query_one("#library", sc.LibraryPanel)
            t = lib.query_one("#lib-table")
            rows = [str(r.value) for r in t.rows]
            t.move_cursor(row=rows.index(target_id))
            lib._request_plasmid_delete()
            await pilot.pause(0.2)
            modal = app.screen
            assert isinstance(modal, sc.LibraryDeleteConfirmModal)
            count = modal.dup_count
            modal.query_one("#btn-libdel-no").action_press()
            await pilot.pause(0.1)
            app.exit()
        return count

    async def test_sequence_held_only_here_reports_zero(self):
        n = await self._dup_count_for([
            {"name": "A", "plasmids": [self._entry("solo", "ref-unique")]},
            {"name": "B", "plasmids": [self._entry("other", "ref-else")]},
        ], "solo")
        assert n == 0

    async def test_sequence_mirrored_in_another_collection_is_counted(self):
        # The exact shape of the 2026-07-25 incident: same sequence
        # living in two collections. Deleting one copy loses nothing.
        n = await self._dup_count_for([
            {"name": "A", "plasmids": [self._entry("here", "ref-shared")]},
            {"name": "B", "plasmids": [self._entry("there", "ref-shared")]},
        ], "here")
        assert n == 1

    async def test_same_name_different_sequence_is_NOT_counted(self):
        # The trap itself: identical NAMES, different sequences. The
        # name suggests a duplicate; the count must not agree.
        n = await self._dup_count_for([
            {"name": "A", "plasmids": [
                {"id": "twin", "name": "frag", "size": 10, "n_feats": 0,
                 "gb_ref": "ref-aaa", "gb_text": "FAKE"},
                {"id": "twin2", "name": "frag", "size": 10, "n_feats": 0,
                 "gb_ref": "ref-bbb", "gb_text": "FAKE"},
            ]},
        ], "twin")
        assert n == 0, "same name must never count as the same sequence"


# ── Library-delete undo ([INV-168]) ───────────────────────────────────────────

class TestLibraryDeleteUndo:
    """[INV-168] Deleting a library plasmid used to be unrecoverable in-app:
    the undo stack holds `(seq, cursor, record)` snapshots of the LOADED
    plasmid, a different domain entirely. On 2026-07-25 a user deleted four
    plasmids, pressed Ctrl+Z three times, got "Nothing to undo", and the data
    only came back off that morning's launch snapshot.
    """

    @pytest.fixture(autouse=True)
    def _no_seed(self, monkeypatch):
        monkeypatch.setattr(sc.PlasmidApp, "_seed_default_library",
                            lambda self: None)

    @staticmethod
    def _entry(eid, name=None, ref=None):
        return {"id": eid, "name": name or eid, "size": 10, "n_feats": 0,
                "gb_ref": ref or f"ref-{eid}", "gb_text": f"LOCUS {eid} 10 bp\n"}

    async def _app_with(self, entries, coll="C"):
        sc._save_collections([{"name": coll, "plasmids": entries}])
        sc._set_active_collection_name(coll)
        sc._state._library_cache = None
        sc._state._collections_cache = None
        return sc.PlasmidApp()

    async def _delete_row(self, pilot, app, entry_id):
        lib = app.query_one("#library", sc.LibraryPanel)
        t = lib.query_one("#lib-table")
        t.move_cursor(row=[str(r.value) for r in t.rows].index(entry_id))
        lib._request_plasmid_delete()
        await pilot.pause(0.2)
        app.screen.query_one("#btn-libdel-yes").action_press()
        await pilot.pause(0.3)
        return lib

    async def test_deleted_plasmid_comes_back(self):
        app = await self._app_with(
            [self._entry("a"), self._entry("b"), self._entry("c")])
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause(); await pilot.pause(0.2)
            lib = await self._delete_row(pilot, app, "b")
            assert [e["id"] for e in sc._load_library()] == ["a", "c"]
            lib.action_undo_delete()
            await pilot.pause(0.3)
            ids = [e["id"] for e in sc._load_library()]
            app.exit()
        # Back, and back in its ORIGINAL SLOT — not appended at the end.
        assert ids == ["a", "b", "c"], ids

    async def test_restores_in_reverse_order(self):
        app = await self._app_with(
            [self._entry("a"), self._entry("b"), self._entry("c")])
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause(); await pilot.pause(0.2)
            await self._delete_row(pilot, app, "a")
            lib = await self._delete_row(pilot, app, "c")
            assert [e["id"] for e in sc._load_library()] == ["b"]
            lib.action_undo_delete()
            await pilot.pause(0.3)
            after_one = [e["id"] for e in sc._load_library()]
            lib.action_undo_delete()
            await pilot.pause(0.3)
            after_two = [e["id"] for e in sc._load_library()]
            app.exit()
        assert after_one == ["b", "c"], after_one
        assert after_two == ["a", "b", "c"], after_two

    async def test_the_2026_07_25_incident_is_now_recoverable(self):
        # Four deletes in quick succession, then undo them all — the exact
        # shape of the incident that motivated this.
        app = await self._app_with([self._entry(f"p{i}") for i in range(6)])
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause(); await pilot.pause(0.2)
            for eid in ("p1", "p2", "p3", "p4"):
                lib = await self._delete_row(pilot, app, eid)
            assert [e["id"] for e in sc._load_library()] == ["p0", "p5"]
            for _ in range(4):
                lib.action_undo_delete()
                await pilot.pause(0.25)
            ids = [e["id"] for e in sc._load_library()]
            app.exit()
        assert ids == ["p0", "p1", "p2", "p3", "p4", "p5"], ids

    async def test_undo_with_empty_stack_is_a_gentle_noop(self):
        app = await self._app_with([self._entry("a")])
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause(); await pilot.pause(0.2)
            lib = app.query_one("#library", sc.LibraryPanel)
            lib.action_undo_delete()          # must not raise
            await pilot.pause(0.1)
            ids = [e["id"] for e in sc._load_library()]
            app.exit()
        assert ids == ["a"]

    async def test_restoring_twice_does_not_duplicate(self):
        app = await self._app_with([self._entry("a"), self._entry("b")])
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause(); await pilot.pause(0.2)
            lib = await self._delete_row(pilot, app, "b")
            lib.action_undo_delete()
            await pilot.pause(0.3)
            lib.action_undo_delete()          # stack now empty
            await pilot.pause(0.2)
            ids = [e["id"] for e in sc._load_library()]
            app.exit()
        assert ids == ["a", "b"], ids

    async def test_refuses_when_the_collection_was_switched(self):
        sc._save_collections([
            {"name": "C", "plasmids": [self._entry("a"), self._entry("b")]},
            {"name": "Other", "plasmids": [self._entry("z")]},
        ])
        sc._set_active_collection_name("C")
        sc._state._library_cache = None
        sc._state._collections_cache = None
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause(); await pilot.pause(0.2)
            lib = await self._delete_row(pilot, app, "b")
            sc._set_active_collection_name("Other")
            sc._state._library_cache = None
            lib.action_undo_delete()
            await pilot.pause(0.2)
            other = [e["id"] for e in sc._load_library()]
            # The record survives so it can still be used after switching back.
            depth = len(app._library_undo_stack())
            app.exit()
        assert "b" not in other, "restored into the WRONG collection"
        assert depth == 1

    async def test_stack_is_per_instance_not_shared(self):
        # `_library_undo` is declared on the class; a shared mutable list
        # would leak one app's deletions into the next.
        a, b = sc.PlasmidApp(), sc.PlasmidApp()
        a._push_library_undo({"name": "x", "entry": {}, "index": 0,
                              "collection": "C", "bin_before": None})
        assert len(a._library_undo_stack()) == 1
        assert b._library_undo_stack() == []

    async def test_stack_is_bounded(self):
        app = sc.PlasmidApp()
        for i in range(sc._LIBRARY_UNDO_MAX + 12):
            app._push_library_undo({"name": f"n{i}", "entry": {}, "index": 0,
                                    "collection": "C", "bin_before": None})
        stack = app._library_undo_stack()
        assert len(stack) == sc._LIBRARY_UNDO_MAX
        # Oldest dropped, newest kept.
        assert stack[-1]["name"] == f"n{sc._LIBRARY_UNDO_MAX + 11}"


class TestLibraryUndoKeyRouting:
    """[INV-168] Ctrl+Z is the keystroke the user actually reached for. With
    the library focused it must restore the last deleted plasmid; anywhere
    else it must still mean record-undo."""

    @pytest.fixture(autouse=True)
    def _no_seed(self, monkeypatch):
        monkeypatch.setattr(sc.PlasmidApp, "_seed_default_library",
                            lambda self: None)

    @staticmethod
    def _entry(eid):
        return {"id": eid, "name": eid, "size": 10, "n_feats": 0,
                "gb_ref": f"ref-{eid}", "gb_text": f"LOCUS {eid} 10 bp\n"}

    async def test_ctrl_z_in_library_restores_the_delete(self):
        sc._save_collections([{"name": "C", "plasmids": [
            self._entry("a"), self._entry("b")]}])
        sc._set_active_collection_name("C")
        sc._state._library_cache = None
        sc._state._collections_cache = None
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause(); await pilot.pause(0.2)
            lib = app.query_one("#library", sc.LibraryPanel)
            t = lib.query_one("#lib-table")
            t.focus()
            await pilot.pause(0.1)
            t.move_cursor(row=[str(r.value) for r in t.rows].index("b"))
            lib._request_plasmid_delete()
            await pilot.pause(0.2)
            app.screen.query_one("#btn-libdel-yes").action_press()
            await pilot.pause(0.3)
            assert [e["id"] for e in sc._load_library()] == ["a"]
            # The keystroke that failed the user on 2026-07-25.
            t.focus()
            await pilot.pause(0.1)
            await pilot.press("ctrl+z")
            await pilot.pause(0.4)
            ids = [e["id"] for e in sc._load_library()]
            app.exit()
        assert ids == ["a", "b"], ids

    async def test_record_undo_takes_precedence_over_the_library(self):
        """The sequence panel is not focusable, so the library table holds
        focus almost always on this screen. Routing Ctrl+Z on focus alone
        would hijack it after a sequence edit and hand back a plasmid instead
        of undoing the edit. The record stack wins whenever it has content;
        `u` restores regardless."""
        sc._save_collections([{"name": "C", "plasmids": [self._entry("a")]}])
        sc._set_active_collection_name("C")
        sc._state._library_cache = None
        sc._state._collections_cache = None
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause(); await pilot.pause(0.2)
            app._push_library_undo(
                {"name": "ghost", "index": 0, "collection": "C",
                 "bin_before": None,
                 "entry": {"id": "ghost", "name": "ghost", "size": 10,
                           "n_feats": 0, "gb_ref": "ref-ghost",
                           "gb_text": "LOCUS ghost 10 bp\n"}})
            # Pretend the record editor has undo history.
            app._undo_stack = [("ACGT", 0, None)]
            await pilot.press("ctrl+z")
            await pilot.pause(0.3)
            depth = len(app._library_undo_stack())
            ids = [e["id"] for e in sc._load_library()]
            app.exit()
        assert depth == 1, "record history must win — library stack untouched"
        assert "ghost" not in ids, "Ctrl+Z resurrected a plasmid mid-edit"

    async def test_u_restores_even_with_record_history(self):
        sc._save_collections([{"name": "C", "plasmids": [
            self._entry("a"), self._entry("b")]}])
        sc._set_active_collection_name("C")
        sc._state._library_cache = None
        sc._state._collections_cache = None
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause(); await pilot.pause(0.2)
            lib = app.query_one("#library", sc.LibraryPanel)
            t = lib.query_one("#lib-table")
            t.move_cursor(row=[str(r.value) for r in t.rows].index("b"))
            lib._request_plasmid_delete()
            await pilot.pause(0.2)
            app.screen.query_one("#btn-libdel-yes").action_press()
            await pilot.pause(0.3)
            app._undo_stack = [("ACGT", 0, None)]   # record history present
            lib.action_undo_delete()
            await pilot.pause(0.3)
            ids = [e["id"] for e in sc._load_library()]
            app.exit()
        assert ids == ["a", "b"], ids

    async def test_dead_end_undo_points_at_the_restore(self, monkeypatch):
        # "Nothing to undo" three times is where the incident's user gave up.
        sc._save_collections([{"name": "C", "plasmids": [self._entry("a")]}])
        sc._set_active_collection_name("C")
        sc._state._library_cache = None
        sc._state._collections_cache = None
        app = sc.PlasmidApp()
        seen: "list[str]" = []
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause(); await pilot.pause(0.2)
            app._push_library_undo(
                {"name": "gone", "index": 0, "collection": "C",
                 "bin_before": None,
                 "entry": {"id": "gone", "name": "gone", "size": 10,
                           "n_feats": 0, "gb_ref": "ref-gone",
                           "gb_text": "LOCUS gone 10 bp\n"}})
            monkeypatch.setattr(
                sc.PlasmidApp, "notify",
                lambda self, msg, **k: seen.append(str(msg)))
            app.undo.undo()
            await pilot.pause(0.1)
            app.exit()
        assert seen, "undo produced no message"
        assert "can still be restored" in seen[-1], seen


class TestAgentDeleteIsUndoable:
    """[INV-168] Agents are meant to manage the library — `delete-from-library`
    exists and should. What must NOT be reachable over HTTP is the whole-data
    master wipe (a different thing, guarded by
    `test_master_delete.py::test_no_agent_endpoint_exposes_wipe`). So an agent
    delete gets the same one-keystroke safety net a human delete has.
    """

    @pytest.fixture(autouse=True)
    def _no_seed(self, monkeypatch):
        monkeypatch.setattr(sc.PlasmidApp, "_seed_default_library",
                            lambda self: None)

    @staticmethod
    def _entry(eid, name=None):
        return {"id": eid, "name": name or eid, "size": 10, "n_feats": 0,
                "gb_ref": f"ref-{eid}", "gb_text": f"LOCUS {eid} 10 bp\n"}

    @staticmethod
    def _inline_call_from_thread(app):
        """The handler marshals its work onto the UI thread via
        `call_from_thread`, which Textual refuses to run FROM that thread.
        These tests already run on it, so call inline — the same shim the
        agent-API suite's fake app uses."""
        app.call_from_thread = lambda fn, *a, **k: fn(*a, **k)

    async def test_agent_delete_can_be_undone_by_the_user(self):
        sc._save_collections([{"name": "C", "plasmids": [
            self._entry("a"), self._entry("b"), self._entry("c")]}])
        sc._set_active_collection_name("C")
        sc._state._library_cache = None
        sc._state._collections_cache = None
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause(); await pilot.pause(0.2)
            self._inline_call_from_thread(app)
            res = sc._h_delete_from_library(app, {"name": "b"})
            await pilot.pause(0.2)
            assert res.get("ok") and res.get("deleted") == 1, res
            assert [e["id"] for e in sc._load_library()] == ["a", "c"]
            lib = app.query_one("#library", sc.LibraryPanel)
            lib.action_undo_delete()
            await pilot.pause(0.3)
            ids = [e["id"] for e in sc._load_library()]
            app.exit()
        assert ids == ["a", "b", "c"], ids

    async def test_multi_entry_delete_restores_in_order(self):
        # `delete-from-library` matches by NAME, so one call can remove
        # several entries. They must come back in their original slots.
        sc._save_collections([{"name": "C", "plasmids": [
            self._entry("a", "keep"), self._entry("b", "dupe"),
            self._entry("c", "keep2"), self._entry("d", "dupe")]}])
        sc._set_active_collection_name("C")
        sc._state._library_cache = None
        sc._state._collections_cache = None
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause(); await pilot.pause(0.2)
            self._inline_call_from_thread(app)
            res = sc._h_delete_from_library(app, {"name": "dupe"})
            await pilot.pause(0.2)
            assert res.get("deleted") == 2, res
            assert [e["id"] for e in sc._load_library()] == ["a", "c"]
            lib = app.query_one("#library", sc.LibraryPanel)
            lib.action_undo_delete()
            await pilot.pause(0.3)
            lib.action_undo_delete()
            await pilot.pause(0.3)
            ids = [e["id"] for e in sc._load_library()]
            app.exit()
        assert ids == ["a", "b", "c", "d"], ids

    async def test_failed_save_records_no_undo(self, monkeypatch):
        # A delete that never reached disk must not leave a phantom undo
        # record offering to "restore" something that was never removed.
        sc._save_collections([{"name": "C", "plasmids": [
            self._entry("a"), self._entry("b")]}])
        sc._set_active_collection_name("C")
        sc._state._library_cache = None
        sc._state._collections_cache = None
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause(); await pilot.pause(0.2)
            monkeypatch.setattr(
                sc, "_save_library",
                lambda *a, **k: (_ for _ in ()).throw(OSError("disk full")))
            self._inline_call_from_thread(app)
            res = sc._h_delete_from_library(app, {"name": "b"})
            await pilot.pause(0.2)
            depth = len(app._library_undo_stack())
            app.exit()
        assert isinstance(res, tuple) and res[1] == 500, res
        assert depth == 0, "a failed delete must not record an undo"


# ══════════════════════════════════════════════════════════════════════════════
# Collection switch: load the row the user SEES, and never block on a genome.
# [INV-180] — user report 2026-08-05 ("loading the collection and it hangs").
# ══════════════════════════════════════════════════════════════════════════════


@pytest.mark.asyncio
class TestCollectionSwitchAutoLoad:
    """`LibraryPanel._commit_collection_switch` picked `plasmids[0]` — the raw
    STORED order — while the panel renders name-sorted. A reorder that is
    invisible in the list therefore changed what opens, and a chromosome-scale
    entry landing first froze the UI for a full-sequence render (24 s at
    4.8 Mb). Driven through the real panel on a live app."""

    @staticmethod
    def _p(name, size, gb="LOCUS x 10 bp DNA linear UNK 01-JAN-2026\n//\n"):
        return {"id": name.replace(" ", "_"), "name": name, "size": size,
                "gb_text": gb}

    async def _switch_to(self, plasmids):
        """Commit a real collection switch; report what reached the canvas."""
        sc._save_collections([{"name": "Target", "plasmids": plasmids}])
        app = sc.PlasmidApp()
        seen = {}
        async with app.run_test(size=(140, 50)) as pilot:
            await pilot.pause()
            panel = app.query_one(sc.LibraryPanel)
            orig = type(panel).post_message
            def _spy(self, message):
                if isinstance(message, sc.LibraryPanel.PlasmidLoad):
                    seen["entry"] = message.entry
                return orig(self, message)
            type(panel).post_message = _spy
            try:
                panel._commit_collection_switch(
                    "Target", {"name": "Target", "plasmids": plasmids})
                await pilot.pause(0.2)
            finally:
                type(panel).post_message = orig
            app.exit()
        return seen

    async def test_loads_the_first_row_as_displayed_not_as_stored(self):
        """Stored order leads with 'zeta'; the list shows 'alpha' on top."""
        seen = await self._switch_to([self._p("zeta", 100), self._p("alpha", 100)])
        assert seen.get("entry", {}).get("name") == "alpha"

    async def test_a_chromosome_scale_first_row_is_not_auto_loaded(self):
        big = sc._LAZY_RENDER_THRESHOLD_BP + 1
        seen = await self._switch_to([self._p("aaa genome", big),
                                      self._p("bbb small", 900)])
        assert "entry" not in seen, "a genome must not be opened automatically"

    async def test_a_normal_first_row_still_auto_loads(self):
        seen = await self._switch_to([self._p("aaa", 5000)])
        assert seen.get("entry", {}).get("name") == "aaa"



    async def test_a_malformed_row_cannot_break_the_switch(self):
        """The selection now touches EVERY row, not just index 0 — a stray
        non-dict must not turn a collection switch into a traceback."""
        seen = await self._switch_to(
            ["not-a-dict", self._p("aaa ok", 5000)])   # type: ignore[list-item]
        assert seen.get("entry", {}).get("name") == "aaa ok"

    async def test_an_empty_collection_loads_nothing(self):
        seen = await self._switch_to([])
        assert "entry" not in seen
