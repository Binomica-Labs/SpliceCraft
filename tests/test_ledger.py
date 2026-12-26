"""test_ledger — [INV-250] tamper-evident provenance ledger.

The properties worth having:
  * the chain detects edits, deletions and reorderings of past entries;
  * a torn final line (crash mid-append) is reported as a torn tail, NOT as
    a broken chain — otherwise one unclean shutdown reads as tampering;
  * the module never claims to prove TIME, only order and integrity;
  * appending is internal — no agent endpoint writes an arbitrary entry.
"""
from __future__ import annotations

import json

import pytest

import splicecraft as sc
import splicecraft_ledger as led


@pytest.fixture
def ledger(tmp_path, monkeypatch):
    """Point the ledger at an isolated dir and authorise writes there.

    Also neuters the ONE target of `_perform_master_delete` that is not
    already redirected by `_protect_user_data`: `_log_files()` resolves to the
    live log file, and a test that really deletes it pulls the log out from
    under every other test sharing this xdist worker. Found the hard way — it
    surfaced as three unrelated tests failing in a release run and passing on
    their own, which is the signature `[feedback_flake_may_be_a_real_race]`
    says not to dismiss."""
    import splicecraft_backup as sc_backup
    monkeypatch.setattr(sc._state, "_PROVENANCE_DIR", tmp_path / "provenance",
                        raising=False)
    monkeypatch.setattr(sc_backup, "_log_files", lambda: [], raising=False)
    # Likewise global and nothing to do with provenance: the wipe stops the
    # agent API server, which another test on this worker may be holding.
    monkeypatch.setattr(sc, "_stop_agent_api", lambda *a, **kw: None,
                        raising=False)
    sc._authorize_writes_for_sandbox(tmp_path)
    return led


def _rewrite(entries):
    """Write entries back verbatim — the attacker's move."""
    path = led.ledger_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        for e in entries:
            fh.write(json.dumps(e, sort_keys=True, separators=(",", ":"),
                                ensure_ascii=False) + "\n")


class TestChainBasics:

    def test_empty_ledger_verifies(self, ledger):
        res = ledger.verify_chain()
        assert res["ok"] is True and res["n_entries"] == 0
        assert res["head"] == ledger.GENESIS_PREV

    def test_genesis_links_to_zeros(self, ledger):
        e = ledger.append("test.first", actor="human")
        assert e["prev"] == ledger.GENESIS_PREV and e["seq"] == 1

    def test_entries_chain_and_verify(self, ledger):
        a = ledger.append("test.a", actor="human")
        b = ledger.append("test.b", actor="agent")
        c = ledger.append("test.c", actor="system")
        assert b["prev"] == a["hash"] and c["prev"] == b["hash"]
        assert [x["seq"] for x in (a, b, c)] == [1, 2, 3]
        res = ledger.verify_chain()
        assert res["ok"] is True and res["n_entries"] == 3
        assert res["head"] == c["hash"]

    def test_head_hash_tracks_the_newest_entry(self, ledger):
        ledger.append("test.a")
        last = ledger.append("test.b")
        assert ledger.head_hash() == last["hash"]

    def test_content_hash_matches_the_blob_store_construction(self, ledger):
        """A ledger entry about a saved plasmid must carry the SAME hash the
        blob is filed under, or the two cannot be matched up."""
        gb = "LOCUS x 10 bp DNA linear\nORIGIN\n//\n"
        assert ledger.content_hash(gb) == sc._blob_hash(gb)


class TestTamperDetection:

    def test_edited_entry_is_caught(self, ledger):
        ledger.append("test.a", target="original")
        ledger.append("test.b")
        entries = ledger.read_entries()
        entries[0]["target"] = "tampered"          # keep the old hash
        _rewrite(entries)
        res = ledger.verify_chain()
        assert res["ok"] is False and res["first_broken_seq"] == 1
        assert "hash" in res["reason"]

    def test_edited_entry_with_recomputed_hash_still_breaks_the_link(
            self, ledger):
        """The interesting case: a careful attacker recomputes the hash of the
        entry they edited. The NEXT entry's `prev` no longer matches."""
        ledger.append("test.a", target="original")
        ledger.append("test.b")
        entries = ledger.read_entries()
        entries[0]["target"] = "tampered"
        entries[0]["hash"] = ledger.entry_hash(entries[0])
        _rewrite(entries)
        res = ledger.verify_chain()
        assert res["ok"] is False and res["first_broken_seq"] == 2
        assert "previous hash" in res["reason"]

    def test_deleted_middle_entry_is_caught(self, ledger):
        for n in "abc":
            ledger.append(f"test.{n}")
        entries = ledger.read_entries()
        _rewrite([entries[0], entries[2]])
        res = ledger.verify_chain()
        assert res["ok"] is False

    def test_reordered_entries_are_caught(self, ledger):
        for n in "abc":
            ledger.append(f"test.{n}")
        entries = ledger.read_entries()
        _rewrite([entries[1], entries[0], entries[2]])
        res = ledger.verify_chain()
        assert res["ok"] is False

    def test_truncating_the_history_is_caught_by_the_head(self, ledger):
        """Dropping the TAIL leaves a self-consistent chain — that is inherent
        to the format, and the defence is the head hash recorded elsewhere."""
        for n in "abc":
            ledger.append(f"test.{n}")
        head_before = ledger.head_hash()
        entries = ledger.read_entries()
        _rewrite(entries[:2])
        assert ledger.verify_chain()["ok"] is True      # honest: still intact
        assert ledger.head_hash() != head_before        # but the head moved

    def test_whole_entry_appended_by_hand_is_caught(self, ledger):
        ledger.append("test.a")
        entries = ledger.read_entries()
        forged = dict(entries[0])
        forged.update(seq=2, op="test.forged", prev=entries[0]["hash"])
        _rewrite(entries + [forged])                    # stale `hash`
        assert ledger.verify_chain()["ok"] is False


class TestTornTailIsNotTampering:

    def test_partial_final_line_reports_a_torn_tail(self, ledger):
        ledger.append("test.a")
        ledger.append("test.b")
        path = ledger.ledger_path()
        with open(path, "a", encoding="utf-8") as fh:
            fh.write('{"seq": 3, "op": "test.c", "pr')   # crash mid-write
        res = ledger.verify_chain()
        assert res["ok"] is True, "one unclean shutdown must not read as tampering"
        assert res["malformed_tail"] is True
        assert res["n_entries"] == 2

    def test_junk_inserted_between_entries_is_reported_not_fatal(self, ledger):
        """Inserting junk alters and removes nothing — the two real entries
        are still linked, so the chain is intact and the junk is REPORTED.

        Treating any malformed line as fatal was the first cut's mistake: it
        made one crash mid-append poison the ledger permanently. The integrity
        guarantee lives in hash linkage, not in line hygiene, and junk cannot
        fake linkage — see `test_a_garbled_real_entry_is_still_caught`, where
        junk REPLACES an entry and is caught."""
        ledger.append("test.a")
        ledger.append("test.b")
        entries = ledger.read_entries()
        path = ledger.ledger_path()
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(json.dumps(entries[0], sort_keys=True,
                                separators=(",", ":")) + "\n")
            fh.write("NOT JSON\n")
            fh.write(json.dumps(entries[1], sort_keys=True,
                                separators=(",", ":")) + "\n")
        res = ledger.verify_chain()
        assert res["ok"] is True, res["reason"]
        assert res["malformed_lines"] == [2]
        assert res["n_entries"] == 2

    def test_a_malformed_line_is_surfaced_not_dropped(self, ledger):
        ledger.append("test.a")
        with open(ledger.ledger_path(), "a", encoding="utf-8") as fh:
            fh.write("garbage\n")
        entries = ledger.read_entries()
        assert any("_malformed" in e for e in entries)


class TestCanonicalForm:

    def test_hash_covers_every_written_field(self, ledger):
        """A field present in the entry but absent from `_HASHED_FIELDS` is
        editable without detection. This asserts the two agree."""
        e = ledger.append("test.a", target="t", target_id="i",
                          content="ACGT", meta={"k": "v"})
        unhashed = set(e) - set(led._HASHED_FIELDS) - {"hash"}
        assert not unhashed, f"written but not hashed: {sorted(unhashed)}"

    def test_meta_key_order_does_not_change_the_hash(self, ledger):
        a = {"seq": 1, "ts": "t", "actor": "human", "op": "o", "target": "",
             "target_id": "", "content_hash": None,
             "meta": {"x": 1, "y": 2}, "prev": led.GENESIS_PREV}
        b = dict(a, meta={"y": 2, "x": 1})
        assert led.entry_hash(a) == led.entry_hash(b)

    def test_non_ascii_hashes_as_text(self, ledger):
        e = ledger.append("test.a", target="plasmide-µ")
        assert ledger.verify_chain()["ok"] is True
        assert "\\u" not in led.canonical_bytes(e).decode("utf-8")

    def test_oversized_entry_is_refused(self, ledger):
        with pytest.raises(ValueError, match="cap"):
            ledger.append("test.big", meta={"blob": "x" * (64 * 1024)})

    def test_bad_actor_is_refused(self, ledger):
        with pytest.raises(ValueError, match="actor"):
            ledger.append("test.a", actor="root")


class TestItDoesNotClaimToProveTime:
    """The module's own discipline, pinned. Every scanner and model in this
    tree ships its measured limits with it; a provenance record that reads as
    more than it measured is worse than none.

    The deny-list below is the GUARD, not a topic: these are the words the
    outputs must never contain, so removing one from the list would permit the
    string rather than retire the idea."""

    _FORBIDDEN = ("proven", "proof", "certified", "notarized", "legally",
                  "court", "admissible", "guarantee")

    def test_verify_result_makes_no_legal_claim(self, ledger):
        ledger.append("test.a")
        blob = repr(ledger.verify_chain()).lower()
        for word in self._FORBIDDEN:
            assert word not in blob, f"verify_chain() says {word!r}"

    def test_module_docstring_states_the_limit(self):
        doc = (led.__doc__ or "").lower()
        assert "does not prove time" in doc

    def test_endpoint_response_states_the_limit(self, ledger):
        body = sc._h_ledger_verify(None, {})
        assert "not externally anchored" in body["records"]
        for word in self._FORBIDDEN:
            assert word not in repr(body).lower()


class TestAppendIsNotReachableFromAnAgent:

    def test_no_endpoint_appends_an_arbitrary_entry(self):
        """An actor that can author its own ledger entries can author its own
        alibi. Read and verify are exposed; append is not."""
        names = set(sc._state._AGENT_HANDLERS)
        assert "ledger-verify" in names and "ledger-tail" in names
        for bad in ("ledger-append", "ledger-write", "ledger-add",
                    "ledger-record"):
            assert bad not in names

    def test_ledger_endpoints_are_not_write_flagged(self):
        for name in ("ledger-verify", "ledger-tail"):
            _fn, is_write = sc._state._AGENT_HANDLERS[name]
            assert is_write is False, f"{name} must not be a write endpoint"

    def test_tail_caps_its_limit(self, ledger):
        for i in range(5):
            ledger.append(f"test.{i}")
        body = sc._h_ledger_tail(None, {"limit": 10 ** 9})
        assert body["n"] == 5
        assert body["head"] == ledger.head_hash()

    def test_tail_returns_newest_window_oldest_first(self, ledger):
        for i in range(5):
            ledger.append(f"test.{i}")
        body = sc._h_ledger_tail(None, {"limit": 2})
        assert [e["op"] for e in body["entries"]] == ["test.3", "test.4"]


class TestMasterDeleteIsAttestedThenWiped:

    def test_provenance_dir_is_registered_as_user_data(self):
        """If it were not, Master Delete would leave it behind and the
        documented clean slate would be a lie."""
        import splicecraft_backup as sc_backup
        assert "_PROVENANCE_DIR" in sc_backup._USER_DATA_DIR_ATTRS

    def test_master_delete_records_authorization_before_wiping(
            self, ledger, monkeypatch):
        """The wipe is irreversible and human-only; the authorization is
        attested first, and its head hash handed back."""
        import splicecraft_backup as sc_backup
        monkeypatch.setattr(sc, "_demo_is_web", lambda: False)
        # Neutralise the actual destruction — this test is about the record.
        monkeypatch.setattr(sc_backup, "_master_delete_file_targets",
                            lambda: [], raising=False)
        monkeypatch.setattr(sc_backup, "_master_delete_dir_targets",
                            lambda: [], raising=False)
        monkeypatch.setattr(sc_backup, "_log_files", lambda: [], raising=False)
        monkeypatch.setattr(sc_backup, "_residual_paths", lambda: [],
                            raising=False)
        # There must be a chain to attest: with none, the authorization is
        # deliberately skipped (see TestAttestationDoesNotManufactureWork).
        ledger.append("test.prior_work", actor="human", target="a plasmid")
        before = ledger.head_hash()
        # Spy on the append so the entry can be inspected even though the
        # wipe then destroys it — which is the whole point of the design.
        seen: list = []
        real_append = ledger.append

        def _spy(*a, **kw):
            e = real_append(*a, **kw)
            seen.append(e)
            return e
        monkeypatch.setattr(ledger, "append", _spy)

        summary = sc._perform_master_delete(
            _FakeApp(), sentinel=sc._MASTER_DELETE_SENTINEL)

        auth = [e for e in seen if e["op"] == "masterdelete.authorized"]
        assert auth, "the authorization was never attested"
        assert auth[-1]["actor"] == "human"
        assert auth[-1]["meta"]["chain_head_before_wipe"] == before
        # The head is handed back so a human can record the 64 characters
        # that commit to everything before the wipe.
        assert summary["master_delete_head"] == auth[-1]["hash"]
        assert len(summary["master_delete_head"]) == 64

    def test_the_ledger_itself_is_wiped_no_quiet_survivor(
            self, ledger, monkeypatch):
        """Master Delete promises a TRUE clean slate. A wipe that quietly
        keeps a file is worse than one that does not — people wipe for
        privacy. So the ledger goes too, and the head hash handed to the
        human is the only thing that outlives it."""
        monkeypatch.setattr(sc, "_demo_is_web", lambda: False)
        ledger.append("test.before", actor="human")
        assert ledger.ledger_path().exists()
        sc._perform_master_delete(
            _FakeApp(), sentinel=sc._MASTER_DELETE_SENTINEL)
        assert not ledger.ledger_path().exists(), (
            "the provenance ledger survived Master Delete — the documented "
            "clean slate must not have exceptions")

    def test_a_wrong_sentinel_records_nothing(self, ledger):
        with pytest.raises(RuntimeError):
            sc._perform_master_delete(_FakeApp(), sentinel=object())
        assert ledger.read_entries() == []


class _FakeApp:
    """Minimal stand-in: `_perform_master_delete` only needs attribute
    access to survive. Stubbing I/O, never the mechanism under test."""
    _unsaved = False

    def __getattr__(self, name):
        def _noop(*a, **kw):
            return None
        return _noop


class TestAttestationDoesNotManufactureWork:
    """Writing the authorization must not create the very directory it then
    deletes — that would make 'wipe an already-empty data dir' report a
    directory removed, which reads as 'there was still data here'."""

    def test_no_prior_chain_means_no_attestation_and_no_dir(
            self, ledger, monkeypatch):
        monkeypatch.setattr(sc, "_demo_is_web", lambda: False)
        assert not ledger.ledger_path().exists()
        summary = sc._perform_master_delete(
            _FakeApp(), sentinel=sc._MASTER_DELETE_SENTINEL)
        assert summary["master_delete_head"] == ""
        assert not ledger.ledger_path().parent.exists(), (
            "the attestation created a provenance dir with no chain to attest")


class TestHardening:
    """Edge cases found by auditing the first cut, each one a defect that
    reached the tree."""

    def test_append_after_a_torn_write_still_verifies(self, ledger):
        """THE important one. A crash mid-append leaves an incomplete line;
        the next append writes past it. Judging a malformed line fatal by
        itself made the ledger report 'broken chain' FOREVER after one
        unclean shutdown — a provenance tool accusing its user of forgery
        because the laptop lost power."""
        ledger.append("test.a")
        with open(ledger.ledger_path(), "a", encoding="utf-8") as fh:
            fh.write('{"seq": 2, "op": "test.torn", "pr')      # crash
        ledger.append("test.b")                                 # life goes on
        res = ledger.verify_chain()
        assert res["ok"] is True, res["reason"]
        assert res["n_entries"] == 2
        assert res["malformed_lines"] == [2]
        assert res["malformed_tail"] is False

    def test_a_garbled_real_entry_is_still_caught(self, ledger):
        """Tolerating malformed lines must NOT weaken the guarantee: an entry
        replaced by junk still breaks the next entry's `prev` linkage."""
        for n in "abc":
            ledger.append(f"test.{n}")
        lines = ledger._read_lines()
        lines[1] = "GARBAGE"
        with open(ledger.ledger_path(), "w", encoding="utf-8") as fh:
            fh.write("\n".join(lines) + "\n")
        res = ledger.verify_chain()
        assert res["ok"] is False
        assert "previous hash" in res["reason"]

    def test_head_is_found_without_reading_the_whole_file(self, ledger,
                                                          monkeypatch):
        """`append` used to read the entire ledger to find its last entry,
        making the file O(n²) to build — on the path that runs for every
        agent write."""
        for i in range(40):
            ledger.append(f"test.{i}")
        calls = {"n": 0}
        real = ledger.read_entries

        def _counted(*a, **kw):
            calls["n"] += 1
            return real(*a, **kw)
        monkeypatch.setattr(ledger, "read_entries", _counted)
        e = ledger.append("test.after")
        assert e["seq"] == 41
        assert calls["n"] == 0, "append fell back to a full-file scan"

    def test_head_falls_back_to_a_full_scan(self, ledger, monkeypatch):
        """If the tail window holds no well-formed line, the real head must
        still be found — starting a second chain from genesis would be the
        worst possible failure."""
        a = ledger.append("test.a")
        monkeypatch.setattr(ledger, "_tail_lines", lambda *a, **kw: [])
        assert ledger.head()["hash"] == a["hash"]
        b = ledger.append("test.b")
        assert b["prev"] == a["hash"] and b["seq"] == 2

    def test_concurrent_appends_do_not_fork_the_chain(self, ledger):
        """The agent server is a ThreadingMixIn: two writes landing together
        must not read the same head and both chain to it."""
        import threading
        errors: list = []

        def _worker(i):
            try:
                ledger.append(f"test.concurrent.{i}", actor="agent")
            except Exception as exc:            # noqa: BLE001 - reported below
                errors.append(exc)

        threads = [threading.Thread(target=_worker, args=(i,))
                   for i in range(12)]
        for t in threads:
            t.start()
        for t in threads:
            t.join()
        assert not errors, errors
        res = ledger.verify_chain()
        assert res["ok"] is True, res["reason"]
        assert res["n_entries"] == 12
        seqs = [e["seq"] for e in ledger.read_entries()]
        assert seqs == list(range(1, 13)), seqs

    def test_unserialisable_meta_is_refused_by_name(self, ledger):
        with pytest.raises(ValueError, match="JSON-serialisable"):
            ledger.append("test.a", meta={"path": object()})

    def test_meta_refusal_does_not_write_a_partial_entry(self, ledger):
        ledger.append("test.a")
        before = ledger.head_hash()
        with pytest.raises(ValueError):
            ledger.append("test.b", meta={"bad": object()})
        assert ledger.head_hash() == before
        assert ledger.verify_chain()["ok"] is True


def test_every_user_data_dir_is_sandboxed_by_the_fixture(tmp_path):
    """Drift guard. `_protect_user_data` redirects each user-data DIRECTORY
    away from the real data dir; a new entry in `_USER_DATA_DIR_ATTRS` that
    nobody adds there points at the user's own files during the whole suite.
    That is how `_PROVENANCE_DIR` shipped unsandboxed, and only an unrelated
    accident kept tests from writing to the real ledger."""
    import splicecraft_backup as sc_backup
    for attr in sc_backup._USER_DATA_DIR_ATTRS:
        value = getattr(sc._state, attr, None)
        assert value is not None, f"{attr} unset"
        assert str(tmp_path) in str(value), (
            f"{attr} is {value!r}, not redirected into the test tmp dir — add "
            f"it to `_protect_user_data` in tests/conftest.py")
