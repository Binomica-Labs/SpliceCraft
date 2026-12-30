"""
test_parity_endpoints — the UI→side-door parity endpoints added 2026-10-16.

A 2026-10-16 audit mapped all 338 `action_*` methods, 429 bindings and every
mutating button against the endpoint registry and found twelve capabilities
the GUI had and the agent API did not. These cover the nine that were built:

  set-origin / reverse-complement   whole-record reframes (Alt+Shift+O / +R)
  save-amplicon                     file a simulated PCR product
  import-primers                    the inverse `export-primers` advertised
  update-stored-primer              rename / order status / order-cart flag
  taxon-search                      organism name → NCBI taxid
  read-trace                        Sanger .ab1 bases + Phred
  protein collections (7)           an entire store with no HTTP reach
  codon_forbidden_enzymes           the setting the two surfaces disagreed on

The oracle for the reframes is the BASES, not the coordinates — the engines
move every coordinate at once, so only extracted sequence proves conservation.
"""
from __future__ import annotations

import inspect
import os


import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature

import splicecraft as sc
import splicecraft_agent as sca


def _call(_ep, _app=None, **payload):
    """Invoke a registered handler directly, as the dispatcher would.

    Params are underscore-prefixed so a payload key called `name` (several
    endpoints take one) cannot collide with the helper's own signature."""
    entry = sc._state._AGENT_HANDLERS.get(_ep)
    assert entry is not None, f"endpoint {_ep!r} is not registered"
    return entry[0](_app, payload)


def _status(res):
    return res[1] if isinstance(res, tuple) else 200


def _body(res):
    return res[0] if isinstance(res, tuple) else res


# ═══════════════════════════════════════════════════════════════════════════
# set-origin / reverse-complement
# ═══════════════════════════════════════════════════════════════════════════

class _ReframeApp:
    """Only the UI plumbing is stubbed — `_apply_snapshot`, the alignment
    invalidation and the seq-panel lookup. The transforms under test
    (`_rotate_seq_record` / `_reverse_complement_record`) are module-level
    functions and run for real, so a conserved feature here is the engine's
    doing, not the harness's."""

    class _SP:
        _cursor_pos = 0

    def __init__(self, record):
        self._current_record = record
        self._undo: list = []
        self._cleared = 0

    def call_from_thread(self, fn, *a, **kw):
        return fn(*a, **kw)

    def _push_undo(self):
        self._undo.append(self._current_record)

    def _pop_undo_silently(self):
        if self._undo:
            self._current_record = self._undo.pop()

    def _invalidate_alignments_for_reframe(self, rec):
        return self._cleared

    def _apply_snapshot(self, seq, cursor, record):
        self._current_record = record

    def query_one(self, _sel, _cls=None):
        return self._SP()


def _plasmid(total=300, circular=True):
    rng = __import__("random").Random(5)
    seq = "".join(rng.choice("ACGT") for _ in range(total))
    rec = SeqRecord(Seq(seq), id="P", name="P",
                    annotations={"molecule_type": "DNA",
                                 "topology": ("circular" if circular
                                              else "linear")})
    rec.features = [
        SeqFeature(FeatureLocation(40, 90, 1), type="CDS",
                   qualifiers={"label": ["plain"]}),
        SeqFeature(CompoundLocation([FeatureLocation(120, 150, 1),
                                     FeatureLocation(200, 230, 1)]),
                   type="CDS", qualifiers={"label": ["spliced"]}),
        SeqFeature(CompoundLocation([FeatureLocation(total - 20, total, 1),
                                     FeatureLocation(0, 10, 1)]),
                   type="misc_feature", qualifiers={"label": ["wrap"]}),
    ]
    return rec


def _bases(rec):
    """{label: extracted bases} via Biopython — the outside oracle."""
    return {(f.qualifiers.get("label") or ["?"])[0]:
            str(f.extract(rec.seq)).upper()
            for f in rec.features if f.type != "source"}


@pytest.mark.parametrize("bp", [1, 45, 125, 205, 299])
def test_set_origin_conserves_every_feature(bp):
    rec = _plasmid()
    before = _bases(rec)
    app = _ReframeApp(rec)
    res = _call("set-origin", app, bp=bp)
    assert _status(res) == 200, res
    assert _body(res)["rotated"] is True
    after = _bases(app._current_record)
    assert after == before, f"rotation at {bp} changed feature bases"


def test_set_origin_by_feature_name():
    rec = _plasmid()
    before = _bases(rec)
    app = _ReframeApp(rec)
    res = _call("set-origin", app, feature="spliced")
    assert _status(res) == 200, res
    assert _body(res)["offset"] == 120
    assert _bases(app._current_record) == before


def test_set_origin_by_feature_idx():
    app = _ReframeApp(_plasmid())
    res = _call("set-origin", app, feature_idx=0)
    assert _status(res) == 200, res
    assert _body(res)["offset"] == 40


def test_set_origin_refuses_a_linear_record():
    """Rotating a linear molecule fabricates a junction between two ends that
    are not joined — the GUI refuses it and so must the side door."""
    app = _ReframeApp(_plasmid(circular=False))
    res = _call("set-origin", app, bp=5)
    assert _status(res) == 422
    assert "circular" in _body(res)["error"].lower()


@pytest.mark.parametrize("kw,code", [
    ({}, 400),                                  # neither
    ({"bp": 5, "feature": "plain"}, 400),       # both
    ({"bp": 99999}, 400),                       # out of range
    ({"bp": -1}, 400),
    ({"feature": "nope"}, 404),                 # unknown
    ({"feature_idx": 99}, 400),                 # out of range
])
def test_set_origin_refusals(kw, code):
    app = _ReframeApp(_plasmid())
    assert _status(_call("set-origin", app, **kw)) == code


def test_set_origin_at_the_existing_origin_is_a_no_op():
    app = _ReframeApp(_plasmid())
    res = _call("set-origin", app, bp=0)
    assert _status(res) == 200
    assert _body(res)["rotated"] is False


def test_set_origin_ambiguous_feature_name_is_409():
    rec = _plasmid()
    rec.features.append(SeqFeature(FeatureLocation(250, 260, 1), type="CDS",
                                    qualifiers={"label": ["plain"]}))
    app = _ReframeApp(rec)
    res = _call("set-origin", app, feature="plain")
    assert _status(res) == 409
    assert "feature_idx" in _body(res)["error"]


def _rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


@pytest.mark.parametrize("circular", [True, False])
def test_reverse_complement_conserves_every_feature(circular):
    """`extract()` strand-corrects, so after flipping the whole molecule each
    feature must still extract the SAME bases."""
    rec = _plasmid(circular=circular) if circular else _plasmid(
        circular=False)
    if not circular:
        # a linear record can't carry the origin-wrapping fixture feature
        rec.features = [f for f in rec.features
                        if (f.qualifiers.get("label") or [""])[0] != "wrap"]
    before = _bases(rec)
    app = _ReframeApp(rec)
    res = _call("reverse-complement", app)
    assert _status(res) == 200, res
    assert _bases(app._current_record) == before


def test_reverse_complement_works_on_a_linear_record():
    """Unlike set-origin: flipping is meaningful for both topologies."""
    app = _ReframeApp(_plasmid(circular=False))
    assert _status(_call("reverse-complement", app)) == 200


def test_reframes_refuse_with_nothing_loaded():
    for name in ("set-origin", "reverse-complement"):
        assert _status(_call(name, _ReframeApp(None), bp=1)) == 422


# ═══════════════════════════════════════════════════════════════════════════
# taxon-search / read-trace — validation + the egress gate
# ═══════════════════════════════════════════════════════════════════════════

def test_taxon_search_is_egress_gated(monkeypatch):
    """Gated like every other `*-search`: a query string an autonomous agent
    composed is exactly what the gate holds."""
    monkeypatch.setattr(sca, "_online_lookups_armed", lambda: False)
    res = _call("taxon-search", None, query="Saccharomyces cerevisiae")
    assert _status(res) == 403


def test_taxon_search_refuses_a_bare_taxid(monkeypatch):
    monkeypatch.setattr(sca, "_online_lookups_armed", lambda: True)
    res = _call("taxon-search", None, query="4102")
    assert _status(res) == 400
    assert "already a taxid" in _body(res)["error"]


def test_taxon_search_shape(monkeypatch):
    monkeypatch.setattr(sca, "_online_lookups_armed", lambda: True)
    monkeypatch.setattr(
        sca, "_ncbi_taxid_search",
        lambda q, retmax=200: ([{"taxid": "4932",
                                 "name": "Saccharomyces cerevisiae"}],
                               1, "saccharomyces cerevisiae[All Names]"))
    res = _call("taxon-search", None, query="saccharomyces cerevisiae")
    assert _status(res) == 200
    b = _body(res)
    assert b["hits"][0]["taxid"] == "4932"
    assert b["total_matches"] == 1
    assert b["term_used"]


@pytest.mark.parametrize("kw,code", [
    ({}, 400),
    ({"path": "/tmp/x.fastq"}, 400),       # wrong extension
])
def test_read_trace_validation(kw, code):
    assert _status(_call("read-trace", None, **kw)) == code


def test_read_trace_missing_file_is_404(tmp_path):
    res = _call("read-trace", None, path=str(tmp_path / "nope.ab1"))
    assert _status(res) == 404


# ═══════════════════════════════════════════════════════════════════════════
# Protein collections — the whole store
# ═══════════════════════════════════════════════════════════════════════════

PROT = "MAEAKGFERLDLKAWQ"


def test_protein_collection_round_trip():
    assert _status(_call("create-protein-collection", None, name="Panel")) == 200
    res = _call("save-protein", None, collection="Panel", name="ProtX",
                sequence=PROT, description="test")
    assert _status(res) == 200, res
    assert _body(res)["overwrote"] is False

    got = _call("get-protein-collection", None, name="Panel")
    assert _status(got) == 200
    prots = _body(got)["proteins"]
    assert len(prots) == 1
    assert prots[0]["sequence"] == PROT
    assert prots[0]["length"] == len(PROT)

    lst = _body(_call("list-protein-collections", None))
    assert any(c["name"] == "Panel" and c["n_proteins"] == 1
               for c in lst["collections"])


def test_save_protein_upserts_by_name():
    _call("create-protein-collection", None, name="P2")
    _call("save-protein", None, collection="P2", name="x", sequence=PROT)
    res = _call("save-protein", None, collection="P2", name="x",
                sequence=PROT + "GG")
    assert _body(res)["overwrote"] is True
    prots = _body(_call("get-protein-collection", None, name="P2"))["proteins"]
    assert len(prots) == 1, "upsert must not duplicate"
    assert prots[0]["sequence"] == PROT + "GG"


def test_save_protein_creates_the_collection():
    res = _call("save-protein", None, collection="Fresh", name="p",
                sequence=PROT)
    assert _status(res) == 200
    assert _status(_call("get-protein-collection", None, name="Fresh")) == 200


def test_save_protein_refuses_non_canonical_residues():
    res = _call("save-protein", None, collection="P3", name="oops",
                sequence="MAEJJJOUZZ@@")
    assert _status(res) == 400, res


def test_save_protein_warns_but_accepts_pure_acgt():
    """A/C/G/T are all canonical residues (Ala/Cys/Gly/Thr), so a DNA string
    is indistinguishable from a real peptide of those four — refusing it
    would reject legitimate proteins. It is accepted and FLAGGED instead."""
    res = _call("save-protein", None, collection="P4", name="dna?",
                sequence="ACGTACGTACGTACGTACGT")
    assert _status(res) == 200, res
    assert _body(res)["warnings"], "a pure-ACGT 'protein' must be flagged"
    assert "amino acids" in _body(res)["warnings"][0]


def test_save_protein_does_not_warn_on_a_real_protein():
    res = _call("save-protein", None, collection="P5", name="real",
                sequence=PROT)
    assert "warnings" not in _body(res)


def test_delete_protein_collection_needs_confirm():
    _call("create-protein-collection", None, name="Doomed")
    _call("save-protein", None, collection="Doomed", name="a", sequence=PROT)
    res = _call("delete-protein-collection", None, name="Doomed")
    assert _status(res) == 400
    assert "confirm" in _body(res)["error"]
    # still there
    assert _status(_call("get-protein-collection", None, name="Doomed")) == 200
    ok = _call("delete-protein-collection", None, name="Doomed", confirm=True)
    assert _status(ok) == 200
    assert _status(_call("get-protein-collection", None, name="Doomed")) == 404


def test_protein_collection_rename_and_clash():
    _call("create-protein-collection", None, name="A")
    _call("create-protein-collection", None, name="B")
    assert _status(_call("rename-protein-collection", None,
                         name="A", new_name="C")) == 200
    assert _status(_call("rename-protein-collection", None,
                         name="C", new_name="B")) == 409
    assert _status(_call("rename-protein-collection", None,
                         name="ghost", new_name="D")) == 404


def test_delete_protein_distinguishes_the_two_404s():
    _call("create-protein-collection", None, name="K")
    _call("save-protein", None, collection="K", name="keep", sequence=PROT)
    miss_coll = _call("delete-protein", None, collection="ghost", name="keep")
    assert _status(miss_coll) == 404
    assert "collection" in _body(miss_coll)["error"]
    miss_prot = _call("delete-protein", None, collection="K", name="ghost")
    assert _status(miss_prot) == 404
    assert _status(_call("delete-protein", None,
                         collection="K", name="keep")) == 200


def test_missing_protein_collection_is_404_not_empty():
    """An empty list would read as "it exists and is empty"."""
    assert _status(_call("get-protein-collection", None, name="nope")) == 404


# ═══════════════════════════════════════════════════════════════════════════
# codon_forbidden_enzymes — the setting the two surfaces disagreed on
# ═══════════════════════════════════════════════════════════════════════════

def test_codon_forbidden_enzymes_is_settable():
    res = _call("set-setting", None, key="codon_forbidden_enzymes",
                value=["BsaI", "BsmBI"])
    assert _status(res) == 200, res
    got = _body(_call("get-settings", None))["settings"]
    assert "codon_forbidden_enzymes" in got
    assert got["codon_forbidden_enzymes"]["value"] == ["BsaI", "BsmBI"]


def test_codon_forbidden_enzymes_refuses_an_unknown_name():
    """REFUSED, not dropped: a forbidden site silently not scrubbed ends up in
    DNA the user orders. The opposite choice from the display-filter CSV."""
    res = _call("set-setting", None, key="codon_forbidden_enzymes",
                value=["BsaI", "NotAnEnzyme"])
    assert _status(res) == 400
    assert "NotAnEnzyme" in _body(res)["error"]


def test_codon_forbidden_enzymes_accepts_csv_and_dedupes():
    res = _call("set-setting", None, key="codon_forbidden_enzymes",
                value="BsaI, BsaI , BsmBI")
    assert _status(res) == 200, res
    assert _body(_call("get-settings", None))["settings"][
        "codon_forbidden_enzymes"]["value"] == ["BsaI", "BsmBI"]


# ═══════════════════════════════════════════════════════════════════════════
# tools --filter — budgeted discovery
# ═══════════════════════════════════════════════════════════════════════════

def test_tools_unfiltered_keeps_its_bare_shape():
    """Unfiltered `/tools` is served ahead of the dispatcher's envelope and
    has always been exactly `{endpoints: [...]}`. The filter's extra keys must
    NOT leak onto it — a client may rely on that shape."""
    b = _body(_call("tools", None))
    assert set(b) == {"endpoints"}
    assert len(b["endpoints"]) == len(sc._state._AGENT_HANDLERS)


def test_tools_filter_ranks_and_reports_an_honest_total():
    b = _body(_call("tools", None, filter="primer"))
    assert 0 < b["count"] <= 25
    assert b["total_matches"] >= b["count"]
    if b["total_matches"] > b["count"]:
        assert b["capped"] is True, "a capped page must say so"
    # a name hit outranks a doc-only hit
    assert any("primer" in e["name"] for e in b["endpoints"][:3])


def test_tools_filter_brief_drops_the_doc_corpus():
    b = _body(_call("tools", None, filter="primer", brief=True))
    assert b["endpoints"]
    assert all("doc_full" not in e for e in b["endpoints"])


def test_tools_filter_no_match_is_zero_not_everything():
    b = _body(_call("tools", None, filter="zzzznotathing"))
    assert b["count"] == 0 and b["total_matches"] == 0


def test_tools_filter_finds_the_new_endpoints():
    """The point of the filter: searching a VERB finds the capability."""
    for term, want in (("origin", "set-origin"),
                       ("taxid", "taxon-search"),
                       ("trace", "read-trace"),
                       ("amplicon", "save-amplicon")):
        names = [e["name"] for e in
                 _body(_call("tools", None, filter=term, brief=True))[
                     "endpoints"]]
        assert want in names, f"filter {term!r} did not surface {want}"


# ═══════════════════════════════════════════════════════════════════════════
# import-primers / update-stored-primer
# ═══════════════════════════════════════════════════════════════════════════

_P1 = "ACGTACGTACGTACGTACGT"
_P2 = "TTGACCGGATCCAATTCCGG"


def _csv(tmp_path, rows) -> str:
    p = tmp_path / "primers.csv"
    p.write_text("Name,Sequence\n" + "".join(f"{n},{s}\n" for n, s in rows))
    return str(p)


def test_import_primers_round_trip(tmp_path):
    path = _csv(tmp_path, [("fwd", _P1), ("rev", _P2)])
    res = _call("import-primers", None, path=path)
    assert _status(res) == 200, res
    assert _body(res)["imported"] == 2
    names = {p["name"] for p in _body(_call("list-primers", None))["primers"]}
    assert {"fwd", "rev"} <= names


def test_import_primers_reports_skipped_rows(tmp_path):
    path = _csv(tmp_path, [("good", _P1), ("bad", "NOTDNA!!"), ("empty", "")])
    res = _call("import-primers", None, path=path)
    assert _status(res) == 200, res
    assert _body(res)["imported"] == 1
    assert _body(res)["skipped"], "an invalid row must be REPORTED, not silent"


def test_import_primers_duplicate_modes(tmp_path):
    path = _csv(tmp_path, [("fwd", _P1)])
    assert _body(_call("import-primers", None, path=path))["imported"] == 1
    again = _body(_call("import-primers", None, path=path))
    assert again["imported"] == 0 and again["duplicates"] == 1
    path2 = _csv(tmp_path, [("renamed", _P1)])
    rep = _body(_call("import-primers", None, path=path2,
                      on_duplicate="replace"))
    assert rep["imported"] == 1
    names = {p["name"] for p in _body(_call("list-primers", None))["primers"]}
    assert "renamed" in names and "fwd" not in names


@pytest.mark.parametrize("kw,code", [
    ({}, 400),
    ({"path": "/tmp/x.txt"}, 400),
    ({"path": "/tmp/definitely-not-here-12345.csv"}, 404),
])
def test_import_primers_validation(kw, code):
    assert _status(_call("import-primers", None, **kw)) == code


def test_import_primers_unknown_collection_is_404(tmp_path):
    path = _csv(tmp_path, [("fwd", _P1)])
    res = _call("import-primers", None, path=path, collection="ghost")
    assert _status(res) == 404


def _seed_primer():
    r = _call("create-primer", None, name="seed", sequence=_P1)
    assert _status(r) == 200, r


def test_update_stored_primer_sets_status_and_name():
    _seed_primer()
    res = _call("update-stored-primer", None, sequence=_P1,
                new_name="renamed", status="Ordered")
    assert _status(res) == 200, res
    assert set(_body(res)["changed"]) == {"name", "status"}
    p = next(p for p in _body(_call("list-primers", None))["primers"]
             if p["sequence"] == _P1)
    assert p["name"] == "renamed" and p["status"] == "Ordered"


def test_update_stored_primer_rejects_a_bad_status():
    _seed_primer()
    assert _status(_call("update-stored-primer", None,
                         sequence=_P1, status="Shipped")) == 400


def test_update_stored_primer_noop_reports_empty_changed():
    """A no-op must be visible as `changed: []`, not read as a successful
    edit."""
    _seed_primer()
    res = _call("update-stored-primer", None, sequence=_P1, new_name="seed")
    assert _status(res) == 200
    assert _body(res)["changed"] == []


def test_update_stored_primer_404_and_identity():
    assert _status(_call("update-stored-primer", None,
                         sequence="GGGGGGGGGGGGGGGGGGGG",
                         status="Ordered")) == 404
    assert _status(_call("update-stored-primer", None,
                         status="Ordered")) == 400     # no identifier


def test_cart_flag_and_cart_export(tmp_path):
    _seed_primer()
    res = _call("update-stored-primer", None, sequence=_P1, in_cart=True)
    assert _status(res) == 200, res
    assert "in_cart" in _body(res)["changed"]
    out = tmp_path / "cart.csv"
    exp = _call("export-primers", None, path=str(out), cart=True,
                clear_cart_after=True)
    assert _status(exp) == 200, exp
    assert out.exists()
    assert _body(exp)["cart_cleared"] >= 1
    # cart is now empty, so a second cart export has nothing to write
    out2 = tmp_path / "cart2.csv"
    assert _status(_call("export-primers", None, path=str(out2),
                         cart=True)) == 404


def test_cart_export_with_an_empty_cart_is_404(tmp_path):
    _seed_primer()
    res = _call("export-primers", None, path=str(tmp_path / "c.csv"),
                cart=True)
    assert _status(res) == 404
    assert "cart is empty" in _body(res)["error"]


# ═══════════════════════════════════════════════════════════════════════════
# Stored alignments — the writer, and the asymmetry it closes
# ═══════════════════════════════════════════════════════════════════════════

_PLASMID = ("ATGGCTGAAGCTAAGGGTTTCGAACGTCTGGATCTGAAAGCTTGG"
            "ACGTACGTACGTACGTAAGGCCTTAACCGGTTAAGGCCTTAACCG"
            "GTTAAGGCCTTAACCGGTTAACCGGTTAAGGCCTTGACCGGATCC")


def _seed_entry(name="Target", coll=None):
    """One real library entry, present in BOTH places the alignment
    endpoints read: the active-collection library mirror (which
    `_iter_library_readonly` walks to resolve the target) and
    `collections.json` (which the persistence helper walks to find the
    collection that holds it). Seeded directly rather than through
    `create-collection`, which is app-coupled."""
    rec = SeqRecord(Seq(_PLASMID), id=name[:8], name=name[:8],
                    annotations={"molecule_type": "DNA",
                                 "topology": "circular"})
    entry = {"id": name, "name": name,
             "gb_text": sc._record_to_gb_text(rec)}
    coll = coll or (sc._get_active_collection_name() or "Default")
    colls = [c for c in sc._load_collections() if isinstance(c, dict)]
    tgt = next((c for c in colls if str(c.get("name") or "") == coll), None)
    if tgt is None:
        tgt = {"name": coll, "plasmids": []}
        colls.append(tgt)
    plasmids = [p for p in (tgt.get("plasmids") or []) if isinstance(p, dict)]
    plasmids = [p for p in plasmids if str(p.get("id") or "") != entry["id"]]
    plasmids.append(dict(entry))
    tgt["plasmids"] = plasmids
    sc._save_collections(colls)
    sc._save_library(plasmids)
    return entry


def test_store_alignment_persists_and_read_consensus_can_use_it():
    """THE point of the writer: `read-consensus` reads stored alignments, and
    nothing but the GUI could write them — so an agent could never set up
    that endpoint's own input. One call must now close that loop."""
    _seed_entry()
    before = _body(_call("read-consensus", None, name="Target"))
    assert before.get("n_reads", 0) == 0, "fixture should start with no reads"

    read = _PLASMID[10:70]                      # a clean 60 bp "read"
    res = _call("store-alignment", None, name="Target", read_seq=read,
                read_name="sanger-1")
    assert _status(res) == 200, res
    # A PERFECT short read scores low on raw identity by construction — the
    # plasmid it doesn't reach counts as gaps. `covered_identity_pct` is the
    # number to judge on ([INV-207]).
    b = _body(res)
    assert b["covered_identity_pct"] == 100.0, b
    assert b["identity_pct"] < 100.0, "raw identity should include the gaps"
    assert 0 < b["covered_pct"] <= 100

    lst = _body(_call("list-alignments", None, name="Target"))
    assert lst["count"] == 1
    assert lst["alignments"][0]["read_name"] == "sanger-1"

    after = _body(_call("read-consensus", None, name="Target"))
    assert after["n_reads"] == 1, "read-consensus still can't see it"


def test_store_alignment_is_idempotent():
    """Re-storing a byte-identical alignment updates the row instead of
    appending a duplicate (`_merge_stored_alignments` semantics)."""
    _seed_entry(name="Idem")
    read = _PLASMID[5:65]
    for _ in range(3):
        assert _status(_call("store-alignment", None, name="Idem",
                             read_seq=read, read_name="r")) == 200
    assert _body(_call("list-alignments", None, name="Idem"))["count"] == 1


def test_store_alignment_computes_it_rather_than_trusting_the_caller():
    """There is deliberately no way to hand in gapped strings or
    coordinates — a caller-built alignment is a caller-built VERDICT, and
    `read-consensus` reads it as ground truth."""
    import inspect
    src = inspect.getsource(sc._h_store_alignment)
    assert "_pairwise_align(" in src, "the engine must do the alignment"
    for forbidden in ('payload.get("aligned_q")', 'payload.get("aligned_t")',
                      'payload.get("result")', 'payload.get("segments")'):
        assert forbidden not in src, f"store-alignment must not accept {forbidden}"


@pytest.mark.parametrize("kw,code", [
    ({}, 400),                                       # no target
    ({"name": "ghost", "read_seq": "ACGTACGTAC"}, 404),
])
def test_store_alignment_refusals(kw, code):
    _seed_entry()
    assert _status(_call("store-alignment", None, **kw)) == code


def test_store_alignment_refuses_an_empty_read():
    _seed_entry()
    assert _status(_call("store-alignment", None, name="Target",
                         read_seq="")) == 400


def test_store_alignment_caps_an_oversized_read():
    _seed_entry()
    res = _call("store-alignment", None, name="Target",
                read_seq="ACGT" * 100_000)          # 400 kb
    assert _status(res) == 413


def test_update_alignment_toggles_visibility():
    _seed_entry(name="Vis")
    _call("store-alignment", None, name="Vis", read_seq=_PLASMID[:60],
          read_name="r")
    sid = _body(_call("list-alignments", None,
                      name="Vis"))["alignments"][0]["stored_id"]
    res = _call("update-alignment", None, name="Vis", stored_id=sid,
                visible=False)
    assert _status(res) == 200, res
    assert "visible" in _body(res)["changed"]
    lst = _body(_call("list-alignments", None, name="Vis"))
    assert lst["alignments"][0]["visible"] is False
    assert lst["count"] == 1, "a hidden alignment is still ON DISK and listed"
    assert lst["n_visible"] == 0
    # a no-op repeat reports no change rather than claiming an edit
    again = _call("update-alignment", None, name="Vis", stored_id=sid,
                  visible=False)
    assert _body(again)["changed"] == []


def test_update_alignment_404_on_unknown_stored_id():
    _seed_entry(name="U404")
    _call("store-alignment", None, name="U404", read_seq=_PLASMID[:60])
    res = _call("update-alignment", None, name="U404",
                stored_id="nope", visible=False)
    assert _status(res) == 404
    assert _body(res)["stored_ids"], "the error should name the real ids"


def test_delete_alignment_by_id_and_all():
    _seed_entry(name="Del")
    for i in range(3):
        _call("store-alignment", None, name="Del",
              read_seq=_PLASMID[i:60 + i], read_name=f"r{i}")
    lst = _body(_call("list-alignments", None, name="Del"))
    assert lst["count"] == 3
    sid = lst["alignments"][0]["stored_id"]
    one = _call("delete-alignment", None, name="Del", stored_id=sid)
    assert _status(one) == 200 and _body(one)["deleted"] == 1
    assert _body(_call("list-alignments", None, name="Del"))["count"] == 2
    allr = _call("delete-alignment", None, name="Del", all=True)
    assert _status(allr) == 200 and _body(allr)["deleted"] == 2
    assert _body(_call("list-alignments", None, name="Del"))["count"] == 0


def test_delete_alignment_requires_an_explicit_selector():
    """`all` is spelled out rather than reachable by omitting stored_id —
    dropping every alignment resets a verification."""
    _seed_entry(name="Sel")
    _call("store-alignment", None, name="Sel", read_seq=_PLASMID[:60])
    assert _status(_call("delete-alignment", None, name="Sel")) == 400
    assert _status(_call("delete-alignment", None, name="Sel",
                         stored_id="x", all=True)) == 400


# ═══════════════════════════════════════════════════════════════════════════
# restore-deleted-plasmid — the agent can now consume the undo it creates
# ═══════════════════════════════════════════════════════════════════════════

@pytest.fixture
def undo_rig(monkeypatch):
    """A real `PlasmidApp` + real `LibraryPanel` with ONLY the UI hooks
    stubbed, so `_push_library_undo` (depth cap, drop-incomplete-batches) and
    `action_undo_delete` (slot restore, collection guard, batch all-or-
    nothing) all run for real. Stubbing either would hide the exact
    behaviour these tests exist to check."""
    lib = [{"id": f"P{i}", "name": f"Plasmid {i}", "gb_text": ""}
           for i in range(4)]
    coll = sc._get_active_collection_name() or "Default"
    sc._save_collections([{"name": coll, "plasmids": [dict(e) for e in lib]}])
    # A fresh sandbox has no ACTIVE collection, and the restore's collection
    # guard (the UI's own, `want and want != active`) then refuses every
    # restore. Set it so the rig matches a real session.
    sc._set_active_collection_name(coll)
    sc._save_library([dict(e) for e in lib])

    panel = sc.LibraryPanel.__new__(sc.LibraryPanel)
    panel._marked_ids, panel._mark_kind = set(), {}
    panel._view_mode = "plasmids"
    box = {"notes": [], "saved": None}

    app = sc.PlasmidApp.__new__(sc.PlasmidApp)
    app._current_record = None
    app.notify = lambda m, severity="information", **k: box["notes"].append(m)
    app.call_from_thread = lambda fn, *a, **k: fn(*a, **k)
    app.query_one = lambda *a, **k: panel
    monkeypatch.setattr(type(panel), "app", property(lambda self: app))
    monkeypatch.setattr(type(panel), "_repopulate_plasmids", lambda self: None)
    monkeypatch.setattr(type(panel), "set_active", lambda self, x: None)
    monkeypatch.setattr(
        type(panel), "_delete_save_to_disk",
        lambda self, entries, bin_, op="": sc._save_library(entries))
    return app, panel, [e["id"] for e in lib], box, coll


def _delete_one(app, idx, ids, coll):
    """Record one deletion the way the delete paths do, then remove it."""
    lib = sc._load_library()
    entry = next(e for e in lib if e["id"] == ids[idx])
    app._push_library_undo({"name": entry["name"], "entry": dict(entry),
                            "index": idx, "collection": coll})
    sc._save_library([e for e in lib if e["id"] != ids[idx]])


def test_restore_deleted_plasmid_puts_it_back_in_its_slot(undo_rig):
    app, panel, ids, box, coll = undo_rig
    _delete_one(app, 1, ids, coll)
    assert [e["id"] for e in sc._load_library()] == [ids[0], ids[2], ids[3]]
    res = _call("restore-deleted-plasmid", app)
    assert _status(res) == 200, res
    assert _body(res)["count"] == 1
    assert _body(res)["restored"] == ["Plasmid 1"]
    # Back in the SLOT it came from, not appended at the end.
    assert [e["id"] for e in sc._load_library()] == ids


def test_restore_with_an_empty_stack_is_404(undo_rig):
    app, panel, ids, box, coll = undo_rig
    res = _call("restore-deleted-plasmid", app)
    assert _status(res) == 404
    assert _body(res)["restored"] == []


def test_restore_refuses_when_the_collection_changed(undo_rig):
    """The library file IS the active collection's contents, so restoring
    into a different one would file the plasmid somewhere it never lived.
    The records must SURVIVE the refusal."""
    app, panel, ids, box, coll = undo_rig
    _delete_one(app, 0, ids, coll)
    stack = app._library_undo_stack()
    stack[-1]["collection"] = "SomeOtherCollection"
    res = _call("restore-deleted-plasmid", app)
    assert _status(res) == 409
    assert _body(res)["deleted_from"] == "SomeOtherCollection"
    assert len(app._library_undo_stack()) == 1, \
        "a refused restore must leave the record recoverable"


def test_restore_brings_a_whole_bulk_batch_back_in_one_call(undo_rig):
    """Restoring 2 of 3 and reporting success is the partial-recovery-reads-
    as-complete failure the batch design exists to prevent."""
    app, panel, ids, box, coll = undo_rig
    lib = sc._load_library()
    # Records are pushed highest-index-first, all sharing one batch id.
    for idx in (2, 1, 0):
        entry = next(e for e in lib if e["id"] == ids[idx])
        app._push_library_undo({"name": entry["name"], "entry": dict(entry),
                                "index": idx, "collection": coll,
                                "batch": "bulk-1"})
    sc._save_library([e for e in lib if e["id"] not in set(ids[:3])])
    assert [e["id"] for e in sc._load_library()] == [ids[3]]
    res = _call("restore-deleted-plasmid", app)
    assert _status(res) == 200, res
    assert _body(res)["count"] == 3, "one call must restore the WHOLE batch"
    assert [e["id"] for e in sc._load_library()] == ids
    assert app._library_undo_stack() == []


def test_master_delete_has_no_endpoint():
    """Authorised 2026-10-16: agents may delete and undo. The WIPE stays
    human-only — a deliberately unreachable capability, not an oversight."""
    names = set(sc._state._AGENT_HANDLERS)
    for forbidden in ("master-delete", "wipe", "wipe-all",
                      "delete-everything", "master-wipe"):
        assert forbidden not in names
    assert not [n for n in names if "master" in n and "delete" in n]


# ═══════════════════════════════════════════════════════════════════════════
# store-alignment hardening: what counts as a read at all
# ═══════════════════════════════════════════════════════════════════════════

@pytest.mark.parametrize("n_bp", [1, 5, 19])
def test_a_read_too_short_to_be_evidence_is_refused(n_bp):
    """`read-consensus` counts every stored row as a read, so a 1 bp "read"
    would raise depth at some base and could flip a verdict while supporting
    nothing. It used to be stored at 0% identity."""
    _seed_entry(name="Short")
    res = _call("store-alignment", None, name="Short",
                read_seq=_PLASMID[:n_bp])
    assert _status(res) == 400
    assert "cannot support or contradict" in _body(res)["error"]


def test_a_mostly_no_call_read_is_refused():
    """An ambiguity-dominated read aligns at ~0% and would be filed as a
    FAILED VERIFICATION rather than a bad read — the no-call-as-evidence
    shape [INV-200] removed from the heterogeneity caller."""
    _seed_entry(name="Ns")
    res = _call("store-alignment", None, name="Ns", read_seq="N" * 60)
    assert _status(res) == 400
    assert "no-calls" in _body(res)["error"]


def test_a_read_longer_than_its_template_is_flagged():
    """`covered_pct` saturates at 100, so without a warning a 3x concatemer
    reads as "perfect and fully covered"."""
    _seed_entry(name="Cat")
    res = _call("store-alignment", None, name="Cat",
                read_seq=_PLASMID * 3)
    assert _status(res) == 200, res
    b = _body(res)
    assert b["warnings"], "a read longer than the plasmid must say so"
    assert "concatemer" in b["warnings"][0]


def test_a_normal_read_carries_no_warnings():
    """The guards must not fire on ordinary input, or they become noise."""
    _seed_entry(name="Fine")
    b = _body(_call("store-alignment", None, name="Fine",
                    read_seq=_PLASMID[10:80]))
    assert b["warnings"] == []
    assert b["covered_identity_pct"] == 100.0


# ── Backlog round 2 ([INV-254]) ──────────────────────────────────────────────
class TestCite:
    """`splicecraft --citation` was a CLI flag with no endpoint beside it, and
    the live `tools` filter returned 0 matches for "citation" — so an agent
    writing up a method section had no way to ask."""

    @staticmethod
    def _cite():
        return sc._state._AGENT_HANDLERS["cite"][0](None, {})

    def test_reports_the_running_version(self):
        out = self._cite()
        assert out["ok"] is True
        assert out["version"] == sc.__version__, (
            "cite must name the version that is RUNNING — a stale version in "
            "a citation is a wrong citation")
        assert out["released"] == sc._RELEASE_DATE

    def test_carries_both_ready_to_paste_forms(self):
        out = self._cite()
        assert "SpliceCraft" in out["apa"] and sc.__version__ in out["apa"]
        assert out["bibtex"].lstrip().startswith("@")
        assert sc.__version__ in out["bibtex"]

    def test_the_doi_is_the_concept_doi(self):
        import splicecraft_util as util
        out = self._cite()
        assert out["doi"] == util._ZENODO_CONCEPT_DOI
        assert out["doi_url"].endswith(util._ZENODO_CONCEPT_DOI)

    def test_text_is_the_same_block_the_cli_prints(self):
        import splicecraft_util as util
        assert self._cite()["text"] == util._citation_text(
            sc.__version__, sc._RELEASE_DATE)

    def test_the_release_date_reached_the_sibling(self):
        """`_sc_released` is published by the hub beside `_sc_version`. If that
        assignment is dropped the endpoint still answers — with an empty
        `released` and a citation missing its year — so pin both."""
        assert sc._state._sc_released == sc._RELEASE_DATE
        year = sc._RELEASE_DATE.split("-")[0]
        assert year in self._cite()["apa"], "the APA reference lost its year"

    def test_is_a_read(self):
        assert sc._state._AGENT_HANDLERS["cite"][1] is False


class TestEvalRnaStructure:
    """The third of the fold trio. `fold-rna` finds the MFE structure,
    `cofold-rna` folds two strands; neither scores a structure you already
    have."""

    @staticmethod
    def _eval(payload):
        return sc._state._AGENT_HANDLERS["eval-rna-structure"][0](None, payload)

    def test_scores_the_structure_fold_rna_returned(self):
        """Round-trip against the real folder: evaluating fold-rna's own
        answer must reproduce fold-rna's own energy."""
        seq = "GGGAAACCCAAAGGGAAACCC"
        folded = sc._state._AGENT_HANDLERS["fold-rna"][0](None, {"sequence": seq})
        out = self._eval({"sequence": seq, "structure": folded["structure"]})
        assert out["ok"] is True
        assert out["dg"] == folded["dg"], (
            "the same structure on the same sequence must score the same "
            "through both doors, or the two are not comparable")
        assert out["length"] == len(seq)

    def test_an_unfolded_structure_scores_no_better_than_the_mfe(self):
        seq = "GGGAAACCCAAAGGGAAACCC"
        mfe = sc._state._AGENT_HANDLERS["fold-rna"][0](None, {"sequence": seq})
        flat = self._eval({"sequence": seq, "structure": "." * len(seq)})
        assert flat["dg"] >= mfe["dg"], (
            "the open chain cannot be more stable than the MFE structure")

    def test_accepts_the_aliases(self):
        a = self._eval({"sequence": "GGGAAACCC", "structure": "(((...)))"})
        b = self._eval({"seq": "GGGAAACCC", "dot_bracket": "(((...)))"})
        assert a["dg"] == b["dg"]

    def test_dna_t_is_read_as_u(self):
        a = self._eval({"sequence": "GGGAAACCC", "structure": "(((...)))"})
        b = self._eval({"sequence": "gggaaaccc", "structure": "(((...)))"})
        assert a["dg"] == b["dg"]

    @pytest.mark.parametrize("payload,why", [
        ({"structure": "(((...)))"}, "no sequence"),
        ({"sequence": "GGGAAACCC"}, "no structure"),
        ({"sequence": 5, "structure": "(((...)))"}, "non-string sequence"),
        ({"sequence": "GGGAAACCC", "structure": 5}, "non-string structure"),
        ({"sequence": "GGGAAACCC", "structure": "((...))"}, "length mismatch"),
    ])
    def test_refusals(self, payload, why):
        out = self._eval(payload)
        assert isinstance(out, tuple) and out[1] == 400, why

    def test_over_the_fold_cap_is_refused(self):
        """An endpoint that folds up to a cap but SCORES without one is a hole
        in the same wall — the evaluator itself has no length limit."""
        import splicecraft_biology as bio
        n = bio._RNA_FOLD_MAX_LEN + 1
        out = self._eval({"sequence": "A" * n, "structure": "." * n})
        assert isinstance(out, tuple) and out[1] == 400
        assert "cap" in out[0]["error"]

    def test_is_a_read(self):
        assert sc._state._AGENT_HANDLERS["eval-rna-structure"][1] is False


class TestActivePointerEndpoints:
    """`get`/`set-active-protocol-collection` and the labware pair — every
    other collection type had this; these two were reachable only through
    `set-setting`, which checked the NAME'S FORMAT and not its referent."""

    H = None

    @staticmethod
    def _call(name, payload):
        return sc._state._AGENT_HANDLERS[name][0](None, payload)

    @pytest.mark.parametrize("kind,maker", [
        ("protocol", "create-protocol-collection"),
        ("labware", "create-labware-collection"),
    ])
    def test_round_trip(self, kind, maker):
        made = self._call(maker, {"name": f"Parity{kind}"})
        assert not isinstance(made, tuple), made
        out = self._call(f"set-active-{kind}-collection", {"name": f"Parity{kind}"})
        assert not isinstance(out, tuple), out
        assert out["name"] == f"Parity{kind}"
        assert self._call(f"get-active-{kind}-collection", {})["name"] == \
            f"Parity{kind}"

    @pytest.mark.parametrize("kind", ["protocol", "labware"])
    def test_unknown_name_is_404(self, kind):
        out = self._call(f"set-active-{kind}-collection", {"name": "GhostZZZ"})
        assert isinstance(out, tuple) and out[1] == 404
        assert "GhostZZZ" in out[0]["error"]

    @pytest.mark.parametrize("kind", ["protocol", "labware"])
    def test_null_clears_the_pointer(self, kind):
        out = self._call(f"set-active-{kind}-collection", {"name": None})
        assert not isinstance(out, tuple), out
        assert out["name"] == ""
        assert self._call(f"get-active-{kind}-collection", {})["name"] == ""

    @pytest.mark.parametrize("kind", ["protocol", "labware"])
    @pytest.mark.parametrize("bad", ["", "   ", 5, []])
    def test_bad_name_is_400(self, kind, bad):
        out = self._call(f"set-active-{kind}-collection", {"name": bad})
        assert isinstance(out, tuple) and out[1] == 400

    @pytest.mark.parametrize("kind", ["protocol", "labware"])
    def test_write_flags(self, kind):
        H = sc._state._AGENT_HANDLERS
        assert H[f"set-active-{kind}-collection"][1] is True
        assert H[f"get-active-{kind}-collection"][1] is False


class TestCaptureFeatures:
    """`capture-features` — getting a plasmid's annotations INTO the feature
    library. Before it, the only write into `features.json` through the agent
    API was `import-feature-preset`; `add-feature` / `add-features` annotate
    the loaded RECORD and write nothing to the library, which is easy to
    confuse because the library is what `list-feature-library` lists.
    """

    @staticmethod
    def _call(payload, app=None):
        return sc._state._AGENT_HANDLERS["capture-features"][0](app, payload)

    @staticmethod
    def _record(seq="ATGAAACCCGGGTTTTAG" * 4, feats=(("promoter", 0, 9, 1),
                                                     ("cdsA", 9, 30, 1))):
        from Bio.Seq import Seq
        from Bio.SeqRecord import SeqRecord
        from Bio.SeqFeature import SeqFeature, FeatureLocation
        rec = SeqRecord(Seq(seq), name="probe", id="probe")
        rec.annotations["topology"] = "circular"
        for label, s, e, strand in feats:
            rec.features.append(SeqFeature(
                FeatureLocation(s, e, strand=strand),
                type="misc_feature", qualifiers={"label": [label]}))
        return rec

    class _App:
        def __init__(self, record):
            self._current_record = record

    def test_captures_every_feature_by_default(self):
        app = self._App(self._record())
        out = self._call({}, app)
        assert not isinstance(out, tuple), out
        assert out["count"] == 2
        assert set(out["captured"]) == {"promoter", "cdsA"}
        lib = {e.get("name") for e in sc._load_features()}
        assert {"promoter", "cdsA"} <= lib

    def test_the_captured_sequence_is_the_features_own_dna(self):
        """Not the whole plasmid, and 5'→3' as the feature reads."""
        app = self._App(self._record())
        self._call({"names": ["cdsA"]}, app)
        got = next(e for e in sc._load_features() if e.get("name") == "cdsA")
        assert got["sequence"] == str(app._current_record.seq)[9:30]

    def test_a_reverse_feature_stores_the_revcomp(self):
        app = self._App(self._record(feats=(("revgene", 9, 30, -1),)))
        self._call({"names": ["revgene"]}, app)
        got = next(e for e in sc._load_features() if e.get("name") == "revgene")
        assert got["sequence"] == sc._rc(str(app._current_record.seq)[9:30])

    def test_names_filter(self):
        app = self._App(self._record())
        out = self._call({"names": ["cdsA"]}, app)
        assert out["count"] == 1 and out["captured"] == ["cdsA"]

    def test_types_filter(self):
        app = self._App(self._record())
        out = self._call({"types": ["misc_feature"]}, app)
        assert out["count"] == 2
        assert isinstance(self._call({"types": ["CDS"]}, app), tuple)

    def test_an_unmatched_name_is_404_and_writes_nothing(self):
        app = self._App(self._record())
        before = len(sc._load_features())
        out = self._call({"names": ["cdsA", "ghost"]}, app)
        assert isinstance(out, tuple) and out[1] == 404
        assert out[0]["unmatched"] == ["ghost"]
        assert len(sc._load_features()) == before, (
            "a partly-matching capture must write nothing — all-or-nothing, "
            "the same rule import-feature-preset uses")

    def test_recapture_replaces_rather_than_duplicates(self):
        app = self._App(self._record())
        self._call({"names": ["cdsA"]}, app)
        out = self._call({"names": ["cdsA"]}, app)
        assert out["replaced"] == 1
        hits = [e for e in sc._load_features() if e.get("name") == "cdsA"]
        assert len(hits) == 1, "latest-write-wins on (name, feature_type)"

    def test_no_plasmid_loaded_is_a_400(self):
        out = self._call({}, self._App(None))
        assert isinstance(out, tuple) and out[1] == 400
        assert "entry" in out[0]["error"], (
            "the refusal should point at the way to harvest without a canvas")

    def test_a_source_only_record_is_a_400(self):
        from Bio.Seq import Seq
        from Bio.SeqRecord import SeqRecord
        from Bio.SeqFeature import SeqFeature, FeatureLocation
        rec = SeqRecord(Seq("ATGC" * 10), name="bare", id="bare")
        rec.features.append(SeqFeature(FeatureLocation(0, 40, strand=1),
                                       type="source"))
        out = self._call({}, self._App(rec))
        assert isinstance(out, tuple) and out[1] == 400

    @pytest.mark.parametrize("bad", [{"names": []}, {"names": "cdsA"},
                                     {"names": [5]}, {"types": []},
                                     {"types": "CDS"}, {"types": [None]}])
    def test_filter_validation(self, bad):
        out = self._call(bad, self._App(self._record()))
        assert isinstance(out, tuple) and out[1] == 400

    def test_presets_are_not_written_into_the_library(self):
        """SACRED: presets live in CODE, never in `features.json`. A capture
        writes the user's own library only — it must never fold the merged
        browse view (`_load_features_with_presets`) back into a save."""
        app = self._App(self._record())
        self._call({}, app)
        saved = sc._load_features()
        assert len(saved) == 2, (
            f"captured 2 features but the library holds {len(saved)} entries "
            f"— a merged preset list was saved")
        assert {e.get("name") for e in saved} == {"promoter", "cdsA"}
        assert not any(e.get("source") == "preset" for e in saved)

    def test_is_a_write_and_takes_no_entry(self):
        """`entry` carries a works-under---read-only promise that a write
        cannot honour, so it is deliberately NOT in the allow-set — briefly
        added 2026-12-28 and reverted when `test_entry_reads` said so."""
        import splicecraft_agent as ag
        assert sc._state._AGENT_HANDLERS["capture-features"][1] is True
        assert "capture-features" not in ag._AGENT_ENTRY_PARAM_ENDPOINTS
        keys = ag._agent_payload_keys(
            sc._state._AGENT_HANDLERS["capture-features"][0])
        assert keys is not None and "entry" not in keys, (
            "a handler that READS entry must be in the allow-set or the two "
            "halves disagree (test_entry_reads pins both directions)")


class TestFetchProtein:
    """`fetch-protein` — `genbank-search` takes `db: "protein"` and tells the
    caller to feed a hit's accession to `fetch`, which is nucleotide-only."""

    @staticmethod
    def _call(payload):
        return sc._state._AGENT_HANDLERS["fetch-protein"][0](None, payload)

    def test_is_a_read(self):
        assert sc._state._AGENT_HANDLERS["fetch-protein"][1] is False

    def test_refused_until_the_human_arms_online_lookups(self, monkeypatch):
        import splicecraft_agent as ag
        monkeypatch.setattr(ag, "_online_lookups_armed", lambda: False)
        out = self._call({"accession": "P12345"})
        assert isinstance(out, tuple) and out[1] == 403

    def test_ships_an_accession_so_it_is_taint_gated(self):
        """A read that carries a model-written payload off the box belongs in
        the data-egress set — the `[INV-240]` gap was reads that were in
        neither branch."""
        assert "fetch-protein" in sc._BABS_DATA_EGRESS_ENDPOINTS

    @pytest.mark.parametrize("bad", [{}, {"accession": ""},
                                     {"accession": "../etc/passwd"},
                                     {"accession": "a" * 40},
                                     {"accession": 5}])
    def test_invalid_accession_is_400_without_touching_the_network(
            self, bad, monkeypatch):
        import splicecraft_agent as ag
        monkeypatch.setattr(ag, "_online_lookups_armed", lambda: True)
        monkeypatch.setattr(ag, "fetch_protein", lambda *a, **k: (_ for _ in ()
                            ).throw(AssertionError("network touched")))
        out = self._call(bad)
        assert isinstance(out, tuple) and out[1] == 400

    def test_happy_path_shape(self, monkeypatch):
        import splicecraft_agent as ag
        monkeypatch.setattr(ag, "_online_lookups_armed", lambda: True)
        monkeypatch.setattr(ag, "fetch_protein",
                            lambda acc: ("sp|P12345| Test protein", "MKVLA"))
        out = self._call({"accession": "P12345"})
        assert out == {"ok": True, "accession": "P12345",
                       "description": "sp|P12345| Test protein",
                       "sequence": "MKVLA", "length": 5}

    def test_no_such_record_is_404_not_502(self, monkeypatch):
        """NCBI answered; the caller named something that isn't there."""
        import splicecraft_agent as ag
        monkeypatch.setattr(ag, "_online_lookups_armed", lambda: True)

        def _raise(acc):
            raise ValueError("no protein record for 'P99999'")

        monkeypatch.setattr(ag, "fetch_protein", _raise)
        body, code = self._call({"accession": "P99999"})
        assert code == 404 and body["accession"] == "P99999"


class TestSaveCassette:
    """`save-cassette` — the write twin of `assemble-expression-cassette`,
    which until [INV-254] returned an analysis a caller had no way to keep.

    It runs the assembler itself rather than taking a caller-supplied
    sequence: a caller-built cassette is a caller-built verdict about frame
    and motif hygiene, and this is the surface that files it permanently
    (the rule `store-alignment` established, [INV-222]).
    """

    _PARTS = {"promoter": {"name": "p35S", "seq": "ACGT" * 10},
              "cds": {"name": "gfp", "seq": "ATG" + "AAACCCGGG" * 5 + "TAA"},
              "terminator": {"name": "tNOS", "seq": "TTTT" * 10}}

    @staticmethod
    def _call(payload):
        return sc._state._AGENT_HANDLERS["save-cassette"][0](None, payload)

    @staticmethod
    def _seed():
        sc._save_collections([{"name": "Default", "plasmids": []}])

    @staticmethod
    def _entries(coll="Default"):
        for c in sc._iter_collections_readonly():
            if c.get("name") == coll:
                return list(c.get("plasmids") or [])
        return []

    def _body(self, **over):
        return {**self._PARTS, "name": "My Cassette v2", **over}

    # --- registration ----------------------------------------------------
    def test_is_a_write(self):
        assert sc._state._AGENT_HANDLERS["save-cassette"][1] is True

    def test_is_analysable_by_the_routing_key_guard(self):
        """It picks the collection it writes to, so it MUST be readable by
        the key-set walk. It was unguardable until the walk learned to
        resolve `for key in _CASSETTE_ELEMENTS:` ([INV-254])."""
        import splicecraft_agent as ag
        keys = ag._agent_payload_keys(
            sc._state._AGENT_HANDLERS["save-cassette"][0])
        assert keys is not None, "save-cassette lost its routing-key guard"
        assert {"name", "collection", "force", "promoter", "cds"} <= keys

    # --- the happy path --------------------------------------------------
    def test_saves_into_the_collection(self):
        self._seed()
        out = self._call(self._body())
        assert not isinstance(out, tuple), out
        assert out["ok"] is True and out["frame_ok"] is True
        assert out["forced"] is False
        ent = next(e for e in self._entries()
                   if e.get("name") == out["saved_name"])
        assert ent["size"] == out["length"]
        assert ent["kind"] == "cassette"
        assert ent["source"] == "cassette:assembled"

    def test_the_display_name_stays_verbatim_and_the_locus_is_sanitised(self):
        """[INV-98] / the recurring display-name trap: the LOCUS cannot hold
        a space, the library name can. Sanitising going IN also keeps a
        spaced ACCESSION out of the file — `_record_to_gb_text` folds
        `record.name` but leaves `record.id`."""
        self._seed()
        out = self._call(self._body(name="My Cassette v2"))
        ent = next(e for e in self._entries()
                   if e.get("name") == "My Cassette v2")
        assert ent["name"] == "My Cassette v2"
        gb = ent["gb_text"]
        locus = next(l for l in gb.splitlines() if l.startswith("LOCUS"))
        assert "My_Cassette_v2" in locus and "My Cassette v2" not in locus
        acc = [l for l in gb.splitlines() if l.startswith("ACCESSION")]
        assert acc and "My Cassette v2" not in acc[0], (
            f"a spaced ACCESSION another tool can mangle: {acc}")

    def test_elements_are_typed_insdc_features(self):
        """Not a pile of misc_features — the typing is what makes the file
        survive a round-trip through another tool."""
        self._seed()
        out = self._call(self._body())
        ent = next(e for e in self._entries()
                   if e.get("name") == out["saved_name"])
        rec = sc._gb_text_to_record(ent["gb_text"])
        types = {f.type for f in rec.features}
        assert {"promoter", "CDS", "terminator"} <= types
        assert "misc_feature" not in types

    def test_the_caller_cannot_supply_the_sequence(self):
        """[INV-222]: the assembler runs here. A `sequence` in the body is
        not what gets filed."""
        self._seed()
        out = self._call(self._body(sequence="AAAAAAAAAA"))
        assert not isinstance(out, tuple), out
        ent = next(e for e in self._entries()
                   if e.get("name") == out["saved_name"])
        assert ent["size"] == 131 and ent["size"] != 10

    # --- the frame gate ---------------------------------------------------
    # `scrub_motifs=False` is required to reach it: with the scrub on, the
    # ASSEMBLER refuses an out-of-frame coding block first (400). With it off
    # the assembler returns `ok: True` on a frameshifted construct, which is
    # exactly the thing that must not be filed without a word.
    _BROKEN = {"signal_peptide": {"name": "sp", "seq": "ATGAAAC"},
               "scrub_motifs": False}

    def test_an_out_of_frame_orf_is_refused_and_writes_nothing(self):
        self._seed()
        before = len(self._entries())
        out = self._call(self._body(name="Broken", **self._BROKEN))
        assert isinstance(out, tuple) and out[1] == 422
        assert "out of frame" in out[0]["error"]
        assert "signal_peptide" in out[0]["error"], "name the element"
        assert out[0].get("frame"), "return the frame report to act on"
        assert len(self._entries()) == before, "a refused save wrote anyway"

    def test_force_files_an_out_of_frame_cassette_and_says_so(self):
        self._seed()
        out = self._call(self._body(name="Broken", force=True, **self._BROKEN))
        assert not isinstance(out, tuple), out
        assert out["ok"] is True
        assert out["frame_ok"] is False and out["forced"] is True

    def test_an_in_frame_save_is_not_marked_forced(self):
        self._seed()
        out = self._call(self._body(force=True))
        assert out["frame_ok"] is True and out["forced"] is False, (
            "`forced` must describe what happened, not what was asked for")

    # --- refusals ---------------------------------------------------------
    @pytest.mark.parametrize("over,code", [
        ({"name": None}, 400),
        ({"name": "   "}, 400),
        ({"dry_run": True}, 400),
        ({"notes": "a string"}, 400),
        ({"collection": 5}, 400),
        ({"collection": "NoSuchCollection"}, 404),
    ])
    def test_refusals(self, over, code):
        self._seed()
        out = self._call(self._body(**over))
        assert isinstance(out, tuple) and out[1] == code, out

    def test_the_assemblers_own_refusal_passes_through(self):
        """A bad part is the assembler's 400, re-worded by nobody."""
        self._seed()
        body = self._body()
        body.pop("promoter")
        out = self._call(body)
        assert isinstance(out, tuple) and out[1] == 400
        assert "promoter" in out[0]["error"]

    def test_notes_land_on_the_element(self):
        self._seed()
        out = self._call(self._body(notes={"cds": "codon-optimised for N. ben"}))
        ent = next(e for e in self._entries()
                   if e.get("name") == out["saved_name"])
        assert "codon-optimised for N. ben" in ent["gb_text"]

    def test_a_second_save_collision_renames(self):
        self._seed()
        first = self._call(self._body())
        second = self._call(self._body())
        assert second["saved_name"] != first["saved_name"], (
            "a collision must rename, not overwrite")
        assert len(self._entries()) == 2

    def test_warnings_from_the_assembly_are_surfaced(self):
        self._seed()
        out = self._call(self._body())
        assert isinstance(out["warnings"], list)


class TestImportRepairsAreReported:
    """[INV-254] — a GenBank file the reader had to repair says so to the
    AGENT too, not only in the File > Open toast.

    `[INV-219]` built the repair counter and `repair_note`, then wired the
    note into `_on_open_file_done` and nowhere else. So a human opening a
    damaged file was warned and an agent loading the same file through
    `load-file` received a record that is not the file on disk, silently.
    """

    _WRAP_ON_LINEAR = (
        'LOCUS       probe                     40 bp    DNA     linear   UNK '
        '01-JAN-1980\n'
        'FEATURES             Location/Qualifiers\n'
        '     misc_feature    35..5\n'
        '                     /label="wraps"\n'
        'ORIGIN\n'
        '        1 acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt\n'
        '//\n')

    class _App:
        _current_record = None
        _source_path = None
        _unsaved = False

        def call_from_thread(self, fn, *a):
            return fn(*a)

        def _apply_record(self, rec):
            self._current_record = rec

    def _load(self, tmp_path, text, fname="probe.gb"):
        p = tmp_path / fname
        p.write_text(text, encoding="utf-8")
        return sc._state._AGENT_HANDLERS["load-file"][0](
            self._App(), {"path": str(p)})

    def test_a_repaired_read_reports_the_note_and_the_counts(self, tmp_path):
        out = self._load(tmp_path, self._WRAP_ON_LINEAR)
        assert not isinstance(out, tuple), out
        assert out["repair_note"], "the agent was not told the file was repaired"
        assert "across the origin" in out["repair_note"]
        assert out["repairs"].get("origin_spanning_not_circular") == 1

    def test_a_clean_read_reports_null_not_a_missing_key(self, tmp_path):
        """A field that is sometimes absent is a field a caller forgets to
        check — "no note" must not be reachable by the same path as "this
        endpoint does not tell you"."""
        clean = self._WRAP_ON_LINEAR.replace("35..5", "5..35")
        out = self._load(tmp_path, clean, fname="clean.gb")
        assert "repair_note" in out and out["repair_note"] is None
        assert out["repairs"] == {}

    def test_a_layout_repair_counts_but_raises_no_note(self, tmp_path):
        """The two fields answer different questions, and `[INV-219]` drew the
        line: a LOCUS line read by its fields rather than its columns loses
        NOTHING, so it is counted in `repairs` and deliberately absent from
        `repair_note`, which is only for a repair that changed what you get.
        A caller that treats a non-empty `repairs` as "my record is wrong"
        would be wrong."""
        short_locus = self._WRAP_ON_LINEAR.replace(
            'LOCUS       probe                     40 bp    DNA     linear   '
            'UNK 01-JAN-1980',
            'LOCUS       probe                  40 bp    DNA     linear   UNK'
        ).replace("35..5", "5..35")
        out = self._load(tmp_path, short_locus, fname="layout.gb")
        assert out["repairs"].get("locus_line") == 1, out["repairs"]
        assert out["repair_note"] is None, (
            "a layout repair must not raise a note — it loses nothing")

    def test_the_helper_matches_the_readers_own_note(self, tmp_path):
        """One definition of the sentence, so the toast and the endpoint
        cannot drift apart."""
        from splicecraft_insdc import repair_note
        rec = sc.load_genbank(str(self._write(tmp_path, self._WRAP_ON_LINEAR)))
        assert sc._agent_repair_fields(rec)["repair_note"] == repair_note(rec)

    @staticmethod
    def _write(tmp_path, text):
        p = tmp_path / "probe.gb"
        p.write_text(text, encoding="utf-8")
        return p

    def test_a_non_genbank_reader_reports_null(self, tmp_path):
        """FASTA goes through Biopython, which has no repair concept — it must
        report `null`, not crash on a missing attribute."""
        p = tmp_path / "x.fasta"
        p.write_text(">x\nACGTACGTAC\n", encoding="utf-8")
        out = sc._state._AGENT_HANDLERS["load-file"][0](
            self._App(), {"path": str(p)})
        assert not isinstance(out, tuple), out
        assert out["repair_note"] is None and out["repairs"] == {}

    def test_fetch_reports_it_too(self):
        """The NCBI door is the other single-record import path."""
        import inspect
        src = inspect.getsource(sc._h_fetch)
        assert "_agent_repair_fields" in src, (
            "fetch can return a repaired record and must say so")


# ═══════════════════════════════════════════════════════════════════════════
# snapshot-data / reclaim-disk  — the data-snapshot trio's doors ([INV-256])
# ═══════════════════════════════════════════════════════════════════════════

class TestSnapshotData:
    """`snapshot-data` — take a restorable copy of the user's data BEFORE a
    risky batch, and know what it cost.

    The backlog entry named `_snapshot_data_files`, the DAILY per-file copy.
    A door onto that was measured and refused: it writes at most one copy per
    file per calendar day, every launch takes it, so a mid-session call writes
    nothing — `test_the_daily_tier_is_a_same_day_noop` is that measurement,
    kept here so the reason in `_NO_DOOR` cannot become folklore. The door
    wraps `_create_pre_update_snapshot` instead, which is fresh per call and
    which `restore-pre-update-snapshot` already knows how to restore.
    """

    @staticmethod
    def _call(name, payload=None):
        return sc._state._AGENT_HANDLERS[name][0](None, payload or {})

    def test_registered_as_a_write(self):
        H = sc._state._AGENT_HANDLERS
        assert "snapshot-data" in H
        assert H["snapshot-data"][1] is True, (
            "it writes a snapshot and prunes the pool — a read flag would let "
            "it run under --read-only")

    def test_the_daily_tier_is_a_same_day_noop(self, tmp_path):
        """THE measurement behind the refusal. Not a test of the endpoint:
        a test of the function the endpoint deliberately does NOT wrap."""
        lib = tmp_path / "plasmid_library.json"
        lib.write_text('{"_schema_version": 1, "entries": [{"name": "before"}]}',
                        encoding="utf-8")
        first = sc._snapshot_data_files(tmp_path, paths=[lib])
        assert len(first) == 1, "the first call of the day must write a copy"
        # The risky batch happens here.
        lib.write_text('{"_schema_version": 1, "entries": [{"name": "after"}]}',
                        encoding="utf-8")
        second = sc._snapshot_data_files(tmp_path, paths=[lib])
        assert second == [], (
            "a second same-day call must be a no-op — this is why wrapping it "
            "would hand an agent a snapshot endpoint that snapshots nothing")
        assert "before" in first[0].read_text(encoding="utf-8"), (
            "and the copy on disk still holds the PRE-batch bytes, so the "
            "no-op is not merely redundant — it leaves the batch uncovered")

    def test_it_returns_an_id_that_restore_accepts(self):
        out = self._call("snapshot-data")
        assert not isinstance(out, tuple), out
        assert out["id"], "the id is the whole point — restore takes it"
        assert sc._PRE_UPDATE_NAME_RE.match(out["id"]), (
            f"{out['id']!r} must satisfy the name regex "
            f"`restore-pre-update-snapshot` enforces on the wire, or the id "
            f"this returns cannot be passed back")
        assert out["restore_with"] == "restore-pre-update-snapshot"
        listed = [s["id"] for s in
                  self._call("list-pre-update-snapshots")["snapshots"]]
        assert out["id"] in listed, (
            "create -> list -> restore is the loop; a snapshot the list door "
            "cannot see is one the agent cannot restore")

    def test_every_call_is_a_fresh_snapshot(self):
        """The property the daily tier lacks."""
        a = self._call("snapshot-data")
        b = self._call("snapshot-data")
        assert a["id"] != b["id"]

    def test_it_is_tagged_as_ours(self):
        out = self._call("snapshot-data")
        rows = {s["id"]: s for s in
                self._call("list-pre-update-snapshots")["snapshots"]}
        assert rows[out["id"]]["from_version"].startswith("agent-"), (
            "the tag is what tells a prune apart from one eating the user's "
            "upgrade rollback")

    def test_pruning_is_always_reported(self, monkeypatch):
        """A recovery copy that silently stopped existing is the hazard."""
        monkeypatch.setattr(sca, "_PRE_UPDATE_SNAPSHOT_RETENTION", 2)
        first = self._call("snapshot-data")
        self._call("snapshot-data")
        third = self._call("snapshot-data")
        assert [p["id"] for p in third["pruned"]] == [first["id"]], (
            f"the oldest snapshot went and the response must name it: "
            f"{third['pruned']}")
        assert third["keep"] == 2

    def test_it_refuses_to_take_the_last_copy_it_did_not_make(self,
                                                              monkeypatch):
        """The agent-loop guard. The pool is shared with `splicecraft
        update`, so five iterations would otherwise evict every rollback."""
        monkeypatch.setattr(sca, "_PRE_UPDATE_SNAPSHOT_RETENTION", 2)
        # One snapshot that is NOT ours — an upgrade rollback.
        sc._create_pre_update_snapshot("1.3.30")
        ours = self._call("snapshot-data")
        assert not isinstance(ours, tuple), ours
        # Pool is now [ours, 1.3.30]; the next call prunes the oldest, which
        # is the rollback, and it is the only one.
        refused = self._call("snapshot-data")
        assert isinstance(refused, tuple) and refused[1] == 409, refused
        assert "1.3.30" in refused[0]["error"], (
            "the refusal must name the version at risk, not just refuse")
        assert refused[0]["would_prune"], "and say which ids would go"

    def test_force_accepts_the_loss_and_reports_it(self, monkeypatch):
        monkeypatch.setattr(sca, "_PRE_UPDATE_SNAPSHOT_RETENTION", 2)
        sc._create_pre_update_snapshot("1.3.30")
        self._call("snapshot-data")
        out = self._call("snapshot-data", {"force": True})
        assert not isinstance(out, tuple), out
        assert any(p["from_version"] == "1.3.30" for p in out["pruned"]), (
            f"force proceeds, but the response still has to say what it cost: "
            f"{out['pruned']}")

    def test_the_guard_counts_the_pool_the_sweep_counts(self, monkeypatch):
        """[INV-257]. The 409 predicted from `_list_pre_update_snapshots`,
        which SKIPS a snapshot whose manifest is missing, oversized or
        unparseable. `_enforce_pre_update_retention` counts and prunes it
        regardless. So a pool padded with manifest-less snapshot-named dirs
        under-counted: the guard measured 0 doomed, returned 200, and the
        sweep deleted the last update rollback — reported only afterwards.

        Pre-fix this returned 200 and the rollback was gone from disk.
        """
        monkeypatch.setattr(sca, "_PRE_UPDATE_SNAPSHOT_RETENTION", 3)
        rollback = sc._create_pre_update_snapshot("1.3.30")
        backup_dir = rollback.parent
        # Snapshot-NAMED directories the retention sweep counts and the
        # listing cannot see. Newer than the rollback, so the rollback is
        # the one the sweep would reach for.
        now = rollback.stat().st_mtime
        for i in range(3):
            d = backup_dir / f"2026120{2 + i}-000000-beefcaf{i}__from-1.3.29"
            d.mkdir()
            (d / "payload.txt").write_text("x", encoding="utf-8")
            os.utime(d, (now + 10 + i, now + 10 + i))
        assert len(sc._list_pre_update_snapshots()) == 1, (
            "precondition: the listing sees only the manifest-bearing one")
        assert len(sc._pre_update_retention_pool(backup_dir)) == 4, (
            "precondition: the sweep counts all four")

        refused = self._call("snapshot-data")
        assert isinstance(refused, tuple) and refused[1] == 409, (
            f"the pool is over the limit of 3 and the oldest is the only "
            f"rollback, so this must refuse: {refused}")
        assert rollback.is_dir(), (
            "and the rollback must still be on disk — this is the loss the "
            "guard exists to prevent (sacred invariant #39)")
        assert any("beefcaf" in i for i in refused[0]["would_prune"]), (
            f"`would_prune` must name the manifest-less dirs too: an "
            f"unrestorable copy still costs a slot: {refused[0]['would_prune']}")

    def test_the_pool_is_one_enumeration_not_two(self):
        """The sweep must READ the shared enumeration, not keep its own —
        two lists is what let the prediction and the deletion disagree."""
        src = inspect.getsource(sc._enforce_pre_update_retention)
        assert "_pre_update_retention_pool(" in src, (
            "the retention sweep must enumerate through the shared helper, "
            "or a future edit re-opens the divergence [INV-257]")
        assert "iterdir()" not in src, (
            "and must not have grown a second enumeration beside it")

    def test_the_pool_is_empty_when_the_sweep_would_refuse(self, tmp_path):
        """A symlinked backup dir makes the sweep prune nothing, so a
        prediction against it must say nothing is doomed rather than
        confidently list the link target's contents."""
        real = tmp_path / "real"
        real.mkdir()
        (real / "20261201-000000-aaaaaaa1__from-1.3.30").mkdir()
        link = tmp_path / "link"
        link.symlink_to(real, target_is_directory=True)
        assert sc._pre_update_retention_pool(link) == []
        assert len(sc._pre_update_retention_pool(real)) == 1

    def test_a_pre_restore_copy_counts_as_not_ours(self):
        """`restore-pre-update-snapshot` leaves an undo copy stamped
        `<version>-pre-restore`. It is the most time-critical copy in the
        pool, so the guard must treat it as one of the protected ones."""
        assert sca._agent_snapshot_is_recovery_copy(
            {"from_version": "1.3.31-pre-restore"}) is True
        assert sca._agent_snapshot_is_recovery_copy(
            {"from_version": "agent-1.3.31"}) is False
        assert sca._agent_snapshot_is_recovery_copy(
            {"from_version": "1.3.30"}) is True

    def test_it_is_readable_by_the_routing_key_guard(self):
        keys = sca._agent_payload_keys(
            sc._state._AGENT_HANDLERS["snapshot-data"][0])
        assert keys is not None, (
            "unreadable means the dispatcher skips the routing-key guard and "
            "a stray selector comes back as a 200")
        assert set(keys) == {"force"}


class TestReclaimDisk:
    """`reclaim-disk` — the housekeeping half. Safe to expose because it can
    only do what a relaunch already does, and no parameter widens that."""

    @staticmethod
    def _call(name, payload=None):
        return sc._state._AGENT_HANDLERS[name][0](None, payload or {})

    def test_registered_as_a_write(self):
        H = sc._state._AGENT_HANDLERS
        assert "reclaim-disk" in H and H["reclaim-disk"][1] is True

    def test_it_reports_what_it_reclaimed(self):
        out = self._call("reclaim-disk")
        assert not isinstance(out, tuple), out
        for key in ("bytes_before", "bytes_after", "reclaimed",
                    "snapshots_pruned"):
            assert key in out, f"missing {key}"
        assert out["reclaimed"] == out["bytes_before"] - out["bytes_after"]

    def test_it_prunes_expired_daily_snapshots(self, tmp_path, monkeypatch):
        """The retention half of the gap. The daily tier prunes only from
        `_snapshot_data_files`, i.e. once per launch — a long-lived
        `--agent` daemon never reaps it."""
        snap_dir = tmp_path / sc._state._SNAPSHOT_DIR_NAME
        snap_dir.mkdir(parents=True, exist_ok=True)
        old = snap_dir / "plasmid_library-2020-01-01.json"
        old.write_text("{}", encoding="utf-8")
        fresh = snap_dir / "plasmid_library-2099-01-01.json"
        fresh.write_text("{}", encoding="utf-8")
        out = self._call("reclaim-disk")
        assert not isinstance(out, tuple), out
        assert not old.exists(), "a snapshot well past retention must go"
        assert fresh.exists(), "one inside retention must not"
        assert out["snapshots_pruned"] >= 1

    def test_it_leaves_the_recovery_tiers_alone(self, tmp_path):
        """It reclaims residue, not recovery. The `.bak` rotation, the daily
        snapshots inside retention and the pre-update pool all survive."""
        legacy = tmp_path / "collections.json.bak"
        legacy.write_text('{"entries": []}', encoding="utf-8")
        snap_id = self._call("snapshot-data")["id"]
        self._call("reclaim-disk")
        assert legacy.exists(), "the legacy .bak is tier one of four"
        listed = [s["id"] for s in
                  self._call("list-pre-update-snapshots")["snapshots"]]
        assert snap_id in listed, "housekeeping must not touch the pool"

    def test_it_is_idempotent(self):
        self._call("reclaim-disk")
        second = self._call("reclaim-disk")
        assert not isinstance(second, tuple), second
        assert second["snapshots_pruned"] == 0

    def test_it_takes_no_parameter_that_widens_the_delete(self):
        keys = sca._agent_payload_keys(
            sc._state._AGENT_HANDLERS["reclaim-disk"][0])
        assert keys is not None and set(keys) == set(), (
            f"this endpoint deletes inside the data dir; it must read NO "
            f"payload key, so there is nothing a caller can aim it with: "
            f"{keys}")


class TestCodonTableFromTsv:
    """`add-codon-table source="tsv"` — the pasted / exported usage table.

    The `_NO_DOOR` reason this replaced called it "low value, `raw` is the
    workaround". `test_the_raw_path_cannot_take_a_real_export` is why that
    was wrong.
    """

    @staticmethod
    def _call(payload):
        return sc._state._AGENT_HANDLERS["add-codon-table"][0](None, payload)

    # A frequency-per-thousand table: fractional AND whole-numbered values in
    # one amino-acid family, which is the shape that broke once. The four
    # Ala rows carry that shape; the rest of the 64 are filled in because a
    # table that cannot encode a residue is refused ([INV-257]) — the door
    # must be exercised with a table a caller could really optimize against.
    _HEAD = ("# codon aa /1000\n"
             "GCT A 15.3\nGCC A 25.0\nGCA A 20.1\nGCG A 33.6\n")

    @staticmethod
    def _complete_tsv(head="", *, omit=()):
        """`head` plus a row for every remaining codon, so the table covers
        all 20 residues. `omit` drops codons by name, to build the partial
        tables the coverage guard has to catch."""
        from splicecraft_codon import _CODON_GENETIC_CODE
        seen = {ln.split()[0] for ln in head.splitlines()
                if ln.strip() and not ln.startswith("#")}
        rows = [head] if head else []
        for codon, aa in sorted(_CODON_GENETIC_CODE.items()):
            if codon in seen or codon in omit:
                continue
            rows.append(f"{codon} {aa} 12.0\n")
        return "".join(rows)

    TSV = property(lambda self: self._complete_tsv(self._HEAD))

    def test_the_raw_path_cannot_take_a_real_export(self):
        """`raw` refuses a fractional count outright, so the "workaround"
        required the caller to pick the column and the scale itself."""
        out = self._call({"name": "Via raw", "raw": {"GCT": 15.3, "GCC": 25.0}})
        assert isinstance(out, tuple) and out[1] == 400, out
        assert "whole number" in out[0]["error"]

    def test_it_stores_the_table(self):
        out = self._call({"source": "tsv", "name": "TSV host",
                          "taxid": "9999", "text": self.TSV})
        assert not isinstance(out, tuple), out
        assert out["n_codons"] == 64
        assert out["entry"]["taxid"] == "9999"

    def test_the_scale_decision_is_made_once_for_the_whole_file(self):
        """The failure this exists to prevent: a per-row rule leaves `25.0`
        at 25 while scaling `15.3` to 15300, putting one synonymy family
        1000x apart and INVERTING the host's preference."""
        self._call({"source": "tsv", "name": "Ratio host", "taxid": "9998",
                    "text": self.TSV})
        entry = next(e for e in sc._codon_tables_load()
                     if e.get("taxid") == "9998")
        ala = {k: v[1] for k, v in entry["raw"].items() if k.startswith("GC")}
        assert ala == {"GCT": 15300, "GCC": 25000,
                       "GCA": 20100, "GCG": 33600}, ala
        # The ratios, which are the only thing the optimizer reads.
        assert ala["GCG"] / ala["GCT"] == pytest.approx(33.6 / 15.3)

    def test_it_is_the_canonical_registry_shape(self):
        """`{codon: (aa, count)}`, not `{codon: count}` — storing a bare int
        crashes the optimizer later (snag #17)."""
        self._call({"source": "tsv", "name": "Shape host", "taxid": "9997",
                    "text": self.TSV})
        entry = next(e for e in sc._codon_tables_load()
                     if e.get("taxid") == "9997")
        for codon, val in entry["raw"].items():
            assert len(val) == 2 and isinstance(val[0], str), (codon, val)

    def test_a_bad_row_surfaces_the_parser_message(self):
        out = self._call({"source": "tsv", "name": "Bad", "text": "ATG A 5\n"})
        assert isinstance(out, tuple) and out[1] == 422, out
        # ATG is Met; the parser names the clash and the caller needs that.
        assert "ATG" in out[0]["error"]

    @pytest.mark.parametrize("bad", [None, "", "   ", 5, []])
    def test_missing_text_is_400(self, bad):
        out = self._call({"source": "tsv", "name": "X", "text": bad})
        assert isinstance(out, tuple) and out[1] == 400, out

    def test_missing_name_is_400(self):
        out = self._call({"source": "tsv", "text": self.TSV})
        assert isinstance(out, tuple) and out[1] == 400, out

    def test_oversized_text_is_413(self):
        out = self._call({"source": "tsv", "name": "X",
                          "text": "A" * (sca._CODON_TSV_MAX_CHARS + 1)})
        assert isinstance(out, tuple) and out[1] == 413, out

    def test_a_table_with_no_usable_row_is_rejected(self):
        """Not stored as an empty table: an empty codon table read as a host
        preference means "no preference", which is a silent wrong answer."""
        out = self._call({"source": "tsv", "name": "X",
                          "text": "# nothing but a comment\n\n"})
        assert isinstance(out, tuple) and out[1] == 422, out

    def test_a_table_that_cannot_encode_a_residue_is_refused(self):
        """[INV-257]. `_codon_optimize` raises only for a protein that
        CONTAINS the missing residue, so a stored partial table reads as
        fine until the first construct that needs it — and the error then
        names the amino acid, not the table it came from. The Kazusa path
        has refused short tables since 2026-05-27; the pasted-text doors
        took anything.

        Pre-fix this stored cleanly and returned 200.
        """
        out = self._call({"source": "tsv", "name": "No Met",
                          "text": self._complete_tsv(omit=("ATG",))})
        assert isinstance(out, tuple) and out[1] == 422, out
        assert out[0]["missing_aas"] == ["M"], out[0]
        assert "M" in out[0]["error"]

    def test_the_refusal_is_the_condition_the_optimizer_raises_on(self):
        """The guard must track `_codon_optimize`'s actual failure, not a
        codon count: the same table it refuses must be the one that
        raises, and only for a protein containing the residue."""
        raw = sc._parse_codon_tsv(self._complete_tsv(omit=("ATG",)))
        assert sc._codon_table_missing_aas(raw) == ["M"]
        with pytest.raises(ValueError, match="No codons for amino acid 'M'"):
            sc._codon_optimize("MKV", raw)
        # …and the same table optimizes a Met-free peptide fine, which is
        # exactly why the failure was unpredictable at design time.
        assert sc._codon_optimize("KVG", raw)

    def test_a_missing_REDUNDANT_codon_is_still_accepted(self):
        """Counting codons is the wrong test: a real export legitimately
        omits zero-count rows. ATA can go while ATT/ATC remain for Ile."""
        out = self._call({"source": "tsv", "name": "No ATA",
                          "text": self._complete_tsv(omit=("ATA",))})
        assert not isinstance(out, tuple), out
        assert out["n_codons"] == 63

    def test_both_tsv_doors_share_the_rule(self):
        """The Import tab takes the same arbitrary text. One rule, one
        helper — or the UI keeps storing what the agent API refuses."""
        src = inspect.getsource(sc.SpeciesPickerModal._import_tsv)
        assert "_codon_table_missing_aas(" in src, (
            "the Import tab must apply the same coverage guard [INV-257]")

    def test_the_tsv_key_is_visible_to_the_routing_key_guard(self):
        keys = sca._agent_payload_keys(
            sc._state._AGENT_HANDLERS["add-codon-table"][0])
        assert keys is not None and "text" in keys, (
            "a key the guard cannot see is one the dispatcher would refuse")
