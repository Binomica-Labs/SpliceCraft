"""Export a SELECTED REGION — issue #29 (anirudhbio).

"Click an ORF or select a region … export the selected region as a fasta or
gb file with options to export the AA translation or the nucleotide
sequence."

The pieces existed separately before this: `Ctrl+C` copies the selection
(and the AA string when a CDS is highlighted), the agent's `get-sequence`
returns a wrap-aware subrange, and `_export_fasta_to_path` /
`ExportGenBankModal` write whole records. Nothing wrote a REGION to a file,
so these three pure helpers are the missing seam.

What the tests here are really guarding is the TRANSLATION CONTRACT. A
protein string on its own cannot say which frame produced it, so
`_selection_protein` returns a `basis` block beside it and the two readings
are kept distinguishable:

  * an exact CDS span translates through the annotation — strand,
    `/codon_start`, exon list and `/transl_table` all come from the feature,
    so a minus-strand or spliced CDS is right;
  * anything else reads frame 1 of the forward strand and SAYS so.

Silently picking a frame would be the same silence-instead-of-refusal shape
`[INV-197]` removed elsewhere, and on a cloning tool it is the difference
between a protein and a frameshift.
"""
from __future__ import annotations

import pytest
import splicecraft as sc

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import (
    SeqFeature, FeatureLocation, CompoundLocation,
)


def _rec(seq: str, feats=(), *, circular: bool = True) -> SeqRecord:
    r = SeqRecord(Seq(seq), id="t", name="t")
    r.annotations["molecule_type"] = "DNA"
    r.annotations["topology"] = "circular" if circular else "linear"
    r.features = list(feats)
    return r


def _cds(start, end, strand=1, **quals) -> SeqFeature:
    f = SeqFeature(FeatureLocation(start, end, strand=strand), type="CDS")
    f.qualifiers = {k: [str(v)] for k, v in quals.items()}
    return f


def _call(name: str, payload: dict | None = None):
    fn, _write = sc._state._AGENT_HANDLERS[name]
    return fn(None, payload or {})


# ══════════════════════════════════════════════════════════════════════════
# Nucleotide slice
# ══════════════════════════════════════════════════════════════════════════

class TestRegionSeq:
    def test_plain_span(self):
        r = _rec("ATGAAACCCGGGTTT")
        assert sc._selection_region_seq(r, 3, 9) == "AAACCC"

    def test_wrap_span_joins_tail_then_head(self):
        """`end < start` means across the origin everywhere else in this
        codebase, so it must mean it here — tail first, then head."""
        r = _rec("ACGT" * 15)              # 60 bp
        assert sc._selection_region_seq(r, 58, 4) == "GT" + "ACGT"

    def test_out_of_range_is_clamped_not_raised(self):
        r = _rec("ACGTACGT")
        assert sc._selection_region_seq(r, 0, 999) == "ACGTACGT"

    def test_empty_record(self):
        assert sc._selection_region_seq(_rec(""), 0, 5) == ""


# ══════════════════════════════════════════════════════════════════════════
# Translation contract
# ══════════════════════════════════════════════════════════════════════════

class TestRegionProtein:
    def test_exact_cds_span_uses_the_annotation(self):
        r = _rec("ATGAAACCC" + "TTTTTT", [_cds(0, 9)])
        aa, basis = sc._selection_protein(r, 0, 9)
        assert aa == "MKP"
        assert basis["source"] == "cds_annotation"
        assert basis["trailing_partial_codon"] == 0

    def test_minus_strand_cds_translates_the_other_strand(self):
        """The whole point of reading the annotation: a minus-strand CDS
        must not be translated off the top strand. `ATGAAACCC` reads MKP
        forward and GFH reverse-complemented."""
        r = _rec("ATGAAACCC" + "TTTTTT", [_cds(0, 9, strand=-1)])
        aa, basis = sc._selection_protein(r, 0, 9)
        assert aa == "GFH"
        assert basis["strand"] == -1
        assert basis["source"] == "cds_annotation"

    def test_spliced_cds_does_not_translate_through_the_intron(self):
        """A carried two-exon CDS translating through its intron is a
        documented bug class in this tree (`[INV-221]`). Frame 1 of the
        whole span gives MKLIPG; the exons give MKPG."""
        spliced = SeqFeature(
            CompoundLocation([FeatureLocation(0, 6, strand=1),
                              FeatureLocation(12, 18, strand=1)]),
            type="CDS")
        r = _rec("ATGAAA" + "TTAATT" + "CCCGGG" + "AAAAAA", [spliced])
        aa, basis = sc._selection_protein(r, 0, 18)
        assert aa == "MKPG"
        assert basis["exons"] == 2
        assert "L" not in aa and "I" not in aa     # the intron's residues

    def test_linear_two_part_location_is_spliced_not_wrapped(self):
        """On a LINEAR molecule a two-part location is a splice, never an
        origin wrap — `_feat_bounds` only knows that if it is told the
        topology, and omitting it read exon2 before exon1."""
        spliced = SeqFeature(
            CompoundLocation([FeatureLocation(0, 6, strand=1),
                              FeatureLocation(12, 18, strand=1)]),
            type="CDS")
        r = _rec("ATGAAA" + "TTAATT" + "CCCGGG", [spliced], circular=False)
        aa, basis = sc._selection_protein(r, 0, 18)
        assert aa == "MKPG"
        assert basis["exons"] == 2

    def test_codon_start_is_honoured(self):
        r = _rec("GATGAAACCC" + "TTT", [_cds(0, 10, codon_start=2)])
        aa, basis = sc._selection_protein(r, 0, 10)
        assert basis["codon_start"] == 2
        assert aa.startswith("M")

    def test_arbitrary_region_declares_frame_1(self):
        r = _rec("ATGAAACCCGG")
        aa, basis = sc._selection_protein(r, 0, 11)
        assert aa == "MKP"
        assert basis["source"] == "frame_1_forward"
        assert "frame 1" in basis["note"]

    def test_trailing_partial_codon_is_counted_not_hidden(self):
        """Dragging a selection almost never lands on a multiple of 3. The
        user should be able to see the last codon was incomplete rather
        than wonder why the protein is a residue short."""
        r = _rec("ATGAAACCCGG")
        _aa, basis = sc._selection_protein(r, 0, 11)
        assert basis["trailing_partial_codon"] == 2
        _aa2, basis2 = sc._selection_protein(r, 0, 9)
        assert basis2["trailing_partial_codon"] == 0

    def test_overlapping_cds_does_not_claim_the_annotation(self):
        """A selection that merely OVERLAPS a CDS starts mid-codon, so
        claiming the annotation's frame would describe different bases
        than the ones being translated."""
        r = _rec("ATGAAACCCGGG" + "TTTTTT", [_cds(0, 12)])
        _aa, basis = sc._selection_protein(r, 2, 12)
        assert basis["source"] == "frame_1_forward"

    def test_basis_is_always_present(self):
        """Callers must never have to guess which reading they got."""
        r = _rec("ATGAAACCC", [_cds(0, 9)])
        for span in ((0, 9), (1, 8), (0, 5)):
            _aa, basis = sc._selection_protein(r, *span)
            assert set(basis) >= {"source", "strand", "codon_start",
                                  "transl_table", "exons",
                                  "trailing_partial_codon", "note"}

    def test_non_cds_feature_of_the_same_span_is_not_translated_as_one(self):
        gene = SeqFeature(FeatureLocation(0, 9, strand=-1), type="gene")
        r = _rec("ATGAAACCC", [gene])
        _aa, basis = sc._selection_protein(r, 0, 9)
        assert basis["source"] == "frame_1_forward"


# ══════════════════════════════════════════════════════════════════════════
# GenBank sub-record
# ══════════════════════════════════════════════════════════════════════════

class TestRegionSubrecord:
    def test_features_are_clipped_and_rebased(self):
        inside = SeqFeature(FeatureLocation(2, 8, strand=1), type="gene")
        inside.qualifiers = {"label": ["inside"]}
        outside = SeqFeature(FeatureLocation(50, 56, strand=1), type="gene")
        outside.qualifiers = {"label": ["outside"]}
        r = _rec("ACGT" * 20, [inside, outside])
        sub = sc._selection_subrecord(r, 2, 10, name="reg")
        assert len(sub.seq) == 8
        assert [(f.type, int(f.location.start), int(f.location.end))
                for f in sub.features] == [("gene", 0, 6)]

    def test_partial_overlap_is_clipped_to_the_span(self):
        f = SeqFeature(FeatureLocation(5, 30, strand=1), type="gene")
        r = _rec("ACGT" * 20, [f])
        sub = sc._selection_subrecord(r, 10, 20, name="reg")
        assert [(int(x.location.start), int(x.location.end))
                for x in sub.features] == [(0, 10)]

    def test_product_is_linear(self):
        """A region cut out of a plasmid is a linear piece of DNA.
        Stamping it circular would make the next reader join its ends."""
        r = _rec("ACGT" * 20)
        sub = sc._selection_subrecord(r, 0, 20, name="reg")
        assert sub.annotations["topology"] == "linear"

    def test_source_feature_is_dropped(self):
        src = SeqFeature(FeatureLocation(0, 80, strand=1), type="source")
        r = _rec("ACGT" * 20, [src])
        sub = sc._selection_subrecord(r, 0, 20, name="reg")
        assert all(f.type != "source" for f in sub.features)

    def test_qualifiers_are_carried(self):
        f = SeqFeature(FeatureLocation(0, 9, strand=1), type="CDS")
        f.qualifiers = {"label": ["gfp"], "codon_start": ["1"]}
        r = _rec("ATGAAACCC" + "TTT", [f])
        sub = sc._selection_subrecord(r, 0, 9, name="reg")
        assert sub.features[0].qualifiers.get("label") == ["gfp"]

    def test_seam_adjacent_arcs_are_merged(self):
        """A feature that itself wraps the origin, inside a WRAPPING
        selection, is clipped once per window and comes back as two
        adjacent arcs. Emitting them unmerged writes `join(6..10,11..15)`
        for DNA that is continuous — a phantom junction, and (per
        `[INV-221]`) two parts tiling with no gap is a shape this codebase
        reads for meaning."""
        wrapf = SeqFeature(
            CompoundLocation([FeatureLocation(55, 60, strand=1),
                              FeatureLocation(0, 5, strand=1)]), type="gene")
        wrapf.qualifiers = {"label": ["wrapgene"]}
        r = _rec("ACGT" * 15, [wrapf])          # 60 bp
        sub = sc._selection_subrecord(r, 50, 10, name="reg")
        assert len(sub.seq) == 20
        parts = [(int(p.start), int(p.end))
                 for p in sub.features[0].location.parts]
        assert parts == [(5, 15)]

    def test_a_real_intron_is_not_merged_away(self):
        """The counterpart to the seam merge: spans with a GAP must stay
        separate, or clipping a gene would hand back a CDS that translates
        through its intron."""
        spliced = SeqFeature(
            CompoundLocation([FeatureLocation(0, 6, strand=1),
                              FeatureLocation(12, 18, strand=1)]), type="CDS")
        r = _rec("ATGAAA" + "TTAATT" + "CCCGGG" + "AAAAAA", [spliced])
        sub = sc._selection_subrecord(r, 0, 18, name="reg")
        parts = [(int(p.start), int(p.end))
                 for p in sub.features[0].location.parts]
        assert parts == [(0, 6), (12, 18)]

    def test_feature_with_nothing_inside_is_dropped_not_emitted_empty(self):
        f = SeqFeature(FeatureLocation(50, 60, strand=1), type="gene")
        r = _rec("ACGT" * 20, [f])
        sub = sc._selection_subrecord(r, 0, 10, name="reg")
        assert sub.features == []

    def test_unresolvable_location_is_skipped_not_fatal(self):
        from Bio.SeqFeature import UnknownPosition, SimpleLocation
        fuzzy = SeqFeature(SimpleLocation(UnknownPosition(), 10, strand=1),
                           type="CDS")
        r = _rec("ACGT" * 10, [fuzzy])
        sub = sc._selection_subrecord(r, 0, 20, name="reg")
        assert sub.features == []
        assert len(sub.seq) == 20

    def test_round_trips_through_the_genbank_writer(self):
        """The export is only real if the record serialises."""
        f = SeqFeature(FeatureLocation(2, 8, strand=1), type="gene")
        f.qualifiers = {"label": ["x"]}
        r = _rec("ACGT" * 20, [f])
        sub = sc._selection_subrecord(r, 0, 20, name="reg")
        text = sc._record_to_gb_text(sub)
        assert "LOCUS" in text and text.rstrip().endswith("//")


# ══════════════════════════════════════════════════════════════════════════
# Agent side-door (`export-region`)
# ══════════════════════════════════════════════════════════════════════════

class TestExportRegionEndpoint:
    """INV-198's parity rule: anything the user can do from the UI needs an
    agent side-door. Read-only on purpose — it returns TEXT and writes no
    file, so the agent's filesystem surface is unchanged."""

    @pytest.fixture
    def app(self):
        import types
        r = _rec("ATGAAACCC" + "GGGTTTAAA" * 3, [_cds(0, 9)])
        return types.SimpleNamespace(_current_record=r)

    def test_registered_read_only(self):
        assert "export-region" in sc._state._AGENT_HANDLERS
        assert sc._state._AGENT_HANDLERS["export-region"][1] is False

    def test_nt_default(self, app):
        r = _call("export-region", {"start": 0, "end": 9})
        # No canvas on a bare namespace → the handler must not 500.
        assert isinstance(r, (dict, tuple))

    def test_nt_with_record(self, app):
        fn, _ = sc._state._AGENT_HANDLERS["export-region"]
        out = fn(app, {"start": 0, "end": 9})
        assert out["sequence"] == "ATGAAACCC"
        assert out["kind"] == "nt"
        assert out["bp"] == 9
        assert out["fasta"].startswith(">")
        assert out["start_1based"] == 1 and out["end_1based"] == 9

    def test_protein_carries_its_basis(self, app):
        fn, _ = sc._state._AGENT_HANDLERS["export-region"]
        out = fn(app, {"start": 0, "end": 9, "kind": "protein"})
        assert out["protein"] == "MKP"
        assert out["basis"]["source"] == "cds_annotation"
        assert out["aa"] == 3

    def test_genbank_carries_features(self, app):
        fn, _ = sc._state._AGENT_HANDLERS["export-region"]
        out = fn(app, {"start": 0, "end": 9, "kind": "genbank"})
        assert "LOCUS" in out["genbank"]
        assert out["features"] == 1

    def test_bad_kind_is_400(self, app):
        fn, _ = sc._state._AGENT_HANDLERS["export-region"]
        body, status = fn(app, {"start": 0, "end": 9, "kind": "pdf"})
        assert status == 400
        assert "kind" in body["error"]

    def test_out_of_range_is_400(self, app):
        fn, _ = sc._state._AGENT_HANDLERS["export-region"]
        body, status = fn(app, {"start": 0, "end": 10_000})
        assert status == 400
        assert "out of range" in body["error"]

    def test_empty_region_is_400(self, app):
        fn, _ = sc._state._AGENT_HANDLERS["export-region"]
        body, status = fn(app, {"start": 5, "end": 5})
        assert status == 400

    def test_missing_coords_is_400(self, app):
        fn, _ = sc._state._AGENT_HANDLERS["export-region"]
        body, status = fn(app, {"kind": "nt"})
        assert status == 400

    def test_wrap_on_a_linear_molecule_is_refused(self):
        """Not reinterpreted. Those bases are not one span on that DNA."""
        import types
        lin = _rec("ACGT" * 20, circular=False)
        fn, _ = sc._state._AGENT_HANDLERS["export-region"]
        body, status = fn(types.SimpleNamespace(_current_record=lin),
                          {"start": 70, "end": 5})
        assert status == 400
        assert "LINEAR" in body["error"] or "linear" in body["error"]

    def test_wrap_on_a_circle_is_served(self):
        import types
        circ = _rec("ACGT" * 15)
        fn, _ = sc._state._AGENT_HANDLERS["export-region"]
        out = fn(types.SimpleNamespace(_current_record=circ),
                 {"start": 58, "end": 4})
        assert out["wraps"] is True
        assert out["sequence"] == "GT" + "ACGT"

    def test_markup_in_the_name_is_sanitised(self, app):
        fn, _ = sc._state._AGENT_HANDLERS["export-region"]
        out = fn(app, {"start": 0, "end": 9, "name": "[red]evil[/]"})
        assert "ok" in out


# ══════════════════════════════════════════════════════════════════════════
# The action: resolving "the selection"
# ══════════════════════════════════════════════════════════════════════════

class TestExportSelectionAction:
    """`action_export_selection` resolves the selection the same way
    `Ctrl+C` does, so the two never disagree about what "the selection"
    means. An AA-highlighted CDS wins over a stale drag selection, because
    clicking a CDS's protein lane is the more specific statement of intent.
    """

    async def _app_with(self, rec):
        app = sc.PlasmidApp()
        return app

    async def test_no_selection_notifies_and_opens_nothing(self):
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            rec = _rec("ATGAAACCC" * 8, [_cds(0, 9)])
            app._apply_record(rec)
            await pilot.pause()
            sp = app.query_one("#seq-panel", sc.SequencePanel)
            sp._user_sel = None
            sp._sel_range = None
            sp._aa_highlight = None
            before = type(app.screen).__name__
            app.action_export_selection()
            await pilot.pause()
            assert type(app.screen).__name__ == before
            assert any("No selection" in n.message
                       for n in app._notifications)
            app.exit()

    async def test_drag_selection_opens_the_chooser(self):
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            rec = _rec("ATGAAACCC" * 8, [_cds(0, 9)])
            app._apply_record(rec)
            await pilot.pause()
            sp = app.query_one("#seq-panel", sc.SequencePanel)
            sp._aa_highlight = None
            sp._user_sel = (3, 15)
            app.action_export_selection()
            await pilot.pause()
            assert isinstance(app.screen, sc.SelectionExportModal)
            assert app.screen._bp == 12
            assert "bp 4..15" in app.screen._span_text
            app.exit()

    async def test_aa_highlight_wins_over_a_stale_drag(self):
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            rec = _rec("ATGAAACCC" * 8, [_cds(0, 9)])
            app._apply_record(rec)
            await pilot.pause()
            sp = app.query_one("#seq-panel", sc.SequencePanel)
            sp._user_sel = (30, 42)
            sp._aa_highlight = {"start": 0, "end": 9, "strand": 1,
                                "label": "gfp"}
            app.action_export_selection()
            await pilot.pause()
            assert isinstance(app.screen, sc.SelectionExportModal)
            assert app.screen._bp == 9
            assert app.screen._label == "gfp"
            # An exact CDS span → the chooser promises the annotation's
            # frame BEFORE the user picks protein.
            assert app.screen._has_cds is True
            app.exit()

    async def test_wrap_selection_on_a_linear_record_is_refused(self):
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            rec = _rec("ATGAAACCC" * 8, circular=False)
            app._apply_record(rec)
            await pilot.pause()
            sp = app.query_one("#seq-panel", sc.SequencePanel)
            sp._aa_highlight = None
            sp._user_sel = (60, 5)
            before = type(app.screen).__name__
            app.action_export_selection()
            await pilot.pause()
            assert type(app.screen).__name__ == before
            assert any("linear" in n.message for n in app._notifications)
            app.exit()

    async def test_chooser_dismisses_with_the_kind(self):
        app = sc.PlasmidApp()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            rec = _rec("ATGAAACCC" * 8, [_cds(0, 9)])
            app._apply_record(rec)
            await pilot.pause()
            sp = app.query_one("#seq-panel", sc.SequencePanel)
            sp._aa_highlight = None
            sp._user_sel = (0, 9)
            app.action_export_selection()
            await pilot.pause()
            modal = app.screen
            assert isinstance(modal, sc.SelectionExportModal)
            modal.query_one("#btn-sel-nt-fa", sc.Button).action_press()
            await pilot.pause()
            # Chains to the FASTA path picker rather than writing anything.
            assert isinstance(app.screen, sc.FastaExportModal)
            app.exit()

    def test_binding_and_menu_entry_exist(self):
        keys = {b.action for b in sc.PlasmidApp.BINDINGS
                if hasattr(b, "action")}
        assert "export_selection" in keys


class TestPlanGatewayEntryQualifiers:
    """`_h_plan_gateway` folds `/note` + `/standard_name` back onto the map
    rows for an `{entry}` molecule. Second pass 2026-12-06: it was keyed on
    the SPAN alone."""

    def test_a_colocated_feature_does_not_inherit_the_att_note(self, tmp_path):
        """A `misc_feature` sharing coordinates with a `misc_recomb` got the
        recombination site's `/note` stamped onto it too, so one annotated
        attL1 was read as TWO and a valid plasmid was refused with
        `found [1, 1, 2]`."""
        body = "acgt" * 125
        lines = [f"{i + 1:>9} {body[i:i + 60]}"
                 for i in range(0, len(body), 60)]
        gb = ("LOCUS       collide          500 bp    DNA     circular SYN "
              "01-JAN-2026\nFEATURES             Location/Qualifiers\n"
              "     misc_recomb     1..20\n"
              '                     /note="attL1"\n'
              "     misc_feature    1..20\n"
              '                     /label="site_box"\n'
              "     misc_recomb     321..340\n"
              '                     /label="attL2"\n'
              "ORIGIN\n" + "\n".join(lines) + "\n//\n")
        sc._save_collections([{"name": "Default", "plasmids": [
            {"name": "collide", "gb_text": gb}]}])
        sc._state._collections_cache = None
        sc._state._library_cache = None
        dest = {"name": "pDEST", "sequence": "C" * 6000, "circular": True,
                "features": [
                    {"label": "attR1", "start": 0, "end": 125, "strand": 1,
                     "type": "misc_recomb"},
                    {"label": "attR2", "start": 1700, "end": 1825,
                     "strand": 1, "type": "misc_recomb"}]}
        out = _call("plan-gateway", {"reaction": "LR",
                                     "molecules": [{"entry": "collide"},
                                                   dest]})
        body_out = out[0] if isinstance(out, tuple) else out
        assert body_out.get("ok"), body_out.get("errors") or body_out


async def test_a_hostile_feature_name_does_not_crash_the_export_dialog():
    """`FastaExportModal`'s subtitle wraps the FEATURE NAME in literal square
    brackets, and the `Label` holding it rendered with markup ON — so a
    feature called `/b` raised `MarkupError` on mount and one called `red`
    silently vanished into a colour tag (audit 2026-12-06, second pass).
    Four call sites build that subtitle, two of them bracketing a feature
    TYPE as well.
    """
    from textual.app import App
    from textual.widgets import Label

    class _Harness(App):
        pass

    app = _Harness()
    async with app.run_test() as pilot:
        app.push_screen(sc.FastaExportModal(
            name="/b", sequence="MKVLA",
            default_path="hostile.fa",
            subtitle="[/b]  5 aa  (CDS annotation)"))
        await pilot.pause()
        scr = app.screen
        assert isinstance(scr, sc.FastaExportModal), scr
        # The subtitle must be carried VERBATIM, brackets and all.
        subs = [w for w in scr.query(Label) if "5 aa" in str(w.render())]
        assert subs, "subtitle label not found"
        assert subs[0]._render_markup is False, (
            "the subtitle Label renders with markup enabled again")
        # Verbatim: the brackets survive instead of being eaten as a tag.
        assert "[/b]" in str(subs[0].render())
