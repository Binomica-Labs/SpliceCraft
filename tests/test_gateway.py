"""Gateway (recombinational) cloning — issue #18 (mrgarbett), part 2.

This is a PLANNER, and the thing it refuses to do is as much the feature as
the thing it does.

Gateway is site-specific recombination: BP joins attB×attP giving attL+attR,
LR joins attL×attR giving attB+attP, and site 1 pairs only with site 1.
That structure is modelled here, read off the att sites the user's own files
ANNOTATE.

No product DNA is emitted. A product att site is a hybrid — attL1 is attB1's
left arm, the shared core, then attP1's right arm — so writing the product
sequence needs each site's arm boundaries. This build carries attR1/attR2
only; attB/attP/attL were not obtainable from an annotated public record
(GenBank's deposited Gateway constructs are overwhelmingly unannotated at the
att sites), and `[INV-194]` is explicit that preset sequences are EXTRACTED
from public records, never typed from memory — `[INV-206]` records the one
mislabel that got through when that slipped. Invented junction DNA would
assemble in silico and be wrong at the bench, which is the CATASTROPHIC class.

`TestGatewayEmitsNoInventedDNA` is therefore the load-bearing test class: it
fails if a later change starts returning sequence the inputs did not contain.
"""
from __future__ import annotations

import pytest
import splicecraft as sc


def _site(kind: str, num: int, start: int, end: int, strand: int = 1) -> dict:
    return {"label": f"{kind}{num}", "start": start, "end": end,
            "strand": strand, "type": "misc_recomb"}


ENTRY = {
    "name": "pENTR-GFP", "sequence": "A" * 2500, "circular": True,
    "features": [_site("attL", 1, 0, 20), _site("attL", 2, 320, 340)],
}
DEST = {
    "name": "pDEST-CMV", "sequence": "C" * 6000, "circular": True,
    "features": [_site("attR", 1, 0, 125), _site("attR", 2, 1700, 1825)],
}
PCR_B = {
    "name": "PCR-attB", "sequence": "G" * 900, "circular": False,
    "features": [_site("attB", 1, 0, 25), _site("attB", 2, 700, 725)],
}
DONOR_P = {
    "name": "pDONR221", "sequence": "T" * 4800, "circular": True,
    "features": [_site("attP", 1, 0, 200), _site("attP", 2, 1500, 1700)],
}


class TestGatewaySiteDetection:
    def test_sites_read_from_the_label(self):
        got = sc._gateway_sites(ENTRY["features"])
        assert [(s["kind"], s["num"]) for s in got] == [("attL", 1),
                                                        ("attL", 2)]

    def test_sites_read_from_a_note_too(self):
        feats = [{"note": "Gateway attR1 recombination site",
                  "start": 0, "end": 125, "strand": 1}]
        assert sc._gateway_sites(feats)[0]["kind"] == "attR"

    def test_case_and_spacing_tolerant(self):
        feats = [{"label": "ATT L 1", "start": 0, "end": 20},
                 {"label": "attl2", "start": 100, "end": 120}]
        got = sc._gateway_sites(feats)
        # "ATT L 1" has an internal space the pattern does not allow between
        # att and the letter; "attl2" does match. Being strict here is right:
        # a loose pattern would claim any feature mentioning "att".
        assert [s["num"] for s in got] == [2]

    def test_unrelated_features_are_not_att_sites(self):
        feats = [{"label": "attenuator", "start": 0, "end": 30},
                 {"label": "lacZ-alpha", "start": 50, "end": 400}]
        assert sc._gateway_sites(feats) == []

    def test_returned_in_coordinate_order(self):
        feats = [_site("attL", 2, 320, 340), _site("attL", 1, 0, 20)]
        assert [s["num"] for s in sc._gateway_sites(feats)] == [1, 2]

    def test_non_dict_and_unparseable_coords_are_skipped(self):
        feats = ["nonsense", {"label": "attL1", "start": "x", "end": 20},
                 _site("attL", 2, 300, 320)]
        assert [s["num"] for s in sc._gateway_sites(feats)] == [2]

    def test_empty_input(self):
        assert sc._gateway_sites(None) == []
        assert sc._gateway_sites([]) == []


class TestGatewayLR:
    @pytest.fixture
    def plan(self):
        p = sc._gateway_plan("LR", ENTRY, DEST)
        assert p["ok"], p["errors"]
        return p

    def test_roles_inferred_from_annotation(self, plan):
        assert plan["roles"] == {"attL": "pENTR-GFP", "attR": "pDEST-CMV"}

    def test_argument_order_does_not_matter(self, plan):
        swapped = sc._gateway_plan("LR", DEST, ENTRY)
        assert swapped["ok"]
        assert swapped["roles"] == plan["roles"]
        assert swapped["cassette"] == plan["cassette"]

    def test_cassette_is_the_span_between_the_sites(self, plan):
        assert plan["cassette"]["start"] == 20
        assert plan["cassette"]["end"] == 320
        assert plan["cassette"]["bp"] == 300

    def test_dropout_and_backbone(self, plan):
        # dest 6000 bp, dropout 1700-125 = 1575, sites 125 + 125 = 250.
        assert plan["backbone"]["dropout_bp"] == 1575
        assert plan["backbone"]["bp"] == 6000 - 1575 - 250

    def test_product_and_byproduct_sites(self, plan):
        assert plan["product"]["site_pair"] == ["attB1", "attB2"]
        assert plan["byproduct"]["site_pair"] == ["attP1", "attP2"]

    def test_pairing_is_one_to_one_and_two_to_two(self, plan):
        """The classic Gateway failure is a construct whose sites pair
        1->2. Checked explicitly rather than assumed from numbering."""
        got = [(p["num"], p["from"]["label"], p["to"]["label"],
                p["product_site"]) for p in plan["pairing"]]
        assert got == [(1, "attL1", "attR1", "attB1"),
                       (2, "attL2", "attR2", "attB2")]


class TestGatewayBP:
    def test_bp_direction(self):
        p = sc._gateway_plan("BP", PCR_B, DONOR_P)
        assert p["ok"], p["errors"]
        assert p["roles"] == {"attB": "PCR-attB", "attP": "pDONR221"}
        assert p["product"]["site_pair"] == ["attL1", "attL2"]
        assert p["byproduct"]["site_pair"] == ["attR1", "attR2"]
        assert p["cassette"]["bp"] == 700 - 25


class TestGatewayRefusals:
    """Each one is a named refusal. None of them is a silent empty answer."""

    def test_unknown_reaction(self):
        p = sc._gateway_plan("XY", ENTRY, DEST)
        assert not p["ok"]
        assert "unknown reaction" in p["errors"][0]

    def test_wrong_reaction_for_these_parts(self):
        p = sc._gateway_plan("BP", ENTRY, DEST)
        assert not p["ok"]
        assert "needs attB x attP" in p["errors"][0]

    def test_unannotated_molecule_says_what_to_do(self):
        """An unannotated vector is the normal case for a file off a
        repository. "No reaction" would be a lie; instructions are an
        answer."""
        bare = {"name": "bare.gb", "sequence": "A" * 1000, "features": []}
        p = sc._gateway_plan("LR", bare, DEST)
        assert not p["ok"]
        assert "no annotated att sites" in p["errors"][0]
        assert "annotate" in p["errors"][0].lower()

    def test_mixed_att_kinds_are_not_guessed_at(self):
        mixed = {"name": "mix", "sequence": "A" * 1000,
                 "features": [_site("attL", 1, 0, 20),
                              _site("attR", 2, 300, 320)]}
        p = sc._gateway_plan("LR", mixed, DEST)
        assert not p["ok"]
        assert "MIXTURE" in p["errors"][0]

    def test_both_partners_the_same_kind(self):
        p = sc._gateway_plan("LR", ENTRY, dict(ENTRY, name="pENTR-2"))
        assert not p["ok"]
        assert "both molecules present attL" in p["errors"][0]

    def test_only_one_site(self):
        one = {"name": "one", "sequence": "A" * 1000,
               "features": [_site("attL", 1, 0, 20)]}
        p = sc._gateway_plan("LR", one, DEST)
        assert not p["ok"]
        assert "exactly one attL1 and one attL2" in p["errors"][0]

    def test_duplicate_site_number(self):
        dup = {"name": "dup", "sequence": "A" * 1000,
               "features": [_site("attL", 1, 0, 20),
                            _site("attL", 1, 300, 320)]}
        p = sc._gateway_plan("LR", dup, DEST)
        assert not p["ok"]
        assert "[1, 1]" in p["errors"][0]

    def test_overlapping_sites_leave_no_cassette(self):
        bad = {"name": "overlap", "sequence": "A" * 1000,
               "features": [_site("attL", 1, 0, 200),
                            _site("attL", 2, 100, 300)]}
        p = sc._gateway_plan("LR", bad, DEST)
        assert not p["ok"]
        assert "cassette" in p["errors"][0]

    def test_non_dict_molecule(self):
        p = sc._gateway_plan("LR", "not a dict", DEST)
        assert not p["ok"]
        assert "must be a dict" in p["errors"][0]


class TestGatewayWarnings:
    def test_opposite_strand_sites_do_not_warn_about_an_inversion(self):
        """Two att sites on opposite strands of ONE molecule is not an
        inversion risk, and must not be reported as one.

        This test asserted the opposite until 2026-12-06. Intramolecular
        inversion is Cre/loxP reasoning: it needs two sites of the SAME
        specificity, and Gateway's whole point is that the 1 and 2 sites
        carry DIFFERENT overlap regions and cannot recombine with each
        other. The warning was also inverted in practice — this tree's own
        `attR1 (Gateway)` / `attR2 (Gateway)` presets are both stored
        P-arm -> B-arm, while a real destination vector reads
        attR1[B..P] - ccdB - attR2[P..B], so annotating a CORRECT pDEST
        from the presets the planner's own error message tells you to
        import put the two sites on opposite strands and warned about
        every single one, while a broken tandem attR1(+)/attR2(+) vector
        passed with no warnings at all.
        """
        inv = {"name": "pENTR-inv", "sequence": "A" * 2500,
               "features": [_site("attL", 1, 0, 20),
                            _site("attL", 2, 320, 340, strand=-1)]}
        p = sc._gateway_plan("LR", inv, DEST)
        assert p["ok"]
        assert not any("inversion" in w for w in p["warnings"])
        # The strands are still reported, as data, in `pairing`.
        strands = {e["from"]["strand"] for e in p["pairing"]}
        assert strands == {1, -1}

    def test_a_backbone_marker_inside_the_cassette_arc_warns(self):
        """The groundable orientation check: the arc from site 1 to site 2
        must not be the one carrying the origin / resistance marker.

        This is the rule `_check_acceptor_vector` already uses — the arc
        with the marker is the BACKBONE — and it replaces the strand
        guess. Size is never the discriminator.
        """
        swapped = {
            "name": "pDEST-swapped", "sequence": "C" * 6000,
            "circular": True,
            "features": [
                # numbers swapped, so the 1 -> 2 arc spans the backbone
                _site("attR", 2, 0, 125), _site("attR", 1, 1700, 1825),
                {"label": "AmpR", "type": "CDS", "start": 2000,
                 "end": 2800, "strand": 1},
                {"label": "ori", "type": "rep_origin", "start": 3000,
                 "end": 3600, "strand": 1},
            ],
        }
        p = sc._gateway_plan("LR", ENTRY, swapped)
        assert p["ok"]
        assert any("origin / resistance marker" in w for w in p["warnings"]), \
            p["warnings"]

    def test_the_same_vector_annotated_correctly_warns_about_nothing(self):
        """The mirror of the test above: markers OUTSIDE the 1 -> 2 arc."""
        good = {
            "name": "pDEST-ok", "sequence": "C" * 6000, "circular": True,
            "features": [
                _site("attR", 1, 0, 125), _site("attR", 2, 1700, 1825),
                {"label": "AmpR", "type": "CDS", "start": 2000,
                 "end": 2800, "strand": 1},
                {"label": "ori", "type": "rep_origin", "start": 3000,
                 "end": 3600, "strand": 1},
            ],
        }
        assert sc._gateway_plan("LR", ENTRY, good)["warnings"] == []

    def test_a_clean_plan_warns_about_nothing(self):
        assert sc._gateway_plan("LR", ENTRY, DEST)["warnings"] == []


class TestGatewayEmitsNoInventedDNA:
    """THE load-bearing class. This planner must not return sequence its
    inputs did not contain, because the att sequences needed to build a
    real product junction are not in this tree. If a later change starts
    emitting product DNA, these fail."""

    @pytest.fixture
    def plan(self):
        return sc._gateway_plan("LR", ENTRY, DEST)

    def test_sequence_simulation_is_declared_unavailable(self, plan):
        assert plan["sequence_simulation"]["available"] is False
        assert plan["sequence_simulation"]["reason"]

    def test_no_product_sequence_key_anywhere(self, plan):
        def walk(obj, path=""):
            if isinstance(obj, dict):
                for k, v in obj.items():
                    assert "product_seq" not in str(k), f"{path}.{k}"
                    walk(v, f"{path}.{k}")
            elif isinstance(obj, list):
                for i, v in enumerate(obj):
                    walk(v, f"{path}[{i}]")
        walk(plan)

    def test_product_bp_is_absent_not_estimated(self, plan):
        """An estimate would be read as a measurement. The honest shape is
        the exact partial figure plus the reason the total is unknown."""
        assert "bp" not in plan["product"]
        assert "bp_excluding_junctions" in plan["product"]
        assert plan["product"]["bp_unknown_because"]

    def test_no_long_dna_string_absent_from_the_inputs(self, plan):
        """Catches an invented att sequence appearing anywhere in the
        output, however it is labelled."""
        inputs = (ENTRY["sequence"] + DEST["sequence"]).upper()
        found: list = []

        def walk(obj):
            if isinstance(obj, str):
                s = obj.upper()
                if len(s) >= 12 and set(s) <= set("ACGTN"):
                    if s not in inputs:
                        found.append(obj)
            elif isinstance(obj, dict):
                for v in obj.values():
                    walk(v)
            elif isinstance(obj, list):
                for v in obj:
                    walk(v)
        walk(plan)
        assert not found, f"output carries DNA the inputs did not: {found}"

    def test_frame_is_never_certified(self, plan):
        """The junction's base contribution is unknown, so an end-to-end
        frame claim would be an invention. The cassette's own figures are
        still reported — they are real."""
        assert plan["frame"]["certified"] is False
        assert plan["frame"]["reason"]
        assert plan["frame"]["cassette_bp"] == 300
        assert plan["frame"]["cassette_bp_mod_3"] == 0

    def test_the_tree_still_carries_only_attR_presets(self):
        """A drift guard on the sourcing story this feature's scope rests
        on. If attB/attP/attL presets are later EXTRACTED from a public
        record (the sanctioned route), this test should be updated in the
        same commit that makes `product_seq` computable."""
        import splicecraft_presets as presets
        gateway = sorted(
            r["name"] for r in presets._preset_features()
            if "gateway" in str(r.get("name", "")).lower())
        assert gateway == ["attR1 (Gateway)", "attR2 (Gateway)"], gateway


class TestGatewayEndpoint:
    def _call(self, payload):
        fn, _w = sc._state._AGENT_HANDLERS["plan-gateway"]
        return fn(None, payload)

    def test_registered_read_only(self):
        assert "plan-gateway" in sc._state._AGENT_HANDLERS
        assert sc._state._AGENT_HANDLERS["plan-gateway"][1] is False

    def test_happy_path(self):
        out = self._call({"reaction": "LR", "molecules": [ENTRY, DEST]})
        assert out["ok"] is True
        assert out["cassette"]["bp"] == 300
        assert out["sequence_simulation"]["available"] is False

    @pytest.mark.parametrize("body,status,needle", [
        ({"molecules": [ENTRY, DEST]},                   400, "reaction"),
        ({"reaction": "LR", "molecules": [ENTRY]},        400, "exactly two"),
        ({"reaction": "LR", "molecules": [ENTRY, DEST, DEST]},
                                                         400, "exactly two"),
        ({"reaction": "LR", "molecules": "nope"},        400, "list"),
        ({"reaction": "LR",
          "molecules": [{"sequence": "ACGQ"}, DEST]},    400, "non-IUPAC"),
        ({"reaction": "LR",
          "molecules": [{"name": "x"}, DEST]},           400, "sequence"),
        ({"reaction": "LR",
          "molecules": [{"sequence": "ACGT", "features": "bad"}, DEST]},
                                                         400, "features"),
    ])
    def test_bad_input(self, body, status, needle):
        out = self._call(body)
        b, s = out if isinstance(out, tuple) else (out, 200)
        assert s == status, out
        assert needle in b["error"]

    def test_a_well_formed_but_impossible_reaction_is_422(self):
        out = self._call({"reaction": "BP", "molecules": [ENTRY, DEST]})
        b, s = out
        assert s == 422
        assert b["ok"] is False
        assert b["errors"]

    def test_unknown_entry_is_404(self):
        out = self._call({"reaction": "LR",
                          "molecules": [{"entry": "no-such-plasmid"}, DEST]})
        b, s = out
        assert s == 404
        assert "molecules[0]" in b["error"]


class TestGatewayAuditRegressions:
    """Audit 2026-11-27, same degenerate-input sweep."""

    def test_a_molecule_with_no_dna_is_refused(self):
        """The cassette bounds check was `if total and not (...)`, so a
        molecule with an empty sequence skipped it and the planner
        reported a 300 bp cassette out of a record holding no DNA."""
        empty = dict(ENTRY, sequence="")
        p = sc._gateway_plan("LR", empty, DEST)
        assert p["ok"] is False
        assert "no sequence" in p["errors"][0]

    def test_sites_beyond_the_sequence_are_refused(self):
        short = dict(ENTRY, sequence="A" * 50)
        p = sc._gateway_plan("LR", short, DEST)
        assert p["ok"] is False

    def test_cassette_span_refuses_a_zero_total(self):
        sites = sc._gateway_sites(ENTRY["features"])
        assert sc._gateway_cassette_span(sites, 0, circular=True)[0] is None
        assert sc._gateway_cassette_span(sites, -1, circular=True)[0] is None

    def test_reaction_name_is_normalised(self):
        for name in ("lr", "  LR  ", "Lr"):
            assert sc._gateway_plan(name, ENTRY, DEST)["ok"] is True

    def test_none_inputs_do_not_raise(self):
        for args in ((None, ENTRY, DEST), ("LR", None, None),
                     ("LR", {}, {}), ("LR", ENTRY, "nope")):
            p = sc._gateway_plan(*args)
            assert p["ok"] is False
            assert p["errors"]


class TestGatewayAudit20261206:
    """Faults found by probing the planner against its own presets and
    against a circular molecule whose cassette crosses bp 0."""

    def test_the_cassette_follows_the_numbering_not_the_coordinates(self):
        """On a circular pDEST whose ccdB stuffer crosses bp 0, the dropout
        is the stuffer and the backbone is the rest.

        `_gateway_cassette_span` used to take `sites[0].end .. sites[1].start`
        after a coordinate sort, which is the 1 -> 2 span only while site 1
        happens to sit at the lower coordinate. With attR1 at [3800, 3925)
        and attR2 at [500, 625) the sort put attR2 first, and the planner
        returned `ok: True` reporting the 3,175 bp AmpR/ori BACKBONE as the
        dropout and the 575 bp stuffer as the backbone — the two halves of
        the answer exchanged, with no warning.
        """
        wrap = {"name": "pDEST-wrap", "sequence": "C" * 4000,
                "circular": True,
                "features": [_site("attR", 1, 3800, 3925),
                             _site("attR", 2, 500, 625)]}
        p = sc._gateway_plan("LR", ENTRY, wrap)
        assert p["ok"], p["errors"]
        # ccdB really is 3925..4000 + 0..500 = 575 bp.
        assert p["backbone"]["dropout_bp"] == 575
        assert p["backbone"]["bp"] == 3175
        assert p["backbone"]["dropout_wraps_origin"] is True

    def test_a_reversed_linear_product_is_refused(self):
        """attB2 — insert — attB1 is swapped PCR primers, and it used to
        plan as a normal forward transfer (`ok: True`, no warnings)."""
        rev = {"name": "PCR-reversed", "sequence": "G" * 900,
               "circular": False,
               "features": [_site("attB", 2, 0, 25),
                            _site("attB", 1, 700, 725)]}
        p = sc._gateway_plan("BP", rev, DONOR_P)
        assert p["ok"] is False
        assert any("UPSTREAM" in e for e in p["errors"]), p["errors"]

    def test_prose_about_att_sites_is_not_an_att_site(self):
        """A ccdB CDS whose /note mentions the sites it sits between used
        to register as a phantom attR1 covering the whole stuffer."""
        feats = [{"label": "ccdB", "type": "CDS", "start": 100, "end": 400,
                  "strand": 1,
                  "note": "lethal gene, located between attR1 and attR2"}]
        assert sc._gateway_sites(feats) == []

    def test_a_note_naming_exactly_one_site_still_counts(self):
        """The fallback is narrowed, not removed."""
        feats = [{"note": "Gateway recombination site attR1",
                  "start": 0, "end": 125, "strand": 1}]
        got = sc._gateway_sites(feats)
        assert [(s["kind"], s["num"]) for s in got] == [("attR", 1)]

    def test_multisite_att_sites_are_refused_by_name(self):
        """att3/4/5 fall outside the `[12]` regex, so a MultiSite construct
        used to arrive as 'no annotated att sites' — a request to annotate
        what was already annotated."""
        multi = {"name": "pENTR-L4R1", "sequence": "A" * 2500,
                 "circular": True,
                 "features": [_site("attL", 4, 0, 20),
                              _site("attL", 1, 320, 340)]}
        p = sc._gateway_plan("LR", multi, DEST)
        assert p["ok"] is False
        assert any("MultiSite" in e for e in p["errors"]), p["errors"]

    def test_overlapping_sites_are_refused_on_a_circle_too(self):
        """Every pair of sites on a circle has a 1 -> 2 arc, including a
        pair that overlaps — whose arc is the long way round."""
        bad = {"name": "overlap", "sequence": "A" * 1000, "circular": True,
               "features": [_site("attL", 1, 0, 200),
                            _site("attL", 2, 100, 300)]}
        p = sc._gateway_plan("LR", bad, DEST)
        assert p["ok"] is False
        assert any("OVERLAP" in e for e in p["errors"]), p["errors"]

    def test_a_wrapping_att_site_cannot_inflate_the_backbone(self):
        """`end - start` is negative for a site crossing bp 0, which made
        `backbone_bp` larger than the molecule."""
        wrap_site = {"name": "pDEST-site-wrap", "sequence": "C" * 4000,
                     "circular": True,
                     "features": [_site("attR", 1, 3950, 75),
                                  _site("attR", 2, 1700, 1825)]}
        p = sc._gateway_plan("LR", ENTRY, wrap_site)
        if p["ok"]:
            assert p["backbone"]["bp"] <= 4000
            assert p["backbone"]["bp"] >= 0


class TestGatewayAudit20261206b:
    """Second pass: defects introduced by the FIRST pass's own fixes.
    Found by an external reviewer re-reading the fix diff."""

    def test_a_reverse_complemented_entry_clone_transfers_its_insert(self):
        """A plasmid saved reverse-complemented is routine, and its cassette
        is still the insert — not the backbone.

        The first fix reverse-complemented the cassette SEQUENCE when both
        att sites read on the minus strand but left the TRAVERSAL pointing
        forward, so `site1.end -> site2.start` ran the long way round and
        returned the 2,160 bp KanR/ori backbone as the cassette — and the
        backbone-marker check then warned that the sites were swapped.
        """
        rc_entry = {
            "name": "pENTR-rc", "sequence": "A" * 2500, "circular": True,
            "features": [
                {"label": "KanR", "type": "CDS", "start": 0, "end": 1000,
                 "strand": -1},
                {"label": "ori", "type": "rep_origin", "start": 1000,
                 "end": 2160, "strand": -1},
                _site("attL", 2, 2160, 2180, strand=-1),
                {"label": "GFP", "type": "CDS", "start": 2180, "end": 2480,
                 "strand": -1},
                _site("attL", 1, 2480, 2500, strand=-1),
            ],
        }
        p = sc._gateway_plan("LR", rc_entry, DEST)
        assert p["ok"], p["errors"]
        assert (p["cassette"]["start"], p["cassette"]["end"]) == (2180, 2480)
        assert p["cassette"]["bp"] == 300
        assert p["warnings"] == []

    def test_a_reverse_complemented_linear_amplicon_is_not_swapped_primers(
            self):
        """attB2 at the 5' end is only "swapped primers" when the sites read
        on the PLUS strand; on a minus-strand amplicon it is correct."""
        rc_lin = {
            "name": "PCR-rc", "sequence": "A" * 350, "circular": False,
            "features": [_site("attB", 2, 0, 25, strand=-1),
                         _site("attB", 1, 325, 350, strand=-1)],
        }
        p = sc._gateway_plan("BP", rc_lin, DONOR_P)
        assert p["ok"], p["errors"]
        assert (p["cassette"]["start"], p["cassette"]["end"]) == (25, 325)

    def test_plus_strand_swapped_primers_are_still_refused(self):
        """The guard the test above must not have loosened."""
        p = sc._gateway_plan("BP", {
            "name": "PCR-swapped", "sequence": "G" * 900, "circular": False,
            "features": [_site("attB", 2, 0, 25),
                         _site("attB", 1, 700, 725)]}, DONOR_P)
        assert p["ok"] is False
        assert any("UPSTREAM" in e for e in p["errors"])

    def test_prose_cannot_make_a_two_site_vector_multisite(self):
        """The MultiSite scan re-read raw `/note` prose unconditionally, so
        it reintroduced the phantom-site bug `_gateway_tokens` had just been
        written to kill — two functions later."""
        for note in ("Standard 2-site vector (not MultiSite attL3/attL4)",
                     "this is not a MultiSite attL3 vector"):
            entry = {
                "name": "pENTR-2site", "sequence": "A" * 2500,
                "circular": True,
                "features": [_site("attL", 1, 0, 20),
                             _site("attL", 2, 320, 340),
                             {"label": "blurb", "type": "misc_feature",
                              "start": 500, "end": 600, "strand": 1,
                              "note": note}],
            }
            p = sc._gateway_plan("LR", entry, DEST)
            assert p["ok"], (note, p["errors"])

    def test_a_real_multisite_label_is_still_refused(self):
        p = sc._gateway_plan("LR", {
            "name": "pENTR-L4R1", "sequence": "A" * 2500, "circular": True,
            "features": [_site("attL", 4, 0, 20),
                         _site("attL", 1, 320, 340)]}, DEST)
        assert p["ok"] is False
        assert any("MultiSite" in e for e in p["errors"])

    def test_a_feature_labelled_att1_is_never_read_as_multisite(self):
        """Identity-first: a labelled site's own note is never consulted."""
        # Imported from the sibling, not `sc`: this is an internal helper and
        # the hub's re-export surface is byte-pinned by
        # `tests/public_surface_baseline.json`.
        import splicecraft_cloning as _cl
        f = {"label": "attL1", "start": 0, "end": 20, "strand": 1,
             "note": "sits near attL3 in the parent construct"}
        assert _cl._gateway_multisite_labels([f]) == []
        assert [(s["kind"], s["num"]) for s in sc._gateway_sites([f])] == [
            ("attL", 1)]


class TestGatewayAudit20261207:
    """Third audit pass — the planner's door, reached from the agent API.

    `plan-gateway`'s inline `molecules[].features` form hands **raw user
    JSON** to `_gateway_plan`; the endpoint filters it to `isinstance(f,
    dict)` and validates nothing inside. So every coordinate and every
    strand in these tests is a shape a browser form or a hand-written
    payload really posts, and each one used to be answered confidently.
    """

    # ── A strand is read, not assumed ────────────────────────────────────
    def test_a_minus_strand_spelled_as_a_string_is_still_minus(self):
        """`strand: "-1"` is what `JSON.stringify` of a form field posts.

        Read as +1, a reverse-complement-stored entry clone transfers its
        own BACKBONE: the two halves of the answer swap places. That is the
        same misread as issue #34 — an unexpected strand spelling coerced
        to forward — in a second subsystem.
        """
        flipped = {
            "name": "pENTR-rc", "sequence": "A" * 2500, "circular": True,
            "features": [_site("attL", 1, 320, 340, strand=-1),
                         _site("attL", 2, 0, 20, strand=-1)],
        }
        as_str = {
            **flipped,
            "features": [_site("attL", 1, 320, 340, strand="-1"),
                         _site("attL", 2, 0, 20, strand="-1")],
        }
        a = sc._gateway_plan("LR", flipped, DEST)
        b = sc._gateway_plan("LR", as_str, DEST)
        assert a["ok"] is True and b["ok"] is True
        # Same molecule, so the same cassette — whichever way its strand
        # was spelled.
        assert a["cassette"] == b["cassette"]
        assert b["cassette"]["bp"] == 300        # 20 -> 320, not the rest
        # ...and the correct annotation is not accused of being swapped.
        assert b["warnings"] == a["warnings"]

    def test_an_arrowless_att_site_is_reported_arrowless(self):
        """`strand: 0` is a real value — the arrowless features the cloning
        simulators themselves emit. Laundering it into +1 reports an
        orientation the annotation does not claim."""
        mol = {
            "name": "pENTR-flat", "sequence": "A" * 2500, "circular": True,
            "features": [_site("attL", 1, 0, 20, strand=0),
                         _site("attL", 2, 320, 340, strand=0)],
        }
        p = sc._gateway_plan("LR", mol, DEST)
        assert p["ok"] is True
        strands = {e["from"]["strand"] for e in p["pairing"]}
        assert strands == {0}, f"arrowless reported as {strands}"

    # ── A coordinate is inside the molecule, or it is refused ────────────
    def test_an_att_site_outside_the_sequence_is_refused_not_averaged_in(self):
        """`start` beyond the molecule makes `_feat_len` NEGATIVE, which
        inflates `backbone_bp` past the vector's own length: a 4,000 bp
        destination used to report a 7,875 bp backbone and an 8,775 bp
        product, `ok: True`, no warning. Only the two INNER edges were
        bounds-checked, so site 1's start and site 2's end were free."""
        bad = {
            "name": "pDEST-broken", "sequence": "C" * 4000, "circular": True,
            "features": [_site("attR", 1, 9000, 100),
                         _site("attR", 2, 1000, 1125)],
        }
        p = sc._gateway_plan("LR", ENTRY, bad)
        assert p["ok"] is False
        assert any("outside the sequence" in e for e in p["errors"]), p["errors"]

    def test_a_negative_att_coordinate_is_refused(self):
        bad = {
            "name": "pDEST-neg", "sequence": "C" * 4000, "circular": True,
            "features": [_site("attR", 1, -900, 100),
                         _site("attR", 2, 1000, 1125)],
        }
        p = sc._gateway_plan("LR", ENTRY, bad)
        assert p["ok"] is False
        assert any("outside the sequence" in e for e in p["errors"]), p["errors"]

    def test_no_geometry_reports_a_backbone_bigger_than_its_molecule(self):
        """The property the inflation broke, asserted directly."""
        import random
        rng = random.Random(20261207)

        def _coord(total):
            """Out-of-range on purpose ~40% of the time — the whole point.
            Sampling uniformly from [-200, total+200] put a bad coordinate
            in only a few percent of draws, so this property passed on the
            pre-fix code by never reaching the shape that broke it."""
            roll = rng.random()
            if roll < 0.2:
                return total + rng.randint(1, 5000)
            if roll < 0.4:
                return -rng.randint(1, 5000)
            return rng.randint(0, total)

        for _ in range(400):
            total = rng.randint(400, 6000)
            fs = [_site("attR", 1, _coord(total), _coord(total)),
                  _site("attR", 2, _coord(total), _coord(total))]
            dest = {"name": "d", "sequence": "C" * total, "circular": True,
                    "features": fs}
            p = sc._gateway_plan("LR", ENTRY, dest)
            if not p["ok"]:
                continue
            bb = p["backbone"]
            assert 0 <= bb["bp"] <= total, (total, fs, bb)
            assert 0 <= bb["dropout_bp"] <= total, (total, fs, bb)
            assert bb["bp"] + bb["dropout_bp"] <= total, (total, fs, bb)

    def test_a_zero_length_att_site_is_refused(self):
        """An att site is 25-125 bp. A feature with `start == end` is a
        broken annotation, and the planner used to transfer a confident
        cassette measured from its edge."""
        bad = {
            "name": "pDEST-zero", "sequence": "C" * 4000, "circular": True,
            "features": [_site("attR", 1, 500, 500),
                         _site("attR", 2, 1000, 1125)],
        }
        p = sc._gateway_plan("LR", ENTRY, bad)
        assert p["ok"] is False
        assert any("no DNA" in e or "zero" in e.lower() for e in p["errors"]), \
            p["errors"]

    def test_a_site_that_wraps_the_origin_is_still_allowed(self):
        """The bounds check must not refuse the legitimate wrap: a site
        crossing bp 0 has `end < start` and both edges inside [0, total]."""
        ok_wrap = {
            "name": "pDEST-wrap", "sequence": "C" * 4000, "circular": True,
            "features": [_site("attR", 1, 3950, 50),
                         _site("attR", 2, 1000, 1125)],
        }
        p = sc._gateway_plan("LR", ENTRY, ok_wrap)
        assert p["ok"] is True, p["errors"]
        assert p["backbone"]["bp"] <= 4000
