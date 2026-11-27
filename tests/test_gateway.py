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
    def test_opposite_strand_sites_warn_with_the_consequence(self):
        """Sites facing opposite ways recombine into an INVERSION of the
        intervening DNA rather than transferring it. A warning that does
        not say that is not worth printing."""
        inv = {"name": "pENTR-inv", "sequence": "A" * 2500,
               "features": [_site("attL", 1, 0, 20),
                            _site("attL", 2, 320, 340, strand=-1)]}
        p = sc._gateway_plan("LR", inv, DEST)
        assert p["ok"]
        assert any("inversion" in w for w in p["warnings"])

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
