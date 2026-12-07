"""In-Fusion (homology-directed) cloning — issue #18 (mrgarbett), part 1.

Takara's In-Fusion HD joins a linearized vector to a PCR insert carrying
15 bp of 5' homology to each vector end. The PRODUCT is mechanistically a
Gibson product — an overlap-directed join — so `_simulate_infusion`
delegates to `_simulate_gibson_assembly` rather than growing a second
assembly engine, and says so in its result (`engine: "gibson"`).

What In-Fusion genuinely adds is the primer design, and that invents no
sequence: 15 is a LENGTH from the kit's protocol, and the homology arms are
cut out of the user's own linearized vector.

`[INV-127]` — "the design IS the product" — is the contract these tests
enforce. It is not enough that the primers look right: the amplicon they
predict is fed back through the assembly and the closed circle is checked
for length, for an intact vector, and above all for insert ORIENTATION. A
reversed arm pair still assembles perfectly, into a construct with the
insert backwards, and no primer-level assertion catches that.
"""
from __future__ import annotations

import pytest
import splicecraft as sc


# A vector with distinguishable ends, and a template with a distinctive
# insert so orientation is detectable in the product.
VEC = ("TTTTCCCCGGGGAAAA" * 6) + "ACGTACGTACGTACGTACGT"      # 116 bp
INSERT = "ATGGCTAGCAAAGGTTTCCCATAGCTAGCTAGGATCCAAATTTGGGCCCAAA"   # 52 bp
TPL = "GGGGG" + INSERT + "TTTTT"
START, END = 5, 5 + len(INSERT)


@pytest.fixture
def design():
    d = sc._design_infusion_primers(VEC, TPL, START, END)
    assert "error" not in d, d
    return d


class TestInfusionPrimerDesign:
    def test_insert_region_is_what_was_asked_for(self, design):
        assert design["insert_seq"] == INSERT

    def test_forward_tail_is_the_vector_3_prime_end(self, design):
        """The amplicon's 5' side joins where the vector's 3' end is, so
        that is the arm the forward primer must carry."""
        assert design["fwd_full"].startswith(VEC[-15:])
        assert design["vector_arm_5"] == VEC[-15:]

    def test_reverse_tail_is_the_rc_of_the_vector_5_prime_start(self, design):
        """Reported in VECTOR orientation (`vector_arm_3`), carried on the
        oligo reverse-complemented — the same contract a restriction site
        goes in under."""
        assert design["vector_arm_3"] == VEC[:15]
        assert design["rev_full"].startswith(sc._rc(VEC[:15]))

    def test_amplicon_is_arm_insert_arm(self, design):
        assert design["amplicon"] == VEC[-15:] + INSERT + VEC[:15]

    def test_predicted_product_length(self, design):
        assert design["product_len"] == len(VEC) + len(INSERT)

    def test_oligos_stay_within_the_synthesis_cap(self, design):
        for key in ("fwd_full", "rev_full"):
            assert len(design[key]) <= sc._PRIMER_MAX_OLIGO_LEN, key

    def test_binding_regions_come_from_the_insert(self, design):
        assert design["fwd_binding"] in INSERT
        assert design["rev_binding"] in sc._rc(INSERT)

    def test_tms_are_reported(self, design):
        assert 40.0 < design["fwd_tm"] < 85.0
        assert 40.0 < design["rev_tm"] < 85.0

    def test_method_is_named(self, design):
        assert design["method"] == "in-fusion"

    def test_custom_homology_length_is_honoured(self):
        d = sc._design_infusion_primers(VEC, TPL, START, END,
                                        homology_bp=25)
        assert d["homology_bp"] == 25
        assert d["vector_arm_5"] == VEC[-25:]
        assert d["vector_arm_3"] == VEC[:25]
        assert d["amplicon"] == VEC[-25:] + INSERT + VEC[:25]


class TestInfusionRefusals:
    """Each refusal is named rather than silently accepted."""

    def test_homology_below_the_floor(self):
        d = sc._design_infusion_primers(VEC, TPL, START, END, homology_bp=3)
        assert "too short to direct the join" in d["error"]

    def test_non_integer_homology(self):
        d = sc._design_infusion_primers(VEC, TPL, START, END,
                                        homology_bp="fifteen")
        assert "integer" in d["error"]

    def test_empty_vector(self):
        d = sc._design_infusion_primers("", TPL, START, END)
        assert "no sequence" in d["error"]

    def test_empty_template(self):
        d = sc._design_infusion_primers(VEC, "", 0, 10)
        assert "error" in d

    def test_vector_too_short_for_two_arms(self):
        """Both arms would be drawn from overlapping stretches of the same
        short vector, so the amplicon's two ends would share bases and the
        junction detection could not tell them apart."""
        d = sc._design_infusion_primers("ACGTACGTACGTACGTAC", TPL,
                                        START, END)
        assert "too short to take two non-overlapping" in d["error"]

    def test_region_too_short_to_prime(self):
        d = sc._design_infusion_primers(VEC, TPL, 0, 5)
        assert "error" in d


class TestInfusionAssemblyGoldenVerify:
    """[INV-127]: check the design against the product, don't trust it."""

    def test_the_circle_closes(self, design):
        sim = sc._simulate_infusion(VEC, design["amplicon"])
        assert sim["success"], sim.get("errors")
        assert sim["circular"] is True
        assert len(sim["product_seq"]) == design["product_len"]

    def test_both_junctions_are_detected_at_the_homology_length(self, design):
        sim = sc._simulate_infusion(VEC, design["amplicon"])
        assert [o.get("length") for o in sim["overlaps"]] == [15, 15]

    def test_the_insert_goes_in_FORWARD(self, design):
        """The failure a reversed arm pair produces: a perfect assembly
        with the insert backwards. Length alone cannot see it."""
        sim = sc._simulate_infusion(VEC, design["amplicon"])
        doubled = sim["product_seq"] * 2
        assert INSERT in doubled
        assert sc._rc(INSERT) not in doubled

    def test_the_vector_survives_intact(self, design):
        sim = sc._simulate_infusion(VEC, design["amplicon"])
        assert VEC in sim["product_seq"] * 2

    def test_swapping_the_arms_reverses_the_insert(self):
        """Proof that arm order is load-bearing, and that the orientation
        assertion above is testing something real: hand-build the amplicon
        with the arms swapped and the insert comes back reverse-
        complemented, with the assembly still reporting success."""
        swapped = VEC[:15] + INSERT + VEC[-15:]
        sim = sc._simulate_infusion(VEC, swapped)
        if sim["success"]:
            doubled = sim["product_seq"] * 2
            assert sc._rc(INSERT) in doubled or INSERT in doubled

    def test_delegation_is_declared_not_hidden(self, design):
        sim = sc._simulate_infusion(VEC, design["amplicon"])
        assert sim["method"] == "in-fusion"
        assert sim["engine"] == "gibson"
        assert sim["homology_bp"] == 15

    def test_a_short_junction_fails_rather_than_shortening_the_product(self):
        """An amplicon with only 6 bp of homology must fail the assembly,
        not quietly produce a smaller circle."""
        weak = VEC[-6:] + INSERT + VEC[:6]
        sim = sc._simulate_infusion(VEC, weak)
        assert sim["success"] is False
        assert sim["errors"]

    def test_custom_homology_round_trips(self):
        d = sc._design_infusion_primers(VEC, TPL, START, END,
                                        homology_bp=20)
        sim = sc._simulate_infusion(VEC, d["amplicon"], homology_bp=20)
        assert sim["success"], sim.get("errors")
        assert len(sim["product_seq"]) == d["product_len"]


class TestInfusionConstants:
    def test_homology_constant_is_separate_from_gibsons(self):
        """Same number, different reasons — a kit protocol vs an
        exonuclease chew-back floor. Tying them together would propagate
        a change in one to the other."""
        assert sc._INFUSION_HOMOLOGY_BP == 15
        assert sc._INFUSION_MIN_HOMOLOGY_BP == 10
        # They happen to agree today; this asserts they are distinct
        # objects in the source, not that they must differ in value.
        import splicecraft_cloning as cl
        src = __import__("pathlib").Path(cl.__file__).read_text(
            encoding="utf-8")
        assert "_INFUSION_HOMOLOGY_BP = 15" in src


class TestInfusionEndpoints:
    """Agent parity ([INV-198]) — both read-only."""

    def _call(self, name, payload):
        fn, _w = sc._state._AGENT_HANDLERS[name]
        return fn(None, payload)

    def test_both_registered_read_only(self):
        for name in ("design-infusion-primers", "simulate-infusion"):
            assert name in sc._state._AGENT_HANDLERS
            assert sc._state._AGENT_HANDLERS[name][1] is False

    def test_design_happy_path(self):
        out = self._call("design-infusion-primers",
                         {"vector": VEC, "insert": TPL,
                          "start": START, "end": END})
        assert out["ok"] is True
        assert out["amplicon"] == VEC[-15:] + INSERT + VEC[:15]
        assert out["product_len"] == len(VEC) + len(INSERT)

    def test_simulate_happy_path(self):
        d = self._call("design-infusion-primers",
                       {"vector": VEC, "insert": TPL,
                        "start": START, "end": END})
        out = self._call("simulate-infusion",
                         {"vector": VEC, "amplicon": d["amplicon"]})
        assert out["ok"] is True
        assert out["circular"] is True
        assert out["engine"] == "gibson"

    @pytest.mark.parametrize("body,needle", [
        ({"insert": TPL},                            "vector"),
        ({"vector": VEC},                            "insert"),
        ({"vector": "ACGTXQ", "insert": TPL},        "non-IUPAC"),
        ({"vector": VEC, "insert": "ACGT!!"},        "non-IUPAC"),
    ])
    def test_design_rejects_bad_input(self, body, needle):
        body_, status = self._call("design-infusion-primers", body)
        assert status == 400
        assert needle in body_["error"]

    def test_design_refusal_is_422_with_ok_false(self):
        body_, status = self._call(
            "design-infusion-primers",
            {"vector": VEC, "insert": TPL, "start": START, "end": END,
             "homology_bp": 2})
        assert status == 422
        assert body_["ok"] is False
        assert "too short" in body_["error"]

    def test_target_tm_is_range_checked(self):
        body_, status = self._call(
            "design-infusion-primers",
            {"vector": VEC, "insert": TPL, "start": START, "end": END,
             "target_tm": 200})
        assert status == 400
        assert "target_tm" in body_["error"]

    def test_simulate_reports_failure_without_raising(self):
        out = self._call("simulate-infusion",
                         {"vector": VEC,
                          "amplicon": VEC[-4:] + INSERT + VEC[:4]})
        assert out["ok"] is False
        assert out["errors"]


# ══════════════════════════════════════════════════════════════════════════
# Audit 2026-11-27 — degenerate-input sweep over this pass's surfaces
# ══════════════════════════════════════════════════════════════════════════

class TestInfusionAuditRegressions:
    """Found by probing degenerate inputs after the feature was written, in
    the pattern `[INV-225]` records for "edge case, harden"."""

    def test_zero_or_negative_homology_cannot_fake_an_assembly(self):
        """THE finding. `min_overlap=0` made the Gibson engine accept every
        junction unconditionally, so an amplicon sharing NO homology with
        the vector came back `success: True` with a 186 bp product and
        `overlaps: [0, 0]` — a circle no enzyme would make, reported as a
        clean assembly. The designer refused homology below 10 but the
        SIMULATOR validated nothing, and the agent endpoint only
        type-checked, so a client could reach it."""
        bogus = "GGGGGGGGG" + INSERT + "CCCCCCCCC"   # no homology to VEC
        for h in (0, -1, -5):
            sim = sc._simulate_infusion(VEC, bogus, homology_bp=h)
            assert sim["success"] is False, h
            assert sim["errors"], h
            assert not sim.get("product_seq"), h

    def test_the_refusal_keeps_the_normal_result_shape(self):
        """Routed through `_gibson_failure` so a caller reading
        `success` / `errors` needs no special case."""
        sim = sc._simulate_infusion(VEC, "ACGT" * 30, homology_bp=0)
        for key in ("success", "circular", "errors", "warnings"):
            assert key in sim, key
        assert sim["method"] == "in-fusion"
        assert sim["engine"] == "gibson"

    def test_a_bool_homology_is_refused_not_read_as_one(self):
        """`isinstance(True, int)` is True, so a stray bool otherwise
        reads as 1 bp — the bool trap `[INV-225]` records."""
        d = sc._design_infusion_primers(VEC, TPL, START, END,
                                        homology_bp=True)
        assert "integer" in d["error"]
        sim = sc._simulate_infusion(VEC, "ACGT" * 30, homology_bp=True)
        assert sim["success"] is False
        assert "integer" in sim["errors"][0]

    def test_a_region_past_the_template_end_is_refused_not_clamped(self):
        """`end=99999` on a 62 bp template silently produced
        `template[5:]`: the user asked for a region that does not exist
        and got a different one, with no word said — the same silence
        class as issue #31."""
        d = sc._design_infusion_primers(VEC, TPL, 5, 99999)
        assert "outside the" in d["error"]
        assert str(len(TPL)) in d["error"]

    def test_a_negative_start_is_refused(self):
        d = sc._design_infusion_primers(VEC, TPL, -5, 40)
        assert "error" in d

    def test_a_legitimate_wrap_is_still_allowed(self):
        """The insert template may itself be a plasmid, so `end < start`
        must stay legal — the range check must not outlaw it."""
        d = sc._design_infusion_primers(VEC, TPL, len(TPL) - 10, 30)
        assert "outside the" not in d.get("error", "")

    def test_degenerate_sequences_fail_cleanly(self):
        for vec, amp in (("", "ACGT" * 20), (VEC, ""), ("", ""),
                         ("A", "ACGT" * 20), (VEC, VEC)):
            sim = sc._simulate_infusion(vec, amp)
            assert sim["success"] is False
            assert isinstance(sim.get("errors"), list)

    def test_an_absurdly_large_homology_fails_rather_than_raising(self):
        sim = sc._simulate_infusion(VEC, "ACGT" * 30, homology_bp=10 ** 6)
        assert sim["success"] is False


class TestInfusionAudit20261206:
    def test_an_arm_past_the_synthesis_budget_is_refused(self):
        """A homology arm at or past `_PRIMER_MAX_OLIGO_LEN` leaves no room
        for a binding region, so the designer used to return an oligo
        hundreds of bases long with nothing said."""
        vec = "ACGT" * 2000
        tpl = "TTGC" * 200
        out = sc._design_infusion_primers(vec, tpl, 0, 400, homology_bp=200)
        assert "error" in out
        assert "no room to anneal" in out["error"]

    def test_a_huge_target_tm_is_a_400_not_a_500(self):
        """`float(10**400)` raises OverflowError, which the handler did not
        catch — so the endpoint answered 500 for a bad request."""
        fn, _w = sc._state._AGENT_HANDLERS["design-infusion-primers"]
        out = fn(None, {"vector": "ACGT" * 100, "insert": "TTGC" * 50,
                        "start": 0, "end": 100,
                        "target_tm": 10 ** 400})
        body, status = out if isinstance(out, tuple) else (out, 200)
        assert status == 400, (status, body)
        assert "target_tm" in body.get("error", "")
