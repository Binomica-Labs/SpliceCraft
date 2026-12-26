"""[INV-247] — the Golden Gate pair must agree about a part's TOPOLOGY, and
`new-plasmid` must not silently drop the topology spelling it answers with.

Found while verifying PR #38 (an agent-skill "rough spots" page) against a live
1.3.27 `--agent` session: the page documented `part_circular` as a PREVIEW
concern, and it turned out to be exactly that — the save path never read it.

Four defects, one shape ("two halves disagreeing" / SC-D silent-ok):

  1. `golden-gate-assemble` neither honoured NOR refused `part_circular`. It
     was absent from the endpoint's allow-list, absent from
     `_AGENT_DANGEROUS_PARAMS`, never passed to `_simulate_golden_gate`, and
     the endpoint builds no `ignored` echo — so the key produced ZERO signal
     and the part was re-read as LINEAR on the way to the library. Measured on
     a live session: `simulate-golden-gate` refused the design as ambiguous
     (`ok: false`) and `golden-gate-assemble`, handed the SAME payload, saved
     it `ok: true`. That is [INV-127] ("the design IS the product") inverted:
     the preview is the thing that refuses and the save is the thing that
     builds.
  2. `simulate-golden-gate` reported an HONOURED `part_circular` in `ignored`
     — the response contradicting the topology it had just acted on.
  3. Any OTHER endpoint silently swallowed `part_circular` (a routing/selection
     param by `_agent_reject_dangerous_unknowns`' own definition).
  4. `new-plasmid` answers `{"topology": "circular"|"linear"}` but only ACCEPTED
     `circular: bool`; a caller round-tripping the response built a LINEAR
     plasmid and saw the key only in `ignored`.

Every test here was seen RED on the pre-fix tree (the project's
prove-it-fails-on-old-code rule) — 1/2/3 on the shared-parser commit, 4 on the
`topology`-alias commit.
"""
import pytest

import splicecraft as sc
import splicecraft_agent as sca


# --- fixtures -------------------------------------------------------------
# A part flanked by two inward BsaI sites. BsaI is GGTCTC(1/5): the top-strand
# cut falls 1 nt past the site, so a 4-nt overhang needs a 1-bp spacer between
# site and overhang. Read as a LINEAR fragment this releases exactly one body
# (AATG->GCTT); read as a CIRCLE the same bases release TWO, which is the
# ambiguity `part_circular` exists to declare.
S, RS = "GGTCTC", "GAGACC"
INSERT = "ACGTTGCAAGGCTTACCGGTAACCTGACTGCAAGTTCCAGGTTACGATCGATTGCA"
BACKBONE = ("TTGACCAGTTCCGGAATTCGGATCCAAGCTTGCATGCCTGCAGGTCGACTCTAGAG"
            "GATCCCCGGGTACCGAGCTCGAATTCACTGGCCGTCGTTTTACAACGTCGTGACTG"
            "GGAAAACCCTGGCGTTACCCAACTTAATCGCCTTGCAGCACATCCCCCTTTCGCCA"
            "GCTGGCGTAATAGCGAAGAGGCCCGCA")

PART = S + "A" + "AATG" + INSERT + "GCTT" + "A" + RS
VECTOR = S + "A" + "GCTT" + BACKBONE + "AATG" + "A" + RS


def _body(resp):
    """Handlers return either a dict or (dict, status)."""
    return resp[0] if isinstance(resp, tuple) else resp


def _status(resp):
    return resp[1] if isinstance(resp, tuple) else 200


# --- 1. the preview and the save must not disagree ------------------------
def test_assemble_honours_part_circular_like_the_preview():
    """THE bug: the preview refuses a circular part as ambiguous; the save,
    given the same payload, used to build it anyway."""
    payload = {"parts": [PART], "vector": VECTOR, "enzyme": "BsaI",
               "part_circular": [True]}

    preview = _body(sca._h_simulate_golden_gate(None, dict(payload)))
    assert preview.get("ok") is False, (
        "precondition: a circular part releasing two bodies must be refused "
        "by the preview")
    errors = " ".join((preview.get("result") or {}).get("errors") or [])
    assert "circular" in errors.lower() and "two" in errors.lower(), errors

    # Pre-fix this returned ok:true and SAVED a product.
    saved = sc._h_golden_gate_assemble(None, dict(payload))
    assert _status(saved) == 422, (
        f"the save must refuse what the preview refused, got "
        f"{_status(saved)}: {str(_body(saved))[:300]}")
    assert not _body(saved).get("ok")


def test_assemble_and_preview_agree_when_part_is_linear():
    """The fix must not break the working path: with the topology omitted (or
    declared linear) both halves still close the circle."""
    for extra in ({}, {"part_circular": [False]}):
        payload = {"parts": [PART], "vector": VECTOR, "enzyme": "BsaI", **extra}
        preview = _body(sca._h_simulate_golden_gate(None, dict(payload)))
        assert preview.get("ok") is True, (
            f"{extra} should still assemble: "
            f"{(preview.get('result') or {}).get('errors')}")


def test_preview_and_save_parse_part_circular_through_one_helper():
    """Structural guard: the parse lived in the preview ALONE, which is WHY
    the save could disagree. Both must route through the shared helper."""
    import inspect
    prev = inspect.getsource(sca._h_simulate_golden_gate)
    save = inspect.getsource(sc._h_golden_gate_assemble)
    for name, src in (("simulate-golden-gate", prev),
                      ("golden-gate-assemble", save)):
        assert "_agent_gg_part_circular" in src, (
            f"{name} must parse part_circular through the shared helper, "
            f"not its own copy")
    # and the save must actually hand it to the assembler
    assert "part_circular=part_circ" in save, (
        "golden-gate-assemble parses the topology but never passes it on")


# --- 2. an honoured key must not be reported as ignored -------------------
def test_honoured_part_circular_is_not_listed_as_ignored():
    resp = _body(sca._h_simulate_golden_gate(
        None, {"parts": [PART], "vector": VECTOR, "enzyme": "BsaI",
               "part_circular": [True]}))
    assert "part_circular" not in (resp.get("ignored") or []), (
        "the response acted on part_circular and then reported it ignored")


# --- 3. elsewhere it must fail loud, not vanish ---------------------------
def test_part_circular_is_a_dangerous_param():
    """It changes WHAT the digest releases, so an endpoint that doesn't
    implement it must refuse it rather than drop it."""
    assert "part_circular" in sca._AGENT_DANGEROUS_PARAMS
    err = sca._agent_reject_dangerous_unknowns(
        {"part_circular": [True]}, {"parts", "vector"})
    assert err is not None and err[1] == 400
    # ...but an endpoint that DOES implement it is unaffected
    assert sca._agent_reject_dangerous_unknowns(
        {"part_circular": [True]},
        {"parts", "vector", "part_circular"}) is None


def test_part_circular_scalar_is_refused_not_coerced():
    """A bare `true` is the spelling an agent reaches for first (PR #38
    documented exactly that). It must 400, naming the real shape."""
    resp = sca._h_simulate_golden_gate(
        None, {"parts": [PART], "vector": VECTOR, "part_circular": True})
    assert _status(resp) == 400
    assert "list of booleans" in str(_body(resp).get("error"))


def test_part_circular_length_must_match_parts():
    resp = sca._h_simulate_golden_gate(
        None, {"parts": [PART], "vector": VECTOR,
               "part_circular": [True, False]})
    assert _status(resp) == 400
    assert "one per part" in str(_body(resp).get("error"))


# --- 4. new-plasmid must accept the spelling it answers with ---------------
@pytest.mark.parametrize("payload,expected", [
    ({"topology": "circular"}, "circular"),
    ({"topology": "linear"}, "linear"),
    ({"topology": "CIRCULAR"}, "circular"),
    ({"circular": True}, "circular"),
    ({}, "linear"),
])
def test_new_plasmid_accepts_topology_spelling(monkeypatch, payload, expected):
    """Pre-fix, `{"topology": "circular"}` built a LINEAR plasmid and only
    surfaced the key in `ignored`."""
    app = _FakeApp()
    body = _body(sc._h_new_plasmid(
        app, {"name": "topo probe", "sequence": "ATGC" * 40, **payload}))
    assert body.get("topology") == expected, body
    assert "topology" not in (body.get("ignored") or [])


def test_new_plasmid_refuses_contradictory_topology():
    """Two keys that disagree are not silently resolved."""
    resp = sc._h_new_plasmid(
        _FakeApp(), {"name": "clash", "sequence": "ATGC" * 40,
                     "circular": True, "topology": "linear"})
    assert _status(resp) == 400
    assert "not both" in str(_body(resp).get("error"))


def test_new_plasmid_refuses_unknown_topology():
    resp = sc._h_new_plasmid(
        _FakeApp(), {"name": "bogus", "sequence": "ATGC" * 40,
                     "topology": "supercoiled"})
    assert _status(resp) == 400
    assert "circular" in str(_body(resp).get("error"))


# --- hardening: edge cases on the shared parser ----------------------------
@pytest.mark.parametrize("value", [
    {},                      # dict, not a list
    "true",                  # the string form
    "[true]",                # JSON-ish string
    1,                       # bare int
    True,                    # the scalar PR #38 prescribed
])
def test_part_circular_rejects_non_list_shapes(value):
    resp = sca._h_simulate_golden_gate(
        None, {"parts": [PART], "vector": VECTOR, "part_circular": value})
    assert _status(resp) == 400, f"{value!r} should 400, got {_body(resp)}"


def test_part_circular_accepts_a_tuple_like_a_list():
    """A tuple cannot arrive over JSON, but the parser takes one for in-process
    callers — `isinstance(raw, (list, tuple))`, deliberately, as before the
    refactor. Pinned so a tidy-up doesn't narrow it to `list` and break them."""
    resp = _body(sca._h_simulate_golden_gate(
        None, {"parts": [PART], "vector": VECTOR, "enzyme": "BsaI",
               "part_circular": (True,)}))
    assert resp.get("ok") is False
    assert "circular" in " ".join(
        (resp.get("result") or {}).get("errors") or []).lower()


@pytest.mark.parametrize("value,expect_ok", [
    ([1], False),            # 1 coerces to True -> circular -> refused
    ([0], True),             # 0 coerces to False -> linear -> assembles
    (["yes"], False),
    (["no"], True),
    (["true"], False),
    (["false"], True),
])
def test_part_circular_accepts_the_usual_bool_spellings(value, expect_ok):
    """`_coerce_bool`'s spellings, so shell-built JSON behaves. The POINT is
    that `[0]`/`["no"]` must mean LINEAR, not truthy-nonempty-string."""
    resp = _body(sca._h_simulate_golden_gate(
        None, {"parts": [PART], "vector": VECTOR, "enzyme": "BsaI",
               "part_circular": value}))
    assert resp.get("ok") is expect_ok, f"{value!r}: {resp.get('result')}"


@pytest.mark.parametrize("value", [[None], ["maybe"], [2], [[]]])
def test_part_circular_refuses_uncoercible_entries_by_index(value):
    resp = sca._h_simulate_golden_gate(
        None, {"parts": [PART], "vector": VECTOR, "part_circular": value})
    assert _status(resp) == 400
    assert "part_circular[0]" in str(_body(resp).get("error"))


def test_part_circular_empty_list_is_refused_by_the_length_check():
    """`_agent_routing_value_inert` excuses an EMPTY list from the
    dangerous-param gate, so the parser's length check is what catches it."""
    resp = sca._h_simulate_golden_gate(
        None, {"parts": [PART], "vector": VECTOR, "part_circular": []})
    assert _status(resp) == 400
    assert "0 entries" in str(_body(resp).get("error"))


# --- hardening: new-plasmid topology edge cases ----------------------------
@pytest.mark.parametrize("payload,expected", [
    # A typed client sends an unused optional as null / "" — that is NOT a
    # second opinion, so it must not collide with `topology`.
    ({"circular": None, "topology": "circular"}, "circular"),
    ({"circular": "", "topology": "circular"}, "circular"),
    ({"circular": None, "topology": "linear"}, "linear"),
    # An empty `topology` is likewise inert: fall back to `circular`.
    ({"topology": "", "circular": True}, "circular"),
    ({"topology": "   ", "circular": True}, "circular"),
    ({"topology": None, "circular": True}, "circular"),
    # Agreement is not a contradiction.
    ({"circular": True, "topology": "circular"}, "circular"),
    ({"circular": False, "topology": "linear"}, "linear"),
    # Whitespace / case tolerated.
    ({"topology": " Circular "}, "circular"),
])
def test_new_plasmid_topology_edge_cases(payload, expected):
    body = _body(sc._h_new_plasmid(
        _FakeApp(), {"name": "edge", "sequence": "ATGC" * 40, **payload}))
    assert body.get("topology") == expected, body


@pytest.mark.parametrize("value", [5, True, ["circular"], {"a": 1}])
def test_new_plasmid_refuses_non_string_topology(value):
    resp = sc._h_new_plasmid(
        _FakeApp(), {"name": "bad", "sequence": "ATGC" * 40,
                     "topology": value})
    assert _status(resp) == 400
    assert "topology" in str(_body(resp).get("error"))


# --- hardening: the CLASS guard, so the next pair cannot drift -------------
def test_no_preview_save_pair_drops_a_parameter():
    """[INV-247] as a standing invariant, not a one-off fix.

    For every simulate/commit pair, a payload key the PREVIEW reads must be
    either read by the save, declared in its allow-list, or reached because
    the save DELEGATES to the preview handler (what `gibson-assemble` does,
    and the shape this bug was fixed into). Anything else is a parameter that
    changes the molecule in the preview and vanishes on the way to the
    library."""
    import inspect
    import re

    pairs = [("simulate-golden-gate", "golden-gate-assemble"),
             ("simulate-gibson", "gibson-assemble"),
             ("simulate-traditional-cloning", "traditional-clone")]
    handlers = {k: v[0] for k, v in sc._state._AGENT_HANDLERS.items()}

    def keys_read(src):
        r = set(re.findall(r'payload\.get\(\s*["\']([a-z_0-9]+)["\']', src))
        r |= set(re.findall(r'["\']([a-z_0-9]+)["\']\s+in\s+payload', src))
        r |= set(re.findall(
            r'_payload_bool\(\s*payload\s*,\s*["\']([a-z_0-9]+)["\']', src))
        return r

    def declared(src):
        out = set()
        for m in re.finditer(
                r'_agent_(?:ignored_keys|reject_dangerous_unknowns)\('
                r'\s*payload\s*,\s*\{(.*?)\}', src, re.S):
            out |= set(re.findall(r'["\']([a-z_0-9]+)["\']', m.group(1)))
        return out

    problems = []
    for prev, save in pairs:
        assert prev in handlers and save in handlers, f"{prev}/{save} missing"
        psrc = inspect.getsource(handlers[prev])
        ssrc = inspect.getsource(handlers[save])
        # Delegation: the save runs the preview handler on the same payload.
        delegates = re.search(
            r"_h_" + prev.replace("-", "_") + r"\(\s*app\s*,\s*payload\s*\)",
            ssrc) is not None
        if delegates:
            continue
        covered = keys_read(ssrc) | declared(ssrc)
        for key in sorted(keys_read(psrc) - covered):
            problems.append(f"{save} drops {key!r} that {prev} reads")
    assert not problems, "preview/save parameter drift:\n  " + "\n  ".join(
        problems)


class _FakeApp:
    """Minimal stand-in: `new-plasmid` only needs the dirty guard to pass and
    a thread hop that runs inline. Nothing under test is stubbed — the record
    is built by the real `NewPlasmidModal._build_record`."""
    _current_record = None
    _dirty = False
    _record_load_counter = 0

    def call_from_thread(self, fn, *a, **kw):
        return fn(*a, **kw)

    def _push_undo(self):
        pass

    def _apply_record(self, rec, clear_undo=False):
        self._current_record = rec
