"""test_guard_blind_spots — an endpoint the routing-key guard cannot READ is
an endpoint the routing-key guard does not PROTECT (2026-12-27, ``[INV-251]``
follow-up audit).

``[INV-251]`` ungated `_agent_unread_routing_keys` so a read refuses a
selector it never reads, and added ``name`` / ``id`` / ``sequence`` to the
dangerous set. Both halves run off `_agent_payload_keys`, the AST walk that
works out which payload keys a handler can read — and that walk answers
``None`` for anything it cannot account for, which the dispatcher treats as
"not checked". Fail-open is the right default for a static analysis of a
running request. It is the wrong thing to leave UNMEASURED: at the time of
the fix twenty endpoints answered ``None``, and six of them could route to a
stored molecule or the canvas, so the fix did not reach them at all.

Measured before this audit, with the [INV-251] fix already in:

===========================  =========================================
``digest {"name": …}``       200, digested the CANVAS
``check-primer``             200, checked against the CANVAS
``check-primer-pair``        200, checked against the CANVAS
``find-orfs {"name": …}``    200, the CANVAS — and this one already
                             implements `entry`, so the right spelling
                             worked and the near-miss did not
``update-feature``           a WRITE; every routing key silently dropped
``make-l0-part-from-fragment`` a WRITE reading `collection` / `bin`
===========================  =========================================

Four handler-side causes, each one construct: a ``payload`` REBIND
(``{**payload, …}``), a lookup under a key held in a variable, a membership
test over a loop constant, and a helper handed the payload with its key list.
The walk now reads the last three; the first is refused outright by
``test_no_agent_handler_rebinds_its_payload``, because a handler that
rebinds its payload cannot be analysed by any means and loses its guard
silently.

What these pin, in order of what they are worth:

* **every endpoint that can route to a stored molecule or the canvas has an
  establishable key set** — the invariant the six breaches above violated;
* the endpoints that remain unreadable are a NAMED list that touches no
  routing machinery at all, so a new one is a decision, not an accident;
* the walk never refuses a key a handler does read (the only direction in
  which a wider analysis could hurt a real caller);
* each new resolution rule, and the case where it must still answer unknown.
"""
from __future__ import annotations

import ast
import inspect
import textwrap

import pytest

import splicecraft as sc
import splicecraft_agent as _sa
from splicecraft_agent import _pair_first

# Machinery a handler touches only if the molecule it acts on is CHOSEN rather
# than passed in whole. `_agent_target_record` is the `entry` resolver itself.
_ROUTING_MACHINERY = (
    "_current_record", "_load_collections", "_agent_resolve_library_entry",
    "_active_collection", "_load_library", "_agent_scan_library_for_key",
    "_agent_target_record", "_load_parts_bin", "_active_parts_bin",
)

# Endpoints whose payload keys cannot be established. Every one takes its
# subject as an argument — a sequence, a plan, a parts list — so there is no
# "where" for a dropped key to change. Shrinking this list is progress;
# GROWING it means a new endpoint lost its guard, which is what this pins.
UNGUARDABLE = frozenset({
    # `assemble-expression-cassette` left this list on 2026-12-28
    # ([INV-254]): the walk now resolves `for key in _CASSETTE_ELEMENTS:`
    # against module globals, so it and `save-cassette` — which calls it,
    # and which chooses the collection it writes to — are both analysable.
    "initiation-model",
    "list-cis-elements",
    "ot2-analyze",
    "ot2-compile",
    # `ot2-deck-map` ([INV-253]) joins its five siblings here for the one
    # reason they are all here: `_agent_ot2_plan(payload)` returns the payload
    # ITSELF when there is no `plan` key, because a plan's fields may be sent
    # at the top level — so any key can be a plan field and no walk can say
    # otherwise. It renders a deck from the plan it is handed and chooses no
    # molecule, so there is no "where" for a dropped key to change.
    "ot2-deck-map",
    "ot2-normalize",
    "ot2-position-check",
    "ot2-run",
    "regulettuce-calibration",
    "scan-splice-sites",
    "splice-model",
    "update-feature-library",
})


def _source(fn) -> str:
    try:
        return inspect.getsource(inspect.unwrap(fn))
    except (OSError, TypeError):            # pragma: no cover - never hit
        return ""


def _unguardable() -> set:
    return {name for name, (fn, _w) in sc._state._AGENT_HANDLERS.items()
            if _sa._agent_payload_keys(fn) is None}


# ── the invariant ──────────────────────────────────────────────────────────

def test_every_routing_endpoint_can_be_guarded():
    """An endpoint that CHOOSES which molecule it acts on must be readable by
    the key-set walk, or the routing-key guard skips it entirely and a
    selector it ignores comes back as a 200 about something else."""
    breaches = []
    for name, (fn, write) in sorted(sc._state._AGENT_HANDLERS.items()):
        if _sa._agent_payload_keys(fn) is not None:
            continue
        touched = [m for m in _ROUTING_MACHINERY if m in _source(fn)]
        if touched:
            breaches.append(f"{name} ({'write' if write else 'read'}) "
                            f"routes via {', '.join(touched)}")
    assert not breaches, (
        "endpoint(s) that pick their own target but cannot be guarded:\n  "
        + "\n  ".join(breaches))


def test_the_unguardable_endpoints_are_a_known_list():
    """A new handler that defeats the walk must be a decision somebody took,
    not a gap nobody saw. Fix the handler, or add it here with a reason."""
    live = _unguardable()
    assert live == set(UNGUARDABLE), (
        f"unexpectedly unguardable: {sorted(live - set(UNGUARDABLE))}\n"
        f"now guardable (remove from UNGUARDABLE): "
        f"{sorted(set(UNGUARDABLE) - live)}")


def test_no_endpoint_is_refused_a_key_it_reads():
    """The one direction a wider analysis could hurt a real caller: a 400 for
    a key the handler genuinely consumes."""
    wrong = []
    for name, (fn, _w) in sc._state._AGENT_HANDLERS.items():
        keys = _sa._agent_payload_keys(fn)
        if keys is None:
            continue
        for key in sorted(_sa._AGENT_DANGEROUS_PARAMS):
            if key in keys and _sa._agent_unread_routing_keys(fn, {key: "x"}):
                wrong.append(f"{name} reads {key!r} and would be refused it")
    assert not wrong, "\n".join(wrong)


def test_no_agent_handler_rebinds_its_payload():
    """`payload = {**payload, …}` makes a handler unanalysable by ANY means —
    the name no longer refers to what the caller sent. `digest` and
    `check-primer` both did it to default a topology from the loaded record,
    and both lost their guard for it. Pass a default down instead."""
    offenders = []
    for name, (fn, _w) in sorted(sc._state._AGENT_HANDLERS.items()):
        raw = _source(fn)
        if not raw:
            continue
        try:
            fdef = ast.parse(textwrap.dedent(raw)).body[0]
        except SyntaxError:                 # pragma: no cover - never hit
            continue
        args = getattr(fdef, "args", None)
        if args is None or len(args.posonlyargs + args.args) < 2:
            continue
        pname = (args.posonlyargs + args.args)[1].arg
        for node in ast.walk(fdef):
            if (isinstance(node, ast.Name) and node.id == pname
                    and isinstance(node.ctx, ast.Store)):
                offenders.append(f"{name} rebinds {pname!r} "
                                 f"(line {node.lineno} of the handler)")
    assert not offenders, "\n".join(offenders)


# ── the six that were breached, end to end ─────────────────────────────────

class _App:
    _unsaved = False

    def __init__(self, rec):
        self._current_record = rec

    def call_from_thread(self, fn, *a, **k):   # pragma: no cover - unused
        raise AssertionError("a read must not marshal to the UI thread")


_PRIMER_F = "ACGTACGTACGTACGTACGT"
_PRIMER_R = "TGCATGCATGCATGCATGCA"

# Bodies that reach the handler; the guard runs before it either way.
_WAS_BREACHED = {
    "digest": {"enzymes": ["EcoRI"]},
    "check-primer": {"primer": _PRIMER_F},
    "check-primer-pair": {"forward_primer": _PRIMER_F,
                          "reverse_primer": _PRIMER_R},
    "find-orfs": {"min_aa": 30},
}


@pytest.fixture()
def canvas():
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
    rec = SeqRecord(Seq("ATGAAAGAATTCAAATAG" * 40), id="canvas",
                    name="canvas", annotations={"topology": "circular"})
    return _App(rec)


@pytest.mark.parametrize("endpoint", sorted(_WAS_BREACHED))
@pytest.mark.parametrize("key", ("name", "id"))
def test_the_breached_endpoints_now_refuse_a_molecule_selector(
        canvas, endpoint, key):
    body, status = sc._agent_invoke(
        canvas, endpoint, dict(_WAS_BREACHED[endpoint], **{key: "pSomething"}))
    assert status == 400, (endpoint, key, status, body)
    assert body["unsupported"] == [key], (endpoint, key, body)
    assert key in body["error"]


def test_digest_still_takes_the_sequence_it_does_read():
    """`sequence` is in the dangerous set AND is digest's own input. The guard
    fires only on a key the handler provably never reads, so this must pass —
    refusing it would be the mirror-image bug."""
    app = _App(None)
    body, status = sc._agent_invoke(
        app, "digest", {"sequence": "GAATTCAAAAGAATTC", "enzymes": ["EcoRI"],
                        "circular": False})
    assert status == 200, body
    assert body["n_cuts"] == 2, body


def test_the_selector_synonyms_are_classed_as_routing_keys():
    """`name` / `id` / `sequence` were the three a caller reaches for first,
    not the only three."""
    assert {"plasmid", "plasmid_name", "molecule", "construct", "record",
            "dna", "entry_name", "entry_id", "from_collection",
            "to_collection"} <= set(_sa._AGENT_DANGEROUS_PARAMS)


# ── the walk's new resolution rules, and where they must still give up ─────

_TABLE = {"forward": ("fwd_primer", "forward_primer"),
          "reverse": ("rev_primer", "reverse_primer")}
_FLAT = ("alpha", "beta")


def _h_table_lookup(app, payload):
    for role in ("forward", "reverse"):
        keys = _TABLE[role]
        _pair_first(payload, keys)


def _h_tuple_unpack_loop(app, payload):
    for role, _other in (("forward", 1), ("reverse", 2)):
        _pair_first(payload, _TABLE[role])


def _h_membership_over_loop(app, payload):
    for k in ("alpha", "beta"):
        if k in payload:
            return k


def _h_flat_global(app, payload):
    _pair_first(payload, _FLAT)


def _h_unresolvable_position(app, payload):
    # The SECOND position is not constant, so `other` must stay unknown even
    # though `role` beside it is resolvable.
    for role, other in (("forward", "a"), ("reverse", str(1))):
        _pair_first(payload, _TABLE[role])
        payload.get(other)


def _h_name_bound_twice(app, payload):
    keys = _TABLE["forward"]
    keys = payload.get("whatever") or ()
    _pair_first(payload, keys)


@pytest.mark.parametrize("fn,expected", [
    (_h_table_lookup,
     {"fwd_primer", "forward_primer", "rev_primer", "reverse_primer"}),
    (_h_tuple_unpack_loop,
     {"fwd_primer", "forward_primer", "rev_primer", "reverse_primer"}),
    (_h_membership_over_loop, {"alpha", "beta"}),
    (_h_flat_global, {"alpha", "beta"}),
])
def test_the_walk_resolves_the_shapes_the_handlers_use(fn, expected):
    """Each is the UNION over everything the index can select — wider than any
    single pass, which is the safe direction: a wider accepted-key set can
    only under-refuse, never refuse a key the handler does read."""
    assert _sa._agent_payload_keys(fn) == frozenset(expected)


@pytest.mark.parametrize("fn", [_h_unresolvable_position, _h_name_bound_twice])
def test_the_walk_still_gives_up_when_it_must(fn):
    """Fail-open on anything not provably constant. A narrower answer than the
    truth is the one outcome that would refuse a real caller's key."""
    assert _sa._agent_payload_keys(fn) is None


# ── the module-level loop-constant rule ([INV-254]) ──────────────────────────

def test_a_module_level_constant_loop_resolves():
    """`for key in _CASSETTE_ELEMENTS:` is as constant as an inline literal.

    Counting only the literal form left `assemble-expression-cassette`
    unknown, and that propagated: `save-cassette` CALLS it, so it inherited
    the blind spot while choosing the collection it writes to — a write with
    no routing-key guard at all.
    """
    import splicecraft_cassette as cas
    keys = _sa._agent_payload_keys(
        sc._state._AGENT_HANDLERS["assemble-expression-cassette"][0])
    assert keys is not None, (
        "the module-level loop-constant rule has stopped resolving")
    # Every element name the constant holds must be in the accepted set.
    assert set(cas._CASSETTE_ELEMENTS) <= keys, (
        f"resolved, but missing {sorted(set(cas._CASSETTE_ELEMENTS) - keys)}")


def test_the_rule_only_fires_on_an_all_string_collection():
    """A computed or mixed collection must stay UNKNOWN rather than be
    guessed — widening is safe only while every member really is a key."""
    import ast as _ast
    src = inspect.getsource(_sa._payload_keys_of)
    tree = _ast.parse(textwrap.dedent(src))
    found = any(
        isinstance(n, _ast.Call)
        and isinstance(n.func, _ast.Name) and n.func.id == "all"
        for n in _ast.walk(tree))
    assert found, (
        "the all-strings check is what keeps a mixed collection unknown; "
        "without it the walk would accept a tuple of anything as key names")


# ── the keyed-reader rule ([INV-256]) ────────────────────────────────────────

# Imported as a BARE name, the way the handlers call it: the walk reads
# `up.func` as a Name, so `_sa._ot2_opt_float(...)` is a different shape and
# stays unknown on the attribute alone.
from splicecraft_agent import _ot2_opt_float      # noqa: E402


def _h_via_keyed_reader(app, payload):
    """The shape `ot2-cherrypick` uses: an optional-number helper whose
    SECOND argument is the one key it reads."""
    _ot2_opt_float(payload, "volume", None)
    return payload.get("src")


def _h_keyed_reader_with_a_computed_key(app, payload):
    for suffix in ("a", "b"):
        _ot2_opt_float(payload, "vol_" + suffix, None)


def test_a_keyed_reader_resolves_to_the_key_it_is_given():
    """`_ot2_opt_float(payload, "volume", …)` reads `payload["volume"]` and
    nothing else, but the walk could only see that by recursing INTO it,
    where the non-constant `key` made it answer None. That cost
    `ot2-cherrypick` its routing-key guard though it picks the collection it
    cherry-picks from."""
    assert _sa._agent_payload_keys(_h_via_keyed_reader) == frozenset(
        {"volume", "src"})


def test_a_keyed_reader_with_a_non_constant_key_stays_unknown():
    """Fail-open, same as every other rule: only a constant resolves."""
    assert _sa._agent_payload_keys(_h_keyed_reader_with_a_computed_key) is None


def test_every_keyed_reader_really_reads_only_its_key_argument():
    """The rule's whole soundness condition. A helper in this set that ALSO
    read a fixed key of its own would under-report that key, and the
    dispatcher would refuse a key the handler genuinely consumes."""
    import ast as _ast
    for name in sorted(_sa._PAYLOAD_KEYED_READERS):
        fn = getattr(_sa, name)
        tree = _ast.parse(textwrap.dedent(inspect.getsource(fn)))
        fdef = tree.body[0]
        assert isinstance(fdef, (_ast.FunctionDef, _ast.AsyncFunctionDef))
        params = [a.arg for a in fdef.args.args]
        assert len(params) >= 2, (name, params)
        payload_arg, key_arg = params[0], params[1]
        for node in _ast.walk(fdef):
            # Every subscript / `.get(…)` of the payload parameter must be
            # keyed by the key PARAMETER, never by a literal of its own.
            target = None
            if (isinstance(node, _ast.Subscript)
                    and isinstance(node.value, _ast.Name)
                    and node.value.id == payload_arg):
                target = node.slice
            elif (isinstance(node, _ast.Call)
                  and isinstance(node.func, _ast.Attribute)
                  and node.func.attr in ("get", "pop")
                  and isinstance(node.func.value, _ast.Name)
                  and node.func.value.id == payload_arg and node.args):
                target = node.args[0]
            if target is None:
                continue
            assert isinstance(target, _ast.Name) and target.id == key_arg, (
                f"{name} reads a payload key that is not its `{key_arg}` "
                f"argument — it cannot be a keyed reader, because the walk "
                f"would credit it with only the caller's constant")
