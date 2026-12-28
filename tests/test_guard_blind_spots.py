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
    "assemble-expression-cassette",
    "initiation-model",
    "list-cis-elements",
    "ot2-analyze",
    "ot2-compile",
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
