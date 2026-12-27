"""test_selector_refusals — a read that is handed a molecule selector it does
not implement must REFUSE, never answer about the canvas (2026-12-27,
``[INV-251]``).

``[INV-230]`` gave ten reads an ``entry`` parameter and made the dispatcher
refuse that key everywhere else, because "a read endpoint echoes no
``ignored`` list, so a dropped ``entry`` would have answered about the canvas
and read as an answer about the entry". That reasoning is right and it was
applied to one key and one branch: ``_agent_unread_routing_keys`` — the guard
that refuses a routing key the handler provably never reads — ran under
``if write:``. So ``collection``, already in ``_AGENT_DANGEROUS_PARAMS``, was
a 400 on a write and silence on a read; and ``name`` / ``id`` / ``sequence``,
the three spellings a caller reaches for before learning ``entry``, were in
that set at all.

Measured on a live server before the fix: ``find-sequence``,
``predict-transcript``, ``span-contains`` and ``multi-align`` each took a
payload naming a 2500 bp library entry and answered about the 1000 bp canvas,
HTTP 200. The failure is the one the whole agentic side-door programme exists
to kill — a well-formed request, a 200, and an answer about something else.

What these pin:

* a routing key a read never reads is a 400 that NAMES it, the same as on a
  write, and the message does not claim "nothing was changed" at a read;
* ``find-sequence`` and ``predict-transcript`` implement ``entry`` for real —
  the answer is about the entry, carries the basis stamp, and obeys every
  ``[INV-230]`` rule (404 naming an unknown key, ``collection`` alone is a
  400, an inert value names nothing);
* an inert selector (``null`` / ``""`` / ``[]`` / ``false``) still passes, so
  this cannot repeat the 2026-09-25 mistake that broke ~120 write endpoints.
"""
from __future__ import annotations

import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

import splicecraft as sc
import splicecraft_agent as _sa

COLL = "Bench"
CANVAS_NAME = "canvas molecule"
ENTRY_NAME = "shelf molecule"
ENTRY_ID = "shelf-1"

# The four reads the live probe caught. `find-sequence` / `predict-transcript`
# gained `entry`; `span-contains` / `multi-align` only gained the refusal.
CAUGHT = ("find-sequence", "predict-transcript", "span-contains", "multi-align")
SELECTORS = ("name", "id", "sequence")

_FILL = "CTGACG"


def _filler(n: int) -> str:
    return (_FILL * (n // len(_FILL) + 1))[:n]


def _molecule(total: int, cds_start: int, n_codons: int, sites, tag: str):
    """A circular record with a promoter / CDS / terminator and a known number
    of EcoRI sites, so an answer about the WRONG molecule is visible in the
    hit count AND in the CDS label."""
    seq = _filler(cds_start) + "ATG" + "GCT" * n_codons + "TAA"
    seq += _filler(total - len(seq))
    for p in sites:
        seq = seq[:p] + "GAATTC" + seq[p + 6:]
    assert len(seq) == total
    assert seq.count("GAATTC") == len(sites)
    cds_len = 3 * (n_codons + 2)
    rec = SeqRecord(Seq(seq), id=f"mol{tag}", name=f"mol{tag}",
                    annotations={"molecule_type": "DNA", "topology": "circular"})
    for kind, s, e in (("promoter", cds_start - 70, cds_start - 20),
                       ("CDS", cds_start, cds_start + cds_len),
                       ("terminator", cds_start + cds_len + 30,
                        cds_start + cds_len + 80)):
        rec.features.append(SeqFeature(
            FeatureLocation(s, e, strand=1), type=kind,
            qualifiers={"label": [f"{kind[:4].lower()}{tag}"]}))
    return rec


def _canvas():
    return _molecule(1000, 120, 98, [700], "A")


def _entry():
    return _molecule(2500, 1100, 198, [300, 900, 2000, 2300], "B")


class _App:
    """A canvas holding MOLECULE-A. Nothing else: a read handed a selector
    must refuse or answer about the entry, and must never marshal to the UI."""

    _unsaved = False

    def __init__(self, rec):
        self._current_record = rec

    def call_from_thread(self, fn, *a, **k):   # pragma: no cover - unused
        raise AssertionError("a read must not marshal to the UI thread")


@pytest.fixture()
def bench():
    canvas, entry = _canvas(), _entry()
    sc._save_collections([{"name": COLL, "plasmids": [
        {"id": ENTRY_ID, "name": ENTRY_NAME, "size": len(entry.seq),
         "gb_text": sc._record_to_gb_text(entry)}]}])
    sc._activate_collection(COLL)
    return _App(canvas), canvas, entry


def _body(endpoint: str) -> dict:
    """The minimum each endpoint needs to get as far as answering."""
    return {
        "find-sequence": {"query": "GAATTC"},
        "predict-transcript": {"include_sequences": False},
        "span-contains": {"outer": {"start": 1900, "end": 2400},
                          "inner": {"bp": 2000}},
        "multi-align": {"targets": [{"name": ENTRY_NAME}]},
    }[endpoint]


# ── the refusal ────────────────────────────────────────────────────────────

@pytest.mark.parametrize("endpoint", CAUGHT)
@pytest.mark.parametrize("key", SELECTORS)
def test_a_read_refuses_a_selector_it_never_reads(bench, endpoint, key):
    """The headline. Before [INV-251] every one of these was a 200 describing
    the canvas while the body named a 2500 bp entry."""
    app, _canvas_rec, entry = bench
    value = str(entry.seq) if key == "sequence" else ENTRY_NAME
    body, status = sc._agent_invoke(app, endpoint, dict(_body(endpoint),
                                                        **{key: value}))
    assert status == 400, (endpoint, key, status, body)
    assert body["unsupported"] == [key], (endpoint, key, body)
    assert key in body["error"]


@pytest.mark.parametrize("endpoint", ("span-contains", "multi-align"))
def test_collection_is_refused_on_a_read_exactly_as_on_a_write(bench, endpoint):
    """`collection` was ALREADY in `_AGENT_DANGEROUS_PARAMS`, so the same key
    on the same payload was a 400 on a write and silence on a read. That
    asymmetry was the whole bug, in one key."""
    app, _c, _e = bench
    body, status = sc._agent_invoke(app, endpoint,
                                    dict(_body(endpoint), collection=COLL))
    assert status == 400, (endpoint, status, body)
    assert body["unsupported"] == ["collection"]


def test_the_read_refusal_does_not_claim_nothing_was_changed(bench):
    """A read changes nothing whatever it does, so "Nothing was changed" is
    not the reason to care; the reason is that the answer would have been
    about the wrong molecule. The write wording stays as it was."""
    app, _c, _e = bench
    read, status = sc._agent_invoke(app, "find-sequence",
                                    {"query": "GAATTC", "name": ENTRY_NAME})
    assert status == 400
    assert "Nothing was changed" not in read["error"]
    assert "read as an answer about what you named" in read["error"]

    write, status = sc._agent_invoke(app, "golden-gate-assemble",
                                     {"name": ENTRY_NAME})
    assert status == 400
    assert "Nothing was changed." in write["error"]


@pytest.mark.parametrize("inert", [None, "", [], {}, False])
@pytest.mark.parametrize("key", SELECTORS)
def test_an_inert_selector_names_nothing_and_is_not_an_error(bench, key, inert):
    """A typed client fills every field it knows and is not using. Refusing
    those broke ~120 write endpoints in 2026-09; this must not repeat it."""
    app, _c, _e = bench
    body, status = sc._agent_invoke(app, "find-sequence",
                                    {"query": "GAATTC", key: inert})
    assert status == 200, (key, inert, body)
    assert body["n_hits"] == 1, "the canvas answer, which is what was asked for"


# ── the capability that makes the refusal fair ─────────────────────────────

def test_find_sequence_answers_about_the_named_entry(bench):
    app, _c, _e = bench
    canvas, _ = sc._agent_invoke(app, "find-sequence", {"query": "GAATTC"})
    assert canvas["n_hits"] == 1 and [h["start"] for h in canvas["hits"]] == [700]

    out, status = sc._agent_invoke(app, "find-sequence",
                                   {"query": "GAATTC", "entry": ENTRY_NAME})
    assert status == 200, out
    assert out["n_hits"] == 4
    assert [h["start"] for h in out["hits"]] == [300, 900, 2000, 2300]
    assert (out["entry"], out["collection"]) == (ENTRY_NAME, COLL)


def test_predict_transcript_answers_about_the_named_entry(bench):
    app, _c, _e = bench
    canvas, _ = sc._agent_invoke(app, "predict-transcript",
                                 {"include_sequences": False})
    assert canvas["unit"]["cds"] == "cdsA"

    out, status = sc._agent_invoke(app, "predict-transcript",
                                   {"include_sequences": False,
                                    "entry": ENTRY_NAME})
    assert status == 200, out
    assert out["unit"]["cds"] == "cdsB"
    assert len(out["cds"]["protein"]) == 199
    assert (out["entry"], out["collection"]) == (ENTRY_NAME, COLL)


def test_the_entry_reads_leave_the_canvas_alone(bench):
    """Independence: the whole point is answering without reseating a canvas
    a running GUI also owns."""
    app, canvas_rec, _e = bench
    before = str(canvas_rec.seq)
    # Assert the reads SUCCEEDED first. Without this the test passes on a
    # tree where `entry` is refused outright: nothing ran, so of course the
    # canvas is untouched. That is the vacuous-pass trap [INV-230] hit.
    out, status = sc._agent_invoke(app, "find-sequence",
                                   {"query": "GAATTC", "entry": ENTRY_NAME})
    assert status == 200 and out["n_hits"] == 4, (status, out)
    out, status = sc._agent_invoke(app, "predict-transcript",
                                   {"include_sequences": False,
                                    "entry": ENTRY_NAME})
    assert status == 200 and out["unit"]["cds"] == "cdsB", (status, out)
    assert app._current_record is canvas_rec
    assert str(app._current_record.seq) == before


@pytest.mark.parametrize("endpoint", ("find-sequence", "predict-transcript"))
def test_the_new_members_obey_the_inv_230_rules(bench, endpoint):
    app, _c, _e = bench
    out, status = sc._agent_invoke(app, endpoint,
                                   dict(_body(endpoint), entry="no such key"))
    assert status == 404 and "no such key" in out["error"]

    out, status = sc._agent_invoke(app, endpoint,
                                   dict(_body(endpoint), collection=COLL))
    assert status == 400, out
    assert "collection" in out["error"]


def test_both_new_members_are_in_the_entry_capable_set():
    """The dispatcher refuses `entry` on anything outside this set, so an
    endpoint that grows the parameter without joining it is unreachable."""
    assert {"find-sequence", "predict-transcript"} <= set(
        _sa._AGENT_ENTRY_PARAM_ENDPOINTS)
    for name in ("find-sequence", "predict-transcript"):
        _fn, write = sc._state._AGENT_HANDLERS[name]
        assert write is False, f"{name} writes; `entry` is a read parameter"


def test_the_three_spellings_are_classed_as_routing_keys():
    """Without this the guard above has nothing to fire on."""
    assert {"name", "id", "sequence"} <= set(_sa._AGENT_DANGEROUS_PARAMS)
