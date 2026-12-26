"""splicecraft_cloning — construction simulation (Phase D, layer L3).

The "simulate the real steps" construction helpers ([INV-127]): identify PCR
products (`_insilico_pcr_amplicons`), build real amplicons
(`_simulate_primed_amplicon`), assemble real cloned plasmids via
digest+ligation (`_simulate_cloned_plasmid`), the pUPD2 backbone stub, overhang
fusion, the Commercial-SaaS `.dna` history serialisation, and the **Gibson assembly
simulator** ([INV-85/86]): `_simulate_gibson_assembly` + its `_gibson_*` helpers
(overlap detect, body-length validate, product build, feature shift + origin-wrap
merge) and `_gibson_record_from_result`; plus the **traditional (restriction) cloning
simulator** ([INV-127]): the ligation primitives (`_ends_compatible`/`_ligate_fragments`
/`_close_circular`) and the cut-paste sims (`_simulate_traditional_cloning`(`_multi`),
`_classify_junction`, `_annotate_scars_on_product`, `_rc_fragment`,
`_label_disrupted_split_features`), with the fragment-prep that feeds them
(`_make_synthetic_fragment`, `_excise_pcr_insert`, `_excise_fragment_pair`,
`_enzyme_is_type_iis`); and the **Golden-Braid (BsaI Type IIS) fragment scrub**
([INV-127]): `_scrub_gb_design` + its `_scrub_gb_*` helpers + `_assemble_scrub_amplicons_real`
+ the `_SCRUB_GB_*` constants — cures sites by splitting at each cluster into BsaI-tailed
PCR fragments that Golden-Gate reassemble into the cured plasmid (real digest+ligate,
verified); and the **Golden-Braid / MoClo domestication primer designers**:
`_design_gb_primers` (single-part domestication, with internal-Type-IIS synonymous
repair) + `_design_operon_soe_primers` (whole-operon SOE) + the grammar-position /
forbidden-site / pair-name helpers (`_grammar_position_by_type`/`_position_overhangs`/
`_tu_overhangs`, `_gb_find_forbidden_hits`, `_gb_binding_region_advisory`,
`_dom_primer_pair_names`). Extracted so the cloning modal/screen siblings can import them.
Layer L3: imports state(L0), biology(L0), codon(L2), primer(L2), dataaccess(L1),
record(L1), history(L2), logging(L0); used by the modals (L4). The enzyme catalog is
reached via `_state._all_enzymes_hook` (it reads dataaccess but stays hub-side); the GB
scrub + designers reuse primer's `_scrub_design`/binding helpers + codon's `_codon_fix_*`
(all L2, downward — neither imports cloning). Re-exported by the hub so every call site
resolves unchanged.
"""
from __future__ import annotations

import heapq as _heapq
import re
from typing import TYPE_CHECKING

if TYPE_CHECKING:  # annotation-only; the real Bio import is lazy, inside the fn
    from Bio.SeqRecord import SeqRecord

import splicecraft_state as _state
from splicecraft_biology import (
    # `_clip_spans` was dropped 2026-12-06: `_gibson_shift_features` was its
    # only caller here and it now maps exons with util's
    # `_wrap_spans_onto_circle` instead — clipping them at the product origin
    # was the [INV-237] exon-loss bug.
    _apply_local_parts,
    _digest_with_enzymes, _enzyme_cuts, _enzyme_signature, _feat_len,
    _forbidden_hit_set, _fragments_from_cuts,
    _iupac_pattern, _rc, _scan_restriction_sites, _slice_circular,
)
from splicecraft_codon import _codon_fix_mutation_positions, _codon_fix_sites  # L2
from splicecraft_primer import (   # L2 (downward; primer never imports cloning)
    _PRIMER_MAX_OLIGO_LEN, _SCRUB_DEFAULT_ENZYMES, _SCRUB_PRIMER_FOOTPRINT,
    _TM_PROFILE_DEFAULT,
    _binding_max_len, _circ_extract, _design_cloning_primers_raw,
    _mut_gc_pct, _mut_translate, _pick_binding_region,
    _primer_tm, _scrub_cluster_edits, _scrub_cluster_span, _scrub_design,
    _scrub_resolve_sites,
)
from splicecraft_dataaccess import (
    _BUILTIN_GRAMMARS, _GB_CODING_PART_TYPES, _GB_DOMESTICATION_FORBIDDEN,
    _GB_L0_ENZYME_SITE, _GB_PAD, _GB_SPACER, _get_entry_vector,
)
from splicecraft_history import (
    _CommercialSaaSHistoryNode, _coerce_int_or_zero, _history_now_str,
)
from splicecraft_logging import _log, _timed
from splicecraft_record import _gb_text_to_record, _normalize_primer_seq
from splicecraft_util import (   # L0
    _coerce_feature_strand, _feat_bounds, _feat_dict_set_spans,
    _feat_dict_spans, _feature_location_for_dict, _record_is_circular,
    _wrap_spans_onto_circle,
)


def _serialize_commercialsaas_history(root: "_CommercialSaaSHistoryNode | None"
                                  ) -> str:
    """Serialise a `_CommercialSaaSHistoryNode` back to UTF-8 XML text
    suitable for passing to `_pack_commercialsaas_history_payload`. Empty
    / None root yields an empty `<HistoryTree/>` document so we
    can still emit a valid history packet (e.g., to mark a
    construction with no parental input)."""
    import xml.etree.ElementTree as _ET
    tree_root = _ET.Element("HistoryTree")
    if root is not None:
        tree_root.append(root.element)
        # 2026-05-27 (audit-3 M5): also re-emit any sibling top-level
        # Node elements the parser stashed. Preserves round-trip for
        # rare multi-tree history files.
        for sibling in getattr(root, "_sibling_elements", []) or []:
            tree_root.append(sibling)
    body = _ET.tostring(tree_root, encoding="unicode")
    # CommercialSaaS's emitted XML always opens with the standard
    # declaration. Re-add it on the way out for compatibility — Python's
    # `tostring(encoding="unicode")` skips the declaration by default.
    return f'<?xml version="1.0" encoding="UTF-8"?>{body}'


def _build_amplicon_history_xml(*, name: str, seq_len: int,
                                 fwd_seq: str, rev_seq: str,
                                 start_1based: int, end_1based: int,
                                 fwd_name: str = "forward primer",
                                 rev_name: str = "reverse primer",
                                 ) -> "str | None":
    """Build a `<HistoryTree>` for a PCR amplicon made IN SpliceCraft
    that matches the element set a `.dna` import carries: an
    ``amplifyFragment`` node + an ``amplify`` InputSummary (val1/val2 =
    the amplified region) + the two primers as `<Oligo>` children. So a
    de-novo amplicon's History shows the same Primers / region detail as
    an imported one — harmonised history regardless of origin (user
    request 2026-06-01). Best-effort; returns None on failure."""
    try:
        root = _CommercialSaaSHistoryNode.new(
            name=str(name or "amplicon") + ".dna",
            seq_len=_coerce_int_or_zero(seq_len),
            circular=False, operation="amplifyFragment", node_id=0,
            date=_history_now_str(),
        )
        root.add_input_summary(
            manipulation="amplify",
            val1=_coerce_int_or_zero(start_1based),
            val2=_coerce_int_or_zero(end_1based),
        )
        if fwd_seq:
            root.add_oligo(name=fwd_name, sequence=str(fwd_seq))
        if rev_seq:
            root.add_oligo(name=rev_name, sequence=str(rev_seq))
        return _serialize_commercialsaas_history(root)
    except Exception:
        _log.debug("amplicon history: build failed for %r", name,
                    exc_info=True)
        return None


def _atg_offset_for_part(part_oh5: str, part_type: str) -> int:
    """Return the number of bases the 5' boundary of a coding-part
    feature should extend upstream to include its embedded start codon.

    GB 2.0 puts the ATG start codon inside the AATG fusion overhang
    (Pos 12→13 boundary): AATG = A + ATG, where the A is the spacer
    base and ATG is the start codon. The domesticator's forward primer
    encodes AATG as the part's 5' fusion overhang and PCR-binds at
    codon 2 of the source CDS — so the L0 part's body sequence
    (`part["sequence"]`) starts at codon 2, NOT at the ATG.

    When the part is assembled into an L1 plasmid the upstream LINK
    contributes its AATG (Pos 12 oh3) which fuses with the part's
    AATG oh5; the resulting cloned sequence reads
    ``...LINK-body...A + ATG + [codon2]...`` and the ATG sits in the
    last 3 nt of the fusion overhang. A feature annotation that only
    spans [body-start, body-end) would therefore drop the user's
    start codon — visibly broken in the L1 plasmid map.

    This helper returns ``3`` when the part needs the upstream
    extension (any coding part type with ``oh5 == AATG``: Signal
    peptide, CDS, CDS-NS, CDS-NS (CT)), and ``0`` otherwise. Returning
    a numeric offset rather than a bool lets callers do
    ``feature_start -= _atg_offset_for_part(oh5, ptype)`` without
    branching on every feature loop iteration.

    Regression guard for 2026-05-10: user reported "CDS's cloned seem
    to lose the annotation of their ATG because it also occupies the
    AATG overhang."
    """
    if not isinstance(part_oh5, str) or not isinstance(part_type, str):
        return 0
    oh = part_oh5.upper()
    # Coding types: known GB types + the MoClo-equivalent
    # ("CDS" / "C-tag") declared in the MoClo Plant grammar.
    # Custom grammars that introduce new translational part type
    # names should add them to `_GB_CODING_PART_TYPES` (the name
    # is historical — the set covers BOTH GB and MoClo by union).
    if part_type not in _GB_CODING_PART_TYPES:
        return 0
    # Detect ATG-fusion: any 4+ nt 5' overhang whose LAST 3 nt
    # are "ATG" carries the start codon (GB: AATG; hypothetical
    # NATG variants in custom grammars also qualify). MoClo
    # Plant's CDS oh5 is "AGGT" — last 3 = "GGT" ≠ ATG, so this
    # naturally returns 0 there. The `>= 4` guard enforces the
    # standard Type IIS overhang width (4 nt) and rejects a
    # degenerate 3-nt "ATG" overhang which isn't biologically
    # standard and would otherwise erroneously trigger the skip.
    if oh.endswith("ATG") and len(oh) >= 4:
        return 3
    return 0


def _fuse_overhang_body(oh5: str, body: str, part_type: str) -> str:
    """Join a 5' fusion overhang to a coding-part body, COLLAPSING the
    start-codon overlap.

    When the overhang embeds the start codon (Golden Braid / MoClo ``AATG``
    = ``A`` spacer + ``ATG`` start; any 4+ nt overhang ending in ATG) AND the
    stored body still carries that same ATG (the Domesticator-saved
    convention), drop the body's redundant leading ATG so the fused sequence
    reads ``AATG[codon2…]`` instead of ``AATG·ATG[codon2…]`` — a duplicated
    start codon that frameshifts the rest of the ORF (the 2026-05-30 'double
    ATG' bug). The designed forward primer already binds at codon 2, so this
    makes the simulated assembly match what the primers produce on the bench.

    Grammar-agnostic via `_atg_offset_for_part` — a no-op for MoClo-Plant
    ``AGGT``, non-coding parts, or a body already trimmed to codon 2 — so it
    is safe and idempotent at every site that assembles a part body behind
    its 5' overhang (Golden Braid AND MoClo)."""
    off = _atg_offset_for_part(oh5, part_type)
    if off and str(body)[:3].upper() == "ATG":
        body = body[off:]
    return oh5 + body


def _build_pupd2_backbone_stub(seed: int = 0xBACDBAC0, length: int = 420) -> str:
    """Return a deterministic ACGT string, free of BsaI/Esp3I/BsmBI sites on
    both strands, for use as a pUPD2-shaped placeholder backbone.

    Deterministic because the same insert must produce the same cloned
    sequence across sessions (otherwise the "Copy Cloned Sequence" output
    would silently drift). Seeded with a fixed constant.
    """
    import random as _random_mod
    rng = _random_mod.Random(seed)
    bases = [rng.choice("ACGT") for _ in range(length)]
    # Scrub both strands — the linear backbone becomes part of a circular
    # product, so a top-strand CGTCTC (Esp3I/BsmBI) and a bottom-strand
    # GAGACG are biologically equivalent and both must be absent.
    forbidden = ("GGTCTC", "GAGACC", "CGTCTC", "GAGACG")
    i = 0
    while i <= length - 6:
        window = "".join(bases[i:i + 6])
        if window in forbidden:
            # Flip the middle base to something that can't re-hit any
            # forbidden site; ACGT minus the current base leaves 3 choices.
            middle = i + 3
            current = bases[middle]
            for replacement in "ACGT":
                if replacement != current:
                    bases[middle] = replacement
                    break
            # Rewind a bit to catch any new site created at the boundary.
            i = max(0, i - 5)
            continue
        i += 1
    return "".join(bases)


_PUPD2_BACKBONE_STUB: str = _build_pupd2_backbone_stub()


def _simulate_primed_amplicon(
    insert: str, oh5: str, oh3: str,
    grammar: "dict | None" = None,
    part_type: str = "",
    entry_overhangs: "tuple[str, str] | None" = None,
) -> str:
    """PCR amplicon top strand (5'→3'), as it would run on a pre-digest gel.

    Structure:  [pad] [enzyme site] [spacer] [ent5] [oh5] [insert] [oh3] [ent3]
                [rc(spacer)] [rc(enzyme site)] [rc(pad)]

    Matches the primer geometry in :func:`_design_gb_primers`. Defaults to
    Golden Braid L0 (Esp3I); pass ``grammar`` to use a different cloning
    grammar's enzyme/pad/spacer (e.g., MoClo Plant uses BsaI). Used by
    both DomesticatorModal (active grammar at design time) and
    PartsBinModal "Copy Primed Sequence" (the part's stored grammar).

    ``entry_overhangs`` = ``(external_oh5, external_oh3)`` nests a two-tier
    Golden-Braid UPD layout: the external entry pair (e.g. CTCG/TGAG) wraps the
    category overhangs, exactly as `_design_gb_primers` builds the primers, so
    the simulated amplicon equals what those primers produce on the bench.
    ``None`` — or a pair equal to ``(oh5, oh3)`` — keeps the classic one-tier
    amplicon (byte-identical to the pre-nesting output).
    """
    g = grammar if isinstance(grammar, dict) else _BUILTIN_GRAMMARS["gb_l0"]
    pad    = g.get("pad",    _GB_PAD)
    site   = g.get("site",   _GB_L0_ENZYME_SITE)
    spacer = g.get("spacer", _GB_SPACER)
    left_tail  = pad + site + spacer
    right_tail = _rc(spacer) + _rc(site) + _rc(pad)
    ent5 = ent3 = ""
    if isinstance(entry_overhangs, (tuple, list)) and len(entry_overhangs) == 2:
        e5 = str(entry_overhangs[0] or "").upper()
        e3 = str(entry_overhangs[1] or "").upper()
        if len(e5) == 4 and len(e3) == 4 \
                and (e5, e3) != ((oh5 or "").upper(), (oh3 or "").upper()):
            ent5, ent3 = e5, e3
    # `_fuse_overhang_body` collapses the AATG-CDS start-codon overlap so the
    # amplicon matches the designed primers (which bind at codon 2) — no
    # duplicated ATG. Grammar-agnostic (GB + MoClo); no-op otherwise. The
    # external entry overhangs (`ent5`/`ent3`) wrap that fused body.
    return (left_tail + ent5 + _fuse_overhang_body(oh5, insert, part_type)
            + oh3 + ent3 + right_tail)


def _simulate_cloned_plasmid(insert: str, oh5: str, oh3: str,
                             part_type: str = "") -> str:
    """Simulated cloned circular plasmid, linearised at the 5' overhang.

    After the cloning grammar's enzyme cuts both the amplicon and the
    backbone, the insert fragment carries `oh5…oh3` on its 4-nt sticky
    ends and ligates into the backbone in a single orientation. The
    circular product, read starting at `oh5`, is:

        [oh5] [insert] [oh3] [backbone_body]

    The backbone here is `_PUPD2_BACKBONE_STUB` — a scrubbed placeholder
    that contains no BsaI/Esp3I sites on either strand, so the simulated
    plasmid is guaranteed not to re-cut in either L0 or L1 assembly.
    """
    return (_fuse_overhang_body(oh5, insert, part_type)
            + oh3 + _PUPD2_BACKBONE_STUB)


def _cloned_plasmid_regenerated_sites(
        cloned_seq: str, insert: str, oh5: str,
        enzymes: "list[str] | None" = None) -> "list[dict]":
    """Type IIS sites in a simulated cloned plasmid that NEITHER parent carried
    — sites formed by a junction.

    The stub backbone is scrubbed and the insert is domesticated, so any hit on
    the product came into being at one of the four boundaries the simulation
    creates (``oh5|insert``, ``insert|oh3``, ``oh3|stub``, and the circular
    ``stub|oh5`` close). That happens for a few percent of real inserts — an
    insert ending in ``…CGTC`` behind a ``TCTC``-adjacent boundary is enough —
    and it makes the part uncuttable in the very assembly it was built for.

    The DESIGNER already refuses this case. The stub-backbone simulation and
    "Copy Cloned Sequence" did not check at all (audit 2026-09-22), so a part
    saved through those paths carried the site silently. Returns
    ``[{enzyme, cut_bp}]`` — empty when the product is clean.

    A site is attributed to a junction when its RECOGNITION SPAN is not wholly
    inside the insert's own bases. Comparing CUT lists against the insert
    scanned on its own (the first version) misread every site the insert
    carries near its ends: a Type IIS enzyme cuts away from its site, the
    linear scan of the insert drops a cut that lands past the insert's end,
    so nothing "explained" it — an insert starting with its own reverse BsaI
    site was reported as a junction, 247 times in a 1,500-case fuzz against
    137 real ones (audit 2026-09-22, CL8). Where the insert sits is read off
    the product: straight after the 5' overhang, or three bases earlier when
    its ATG collapsed into an AATG overhang.
    """
    names = list(enzymes or ("BsaI", "Esp3I"))
    seq = (cloned_seq or "").upper()
    n = len(seq)
    if not n:
        return []
    ins = (insert or "").upper()
    body_start = len(oh5 or "")
    ins_lo = None
    if ins:
        if seq[body_start:body_start + len(ins)] == ins:
            ins_lo = body_start
        elif (body_start >= 3 and ins[:3] == seq[body_start - 3:body_start]
              and seq[body_start:body_start + len(ins) - 3] == ins[3:]):
            ins_lo = body_start - 3          # ATG folded into the overhang
    try:
        hits = _scan_restriction_sites(seq, circular=True, unique_only=False,
                                       allowed_enzymes=frozenset(names))
        catalog = _state._all_enzymes_hook() or {}
    except Exception:
        _log.exception("cloned-plasmid junction scan failed")
        return []
    out: "list[dict]" = []
    seen: set = set()
    for h in hits:
        # Labelled pieces only — an origin-wrapping site is ONE site even
        # though it is drawn as two pieces (sacred invariant #6).
        if h.get("type") != "resite" or not h.get("label"):
            continue
        name = str(h.get("label") or "")
        site = (catalog.get(name) or ("",))[0]
        site_len = len(site) or (int(h.get("end", 0)) - int(h.get("start", 0)))
        lo = int(h.get("start", 0))
        if (ins_lo is not None and ins_lo <= lo
                and lo + site_len <= ins_lo + len(ins)):
            continue              # the insert's OWN site, not a junction's
        cut = h.get("top_cut_bp")
        if cut is None:
            cc = h.get("cut_col")
            cut = lo + int(cc) if cc is not None else lo
        key = (name, int(cut) % n)
        if key in seen:
            continue
        seen.add(key)
        out.append({"enzyme": name, "cut_bp": int(cut) % n})
    return out


# ── Gibson assembly ───────────────────────────────────────────────────────────
#
# Gibson chemistry: 5' exonuclease chews back the 5' end of each fragment,
# exposing a 3' single-stranded tail. Tails that share a complementary
# homology region anneal; DNA polymerase fills gaps; DNA ligase seals
# nicks. Net result: adjacent fragments are joined seamlessly and the
# homology region appears ONCE in the product.
#
# The simulator here treats each fragment as a top-strand DNA sequence
# (5' → 3') and finds the longest exact-match suffix-of-A / prefix-of-B
# overlap at each junction. The user is responsible for designing
# primer tails that produce these overlaps — the simulator doesn't
# pretend to extend short overlaps via heuristic search. Below
# `_GIBSON_MIN_OVERLAP_BP` (15 bp by default, Gibson's commonly cited
# floor), the junction is rejected so the user can fix the design
# before committing the assembled product to the library.

_GIBSON_MIN_OVERLAP_BP = 15
_GIBSON_MAX_OVERLAP_BP = 200   # cap the suffix/prefix probe; longer is
                                # unrealistic for Gibson primer tails

# The lowest overlap any CALLER may ask the simulator to accept. Distinct
# from `_GIBSON_MIN_OVERLAP_BP`, which is the DEFAULT: this is the floor
# under the knob.
#
# The agent endpoint has enforced 10 since the 2026-05-27 audit, which found
# that `min_overlap=1` let a chain of four fragments that merely all end in
# `A` and start with `A` "assemble" into junk. The GUI's own
# `GibsonAssemblyPane._min_overlap()` went on flooring at 1, so the same junk
# assembly stayed reachable from the Gibson pane for six months while the
# agent refused it — found by the 2026-11-27 audit, measured: four such
# fragments at `min_overlap=1` return `success: True`, a 124 bp product and
# `overlaps: [1, 1, 1, 1]`. One constant now serves both doors, so the next
# change to the floor cannot move only one of them.
_GIBSON_ASSEMBLY_MIN_FLOOR = 10

# How far past `min_overlap` a MEASURED match may run before the designer says
# so. The simulator collapses the whole measured overlap, so every base past the
# design comes off the downstream fragment's 5' end — fine when it IS the
# designed arm, a silent deletion when it is a repetitive end that happens to
# match (audit 2026-09-22). 6 bp of slack keeps the ordinary case (a designed
# arm measured a base or two long because the next base coincides) quiet.
_GIB_LONG_OVERLAP_SLACK_BP = 6


def _gibson_overlap_definite_bases(match: str) -> int:
    """How many bases of a candidate overlap can actually ANNEAL — i.e. are
    unambiguous A/C/G/T.

    An ``N`` is an unresolved base, not a base that pairs with another ``N``.
    Two fragments whose ends are both a run of ``N`` compare EQUAL as strings,
    so an all-``N`` stretch was reported as a perfectly good homology arm and
    the assembly was simulated off it (audit 2026-09-22) — a confident answer
    about bases nobody has read. Ambiguity codes therefore do not count toward
    the required overlap length, which leaves a long arm carrying the odd ``N``
    acceptable while rejecting one made of them.
    """
    return sum(1 for c in (match or "").upper() if c in "ACGT")


def _gibson_overlap_len(a_seq: str, b_seq: str, *,
                          min_overlap: int = _GIBSON_MIN_OVERLAP_BP,
                          max_overlap: int = _GIBSON_MAX_OVERLAP_BP,
                          ) -> int:
    """Length of the longest exact-match overlap between `a_seq`'s 3'
    end and `b_seq`'s 5' end, at least `min_overlap` bp.
    Returns 0 if no overlap of at least `min_overlap` bp matches.

    ``max_overlap`` bounds the DESCENDING PROBE, not the answer: a shared
    arm longer than it is still reported at its true length, found by the
    seed-anchored search below. It has to be, because the product builder
    collapses exactly the length reported here — truncating a 300 bp shared
    arm to the 200 bp cap left the other 100 bp DUPLICATED in the product
    (audit 2026-12-06).

    Comparison is case-insensitive. Bigger overlap preferred —
    biologically, the homology arm the user designed is the longest
    exact match, not a degenerate short one inside it.

    When `a_seq` is identical to `b_seq` (e.g. the n=1 circular
    self-circularisation probe, where the simulator passes the same
    fragment as both a and b), the probe caps at `len(a) - 1` so the
    trivial whole-string match is skipped — without the cap, the user's
    intended short homology arm at the fragment ends would be masked
    by the always-matching full string.
    """
    if min_overlap <= 0:
        min_overlap = 1
    a = a_seq.upper()
    b = b_seq.upper()
    # Whole-string match is degenerate when the two sides are the same
    # sequence — cap one shorter so the probe finds a real arm overlap.
    # For distinct sequences a full-length match is biologically legal
    # (one fragment is a prefix/suffix of the other); the downstream
    # body-length validation in `_simulate_gibson_assembly` decides.
    full_match_safe = (a != b)
    max_check = min(max_overlap, len(a), len(b))
    if not full_match_safe:
        max_check = min(max_check, len(a) - 1)
    # Seed-anchored search FIRST, and unconditionally. The descending loop
    # below is capped at `max_overlap`, and that cap is a PROBE limit rather
    # than a biological one: when the designed arm is longer than the cap, no
    # k <= cap can match, because the cap-length suffix of `a` is an INTERIOR
    # window of the arm and not its prefix — turning "overlap too long to
    # probe" into "there is no overlap". Audit 2026-12-06 found two faults in
    # running this second and conditionally:
    #   * the gate was `seed_len >= min_overlap` with `seed_len` capped at 32,
    #     so the whole fallback was DEAD for any `min_overlap > 32` and a
    #     250 bp exact homology arm came back as "no overlap"; and
    #   * even when it did run it ran too LATE — a short accidental repeat
    #     inside the cap (16 bp at the ends of that same 250 bp arm) was
    #     returned by the loop first, so the junction collapsed 16 bp instead
    #     of 250 and the product silently carried a 234 bp duplication.
    # The gate was never needed for correctness: the seed is only an anchor
    # and every candidate is verified in full right here. A smaller `idx`
    # means a longer `k`, so the first verified hit is the longest overlap.
    seed_len = min(32, len(b))
    if seed_len > 0:
        seed = b[:seed_len]
        # Start past every offset that could only yield `k > len(b)`: the
        # overlap can never be longer than `b` itself, so those positions
        # are rejected anyway and scanning them is the one way this search
        # degrades on a homopolymer (`a = "A" * 10000`, `b = "A" * 5000 + …`
        # probed ~5,000 dead offsets before the first viable one).
        idx = a.find(seed, max(0, len(a) - len(b)))
        while idx != -1:
            k = len(a) - idx
            if (k <= len(b) and k >= min_overlap
                    and (full_match_safe or k < len(a))
                    and a[-k:] == b[:k]
                    and _gibson_overlap_definite_bases(a[-k:]) >= min_overlap):
                return k
            idx = a.find(seed, idx + 1)
    # Only now is "nothing within the cap" the final answer. This guard used
    # to sit ABOVE the seed search, so a `min_overlap` larger than
    # `max_overlap` (an In-Fusion design with 250 bp arms) returned 0 without
    # ever reaching the one code path that could have found it.
    if max_check < min_overlap:
        return 0
    for k in range(max_check, min_overlap - 1, -1):
        if a[-k:] == b[:k]:
            # Ambiguity codes don't anneal — see
            # `_gibson_overlap_definite_bases`. A shorter suffix of the same
            # match can only have FEWER definite bases, so a failure here means
            # no k qualifies and the loop can stop.
            if _gibson_overlap_definite_bases(a[-k:]) < min_overlap:
                break
            return k
    return 0


# ── _simulate_gibson_assembly helpers ─────────────────────────────────────
#
# The Gibson simulator was 370 lines pre-refactor. The math is
# biology-critical (junction-overlap detection, body-length validation,
# wrap-aware feature shifting, wrap-half re-merge), so the helpers are
# defined as pure functions with explicit `(input) → output` signatures
# — no shared closure state, no hidden dependencies. Behaviour is bit-
# identical to the pre-refactor version, tested by tests/test_gibson.py
# (47 cases) which passed before AND after the extraction.


def _gibson_failure(circular: bool, errors: list[str],
                       overlaps: "list[dict] | None" = None,
                       warnings: "list[str] | None" = None) -> dict:
    """Standard failure-shaped result dict for the Gibson pipeline.

    Centralising it ensures every short-circuit returns the same shape
    (success=False, empty product_seq, empty features) — a property the
    UI consumer (`GibsonAssemblyPane`) relies on."""
    return {
        "success":     False,
        "product_seq": "",
        "circular":    circular,
        "features":    [],
        "overlaps":    list(overlaps or []),
        "errors":      list(errors),
        "warnings":    list(warnings or []),
    }


_WHITESPACE_RE = re.compile(r"\s+")


def _gibson_normalize_fragments(
    fragments: list[dict],
) -> "tuple[list[dict] | None, str | None]":
    """Uppercase + whitespace-strip each fragment's sequence.

    Returns ``(norm_fragments, None)`` on success or ``(None, error_msg)``
    on the two short-circuit failure modes: empty input list, or any
    fragment that isn't a dict.

    The normalised list is a parallel structure to `fragments` —
    name / sequence / features — with the sequence cleaned. We
    intentionally don't mutate the caller's dicts."""
    if not fragments:
        return None, "No fragments supplied."
    norm_fragments: list[dict] = []
    for f in fragments:
        if not isinstance(f, dict):
            return None, "Each fragment must be a dict."
        raw = str(f.get("sequence") or "")
        # Sweep #30 (2026-05-28): map RNA U->T to match the rest of the
        # app's normalisation. A fragment pasted in RNA notation would
        # otherwise fail overlap detection against a T-notation neighbour
        # (and a downstream _rc would mangle the U, which has no entry in
        # the complement table). Main sequence-load paths already do this.
        # `re.sub` over the whole string instead of a per-character genexp:
        # the genexp made ~120k `str.isspace` calls for six 20 kb fragments
        # and was half the cost of a Gibson simulation.
        cleaned = _WHITESPACE_RE.sub("", raw.upper().replace("U", "T"))
        norm_fragments.append({
            "name":     str(f.get("name") or "?"),
            "sequence": cleaned,
            "features": list(f.get("features") or []),
        })
    return norm_fragments, None


def _gibson_detect_overlaps(
    norm_fragments: list[dict], *, min_overlap: int, circular: bool,
) -> "tuple[list[dict], list[int], list[str]]":
    """For each junction (consecutive pair plus wrap when circular),
    detect the longest exact-match suffix/prefix overlap.

    Returns ``(overlaps, overlap_lens, errors)``:
      * `overlaps`: one dict per junction (junction, from, to, length,
        seq, ok, is_wrap, rc_hint) — the UI shows the full chain even
        on partial failure, so this is populated regardless of success.
      * `overlap_lens`: parallel list of int lengths for the build step.
      * `errors`: human-readable junction-failure messages.
    """
    n = len(norm_fragments)
    n_junctions = n if circular else n - 1
    overlaps: list[dict] = []
    overlap_lens: list[int] = []
    errors: list[str] = []
    for i in range(n_junctions):
        a = norm_fragments[i]
        b = norm_fragments[(i + 1) % n]
        a_seq = a["sequence"]
        b_seq = b["sequence"]
        k = _gibson_overlap_len(a_seq, b_seq, min_overlap=min_overlap)
        # `k > 0` as well as `k >= min_overlap`. `k == 0` is
        # `_gibson_overlap_len`'s "no overlap found" answer, so at
        # `min_overlap=0` the comparison alone read `0 >= 0` and called a
        # junction between two unrelated fragments ok — reporting
        # `success: True` with `overlaps: [0, 0]` for DNA sharing no
        # homology at all (audit 2026-12-06). The engine stays deliberately
        # permissive about how SHORT an overlap may be (that floor belongs
        # to the callers — see `test_the_junk_chain_assembles_at_one_bp`);
        # it must still refuse an overlap that does not exist.
        ok = k > 0 and k >= min_overlap
        rc_hint = _gibson_rc_hint(a, b, min_overlap=min_overlap) if not ok else ""
        overlaps.append({
            "junction": i + 1,
            "from":     a["name"],
            "to":       b["name"],
            "length":   k,
            "seq":      a_seq[-k:] if k else "",
            "ok":       ok,
            "is_wrap":  (circular and i == n - 1),
            "rc_hint":  rc_hint,
        })
        if not ok:
            errors.append(
                f"Junction {i+1} ({a['name']!r} → {b['name']!r}): "
                f"no overlap ≥ {min_overlap} bp." + rc_hint
            )
        overlap_lens.append(k)
    return overlaps, overlap_lens, errors


def _gibson_rc_hint(a: dict, b: dict, *, min_overlap: int) -> str:
    """Reverse-orientation diagnostic. If the forward overlap failed,
    probe RC(b) and RC(a) at a lower threshold (min of `min_overlap`
    and 10 bp so the user sees the hint even with a high min). Returns
    `""` if neither RC orientation yields a plausible overlap.

    Returning a string so the caller can concat into the error message
    without an extra branch — keeps the failure path linear."""
    a_seq = a["sequence"]
    b_seq = b["sequence"]
    probe_min = min(min_overlap, 10)
    k_b_rc = _gibson_overlap_len(a_seq, _rc(b_seq), min_overlap=probe_min)
    k_a_rc = _gibson_overlap_len(_rc(a_seq), b_seq, min_overlap=probe_min)
    if k_b_rc >= probe_min and k_b_rc >= k_a_rc:
        return (
            f" — but reverse-complement of {b['name']!r} "
            f"yields a {k_b_rc} bp overlap; "
            f"did you mean to flip {b['name']!r}?"
        )
    if k_a_rc >= probe_min:
        return (
            f" — but reverse-complement of {a['name']!r} "
            f"yields a {k_a_rc} bp overlap; "
            f"did you mean to flip {a['name']!r}?"
        )
    return ""


def _gibson_validate_body_lengths(
    norm_fragments: list[dict], overlap_lens: list[int], *, circular: bool,
) -> list[str]:
    """Check that every fragment has body bases left after its homology
    arms. A fragment fully consumed by overlap(s) is biologically
    redundant — its bases are entirely supplied by adjacent fragments.

    Returns a list of error messages; empty list means OK.

    Three sub-cases:
      * fragments[i>0]: leading overlap from junction i-1.
      * circular n==1: self-circularisation uses overlap_lens[0] as a
        single wrap arm.
      * circular n>1: last fragment has BOTH leading + trailing arms.
    """
    n = len(norm_fragments)
    errors: list[str] = []
    for i in range(1, n):
        oh_lead = overlap_lens[i - 1]
        frag_len = len(norm_fragments[i]["sequence"])
        if oh_lead >= frag_len:
            errors.append(
                f"Fragment {norm_fragments[i]['name']!r} is consumed "
                f"by its leading {oh_lead} bp overlap "
                f"(fragment is {frag_len} bp). "
                f"Use a longer fragment or shorter overlap."
            )
    if circular and not errors:
        if n == 1:
            wrap_oh = overlap_lens[0]
            frag_len = len(norm_fragments[0]["sequence"])
            if wrap_oh >= frag_len:
                errors.append(
                    f"Fragment {norm_fragments[0]['name']!r} is fully "
                    f"consumed by its self-circularisation overlap "
                    f"({wrap_oh} ≥ {frag_len} bp)."
                )
        else:
            last_lead  = overlap_lens[n - 2]
            last_trail = overlap_lens[n - 1]
            last_len = len(norm_fragments[-1]["sequence"])
            if last_lead + last_trail >= last_len:
                errors.append(
                    f"Fragment {norm_fragments[-1]['name']!r} is fully "
                    f"consumed by its homology arms ({last_lead} + "
                    f"{last_trail} ≥ {last_len} bp). Pick a longer "
                    f"fragment or shorter overlaps."
                )
            # Fragment 0 also carries BOTH arms in a circular assembly: a
            # leading wrap arm (junction (n-1)->0) and a trailing arm
            # (junction 0->1). The i>0 loop above never validates it.
            first_lead  = overlap_lens[n - 1]
            first_trail = overlap_lens[0]
            first_len = len(norm_fragments[0]["sequence"])
            if first_lead + first_trail >= first_len:
                errors.append(
                    f"Fragment {norm_fragments[0]['name']!r} is fully "
                    f"consumed by its homology arms ({first_lead} + "
                    f"{first_trail} ≥ {first_len} bp). Pick a longer "
                    f"fragment or shorter overlaps."
                )
    return errors


def _gibson_short_fragment_warnings(
    norm_fragments: list[dict], *, min_overlap: int,
) -> list[str]:
    """Soft warning: fragments < 3× min_overlap are legal but unusual,
    flag for awareness without blocking the save."""
    warnings: list[str] = []
    for f in norm_fragments:
        if 0 < len(f["sequence"]) < 3 * min_overlap:
            warnings.append(
                f"Fragment {f['name']!r} is short "
                f"({len(f['sequence'])} bp) relative to the "
                f"{min_overlap} bp homology arms — assembly may "
                f"be hard to confirm by gel."
            )
    return warnings


def _gibson_build_product(
    norm_fragments: list[dict], overlap_lens: list[int], *, circular: bool,
) -> "tuple[str, list[int]]":
    """Concatenate fragment bodies into the product sequence, tracking
    each fragment's offset in product coordinates. The trailing copy
    of each overlap is dropped (`frag[i+1][oh_lead:]`).

    Returns ``(product_seq, offsets)`` where offsets[i] is the product
    coord at which fragments[i]'s local-pos 0 lands. For wrap fragments
    this offset can be negative-equivalent (modulo product_len)."""
    n = len(norm_fragments)
    seq_parts: list[str] = []
    offsets: list[int] = []
    first_seq = norm_fragments[0]["sequence"]
    seq_parts.append(first_seq)
    offsets.append(0)
    cursor = len(first_seq)
    for i in range(1, n):
        oh_lead = overlap_lens[i - 1]
        frag_seq = norm_fragments[i]["sequence"]
        body = frag_seq[oh_lead:]
        seq_parts.append(body)
        # Fragment i's local-pos 0 maps to product pos (cursor - oh_lead)
        # — the leading overlap bases already exist as the previous
        # fragment's tail.
        offsets.append(cursor - oh_lead)
        cursor += len(body)
    if circular:
        if n == 1:
            # Self-circularisation: drop the trailing wrap overlap from
            # the only fragment. seq_parts has one entry == fragments[0].
            wrap_oh = overlap_lens[0]
            if wrap_oh > 0:
                seq_parts[0] = seq_parts[0][:-wrap_oh]
        else:
            wrap_oh = overlap_lens[n - 1]
            if wrap_oh > 0:
                # Drop the last fragment's trailing-overlap bases —
                # they equal the first fragment's leading bases, which
                # are already at the start of the product.
                seq_parts[-1] = seq_parts[-1][:-wrap_oh]
    product_seq = "".join(seq_parts)
    return product_seq, offsets


def _gibson_shift_features(
    norm_fragments: list[dict], overlap_lens: list[int],
    offsets: list[int], product_len: int, *, circular: bool,
    warnings: "list[str] | None" = None,
) -> list[dict]:
    """Shift each fragment's features into product coords. Features
    wholly inside a fragment's leading-overlap region (i > 0) are
    skipped — the preceding fragment already supplies the same bases
    at the same product coords, so emitting them again duplicates the
    annotation. For circular, features that straddle the wrap junction
    become wrap features (`end < start`) per the dict-feature
    convention; `_feat_len` / `_bp_in` handle the resulting topology."""
    shifted: list[dict] = []
    for i, f_dict in enumerate(norm_fragments):
        offset = offsets[i]
        oh_lead = overlap_lens[i - 1] if i > 0 else 0
        for feat in (f_dict.get("features") or []):
            if not isinstance(feat, dict):
                continue
            if str(feat.get("type") or "") == "source":
                continue
            try:
                s = int(feat.get("start", 0))
                e = int(feat.get("end",   0))
            except (TypeError, ValueError):
                continue
            if e <= s:
                # A Gibson fragment is LINEAR and its features are in
                # fragment-local coordinates, so `end <= start` cannot be an
                # origin wrap here — it is a malformed input (often an
                # `end < start` wrap dict copied from a CIRCULAR parent, or
                # from this function's own OUTPUT, where that encoding IS
                # meaningful). Dropping it is right; dropping it in SILENCE
                # was not: `simulate-gibson` and the WRITE endpoint
                # `gibson-assemble` both take caller-supplied feature dicts,
                # so a saved product quietly lost the annotation with no
                # warning anywhere in the response. Split an origin-spanning
                # parent feature into `_wrap_pair` halves (what
                # `_record_features` does) to carry it across the junction.
                if warnings is not None:
                    _lbl = str(feat.get("label") or feat.get("type")
                               or "feature")
                    warnings.append(
                        f"fragment {f_dict.get('name') or i + 1}: dropped "
                        f"{_lbl!r} — its start {s} is not before its end {e}, "
                        f"which a linear fragment's coordinates cannot "
                        f"express (use _wrap_pair halves for an "
                        f"origin-spanning feature)")
                continue
            if i > 0 and e <= oh_lead:
                # Feature lies entirely in the leading-overlap region
                # — preceding fragment already supplies its annotation
                # at the same product coords. Skip to avoid a duplicate.
                continue
            new_s = offset + s
            new_e = offset + e
            span = new_e - new_s
            if circular and product_len > 0:
                # Wrap math: modulo into product coords. The span
                # (linear length) is invariant under shift, so we
                # decide product topology from `span` not from the
                # `ms <=> me` ordering — which is ambiguous when
                # `ms == me` mod product_len.
                ms = new_s % product_len
                me_raw = new_e % product_len
                # `me == 0` with span > 0 means the feature ends
                # exactly at the product's wrap point — keep it as
                # `product_len` so the linear-form expression matches.
                me = product_len if (me_raw == 0 and span > 0) else me_raw
                if span >= product_len:
                    new_s, new_e = 0, product_len
                else:
                    new_s, new_e = ms, me
            else:
                # Linear product. Negative `new_s` means the feature's
                # 5' edge sits before the product start — the only way
                # this happens is if a middle fragment is shorter than
                # its lead+trail arms (a pathological design the
                # simulator doesn't reject up front; see the body
                # length check above which only catches single-arm
                # exhaustion). Skip rather than clamp: clamping would
                # silently shift the feature's biological coordinates,
                # whereas skip is honest about the lost annotation.
                if new_s < 0:
                    continue
                if new_e > product_len:
                    new_e = product_len
                if new_e <= new_s:
                    continue
            _nf = {**feat, "start": new_s, "end": new_e}
            # Exons ride the same shift as the bounds, then get clipped to
            # the feature's final span — the product may have truncated it.
            # A feature whose exon list doesn't survive degrades to the
            # contiguous reading rather than being lost.
            _raw = feat.get("parts")
            if isinstance(_raw, (list, tuple)) and len(_raw) > 1:
                _sh: "list[list[int]]" = []
                for _p in _raw:
                    try:
                        _sh.append([int(_p[0]) + offset, int(_p[1]) + offset])
                    except (TypeError, ValueError, IndexError, KeyError):
                        _sh = []
                        break
                if circular and product_len > 0 and _sh:
                    # The BOUNDS were mapped onto the circle above, so the
                    # exons must take the same trip or they stop describing
                    # the feature they belong to. They used to be CLIPPED to
                    # `[0, product_len)` instead, which deleted every exon
                    # past the wrap — and that hit twice: a feature crossing
                    # the origin lost its tail exons (45 bp of exon came back
                    # as 25), and a feature lying ENTIRELY in the wrap-around
                    # region had its whole exon list clipped away and was
                    # dropped, while an identical CONTIGUOUS feature over the
                    # same span survived. [INV-237]
                    _sh = _wrap_spans_onto_circle(_sh, product_len)
                if new_e >= new_s:
                    if _apply_local_parts(_nf, _sh or None,
                                          new_s, new_e) is None:
                        # Every exon fell outside the kept span, so what
                        # remains is pure intron and must not wear the gene's
                        # name (`_apply_local_parts`). Dropping it is right;
                        # dropping it in SILENCE was not — an otherwise
                        # identical CONTIGUOUS feature over the same span
                        # survives, so the annotation disappeared only for
                        # spliced input and nothing in the response said so.
                        if warnings is not None:
                            _lbl = str(feat.get("label") or feat.get("type")
                                       or "feature")
                            warnings.append(
                                f"fragment {f_dict.get('name') or i + 1}: "
                                f"dropped {_lbl!r} — the product keeps only "
                                f"its intron bases, none of its exons, so "
                                f"annotating it would call intron DNA coding")
                        continue
                else:
                    # Wrapped into the product's own origin: the exons are
                    # already expressed across the wrap (above), so write
                    # them whole rather than clipping them to an inverted
                    # span. Once `parts` collapses to a single span
                    # `_feat_dict_set_spans` drops it, and ABSENT is the
                    # contract for "contiguous" — which is how a spliced
                    # gene crossing the origin came back with its own intron
                    # annotated as coding.
                    _feat_dict_set_spans(_nf, _sh, product_len)
                    _nf["start"], _nf["end"] = new_s, new_e
            else:
                _nf.pop("parts", None)
            shifted.append(_nf)
    return shifted


def _gibson_merge_wrap_halves(
    shifted: list[dict], product_len: int, *, circular: bool,
) -> list[dict]:
    """Re-merge `_wrap_pair`-tagged halves: when a circular source
    plasmid's wrap feature was split by `_record_features`, both halves
    carry the same ``_wrap_pair`` id + ``_wrap_role`` (head/tail). After
    shifting, if the two halves are still adjacent across the product's
    wrap (head.start == 0 AND tail.end == product_len) we collapse them
    back into one wrap feature. For linear products or non-adjacent
    halves the split is preserved — the biological feature was severed
    by the assembly geometry."""
    out_feats: list[dict] = []
    if not (circular and product_len > 0):
        # Linear product: just strip wrap-pair sentinels and pass through.
        for f in shifted:
            out_feats.append({
                k: v for k, v in f.items()
                if not k.startswith("_wrap_")
            })
        return out_feats
    # Index pairs in one pass so we can match heads to tails O(1) below.
    pair_index: dict[str, list[dict]] = {}
    for f in shifted:
        pid = f.get("_wrap_pair")
        if pid:
            pair_index.setdefault(pid, []).append(f)
    handled_pairs: set[str] = set()
    for f in shifted:
        pid = f.get("_wrap_pair")
        if pid and pid not in handled_pairs:
            halves = pair_index.get(pid) or []
            if len(halves) == 2:
                head = next((h for h in halves
                             if h.get("_wrap_role") == "head"), None)
                tail = next((h for h in halves
                             if h.get("_wrap_role") == "tail"), None)
                if (head is not None and tail is not None
                        and head["start"] == 0
                        and tail["end"] == product_len):
                    merged = {k: v for k, v in tail.items()
                              if not k.startswith("_wrap_")}
                    merged["start"] = tail["start"]
                    merged["end"]   = head["end"]
                    # A SPLICED feature severed at the junction rejoins its
                    # exons too, tail-first (traversal order across the
                    # product's wrap). `_feat_dict_set_spans` re-derives the
                    # same bounds just set and drops `parts` again when the
                    # halves prove contiguous.
                    if (isinstance(tail.get("parts"), (list, tuple))
                            or isinstance(head.get("parts"), (list, tuple))):
                        _sp = (_feat_dict_spans(tail, product_len)
                               + _feat_dict_spans(head, product_len))
                        _feat_dict_set_spans(merged, _sp, product_len)
                        merged["start"], merged["end"] = (tail["start"],
                                                          head["end"])
                    out_feats.append(merged)
                    handled_pairs.add(pid)
                    continue
        # Either no wrap pair, pair already handled, or halves not
        # adjacent — strip wrap sentinels and pass through individually.
        if pid in handled_pairs:
            continue
        out_feats.append({
            k: v for k, v in f.items()
            if not k.startswith("_wrap_")
        })
    return out_feats


@_timed("op.gibson_simulate")
def _simulate_gibson_assembly(fragments: list[dict], *,
                                min_overlap: int = _GIBSON_MIN_OVERLAP_BP,
                                circular: bool = True,
                              ) -> dict:
    """Simulate a Gibson assembly of N linear top-strand fragments.

    Each ``fragments[i]`` dict shape:
        {
          "name":     str,
          "sequence": str,            # linear DNA 5' → 3'
          "features": list[dict],     # optional, in fragment-local coords
        }

    For each junction (consecutive pair plus the wrap junction when
    ``circular=True``) the longest exact-match suffix/prefix overlap
    is detected. Any junction below ``min_overlap`` bp fails the
    assembly. The product sequence has each overlap appearing once
    (the trailing copy is dropped: ``frag[i] + frag[i+1][overlap:]``).
    Features are shifted into product coordinates; features wholly
    inside a fragment's leading-overlap region are skipped (they're
    already represented by the preceding fragment's trailing copy).

    Returns ``{success, product_seq, circular, features, overlaps,
    errors, warnings}`` — see UI consumer (``GibsonAssemblyPane``)
    for the rendering convention. ``overlaps`` always has one entry
    per junction so the UI can show the full chain even on partial
    failure.

    Pre-refactor this was a 370-line monolith; the per-stage logic
    now lives in `_gibson_*` helpers (normalise → detect overlaps →
    validate body lengths → build product seq → shift features →
    re-merge wrap halves). Behaviour is bit-identical; tested by
    tests/test_gibson.py (47 cases).
    """
    norm_fragments, norm_err = _gibson_normalize_fragments(fragments)
    if norm_err is not None:
        return _gibson_failure(circular, [norm_err])
    assert norm_fragments is not None  # err None ⇒ list present

    # Reject zero-length fragments up front — they can't carry homology.
    for f in norm_fragments:
        if not f["sequence"]:
            return _gibson_failure(
                circular, [f"Fragment {f['name']!r} has no sequence."]
            )

    if len(norm_fragments) == 1 and not circular:
        # A single linear fragment doesn't need Gibson — pass through.
        f = norm_fragments[0]
        return {
            "success":     True,
            "product_seq": f["sequence"],
            "circular":    False,
            "features":    list(f["features"]),
            "overlaps":    [],
            "errors":      [],
            "warnings":    [
                "Single linear fragment — no Gibson junctions to "
                "validate. Product is the fragment as supplied.",
            ],
        }

    overlaps, overlap_lens, junction_errors = _gibson_detect_overlaps(
        norm_fragments, min_overlap=min_overlap, circular=circular,
    )
    if junction_errors:
        return _gibson_failure(circular, junction_errors, overlaps=overlaps)

    body_errors = _gibson_validate_body_lengths(
        norm_fragments, overlap_lens, circular=circular,
    )
    if body_errors:
        return _gibson_failure(circular, body_errors, overlaps=overlaps)

    warnings = _gibson_short_fragment_warnings(
        norm_fragments, min_overlap=min_overlap,
    )

    product_seq, offsets = _gibson_build_product(
        norm_fragments, overlap_lens, circular=circular,
    )
    product_len = len(product_seq)

    shifted = _gibson_shift_features(
        norm_fragments, overlap_lens, offsets, product_len,
        circular=circular, warnings=warnings,
    )
    out_feats = _gibson_merge_wrap_halves(
        shifted, product_len, circular=circular,
    )

    return {
        "success":     True,
        "product_seq": product_seq,
        "circular":    circular,
        "features":    out_feats,
        "overlaps":    overlaps,
        "errors":      [],
        "warnings":    warnings,
    }


def _gibson_record_from_result(result: dict, *, name: str) -> "SeqRecord | None":
    """Build a SeqRecord from a successful ``_simulate_gibson_assembly``
    result. Returns ``None`` when ``result["success"] is False``.

    Wrap features (``end < start``) become ``CompoundLocation`` per the
    GenBank wrap convention. Linear features land as ``FeatureLocation``.
    Strand defaults to +1 when missing.
    """
    if not result or not result.get("success"):
        return None
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
    from Bio.SeqFeature import (
        SeqFeature,
    )
    seq_str = str(result.get("product_seq") or "")
    n = len(seq_str)
    safe_name = re.sub(r"[^A-Za-z0-9_]+", "_", name or "gibson") or "gibson"
    topology = "circular" if result.get("circular") else "linear"
    rec = SeqRecord(
        Seq(seq_str),
        id=safe_name[:16] or "gibson",
        name=safe_name[:16] or "gibson",
        description=name or "Gibson assembly",
        annotations={
            "molecule_type": "DNA",
            "topology":      topology,
        },
    )
    for f in (result.get("features") or []):
        if not isinstance(f, dict):
            continue
        try:
            s = int(f.get("start", 0))
            e = int(f.get("end",   0))
            # `or 1` here used to turn strand **0** into 1: the ligation
            # overhang features this very module emits are deliberately
            # arrowless (strand 0, light blue), and every simulated
            # traditional-clone / Gibson product saved them pointing
            # FORWARD (agent field report 2026-09-12). 0 is a real strand
            # value, not a falsy default; only None/"" fall back to +1.
            strand = _coerce_feature_strand(f.get("strand", 1))
        except (TypeError, ValueError):
            continue
        if s == e or n == 0:
            continue
        ftype = str(f.get("type") or "misc_feature")
        quals: dict = {}
        label = f.get("label")
        if label:
            quals["label"] = [str(label)]
        color = f.get("color")
        if color:
            quals["ApEinfo_fwdcolor"] = [str(color)]
            quals["ApEinfo_revcolor"] = [str(color)]
        note = f.get("note")
        if note:
            quals["note"] = [str(note)]
        # `2` (double-stranded, ◀▶) is a SpliceCraft-only convention with no
        # BioPython strand; it rides a qualifier that `PlasmidMap._parse`
        # promotes back to 2. Without re-emitting it here, a double-stranded
        # parent feature came off an assembly as plain arrowless.
        if strand == 2:
            quals["SpliceCraft_strand"] = ["double"]
        # Re-emit the primer sequence so an inherited primer_bind renders
        # bound bases + 5' flap on the Gibson product (not a plain bar) —
        # `_record_features` carried it through the assembly.
        ps = f.get("primer_seq")
        if ps:
            quals["primer_seq"] = [_normalize_primer_seq(ps)]
        # Wrap features split via `_feature_location`, which orders a
        # minus-strand origin-wrap's halves 5'→3' (see its docstring);
        # `_feature_location_for_dict` adds the exon list, so a spliced
        # feature exports as `join(...)` rather than one block over its
        # own introns (`[INV-221]`).
        loc = _feature_location_for_dict(f, n, 0 if strand == 2 else strand)
        if loc is None:
            continue
        rec.features.append(SeqFeature(loc, type=ftype, qualifiers=quals))
    return rec


# ═══ In-Fusion (homology-directed) cloning — issue #18 ══════════════════════
# Takara's In-Fusion HD joins a linearized vector to a PCR insert that carries
# 15 bp of 5' homology to each vector end. Mechanistically the PRODUCT is
# exactly a Gibson product: an overlap-directed join. So this does NOT get a
# second assembly engine — `_simulate_infusion` delegates to
# `_simulate_gibson_assembly`, whose `_GIBSON_MIN_OVERLAP_BP` default is
# already 15, and whose overlap detection, body-length validation, feature
# shifting and origin-wrap re-merge are all debugged ([INV-85]/[INV-86]).
#
# What In-Fusion genuinely adds is the PRIMER DESIGN: the homology arms are
# taken from the user's own linearized vector, so no sequence is invented
# here — 15 is a LENGTH, not a site. And the design needs no new primer maths
# either: `_design_cloning_primers_raw` already builds
# `[tail][binding]` / `[rc(tail)][binding]` oligos with Tm-picked binding
# regions capped so tail+binding stays inside `_PRIMER_MAX_OLIGO_LEN`, so the
# arms go in where a restriction site normally would, with no padding.
# [INV-127]: the design IS the product, so `_design_infusion_primers` reports
# the amplicon it predicts and the tests feed that amplicon back through the
# assembly to prove the circle closes.

# Takara In-Fusion HD specifies 15 bp of homology per end. Same number as
# `_GIBSON_MIN_OVERLAP_BP` and deliberately a SEPARATE constant: they are the
# same length for different reasons (a kit's protocol vs an exonuclease
# chew-back floor), and tying them together would propagate a change in one
# to the other.
_INFUSION_HOMOLOGY_BP = 15

# Below this a homology arm stops being specific enough to direct the join.
# Not a measured threshold — a refusal floor. It is the SAME floor the
# assembly simulator enforces (an overlap too short to be specific is too
# short whichever kit is named on the tube), so it is defined once rather
# than repeated here and left to drift.
_INFUSION_MIN_HOMOLOGY_BP = _GIBSON_ASSEMBLY_MIN_FLOOR


def _design_infusion_primers(
    vector_seq: str,
    insert_template: str,
    start: int,
    end: int,
    *,
    homology_bp: int = _INFUSION_HOMOLOGY_BP,
    target_tm: float = 60.0,
    tm_profile: str = _TM_PROFILE_DEFAULT,
) -> dict:
    """Design In-Fusion primers for `insert_template[start:end]` into
    `vector_seq` (a LINEARIZED vector, already cut / PCR'd open).

    The product is ``vector + insert`` re-circularised, so the amplicon must
    carry the vector's two ends as homology arms:

        amplicon = vector[-h:] + insert + vector[:h]

        Forward: [vector 3' arm      ] [binding → on the insert]
        Reverse: [rc(vector 5' arm)  ] [← binding rc]

    `vector[-h:]` is the vector's 3' end, so it matches where the insert's 5'
    side will be joined; `vector[:h]` is the vector's 5' start, matched by the
    amplicon's 3' side. Getting these two the wrong way round still assembles
    — into the insert REVERSED — which is why the returned dict names each arm
    and the tests assert the product's insert orientation rather than just its
    length.

    Returns the `_design_cloning_primers_raw` dict plus `amplicon`,
    `homology_bp`, `vector_arm_5`/`vector_arm_3`, `product_len` and
    `insert_seq`; or ``{"error": ...}``.
    """
    vec = (vector_seq or "").upper()
    tpl = (insert_template or "").upper()
    try:
        if isinstance(homology_bp, bool):
            # `isinstance(True, int)` is True, so a stray bool otherwise
            # reads as 1 bp and the refusal message says "1 bp" for
            # `True` — the same bool trap `[INV-225]` records.
            raise TypeError("bool is not a homology length")
        h = int(homology_bp)
    except (TypeError, ValueError):
        return {"error": "homology_bp must be an integer"}
    if h < _INFUSION_MIN_HOMOLOGY_BP:
        return {"error": (f"homology of {h} bp is too short to direct the "
                          f"join (minimum {_INFUSION_MIN_HOMOLOGY_BP} bp; "
                          f"In-Fusion HD specifies "
                          f"{_INFUSION_HOMOLOGY_BP})")}
    if h >= _PRIMER_MAX_OLIGO_LEN:
        # Each primer is `arm + binding region`, and `_binding_max_len`
        # computes the binding as `_PRIMER_MAX_OLIGO_LEN - len(tail)`. An arm
        # at or past the whole budget drives that negative, so the binding
        # collapses to its floor and the designer returns an oligo hundreds
        # of bases long that nobody can order — with nothing said (audit
        # 2026-12-06). Refused with the number instead.
        return {"error": (f"a {h} bp homology arm leaves no room to anneal: "
                          f"each primer is the arm PLUS a binding region, and "
                          f"the synthesis budget this module designs to is "
                          f"{_PRIMER_MAX_OLIGO_LEN} nt. An arm that long is "
                          f"made by synthesis, not carried on a PCR primer.")}
    if not vec:
        return {"error": "the linearized vector has no sequence"}
    if len(vec) < 2 * h:
        # Both arms would be drawn from overlapping stretches of the same
        # short vector, so the amplicon's two ends would share bases and the
        # junction detection could not tell them apart.
        return {"error": (f"the linearized vector is {len(vec)} bp — too "
                          f"short to take two non-overlapping {h} bp "
                          f"homology arms")}
    if not tpl:
        return {"error": "the insert template has no sequence"}
    # Range-check the region rather than letting it clamp. Audit
    # 2026-11-27: `end=99999` on a 62 bp template silently produced
    # `template[5:]` — the user asked for a region that does not exist and
    # got a DIFFERENT one with no word said, the same silence class as
    # issue #31. A wrap (`end < start`) stays legal: the insert template
    # may itself be a plasmid.
    if not (0 <= int(start) <= len(tpl)) or not (0 <= int(end) <= len(tpl)):
        return {"error": (f"region [{start}, {end}) is outside the "
                          f"{len(tpl)} bp insert template")}
    arm_5 = vec[-h:]
    arm_3 = vec[:h]
    # `_design_cloning_primers_raw` reverse-complements its `site_3` when it
    # builds the reverse oligo, so pass the arm in VECTOR orientation and let
    # it do the RC — the same contract a restriction site goes in under.
    d = _design_cloning_primers_raw(
        tpl, int(start), int(end), arm_5, arm_3,
        name_5="vector 3' arm", name_3="vector 5' arm",
        target_tm=target_tm, padding="", tm_profile=tm_profile,
    )
    if "error" in d:
        return d
    insert = d.get("insert_seq", "") or ""
    d = dict(d)
    d["homology_bp"] = h
    d["vector_arm_5"] = arm_5
    d["vector_arm_3"] = arm_3
    d["amplicon"] = arm_5 + insert + arm_3
    d["product_len"] = len(vec) + len(insert)
    d["method"] = "in-fusion"
    return d


def _simulate_infusion(
    vector_seq: str,
    amplicon_seq: str,
    *,
    homology_bp: int = _INFUSION_HOMOLOGY_BP,
    vector_features: "list[dict] | None" = None,
    insert_features: "list[dict] | None" = None,
    vector_name: str = "vector",
    insert_name: str = "insert",
) -> dict:
    """Simulate the In-Fusion join of a linearized vector + a tailed amplicon.

    A thin, declared delegation to `_simulate_gibson_assembly`: the product of
    a homology-directed join does not depend on which enzyme mix made it, so
    a second engine here would be a second set of bugs. The result carries
    ``method: "in-fusion"`` and ``engine: "gibson"`` so a reader can see which
    code actually ran rather than inferring it.
    """
    # Validate the homology HERE too, not only in the designer. Audit
    # 2026-11-27: `min_overlap=0` (or negative) made the Gibson engine
    # accept every junction unconditionally, so an amplicon sharing NO
    # homology with the vector came back `success: True` with a 186 bp
    # product and `overlaps: [0, 0]` — a circle no enzyme would make,
    # reported as a clean assembly. The agent endpoint only type-checked
    # the value, so a client could reach it. This is the "`ok` beside a
    # result that did nothing" shape `[INV-207]` removed elsewhere.
    #
    # Refused through `_gibson_failure` so the result SHAPE is identical
    # to any other failed assembly — a caller reading `success` /
    # `errors` needs no special case for this one.
    try:
        h = int(homology_bp)
        if isinstance(homology_bp, bool):
            raise TypeError("bool is not a homology length")
    except (TypeError, ValueError):
        return dict(_gibson_failure(True, [
            f"homology_bp must be an integer, got "
            f"{type(homology_bp).__name__}"]),
            method="in-fusion", engine="gibson")
    if h < _INFUSION_MIN_HOMOLOGY_BP:
        return dict(_gibson_failure(True, [
            f"homology of {h} bp is below the {_INFUSION_MIN_HOMOLOGY_BP} "
            f"bp floor, so every junction would be accepted without "
            f"checking it (In-Fusion HD specifies "
            f"{_INFUSION_HOMOLOGY_BP} bp)"]),
            method="in-fusion", engine="gibson", homology_bp=h)
    out = _simulate_gibson_assembly(
        [
            {"name": vector_name, "sequence": (vector_seq or "").upper(),
             "features": list(vector_features or [])},
            {"name": insert_name, "sequence": (amplicon_seq or "").upper(),
             "features": list(insert_features or [])},
        ],
        min_overlap=h,
        circular=True,
    )
    out = dict(out)
    out["method"] = "in-fusion"
    out["engine"] = "gibson"
    out["homology_bp"] = h
    return out


# ═══ Gateway (recombinational) cloning — issue #18, the PLANNER half ════════
#
# WHAT THIS IS, AND WHAT IT DELIBERATELY IS NOT.
#
# Gateway is site-specific recombination between att sites: BP joins attB×attP
# to give attL+attR, LR joins attL×attR to give attB+attP, and site 1 pairs
# only with site 1, site 2 only with site 2. That STRUCTURE is what this code
# models, and it models it off the att sites the user's own files ANNOTATE.
#
# It does NOT emit a product SEQUENCE, and that refusal is the whole design
# rather than an omission. A product att site is a HYBRID — attL1 is attB1's
# left arm, the shared core, then attP1's right arm — so writing the product
# DNA requires knowing where each site's arms end. SpliceCraft's preset
# catalogue carries attR1/attR2 only; attB/attP/attL were not obtainable from
# a public record at the time this landed (GenBank's deposited Gateway
# constructs are overwhelmingly unannotated at the att sites), and `[INV-194]`
# is explicit that every preset sequence was EXTRACTED from a public record and
# never typed from memory — `[INV-206]` records the one mislabel that got
# through when that slipped. Inventing junction DNA in a cloning tool is the
# CATASTROPHIC class ([[project_primer_design_catastrophic]]): it would look
# right, assemble in silico, and be wrong at the bench.
#
# So the planner answers the questions it CAN answer exactly, from the
# annotation, and names the one it cannot:
#   * which molecule plays which role, inferred from its sites;
#   * whether the reaction is well-formed, and whether the 1/2 pairing holds
#     (a swapped pair is the classic Gateway failure);
#   * the cassette that transfers and the backbone that stays, both exact;
#   * the product size EXCLUDING the two junction sites, flagged as such;
#   * the reading frame of the cassette's own CDS, with `certified: False`
#     because the junction's contribution is unknown.
#
# To finish the sequence-level simulation, extract attB1/attB2/attP1/attP2/
# attL1/attL2 from a real annotated vector into `splicecraft_presets` with
# their accession provenance, the way the other 117 presets were built. The
# structure here does not change when that happens; `product_seq` becomes
# computable and `frame.certified` can become True.

# ONE regex identifies an att site, numbers 1-5, and the number then decides
# what it means: 1 and 2 are the two-site BP/LR reactions this planner models,
# 3-5 are MultiSite Pro and are refused BY NAME (they fall outside a `[12]`
# pattern, so a MultiSite construct used to arrive as "no annotated att
# sites" — a request to annotate what was already annotated).
#
# Deliberately one regex and one identification pass, not two. Audit
# 2026-12-06 (second pass): a separate MultiSite scan re-read raw `/note`
# prose unconditionally and so reintroduced, two functions later, the exact
# phantom-site bug `_gateway_tokens` had just been written to kill — a valid
# two-site vector carrying `/note="Standard 2-site vector (not MultiSite
# attL3/attL4)"` was refused as MultiSite. Identifying each feature ONCE
# means a feature whose label says `attL1` is attL1 and its note is never
# consulted at all.
_GATEWAY_SITE_RE = re.compile(r"\batt([BPLR])\s*([1-5])\b", re.IGNORECASE)

# BP: attB x attP -> attL (product) + attR (byproduct).
# LR: attL x attR -> attB (product) + attP (byproduct).
_GATEWAY_REACTIONS: "dict[str, dict]" = {
    "BP": {"roles": ("attB", "attP"), "product": "attL",
           "byproduct": "attR",
           "note": "BP: an attB-flanked fragment into an attP donor vector, "
                   "giving an attL entry clone"},
    "LR": {"roles": ("attL", "attR"), "product": "attB",
           "byproduct": "attP",
           "note": "LR: an attL entry clone into an attR destination vector, "
                   "giving an attB expression clone"},
}


def _gateway_tokens(text: object) -> "set[tuple[str, int]]":
    """The DISTINCT att identities named in one piece of text.

    A set, not the first match, because the COUNT is what separates a name
    from prose: ``"attR1"`` names one site, ``"between attR1 and attR2"``
    names two and is therefore a description of a neighbourhood rather than
    an identity (audit 2026-12-06 — that exact `/note`, on the ccdB CDS it
    belongs to, used to register a phantom attR1 site covering the whole
    stuffer, and the phantom then outvoted the real annotation).
    """
    return {("att" + m.group(1).upper(), int(m.group(2)))
            for m in _GATEWAY_SITE_RE.finditer(str(text or ""))}


def _gateway_sites(features: "list[dict] | None") -> "list[dict]":
    """The annotated att sites on one molecule, in coordinate order.

    Detected by ANNOTATION — the feature's label / name / standard_name,
    and `/note` only as a FALLBACK — never by sequence matching, because
    the sequences to match against are not in the tree (see the block
    comment above). Each hit is ``{kind, num, label, start, end, strand}``
    with `kind` one of attB/attP/attL/attR and `num` 1 or 2.

    The identity fields are read FIRST and `/note` only when they name
    nothing, because a label is what a feature IS while a note may merely
    MENTION a site — and a text naming two different att sites is dropped
    rather than resolved to whichever matched first. See `_gateway_tokens`.

    A molecule with no annotated att sites yields ``[]``, and the caller
    turns that into an explicit refusal rather than a silent "no reaction":
    an unannotated Gateway vector is the normal case for a file pulled off
    a repository, and telling the user to annotate it is a real answer.
    """
    out: "list[dict]" = []
    for f in (features or []):
        ident = _gateway_feature_ident(f)
        if ident is None or ident[1] not in (1, 2):
            continue
        kind, num = ident
        try:
            start = int(f.get("start", 0))
            end = int(f.get("end", 0))
        except (TypeError, ValueError):
            continue
        out.append({
            "kind":   kind,
            "num":    num,
            "label":  str(f.get("label") or f.get("name")
                          or f.get("standard_name") or f"{kind}{num}"),
            "start":  start,
            "end":    end,
            # THE canonical dict-model strand coercer (util L0), not a local
            # `== -1` test. Audit 2026-12-07: `-1 if f.get("strand") == -1
            # else 1` reads the string `"-1"` — what `JSON.stringify` of a
            # form field posts, and this endpoint takes raw user JSON — as
            # FORWARD, so a reverse-complement-stored entry clone transferred
            # its own backbone and the marker check then accused the user's
            # correct annotation of being swapped. It also laundered strand
            # 0 (arrowless, which the cloning simulators themselves emit)
            # into +1, reporting an orientation the annotation never claimed.
            # Same misread as issue #34, one subsystem over.
            "strand": _coerce_feature_strand(f.get("strand")),
        })
    out.sort(key=lambda s: (s["start"], s["end"]))
    return out


def _gateway_feature_ident(f, *, allow_note: bool = True,
                           ) -> "tuple[str, int] | None":
    """The ONE att identity a feature claims, or None.

    Identity fields (`label` / `name` / `standard_name`) are read first and
    `/note` only when they name nothing, because a label is what a feature
    IS while a note may merely MENTION a site. A text naming two different
    att sites is a description of a neighbourhood, not an identity, and
    yields None. See the block comment on `_GATEWAY_SITE_RE`.

    ``allow_note=False`` drops the `/note` fallback entirely — see
    `_gateway_multisite_labels` for why that asymmetry is deliberate.
    """
    if not isinstance(f, dict):
        return None
    ident: "set[tuple[str, int]]" = set()
    for k in ("label", "name", "standard_name"):
        ident |= _gateway_tokens(f.get(k))
    if len(ident) > 1:
        return None                   # names two sites at once: ambiguous
    if not ident:
        if not allow_note:
            return None
        ident = _gateway_tokens(f.get("note"))
        if len(ident) != 1:
            return None               # 0 = not a site; 2+ = prose about some
    return next(iter(ident))


def _gateway_multisite_labels(features: "list[dict] | None") -> "list[str]":
    """The MultiSite (att3/4/5) site names annotated on one molecule.

    **Identity fields only — no `/note` fallback**, biased toward false
    NEGATIVES on purpose, the same way `_fragment_has_backbone_marker` is.
    The two directions cost different things: a missed MultiSite annotation
    falls through to the ordinary 1/2 logic, which still has to find exactly
    one site 1 and one site 2 to plan anything, whereas a false positive
    REFUSES a valid two-site vector outright. An unlabelled feature whose
    note merely says "not a MultiSite attL3 vector" is prose, and real
    MultiSite att sites are labelled, not described.
    """
    found = set()
    for f in (features or []):
        ident = _gateway_feature_ident(f, allow_note=False)
        if ident is not None and ident[1] in (3, 4, 5):
            found.add(f"{ident[0]}{ident[1]}")
    return sorted(found)


def _gateway_role_of(sites: "list[dict]") -> "str | None":
    """The att KIND a molecule presents, or None when it is not one kind.

    A molecule carrying attL1+attL2 is an entry clone; one carrying
    attR1+attR2 is a destination vector. A molecule carrying a MIX of kinds
    is refused rather than guessed at — that is either a mis-annotation or a
    construct this planner does not model, and picking the majority kind
    would turn both into a confident wrong answer.
    """
    kinds = {s["kind"] for s in sites}
    if len(kinds) != 1:
        return None
    return kinds.pop()


def _gateway_sites_overlap(s1: dict, s2: dict, total: int) -> bool:
    """Do two att site spans share a base? Wrap-aware on both sides."""
    def _parts(s):
        a, b = int(s["start"]), int(s["end"])
        if total > 0 and b < a:          # the site itself crosses bp 0
            return [(a, total), (0, b)]
        return [(a, b)]
    return any(a1 < b2 and a2 < b1
               for a1, b1 in _parts(s1) for a2, b2 in _parts(s2))


def _gateway_cassette_span(sites: "list[dict]", total: int, *,
                           circular: bool,
                           ) -> "tuple[tuple[int, int, bool] | None, str]":
    """The span the reaction transfers, traversed from site **1 to site 2**.

    Returns ``((start, end, wraps_origin), "")`` or ``(None, reason)``.

    The traversal direction comes from the site NUMBERING, never from
    coordinate order. Audit 2026-12-06: this used to take
    ``sites[0]["end"] .. sites[1]["start"]`` after a ``(start, end)`` sort,
    which is the same span only while site 1 happens to sit at the lower
    coordinate. On a circular destination vector whose ccdB stuffer crosses
    bp 0 the sort puts attR2 first, and the planner then reported the 3,175 bp
    AmpR/ori BACKBONE as the dropout and the 575 bp stuffer as the backbone —
    `ok: True`, no warning, the two halves of the answer exchanged.

    On a LINEAR molecule site 1 must precede site 2; a reversed product
    (swapped PCR primers, `attB2 — insert — attB1`) is refused by name
    rather than reported as a normal forward transfer.
    """
    if len(sites) != 2:
        return None, "there must be exactly two att sites"
    by_num = {int(s["num"]): s for s in sites}
    if set(by_num) != {1, 2}:
        return None, "the two att sites must be numbered 1 and 2"
    # Bounds are checked UNCONDITIONALLY. Audit 2026-11-27: the guard was
    # `if total and not (...)`, so a molecule with an empty sequence
    # (total == 0) skipped it entirely and the planner reported a 300 bp
    # cassette out of a record holding no DNA.
    if total <= 0:
        return None, "the molecule holds no DNA"
    s1, s2 = by_num[1], by_num[2]
    # EVERY edge of BOTH sites, not just the two that bound the cassette.
    # Audit 2026-12-07: only the two INNER edges were range-checked, so
    # site 1's start and site 2's end were free. An att site annotated at
    # `9000..100` on a 4,000 bp vector therefore passed, and `_feat_len`
    # read its span as NEGATIVE — which inflated `backbone_bp` to 7,875 and
    # `product.bp_excluding_junctions` to 8,775 on a molecule 4,000 bp long,
    # `ok: True`, no warning. A zero-length site is refused in the same pass:
    # a real att site is 25-125 bp, `start == end` is a broken annotation,
    # and the planner used to measure a confident cassette from its edge.
    for s in (s1, s2):
        a, b = int(s["start"]), int(s["end"])
        if not (0 <= a <= total and 0 <= b <= total):
            return None, (f"the {s['label']!r} annotation lies outside the "
                          f"sequence — it spans {a}..{b} on a {total} bp "
                          f"molecule")
        if a == b:
            return None, (f"the {s['label']!r} annotation is zero-length, so "
                          f"it holds no DNA and cannot bound a cassette")
    # BOTH sites on the minus strand means the molecule is STORED reverse-
    # complemented, so the biological 1 -> 2 direction runs in DECREASING
    # forward coordinates and the cassette is `site2.end .. site1.start`.
    # Audit 2026-12-06 (second pass): the first cut of this fix reverse-
    # complemented the cassette SEQUENCE for that case but left the
    # traversal pointing forward, so a perfectly ordinary reverse-
    # complemented pENTR returned its 2,160 bp KanR/ori BACKBONE as the
    # cassette — and then the backbone-marker check below dutifully warned
    # that the sites were swapped. A saved-flipped plasmid is routine, not
    # exotic. Mixed strands keep the forward reading: on a real
    # preset-annotated pDEST attR1 is -1 and attR2 is +1 (see the note in
    # `_gateway_plan`), and that case is already correct forward.
    flipped = (s1["strand"] == -1 and s2["strand"] == -1)
    if flipped:
        inner_start, inner_end = int(s2["end"]), int(s1["start"])
    else:
        inner_start, inner_end = int(s1["end"]), int(s2["start"])
    # Checked BEFORE the arc below, because on a circle every pair of sites
    # has a well-defined 1 -> 2 arc — including a pair that overlaps, whose
    # arc is the long way round the molecule. Geometry alone would therefore
    # hand back a confident cassette for two annotations sitting on top of
    # each other.
    if _gateway_sites_overlap(s1, s2, total):
        return None, ("the two att sites OVERLAP, so there is no DNA "
                      "between them to transfer")
    if not circular:
        if inner_end < inner_start:
            return None, (
                "site 2 lies UPSTREAM of site 1 on this linear molecule, so "
                "the cassette would transfer reversed — on a PCR product "
                "that is swapped primers, which is invisible at the bench "
                "until the clone comes back backwards")
        if inner_end == inner_start:
            return None, "the two att sites abut, leaving nothing between them"
        return (inner_start, inner_end, False), ""
    # Circular: total == 0 as a position, so normalise both edges into
    # [0, total) and let the 1 -> 2 arc wrap the origin when it needs to.
    inner_start %= total
    inner_end %= total
    if inner_start == inner_end:
        return None, "the two att sites abut, leaving nothing between them"
    return (inner_start, inner_end, inner_end < inner_start), ""


def _gateway_feat_in_arc(f: dict, start: int, end: int, total: int,
                         wraps: bool) -> bool:
    """Is feature ``f`` inside the arc ``[start, end)`` of a circular molecule?

    Judged on the feature's wrap-aware MIDPOINT (sacred invariant #5), so a
    feature that merely overlaps an att site is attributed to the side it
    mostly lies on instead of to both.
    """
    if not isinstance(f, dict) or total <= 0:
        return False
    try:
        fs, fe = int(f.get("start", 0)), int(f.get("end", 0))
    except (TypeError, ValueError):
        return False
    mid = (fs + (((fe - fs) % total) // 2)) % total
    return (mid >= start or mid < end) if wraps else (start <= mid < end)


def _gateway_plan(reaction: str, mol_a: dict, mol_b: dict) -> dict:
    """Plan + validate a Gateway BP or LR reaction between two molecules.

    Each molecule is ``{name, sequence, features, circular?}`` with
    `features` in engine-dict form (``start``/``end``/``strand``/``label``).
    Roles are INFERRED from the annotated att kinds rather than taken from
    the argument order, so passing the entry clone second is not an error —
    but two molecules of the same kind is, and so is a mixture.

    Returns a dict that always carries `ok`, `reaction`, `errors` and
    `warnings`, and on success also `roles`, `cassette`, `backbone`,
    `pairing`, `product`, `byproduct` and `frame`.

    `product.bp_excluding_junctions` is exact; `product.bp` is deliberately
    ABSENT, because the two product att sites are hybrids whose lengths this
    tree cannot derive (see the block comment). `frame.certified` is always
    False for the same reason — the junction's base contribution is unknown,
    so an end-to-end frame claim would be an invention.
    """
    rxn = str(reaction or "").strip().upper()
    if rxn not in _GATEWAY_REACTIONS:
        return {"ok": False, "reaction": rxn, "errors": [
            f"unknown reaction {reaction!r} — Gateway reactions modelled "
            f"here are {', '.join(sorted(_GATEWAY_REACTIONS))}"],
            "warnings": []}
    spec = _GATEWAY_REACTIONS[rxn]
    want_a, want_b = spec["roles"]
    errors: "list[str]" = []
    warnings: "list[str]" = []

    mols = []
    for mol in (mol_a, mol_b):
        if not isinstance(mol, dict):
            return {"ok": False, "reaction": rxn, "warnings": [],
                    "errors": ["each molecule must be a dict with "
                               "name / sequence / features"]}
        seq = str(mol.get("sequence") or "").upper()
        feats_raw = mol.get("features")
        sites = _gateway_sites(feats_raw)
        mols.append({
            "name":     str(mol.get("name") or "molecule"),
            "sequence": seq,
            "total":    len(seq),
            "circular": bool(mol.get("circular", True)),
            "sites":    sites,
            # Kept for the backbone-marker arc check below, which needs every
            # feature and not just the att sites.
            "features_raw": feats_raw if isinstance(feats_raw, list) else [],
            "multisite": _gateway_multisite_labels(
                feats_raw if isinstance(feats_raw, list) else []),
            "role":     _gateway_role_of(sites),
        })

    # ── Refusals that make the answer impossible ────────────────────────
    for m in mols:
        if not m["sequence"]:
            errors.append(
                f"{m['name']!r} has no sequence — a reaction cannot be "
                f"planned against a molecule with no DNA.")
        elif m["multisite"]:
            errors.append(
                f"{m['name']!r} carries MultiSite att sites "
                f"({', '.join(m['multisite'])}). This planner models the "
                f"two-site BP and LR reactions only; a MultiSite Pro "
                f"assembly joins three or more fragments in one reaction "
                f"and its pairing rules are not implemented here. It is "
                f"refused rather than planned as if the extra sites were "
                f"not there.")
        elif not m["sites"]:
            errors.append(
                f"{m['name']!r} has no annotated att sites. This planner "
                f"reads att sites from ANNOTATION, not from sequence — "
                f"annotate them (Features > add, or import the "
                f"'attR1 (Gateway)' / 'attR2 (Gateway)' presets) and "
                f"re-run.")
        elif m["role"] is None:
            kinds = sorted({s["kind"] for s in m["sites"]})
            errors.append(
                f"{m['name']!r} carries a MIXTURE of att kinds "
                f"({', '.join(kinds)}). That is either a mis-annotation or "
                f"a construct this planner does not model; it will not "
                f"guess which kind is meant.")
    if errors:
        return {"ok": False, "reaction": rxn, "errors": errors,
                "warnings": warnings}

    roles = {m["role"]: m for m in mols}
    if len(roles) != 2:
        return {"ok": False, "reaction": rxn, "warnings": warnings,
                "errors": [
                    f"both molecules present {mols[0]['role']} sites — "
                    f"a {rxn} reaction needs one {want_a} and one "
                    f"{want_b} partner."]}
    missing = [w for w in (want_a, want_b) if w not in roles]
    if missing:
        have = ", ".join(sorted(roles))
        return {"ok": False, "reaction": rxn, "warnings": warnings,
                "errors": [
                    f"a {rxn} reaction needs {want_a} x {want_b}; these "
                    f"molecules present {have}. "
                    f"{spec['note']}."]}

    src, dst = roles[want_a], roles[want_b]

    # ── Two sites, numbered 1 and 2, on each partner ────────────────────
    for m, want in ((src, want_a), (dst, want_b)):
        nums = sorted(s["num"] for s in m["sites"])
        if nums != [1, 2]:
            errors.append(
                f"{m['name']!r} must carry exactly one {want}1 and one "
                f"{want}2; found {nums or 'none'}.")
    if errors:
        return {"ok": False, "reaction": rxn, "errors": errors,
                "warnings": warnings}

    # ── Directionality: 1 pairs with 1, 2 with 2 ────────────────────────
    # The classic Gateway failure is a construct whose sites pair 1->2, and
    # it is invisible at the bench until the clone comes back wrong, so it
    # is checked explicitly rather than assumed from the numbering.
    pairing = []
    for num in (1, 2):
        s_site = next(s for s in src["sites"] if s["num"] == num)
        d_site = next(s for s in dst["sites"] if s["num"] == num)
        pairing.append({
            "num": num,
            "from": {"molecule": src["name"], "label": s_site["label"],
                     "kind": s_site["kind"], "strand": s_site["strand"]},
            "to":   {"molecule": dst["name"], "label": d_site["label"],
                     "kind": d_site["kind"], "strand": d_site["strand"]},
            "product_site": f"{spec['product']}{num}",
        })

    # NOT CHECKED, deliberately: an intramolecular "inversion" verdict from
    # the two sites' relative strands. Audit 2026-12-06 removed one. That is
    # Cre/loxP reasoning — it needs two sites of the SAME specificity, and
    # Gateway's whole point is that the 1 and 2 sites carry DIFFERENT overlap
    # regions and therefore cannot recombine with each other. The warning was
    # also inverted in practice: this tree's own `attR1 (Gateway)` and
    # `attR2 (Gateway)` presets share a 110 bp P-arm prefix and are both
    # stored P-arm -> B-arm, while a real destination vector reads
    # attR1[B..P] - ccdB - attR2[P..B]. So annotating a CORRECT pDEST from
    # the presets this planner's own error message tells you to import put
    # attR1 on -1 and attR2 on +1 and warned about every one of them, while a
    # broken tandem attR1(+)/attR2(+) vector passed with zero warnings.
    # The strands are reported as data in `pairing` instead.

    # ── What moves, and what stays ──────────────────────────────────────
    cas, why = _gateway_cassette_span(src["sites"], src["total"],
                                      circular=src["circular"])
    if cas is None:
        return {"ok": False, "reaction": rxn, "warnings": warnings,
                "errors": [
                    f"could not resolve the cassette between the two "
                    f"{want_a} sites on {src['name']!r}: {why}."]}
    cas_start, cas_end, cas_wraps = cas
    cassette_bp = _feat_len(cas_start, cas_end, src["total"])

    dst_inner, why = _gateway_cassette_span(dst["sites"], dst["total"],
                                            circular=dst["circular"])
    if dst_inner is None:
        return {"ok": False, "reaction": rxn, "warnings": warnings,
                "errors": [
                    f"could not resolve the region between the two "
                    f"{want_b} sites on {dst['name']!r}: {why}."]}
    drop_start, drop_end, drop_wraps = dst_inner
    dropout_bp = _feat_len(drop_start, drop_end, dst["total"])
    # Wrap-aware, because an att site that itself crosses bp 0 has
    # `end < start` and a bare subtraction made this NEGATIVE, inflating
    # `backbone_bp` past the molecule's own length.
    backbone_bp = max(0, dst["total"] - dropout_bp
                      - sum(_feat_len(int(s["start"]), int(s["end"]),
                                      dst["total"]) for s in dst["sites"]))

    # Which arc is the cassette is settled by the site NUMBERING above, never
    # by size — "the smaller fragment is the payload" is the heuristic this
    # tree refuses everywhere else. The groundable cross-check is the one
    # `_check_acceptor_vector` uses: the arc carrying the origin / resistance
    # marker is the BACKBONE, so finding that marker INSIDE the 1 -> 2 arc
    # means the two sites are swapped or mis-annotated.
    for m, span, wraps, what in ((src, (cas_start, cas_end), cas_wraps,
                                  "cassette"),
                                 (dst, (drop_start, drop_end), drop_wraps,
                                  "dropout")):
        if not m["circular"]:
            continue
        feats = [f for f in (m["features_raw"] or []) if isinstance(f, dict)]
        inside = [f for f in feats
                  if _gateway_feat_in_arc(f, span[0], span[1], m["total"],
                                          wraps)]
        outside = [f for f in feats if f not in inside]
        if (_frag_carries_backbone_marker({"features": inside})
                and not _frag_carries_backbone_marker({"features": outside})):
            warnings.append(
                f"the {what} resolved on {m['name']!r} — the arc from site 1 "
                f"to site 2 — carries this molecule's origin / resistance "
                f"marker, which belongs to the BACKBONE. The two att sites "
                f"are most likely swapped or mis-annotated: check which is "
                f"1 and which is 2 before relying on this plan.")

    # Reading frame of the cassette's own coding content. The junction's
    # contribution is unknowable here, so this is reported and NOT certified.
    cassette_seq = (_slice_circular(src["sequence"], cas_start, cas_end)
                    if cas_wraps else src["sequence"][cas_start:cas_end])
    # Both substrate sites on the minus strand means the molecule is STORED
    # reverse-complemented relative to the att convention, so the cassette's
    # sense strand is the reverse complement of the arc we just traversed.
    # Without this, `cassette_starts_with_atg` read the wrong strand and
    # answered False for a cassette that does start with ATG.
    if src["sites"] and all(s["strand"] == -1 for s in src["sites"]):
        cassette_seq = _rc(cassette_seq)
    frame = {
        "certified": False,
        "reason": ("the product att sites are hybrids whose length this "
                   "build cannot derive, so the number of bases between "
                   "the junction and the start codon is unknown. Check the "
                   "fusion frame against your vector's own documentation."),
        "cassette_bp": cassette_bp,
        "cassette_bp_mod_3": cassette_bp % 3,
        "cassette_starts_with_atg": cassette_seq[:3] == "ATG",
    }

    return {
        "ok": True,
        "reaction": rxn,
        "note": spec["note"],
        "roles": {
            want_a: src["name"],
            want_b: dst["name"],
        },
        "pairing": pairing,
        "cassette": {
            "molecule": src["name"],
            "start": cas_start, "end": cas_end, "bp": cassette_bp,
            "start_1based": cas_start + 1, "end_1based": cas_end,
            # Labelled, not hidden ([INV-215]): when the arc crosses bp 0,
            # `end < start` and every consumer has to know that before it
            # slices.
            "wraps_origin": cas_wraps,
        },
        "backbone": {
            "molecule": dst["name"],
            "bp": backbone_bp,
            "dropout_bp": dropout_bp,
            "dropout_start": drop_start, "dropout_end": drop_end,
            "dropout_wraps_origin": drop_wraps,
            "note": (f"the {dropout_bp} bp between {want_b}1 and {want_b}2 "
                     f"on {dst['name']!r} is replaced by the cassette"),
        },
        "product": {
            "site_pair": [f"{spec['product']}1", f"{spec['product']}2"],
            "bp_excluding_junctions": cassette_bp + backbone_bp,
            "bp_unknown_because": (
                "the two product att sites are hybrids of the substrate "
                "sites' arms, and this build does not carry the attB / "
                "attP / attL sequences needed to size them. Nothing is "
                "invented to fill the gap."),
        },
        "byproduct": {
            "site_pair": [f"{spec['byproduct']}1",
                          f"{spec['byproduct']}2"],
            "note": (f"the reaction also yields the {spec['byproduct']} "
                     f"byproduct carrying the {dropout_bp} bp dropout"),
        },
        "frame": frame,
        "sequence_simulation": {
            "available": False,
            "reason": ("Gateway product DNA is not emitted: see "
                       "`product.bp_unknown_because`. The reaction "
                       "STRUCTURE above is exact."),
        },
        "errors": [],
        "warnings": warnings,
    }


# ═══ Traditional (restriction) cloning simulation — moved from the hub ═══════
# Ligation primitives + the cut-paste cloning sims ([INV-127]: the design IS
# the product). Enzyme catalog via _state._all_enzymes_hook.

def _label_disrupted_split_features(features: "list[dict]",
                                     enzymes: "list[str] | None" = None,
                                     *, total: int = 0) -> None:
    """In-place: a feature split across a cloning cut (tagged ``_split`` head/
    tail by `_split_features_at_cuts`) had a cut site land INSIDE it — e.g.
    cloning into lacZα's MCS knocks the gene out. Mark each surviving half as
    disrupted: append `` (disrupted)`` to its label (once) and record a note
    naming the cut enzyme(s), so the product shows the broken feature as two
    flanking pieces instead of an intact one. Render-only — coords untouched.
    Idempotent (skips a half already marked); leaves un-split features (the
    carried-over insert annotations) alone.

    ``total`` (the product length) enables the second, stronger test: a
    feature carrying ``_split_full_len`` that now covers FEWER bases than it
    did in its parent is partial, whatever its tags say. That catches the
    piece the ``_split`` tag cannot see — an origin-split half is tagged
    ``_wrap_origin_split``, not ``_split``, because no cut fell inside IT,
    so a 6 bp KpnI site straddling bp 0 whose other half left with the
    discarded fragment came through the clone labelled plain ``KpnI`` while
    covering only ``GGTAC``. A 5-base "KpnI site" reads as intact and is
    not (found by property fuzz, 2026-09-12; present since the origin-split
    handling landed)."""
    enz = sorted({e for e in (enzymes or []) if e})
    where = f" ({'/'.join(enz)} cut site inside it)" if enz else ""

    def _is_short(f: dict) -> bool:
        """True when the piece covers less than its pre-cut length. Never
        raises: a hand-edited feature list can carry junk in any field, and
        a cloning run must not die on an annotation it can't measure."""
        if total <= 0:
            return False
        try:
            full = int(f.get("_split_full_len") or 0)
            if full <= 0:
                return False
            return _feat_len(int(f["start"]), int(f["end"]), total) < full
        except (KeyError, TypeError, ValueError):
            return False

    for f in features:
        # head/tail = split across fragments; whole = cut(s) inside it but the
        # remnant stayed in one fragment (an excised middle, e.g. a lacZ MCS);
        # mid = this whole fragment lies INSIDE the feature, so it was cut on
        # BOTH sides — disrupted by definition (the excised lacZ-MCS stuffer
        # itself, which endpoint-slotting used to drop entirely).
        if f.get("_disrupted"):
            continue
        if (f.get("_split") not in ("head", "tail", "whole", "mid")
                and not _is_short(f)):
            continue
        base = str(f.get("label") or f.get("type") or "feature")
        if "(disrupted)" not in base:
            f["label"] = f"{base} (disrupted)"
        tag = f"Disrupted by the cloning insertion{where}."
        note = str(f.get("note") or "").strip()
        f["note"] = f"{note}; {tag}" if note else tag
        f["_disrupted"] = True


def _rejoin_origin_split_features(features: "list[dict]",
                                  total: int) -> "list[dict]":
    """Put back together the two halves of an origin-spanning feature that
    survived a digest+ligation side by side.

    A feature that wraps bp 0 of a circular input is stored with ``end <
    start`` (sacred invariant #8/#9) and `_split_features_at_cuts` HAS to
    halve it at the origin before slotting, tagging the pieces
    ``_wrap_origin_split`` head/tail with a shared ``_wrap_origin_group``.
    When the ligated product happens to place those pieces back together —
    which is the normal outcome for a T-DNA border, marker or operon nowhere
    near the cloning site — nothing used to rejoin them, so a 25 bp right
    border came out of `carry_annotations` as two adjacent 12 bp features
    with the same name. The bases were right; the annotation said the border
    was in two pieces, which is exactly what an "is my border intact" check
    is looking for.

    Merges a pair when it is contiguous in the product — directly
    (``a.end == b.start``) or across the product's own origin
    (``a.end == total`` and ``b.start == 0``, which re-creates a wrap
    feature). A pair the cloning genuinely separated is left alone as two
    pieces, because that IS what happened to it. Returns a new list."""
    by_group: "dict[str, list[dict]]" = {}
    for f in features:
        gid = f.get("_wrap_origin_group")
        if gid and f.get("_wrap_origin_split") in ("head", "tail"):
            by_group.setdefault(str(gid), []).append(f)

    merged_ids: "set[int]" = set()
    replacements: "list[dict]" = []
    for halves in by_group.values():
        if len(halves) != 2:
            continue
        a, b = halves
        if int(a.get("strand", 1) or 1) != int(b.get("strand", 1) or 1):
            continue
        try:
            a_s, a_e = int(a["start"]), int(a["end"])
            b_s, b_e = int(b["start"]), int(b["end"])
        except (KeyError, TypeError, ValueError):
            continue
        if a_e == b_s:
            start, end = a_s, b_e
            first, second = a, b
        elif b_e == a_s:
            start, end = b_s, a_e
            first, second = b, a
        elif total and a_e == total and b_s == 0:
            start, end = a_s, b_e          # wraps the product's own origin
            first, second = a, b
        elif total and b_e == total and a_s == 0:
            start, end = b_s, a_e
            first, second = b, a
        else:
            continue                        # genuinely separated — leave it
        # Contiguous is necessary but NOT sufficient: when a cut also fell
        # inside one half, the piece that reached this product can be short,
        # and merging it produced a feature that LOOKED whole while covering
        # fewer bases than its parent (a 6 bp KpnI site coming through as a
        # 5 bp "KpnI"). Merge only when the halves reconstitute the pre-cut
        # length; otherwise leave them for the disrupted pass.
        full = int(a.get("_split_full_len") or b.get("_split_full_len") or 0)
        if full > 0 and _feat_len(start, end, total) != full:
            continue
        keep = a if a.get("_wrap_origin_split") == "tail" else b
        rejoined = {k: v for k, v in keep.items()
                    if k not in ("_wrap_origin_split", "_wrap_origin_group",
                                  "_split", "_split_full_len")}
        rejoined["start"], rejoined["end"] = start, end
        # A spliced feature halved at the origin rejoins its EXONS too, in
        # traversal order (the half that comes first in the product first).
        # `_feat_dict_set_spans` re-derives the same bounds computed above
        # from that ordered span list, and drops `parts` again when the two
        # halves turn out to reconstitute a contiguous feature — so a plain
        # wrap keeps coming back as a plain wrap. Only entered when an exon
        # list is actually present, leaving the non-spliced path untouched.
        if (isinstance(first.get("parts"), (list, tuple))
                or isinstance(second.get("parts"), (list, tuple))):
            _spans = (_feat_dict_spans(first, total)
                      + _feat_dict_spans(second, total))
            _feat_dict_set_spans(rejoined, _spans, total)
        else:
            rejoined.pop("parts", None)
        replacements.append(rejoined)
        merged_ids |= {id(a), id(b)}

    if not replacements:
        return list(features)
    out = [f for f in features if id(f) not in merged_ids]
    out.extend(replacements)
    return out


def _rejoin_cut_split_features(features: "list[dict]", total: int,
                                *, top_seq: str = "") -> "list[dict]":
    """Put back together a feature the CLONING CUT halved, when the ligated
    product reassembled it. Sibling of `_rejoin_origin_split_features` — same
    symptom, the other split.

    A cut that lands inside an annotated feature makes two pieces (tagged
    ``_split`` head/tail/mid by `_split_features_at_cuts`), and the pieces
    ride into the product on different fragments. For the cloning site
    ITSELF that is the normal, intended outcome: a directional EcoRI + KpnI
    clone regenerates both sites, the vector contributing ``G`` and the
    insert ``AATTC``. They arrive as two separate feature dicts from two
    different parents, nothing merged them, and the disrupted pass then
    tagged BOTH — so a product whose EcoRI site is intact and uniquely
    cuttable showed ``EcoRI (disrupted)`` twice, which is exactly what an
    "is my cloning site still there" check reads as destroyed (agent field
    report 2026-09-12).

    A run of pieces is merged only when it is PROVABLY whole again:

      * contiguous in the product (each ``end == next.start``), including
        across the product origin, which is where the closing junction's
        site lands;
      * same label, type and strand;
      * the covered length equals ``_split_full_len``, the length the
        feature had before the cut — so the lacZα case (cut twice, stuffer
        excised, the halves NOT adjacent) stays disrupted, and so does a
        self-ligation that puts two halves together but short;
      * and when the label names an enzyme whose recognition site is the
        same length as the merged span, the bases must actually spell that
        site (forward or reverse-complement). A mis-annotated site cannot
        talk its way to "intact".

    Anything still in pieces is left exactly as it was, for
    `_label_disrupted_split_features` to mark. Returns a new list."""
    total = int(total)
    if total <= 0:
        return list(features or [])

    def _full_len(f) -> int:
        """The feature's pre-cut length, or 0 when it can't be measured.
        Never raises: a hand-edited GenBank can put anything in a field,
        and an unmeasurable annotation must drop out of the merge rather
        than take the cloning run with it."""
        try:
            return int(f.get("_split_full_len") or 0)
        except (TypeError, ValueError):
            return 0

    cand = [f for f in (features or [])
            if isinstance(f, dict)
            and f.get("_split") in ("head", "tail", "mid")
            and not f.get("_disrupted")
            and _full_len(f) > 0]
    if len(cand) < 2:
        return list(features or [])

    groups: "dict[tuple, list[dict]]" = {}
    for f in cand:
        try:
            # Force the coordinate conversion here so a fuzzy bound (a
            # hand-edited GenBank, a caller-built feature list) drops out
            # of the MERGE rather than out of the cloning run.
            _ = int(f["start"]) + int(f["end"])
            strand_raw = f.get("strand", 1)
            _lbl = str(f.get("label") or f.get("type") or "")
            # A RESTRICTION-SITE annotation groups ACROSS strands; everything
            # else keeps strand in the key.
            #
            # In a reverse orientation `_rc_fragment` flips the insert's
            # features to the opposite strand while the vector's keep theirs,
            # so the two halves of one REGENERATED site carry different
            # strands, never landed in the same group, and both shipped
            # tagged "(disrupted)" — on a site that is demonstrably intact
            # and unique in the product. ([INV-190] was only ever fixed for
            # the forward orientation.) A site cannot be merged wrongly:
            # below, a run must be CONTIGUOUS, cover exactly
            # `_split_full_len`, and spell that enzyme's recognition sequence
            # on one strand or the other. For a NON-enzyme label the base
            # check cannot run, so opposite strands still never merge.
            _cross_strand = _enzyme_signature(
                _lbl.replace("(disrupted)", "").strip()) is not None
            key = (_lbl,
                   str(f.get("type") or ""),
                   # 0 and None both mean "no direction" — same group.
                   0 if (_cross_strand or strand_raw is None)
                   else int(strand_raw),
                   _full_len(f))
        except (KeyError, TypeError, ValueError):
            continue
        groups.setdefault(key, []).append(f)

    merged_ids: "set[int]" = set()
    replacements: "list[dict]" = []
    for (label, _ftype, _strand, full_len), pieces in groups.items():
        if len(pieces) < 2:
            continue
        pieces = sorted(pieces, key=lambda d: (int(d["start"]), int(d["end"])))
        runs: "list[list[dict]]" = []
        cur = [pieces[0]]
        for nxt in pieces[1:]:
            if int(cur[-1]["end"]) == int(nxt["start"]):
                cur.append(nxt)
            else:
                runs.append(cur)
                cur = [nxt]
        runs.append(cur)
        # A run that finishes exactly at the product's end continues into the
        # one that starts at 0 — the closing junction's site is split there.
        if (len(runs) > 1 and int(runs[-1][-1]["end"]) == total
                and int(runs[0][0]["start"]) == 0):
            runs[0] = runs[-1] + runs[0]
            runs.pop()
        for run in runs:
            if len(run) < 2:
                continue
            covered = sum(_feat_len(int(x["start"]), int(x["end"]), total)
                           for x in run)
            if covered != full_len:
                continue
            start, end = int(run[0]["start"]), int(run[-1]["end"])
            if start == end:
                continue
            if top_seq:
                bases = (top_seq[start:end] if end > start
                          else top_seq[start:] + top_seq[:end]).upper()
                sig = _enzyme_signature(
                    label.replace("(disrupted)", "").strip())
                if sig is not None and len(sig[0]) == len(bases):
                    site = sig[0].upper()
                    if not (_iupac_pattern(site).fullmatch(bases)
                            or _iupac_pattern(_rc(site)).fullmatch(bases)):
                        continue
            rejoined = {k: v for k, v in run[0].items()
                         if k not in ("_split", "_split_full_len",
                                      "_wrap_origin_split",
                                      "_wrap_origin_group")}
            rejoined["start"], rejoined["end"] = start, end
            # Exons rejoin in RUN order, which is already the traversal order
            # (the pieces are sorted, then rotated when the run continues
            # across the product origin). Same `_feat_dict_set_spans` call as
            # the origin pass: it reproduces the bounds just computed and
            # drops `parts` when the pieces turn out contiguous.
            if any(isinstance(x.get("parts"), (list, tuple)) for x in run):
                _spans: "list[list[int]]" = []
                for x in run:
                    _spans.extend(_feat_dict_spans(x, total))
                _feat_dict_set_spans(rejoined, _spans, total)
            else:
                rejoined.pop("parts", None)
            replacements.append(rejoined)
            merged_ids |= {id(x) for x in run}

    if not replacements:
        return list(features or [])
    out = [f for f in (features or []) if id(f) not in merged_ids]
    out.extend(replacements)
    return out


def _ends_compatible(end_a: dict, end_b: dict) -> bool:
    """Return True if two fragment edges can ligate. Same kind +
    matching overhang sequence (both stored top-strand-canonical). A
    `linear` edge never ligates."""
    ka, kb = end_a.get("kind"), end_b.get("kind")
    if ka == "linear" or kb == "linear":
        return False
    if ka != kb:
        return False
    return end_a.get("overhang_seq", "") == end_b.get("overhang_seq", "")


def _shifted_feature(f: dict, shift: int) -> dict:
    """A copy of engine feature dict `f` moved `shift` bp along the molecule —
    bounds AND exons.

    Every site that moves a feature must move its `parts` too: shifting only
    `start`/`end` leaves the bounds on the right bases and the exons on the
    wrong ones, and a spliced CDS then translates to garbage (audit
    2026-10-23 found three such sites after `[INV-221]`). The exon list is
    COPIED, never shifted in place — `{**f}` shares the input's list object,
    and a fragment is shifted once per simulated orientation. A malformed or
    single-span `parts` is dropped: absent is the contract for "contiguous".
    """
    nf = {
        **f,
        "start": int(f.get("start", 0)) + shift,
        "end":   int(f.get("end",   0)) + shift,
    }
    raw = f.get("parts")
    if isinstance(raw, (list, tuple)) and len(raw) > 1:
        moved: "list[list[int]]" = []
        for p in raw:
            try:
                moved.append([int(p[0]) + shift, int(p[1]) + shift])
            except (TypeError, ValueError, IndexError, KeyError):
                moved = []
                break
        if moved:
            nf["parts"] = moved
            return nf
    nf.pop("parts", None)
    return nf


def _ligate_fragments(a: dict, b: dict) -> "dict | None":
    """Ligate `a.right` to `b.left`. Returns merged fragment (linear),
    or None if the overhangs are incompatible. The merged top strand
    is `a.top_seq + b.top_seq` (overhang bases live in whichever piece's
    top strand carried them — see the canonicalisation comment above).
    Features from `b` are shifted by `len(a.top_seq)`."""
    if not _ends_compatible(a["right"], b["left"]):
        return None
    shift = len(a["top_seq"])
    merged_feats = [{**f, "parts": [list(p) for p in f["parts"]]}
                    if isinstance(f.get("parts"), (list, tuple)) else dict(f)
                    for f in a["features"]]
    merged_feats.extend(_shifted_feature(f, shift) for f in b["features"])
    return {
        "top_seq":      a["top_seq"] + b["top_seq"],
        "left":         a["left"],
        "right":        b["right"],
        "features":     merged_feats,
        "source_label": (f"{a['source_label']}+{b['source_label']}"
                         if a["source_label"] or b["source_label"] else ""),
    }


def _close_circular(frag: dict) -> "dict | None":
    """Close a linear fragment into a circle by ligating its right + left
    edges. Returns ``{top_seq, features, source_label, circular: True}``
    or None if the ends don't match."""
    if not _ends_compatible(frag["right"], frag["left"]):
        return None
    return {
        "top_seq":      frag["top_seq"],
        # Copy the exon list too — `dict(f)` is shallow, so the closed
        # circle would otherwise share `parts` with the linear fragment it
        # came from and the rejoin passes below would edit both.
        "features":     [{**f, "parts": [list(p) for p in f["parts"]]}
                         if isinstance(f.get("parts"), (list, tuple))
                         else dict(f)
                         for f in frag["features"]],
        "source_label": frag["source_label"],
        "circular":     True,
    }


@_timed("op.simulate_traditional_cloning")
def _simulate_traditional_cloning(insert_frag: dict,
                                    vector_frag: dict,
                                   ) -> dict:
    """Try to ligate `insert_frag` into `vector_frag` in both possible
    orientations, returning a result dict:

      ``{
          "forward":  {"top_seq", "features", "compatible": bool},
          "reverse":  {"top_seq", "features", "compatible": bool},
          "warnings": [str, ...],
          "errors":   [str, ...],
        }``

    `forward` = vector + insert as supplied; `reverse` = vector + RC of
    insert. `compatible` is True when the overhangs actually permit
    that orientation; False means the orientation is rendered for
    reference (the insert can be flipped post-hoc) but isn't reachable
    by canonical ligation chemistry. When BOTH orientations are
    compatible (common with palindromic single-enzyme cuts), a
    warning calls out the ambiguity."""
    warnings: list[str] = []
    errors:   list[str] = []
    insert_rc = _rc_fragment(insert_frag)

    fwd_linear = _ligate_fragments(vector_frag, insert_frag)
    rev_linear = _ligate_fragments(vector_frag, insert_rc)

    fwd_compat = fwd_linear is not None and \
        _ends_compatible(fwd_linear["right"], fwd_linear["left"])
    rev_compat = rev_linear is not None and \
        _ends_compatible(rev_linear["right"], rev_linear["left"])

    fwd_seq = (fwd_linear["top_seq"] if fwd_linear is not None
               else vector_frag["top_seq"] + insert_frag["top_seq"])
    rev_seq = (rev_linear["top_seq"] if rev_linear is not None
               else vector_frag["top_seq"] + insert_rc["top_seq"])

    def _shift_feats(base: dict, shift: int) -> list[dict]:
        return [_shifted_feature(f, shift) for f in base["features"]]

    # Cloning enzymes at the junctions — name the cut in the "(disrupted)"
    # note for any vector feature a cut site landed inside.
    _junction_enz = [e for e in (
        insert_frag.get("left",  {}).get("enzyme"),
        insert_frag.get("right", {}).get("enzyme"),
        vector_frag.get("left",  {}).get("enzyme"),
        vector_frag.get("right", {}).get("enzyme"),
    ) if e]
    # Fresh per-orientation copies of the vector features (don't mutate the
    # caller's fragment) so each can be labelled independently.
    fwd_feats = [dict(f) for f in vector_frag["features"]] + _shift_feats(
        insert_frag, len(vector_frag["top_seq"]))
    rev_feats = [dict(f) for f in vector_frag["features"]] + _shift_feats(
        insert_rc,   len(vector_frag["top_seq"]))
    # An origin-spanning vector feature was halved at bp 0 before slotting; if
    # the product puts the halves back together, it is ONE feature again. Do
    # this BEFORE the disrupted pass — a rejoined feature was never disrupted.
    fwd_feats = _rejoin_origin_split_features(fwd_feats, len(fwd_seq))
    rev_feats = _rejoin_origin_split_features(rev_feats, len(rev_seq))
    # The CLONING CUT halves features too, and a directional clone
    # REGENERATES the site it cut — the vector's `G` plus the insert's
    # `AATTC` is an intact, cuttable EcoRI site. Put those runs back together
    # before the disrupted pass, for the same reason as the origin one: a
    # feature the ligation reassembled was never disrupted.
    fwd_feats = _rejoin_cut_split_features(fwd_feats, len(fwd_seq),
                                            top_seq=fwd_seq)
    rev_feats = _rejoin_cut_split_features(rev_feats, len(rev_seq),
                                            top_seq=rev_seq)
    # A cut site that fell inside a vector feature (e.g. cloning into lacZα's
    # MCS) split it into two halves — surface that as "(disrupted)".
    _label_disrupted_split_features(fwd_feats, _junction_enz,
                                     total=len(fwd_seq))
    _label_disrupted_split_features(rev_feats, _junction_enz,
                                     total=len(rev_seq))

    if fwd_compat and rev_compat:
        warnings.append(
            "Ambiguous orientation: both forward and reverse ligation "
            "are chemically compatible. The cloning reaction will yield "
            "a mixture; pick by sequencing.")
    elif fwd_compat and not rev_compat:
        warnings.append(
            "Directional cloning: only the forward orientation is "
            "biologically achievable. Reverse is rendered for reference "
            "but cannot ligate.")
    elif rev_compat and not fwd_compat:
        warnings.append(
            "Directional cloning: only the reverse orientation is "
            "biologically achievable. Forward is rendered for reference "
            "but cannot ligate.")
    else:
        errors.append(
            "Neither orientation has matching overhangs at both junctions. "
            "Check that the insert and vector were cut with the same "
            "enzyme(s).")

    return {
        "forward": {"top_seq": fwd_seq, "features": fwd_feats,
                     "compatible": fwd_compat},
        "reverse": {"top_seq": rev_seq, "features": rev_feats,
                     "compatible": rev_compat},
        "warnings": warnings,
        "errors":   errors,
    }


def _junction_enzyme_names(*raw: str) -> "list[str]":
    """Split junction enzyme fields into individual catalog names, in order,
    without duplicates.

    `_enzyme_cuts` COLLAPSES coincident cuts: two enzymes that sever the
    identical phosphodiester bond — isoschizomers (EcoRI / EcoRI-HF) or the
    GATC trio (DpnII / Sau3AI / MboI) — make ONE physical cut and are
    recorded on the fragment end as the composite ``"EcoRI/EcoRI-HF"``. A
    consumer that looks THAT up in the catalog finds nothing, so every
    enzyme "fails to resolve" and the junction is reported as an idempotent
    scar — for a junction EcoRI cuts perfectly well. Splitting here is what
    makes the composite a list of real enzymes again."""
    out: "list[str]" = []
    for field in raw:
        for part in str(field or "").split("/"):
            part = part.strip()
            if part and part not in out:
                out.append(part)
    return out


def _junction_overhang_span(pos: int, total: int,
                             enz_names: "list[str]") -> "tuple[int, int] | None":
    """Absolute ``(start, end)`` of the sticky overhang ligated at a junction,
    or None when there isn't one (a blunt join, or no resolvable enzyme).
    ``end < start`` means the span crosses the product origin (the dict wrap
    convention, sacred invariant #8); ``end == total`` is a plain span that
    finishes exactly at the origin.

    ``pos`` is where the DOWNSTREAM fragment's ``top_seq`` starts in the
    product (``total`` for the closing junction of a circle).

    **Geometry, not a fixed window.** Fragment ``top_seq`` carries the
    overhang bases at whichever end the overhang sits on the TOP strand —
    5' at the left, 3' at the right (see `_rc_fragment`'s convention note).
    So a 5' overhang occupies ``[pos, pos + L)`` (it arrived with the
    downstream fragment) and a 3' overhang occupies ``[pos - L, pos)`` (it
    came in on the upstream one). The old code tagged a hardcoded ``pos ± 2``,
    which is only ever right for a centre-symmetric cut: EcoRI (``G^AATTC``,
    4 nt 5' overhang ``AATT``) got a span two bases upstream of the real
    overhang and was therefore LABELLED with the wrong four bases, as was
    KpnI's 3' ``GTAC`` in the other direction (agent field report
    2026-09-12). Length and 5'/3' geometry are properties of the enzyme even
    for Type IIS (whose overhang SEQUENCE depends on flanking bases), so
    they come from the catalog signature."""
    total = int(total)
    if total <= 0:
        return None
    kind = ""
    length = 0
    for name in enz_names:
        sig = _enzyme_signature(name)
        if sig is None:
            continue
        _site, fwd_cut, rev_cut = sig
        length = abs(int(fwd_cut) - int(rev_cut))
        if length == 0:
            kind = "blunt"
        else:
            kind = "5'" if int(fwd_cut) < int(rev_cut) else "3'"
        break
    if not kind or kind == "blunt" or length <= 0 or length > total:
        return None
    pos_mod = int(pos) % total
    if kind == "5'":
        start, end = pos_mod, pos_mod + length
    else:
        start, end = pos_mod - length, pos_mod
    if start < 0:
        start += total
    if end > total:
        end -= total
    if end == 0:
        end = total          # finishes ON the origin — not a wrap
    if start == end:
        return None
    return (start, end)


def _classify_junction(left_enz: str, right_enz: str,
                          context_top: str,
                          *, context_left_offset: int = 6) -> dict:
    """Classify a ligation junction by checking whether the parent
    enzymes can still re-cut the joint sequence.

    ``context_top`` is the ~12 bp window straddling the junction
    (default 6 bp on each side; `context_left_offset` says how many
    bases of `context_top` are upstream of the cut). Returns:

      {
        "scar":         bool,    # True when NEITHER parent enzyme
                                 # recognises the joint — irreversible
                                 # (BioBrick-style idempotent assembly:
                                 # SpeI A/CTAGT + XbaI T/CTAGA → ACTAGA,
                                 # neither cuttable).
        "re_cuttable":  list[str],  # parent enzyme names whose
                                    # recognition site IS still
                                    # present at the junction.
        "label":        str,     # human-readable badge for warnings /
                                 # feature annotations.
      }

    Generic to all enzymes (palindromic + asymmetric + Type IIS):
    matches each parent enzyme's recognition site (via IUPAC pattern
    + reverse-complement) against the junction context window, so
    BamHI/BamHI (re-cuttable), BamHI/BglII (scar), and
    BsaI-Type-IIS junctions all classify correctly.
    """
    # Split composite fields ("EcoRI/EcoRI-HF" — coincident cuts are
    # collapsed onto one fragment end) so each real enzyme is resolved;
    # looking the composite up whole found nothing and reported a
    # re-cuttable junction as an uncuttable scar.
    enzymes = _junction_enzyme_names(left_enz, right_enz)
    re_cuttable: list[str] = []
    ctx = context_top.upper()
    off = int(context_left_offset)

    def _straddles(pat) -> bool:
        """Does a match SPAN the junction itself?

        `context_left_offset` says where the joint sits inside `ctx`. A site
        lying entirely on one side of it is a pre-existing site in the parent
        DNA, not a re-formed junction — reporting it as "re-cuttable" turned
        an idempotent scar with a neighbouring parent site (the BioBrick
        case this function exists to recognise) into a false "this junction
        re-cuts". The offset was accepted and threaded from both call sites
        but never actually used."""
        for m in pat.finditer(ctx):
            if m.start() < off < m.end():
                return True
        return False

    for ename in enzymes:
        sig = _enzyme_signature(ename)
        if sig is None:
            continue
        site = sig[0].upper()
        if not site:
            continue
        if _straddles(_iupac_pattern(site)):
            re_cuttable.append(ename)
            continue
        # Check the reverse complement too — asymmetric / Type IIS
        # enzymes can bind either strand and re-cut from the other
        # side. Palindromic sites are their own RC so a double-match
        # is fine.
        if _straddles(_iupac_pattern(_rc(site))):
            re_cuttable.append(ename)
    if re_cuttable:
        return {
            "scar":        False,
            "re_cuttable": re_cuttable,
            "label":       (f"{'/'.join(re_cuttable)} "
                              f"re-cuttable junction"),
        }
    # No parent enzyme site survives → idempotent scar.
    pair = "/".join(enzymes) if enzymes else (left_enz or right_enz or "")
    return {
        "scar":        True,
        "re_cuttable": [],
        "label":       f"{pair} scar (uncuttable by parent enzymes)",
    }


# ── Self-ligation / off-target ligation risk [INV-192] ──────────────────
#
# `_simulate_traditional_cloning` answers ONE question: can the intended
# product (vector + the insert chain) close, and in which orientation? It
# says nothing about the OTHER circles the same tube can make. The one that
# matters most at the bench is the empty vector: a backbone whose two ends
# match each other (a single-enzyme cut, a blunt cut, or a compatible-cohesive
# pair such as SalI/XhoI — both leave 5'-TCGA) re-closes without any insert,
# transforms far more efficiently than the two-junction product, and is the
# dominant source of empty colonies. The analyser below enumerates the
# off-target closures that TRANSFORM (every one contains the vector) from
# fragment-END METADATA only — no sequences are concatenated — so it is
# cheap enough to run on every Simulate and every agent dry-run.

_SELF_LIGATION_MAX_LANE = 32     # above this, skip the multi-insert sweep
_SELF_LIGATION_SUBSET_LANE = 12  # ≤ this many inserts: every ordered subset (2^N)
_SELF_LIGATION_MAX_LISTED = 6    # cap on partial-product rows NAMED in a message
# Cap on partial products KEPT in the report. A 12-insert lane cut with one
# enzyme has 4,094 closing subsets — one fact, not 4,094, and shipping them
# all bloats the agent response for nothing. The shortest are kept (a clone
# missing most of the lane is the one you'd mistake for the real product)
# and `partial_products_total` carries the true count.
_SELF_LIGATION_MAX_PARTIALS = 24
# Cap on repeated per-insert risk paragraphs (double-insert). Same rule the
# backbone-marker warning already follows: a warning nobody reads is a
# warning that doesn't work, so past this the count stands in for the rest.
_SELF_LIGATION_MAX_RISK_ROWS = 3
# Cap on fragment names listed inside one message before it says "+N more".
_SELF_LIGATION_MAX_NAMES = 6


def _frag_end(frag, side: str) -> "dict | None":
    """The ``left`` / ``right`` end dict of a fragment, or None when the
    fragment (or that end) can't be read. Never raises — an unreadable
    end is not a proven ligation, and "no" is the safe answer for a risk
    that would otherwise be reported on a malformed input ([INV-191])."""
    if not isinstance(frag, dict) or side not in ("left", "right"):
        return None
    end = frag.get(side)
    return end if isinstance(end, dict) else None


def _ends_compatible_safe(end_a, end_b) -> bool:
    """`_ends_compatible` that answers False instead of raising on a
    missing / malformed end."""
    if not isinstance(end_a, dict) or not isinstance(end_b, dict):
        return False
    try:
        return bool(_ends_compatible(end_a, end_b))
    except Exception:
        return False


def _end_rc(end) -> "dict | None":
    """The same physical end seen from the other strand — exactly what
    `_rc_fragment` stamps on the swapped side: same ``kind`` + ``enzyme``,
    overhang reverse-complemented. Lets two fragments be tested end-to-END
    (head-to-head / tail-to-tail) without building the flipped sequence."""
    if not isinstance(end, dict):
        return None
    oh = str(end.get("overhang_seq") or "")
    return {**end, "overhang_seq": _rc(oh) if oh else ""}


def _frag_ends_rc(frag) -> "dict | None":
    """Metadata-only reverse complement of a fragment: ``{left, right}``
    of the flipped molecule (plus ``top_seq`` length carried as ``_len``
    so product sizes can still be summed)."""
    left, right = _frag_end(frag, "left"), _frag_end(frag, "right")
    if left is None or right is None:
        return None
    return {"left": _end_rc(right), "right": _end_rc(left),
            "_len": _frag_len_bp(frag), "source_label": frag.get("source_label", "")}


def _frag_len_bp(frag) -> int:
    """``len(top_seq)`` of a fragment, or its carried ``_len`` for a
    metadata-only RC view; 0 when unreadable."""
    if not isinstance(frag, dict):
        return 0
    if "_len" in frag:
        try:
            return max(0, int(frag["_len"]))
        except (TypeError, ValueError):
            return 0
    top = frag.get("top_seq")
    return len(top) if isinstance(top, str) else 0


def _chain_closes_into_vector(vector_frag, chain: list) -> bool:
    """Metadata-only closure test: does ``vector.right → chain[0].left →
    … → chain[-1].right → vector.left`` ligate at every junction? An empty
    chain asks whether the vector closes on itself."""
    prev = _frag_end(vector_frag, "right")
    if prev is None:
        return False
    for f in chain:
        if not _ends_compatible_safe(prev, _frag_end(f, "left")):
            return False
        prev = _frag_end(f, "right")
        if prev is None:
            return False
    return _ends_compatible_safe(prev, _frag_end(vector_frag, "left"))


def _end_desc(end) -> str:
    """Human label for a fragment end: ``SalI (5' TCGA)``, ``SmaI (blunt)``,
    ``uncut end``."""
    if not isinstance(end, dict):
        return "?"
    enz = str(end.get("enzyme") or "").strip()
    kind = str(end.get("kind") or "").strip()
    oh = str(end.get("overhang_seq") or "").strip().upper()
    if kind == "linear":
        return "uncut end"
    if kind == "blunt":
        return f"{enz} (blunt)" if enz else "blunt end"
    if kind in ("5'", "3'") and oh:
        return f"{enz} ({kind} {oh})" if enz else f"{kind} {oh} overhang"
    return enz or "?"


def _finish_clean_note(out: dict, v_left, v_right, n_inserts: int) -> None:
    """Fill ``out["clean_note"]`` with WHAT WAS ACTUALLY CHECKED when no
    off-target closure was found. Mutates in place; a no-op when risks were
    reported (the risks speak for themselves).

    Every clause is derived from a result the sweep recorded, never asserted
    from the shape of the input. An earlier version read the insert's clause
    off its two end LABELS and claimed "neither do the insert's ends" for a
    SalI/XhoI insert — whose labels differ while the overhangs are identical.
    A reassurance that can be wrong is worse than no reassurance."""
    if not out.get("clean"):
        return
    if not isinstance(v_left, dict) or not isinstance(v_right, dict):
        # Nothing readable to report on; leave the note empty rather than
        # describe ends we couldn't parse.
        return
    parts = [f"the vector's ends don't match each other "
             f"({_end_desc(v_right)} vs {_end_desc(v_left)})"]
    if n_inserts == 0:
        out["clean_note"] = parts[0] + "; no insert queued"
        return
    if not out.get("insert_self_closes"):
        parts.append("no insert's ends match its own"
                     if n_inserts > 1 else "and neither do the insert's")
    if n_inserts > 1 and not (out.get("partial_products")
                              or out.get("insert_flips")
                              or out.get("insert_swaps")):
        parts.append("no shorter, flipped or reordered chain closes")
    if len(parts) == 1:
        out["clean_note"] = parts[0]
    elif len(parts) == 2 and parts[1].startswith("and "):
        out["clean_note"] = f"{parts[0]} {parts[1]}"
    else:
        out["clean_note"] = ", ".join(parts[:-1]) + f", and {parts[-1]}"


def _self_ligation_risks(insert_frags: list, vector_frag: dict) -> dict:
    """Enumerate the off-target closures a traditional ligation can make
    besides the intended product, from fragment-end metadata only.

    Every fragment is double-stranded and can enter a ligation in either
    orientation, so each is tested as itself AND as its metadata RC
    (`_frag_ends_rc`). Only circles that contain the vector are listed —
    an insert-only circle never transforms (it has no origin), though it
    still consumes insert and is recorded in ``insert_self_closes``.

    Returns ``{
        vector_self_closes:   bool,   # the empty backbone re-closes
        vector_self_junction: dict|None,   # `_classify_junction` of that joint
        empty_vector_bp:      int,
        vector_ends:          {left: str, right: str},   # `_end_desc`
        insert_self_closes:   [i, …],  # 1-based inserts that circularise alone
        double_insert:        {tandem: [i, …], inverted: [i, …]},
        partial_products:     [{inserts: [i, …], flipped: bool, bp: int}, …],
        partial_products_total: int,   # before the display cap
        insert_flips:         [i, …],  # N>1: inserts that can invert in place
        insert_swaps:         [[i, i+1], …],  # N>1: adjacent pairs that can swap
        risks:  [{kind, severity: "high"|"medium", message, advice}, …],
        clean:  bool,
        clean_note: str,   # why nothing off-target closes (empty when not clean)
        skipped: str,      # non-empty when the lane was too long to sweep
    }``

    Severity: ``high`` for a wrong circle that transforms as readily as the
    product (empty vector, a partial chain); ``medium`` for one that also
    transforms but needs two inserts to meet (double insert) or is an
    orientation scramble (flip / swap).

    **Scope: circles ONE vector copy can make.** Vector DIMERS are
    deliberately not reported. Two backbone molecules meeting head-to-head
    can join whenever an overhang is palindromic, and nearly every common
    cutter leaves one (AATT, GATC, TCGA and AGCT all read the same
    backwards) — so a dimer warning would fire on essentially every
    ordinary directional clone, which is the definition of a warning nobody
    reads. The clean line says "no self-ligation route FOUND" rather than
    claiming nothing can form. The intended product's own
    orientation ambiguity is NOT repeated here — the simulator's existing
    "Ambiguous orientation" warning owns it; ``orientation_ambiguous`` is
    stamped by the caller for structured consumers.

    Never raises: a malformed fragment reads as "no proven closure", and
    the junction classification degrades to None."""
    inserts = [f for f in (insert_frags or []) if isinstance(f, dict)]
    n = len(inserts)
    out: dict = {
        "vector_self_closes":   False,
        "vector_self_junction": None,
        "empty_vector_bp":      _frag_len_bp(vector_frag),
        "vector_ends":          {"left":  _end_desc(_frag_end(vector_frag, "left")),
                                 "right": _end_desc(_frag_end(vector_frag, "right"))},
        "insert_self_closes":   [],
        "double_insert":        {"tandem": [], "inverted": []},
        "partial_products":     [],
        "partial_products_total": 0,
        "insert_flips":         [],
        "insert_swaps":         [],
        "risks":                [],
        "clean":                True,
        "clean_note":           "",
        "skipped":              "",
    }
    risks: list[dict] = out["risks"]
    v_left  = _frag_end(vector_frag, "left")
    v_right = _frag_end(vector_frag, "right")

    def _name(i: int) -> str:
        lbl = str((inserts[i].get("source_label") or "")).strip()
        return f"insert {i + 1}" + (f" ({lbl})" if lbl else "")

    # ── 1. Empty vector: the backbone's own ends ligate ─────────────────
    if _chain_closes_into_vector(vector_frag, []):
        out["vector_self_closes"] = True
        out["clean"] = False
        cls = None
        top = vector_frag.get("top_seq") if isinstance(vector_frag, dict) else None
        if isinstance(top, str) and top and v_left is not None and v_right is not None:
            try:
                pre = top[max(0, len(top) - 6):]
                post = top[:min(6, len(top))]
                cls = _classify_junction(
                    str(v_right.get("enzyme") or ""),
                    str(v_left.get("enzyme") or ""),
                    pre + post, context_left_offset=len(pre))
            except Exception:
                _log.debug("self-ligation: empty-vector junction classify "
                           "failed", exc_info=True)
                cls = None
        out["vector_self_junction"] = cls
        # `_chain_closes_into_vector` only says True when BOTH ends read as
        # dicts, but say so explicitly rather than leaning on that: this is
        # the one branch that dereferences them.
        v_left = v_left if isinstance(v_left, dict) else {}
        v_right = v_right if isinstance(v_right, dict) else {}
        blunt = (str(v_left.get("kind") or "") == "blunt"
                 and str(v_right.get("kind") or "") == "blunt")
        how = (f"both ends are blunt ({_end_desc(v_right)} ↔ {_end_desc(v_left)})"
               if blunt else
               f"its two ends match each other ({_end_desc(v_right)} ↔ "
               f"{_end_desc(v_left)})")
        bp = out["empty_vector_bp"]
        # A fragment with no readable `top_seq` measures 0; say "backbone"
        # rather than "the 0 bp backbone", which reads like a bug.
        bp_phrase = f"the {bp:,} bp backbone" if bp > 0 else "the backbone"
        junction_note = ""
        if isinstance(cls, dict):
            if cls.get("re_cuttable"):
                junction_note = (
                    f"; an empty-vector colony re-cuts with "
                    f"{'/'.join(cls['re_cuttable'])} at the re-closed joint, "
                    f"so a diagnostic digest gives the bare "
                    f"{f'{bp:,} bp ' if bp > 0 else ''}backbone")
            else:
                junction_note = (
                    f"; the re-closed joint is a {cls.get('label') or 'scar'}, "
                    f"so a diagnostic digest with the parent enzymes will NOT "
                    f"linearise an empty-vector colony")
        risks.append({
            "kind":     "vector_self_closure",
            "severity": "high",
            "message":  (f"Vector re-closes on itself: {how}, so "
                         f"{bp_phrase} circularises without an insert "
                         f"— the classic empty-vector background"
                         f"{junction_note}."),
            "advice":   (("Dephosphorylate the vector (rSAP/CIP) before "
                          "ligation — blunt ends always self-close — or "
                          "switch to sticky-end enzymes that leave two "
                          "different overhangs.")
                         if blunt else
                         ("Dephosphorylate the vector (rSAP/CIP) before "
                          "ligation, or cut with two enzymes that leave "
                          "different overhangs so the backbone cannot "
                          "close on itself.")),
        })

    if n == 0:
        _finish_clean_note(out, v_left, v_right, n)
        return out
    if n > _SELF_LIGATION_MAX_LANE:
        out["skipped"] = (f"lane has {n} inserts — the multi-insert "
                          f"off-target sweep is capped at "
                          f"{_SELF_LIGATION_MAX_LANE}; only the empty-vector "
                          f"check ran")
        return out

    # Metadata views of every insert, both strands.
    fwd = inserts
    rcs = [_frag_ends_rc(f) for f in inserts]
    if any(r is None for r in rcs):
        # An insert whose ends can't be read can't be swept honestly.
        out["skipped"] = "an insert's ends could not be read; only the empty-vector check ran"
        return out
    rc_chain = [rcs[n - 1 - j] for j in range(n)]     # whole chain flipped

    # ── 2. Inserts that circularise on their own (no vector) ────────────
    for i, f in enumerate(fwd):
        if _ends_compatible_safe(_frag_end(f, "right"), _frag_end(f, "left")):
            out["insert_self_closes"].append(i + 1)

    # ── 3. Double insert: one insert enters twice and the circle still closes
    tandem: list[int] = []
    inverted: list[int] = []
    for chain, is_rc in ((fwd, False), (rc_chain, True)):
        for j in range(n):
            orig = (n - 1 - j) if is_rc else j
            f = chain[j]
            f_rc = _frag_ends_rc(f) if not is_rc else fwd[orig]
            head, tail = chain[:j], chain[j + 1:]
            if (orig + 1) not in tandem and \
                    _chain_closes_into_vector(vector_frag, head + [f, f] + tail):
                tandem.append(orig + 1)
            if (orig + 1) not in inverted and f_rc is not None and (
                    _chain_closes_into_vector(vector_frag, head + [f, f_rc] + tail)
                    or _chain_closes_into_vector(vector_frag, head + [f_rc, f] + tail)):
                inverted.append(orig + 1)
    out["double_insert"] = {"tandem": sorted(tandem), "inverted": sorted(inverted)}
    _dbl = sorted(set(tandem) | set(inverted))
    if len(_dbl) > _SELF_LIGATION_MAX_RISK_ROWS:
        out["clean"] = False
        risks.append({
            "kind":     "double_insert",
            "severity": "medium",
            "message":  (f"{len(_dbl)} of the lane's inserts can enter the "
                         f"vector twice (their own two ends match each "
                         f"other) — showing the first "
                         f"{_SELF_LIGATION_MAX_RISK_ROWS}."),
            "advice":   ("Give each junction its own overhang, or keep the "
                         "insert:vector molar ratio low and screen clones."),
        })
    for i in _dbl[:_SELF_LIGATION_MAX_RISK_ROWS]:
        modes = []
        if i in tandem:
            modes.append("tandem")
        if i in inverted:
            modes.append("inverted")
        f = fwd[i - 1]
        l_desc = _end_desc(_frag_end(f, "left"))
        r_desc = _end_desc(_frag_end(f, "right"))
        ends = (f"both ends {l_desc}" if l_desc == r_desc
                else f"{l_desc} and {r_desc}")
        alone = (" It also circularises on its own, which consumes insert "
                 "without giving colonies." if i in out["insert_self_closes"]
                 else "")
        out["clean"] = False
        risks.append({
            "kind":     "double_insert",
            "severity": "medium",
            "message":  (f"Two copies of {_name(i - 1)} also close into the "
                         f"vector ({' and '.join(modes)}): its ends match each "
                         f"other ({ends}), so multi-insert clones can form."
                         f"{alone}"),
            "advice":   ("Keep the insert:vector molar ratio at or below 3:1 "
                         "and screen colonies by diagnostic digest, colony PCR "
                         "or sequencing."),
        })

    if n == 1:
        _finish_clean_note(out, v_left, v_right, n)
        return out

    # ── 4. Partial assembly (N > 1): a proper SUBSET of the lane, in lane
    #      order, closes into the vector. Subsets, not just contiguous runs:
    #      the textbook three-way failure is the MIDDLE piece dropping out —
    #      inserts 1 and 3 meet directly whenever the two junctions flanking
    #      insert 2 use the same enzyme. Up to `_SELF_LIGATION_SUBSET_LANE`
    #      inserts every ordered subset is tried (2^N); above that, the
    #      contiguous runs plus every single-insert dropout.
    vec_bp = _frag_len_bp(vector_frag)
    partials: list[dict] = []
    subsets: list[tuple[int, ...]] = []
    if n <= _SELF_LIGATION_SUBSET_LANE:
        for mask in range(1, (1 << n) - 1):
            subsets.append(tuple(i for i in range(n) if mask & (1 << i)))
    else:
        seen: set = set()
        for a in range(n):
            for b in range(a + 1, n + 1):
                if b - a < n:
                    seen.add(tuple(range(a, b)))
        for i in range(n):
            seen.add(tuple(k for k in range(n) if k != i))
        subsets = sorted(seen, key=lambda t: (len(t), t))
    for idxs in subsets:
        sub = [fwd[k] for k in idxs]
        sub_rc = [rcs[k] for k in reversed(idxs)]
        for chain, flipped in ((sub, False), (sub_rc, True)):
            if _chain_closes_into_vector(vector_frag, chain):
                partials.append({
                    "inserts": [k + 1 for k in idxs],
                    "flipped": flipped,
                    "bp":      vec_bp + sum(_frag_len_bp(f) for f in sub),
                })
                break
    partials.sort(key=lambda p: (len(p["inserts"]), p["inserts"]))
    out["partial_products_total"] = len(partials)
    out["partial_products"] = partials[:_SELF_LIGATION_MAX_PARTIALS]
    if partials:
        out["clean"] = False
        shown = partials[:_SELF_LIGATION_MAX_LISTED]
        descs = []
        for p in shown:
            ins = p["inserts"]
            contiguous = ins == list(range(ins[0], ins[-1] + 1))
            label = (f"insert {ins[0]}" if len(ins) == 1 else
                     f"inserts {ins[0]}–{ins[-1]}" if contiguous else
                     "inserts " + "+".join(str(i) for i in ins))
            descs.append(f"{label}{' (flipped)' if p['flipped'] else ''} "
                         f"→ {p['bp']:,} bp")
        more = (f" (+{len(partials) - len(shown):,} more)"
                if len(partials) > len(shown) else "")
        risks.append({
            "kind":     "partial_assembly",
            "severity": "high",
            "message":  (f"A shorter chain also closes into the vector, so "
                         f"clones missing part of the lane can form: "
                         f"{'; '.join(descs)}{more}."),
            "advice":   ("Gel-purify the full-length insert chain before the "
                         "vector ligation, or use enzymes with distinct "
                         "overhangs at every junction so a truncated chain "
                         "cannot close."),
        })

    # ── 5. Orientation scrambles (N > 1): a single insert flips in place,
    #      or two neighbours swap ─────────────────────────────────────────
    flips: list[int] = []
    for i in range(n):
        chain = fwd[:i] + [rcs[i]] + fwd[i + 1:]
        if _chain_closes_into_vector(vector_frag, chain):
            flips.append(i + 1)
    out["insert_flips"] = flips
    swaps: list[list[int]] = []
    for i in range(n - 1):
        chain = fwd[:i] + [fwd[i + 1], fwd[i]] + fwd[i + 2:]
        if _chain_closes_into_vector(vector_frag, chain):
            swaps.append([i + 1, i + 2])
    out["insert_swaps"] = swaps
    if flips:
        out["clean"] = False
        _shown = flips[:_SELF_LIGATION_MAX_NAMES]
        names = ", ".join(_name(i - 1) for i in _shown)
        if len(flips) > len(_shown):
            names += f" and {len(flips) - len(_shown)} more"
        risks.append({
            "kind":     "insert_flip",
            "severity": "medium",
            "message":  (f"{names} can ligate in either orientation at "
                         f"{'its' if len(flips) == 1 else 'their'} position: the "
                         f"overhangs on both sides accept the flipped fragment."),
            "advice":   ("Flank it with two enzymes that leave different, "
                         "non-palindromic overhangs, or screen orientation by "
                         "sequencing."),
        })
    if swaps:
        out["clean"] = False
        _sw = swaps[:_SELF_LIGATION_MAX_NAMES]
        pairs = "; ".join(f"inserts {a} and {b}" for a, b in _sw)
        if len(swaps) > len(_sw):
            pairs += f"; and {len(swaps) - len(_sw)} more pair(s)"
        risks.append({
            "kind":     "insert_swap",
            "severity": "medium",
            "message":  (f"Neighbouring inserts can trade places and the "
                         f"circle still closes ({pairs}), so the lane order "
                         f"is not enforced by the chemistry."),
            "advice":   ("Give each junction its own overhang (a different "
                         "enzyme per junction), or assemble stepwise."),
        })
    _finish_clean_note(out, v_left, v_right, n)
    return out


def _attach_self_ligation(result: dict, insert_frags: list,
                            vector_frag: dict) -> dict:
    """Stamp ``result["self_ligation"]`` (see `_self_ligation_risks`) plus
    ``orientation_ambiguous`` onto a simulator result. Never raises — a
    failure here must not take the cloning result down with it; the
    field is then absent and the UI renders nothing for it."""
    try:
        sl = _self_ligation_risks(insert_frags, vector_frag)
        fwd_ok = bool((result.get("forward") or {}).get("compatible"))
        rev_ok = bool((result.get("reverse") or {}).get("compatible"))
        sl["orientation_ambiguous"] = fwd_ok and rev_ok
        result["self_ligation"] = sl
    except Exception:
        _log.exception("self-ligation risk analysis failed")
    return result


@_timed("op.simulate_traditional_cloning_multi")
def _simulate_traditional_cloning_multi(insert_frags: list[dict],
                                          vector_frag: dict) -> dict:
    """N-way version of `_simulate_traditional_cloning`. Pre-chains
    ``insert_frags`` in lane order — each adjacent pair must have
    matching sticky ends — then delegates to the 2-fragment engine
    for the final vector + chained-insert ligation. For N=1 this is
    bit-identical to calling the 2-fragment engine directly.

    Forward = inserts in lane order; Reverse = the entire chain RC'd
    (the 2-fragment engine handles the flip). Per-junction error
    messages name the failing pair by its ``source_label`` so the
    user can diagnose which sticky-end pair didn't match.

    Returns the same shape as `_simulate_traditional_cloning`:
    ``{"forward": {...}, "reverse": {...}, "warnings": [...],
       "errors": [...]}`` — plus ``"self_ligation"`` (every return path,
    [INV-192]): the off-target closures the same tube can make, from
    `_self_ligation_risks`, with ``orientation_ambiguous`` stamped in.
    The empty-vector check runs even when the intended product can't
    close, because the backbone re-closing is real whether or not the
    insert fits.
    """
    if not insert_frags:
        empty = {"top_seq": vector_frag.get("top_seq", ""),
                 "features": [], "compatible": False}
        return _attach_self_ligation({
            "forward":  empty,
            "reverse":  empty,
            "warnings": [],
            "errors":   ["No insert fragments queued for ligation."],
        }, [], vector_frag)
    if len(insert_frags) == 1:
        result = _simulate_traditional_cloning(insert_frags[0],
                                                 vector_frag)
        _annotate_scars_on_product(result, insert_frags, vector_frag)
        return _attach_self_ligation(result, insert_frags, vector_frag)
    chained = insert_frags[0]
    # Record junction info as we chain so the scar annotator below
    # can locate each junction in the final product.
    junction_info: list[dict] = []
    for i in range(1, len(insert_frags)):
        left_enz_at_junc  = chained["right"].get("enzyme") or ""
        right_enz_at_junc = insert_frags[i]["left"].get("enzyme") or ""
        junction_pos = len(chained["top_seq"])  # bp position in chain
        nxt = _ligate_fragments(chained, insert_frags[i])
        if nxt is None:
            a_label = chained.get("source_label") or f"fragment {i}"
            b_label = (insert_frags[i].get("source_label")
                        or f"fragment {i + 1}")
            empty = {"top_seq": "", "features": [], "compatible": False}
            return _attach_self_ligation({
                "forward":  empty,
                "reverse":  empty,
                "warnings": [],
                "errors": [
                    f"Junction {i} → {i + 1}: sticky ends incompatible "
                    f"between {a_label!r} (3' end) and {b_label!r} "
                    f"(5' end). Check that adjacent fragments share an "
                    f"enzyme at the matching cut."
                ],
            }, insert_frags, vector_frag)
        junction_info.append({
            "label":       f"insert {i} ↔ insert {i + 1}",
            "left_enz":    left_enz_at_junc,
            "right_enz":   right_enz_at_junc,
            "pos_in_chain": junction_pos,
        })
        chained = nxt
    result = _simulate_traditional_cloning(chained, vector_frag)
    _annotate_scars_on_product(result, insert_frags, vector_frag,
                                  internal_junctions=junction_info)
    return _attach_self_ligation(result, insert_frags, vector_frag)


def _annotate_scars_on_product(
    result: dict,
    insert_frags: list[dict],
    vector_frag: dict,
    *,
    internal_junctions: "list[dict] | None" = None,
) -> None:
    """Walk every ligation junction in the simulated product and
    emit (a) a warning per junction describing whether it's
    re-cuttable or an idempotent scar (BioBrick-style), and (b) a
    ``misc_feature`` at the junction position labelled with the
    same. The annotations land on BOTH the forward and reverse
    orientation products so the user's saved plasmid carries the
    scar info regardless of which orientation they keep.

    ``internal_junctions`` is a list of ``{label, left_enz,
    right_enz, pos_in_chain}`` for the N-1 insert↔insert junctions
    when N inserts were chained pre-vector-ligation. The vector↔
    chain junctions are computed here from the parent frags'
    end-enzyme metadata. Mutates `result["warnings"]` and
    `result["forward"/"reverse"]["features"]` in place."""
    warnings: list[str] = result.setdefault("warnings", [])
    # Chained-insert sequence (everything except the vector).
    chain_top = "".join(f.get("top_seq", "") for f in insert_frags)
    chain_len = len(chain_top)
    vec_len   = len(vector_frag.get("top_seq", ""))
    # Per-orientation junctions are built lazily inside
    # `_build_orient_junctions(reverse, total)` below — forward and
    # reverse need different position math (the close-junction wraps
    # at the product's actual length, not at `vec_len + chain_len`).
    _ = chain_len  # kept for future re-use; no longer needed here

    def _build_orient_junctions(reverse: bool,
                                   total: int) -> list[dict]:
        """Per-orientation junction list. In REVERSE the insert chain
        is RC'd, so each chain end uses the OPPOSITE end's enzyme
        (RC swaps left↔right metadata). Positions also need
        re-derivation: the close lives at the product's wrap point
        (total), not at `vec_len + forward_chain_len`."""
        out: list[dict] = []
        if not reverse:
            # Forward = original layout.
            out.append({
                "label":     "vector ↔ insert 1",
                "left_enz":  vector_frag["right"].get("enzyme") or "",
                "right_enz": insert_frags[0]["left"].get("enzyme") or "",
                "pos":       vec_len,
            })
            for j in internal_junctions or []:
                out.append({
                    "label":     j["label"],
                    "left_enz":  j["left_enz"],
                    "right_enz": j["right_enz"],
                    "pos":       vec_len + j["pos_in_chain"],
                })
            out.append({
                "label":     f"insert {len(insert_frags)} ↔ vector",
                "left_enz":  insert_frags[-1]["right"].get("enzyme") or "",
                "right_enz": vector_frag["left"].get("enzyme") or "",
                "pos":       total,
            })
            return out
        # Reverse — chain order is REVERSED (insert N comes first,
        # insert 1 last) and each insert's left/right enzymes swap.
        n_inserts = len(insert_frags)
        # vec.right ↔ RC(chain_first).left = chain_first was
        # insert_frags[-1] (reversed order), so its left after RC
        # corresponds to original right.
        first_in_rc_chain = insert_frags[-1]
        out.append({
            "label":     f"vector ↔ insert {n_inserts}",
            "left_enz":  vector_frag["right"].get("enzyme") or "",
            "right_enz": first_in_rc_chain["right"].get("enzyme") or "",
            "pos":       vec_len,
        })
        # Internal junctions (only when N > 1): the chain runs in
        # reverse order, and each insert-to-insert junction uses the
        # RC'd ends. For an internal junction `insert i ↔ insert
        # i+1` in forward, the reverse equivalent is `insert (n - i)
        # ↔ insert (n - i - 1)` with swapped enzymes.
        if internal_junctions:
            # Walk forward chain junctions backwards. Index k of this walk is
            # the k-th junction of the RC'd chain, because `internal_junctions`
            # is in forward order and the RC chain runs the inserts backwards.
            #
            # **Position is accumulated from the RC'd fragments, not derived
            # from the forward one.** `forward_chain_len - pos_in_chain`
            # assumes the RC'd chain maps onto the forward chain base for
            # base; it does not, because `_rc_fragment` moves overhang bases
            # between `top_seq` and the bottom strand whenever a fragment's
            # two ends differ in overhang GEOMETRY (5' vs 3' vs blunt) — i.e.
            # on every directional insert. Measured offsets were -8 / +8 / ±4
            # for the 5'/3', 3'/5' and blunt-mixed combinations (audit
            # 2026-11-09).
            #
            # It mattered twice over: the light-blue overhang `misc_feature`
            # named the wrong four bases, and `_classify_junction` reads a
            # ±6 bp window centred on this same `pos`, so the
            # re-cuttable-vs-scar VERDICT was computed on a shifted window —
            # 72 of 96 reverse-orientation two-insert products reported an
            # intact, uniquely-cuttable internal junction as a destroyed
            # scar. That is the `[INV-190]` symptom, which was fixed for the
            # vector<->insert junction and left here on the old arithmetic.
            rc_order = list(reversed(insert_frags))
            run = 0
            for k, jf in enumerate(reversed(internal_junctions)):
                run += len(_rc_fragment(rc_order[k]).get("top_seq", "") or "")
                out.append({
                    "label":     jf["label"] + " (reverse)",
                    # Enzymes swap because chain is RC'd
                    "left_enz":  jf["right_enz"],
                    "right_enz": jf["left_enz"],
                    "pos":       vec_len + run,
                })
        # Closing junction (chain last → vec). chain_last was
        # insert_frags[0] in original order.
        last_in_rc_chain = insert_frags[0]
        out.append({
            "label":     "insert 1 ↔ vector",
            "left_enz":  last_in_rc_chain["left"].get("enzyme") or "",
            "right_enz": vector_frag["left"].get("enzyme") or "",
            "pos":       total,
        })
        return out

    # Per-orientation junction classifications, merged into the warning list
    # AFTER both orientations are walked. Appending inside each pass emitted the
    # same junction twice under the same label ("Junction vector ↔ insert 1: …"),
    # with nothing to say which orientation each line described — and when the
    # two orientations classify differently, the pair read as a contradiction
    # (audit 2026-09-22).
    junction_cls: "dict[str, dict[str, str]]" = {}
    junction_order: "list[str]" = []

    def _annotate_orient(prod: dict, *, reverse: bool) -> None:
        if not prod.get("compatible", False):
            return
        top = prod.get("top_seq", "")
        if not top:
            return
        feats = prod.setdefault("features", [])
        total = len(top)
        for j in _build_orient_junctions(reverse, total):
            pos = j["pos"]
            # Circular wrap window — the closing junction sits at
            # `pos = total`. The context must straddle the linear-
            # string boundary or the regenerated parent recognition
            # site disappears.
            if pos >= total or pos == 0:
                pre = top[max(0, total - 6):total]
                post = top[:min(6, total)]
                context = pre + post
                ctx_left_offset = len(pre)
            else:
                window_l = max(0, pos - 6)
                window_r = min(total, pos + 6)
                context = top[window_l:window_r]
                ctx_left_offset = pos - window_l
            enz_names = _junction_enzyme_names(j["left_enz"], j["right_enz"])
            cls = _classify_junction(
                j["left_enz"], j["right_enz"], context,
                context_left_offset=ctx_left_offset,
            )
            lbl = str(j["label"])
            if lbl not in junction_cls:
                junction_cls[lbl] = {}
                junction_order.append(lbl)
            junction_cls[lbl]["reverse" if reverse else "forward"] = \
                str(cls["label"])
            # Tag the ligation OVERHANG — light-blue, arrowless (strand 0) —
            # instead of labelling the junction a "LIGATION SCAR" (the user
            # wanted scars left as-is in the sequence, not annotated; the
            # re-cuttable / scar classification still rides the warnings
            # above). The span comes from the enzyme's own 5'/3' geometry and
            # overhang length via `_junction_overhang_span`, so the label
            # names the bases that actually anneal; a blunt junction has no
            # overhang and gets no feature. An overhang straddling the
            # linearisation point is emitted as a wrap feature (end < start →
            # CompoundLocation on save) rather than a clamped head.
            span = _junction_overhang_span(pos, total, enz_names)
            if span is None:
                continue
            feat_s, feat_e = span
            oh_bases = (top[feat_s:feat_e] if feat_e > feat_s
                         else top[feat_s:] + top[:feat_e])
            feats.append({
                "start":  feat_s,
                "end":    feat_e,
                "strand": 0,
                "type":   "misc_feature",
                "label":  oh_bases.upper() or "overhang",
                "color":  "#ADD8E6",
            })

    _annotate_orient(result.get("forward", {}), reverse=False)
    _annotate_orient(result.get("reverse", {}), reverse=True)

    # One line per junction when both orientations agree (the usual case), two
    # NAMED lines when they don't — that disagreement is a real property of the
    # product and used to be indistinguishable from a duplicated message.
    for lbl in junction_order:
        by_orient = junction_cls[lbl]
        fwd = by_orient.get("forward")
        rev = by_orient.get("reverse")
        if fwd is not None and rev is not None and fwd == rev:
            warnings.append(f"Junction {lbl}: {fwd}")
        else:
            if fwd is not None:
                warnings.append(f"Junction {lbl} (forward orientation): {fwd}")
            if rev is not None:
                warnings.append(f"Junction {lbl} (reverse orientation): {rev}")


def _rc_fragment(frag: dict) -> dict:
    """Reverse-complement a Fragment, swapping its left/right ends and
    flipping its feature coordinates. The overhang sequences of the
    swapped ends are themselves reverse-complemented (the strand that
    sticks out is now the other strand). 5' overhangs stay 5' (the
    "5'-protruding" geometry is preserved across the flip — only the
    bases change).

    Convention-aware ``top_seq`` reconstruction (fix for the
    EcoRI+KpnI reverse-orientation scar-detection bug, 2026-05-23):
    excised fragments include overhang bases in ``top_seq`` at ends
    where the overhang is on the TOP strand (5' at left, 3' at
    right); synthetic fragments do not. After RC, the strand the
    overhang sits on flips, so the included/excluded bases must move
    accordingly — naive ``_rc(top_seq)`` produces junk at the
    junction for excise-convention fragments. The heuristic below
    detects per-end whether the convention is excise (overhang bases
    present in top_seq) by comparing the prefix/suffix of top_seq to
    the overhang_seq, and rebuilds the new top with the right
    strand-side overhang inclusion."""
    n = len(frag["top_seq"])
    top = frag["top_seq"]
    left  = frag["left"]
    right = frag["right"]
    left_oh  = left.get("overhang_seq", "") or ""
    right_oh = right.get("overhang_seq", "") or ""
    left_kind  = left.get("kind", "")
    right_kind = right.get("kind", "")
    # Convention detection: excise fragments include overhang bases
    # in top_seq at ends where the overhang is on the top strand
    # (5' at left OR 3' at right). Synthetic fragments
    # (`_make_synthetic_fragment`) never include them. Heuristic:
    # if top_seq's prefix/suffix matches the overhang at any on-top
    # end, the fragment is excise; otherwise synthetic. When neither
    # end is on-top (3' at left + 5' at right), heuristic can't
    # tell — default to excise (the common case from
    # `_excise_fragment_pair`).
    # Per-end positive checks: top_seq prefix/suffix matches the
    # overhang where the overhang sits on the TOP strand. A match is
    # a strong excise indicator; an end that COULD be on-top but
    # doesn't match is a strong synthetic indicator.
    can_check_left  = (left_kind == "5'" and bool(left_oh))
    can_check_right = (right_kind == "3'" and bool(right_oh))
    excise_match_left  = (can_check_left
        and top[:len(left_oh)].upper() == left_oh.upper())
    excise_match_right = (can_check_right
        and top[n - len(right_oh):].upper() == right_oh.upper())
    synth_match_left  = can_check_left  and not excise_match_left
    synth_match_right = can_check_right and not excise_match_right
    if excise_match_left or excise_match_right:
        is_excise = True
    elif synth_match_left or synth_match_right:
        is_excise = False
    else:
        # No on-top ends exist (both 3'-at-left or 5'-at-right) —
        # can't detect from top_seq. Default to excise (the common
        # case for `_excise_fragment_pair` output).
        is_excise = True
    if not is_excise:
        # Synthetic convention — preserve the pre-fix behaviour
        # (naive RC of top_seq, swap ends, no overhang-side
        # adjustment). The synthetic ligation path has its own
        # quirks but that's a separate bug.
        new_top = _rc(top)
        left_strip = 0
        right_strip = 0
        new_left_extra_len = 0
        new_right_extra_len = 0
    else:
        left_strip = len(left_oh) if excise_match_left else 0
        right_strip = len(right_oh) if excise_match_right else 0
        core_top = top[left_strip:n - right_strip] if right_strip else \
                   top[left_strip:]
        rc_core = _rc(core_top)
        # After RC, old.right (overhang on bot if 5') contributes
        # bases at new.left's top — prepend RC'd overhang. Old.left
        # (overhang on bot if 3') contributes at new.right's top —
        # append RC'd overhang.
        new_left_extra = (_rc(right_oh)
            if right_kind == "5'" and right_oh and right_strip == 0
            else "")
        new_right_extra = (_rc(left_oh)
            if left_kind == "3'" and left_oh and left_strip == 0
            else "")
        new_top = new_left_extra + rc_core + new_right_extra
        new_left_extra_len = len(new_left_extra)
        new_right_extra_len = len(new_right_extra)
    new_left  = {
        "overhang_seq": _rc(right_oh) if right_oh else "",
        "kind":         right_kind,
        "enzyme":       right.get("enzyme", ""),
    }
    new_right = {
        "overhang_seq": _rc(left_oh) if left_oh else "",
        "kind":         left_kind,
        "enzyme":       left.get("enzyme", ""),
    }
    # Feature coords flip relative to the OLD top, then translate
    # into the new top's frame via the strip/extra adjustments.
    new_n = len(new_top)
    _ = new_right_extra_len  # avoid unused-variable lint
    flipped_feats: list[dict] = []
    for f in frag["features"]:
        fs = int(f.get("start", 0))
        fe = int(f.get("end",   0))
        # Map old end → new start, old start → new end. Clamp to
        # the new top's length so out-of-range features (those in
        # the stripped-off old overhang region) collapse to a valid
        # zero-length slice rather than negative coords.
        #
        # The offset is `right_strip`, NOT `left_strip`. `new_top` is
        # `new_left_extra + _rc(top[left_strip : n - right_strip]) +
        # new_right_extra`, so an old-top base at `i` lands at
        # `new_left_extra_len + (n - right_strip - 1 - i)` — it is the
        # bases taken off the RIGHT that move the origin of the flipped
        # frame. The two strips are equal whenever the ends differ in
        # kind (5'/3' strips both, 3'/5' strips neither), which is why
        # the mixed-enzyme clones everyone tests with were correct and
        # the bug hid: a SINGLE-enzyme insert has two ends of the SAME
        # kind, so 5'/5' displaced every carried feature 4 bp early and
        # 3'/3' displaced it 4 bp late — right length, wrong bases, only
        # in the REVERSE orientation (property fuzz, 2026-09-12).
        new_start_raw = (n - fe) - right_strip + new_left_extra_len
        new_end_raw   = (n - fs) - right_strip + new_left_extra_len
        new_f = dict(f)
        new_f["start"]  = max(0, min(new_n, new_start_raw))
        new_f["end"]    = max(0, min(new_n, new_end_raw))
        # Only a DIRECTED strand flips. 0 (arrowless) and 2 (double) are
        # orientation-free markers — the old `-int(...)` turned 2 into -2,
        # which is not a strand at all, and the record builder then coerced
        # it to FORWARD: every double-stranded feature in a reverse-
        # orientation insert came out pointing right (audit 2026-09-22).
        _old_strand = _coerce_feature_strand(f.get("strand", 1))
        new_f["strand"] = -_old_strand if _old_strand in (-1, 1) else _old_strand
        # Exons ride the SAME affine map as the bounds — old end becomes new
        # start — and the list order REVERSES, because a fragment is linear
        # so forward-traversal order is ascending and flipping the molecule
        # inverts it. Mapping the bounds and leaving the exons alone would
        # put the intron structure on the mirror image of itself.
        _raw_parts = f.get("parts")
        if isinstance(_raw_parts, (list, tuple)) and len(_raw_parts) > 1:
            _mapped: "list[list[int]]" = []
            for _p in reversed(list(_raw_parts)):
                try:
                    _ps, _pe = int(_p[0]), int(_p[1])
                except (TypeError, ValueError, IndexError, KeyError):
                    _mapped = []
                    break
                _mapped.append([(n - _pe) - right_strip + new_left_extra_len,
                                (n - _ps) - right_strip + new_left_extra_len])
            if _apply_local_parts(new_f, _mapped or None,
                                  new_f["start"], new_f["end"]) is None:
                # No exon survives the flip's clamp — the feature lay
                # entirely in bases that left the top strand.
                continue
        else:
            new_f.pop("parts", None)
        # The clamp is not free. An overhang that was on the TOP strand
        # before the flip is on the BOTTOM strand after it, so its bases
        # leave `top_seq` — and a feature that reached into them loses
        # those bases here. It stays in the molecule; it just cannot be
        # expressed in the new frame. Record the pre-clamp length so the
        # disrupted pass can say so: a CDS that started 3 bp after a cut
        # used to come out of the REVERSE orientation one base short and
        # read as complete, while the forward orientation of the same
        # clone was exact (found by property fuzz 2026-09-12; the
        # asymmetry predates it).
        if ((new_f["end"] - new_f["start"])
                != (new_end_raw - new_start_raw)):
            new_f.setdefault("_split_full_len", max(0, fe - fs))
        if new_f["end"] <= new_f["start"] and fe > fs:
            # The feature lay ENTIRELY in an overhang that left the top
            # strand, so nothing of it survives in this frame. Emitting the
            # collapsed zero-length span shipped a `start == end` feature that
            # `_feature_location` refuses on save (so it silently vanished
            # from the GenBank file) yet still appeared in the UI feature list
            # and in the agent's `n_features`. Drop it and say so.
            _log.info(
                "RC fragment: dropped %r — its %d bp lie entirely in an "
                "overhang that leaves the top strand on flip",
                f.get("label") or f.get("type") or "?", fe - fs,
            )
            continue
        flipped_feats.append(new_f)
    return {
        "top_seq":      new_top,
        "left":         new_left,
        "right":        new_right,
        "features":     flipped_feats,
        "source_label": frag["source_label"],
    }


# ═══ Fragment prep for cloning — moved from the hub ═════════════════════════
# Build/excise the fragments the cloning sims consume (synthetic PCR-product
# fragments + digest-and-purify the insert). Enzyme catalog via the hook.

def _make_synthetic_fragment(seq: str, *, enz_left: str, enz_right: str,
                               source_label: str = "",
                               features: "list[dict] | None" = None,
                              ) -> dict:
    """Synthesise a Fragment from a linear DNA sequence by stamping
    canonical sticky ends from the chosen enzymes. The simulator doesn't
    pretend to find recognition sites in the input — it just synthesises the
    overhangs the chosen enzymes would leave.

    NOTE — schematic only. This keeps the WHOLE input as `top_seq` (it does
    NOT cut), so it is used for the Constructor's puzzle-piece T-view (which
    only needs the enzyme overhangs, fed a dummy sequence) and as a low-level
    overhang primitive in the unit tests. The REAL insert excision —
    digesting a PCR product and purifying away the primer pad / off-cut bases
    so they never reach the clone — goes through `_excise_pcr_insert`. Don't
    route a real cloning insert through here: its untrimmed `top_seq` would
    carry the pad + outside-the-cut site bases into the ligation product.

    Both enzymes must resolve via `_state._all_enzymes_hook()` (built-in NEB ∪
    user-added custom enzymes). Raises ValueError on unknown names.
    Features (if any) are carried through verbatim in `top_seq`-local
    coordinates — NOT shifted here."""
    catalog = _state._all_enzymes_hook()
    if enz_left not in catalog:
        raise ValueError(f"unknown enzyme: {enz_left!r}")
    if enz_right not in catalog:
        raise ValueError(f"unknown enzyme: {enz_right!r}")
    site_l, fwd_l, rev_l = catalog[enz_left]
    site_r, fwd_r, rev_r = catalog[enz_right]
    site_l_u = site_l.upper()
    site_r_u = site_r.upper()
    site_l_len = len(site_l_u)
    site_r_len = len(site_r_u)
    # Canonical overhang for `enz_left`: top-strand bases of the
    # recognition site between min(fwd, rev) and max(fwd, rev). This
    # is what the user effectively "buys" by adding the recognition
    # site as a primer tail and then digesting.
    lo_l, hi_l = min(fwd_l, rev_l), max(fwd_l, rev_l)
    lo_r, hi_r = min(fwd_r, rev_r), max(fwd_r, rev_r)
    # Type IIS enzymes (BsaI, Esp3I, BsmBI, etc.) cut OUTSIDE their
    # recognition site, so `hi > site_len` and the overhang depends
    # on bases the user supplies AFTER the recognition — not on
    # the recognition itself. The synthetic-fragment model can't
    # know what those bases are, so it'd produce an empty overhang
    # and silently fail to ligate. Reject upfront with a message
    # pointing at the literal-digest mode (a) which DOES handle
    # Type IIS correctly because it operates on the actual sequence.
    if hi_l > site_l_len or lo_l < 0:
        raise ValueError(
            f"{enz_left!r} cuts outside its recognition site (Type IIS); "
            f"use 'From plasmid' mode for literal digest"
        )
    if hi_r > site_r_len or lo_r < 0:
        raise ValueError(
            f"{enz_right!r} cuts outside its recognition site (Type IIS); "
            f"use 'From plasmid' mode for literal digest"
        )
    overhang_l = site_l_u[lo_l:hi_l]
    overhang_r = site_r_u[lo_r:hi_r]
    kind_l = ("blunt" if fwd_l == rev_l
              else "5'" if fwd_l < rev_l else "3'")
    kind_r = ("blunt" if fwd_r == rev_r
              else "5'" if fwd_r < rev_r else "3'")
    return {
        "top_seq":      seq.upper(),
        "left":  {"overhang_seq": overhang_l, "kind": kind_l,
                  "enzyme": enz_left},
        "right": {"overhang_seq": overhang_r, "kind": kind_r,
                  "enzyme": enz_right},
        "features":     [dict(f) for f in (features or [])],
        "source_label": source_label,
    }


def _enzyme_is_type_iis(name: str) -> bool:
    """True when ``name`` cuts OUTSIDE its recognition site (Type IIS —
    BsaI / BsmBI / BbsI / SapI / Esp3I …). The add-cut-sites cloning model
    only places the recognition site in the primer tail, so a Type IIS
    enzyme (whose overhang depends on bases AFTER the site) can't be used
    that way — mirrors the reject in `_make_synthetic_fragment`."""
    ent = _state._all_enzymes_hook().get(name)
    if not ent or len(ent) < 3:
        return False
    try:
        site = ent[0]
        lo = min(int(ent[1]), int(ent[2]))
        hi = max(int(ent[1]), int(ent[2]))
    except (TypeError, ValueError):
        return False
    return hi > len(site) or lo < 0


# Largest total of bases a tailed PCR product can lose to its two off-cuts
# (primer pad + the site bases outside each cut). Anything larger means the
# "interior" piece came from sites INSIDE the user's region.
_TAILED_PCR_OFFCUT_MAX_BP = 60


@_timed("op.excise_pcr_insert", threshold_ms=25)
def _excise_pcr_insert(seq: str, enz_left: str, enz_right: str, *,
                        features: "list[dict] | None" = None,
                        source_label: str = "",
                        pad: str = "GCGC",
                       ) -> "tuple[dict | None, str | None]":
    """Digest a PCR product and return ONLY the purified insert — the bench
    "cut, then gel-purify away the primer off-cuts" step. Returns
    ``(fragment_or_None, error_or_None)``.

    This is the biologically-faithful replacement for handing a PCR / feature
    insert to `_make_synthetic_fragment`, which kept the WHOLE input as the
    fragment's `top_seq` — so the GCGC primer pad + the recognition-site bases
    OUTSIDE the cut leaked into the ligated clone ("extra bases in the
    product"). At the bench those off-cuts are tiny end pieces you purify away;
    only the middle fragment carries into the ligation.

    Two input shapes, one identical result:

      * **Full PCR product** already carrying the ``[pad][site]…[site][pad]``
        primer tails — what the Clone-region (Alt+Shift+P) workflow builds, or
        a user pasting their real amplicon. A literal linear digest drops the
        flanking pad/off-cut pieces and keeps the single middle fragment.
      * **Bare region** the user amplified (no tails — the Constructor's manual
        "Paste DNA" donor). We wrap it in the SAME ``[pad][site]…[site][pad]``
        the tailed primers would add, then digest — so the purified insert is
        byte-identical to the full-product case.

    Either way NONE of the primer-added pad / outside-the-cut site bases
    survive into the fragment; the retained POST-cut site bases (which reform
    the recognition site when it ligates) DO stay, exactly as at the bench. The
    overhang sequence + kind come straight from the real cut (`_fragments_from_
    cuts`), so 5'/3'/blunt, palindromic and asymmetric cutters all land right
    and the fragment ligates against a literally-digested vector without the
    convention mismatch the synthetic model had.

    Features (amplicon-local coords) are slotted onto the insert by
    `_fragments_from_cuts`; on the wrap path they're first offset past the
    synthesised ``[pad][site]`` lead so they still land on the payload.

    Type IIS is refused (the recognition-only tail can't encode an outside
    cut — mirrors `_make_synthetic_fragment`); use 'From plasmid' literal
    digest for those."""
    catalog = _state._all_enzymes_hook()
    for e in (enz_left, enz_right):
        if e not in catalog:
            return None, f"Unknown enzyme: {e!r}"
        if _enzyme_is_type_iis(e):
            return None, (f"{e} is Type IIS (cuts outside its recognition "
                          "site) — not supported by add-cut-sites cloning; use "
                          "'From plasmid' for a literal digest.")
    cleaned = "".join(c for c in (seq or "").upper()
                       if c in "ACGTRYWSMKBDHVN")
    if not cleaned:
        return None, "Empty PCR-product sequence."

    def _interior(amp: str, feats: "list[dict] | None") -> list[dict]:
        # Literal LINEAR digest, then keep fragments cut on BOTH ends (a real
        # enzyme cut, not the molecule's own linear terminus). The pad/off-cut
        # end pieces always carry one `linear` edge, so they fall away; the
        # purified insert is the piece flanked by two cuts.
        cuts = _enzyme_cuts(amp, [enz_left, enz_right], circular=False)
        frags = _fragments_from_cuts(amp, cuts, circular=False,
                                       features=feats,
                                       source_label=source_label)
        return [f for f in frags
                if f["left"].get("kind") != "linear"
                and f["right"].get("kind") != "linear"]

    def _internal_site_err() -> str:
        return (f"The {enz_left}"
                + (f"/{enz_right}" if enz_right != enz_left else "")
                + " recognition site occurs inside the region you're cloning — "
                "the amplicon would be cut internally and the clone would fail. "
                "Pick an enzyme whose site isn't in your insert.")

    # 1) Treat the input as a FULL PCR product first (tails already present).
    interior = _interior(cleaned, features)
    if len(interior) == 1:
        frag = interior[0]
        # "Already tailed" only when the two cuts sit at the TERMINI: a real
        # tailed amplicon loses just its pad + the outside-the-cut site bases.
        # A bare region that merely CONTAINS one site of each enzyme also
        # digests to one interior piece — and that piece was returned as the
        # insert, silently discarding the rest of the user's region (a
        # 1,212 bp gene cloned as 406 bp; audit 2026-09-22). Large off-cuts
        # mean the sites are inside the region: refuse, as the tailed path
        # already did for the same biology.
        offcut = len(cleaned) - len(frag.get("top_seq") or "")
        if offcut <= _TAILED_PCR_OFFCUT_MAX_BP:
            return frag, None
        return None, _internal_site_err()
    if len(interior) > 1:
        return None, _internal_site_err()

    # 2) No fragment flanked by two cuts → the input is the BARE region (no
    #    tails). Wrap it the way tailed primers would and digest that.
    # A DEGENERATE recognition string (SfiI `GGCCNNNNNGGCC`, BstXI, DraIII,
    # BglI, PflMI, BsiHKAI …) is a PATTERN, not DNA. Wrapping the payload in
    # the literal catalog string put `N`/`W`/`R` characters into the molecule,
    # which no scanner matches — so the digest found nothing and the function
    # blamed the user's sequence ("check the recognition sites") for every
    # such enzyme. Instantiate an arbitrary concrete expansion; the flanks are
    # discarded after the cut, so which one is immaterial.
    site_l = _instantiate_iupac_site(catalog[enz_left][0].upper())
    site_r = _instantiate_iupac_site(catalog[enz_right][0].upper())
    lead = len(pad) + len(site_l)
    wrapped = pad + site_l + cleaned + site_r + _rc(pad)
    w_feats = ([_shifted_feature(f, lead) for f in features]
               if features else None)
    interior = _interior(wrapped, w_feats)
    if len(interior) == 1:
        return interior[0], None
    if len(interior) > 1:
        return None, _internal_site_err()
    return None, (f"Couldn't cut the PCR product with {enz_left} / "
                  f"{enz_right} — check the recognition sites.")


# One concrete base per IUPAC code, for turning a degenerate recognition
# PATTERN into a real DNA word that a scanner can actually match.
_IUPAC_PICK = {
    "A": "A", "C": "C", "G": "G", "T": "T", "U": "T",
    "R": "A", "Y": "C", "S": "G", "W": "A", "K": "G", "M": "A",
    "B": "C", "D": "A", "H": "A", "V": "A", "N": "A",
}


def _instantiate_iupac_site(site: str) -> str:
    """Replace every ambiguity code in a recognition site with one concrete
    base, so the result is DNA rather than a pattern. Already-concrete sites
    come back unchanged."""
    return "".join(_IUPAC_PICK.get(ch, ch) for ch in (site or "").upper())


@_timed("op.excise_fragment_pair", threshold_ms=25)
def _excise_fragment_pair(seq: str, enzyme_names: list[str], *,
                           circular: bool = True,
                           features: "list[dict] | None" = None,
                           source_label: str = "",
                          ) -> tuple[list[dict], "dict | None"]:
    """Mode (a) helper for both insert and vector: digest `seq` with
    the given enzymes; return ``(fragments, error_dict_or_none)``. If
    the digest produces exactly 2 fragments (typical 1-cut + 1-cut
    case on a circular plasmid), the caller picks one as the insert
    or vector. Otherwise an error dict is returned describing the
    cut count problem.

    The error dict has shape ``{"error": str, "cuts": [{enzyme, top}]}``
    so the UI can surface it clearly."""
    cuts = _enzyme_cuts(seq, enzyme_names, circular=circular)
    n_cuts = len(cuts)
    if n_cuts == 0:
        return [], {"error": (f"no cut sites found for "
                                f"{', '.join(enzyme_names) or '(none)'}"),
                     "cuts": []}
    # Categorise per enzyme so the error message is specific.
    per_enzyme: dict[str, int] = {}
    for c in cuts:
        per_enzyme[c["enzyme"]] = per_enzyme.get(c["enzyme"], 0) + 1
    # The cut count is decided BEFORE any fragment is built: a refusal used
    # to build every fragment, features included, and then throw them away —
    # 4 s on a 4 Mbp / 4,000-feature record, paid again for every enzyme
    # pair a search tries (audit 2026-10-23). No caller reads the fragments
    # of a refused digest.
    if circular and n_cuts < 2:
        return [], {
            "error":
                (f"need ≥2 cuts to excise an insert; "
                 f"got {n_cuts} on a circular plasmid"),
            "cuts": [{"enzyme": c["enzyme"], "top": c["top"]} for c in cuts],
        }
    # Exactly-2 cuts is the only ligation-compatible case for the
    # 2-fragment "insert + vector" model. ≥3 cuts on a circular plasmid
    # produces N fragments and the caller can't unambiguously pick the
    # "insert" vs the "vector" — surface the ambiguity here so future
    # callers can't quietly take fragments[0:2] and ship a wrong product.
    if circular and n_cuts > 2:
        per_enz_str = ", ".join(f"{e}×{n}" for e, n in per_enzyme.items())
        return [], {
            "error":
                (f"got {n_cuts} cut sites ({per_enz_str}); "
                 f"need exactly 2 for unambiguous excise. "
                 f"Pick a different enzyme pair."),
            "cuts": [{"enzyme": c["enzyme"], "top": c["top"]} for c in cuts],
        }
    fragments = _fragments_from_cuts(seq, cuts, circular=circular,
                                       features=features,
                                       source_label=source_label)
    return fragments, None


def _fragment_is_ligatable(frag: dict) -> bool:
    """True when BOTH ends of `frag` came from an enzyme cut.

    A `kind == "linear"` edge is the MOLECULE'S OWN terminus, not a cut — it
    carries no overhang and `_ends_compatible` refuses it, so a piece with one
    is a dead end in any ligation. On a circular digest every piece is
    two-cut by construction; on a LINEAR one the two flanking pieces are the
    off-cuts you gel-purify away at the bench.

    No-raise on a malformed fragment (a non-dict, a `None` end) — a cloning
    run must not die on a shape it can only answer "no" about, and "no" is
    the safe answer: an unreadable end is not a proven cut."""
    if not isinstance(frag, dict):
        return False
    left, right = frag.get("left"), frag.get("right")
    if not isinstance(left, dict) or not isinstance(right, dict):
        return False
    return left.get("kind") != "linear" and right.get("kind") != "linear"


def _ligatable_fragments(fragments: list[dict]) -> list[dict]:
    """The pieces of a digest that can actually take part in a ligation —
    i.e. cut on both ends. See `_fragment_is_ligatable`."""
    return [f for f in (fragments or []) if _fragment_is_ligatable(f)]


def _pick_linear_ligatable_fragment(fragments: list[dict],
                                     enzyme_names: list[str],
                                     *,
                                     what: str = "fragment",
                                    ) -> "tuple[dict | None, str | None]":
    """Resolve the ONE usable piece of a **linear** source's digest. Returns
    ``(fragment, None)`` or ``(None, error_message)``.

    A linear molecule cut at N positions yields N+1 pieces, so the circular
    world's "exactly 2 fragments" rule does not apply to it (that rule is
    sacred for CIRCULAR sources only — see [PIT-25] and
    `_excise_fragment_pair`, which correctly declines to enforce it on the
    linear path). The piece that matters is the one flanked by two real cuts;
    the two end pieces carry the molecule's own termini and are the bench's
    gel-purified-away off-cuts. This is the same rule `_excise_pcr_insert`
    applies to a PCR product, lifted so a STORED linear fragment (the
    Domesticator's `FRAG-…` records, an imported gBlock, a linearised
    backbone arm) behaves identically.

    There is deliberately no "pick which one" here: with one cut per enzyme
    exactly one piece has two cut ends. Two such pieces means an enzyme cuts
    INSIDE the region — at the bench that clone fails, so it is refused by
    name rather than silently resolved by size (the never-assume-the-smaller-
    fragment rule)."""
    fragments = [f for f in (fragments or []) if isinstance(f, dict)]
    usable = _ligatable_fragments(fragments)
    if len(usable) == 1:
        return usable[0], None
    names = ", ".join(dict.fromkeys(str(n) for n in (enzyme_names or []) if n)
                      ) or "(none)"
    if not usable:
        n_cuts = sum(1 for f in fragments
                      if isinstance(f.get("right"), dict)
                      and f["right"].get("kind") != "linear")
        return None, (
            f"This {what} is LINEAR, so releasing a piece needs a cut at "
            f"BOTH ends — {names} cut it {n_cuts} time(s), leaving every "
            f"piece with one uncut end. Add an enzyme that cuts on the "
            f"other side of the region you want.")
    # >1 two-cut piece ⇒ a site sits inside the region.
    counts: dict[str, int] = {}
    for f in fragments:
        right = f.get("right")
        e = (right.get("enzyme") or "") if isinstance(right, dict) else ""
        if e:
            counts[e] = counts.get(e, 0) + 1
    internal = [e for e, n in counts.items() if n > 1] or list(counts)
    return None, (
        f"{' / '.join(internal)} cuts INSIDE this {what} — the digest leaves "
        f"{len(usable)} pieces with two cut ends, so the part you want would "
        f"be cut in two. Pick an enzyme whose site isn't inside it.")


# ═══ Golden-Braid (BsaI Type IIS) fragment-based scrub — moved from the hub ══
# Cures sites by splitting at each cluster into BsaI-tailed PCR fragments that
# Golden-Gate reassemble into the cured plasmid (real digest+ligate, verified).
# Uses primer's _scrub_design + the now-local _ligate_fragments/_close_circular.

# ── Scrub: Golden Braid (BsaI Type IIS) fragment-based curing ───────────────
#
# An alternative re-circularization to the QuikChange path above. Instead of
# one whole-plasmid amplicon that self-anneals, the plasmid is split at each
# cure cluster into PCR fragments; each fragment's primers carry a BsaI
# (GGTCTC) 5' tail + the NATIVE 4 nt junction overhang, and a Golden Gate /
# Golden Braid (BsaI) reaction reassembles the fragments seamlessly — the
# only net change vs the original is the cured sites.
#
# Because BsaI is the ASSEMBLY enzyme, EVERY BsaI site in the plasmid (not
# just user-listed ones) must be cured — a retained BsaI site is cut
# mid-reaction and scrambles the product. That is the "an unwanted site IS
# BsaI" edge case: BsaI is force-added to the cure set, and a BsaI site that
# can't be silently removed makes the whole Golden Braid design fail (you
# can't Golden-Gate around a site the enzyme still cuts). The cure is sliced
# into the primer ends from the CURED template, so each amplicon is
# internally BsaI-clean; a digest+ligate simulation then proves the
# reassembled product equals the cured plasmid (catastrophic-class: the
# design IS the product). Primer-tail layout mirrors the Domesticator
# (PAD + GGTCTC + spacer + native binding); the binding's first 4 nt ARE the
# fusion overhang, so reassembly restores native sequence except the cures.

_SCRUB_GB_ENZYME    = "BsaI"
_SCRUB_GB_SITE      = "GGTCTC"
_SCRUB_GB_PAD       = "GCGC"        # 5' pad → efficient terminal cutting
_SCRUB_GB_SPACER    = "A"           # 1 nt between recognition and the overhang
_SCRUB_GB_TARGET_TM = 60.0          # NN target for each fragment's annealing arm
_SCRUB_GB_BIND_MIN  = 18
# Grow the binding to reach `_SCRUB_GB_TARGET_TM` while keeping the TOTAL
# scrub oligo (tail + binding) within `_PRIMER_MAX_OLIGO_LEN` — same
# oligo-length budget as every other primer path. 50 − 11 nt tail = 39.
_SCRUB_GB_BIND_MAX  = _PRIMER_MAX_OLIGO_LEN - (
    len(_SCRUB_GB_PAD) + len(_SCRUB_GB_SITE) + len(_SCRUB_GB_SPACER))
_SCRUB_GB_MIN_FRAG  = 50            # shorter than this is impractical to PCR + gel
_SCRUB_GB_OH_SLIDE  = 10            # ± window to slide a junction for a clean overhang
_SCRUB_GB_CLUSTER_FOOTPRINT = 18    # tighter than QuikChange: both arms must reach


def _scrub_gb_overhang_ok(oh: str) -> bool:
    """A 4 nt Golden Gate overhang is usable iff it is exactly 4 ACGT bases,
    NOT palindromic (a palindromic overhang ligates to its own RC → a
    fragment flips or concatemerizes), and not a single base ×4 (AAAA/TTTT/…
    ligate promiscuously and misassemble). These are the standard Golden Gate
    fidelity rules — the difference between a clean 4 nt junction and a
    scrambled assembly."""
    if len(oh) != 4 or any(c not in "ACGT" for c in oh):
        return False
    if oh == _rc(oh):                  # palindrome
        return False
    if len(set(oh)) == 1:              # AAAA / CCCC / GGGG / TTTT
        return False
    return True


def _scrub_gb_cluster_center(positions: list, n: int) -> int:
    """Midpoint coordinate of a cure cluster (wrap-aware), where the junction
    cut is centred so both flanking primers reach every cure in the cluster."""
    start, end = _scrub_cluster_span(positions, n)   # end < start ⇒ wraps origin
    span = (end - start) % n
    return (start + span // 2) % n


def _scrub_gb_pick_cuts(cured: str, clusters: list, n: int) -> tuple:
    """One cut position per cluster, each yielding a clean, mutually-unique
    4 nt Golden Gate overhang `cured[cut:cut+4]`. Searches outward from each
    cluster centre within ±_SCRUB_GB_OH_SLIDE. An overhang AND its reverse
    complement are both reserved once used, so no two junctions can ligate
    cross-wise. Returns `(cuts_sorted, None)` or `(None, reason)` when a
    cluster has no usable overhang window (e.g. an AT-homopolymer junction)."""
    used: set = set()
    raw: list = []
    for c in clusters:
        positions = c["positions"] if isinstance(c, dict) else c
        center = _scrub_gb_cluster_center(positions, n)
        chosen: "int | None" = None
        for d in range(0, _SCRUB_GB_OH_SLIDE + 1):
            for p in dict.fromkeys(((center + d) % n, (center - d) % n)):
                oh = _circ_extract(cured, p, 4, n)
                if not _scrub_gb_overhang_ok(oh):
                    continue
                if oh in used or _rc(oh) in used:
                    continue
                chosen = p
                used.add(oh)
                used.add(_rc(oh))
                break
            if chosen is not None:
                break
        if chosen is None:
            return None, (
                f"no unique non-palindromic BsaI overhang within "
                f"{_SCRUB_GB_OH_SLIDE} bp of the cure near {center} bp — "
                "the QuikChange method has no overhang constraint")
        raw.append(chosen)
    return sorted(set(raw)), None


def _scrub_gb_fragment(cured: str, cut_l: int, cut_r: int, n: int, *,
                       single: bool, idx: int) -> dict:
    """Design ONE Golden Braid fragment + its BsaI-tailed primer pair. The
    fragment spans junction `cut_l`→`cut_r` (the whole plasmid when `single`,
    i.e. a lone junction whose fragment self-circularises). Both primers are
    sliced from the CURED template, so the cure rides in the primer end and
    the binding's first 4 nt are the native fusion overhang."""
    span = n if single else (cut_r - cut_l) % n
    body_len = span + 4                 # include the right overhang's 4 nt
    tail = _SCRUB_GB_PAD + _SCRUB_GB_SITE + _SCRUB_GB_SPACER
    # Forward primer: native binding STARTING at the left junction; its first
    # 4 nt become the 5' overhang after BsaI cuts 1 nt past the recognition.
    fwd_full_bind = _circ_extract(cured, cut_l, _SCRUB_GB_BIND_MAX, n)
    fwd_bind, fwd_tm = _pick_binding_region(
        fwd_full_bind, _SCRUB_GB_TARGET_TM,
        _SCRUB_GB_BIND_MIN, _SCRUB_GB_BIND_MAX)
    fwd_full = tail + fwd_bind
    # Reverse primer: binding ENDS at cut_r+4 (so its last template base is the
    # 4 nt right overhang). rc() of that window is the bottom-strand 5'→3'
    # primer; its first 4 nt = rc(right overhang). Prefix-of-rc trick: growing
    # the picked length extends the 3' anchor leftward while the 5' overhang
    # stays fixed (same as `_pick_binding_region`'s prefix selection).
    rev_win = _circ_extract(cured, (cut_r + 4 - _SCRUB_GB_BIND_MAX) % n,
                            _SCRUB_GB_BIND_MAX, n)
    rev_bind, rev_tm = _pick_binding_region(
        _rc(rev_win), _SCRUB_GB_TARGET_TM,
        _SCRUB_GB_BIND_MIN, _SCRUB_GB_BIND_MAX)
    rev_full = tail + rev_bind
    return {
        "index": idx, "cut_l": cut_l, "cut_r": cut_r, "span": body_len,
        "oh_left": _circ_extract(cured, cut_l, 4, n),
        "oh_right": _circ_extract(cured, cut_r, 4, n),
        "fwd_seq": fwd_full, "rev_seq": rev_full,
        "fwd_bind_len": len(fwd_bind), "rev_bind_len": len(rev_bind),
        "fwd_tm": round(fwd_tm, 1), "rev_tm": round(rev_tm, 1),
        "fwd_gc": round(_mut_gc_pct(fwd_full), 1),
        "rev_gc": round(_mut_gc_pct(rev_full), 1),
    }


def _scrub_gb_build_amplicons(orig: str, cured: str, frags: list, n: int, *,
                              single: bool) -> list:
    """Reconstruct each Golden Braid fragment's REAL PCR product:
    ``tail + body + _rc(tail)`` — ``tail`` is the BsaI cassette
    (``_SCRUB_GB_PAD + _SCRUB_GB_SITE + _SCRUB_GB_SPACER``) and ``body`` carries
    the CURED base inside each primer's binding footprint but the ORIGINAL-
    template base in the PCR-copied middle (a cure outside primer reach would NOT
    make it into the product). Shared by `_scrub_gb_verify` (the design-time
    proof) and the Apply-cure save, which digests + ligates these EXACT amplicons
    so the saved intermediates and the assembled product are the same molecules.
    Returns ``[{index, cut_l, body, amplicon}, …]`` in fragment order.

    NOTE: not `_simulate_pcr` — that is exact-match only and explicitly does not
    handle 5' tailed primers; this is the faithful tailed-mutagenic-PCR product."""
    tail = _SCRUB_GB_PAD + _SCRUB_GB_SITE + _SCRUB_GB_SPACER
    out: list = []
    for fr in frags:
        cut_l, cut_r = fr["cut_l"], fr["cut_r"]
        span = n if single else (cut_r - cut_l) % n
        body_len = span + 4              # include the right overhang's 4 nt
        fwd_len, rev_len = fr["fwd_bind_len"], fr["rev_bind_len"]
        chars: list = []
        for i in range(body_len):
            g = (cut_l + i) % n
            if i < fwd_len or i >= body_len - rev_len:
                chars.append(cured[g])   # inside a primer footprint → cured
            else:
                chars.append(orig[g])    # PCR-copied middle → original template
        body = "".join(chars)
        out.append({"index": fr["index"], "cut_l": cut_l, "body": body,
                    "amplicon": tail + body + _rc(tail)})
    return out


def _scrub_gb_verify(orig: str, cured: str, frags: list, n: int, *,
                     single: bool) -> tuple:
    """Catastrophic-class proof. Build each amplicon AS REAL PCR PRODUCES IT
    (`_scrub_gb_build_amplicons`) then: (1) confirm exactly two BsaI sites per
    amplicon (the two tails, no internal site), (2) release each fragment
    body, (3) ligate by chaining native overhangs, and (4) assert the
    reassembled circle equals the CURED plasmid with no forbidden site left.
    Returns `(ok, errors)`."""
    errors: list = []
    site_pat = _iupac_pattern(_SCRUB_GB_SITE)
    rc_pat = _iupac_pattern(_rc(_SCRUB_GB_SITE))
    amps = _scrub_gb_build_amplicons(orig, cured, frags, n, single=single)
    bodies: list = []
    for a in amps:
        amplicon = a["amplicon"]
        n_sites = len(site_pat.findall(amplicon)) + len(rc_pat.findall(amplicon))
        if n_sites != 2:
            errors.append(
                f"fragment {a['index'] + 1}: amplicon carries {n_sites} BsaI "
                "site(s) (expected exactly 2 — the two tails); an internal "
                "site slipped through and would be cut mid-assembly")
        bodies.append((a["cut_l"], a["body"]))
    if not bodies:
        return False, ["no fragments to verify"]
    bodies.sort(key=lambda t: t[0])
    # Each body ends with the next fragment's left overhang (4 nt shared at the
    # junction); drop it so each base appears once in the reassembled circle.
    product = "".join(b[:-4] for _, b in bodies)
    expect = _circ_extract(cured, bodies[0][0], n, n)
    if len(product) != n or product != expect:
        errors.append(
            "re-assembled product does not equal the cured plasmid — a cure "
            "fell outside primer reach of its junction, or a junction is "
            "mis-placed")
    # Final whole-circle scan: the product must be BsaI-CLEAN (wrap-aware).
    # Every BsaI site was force-cured and the assembly cuts off the added
    # tails, so a residual BsaI would mean the reaction re-cuts the product
    # (fratricide). NON-assembly unwanted sites that couldn't be cured stay
    # reported in `sites_skipped` (exactly like QuikChange) — they leave the
    # product unchanged at that site but must NOT fail the whole design.
    asm = (_SCRUB_GB_SITE, _rc(_SCRUB_GB_SITE))
    if _forbidden_hit_set(product + product[:len(_SCRUB_GB_SITE) - 1], asm):
        errors.append("re-assembled product still carries a BsaI site")
    return (not errors), errors


def _assemble_scrub_amplicons_real(amplicon_specs: list, *,
                                   enzyme: str = _SCRUB_GB_ENZYME
                                   ) -> "str | None":
    """The REAL Golden Braid assembly behind Apply cure (vs the design-time
    proof in `_scrub_gb_verify`, which string-chains bodies): genuinely
    BsaI-digest each amplicon (`_digest_with_enzymes`), keep the released insert
    body (the ONLY fragment with a sticky overhang on BOTH edges — each end stub
    has one ``linear`` edge), chain the inserts by matching native 4 nt overhangs
    (`_ligate_fragments`), and close the circle (`_close_circular`) — the same
    primitives the Constructor's Golden Gate assembly uses.

    `amplicon_specs` is ``[{cut_l, amplicon}, …]``; ``cut_l`` orders the inserts
    around the plasmid. Returns the circular product's top-strand sequence, or
    None if any digest / overhang-mismatch / closure step fails — the caller then
    ABORTS the save rather than persist a mis-assembled plasmid."""
    inserts: list = []
    for spec in sorted(amplicon_specs, key=lambda s: s["cut_l"]):
        try:
            frags = _digest_with_enzymes(spec["amplicon"], [enzyme],
                                         circular=False)
        except Exception:
            _log.exception("scrub assemble: BsaI digest failed")
            return None
        body = [f for f in frags
                if f.get("left", {}).get("kind") != "linear"
                and f.get("right", {}).get("kind") != "linear"]
        if len(body) != 1:
            _log.error("scrub assemble: amplicon released %d insert(s) "
                       "(expected exactly 1 between the two BsaI cuts)",
                       len(body))
            return None
        inserts.append(body[0])
    if not inserts:
        return None
    chained = inserts[0]
    for nxt in inserts[1:]:
        chained = _ligate_fragments(chained, nxt)
        if chained is None:
            _log.error("scrub assemble: overhang mismatch chaining fragments")
            return None
    closed = _close_circular(chained)
    if closed is None:
        _log.error("scrub assemble: terminal overhangs don't close the circle")
        return None
    return str(closed.get("top_seq") or "") or None


# ═══ Golden Gate / MoClo (Type IIS) assembly — SC-H ════════════════════════════
# Overhang-directed N-part assembly: digest every part + the destination vector
# with the Type IIS enzyme (BsaI / BsmBI / BbsI / SapI / Esp3I), keep each
# released body (cut on BOTH ends), then chain them by their native 4 nt
# overhangs into a circle. Unlike the scrub assembler above the parts are NOT
# pre-ordered — the overhangs alone dictate the order (the whole point of Golden
# Gate). [INV-127: the design IS the product — a real digest + ligation.]


def _gg_released_bodies(seq: str, enzyme: str, *, circular: bool,
                         features: "list[dict] | None" = None,
                         source_label: str = "") -> list[dict]:
    """Digest `seq` with `enzyme` and return only the fragments cut on BOTH
    ends — the released part body / vector backbone with two sticky overhangs
    (the off-cut end stubs each keep one ``linear`` molecule-terminus edge and
    fall away). Mirrors `_assemble_scrub_amplicons_real`'s body selection.

    `features` (in `seq` coordinates) ride along into the released
    fragments in FRAGMENT-local coordinates — which is all
    `carry_annotations` on a one-pot assembly needs, because
    `_ligate_fragments` then shifts them into product coordinates as it
    chains. Features on a stub that falls away are dropped with it."""
    frags = _digest_with_enzymes(seq, [enzyme], circular=circular,
                                  features=features,
                                  source_label=source_label)
    return [f for f in frags
            if f.get("left", {}).get("kind") != "linear"
            and f.get("right", {}).get("kind") != "linear"]


# Bound on the chain search below. A one-pot reaction with more distinct
# fragments than this is not something the simulator should silently spend
# exponential time on; the caller gets a clear refusal instead.
_GG_MAX_FRAGMENTS = 60

# Node budget for the whole chain search of ONE simulation (shared across
# every seed). With unique overhangs the search is linear and never comes
# near this; with a heavily DUPLICATED overhang set and nothing that closes,
# a plain DFS is factorial in the fragment count — 30 parts all reading
# `AAAA→AAAA` would run forever inside a read endpoint. Exhaustion is
# REPORTED, never silently swallowed: an incomplete search cannot be allowed
# to read as "this design can't be built".
_GG_MAX_SEARCH_NODES = 200_000

# How many distinct circles are enumerated per seed before the search stops.
# More than one already proves the overhang set is ambiguous; the exact count
# past that buys nothing. It IS a cap, so a result at the ceiling is reported
# as "at least N" rather than as an exact tally.
_GG_MAX_SOLUTIONS = 8


def _gg_overhang_labels(frags: list[dict]) -> list[str]:
    """``["CGCT→TTAC", "TTAC→GGAG", …]`` — each fragment's two sticky ends.

    A failed assembly is diagnosed by looking for the overhang with no
    partner, so the error message shows these rather than asserting a cause."""
    out = []
    for f in frags:
        lo = (f.get("left", {}) or {}).get("overhang_seq", "") or "blunt"
        ro = (f.get("right", {}) or {}).get("overhang_seq", "") or "blunt"
        out.append(f"{lo}→{ro}")
    return out


def _gg_close_chain(seed: dict, required: list[dict], optional: list[dict],
                    budget: "list[int] | None" = None,
                    ) -> "list[list[dict]]":
    """Every circular arrangement that starts at `seed`, uses EVERY fragment in
    `required`, may use any subset of `optional`, and closes back onto `seed`'s
    left end.

    This is the general Golden Gate: the destination vector does NOT have to
    contribute exactly one backbone piece. A vector carrying background enzyme
    sites is cut into several pieces, and the real reaction reassembles ALL of
    them around the parts — the design is still fully determinate as long as
    the overhangs are unique. `optional` is that pool of vector pieces: the
    stuffer/dropout ones simply never appear in a chain that uses every part.

    Returns the solutions found (order is the order they were discovered).
    Search is depth-first over overhang matches, so with unique overhangs there
    is one candidate per step and this costs O(fragments); a duplicated
    overhang branches, which is exactly the ambiguity the caller must be told
    about, so more than one solution coming back is a RESULT, not a failure.

    `budget` is a single-element list of remaining node visits, shared across
    the seeds of one simulation. It is DECREMENTED in place, so the caller can
    tell an exhausted search from a search that finished and found nothing —
    those two must not read the same, since one means "unbuildable" and the
    other means "I stopped looking".

    Each fragment is tried in BOTH orientations. A Golden Gate fragment is
    double-stranded: what makes the assembly directional is its OVERHANGS, not
    which strand the file happens to store. A part supplied reverse-complemented
    — an insert read off the minus strand, a vector saved flipped — presents the
    same two overhangs at swapped ends, and trying only the stored orientation
    reported "the overhangs don't chain" for an assembly that works at the bench
    (audit 2026-09-22). The flip goes through `_rc_fragment`, which moves the
    overhang bases to the strand they are now on."""
    solutions: "list[list[dict]]" = []
    pool = list(required) + list(optional)
    if budget is None:
        budget = [_GG_MAX_SEARCH_NODES]
    # Identity, not equality: two fragments can be byte-identical (a duplicated
    # part) and still be two separate molecules.
    required_ids = {id(f) for f in required}
    # Orientation variants, keyed by the ORIGINAL fragment's id so `used` and
    # `required_ids` keep working on identity: a fragment and its flip are one
    # molecule and must never both appear in a chain. Cached rather than
    # recomputed per visit — `_rc_fragment` rebuilds top_seq and every feature.
    # Each variant is tagged with the ORIGINAL fragment's id and whether it is
    # the flip, so a caller can canonicalise a chain across seeds. `id()` of a
    # freshly built flip is not stable between `_gg_close_chain` calls, and the
    # simulator calls this once per vector piece — without the tags, one circle
    # found from two seeds would count as two products and raise a spurious
    # ambiguity warning.
    variants: "dict[int, list[dict]]" = {}
    for f in pool:
        f.setdefault("_gg_src_id", id(f))
        f.setdefault("_gg_flipped", False)
        try:
            flipped = _rc_fragment(f)
        except Exception:
            _log.exception("golden gate: could not flip fragment %r",
                           f.get("source_label"))
            variants[id(f)] = [f]
            continue
        flipped["_gg_src_id"] = f["_gg_src_id"]
        flipped["_gg_flipped"] = True
        # A palindromic fragment flips onto itself; offering it twice would
        # double every solution count, which reads as ambiguity that isn't.
        same = (flipped.get("top_seq") == f.get("top_seq")
                and flipped.get("left", {}).get("overhang_seq")
                == f.get("left", {}).get("overhang_seq"))
        variants[id(f)] = [f] if same else [f, flipped]

    def _walk(chain: list, ligated: dict, used: set) -> None:
        if len(solutions) >= _GG_MAX_SOLUTIONS:   # enough to prove ambiguity
            return
        if budget[0] <= 0:
            return
        budget[0] -= 1
        if required_ids <= used and _close_circular(ligated) is not None:
            solutions.append(list(chain))
            # Deliberately NOT returning here: with a duplicated overhang a
            # LONGER chain can close as well, and that second product is the
            # ambiguity the caller has to hear about. Unique overhangs make
            # the extra scan of the pool find nothing, so this costs O(pool).
        for f in pool:
            if id(f) in used:
                continue
            for cand in variants[id(f)]:
                nxt = _ligate_fragments(ligated, cand)
                if nxt is None:
                    continue
                chain.append(cand)
                used.add(id(f))
                _walk(chain, nxt, used)
                used.discard(id(f))
                chain.pop()

    _walk([seed], seed, {id(seed)})
    return solutions


def _simulate_golden_gate(part_seqs: list[str], vector_seq: str, *,
                          enzyme: str = _SCRUB_GB_ENZYME,
                          part_features: "list[list[dict]] | None" = None,
                          vector_features: "list[dict] | None" = None,
                          part_circular: "list[bool] | None" = None,
                          ) -> dict:
    """Simulate a Golden Gate / MoClo (Type IIS) one-pot assembly.

    Digests each part in `part_seqs` and the destination `vector_seq` with
    `enzyme`, then chains the released fragments by matching 4 nt overhangs
    into a circular product. The parts may be supplied in ANY order — the
    overhangs determine the assembly order. Returns:

    ``{ok, product_seq, length, circular, n_parts, enzyme, order,
       junctions:[{overhang}], n_residual_sites, n_vector_sites,
       n_vector_fragments, n_vector_fragments_used, vector_cut_bp,
       features, warnings, errors}``

    Pass `vector_features` and per-part `part_features` (each in ITS OWN
    parent's coordinates, positionally matched to `part_seqs`) to get an
    ANNOTATED product: the digest slots them onto the released fragments
    and the chaining ligation shifts them into product coordinates, so the
    feature map falls out of the same simulation that built the sequence
    rather than a second sequence-similarity pass. `features` is
    ``[]`` when nothing was supplied. A feature the digest halved and the
    ligation put back together is rejoined; one left genuinely in pieces
    is labelled ``(disrupted)``.

    **The vector does not have to be cut exactly twice.** A destination
    plasmid carrying background `enzyme` sites is cut into several pieces and
    the real one-pot reaction reassembles ALL of them around the parts; the
    design is still determinate as long as the overhangs are unique. Every
    released vector piece therefore goes into the chain search, and the ones
    that aren't part of the closed product (the stuffer/dropout) are reported
    as dropped. Pre-2026-08-26 the simulator assumed a single backbone piece
    and answered a 5-cut vector with "the overhangs don't chain … check that
    adjacent parts share a 4 nt overhang" — pointing at the parts, which were
    fine.

    `ok:false` (with `errors`) when the enzyme isn't Type IIS, a part doesn't
    release exactly one fragment, or the overhangs don't chain into a closed
    circle — and in that last case the error reports how many times the
    vector was cut and where, because that is usually the answer. Fidelity
    `warnings` flag a non-unique junction overhang (ambiguous assembly), a
    residual enzyme site in the product (it would be re-cut), and a vector
    that can re-circularise without the parts (empty-vector background)."""
    warnings: list[str] = []
    if not _enzyme_is_type_iis(enzyme):
        return {"ok": False, "errors": [
            f"{enzyme!r} is not a Type IIS enzyme — Golden Gate / MoClo needs "
            f"one that cuts OUTSIDE its recognition site (BsaI / BsmBI / BbsI "
            f"/ SapI / Esp3I)."], "warnings": []}
    if not part_seqs:
        return {"ok": False, "errors": ["no parts supplied"], "warnings": []}

    part_feats = list(part_features or [])
    part_circ = list(part_circular or [])
    part_frags: list[dict] = []
    parts_released: "list[dict]" = []
    for i, ps in enumerate(part_seqs):
        ps_u = (ps or "").upper()
        is_circ = bool(part_circ[i]) if i < len(part_circ) else False
        try:
            bodies = _gg_released_bodies(
                ps_u, enzyme, circular=is_circ,
                features=(part_feats[i] if i < len(part_feats) else None))
        except Exception as exc:               # pragma: no cover - defensive
            return {"ok": False, "warnings": [],
                    "errors": [f"part {i + 1}: digest failed: {exc}"]}
        if len(bodies) != 1:
            # A declared-CIRCULAR part cut twice releases two two-cut pieces —
            # the cassette and the backbone — and which one is the part cannot
            # be read off the sequence. Refuse by NAME, with both candidates,
            # rather than resolve it by size: "never assume the smaller
            # fragment is the payload" is a standing invariant here, and
            # `make-l0-part-from-fragment` already refuses this same input for
            # the same reason.
            if is_circ and len(bodies) == 2:
                return {"ok": False, "warnings": [], "errors": [
                    f"part {i + 1} is circular and {enzyme} releases TWO "
                    f"fragments from it ("
                    + " and ".join(
                        f"{len(b.get('top_seq') or '')} bp "
                        f"{(b.get('left') or {}).get('overhang_seq') or 'blunt'}"
                        f"→"
                        f"{(b.get('right') or {}).get('overhang_seq') or 'blunt'}"
                        for b in bodies)
                    + "), so which one is the part is ambiguous — excise it "
                      "first and pass the linear fragment."]}
            return {"ok": False, "warnings": [], "errors": [
                f"part {i + 1} released {len(bodies)} fragment(s) when cut "
                f"with {enzyme} (expected exactly 1 between two {enzyme} "
                f"sites — check the part's flanking sites / orientation)."]}
        # **Say what was actually released from each part.** The default
        # topology is LINEAR and is deliberately NOT being changed
        # (`[INV-215]`: label the fiction, don't move the default) — but the
        # wrong reading used to be SILENT. When a circular part plasmid's
        # cassette spans bp 0, the two-cut piece IS THE BACKBONE and the
        # part's own two halves become the discarded end stubs; `len(bodies)
        # != 1` never fires, so the simulation returned `ok: true` with a
        # product that does not contain the part, and the response was
        # byte-identical to the correct case apart from its length. Measured:
        # 5 of 9 rotations of one pUPD2-like L0 plasmid (audit 2026-11-09).
        # `carry_annotations` on the agent endpoint REQUIRES a saved library
        # entry's verbatim sequence — i.e. a circular plasmid — so this is a
        # normal input shape, and `make-l0-part-from-fragment` already
        # refuses it by name for exactly this reason.
        #
        # There is no sequence-only way to tell a linear fragment from a
        # plasmid here, and that was MEASURED rather than assumed: read as a
        # circle, every shape — bare cassette, flanked synthesis fragment,
        # and plasmid at either rotation — releases exactly two two-cut
        # bodies, and the linear read always takes the first. So this reports
        # the fact instead of guessing, and a caller who knows the topology
        # passes `part_circular`.
        _lb = bodies[0]
        parts_released.append({
            "part":     i + 1,
            "topology": "circular" if is_circ else "linear",
            "length":   len(_lb.get("top_seq") or ""),
            "oh5":      (_lb.get("left") or {}).get("overhang_seq") or "",
            "oh3":      (_lb.get("right") or {}).get("overhang_seq") or "",
            "input_bp": len(ps_u),
        })
        part_frags.append(bodies[0])

    vec_seq_u = (vector_seq or "").upper()
    try:
        vec_bodies = _gg_released_bodies(vec_seq_u, enzyme, circular=True,
                                          features=vector_features)
        vec_cuts = _enzyme_cuts(vec_seq_u, [enzyme], circular=True)
    except Exception as exc:                   # pragma: no cover - defensive
        return {"ok": False, "warnings": [],
                "errors": [f"vector: digest failed: {exc}"]}
    # Vector facts worth reporting whatever happens next — when the chain
    # fails, "cut 5 times at …" is almost always the real answer, and the old
    # message sent the reader off to audit the parts instead.
    vec_facts = {
        "n_vector_sites":     len(vec_cuts),
        "n_vector_fragments": len(vec_bodies),
        "vector_cut_bp":      [int(c.get("top", -1)) for c in vec_cuts],
    }
    if not vec_bodies:
        return {"ok": False, "warnings": [], **vec_facts, "errors": [
            f"vector released no fragment when cut with {enzyme} — it needs "
            f"two {enzyme} sites flanking the dropout."]}

    n_frag = len(part_frags) + len(vec_bodies)
    if n_frag > _GG_MAX_FRAGMENTS:
        return {"ok": False, "warnings": [], **vec_facts, "errors": [
            f"{n_frag} fragments ({len(part_frags)} part + "
            f"{len(vec_bodies)} vector) exceeds the {_GG_MAX_FRAGMENTS}-"
            f"fragment simulation cap — split the assembly into levels."]}

    # Seed at each released vector piece and find every circular arrangement
    # that uses ALL the parts. Vector pieces are OPTIONAL: a 2-site dropout
    # vector contributes one backbone and leaves the stuffer out, while a
    # vector carrying background sites contributes several pieces that all
    # have to go back in. Both fall out of the same search.
    solutions: "list[list[dict]]" = []
    seen_circles: "set[tuple]" = set()
    search_budget = [_GG_MAX_SEARCH_NODES]      # shared across every seed
    capped = False
    for vstart in vec_bodies:
        others = [f for f in vec_bodies if f is not vstart]
        found = _gg_close_chain(vstart, part_frags, others, search_budget)
        capped = capped or len(found) >= _GG_MAX_SOLUTIONS
        for chain in found:
            # The same circle seeded from a different vector piece is the same
            # product, so canonicalise the ORDER by rotating the smallest id
            # to the front. Comparing SETS would be wrong: two chains over the
            # same fragments in a different order are different sequences, and
            # that is precisely the ambiguity worth reporting.
            #
            # The key is (source fragment, orientation), not `id()`: a flipped
            # variant is rebuilt per seed, so raw ids would make one circle look
            # like one product per seed it was found from. Orientation stays IN
            # the key because a part assembled backwards is a different molecule.
            ids = tuple((f.get("_gg_src_id", id(f)), bool(f.get("_gg_flipped")))
                        for f in chain)

            def _rot(t: tuple) -> tuple:
                lo = t.index(min(t))
                return t[lo:] + t[:lo]
            # ...and over the OTHER STRAND: the same circle read the other way
            # is the chain reversed with every piece flipped. Found from a
            # second seed that way, one molecule was counted as two and raised
            # an ambiguity warning that isn't (round-2 hardening, 2026-09-25).
            canon = min(_rot(ids),
                        _rot(tuple((sid, not fl) for sid, fl in reversed(ids))))
            if canon not in seen_circles:
                seen_circles.add(canon)
                solutions.append(chain)
    if not solutions and search_budget[0] <= 0:
        # An exhausted search is NOT the same answer as "this can't be built",
        # and must never be reported as one.
        return {"ok": False, "warnings": [], **vec_facts, "errors": [
            f"the assembly search hit its {_GG_MAX_SEARCH_NODES}-step limit "
            "before finding a circle — this usually means many fragments "
            "share the same overhang, so the number of possible orders "
            "explodes. Whether a product exists is UNKNOWN here, not 'no'. "
            "Redesign to all-distinct 4 nt overhangs: "
            + ", ".join(_gg_overhang_labels(part_frags))]}
    if not solutions:
        # Show the WORK, not a guess at the cause: every fragment the digest
        # actually produced with the overhangs it actually carries. The
        # dangling one is then visible at a glance, instead of the reader
        # being sent to audit parts that were fine all along.
        why = ("the overhangs don't chain every part + the vector into a "
               "closed circle. Vector: cut " + str(len(vec_cuts)) +
               f"× by {enzyme} (bp "
               + ", ".join(str(c) for c in vec_facts["vector_cut_bp"])
               + f"), releasing {len(vec_bodies)} fragment(s) "
               + ", ".join(_gg_overhang_labels(vec_bodies))
               + ". Parts: " + ", ".join(_gg_overhang_labels(part_frags))
               + ".")
        if len(vec_bodies) > 2:
            why += (" The vector backbone is NOT a single piece — background "
                    f"{enzyme} sites split it, and every released vector "
                    "fragment has to find a partner too. Domesticate the "
                    "vector, or check the dangling overhang above.")
        else:
            why += (" Check that adjacent parts share a 4 nt overhang and "
                    "that the vector's two overhangs match the assembly's "
                    "ends.")
        return {"ok": False, "warnings": [], **vec_facts,
                "vector_fragment_overhangs": _gg_overhang_labels(vec_bodies),
                "part_overhangs": _gg_overhang_labels(part_frags),
                "errors": [why]}

    chain = solutions[0]
    ligated = chain[0]
    for f in chain[1:]:
        nxt = _ligate_fragments(ligated, f)
        assert nxt is not None     # the search only returns ligatable chains
        ligated = nxt
    closed = _close_circular(ligated)
    assert closed is not None      # ditto for the closing join
    if len(solutions) > 1:
        # "at least" when the enumeration hit its ceiling — an exact-looking
        # tally that is really a cap is the kind of quiet inaccuracy this
        # whole batch is about.
        how_many = (f"At least {len(solutions)}" if capped
                    else f"{len(solutions)}")
        warnings.append(
            f"{how_many} different circles can form from these fragments — "
            "the overhang set is ambiguous, so the product below is only one "
            "of the possible outcomes; redesign to all-distinct 4 nt "
            "overhangs.")
    elif search_budget[0] <= 0:
        # One product found, but the hunt for OTHERS was cut short — say so
        # rather than letting a single result imply "and only this one".
        warnings.append(
            "the search for alternative products hit its step limit, so this "
            "product is not confirmed to be the only one the reaction can "
            "make — check that every junction overhang is distinct.")
    # Keyed on the SOURCE fragment, as the chain search is: a vector body
    # used in its flipped orientation is a different object with the same
    # `_gg_src_id`, and keying on `id()` would report it dropped.
    used = {f.get("_gg_src_id", id(f)) for f in chain}
    # Vector pieces left out of the product are the dropout/stuffer — that is
    # what a destination vector's stuffer is FOR, so this is reported, not
    # warned about. (Vector religation background is a property of every
    # dropout vector; warning on it every time would be noise.)
    dropped = [f for f in vec_bodies
               if f.get("_gg_src_id", id(f)) not in used]
    product = str(closed.get("top_seq") or "")
    # Fidelity: every junction overhang must be DISTINCT, or the reaction can
    # mis-assemble (two junctions with the same overhang are interchangeable).
    junctions = [f.get("right", {}).get("overhang_seq", "") for f in chain]
    if len(set(junctions)) != len(junctions):
        warnings.append(
            "non-unique junction overhang(s) — the assembly is ambiguous and "
            "can mis-assemble; redesign to all-distinct 4 nt overhangs.")
    # Residual enzyme sites in the product would be re-cut in the one-pot rxn.
    try:
        residual = _enzyme_cuts(product, [enzyme], circular=True)
    except Exception:                          # pragma: no cover - defensive
        residual = []
    if residual:
        warnings.append(
            f"{len(residual)} residual {enzyme} site(s) in the product — it "
            f"would be re-cut during the one-pot reaction; domesticate them "
            f"out of the parts first.")
    prod_feats = [dict(f) for f in (closed.get("features") or [])]
    if prod_feats:
        n_prod = len(product)
        # Same two passes the traditional-cloning engine runs, for the same
        # reasons: a feature halved at the origin or at a cut and put back
        # together by the ligation is ONE feature again (and was never
        # disrupted); whatever is still in pieces gets labelled.
        prod_feats = _rejoin_origin_split_features(prod_feats, n_prod)
        prod_feats = _rejoin_cut_split_features(prod_feats, n_prod,
                                                 top_seq=product)
        _label_disrupted_split_features(prod_feats, [enzyme], total=n_prod)
    return {
        "ok":              True,
        "product_seq":     product,
        "length":          len(product),
        "features":        prod_feats,
        "circular":        True,
        "n_parts":         len(part_frags),
        # WHAT WAS RELEASED from each part, and under which topology. A part
        # supplied as a circular plasmid whose cassette spans bp 0 releases
        # its BACKBONE instead of the part, and the rest of this response
        # cannot tell you that happened — `ok` is true, `n_parts` is 1 and the
        # warnings are identical to the correct case. These rows are how a
        # caller sees it (audit 2026-11-09). See `part_circular`.
        "parts_released":  parts_released,
        "enzyme":          enzyme,
        "order":           [f.get("source_label") or f"frag{i}"
                            for i, f in enumerate(chain)],
        "junctions":       [{"overhang": j} for j in junctions],
        "n_residual_sites": len(residual),
        # How much of the vector actually went into the product. A dropout
        # vector reads 2 fragments / 1 used; a vector with background sites
        # reads more, and seeing that here is how you find out the backbone
        # wasn't one piece.
        "n_vector_fragments_used": len(vec_bodies) - len(dropped),
        **vec_facts,
        "warnings":        warnings,
        "errors":          [],
    }


def _scrub_gb_design(seq: str, feats: "list | None" = None, enzymes=None, *,
                     circular: bool = True, codon_raw: "dict | None" = None
                     ) -> dict:
    """Plan a Golden Braid (BsaI Type IIS) fragment cure of `seq`. Cures the
    selected unwanted sites AND every BsaI site (the assembly enzyme), splits
    the plasmid at each cure cluster into PCR fragments with BsaI-tailed
    primers carrying the native 4 nt junction overhangs, and verifies a
    digest+ligate reassembles the cured plasmid seamlessly. Pure biology —
    designs the primers but mutates nothing on disk.

    `codon_raw` biases coding cures toward host-frequent synonyms (tie-break
    only — synonymy is guaranteed independently). Returns a result dict with
    `ok`, `cured_seq`, `fragments` (each with its primer pair + overhangs),
    `sites_removed` / `sites_skipped`, `verified`, `warnings`, and `errors`."""
    seq = (seq or "").upper()
    n = len(seq)
    # The assembly enzyme MUST be in the cure set — a retained BsaI site is cut
    # during the Golden Gate reaction and scrambles the product. Force-add it
    # so BsaI is always cured, never merely tolerated ("unwanted site IS BsaI").
    base = list(enzymes) if enzymes is not None else list(_SCRUB_DEFAULT_ENZYMES)
    if _SCRUB_GB_ENZYME not in base:
        base.append(_SCRUB_GB_ENZYME)
    plan = _scrub_design(seq, feats, base, circular=circular,
                         codon_raw=codon_raw)
    result: dict = {
        "ok": True, "method": "golden_braid", "enzyme": _SCRUB_GB_ENZYME,
        "orig_seq": seq, "cured_seq": plan.get("cured_seq", seq),
        "edits": list(plan.get("edits", [])),
        "sites_removed": list(plan.get("sites_removed", [])),
        "sites_skipped": list(plan.get("sites_skipped", [])),
        "fragments": [], "n_fragments": 0, "verified": False,
        "warnings": list(plan.get("warnings", [])), "errors": [],
    }
    if not seq:
        result["ok"] = False
        result["errors"].append("No sequence loaded.")
        return result
    if not plan.get("ok", False):
        result["ok"] = False
        result["errors"].append("Curing failed; nothing to assemble.")
        return result
    # Edge case — a BsaI site that can't be silently cured is FATAL for Golden
    # Braid: you cannot Golden-Gate around a site the assembly enzyme cuts.
    bsai_skipped = [s for s in result["sites_skipped"]
                    if s.get("enzyme") == _SCRUB_GB_ENZYME]
    if bsai_skipped:
        result["ok"] = False
        spots = ", ".join(str(s.get("pos")) for s in bsai_skipped)
        result["errors"].append(
            f"{len(bsai_skipped)} BsaI site(s) (at {spots}) can't be silently "
            "removed, but BsaI is the assembly enzyme — it would cut the "
            "fragments mid-reaction. Golden Braid curing is impossible here; "
            "use QuikChange, or supply a codon table so the coding site has a "
            "synonymous alternative.")
        return result
    cured = result["cured_seq"]
    if not result["edits"]:
        result["warnings"].append(
            "No sites needed curing — nothing to fragment.")
        return result
    # Junctions sit at cure clusters (tighter footprint than QuikChange so both
    # flanking primer arms reach every cure in the cluster).
    gb_clusters = _scrub_cluster_edits(
        [e["pos"] for e in result["edits"]], n,
        footprint=_SCRUB_GB_CLUSTER_FOOTPRINT)
    cuts, reason = _scrub_gb_pick_cuts(cured, gb_clusters, n)
    if not cuts:                       # None (no clean overhang) or empty
        result["ok"] = False
        result["errors"].append(reason or "could not place any junction")
        return result
    single = (len(cuts) == 1)
    frags: list = []
    for k in range(len(cuts)):
        cut_l = cuts[k]
        cut_r = cuts[0] if single else cuts[(k + 1) % len(cuts)]
        frags.append(_scrub_gb_fragment(cured, cut_l, cut_r, n,
                                        single=single, idx=k))
    short = [fr for fr in frags if fr["span"] < _SCRUB_GB_MIN_FRAG]
    if short:
        result["ok"] = False
        result["errors"].append(
            f"{len(short)} fragment(s) shorter than {_SCRUB_GB_MIN_FRAG} bp — "
            "the junctions are too close to PCR + gel-purify reliably; use "
            "QuikChange or cure fewer sites.")
        result["fragments"] = frags
        result["n_fragments"] = len(frags)
        return result
    ok, errors = _scrub_gb_verify(seq, cured, frags, n, single=single)
    result["fragments"] = frags
    result["n_fragments"] = len(frags)
    result["verified"] = ok
    if not ok:
        result["ok"] = False
        result["errors"].extend(errors)
    return result


# ═══ Golden-Braid / MoClo domestication primer designers — moved from the hub ═
# _design_gb_primers (single-part domestication) + _design_operon_soe_primers
# (whole-operon SOE) + the grammar-position / forbidden-site / pair-name helpers.
# Reuse primer L2 (designers + _scrub_design) + codon L2 (_codon_fix_*) + the
# GB grammar data (dataaccess) + _atg_offset_for_part (local).

# Backbone-marker detection for the dropout picker in the resolver below.
# cloning (L3) can't import splicecraft_seqanalysis._fragment_has_backbone_marker
# (L3→L3 cycle: seqanalysis imports cloning's _excise_fragment_pair), so a
# compact copy of its constants lives here — keep in sync with
# splicecraft_seqanalysis._BACKBONE_{FEATURE_TYPES,LABEL_KEYWORDS}.
_ACCEPTOR_BACKBONE_FEATURE_TYPES = frozenset({"rep_origin", "oriT"})
_ACCEPTOR_BACKBONE_LABEL_KEYWORDS = (
    "ori", "rep_origin", "ampr", "kanr", "specr", "specinomycin",
    "spectinomycin", "cmr", "chloramphenicol",
    "carbr", "carbenicillin",
    # bare "selection"/"antibiotic" excluded on purpose — see the rationale on
    # splicecraft_seqanalysis._BACKBONE_LABEL_KEYWORDS (a counter-selection
    # dropout labeled "...selection..." must NOT read as backbone).
)
# Every keyword above matches only at a WORD START, minus the suffixes each
# one happens to open. Without that, `"ori"` matched inside `EcoRI` (and
# `Aequorea victoria`, and `a priori`) and tagged payload halves as backbone —
# the 2026-08-17 field report. The full reasoning, with worked examples, is on
# splicecraft_seqanalysis `_label_keyword_re`; this is its hand-kept mirror
# (L3 can't import seqanalysis — cycle), behaviour-pinned by
# test_traditional_cloning.py::TestBackboneMarkerVocabulary.
_ACCEPTOR_BACKBONE_LABEL_TRAPS = {
    "ori": ("ent", "gina"),          # orientation, original — NOT origin(s)
}
def _acceptor_label_keyword_re() -> "re.Pattern[str]":
    """Compile the keywords into one word-start alternation. Mirror of
    seqanalysis `_label_keyword_re` — that one carries the reasoning."""
    parts: list[str] = []
    for kw in _ACCEPTOR_BACKBONE_LABEL_KEYWORDS:
        if not kw:
            continue          # an empty branch would match EVERY label
        bad = _ACCEPTOR_BACKBONE_LABEL_TRAPS.get(kw)
        parts.append(re.escape(kw)
                     + (f"(?!{'|'.join(b for b in bad if b)})" if bad else ""))
    if not parts:
        return re.compile(r"(?!)")        # never matches — fail CLOSED
    return re.compile(r"(?<![^\W\d_])(?:" + "|".join(parts) + r")",
                      re.IGNORECASE)


_ACCEPTOR_BACKBONE_LABEL_RE = _acceptor_label_keyword_re()
# Whole-token keywords — mirrors seqanalysis `_BACKBONE_TOKEN_KEYWORDS`. These
# are too short to survive even a word-start match ("erm" opens "ermine",
# "tetr" opens "tetratricopeptide"), and are consulted ONLY on gene-bearing
# feature types — a `regulatory` or `primer_bind` label mentioning a marker
# names something NEAR the gene, not the gene. The tet family lives here for
# both reasons (see the seqanalysis constant for the worked examples).
_ACCEPTOR_BACKBONE_TOKEN_FEATURE_TYPES = frozenset({"cds", "gene"})
_ACCEPTOR_BACKBONE_TOKEN_KEYWORDS = frozenset({
    "erm", "ermb", "ermc", "ermam", "erma", "ermg",
    "bla", "cat", "aada", "aac", "aph",
    "neo", "neor", "nptii", "kan",
    "smr", "hyg", "hygr", "hph",
    "zeo", "zeor", "ble", "gmr", "gent",
    "tetm", "teta", "tetl",
    "tetr", "tetracyclin", "tetracycline",
    "puror", "pac", "sh", "nat1",
})


def _frag_carries_backbone_marker(frag: dict) -> bool:
    """True iff ``frag``'s features include an origin / resistance marker — the
    signal that identifies the vector BACKBONE (never the dropout an insert
    replaces). Mirrors splicecraft_seqanalysis._fragment_has_backbone_marker,
    including its tolerance for malformed input: this runs inside the
    domestication resolver, so a fragment dict that isn't shaped as expected
    must read as "no marker", never raise."""
    if not isinstance(frag, dict):
        return False
    feats = frag.get("features")
    if not isinstance(feats, (list, tuple)):
        return False
    for f in feats:
        if not isinstance(f, dict):
            continue
        ftype = str(f.get("type") or "").lower()
        if ftype in _ACCEPTOR_BACKBONE_FEATURE_TYPES:
            return True
        label = str(f.get("label") or "")
        if not label:
            continue
        # Substring pre-filter then the word-start rule — see the note on
        # seqanalysis `_feature_is_backbone_marker` (the regex can only match
        # where the bare keyword already occurs, so the gate is sound).
        low = label.lower()
        if (any(kw in low for kw in _ACCEPTOR_BACKBONE_LABEL_KEYWORDS)
                and _ACCEPTOR_BACKBONE_LABEL_RE.search(label)):
            return True
        if ftype in _ACCEPTOR_BACKBONE_TOKEN_FEATURE_TYPES:
            tokens = {t.lower()
                      for t in re.split(r"[^A-Za-z0-9]+", label) if t}
            if tokens & _ACCEPTOR_BACKBONE_TOKEN_KEYWORDS:
                return True
    return False


def _acceptor_vector_features(rec) -> "list[dict]":
    """Minimal feature dicts (type/label/start/end) from a parsed entry-vector
    record, so the digest can tag which fragment carries a backbone marker.
    Skips features whose coords don't resolve.

    Coordinates come from `_feat_bounds`, which keeps an origin-spanning feature
    encoded as ``end < start`` — the form `_split_features_at_cuts` recognises.
    Reading ``int(loc.start)`` / ``int(loc.end)`` instead (sacred #9) flattened a
    wrap to its OUTER bounds, so an AmpR annotated across bp 0 became a feature
    covering nearly the whole plasmid: the splitter then put a piece of it on
    BOTH halves of the digest, both halves reported a backbone marker, and
    `_pick_insert_fragment` fell back to the size heuristic this function exists
    to replace (audit 2026-09-22).
    """
    out: list[dict] = []
    total = len(getattr(rec, "seq", "") or "")
    circular = _record_is_circular(rec)
    for f in getattr(rec, "features", None) or []:
        bounds = _feat_bounds(f, total, circular=circular) if total else None
        if bounds is None:
            continue
        s, e, _strand = bounds
        if e == s:
            continue
        try:
            q = getattr(f, "qualifiers", {}) or {}
            lbl = (q.get("label") or q.get("gene") or q.get("product")
                   or [""])[0]
        except Exception:
            lbl = ""
        out.append({"type": str(getattr(f, "type", "") or ""),
                    "label": str(lbl or ""), "start": s, "end": e})
    return out


def _entry_vector_acceptor_overhangs(
    grammar_id: str, role: str = "", enzyme: str = "",
) -> "tuple[str, str] | None":
    """The 4-nt overhang pair a domestication fragment must PRESENT to drop
    into the CONFIGURED entry vector for ``(grammar_id, role)``.

    Digests that vector with ``enzyme`` (the grammar's Type IIS enzyme) and
    returns the dropout/stuffer fragment's ``(oh5, oh3)`` — the acceptor
    overhangs the incoming part inherits. For a two-tier Golden-Braid UPD
    vector these are the EXTERNAL entry overhangs (e.g. ``CTCG`` / ``TGAG``),
    which differ from the grammar's INTERNAL category overhangs (``AATG`` /
    ``GCTT`` for a CDS): the fragment enters the vector on the external pair
    (Esp3I/BsmBI) and later releases the L0 part on the internal pair (BsaI),
    which the vector's own nested sites regenerate. `_design_gb_primers` nests
    the category overhangs inside this pair when they differ.

    Returns ``None`` — and the caller keeps the classic one-tier layout
    (category overhang IS the entry overhang, standard MoClo pUPD2) — when no
    vector is configured, it carries no sequence, or it doesn't cut to a clean
    2-fragment acceptor. Never raises: a misconfigured vector degrades to the
    safe one-tier default rather than aborting the design."""
    if not enzyme:
        return None
    try:
        ev = _get_entry_vector(grammar_id, role or "")
    except Exception:
        _log.exception("_entry_vector_acceptor_overhangs: EV lookup failed")
        return None
    if not isinstance(ev, dict):
        return None
    gb = ev.get("gb_text") or ""
    if not gb:
        return None
    try:
        rec = _gb_text_to_record(gb)
        seq = str(getattr(rec, "seq", "") or "").upper()
        if not seq:
            return None
        frags, err = _excise_fragment_pair(
            seq, [enzyme], circular=True,
            features=_acceptor_vector_features(rec))
    except Exception:
        _log.exception("_entry_vector_acceptor_overhangs: EV digest failed")
        return None
    if err is not None or len(frags) != 2:
        return None
    # Identify the DROPOUT (the fragment an insert replaces) by the ABSENCE of a
    # backbone marker — NOT by size, which inverts the overhang order the moment
    # a visible-marker / counterselection dropout outgrows the backbone (never
    # assume the smaller frag is the payload). Fall back to smallest only when
    # the marker signal is ambiguous (both or neither fragment annotated).
    non_backbone = [f for f in frags if not _frag_carries_backbone_marker(f)]
    stuffer = (non_backbone[0] if len(non_backbone) == 1
               else min(frags, key=lambda f: len(f.get("top_seq", ""))))
    oh5 = ((stuffer.get("left") or {}).get("overhang_seq") or "").upper()
    oh3 = ((stuffer.get("right") or {}).get("overhang_seq") or "").upper()
    if len(oh5) == 4 and len(oh3) == 4:
        return (oh5, oh3)
    return None


def _dom_primer_pair_names(part_name: str, idx: int = 1) -> "tuple[str, str]":
    """The canonical ``(fwd, rev)`` primer NAMES for a domestication pair:
    ``{part_name}-DOM-{idx}-F`` / ``-R``. Single source of the naming
    convention shared by `_save_primers_to_library` (the primer LIBRARY
    entry), the `primer_bind` feature LABELS on the fragment + clone (via
    `_part_primer_labels`), and the construction-history ``<Oligo>`` names
    — so every surface shows the SAME name for a given primer (user
    request 2026-06-05: "all unified"). ``idx`` is the 1-indexed pair
    number within a run, matching `_save_primers_to_library`'s loop."""
    base = str(part_name or "").strip() or "part"
    return f"{base}-DOM-{idx}-F", f"{base}-DOM-{idx}-R"


def _grammar_position_by_type(grammar: dict, ptype: str) -> "dict | None":
    """Helper: find the position spec for a given part type within a
    grammar. ``None`` if the grammar doesn't define that type — which
    e.g. means CDS-NS isn't a valid pick under MoClo Plant."""
    for pos in grammar.get("positions", []):
        if pos.get("type") == ptype:
            return pos
    return None


def _gb_find_forbidden_hits(
    seq: str,
    sites: "dict[str, str] | None" = None,
) -> list[tuple[str, str, int]]:
    """Return ``(enzyme_name, site_found, position)`` for **every** internal
    Type IIS recognition in *seq*, on both forward and reverse strands.

    The ``sites`` map (``{enzyme_name: recognition}``) defaults to the
    Golden Braid L0 forbidden set (Esp3I + BsaI). Pass a different
    grammar's ``forbidden_sites`` to scan against MoClo (BsaI + BpiI),
    a custom grammar, or any other Type IIS combination. Returns every
    occurrence — not just the first per enzyme. Critical for accurate
    reporting when an insert contains multiple sites: the user must
    know about all of them before paying for a gBlock synthesis.
    Results are sorted by position to aid downstream reporting.
    """
    if sites is None:
        sites = _GB_DOMESTICATION_FORBIDDEN
    out: list[tuple[str, str, int]] = []
    for name, site in sites.items():
        if not isinstance(site, str) or not site:
            continue
        rc = _rc(site)
        needles = [site] if rc == site else [site, rc]
        for needle in needles:
            start = 0
            while True:
                pos = seq.find(needle, start)
                if pos == -1:
                    break
                out.append((name, needle, pos))
                start = pos + 1
    out.sort(key=lambda t: (t[2], t[0], t[1]))
    return out


def _grammar_scrub_sites(
    grammar: "dict | None",
    *,
    floor: "dict[str, str] | None" = None,
) -> "tuple[dict[str, str], list[str]]":
    """Return ``({enzyme: recognition}, warnings)`` — every Type IIS site that
    must be ABSENT from a part domesticated under *grammar*.

    THE RULE: **a grammar always scrubs what it cuts with.** Its declared
    ``forbidden_sites`` is a FLOOR, not the whole answer — the grammar's own
    ``enzyme`` (the current cut) and ``level_up_enzyme`` (which releases the
    part one level up) are force-added whenever that map leaves them out. A
    retained site for the assembly enzyme is cut during the very reaction the
    part was designed for, so it must be cured, never merely tolerated: the
    same rule, for the same reason, as `_scrub_gb_design` force-adding its
    assembly enzyme to the cure set.

    This exists because the two halves of a grammar are authored differently
    and so could disagree. The enzymes are picked from the catalog; the
    ``forbidden_sites`` map is free text typed into the grammar editor, and an
    empty dict in a freshly scaffolded one. The half nobody checked was the
    half that decided what got scrubbed. An absent or empty map fell back to
    the Golden Braid default (BsaI + Esp3I) whatever the grammar actually cut
    with — so a custom grammar on BbsI scrubbed BsaI and Esp3I, reported a
    clean part, and left every ``GAAGAC`` in place, to be cut mid-reaction at
    the bench with nothing in the app having said a word. See ``[INV-248]``.

    The merge is strictly ADDITIVE: never fewer sites than the grammar
    declared, so no design that scrubbed a site before stops scrubbing it now.
    The *floor* is applied only to a grammar that declares nothing at all —
    an under-specified grammar keeps its historical scrub set AND gains its
    own enzymes, which is the conservative direction when the author has not
    said what they meant.

    Enzymes are de-duplicated by RECOGNITION, not by name: BbsI/BpiI (like
    Esp3I/BsmBI) are one site under two labels, and reporting the same base
    twice would describe it two contradictory ways — the rule
    ``_synthesis_lint`` already applies to isoschizomers.

    An enzyme name that does not resolve in the catalog is reported in
    *warnings* rather than skipped in silence, because a typo'd enzyme
    otherwise finds no sites and reads as a clean part (``[INV-172]``).
    """
    g = grammar if isinstance(grammar, dict) else {}
    label = str(g.get("name") or g.get("id") or "?")
    sites: dict[str, str] = {}
    declared = g.get("forbidden_sites")
    if isinstance(declared, dict):
        for name, site in declared.items():
            if (isinstance(name, str) and name.strip()
                    and isinstance(site, str) and site.strip()):
                sites[name.strip()] = site.strip().upper()
    if not sites:
        sites = dict(_GB_DOMESTICATION_FORBIDDEN if floor is None else floor)
    warnings: list[str] = []
    try:
        catalog = _state._all_enzymes_hook() or {}
    except Exception:  # noqa: BLE001 - a missing catalog must not lose the floor
        _log.exception("_grammar_scrub_sites: enzyme catalog unavailable")
        catalog = {}
        warnings.append(
            "Enzyme catalog unavailable — this grammar's own enzymes could "
            "not be checked against its forbidden-site list.")
    covered = set(sites.values())
    for key in ("enzyme", "level_up_enzyme"):
        raw = g.get(key)
        if not isinstance(raw, str) or not raw.strip():
            continue
        name = raw.strip()
        if name in sites:
            continue
        ent = catalog.get(name)
        if not ent:
            if catalog:
                warnings.append(
                    f"Grammar {label} cuts with {name!r}, which is not in the "
                    f"enzyme catalog — its sites cannot be scrubbed from the "
                    f"part. Check the grammar's spelling, or add {name!r} as "
                    f"a custom enzyme.")
            continue
        try:
            site = str(ent[0] or "").strip().upper()
        except (TypeError, IndexError, KeyError):
            site = ""
        if not site or site in covered:
            continue
        sites[name] = site
        covered.add(site)
        warnings.append(
            f"Grammar {label} cuts with {name} ({site}) but does not list it "
            f"under forbidden sites — scrubbing it anyway, because a retained "
            f"{name} site is cut during the assembly this part is designed "
            f"for.")
    return sites, warnings


def _grammar_scrub_divergence(
    grammar: "dict | None",
    scrub_sites: "dict[str, str] | None",
    seq: str = "",
    *,
    circular: bool = False,
) -> dict:
    """What the active grammar REQUIRES that *scrub_sites* does not cover.

    SpliceCraft holds two unreconciled answers to "what must be absent from
    this DNA". The cloning surfaces read the grammar's own `forbidden_sites`
    (`_design_gb_primers`, `_design_operon_soe_primers`,
    `_build_synthesis_l0_fragment`, `OperonCureModal`). The codon-optimize
    surfaces read `_codon_forbidden_sites()` — the GLOBAL persisted
    ``codon_forbidden_enzymes`` list, default ``["BsaI"]``, which has no idea
    which grammar is selected. So whether a grammar's declaration is enforced
    depends on which door the user walked through, and nothing ever compared
    the two. See ``[INV-248]``.

    The separation is defensible — a codon-optimized CDS is not always an L0
    part — so this does NOT union the sets and does NOT change the returned
    DNA: the same request must keep returning the same bases to someone who
    has already ordered the gene. It makes the divergence VISIBLE instead,
    which is the ``[INV-232]`` contract (scan unasked, repair only on opt-in):
    a hazard nobody mentions reads as a clean construct.

    **Coverage is compared by RECOGNITION, never by name**, and a site covers
    its own reverse complement because `_gb_find_forbidden_hits` scans both
    strands of every listed site. Without that rule the comparison is a
    false-alarm generator: a user whose setting lists **BsmBI** and whose
    grammar declares **Esp3I** has one ``CGTCTC`` under two labels, fully
    covered, and a name diff would report it missing. Same rule as
    `_grammar_scrub_sites` and `_synthesis_lint`.

    When *seq* is given, each missing enzyme carries the 1-based `positions`
    it actually occurs at, so the warning names the damage rather than only
    the discrepancy — "BbsI is not in your scrub list" is an abstraction, "and
    there are two GAAGAC sites at +543 and +2682" is the bug.
    """
    g = grammar if isinstance(grammar, dict) else {}
    required: dict[str, str] = {}
    declared = g.get("forbidden_sites")
    if isinstance(declared, dict):
        for name, site in declared.items():
            if (isinstance(name, str) and name.strip()
                    and isinstance(site, str) and site.strip()):
                required[name.strip()] = site.strip().upper()
    have: dict[str, str] = {}
    if isinstance(scrub_sites, dict):
        for name, site in scrub_sites.items():
            if (isinstance(name, str) and name.strip()
                    and isinstance(site, str) and site.strip()):
                have[name.strip()] = site.strip().upper()
    covered: set[str] = set()
    for site in have.values():
        covered.add(site)
        try:
            covered.add(_rc(site))
        except (KeyError, TypeError, ValueError):
            pass
    missing: list[dict] = []
    for name, site in required.items():
        if site in covered:
            continue
        hit = {"enzyme": name, "site": site, "positions": []}
        if seq:
            # UPPERCASE first: `_gb_find_forbidden_hits` does a bare
            # `seq.find()`, so a lowercase CDS scans clean and this would
            # report "no sites present" on a sequence full of them. Every
            # caller inside the domesticator happens to pass uppercase; this
            # helper takes a sequence from outside and cannot assume it.
            seq = seq.upper()
            hit["positions"] = [
                p + 1 for _n, _s, p in _gb_find_forbidden_hits(
                    seq if not circular else seq + seq[:max(0, len(site) - 1)],
                    sites={name: site})
                if p < len(seq)
            ]
        missing.append(hit)
    required_recognitions: set[str] = set()
    for site in required.values():
        required_recognitions.add(site)
        try:
            required_recognitions.add(_rc(site))
        except (KeyError, TypeError, ValueError):
            pass
    extra = [{"enzyme": n, "site": s} for n, s in have.items()
             if s not in required_recognitions]
    missing.sort(key=lambda d: d["enzyme"])
    extra.sort(key=lambda d: d["enzyme"])
    label = str(g.get("name") or g.get("id") or "")
    summary = ""
    if missing:
        bits = []
        for m in missing:
            where = (f" at +{', +'.join(str(p) for p in m['positions'][:6])}"
                     if m["positions"] else "")
            bits.append(f"{m['enzyme']} ({m['site']}){where}")
        found = sum(len(m["positions"]) for m in missing)
        summary = (
            f"Grammar {label} requires {', '.join(bits)}, which the codon "
            f"scrub list does not cover"
            + (f" — {found} site(s) present in this sequence." if found
               else ". No sites are present here, but the next sequence may "
                    "carry one.")
        )
    return {
        "grammar_id": str(g.get("id") or ""),
        "grammar_name": label,
        "aligned": not missing,
        "missing": missing,
        "extra": extra,
        "summary": summary,
    }


def _gb_binding_region_advisory(
    mutations: list[str],
    insert_len: int,
    fwd_bind_len: int,
    rev_bind_len: int,
    fwd_skip: int = 0,
) -> list[dict]:
    """Return one entry per mutation that lands inside a primer binding
    window. Each entry is ``{"text", "region", "codon_start"}`` where
    ``region`` is ``"fwd"`` or ``"rev"``. Empty list when every mutation
    is safely inside the amplicon's interior.

    Why this matters: if a mutation falls inside the 5′ or 3′ binding
    window, the PCR primer won't bind perfectly to the user's original
    plasmid template — they must order the *mutated* insert as a gBlock
    and use that as the PCR template (or redesign around the site).
    """
    if not mutations or insert_len <= 0:
        return []
    positions = _codon_fix_mutation_positions(mutations)
    # The forward primer binds `insert[fwd_skip : fwd_skip+fwd_bind_len]` — an
    # ATG-fusion part (GB L0 `AATG`) sets fwd_skip=3, so the real binding does
    # NOT start at 0. Anchoring the window at 0 (the old behaviour) both
    # over-flagged mutations in the skipped overhang region AND missed the one
    # at the 3′ terminus of the binding (codon in [fwd_bind_len, fwd_bind_len+3)),
    # silently omitting the "order this as a gBlock" warning for the common
    # Golden-Braid L0 CDS path.
    fwd_lo = max(0, fwd_skip)                    # [fwd_lo, fwd_hi) covers fwd binding
    fwd_hi = fwd_lo + max(0, fwd_bind_len)
    rev_lo = insert_len - max(0, rev_bind_len)  # [rev_lo, insert_len) covers rev binding
    out: list[dict] = []
    for text, codon_start in zip(mutations, positions):
        if codon_start < 0:
            continue
        codon_end = codon_start + 3
        # A 3-nt codon overlaps the fwd window if it intersects [fwd_lo, fwd_hi).
        in_fwd = codon_start < fwd_hi and codon_end > fwd_lo
        # Overlaps the rev window if any nt is in [rev_lo, insert_len).
        in_rev = codon_end > rev_lo
        if in_fwd:
            out.append({"text": text, "region": "fwd",
                        "codon_start": codon_start})
        if in_rev:
            out.append({"text": text, "region": "rev",
                        "codon_start": codon_start})
    return out


@_timed("op.primer3.gb_design")
def _design_gb_primers(
    template_seq: str,
    start: int,
    end: int,
    part_type: str,
    target_tm: float = 60.0,
    codon_raw: "dict | None" = None,
    grammar: "dict | None" = None,
    entry_overhangs: "tuple[str, str] | None" = None,
) -> dict:
    """Design modular cloning domestication primers for a template region.

    Defaults to Golden Braid L0 (Esp3I, GGAG/TGAC/AATG/GCTT/CGCT
    overhangs); pass ``grammar`` to use a different cloning grammar
    (MoClo Plant, custom user-defined). The amplified product, after
    digestion with the grammar's enzyme, carries the 4-nt overhangs
    associated with ``part_type`` in that grammar's position table.

    Primer structure (5'→3'):

        Forward: [pad] [enzyme site] [spacer] [5' overhang]    [binding →]
        Reverse: [pad] [enzyme site] [spacer] [RC 3' overhang] [← binding RC]

    Pass ``entry_overhangs`` = ``(external_oh5, external_oh3)`` to nest a
    two-tier Golden-Braid layout: the grammar's category overhangs (``oh5`` /
    ``oh3``) move INSIDE the given external pair, so the Type IIS cut presents
    the external overhangs (which enter a UPD/pUPD entry vector) while the
    category overhangs survive to be released one level up. When ``None`` — or
    equal to the category pair — the classic one-tier layout is emitted
    unchanged (external overhang IS the category overhang, standard MoClo).
    Resolve the pair from the configured entry vector with
    :func:`_entry_vector_acceptor_overhangs`. The result reports the fragment's
    actual cut overhangs under ``entry_oh5`` / ``entry_oh3``.

    When *codon_raw* (a ``{codon: (aa, count)}`` dict from the codon-table
    registry) is supplied and *part_type* is a coding type (CDS / CDS-NS /
    C-tag), internal BsaI or Esp3I sites are silently repaired by
    substituting synonymous codons before the primers are designed — the
    returned ``insert_seq`` is then the *mutated* sequence (which is what
    the user should order as a gBlock / synthetic fragment for PCR).
    The list of substitutions made is returned under ``mutations``.

    Returns a dict with keys: part_type, position, oh5, oh3, insert_seq,
    fwd_binding, rev_binding, fwd_full, rev_full, fwd_tm, rev_tm,
    amplicon_len, mutations, and a ``pairs`` list. ``pairs`` holds one
    dict per amplicon — each with ``fwd_full``, ``rev_full``, ``fwd_tm``,
    ``rev_tm``, ``fwd_pos``, ``rev_pos``, ``fwd_binding``, ``rev_binding``,
    ``amplicon_len``. Callers that only need the first pair can continue
    to read the legacy top-level keys; multi-pair savers should iterate
    ``pairs`` (future SOE-PCR splitting for non-repairable internal sites
    will extend this list beyond one pair).
    """
    g = grammar if isinstance(grammar, dict) else _BUILTIN_GRAMMARS["gb_l0"]
    pos_spec = _grammar_position_by_type(g, part_type)
    if pos_spec is None:
        return {
            "error": f"Part type {part_type!r} is not defined in grammar "
                     f"{g.get('name', '?')}. Available types: "
                     f"{', '.join(p.get('type', '?') for p in g.get('positions', []))}.",
            "mutations": [],
        }
    pos_label, oh5, oh3 = pos_spec.get("name", "?"), pos_spec.get("oh5", ""), pos_spec.get("oh3", "")
    # A grammar scrubs what it CUTS with — its declared `forbidden_sites` is a
    # floor, and its own enzymes are force-added when that map omits them
    # ([INV-248]). `_grammar_scrub_warnings` is surfaced to the user below,
    # once `design_warnings` exists.
    forbidden_sites, _grammar_scrub_warnings = _grammar_scrub_sites(g)
    coding_types = set(g.get("coding_types", []) or _GB_CODING_PART_TYPES)
    enzyme_pad = g.get("pad", _GB_PAD)
    enzyme_site = g.get("site", _GB_L0_ENZYME_SITE)
    enzyme_spacer = g.get("spacer", _GB_SPACER)

    # Two-tier Golden-Braid nesting. `oh5`/`oh3` are the grammar's INTERNAL
    # category overhangs (AATG/GCTT for a CDS — what BsaI releases at L1). When
    # the destination entry vector exposes DIFFERENT external acceptor overhangs
    # (`entry_overhangs`, e.g. CTCG/TGAG for a UPD vector — resolved by the
    # caller via `_entry_vector_acceptor_overhangs`), the Type IIS cut must
    # present THOSE, with the category pair nested one layer in. `ent5`/`ent3`
    # are that external layer (empty ⇒ classic one-tier: category == entry, the
    # standard MoClo pUPD2 layout, byte-identical to the pre-nesting design).
    # `entry_oh5`/`entry_oh3` report the fragment's ACTUAL enzyme-cut overhangs
    # (what physically ligates into the acceptor) — the entry-vector check reads
    # these, not the category pair.
    ent5 = ent3 = ""
    entry_oh5, entry_oh3 = oh5, oh3
    if isinstance(entry_overhangs, (tuple, list)) and len(entry_overhangs) == 2:
        e5 = str(entry_overhangs[0] or "").upper()
        e3 = str(entry_overhangs[1] or "").upper()
        if len(e5) == 4 and len(e3) == 4 and (e5, e3) != (oh5.upper(), oh3.upper()):
            ent5, ent3 = e5, e3
            entry_oh5, entry_oh3 = e5, e3

    total  = len(template_seq)
    insert = _slice_circular(template_seq.upper(), start, end)
    wraps  = end < start

    # Need at least 18 bp to pick a proper binding region — otherwise
    # _pick_binding_region returns the whole (too-short) insert with Tm=0.
    if len(insert) < 18:
        return {
            "error": f"Cloning region is too short ({len(insert)} bp). "
                     f"Select at least 18 bp (recommended 25+ bp for a "
                     f"robust binding region).",
            "mutations": [],
        }

    # Internal Type IIS check. The grammar's `forbidden_sites` lists
    # every recognition that must be absent from the final part — for
    # GB L0 that's Esp3I (current cut) + BsaI (next-level reuse); for
    # MoClo Plant, BsaI + BpiI. Coding parts can be repaired via
    # synonymous codon substitution; non-coding parts have no reading
    # frame so internal sites must be fixed manually.
    mutations: list[str] = []
    # Non-fatal design notes (the caller renders them next to the primers).
    # Distinct from `error`, which means nothing was designed at all.
    design_warnings: list[str] = list(_grammar_scrub_warnings)
    initial_hits = _gb_find_forbidden_hits(insert, sites=forbidden_sites)
    if initial_hits:
        hit_str = ", ".join(
            f"{name} {site} at +{pos + 1}"
            for name, site, pos in initial_hits
        )
        can_attempt_fix = (
            part_type in coding_types
            and bool(codon_raw)
            and len(insert) % 3 == 0
        )
        if can_attempt_fix and codon_raw:
            # Inline `codon_raw` narrowing for pyright: the `bool(codon_raw)`
            # inside `can_attempt_fix` is not visible across the assignment,
            # so re-asserting truthiness here lets the type checker see
            # `codon_raw` as non-None at the call site below.
            protein = _mut_translate(insert)
            # 2026-05-27 (audit-5 H3): validate the reading frame
            # before codon repair. `_mut_translate` stops on the
            # first stop codon, so if the user's CDS selection is
            # off-frame (codon_start != 1, partial CDS, or an
            # off-by-one in the selected region) the protein comes
            # out short and `_codon_fix_sites` will silently
            # substitute synonyms in the WRONG codon table for every
            # position — silently corrupting the synthesized part.
            # Require the translated protein to cover ≥ 90 % of the
            # insert's codons (allows for a single mid-CDS stop in
            # error-tolerant cases but catches off-by-1 / off-by-2).
            expected_codons = len(insert) // 3
            if expected_codons and len(protein) < int(expected_codons * 0.9):
                return {
                    "error": (
                        f"CDS reading-frame validation failed: translated "
                        f"protein is {len(protein)} aa but the {len(insert)} "
                        f"bp insert should encode ~{expected_codons} aa. "
                        f"The selection is likely off-frame "
                        f"(check `codon_start` qualifier, partial CDS, or "
                        f"adjust selection boundaries to align with codon 1)."
                    ),
                }
            if protein:
                # 2026-05-27 (audit-5 H2): the insert is the user's
                # raw CDS region — NOT a `_codon_optimize` output
                # with an appended stop. Pass `has_appended_stop=False`
                # so the boundary check doesn't silently skip the
                # last 1-2 codons (leaving forbidden sites overlapping
                # the C-terminus unfixed).
                fixed_insert, mutations = _codon_fix_sites(
                    insert, protein, codon_raw,
                    sites=forbidden_sites,
                    has_appended_stop=False,
                )
                remaining = _gb_find_forbidden_hits(
                    fixed_insert, sites=forbidden_sites,
                )
                if remaining:
                    remain_str = ", ".join(
                        f"{name} {site} at +{pos + 1}"
                        for name, site, pos in remaining
                    )
                    return {
                        "error": f"Internal Type IIS site(s) remain after "
                                 f"silent-mutation attempt ({remain_str}). "
                                 f"The sites overlap codons with no "
                                 f"synonymous alternative in this codon "
                                 f"table — pick a different region or "
                                 f"redesign.",
                        "mutations": mutations,
                    }
                insert = fixed_insert
            else:
                return {
                    "error": f"Internal Type IIS site(s) found ({hit_str}) "
                             f"but the insert could not be translated for "
                             f"silent mutation — pick a different region.",
                    "mutations": [],
                }
        else:
            reasons: list[str] = []
            if part_type not in coding_types:
                reasons.append(f"{part_type} is non-coding")
            else:
                if not codon_raw:
                    reasons.append("no codon table selected")
                if len(insert) % 3 != 0:
                    reasons.append(f"insert length {len(insert)} bp is "
                                   f"not a multiple of 3")
            extra = f" ({'; '.join(reasons)})" if reasons else ""
            return {
                "error": f"Internal Type IIS site(s) found: {hit_str}. "
                         f"Silent-mutation repair unavailable{extra}. "
                         f"Pick a different region or redesign.",
                "mutations": [],
            }

    # Junction-inclusive self-cut check: the bare-insert scan above cannot see a
    # Type IIS site that FORMS across a fusion boundary — an insert ending
    # ...GGTCT plus a CGCT 3' overhang spells GGTCTC (BsaI); an AATG overhang
    # plus a GTCTC insert start spells GGTCTC — which would silently self-cut
    # during the domestication / L1 digest. The insert body is internally clean
    # here (started clean, or was repaired above), so rebuild the exact cloned
    # region the real amplicon produces (same `_simulate_primed_amplicon` +
    # `_tail` trim as the synthesis path) and scan the whole thing; any hit is a
    # boundary-straddling site. Refuse rather than hand back a self-cutting part.
    _ent = (ent5, ent3) if (ent5 and ent3) else None
    try:
        _fused = _simulate_primed_amplicon(
            insert, oh5, oh3, grammar=g, part_type=part_type,
            entry_overhangs=_ent,
        )
        _tail_len = len(enzyme_pad) + len(enzyme_site) + len(enzyme_spacer)
        _region = (_fused[_tail_len:len(_fused) - _tail_len]
                   if len(_fused) > 2 * _tail_len else _fused)
        _junction_hits = _gb_find_forbidden_hits(_region, sites=forbidden_sites)
    except Exception:
        _log.exception("design_gb_primers: junction self-cut scan failed")
        _junction_hits = []
    if _junction_hits:
        _jstr = ", ".join(f"{n} {s} at +{p + 1}"
                          for n, s, p in _junction_hits)
        return {
            "error": f"A Type IIS site forms across a fusion junction in the "
                     f"cloned part ({_jstr}) — it would self-cut during "
                     f"domestication / L1 even though the insert body is clean. "
                     f"Shift the selected region a few bp (so the overhang↔insert "
                     f"junction no longer spells the site) or pick a different "
                     f"boundary.",
            "mutations": mutations,
        }

    # CDS ATG-fusion rule (regression guard 2026-05-21):
    # When the 5' overhang carries the CDS start codon (e.g.
    # AATG = 'A' spacer + 'ATG' start codon in GB L0), the
    # forward primer must NOT re-include the CDS's own first
    # 3 bp or the assembled L1 reads `...AATG ATG codon2...` —
    # duplicated start codon that frameshifts the rest of the
    # ORF. `_atg_offset_for_part` is the canonical helper that
    # encodes which (overhang, part_type) pairs trigger this
    # skip; it returns 3 for GB AATG+coding and 0 for MoClo
    # Plant AGGT (no embedded ATG) or any other custom grammar
    # whose CDS overhang doesn't carry the start codon. Extend
    # `_atg_offset_for_part` to cover new ATG-carrying
    # overhangs introduced by future grammars rather than
    # hard-coding the rule here.
    # NOTE: NO symmetric `oh3` skip. The GCTT (GB) / GCTT
    # (MoClo Plant C-tag) 3' overhang does NOT embed a stop
    # codon — the stop codon lives in the user's CDS body OR
    # in the downstream LINK's body. Stripping the last 3 bp
    # of the insert would silently drop the user's real stop.
    # Only skip when there IS a redundant start codon to collapse — the exact
    # condition `_fuse_overhang_body` uses, and therefore the one
    # `_simulate_primed_amplicon` (and the junction self-cut scan above, and
    # the amplicon length below) already assume. Skipping unconditionally
    # made the forward primer bind at `insert[3:]` even for a region that does
    # NOT open on ATG, so the amplicon on the bench read `AATG + insert[3:]` —
    # three of the user's own bases silently replaced by the overhang's start
    # codon — while every simulation read `AATG + insert`. The scan therefore
    # checked a junction that does not exist and missed the one that does:
    # a region starting `AGACG…` behind an `AATG` spells `GAGACG` (Esp3I on
    # the bottom strand), and the digest released the wrong fragment. [INV-183]
    _opens_on_atg = insert[:3].upper() == "ATG"
    fwd_skip = _atg_offset_for_part(oh5, part_type) if _opens_on_atg else 0
    if not _opens_on_atg and _atg_offset_for_part(oh5, part_type):
        # The grammar's overhang carries the start codon, so the part will
        # read `ATG + <selection>` — one extra Met, not a replaced codon.
        # Say so rather than let it show up as an off-by-one protein later.
        design_warnings.append(
            f"The {oh5} overhang supplies the start codon, but the selected "
            f"region opens on {insert[:3].upper()!r}, not ATG — the part will "
            f"encode ATG followed by your whole selection (one extra Met). "
            f"Select from the CDS's own ATG if that is not what you want.")
        _log.warning(
            "design_gb_primers: %s part selected from a non-ATG region (%r); "
            "overhang %s prepends a start codon",
            part_type, insert[:3].upper(), oh5)
    fwd_insert = insert[fwd_skip:] if fwd_skip else insert
    # Assemble the 5' tails FIRST so each binding region can be capped to keep
    # the TOTAL oligo within `_PRIMER_MAX_OLIGO_LEN` (binding grows to reach
    # `target_tm` but never past 50 − len(tail)) — a low-GC arm reaches
    # ~60 °C without blowing the oligo-synthesis budget.
    fwd_tail = enzyme_pad + enzyme_site + enzyme_spacer + ent5 + oh5
    rev_tail = enzyme_pad + enzyme_site + enzyme_spacer + _rc(ent3) + _rc(oh3)
    fwd_bind, fwd_tm = _pick_binding_region(
        fwd_insert, target_tm, max_len=_binding_max_len(len(fwd_tail)))
    rev_bind, rev_tm = _pick_binding_region(
        _rc(insert), target_tm, max_len=_binding_max_len(len(rev_tail)))
    rev_skip = 0   # kept as a binding so the pos calc below works

    fwd_full = fwd_tail + fwd_bind
    rev_full = rev_tail + rev_bind

    # Amplicon = pad + Esp3I + spacer + oh + insert + oh_rc + spacer_rc
    #          + Esp3I_rc + pad_rc
    amplicon_len = len(fwd_tail) + len(insert) + len(rev_tail)
    # `_simulate_primed_amplicon` fuses the duplicated start codon (the AATG
    # overhang's ATG + the insert's leading ATG collapse via
    # `_fuse_overhang_body`), so the real amplicon is `fwd_skip` bp shorter
    # whenever that fusion fires. Mirror its exact condition so the displayed
    # length matches the fragment actually built + saved.
    if fwd_skip:
        amplicon_len -= fwd_skip

    # Positions of the primer binding regions on the TEMPLATE (not the
    # full amplicon). The forward primer binds the top strand at the
    # start of the insert; the reverse primer binds the bottom strand at
    # the end of the insert (positions are reported in forward-strand
    # coordinates). Save-to-library needs these to add primer_bind
    # features to the map. For wrap regions, compute positions with
    # modular arithmetic so they land on the real plasmid coordinates.
    # AATG/GCTT skips shift the binding start/end by the skipped
    # codon so the primer_bind features land on the actual primed
    # bases (codon 2 .. last-but-one codon), not the duplicated
    # start/stop.
    if wraps:
        fwd_pos = ((start + fwd_skip) % total,
                   (start + fwd_skip + len(fwd_bind)) % total)
        rev_pos = ((end - rev_skip - len(rev_bind)) % total,
                   (end - rev_skip) % total)
    else:
        fwd_pos = (start + fwd_skip,
                   start + fwd_skip + len(fwd_bind))
        rev_pos = (end - rev_skip - len(rev_bind),
                   end - rev_skip)

    pair = {
        "fwd_full":     fwd_full,
        "rev_full":     rev_full,
        "fwd_binding":  fwd_bind,
        "rev_binding":  rev_bind,
        "fwd_tm":       round(fwd_tm, 1),
        "rev_tm":       round(rev_tm, 1),
        "fwd_pos":      fwd_pos,
        "rev_pos":      rev_pos,
        "amplicon_len": amplicon_len,
    }
    # Binding-region advisory: flag any silent mutation that lands inside
    # the forward or reverse primer binding window. When non-empty, the
    # user must order the mutated insert as a gBlock and use that — not
    # the original template — as the PCR template.
    binding_region_mutations = _gb_binding_region_advisory(
        mutations, len(insert), len(fwd_bind), len(rev_bind),
        fwd_skip=fwd_skip,
    )
    return {
        "part_type":    part_type,
        "position":     pos_label,
        "oh5":          oh5,
        "oh3":          oh3,
        # The fragment's ACTUAL Type IIS-released overhangs (the domestication
        # junction that ligates into the entry vector). Equal to oh5/oh3 for a
        # classic one-tier design; the EXTERNAL entry pair (e.g. CTCG/TGAG) when
        # nested into a two-tier Golden-Braid UPD vector. Callers validate
        # entry-vector compatibility against THESE, not the category overhangs.
        "entry_oh5":    entry_oh5,
        "entry_oh3":    entry_oh3,
        "insert_seq":   insert,
        "mutations":    mutations,
        "warnings":     design_warnings,
        "binding_region_mutations": binding_region_mutations,
        "pairs":        [pair],
        # Segment lengths for the results painter: GB primers
        # assemble as `pad + enzyme_site + spacer + overhang +
        # binding`. Exposed so `_show_result` can highlight the
        # RE recognition seq in blue and the overhang/spacer as
        # padding rather than leaving the whole tail gray.
        "enzyme_site":   enzyme_site,
        "enzyme_pad":    enzyme_pad,
        "enzyme_spacer": enzyme_spacer,
        # The binding-portion Tm this design aimed for. The achieved
        # fwd_tm / rev_tm are the closest reachable within the allowed
        # binding window (`_pick_binding_region`); `_show_result` flags any arm
        # whose achieved Tm lands off this target so the next-best choice
        # is visible to the user.
        "target_tm":     float(target_tm),
        # Legacy top-level mirror of pairs[0] for callers (cloning simulator,
        # PrimerDesignScreen) that don't iterate the list yet.
        **pair,
    }


def _released_insert_from_fragment(frag_seq: str, enzyme: str) -> dict:
    """Digest a LINEAR synthesised fragment and return the piece the enzyme
    releases — the one cut on BOTH ends, i.e. what actually enters a vector.

    Refuses loudly rather than guessing: a fragment that isn't a properly
    wrapped L0 fragment (no sites, one site, or extra internal sites) would
    otherwise yield a plausible-looking part that cannot assemble. Raises
    ValueError with a message naming the actual cause."""
    seq = "".join(c for c in (frag_seq or "").upper()
                  if c in "ACGTRYSWKMBDHVN")
    if not seq:
        raise ValueError("the fragment has no sequence")
    if not enzyme:
        raise ValueError("this grammar has no Type IIS enzyme configured")
    if enzyme not in _state._all_enzymes_hook():
        # Without this the digest simply finds no sites and the fragment gets
        # blamed — sending the user to rebuild a perfectly good fragment when
        # the fault is a custom grammar naming an enzyme nothing can cut with.
        raise ValueError(
            f"this grammar's enzyme {enzyme!r} isn't in the enzyme catalog — "
            f"fix the grammar (or add the enzyme under Settings → Enzymes); "
            f"the fragment is not the problem.")
    pieces = _digest_with_enzymes(seq, [enzyme], circular=False)
    cut_both = [p for p in pieces
                if p["left"].get("kind") != "linear"
                and p["right"].get("kind") != "linear"]
    if not cut_both:
        n_cuts = sum(1 for p in pieces
                     if p["right"].get("kind") != "linear")
        if n_cuts == 0:
            raise ValueError(
                f"no {enzyme} site found — this is a plain fragment, not a "
                f"wrapped L0 fragment. Build one with Synthesis → L0 Fragment.")
        raise ValueError(
            f"only one {enzyme} cut — an L0 fragment needs the enzyme on BOTH "
            f"ends so the insert can be released.")
    if len(cut_both) > 1:
        raise ValueError(
            f"{len(cut_both) + 1} {enzyme} cuts — the insert carries an extra "
            f"internal site, so the digest would fragment it. Scrub the site "
            f"(Optimize) and rebuild the fragment.")
    return cut_both[0]


def _clone_syn_fragment_into_entry_vector(
        frag_seq: str, vector_seq: str, *, grammar: dict,
        frag_features: "list[dict] | None" = None,
        vector_features: "list[dict] | None" = None,
) -> dict:
    """Simulate cloning a SYNTHESISED L0 fragment into its entry vector.

    The real bench steps, in order ([INV-127] — simulate, never hand-build the
    product): digest the fragment and the vector with the grammar's Type IIS
    enzyme, ligate the released insert into the surviving backbone, close the
    circle. The fragment's own layout is never reverse-engineered — the
    overhangs come from the digest, so the two-tier nesting
    (`_build_synthesis_l0_fragment`'s entry overhangs wrapping the category
    pair) needs no special handling and an AATG overlapping a body's start
    codon can't be miscounted.

    Deliberately does NOT report the part's fusion overhangs: reading them
    back off the finished plasmid is the very inference [INV-172] exists to
    forbid — a two-tier fragment answers with the ENTRY pair. The caller takes
    them from the grammar's position table instead.

    Returns ``{sequence, features, insert_len, enzyme, vector_len}``.
    Raises ValueError, message-first, on any step that can't happen."""
    enzyme = str(grammar.get("enzyme") or "")
    insert = _released_insert_from_fragment(frag_seq, enzyme)
    if frag_features:
        # Re-digest carrying the features so they ride onto the insert in
        # fragment-local coords instead of being dropped.
        seq = "".join(c for c in (frag_seq or "").upper()
                      if c in "ACGTRYSWKMBDHVN")
        for p in _digest_with_enzymes(seq, [enzyme], circular=False,
                                      features=list(frag_features)):
            if (p["left"].get("kind") != "linear"
                    and p["right"].get("kind") != "linear"):
                insert = p
                break
    vseq = "".join(c for c in (vector_seq or "").upper()
                   if c in "ACGTRYSWKMBDHVN")
    if not vseq:
        raise ValueError("the entry vector has no sequence")
    vpieces = _digest_with_enzymes(vseq, [enzyme], circular=True,
                                   features=list(vector_features or []))
    if len(vpieces) < 2:
        raise ValueError(
            f"the entry vector has no {enzyme} dropout to replace — it must "
            f"be cut twice to open a slot for the insert.")
    # The dropout is whichever piece presents the SAME overhang pair as the
    # insert; everything else chains into the backbone. Mirrors
    # `_clone_part_into_entry_vector`'s handling of vectors that picked up an
    # extra site: any number of survivors ligate end to end.
    want = (insert["left"].get("overhang_seq", ""),
            insert["right"].get("overhang_seq", ""))
    drop_idxs = [i for i, p in enumerate(vpieces)
                 if (p["left"].get("overhang_seq", ""),
                     p["right"].get("overhang_seq", "")) == want]
    if not drop_idxs:
        raise ValueError(
            f"the insert's {want[0]}/{want[1]} overhangs match nothing the "
            f"vector releases — wrong entry vector for this grammar, or the "
            f"fragment was built against a different one.")
    if len(drop_idxs) == len(vpieces):
        # Every piece looked like the dropout, which only happens on a
        # degenerate vector whose two cuts leave the SAME overhang on both
        # ends. Ligating nothing would close the insert on itself and report a
        # backbone-free "plasmid" as a success.
        raise ValueError(
            f"the entry vector leaves {want[0]}/{want[1]} at both cuts, so "
            f"nothing survives as a backbone — it can't take a directional "
            f"insert.")
    if len(drop_idxs) > 1:
        # More than one piece presents the insert's overhang pair, so which
        # one is the dropout is genuinely ambiguous. Refuse BY NAME rather
        # than taking the first (or, as before, dropping them all and
        # assembling a vector that is missing a chunk) — the same rule
        # `_pick_linear_ligatable_fragment` follows, and the reason
        # "never assume the smaller fragment is the payload" is a standing
        # invariant here.
        raise ValueError(
            f"the entry vector releases {len(drop_idxs)} pieces that all "
            f"present {want[0]}/{want[1]} (lengths "
            f"{', '.join(str(len(vpieces[i]['top_seq'])) for i in drop_idxs)} "
            f"bp), so which one is the dropout is ambiguous — re-cut the "
            f"vector with a grammar whose slot is unique, or remove the "
            f"extra {enzyme} site.")
    # **Circular order, starting AFTER the dropout** — not the order the
    # digest happened to list the survivors in. `vpieces` is in cut order
    # around the molecule, so a filtered list only ligates end-to-end when
    # the dropout happens to sit first; at other ROTATIONS of the very same
    # plasmid the survivors arrive out of order and `_ligate_fragments`
    # refuses, reported as "check that the fragment and vector share a
    # grammar" — a misdiagnosis of a vector that assembles fine. Measured on
    # a 4-site entry vector of the shape `[INV-232]`'s field report names:
    # 20 of 36 rotations refused (audit 2026-11-09). The hub's sibling
    # `_clone_part_build_backbone_chain` already walked the circle this way;
    # this copy did not, and the docstring above claimed the hub's behaviour.
    dropout_idx = drop_idxs[0]
    n_pieces = len(vpieces)
    chain = insert
    for step in range(1, n_pieces):
        p = vpieces[(dropout_idx + step) % n_pieces]
        merged = _ligate_fragments(chain, p)
        if merged is None:
            raise ValueError(
                "the vector backbone pieces don't ligate onto the insert — "
                "check that the fragment and vector share a grammar.")
        chain = merged
    closed = _close_circular(chain)
    if closed is None:
        raise ValueError(
            "the assembly won't close into a circle — the free ends don't "
            "match.")
    return {
        "sequence":   closed["top_seq"],
        "features":   closed["features"],
        "insert_len": len(insert["top_seq"]),
        "enzyme":     enzyme,
        "vector_len": len(vseq),
    }


def _grammar_position_for_type(grammar: dict, part_type: str) -> "dict | None":
    """Case-tolerant lookup of a grammar's position row for ``part_type``.

    Defers to the existing exact-match `_grammar_position_by_type` first, so
    there is ONE definition of what a position is; the fallback only relaxes
    case, which the agent API needs (a caller sending `"cds"` means `CDS`).
    Deliberately does NOT match on the position's `name` — names like
    `Pos 3-4` could alias another row's type."""
    hit = _grammar_position_by_type(grammar, part_type)
    if hit is not None:
        return hit
    want = str(part_type or "").strip().lower()
    if not want:
        return None
    for p in (grammar.get("positions") or []):
        if isinstance(p, dict) and str(p.get("type") or "").strip().lower() == want:
            return p
    return None


def _l0_part_from_syn_fragment(
        frag_seq: str, vector_seq: str, *, grammar: dict, part_type: str,
        name: str = "", frag_features: "list[dict] | None" = None,
        vector_features: "list[dict] | None" = None) -> dict:
    """Turn a synthesised L0 fragment into a Level-0 PART of ``grammar``.

    The caller chooses the part type; its fusion overhangs come from the
    grammar's own position table, never from inferring them off the sequence.
    Two guards make "wrong grammar / wrong part type" fail loudly instead of
    producing a part that looks right and cannot assemble:

      * the part type must BE a position in this grammar (so a MoClo type
        can't be filed under a Golden Braid grammar, and vice versa);
      * the overhangs that type declares must actually be present at the ends
        of the released insert — picking `CDS` for a fragment built as a
        promoter would otherwise store `AATG/GCTT` against a body that
        carries `GGAG/AATG`.

    The stored ``sequence`` is the body BETWEEN those overhangs, never the
    flanked region: the L0 storage contract holds `oh5`/`oh3` separately and
    the assembly chain re-adds them (`_assembly_fragment_strip_oh5`,
    `_clone_part_into_entry_vector`), so storing them inline duplicates 8 bp
    per part — a frameshift in a CDS. For a two-tier fragment the entry
    overhangs come off too; they belong to the vector junction, not the part.

    Returns a parts-bin-ready dict plus the cloned plasmid under
    ``cloned_seq`` / ``cloned_features``. Raises ValueError, message first."""
    pos = _grammar_position_for_type(grammar, part_type)
    if pos is None:
        known = ", ".join(
            str(p.get("type") or p.get("name") or "?")
            for p in (grammar.get("positions") or []) if isinstance(p, dict)
        ) or "none"
        raise ValueError(
            f"{grammar.get('name') or grammar.get('id') or 'this grammar'} has "
            f"no {part_type!r} position — it defines: {known}.")
    oh5 = str(pos.get("oh5") or "").upper()
    oh3 = str(pos.get("oh3") or "").upper()
    if len(oh5) != 4 or len(oh3) != 4:
        raise ValueError(
            f"the {part_type!r} position has no usable 4-nt overhang pair.")
    enzyme = str(grammar.get("enzyme") or "")
    insert = _released_insert_from_fragment(frag_seq, enzyme)
    # The region that lands in the vector is the insert's top strand plus the
    # overhang carried by the NEXT piece (see `_fragments_from_cuts`: top_seq
    # holds the left overhang, not the right).
    region = insert["top_seq"] + insert["right"].get("overhang_seq", "")
    # Locate the CATEGORY overhangs at the two EXACT offsets the layout
    # allows — flush (one-tier) or one 4-nt entry overhang in (two-tier). A
    # substring search over the same window would pass a body that merely
    # happens to begin with the other type's overhang, filing a part whose
    # declared ends aren't its real ones. The offsets double as the trim: what
    # sits outside the category pair is vector junction, not part.
    if region[:4] == oh5:
        off5 = 0
    elif region[4:8] == oh5:
        off5 = 4
    else:
        raise ValueError(
            f"this fragment doesn't start with the {oh5} overhang that "
            f"{part_type!r} requires — it was built as a different part type.")
    if region[-4:] == oh3:
        off3 = 0
    elif region[-8:-4] == oh3:
        off3 = 4
    else:
        raise ValueError(
            f"this fragment doesn't end with the {oh3} overhang that "
            f"{part_type!r} requires — it was built as a different part type.")
    body = region[off5 + 4:len(region) - off3 - 4]
    if not body:
        raise ValueError(
            f"there is nothing between the {oh5} and {oh3} overhangs — this "
            f"fragment carries no insert.")
    cloned = _clone_syn_fragment_into_entry_vector(
        frag_seq, vector_seq, grammar=grammar,
        frag_features=frag_features, vector_features=vector_features)
    return {
        "name":       (name or "").strip() or "part",
        "type":       str(pos.get("type") or part_type),
        "position":   str(pos.get("name") or pos.get("type") or part_type),
        "oh5":        oh5,
        "oh3":        oh3,
        "sequence":   body,
        "nested":     bool(off5 or off3),
        "grammar":    str(grammar.get("id") or ""),
        "level":      0,
        "enzyme":     enzyme,
        "cloned_seq": cloned["sequence"],
        "cloned_features": cloned["features"],
        "insert_len": cloned["insert_len"],
    }


def _build_synthesis_l0_fragment(
    sequence: str, oh5: str, oh3: str, *,
    grammar: "dict | None" = None,
    part_type: str = "",
    entry_overhangs: "tuple[str, str] | None" = None,
) -> dict:
    """Wrap ``sequence`` in the grammar's Type IIS ends + fusion overhangs so the
    directly-SYNTHESISED fragment (order it as a gBlock — no PCR) becomes a
    proper Level-0 part once cloned into a UPD/pUPD entry vector.

    Shared by the Synthesis-tab "L0 Fragment" button and the ``design-
    synthesis-fragment`` agent endpoint, so a human and an agent/Babs produce
    the SAME fragment. Two-tier aware: pass the vector's EXTERNAL acceptor
    overhangs (resolve with :func:`_entry_vector_acceptor_overhangs`) as
    ``entry_overhangs`` and the category pair (``oh5``/``oh3``) nests inside
    them; ``None`` — or a pair equal to the category — yields the classic
    one-tier fragment.

    Returns ``{fragment, length, oh5, oh3, entry_oh5, entry_oh3, part_type,
    enzyme, nested, internal_sites}`` where ``entry_oh5``/``entry_oh3`` are the
    fragment's ACTUAL Type IIS-cut overhangs (what enters the vector) and
    ``internal_sites`` lists any grammar-forbidden recognition site FOUND in the
    insert (each ``{enzyme, site, pos}``, 0-based) — those must be scrubbed (e.g.
    via codon Optimize) before ordering or the fragment self-cuts."""
    g = grammar if isinstance(grammar, dict) else _BUILTIN_GRAMMARS["gb_l0"]
    seq = "".join(c for c in (sequence or "").upper() if c in "ACGTRYSWKMBDHVN")
    cat5 = (oh5 or "").upper()
    cat3 = (oh3 or "").upper()
    ext: "tuple[str, str] | None" = None
    if isinstance(entry_overhangs, (tuple, list)) and len(entry_overhangs) == 2:
        e5 = str(entry_overhangs[0] or "").upper()
        e3 = str(entry_overhangs[1] or "").upper()
        if len(e5) == 4 and len(e3) == 4 and (e5, e3) != (cat5, cat3):
            ext = (e5, e3)
    fragment = _simulate_primed_amplicon(
        seq, cat5, cat3, grammar=g, part_type=part_type, entry_overhangs=ext)
    # Same rule as the domesticator: scrub what the grammar CUTS with, never
    # only what it happens to declare ([INV-248]). The old `or {}` fallback
    # was the worst of the three — a grammar that declared nothing scanned
    # for NOTHING here, so an internal site of the assembly enzyme itself was
    # reported as a clean fragment.
    forbidden, _ = _grammar_scrub_sites(g)
    # Scan the CLONED region (everything between the two intended Type IIS
    # tails), NOT the raw insert — a forbidden site can straddle a fusion
    # junction (e.g. the AATG overhang + a GTCTC insert start = a BsaI GGTCTC)
    # and would silently self-cut during domestication / L1. `_tail` is the
    # pad+site+spacer machinery on each end; positions are reported
    # FRAGMENT-relative so the warning locates the site in the built fragment.
    _tail = (len(g.get("pad", _GB_PAD)) + len(g.get("site", _GB_L0_ENZYME_SITE))
             + len(g.get("spacer", _GB_SPACER)))
    _region = (fragment[_tail:len(fragment) - _tail]
               if len(fragment) > 2 * _tail else fragment)
    hits = ([(n, s, p + _tail)
             for (n, s, p) in _gb_find_forbidden_hits(_region, sites=forbidden)]
            if forbidden else [])
    return {
        "fragment":       fragment,
        "length":         len(fragment),
        "oh5":            cat5,
        "oh3":            cat3,
        "entry_oh5":      ext[0] if ext else cat5,
        "entry_oh3":      ext[1] if ext else cat3,
        "part_type":      part_type,
        "enzyme":         g.get("enzyme") or "",
        "nested":         ext is not None,
        "internal_sites": [{"enzyme": n, "site": s, "pos": p}
                           for (n, s, p) in hits],
    }


# Standard column oligo synthesis tops out ~60-100 nt; a mutagenic SOE window
# spanning several clustered edits can exceed that. We WARN (never truncate —
# dropping cured bases would be catastrophic) so the user orders an ultramer or
# splits the edits.
_SOE_PRIMER_WARN_LEN = 100


def _design_operon_soe_primers(
    operon_seq: str,
    feats: "list[dict] | None",
    grammar: dict,
    *,
    manual_edits: "list[dict] | None" = None,
    extra_enzymes: "list[str] | None" = None,
    codon_raw: "dict | None" = None,
    target_tm: float = 60.0,
    overlap_arm: int = 18,
) -> dict:
    """Design an SOE-PCR primer set that LIFTS a native operon off its template,
    cures every grammar-forbidden Type IIS site, and adds the grammar's TU
    cassette to the ends — ready to clone into the grammar's entry vector.

    ``extra_enzymes`` (names, e.g. ``["EcoRI", "KpnI"]``) are cured ALONGSIDE the
    grammar's Type IIS set — resolved against the merged enzyme catalog and
    treated identically (synonymous inside CDS, flagged outside), so the lifted
    operon can be scrubbed of downstream cloning sites too, not just the
    assembly enzymes.

    The user amplifies NATIVE DNA (no synthesis), so every cure must be carried
    by a primer. Curing = synonymous substitutions inside CDS features
    (`_scrub_design`, multi-CDS, reverse-strand- and stop-safe) PLUS any
    ``manual_edits`` ({pos, to}) the user marked for non-coding sites. Edits are
    clustered (`_SCRUB_PRIMER_FOOTPRINT`); each cluster becomes an SOE junction
    with a complementary mutagenic primer pair carrying the cured bases, and the
    two outermost primers carry ``pad + site + spacer + TU-overhang + binding``.

    Returns one of:
      * ``{ok: True, cured_seq, edits, primers:[{name, seq, kind, tm, ...}],
            n_clusters, tu_overhangs, amplicon_len, warnings}``
      * ``{needs_manual: True, sites_skipped:[{enzyme, site, pos, in_cds}],
            cured_seq, edits, warnings}`` — forbidden sites remain (non-coding,
            or a CDS site with no synonymous cure); caller collects
            ``manual_edits`` for the ``in_cds=False`` ones and re-runs.
      * ``{error: str}``

    CATASTROPHIC-CLASS GATE: a cure is only real if a primer carries it. Before
    returning ``ok`` every edit position is checked to fall inside a
    primer-covered window (a flank binding region or a mutagenic window);
    otherwise PCR off the native template would silently leave that site intact,
    so the design is REFUSED ([[project_primer_design_catastrophic]])."""
    operon_seq = (operon_seq or "").upper()
    n = len(operon_seq)
    if n < 40:
        return {"error": f"Operon is too short ({n} bp) for SOE domestication."}
    # The grammar's own enzymes are force-added when its declared map omits
    # them ([INV-248]) — on a CATASTROPHIC-class path an unscrubbed assembly
    # site is a cured operon that still self-cuts in the one-pot reaction.
    forbidden, _grammar_scrub_warnings = _grammar_scrub_sites(grammar)
    if extra_enzymes:
        # Merge user-requested cloning enzymes (EcoRI / KpnI / …) into the
        # forbidden set, resolved against the merged built-in + custom catalog.
        forbidden.update(_scrub_resolve_sites(extra_enzymes))
    enzymes = list(forbidden.keys())

    # 1. Auto-cure synonymous CDS sites via the Scrub engine (strand/stop-safe,
    #    multi-CDS; it skips non-coding sites — those need manual override).
    scrub = _scrub_design(operon_seq, feats, enzymes=enzymes,
                          circular=False, codon_raw=codon_raw)
    if not scrub.get("ok", True):
        return {"error": "; ".join(scrub.get("warnings") or ["cure failed"])}
    # Auto-apply ONLY synonymous cures whose changed base sits INSIDE a CDS
    # feature — the rule is "mutate inside CDS, flag outside" (the Scrub engine
    # will freely substitute a non-coding base, but a stray change could break
    # an RBS / regulator, so we leave those for manual override). A site that
    # needs a non-coding edit is therefore left intact → flagged below.
    cds_spans = [(int(f["start"]), int(f["end"]))
                 for f in (feats or [])
                 if str(f.get("type", "")).upper() == "CDS"
                 and f.get("start") is not None and f.get("end") is not None]

    def _in_cds(p: int) -> bool:
        return any(s <= p < e for s, e in cds_spans)

    working = list(operon_seq)
    edits: "list[dict]" = []
    for e in scrub.get("edits", []):
        p = int(e["pos"])
        if not _in_cds(p):
            continue
        working[p] = str(e["to"]).upper()
        edits.append({"pos": p, "to": str(e["to"]).upper(),
                      "frm": operon_seq[p], "region": "CDS"})

    # 2. Apply user manual edits (single-base substitutions the user marked for
    #    non-coding sites — explicitly authorized, so they bypass the CDS rule).
    for m in (manual_edits or []):
        try:
            p, b = int(m["pos"]), str(m["to"]).upper()
        except (KeyError, TypeError, ValueError):
            continue
        if 0 <= p < n and b in "ACGT":
            working[p] = b
            edits.append({"pos": p, "to": b, "frm": operon_seq[p],
                          "region": "manual"})
    cured = "".join(working)
    if len(cured) != n:
        return {"error": "internal: cure changed the sequence length"}

    # 3. Any forbidden site still present? → caller must supply manual edits.
    remaining = _gb_find_forbidden_hits(cured, sites=forbidden)
    if remaining:
        flagged = [{"enzyme": nm, "site": st, "pos": ps,
                    "in_cds": _in_cds(ps)}
                   for nm, st, ps in remaining]
        return {"needs_manual": True, "sites_skipped": flagged,
                "cured_seq": cured, "edits": edits,
                "warnings": scrub.get("warnings", [])}

    # 4. Cluster edits (linear — no origin merge) into SOE junctions.
    positions = sorted(e["pos"] for e in edits)
    clusters: "list[list[int]]" = []
    if positions:
        clusters = [[positions[0]]]
        for p in positions[1:]:
            if p - clusters[-1][-1] <= _SCRUB_PRIMER_FOOTPRINT:
                clusters[-1].append(p)
            else:
                clusters.append([p])

    # 5. Flanking primers carry the grammar cassette. An operon clones as a
    #    CDS-EQUIVALENT L0 part, so use the OPERON position's overhangs (AATG
    #    carrying the first gene's start codon → GCTT before a terminator),
    #    falling back to CDS, then the TU boundary.
    pad = grammar.get("pad", _GB_PAD)
    site = grammar.get("site", _GB_L0_ENZYME_SITE)
    spacer = grammar.get("spacer", _GB_SPACER)
    oh = _grammar_position_overhangs(grammar, ("OPERON", "CDS"))
    op_oh5, op_oh3 = oh if oh else _grammar_tu_overhangs(grammar)
    if not op_oh5 or not op_oh3:                       # custom grammar w/o any
        op_oh5, op_oh3 = "AATG", "GCTT"
    fwd_tail = pad + site + spacer + op_oh5
    rev_tail = pad + site + spacer + _rc(op_oh3)
    # ATG-fusion: when the 5' overhang carries the start codon (AATG) AND the
    # operon really begins with the first gene's ATG, the forward primer binds
    # at codon 2 so the assembled L1 reads ...AATG + codon2... (no duplicated
    # ATG) — exactly the CDS convention (`_atg_offset_for_part`).
    fwd_skip = (_atg_offset_for_part(op_oh5, "OPERON")
                if cured[:3] == "ATG" else 0)
    fwd_bind, fwd_tm = _pick_binding_region(
        cured[fwd_skip:], target_tm, max_len=_binding_max_len(len(fwd_tail)))
    rev_bind, rev_tm = _pick_binding_region(
        _rc(cured), target_tm, max_len=_binding_max_len(len(rev_tail)))
    primers: "list[dict]" = []
    fwd_name, rev_name = _dom_primer_pair_names("operon", 1)
    primers.append({"name": fwd_name, "seq": fwd_tail + fwd_bind,
                    "kind": "flank-fwd", "tm": round(fwd_tm, 1),
                    "covers": [fwd_skip, fwd_skip + len(fwd_bind)]})
    primers.append({"name": rev_name, "seq": rev_tail + rev_bind,
                    "kind": "flank-rev", "tm": round(rev_tm, 1),
                    "covers": [n - len(rev_bind), n]})
    # Primer-covered windows: the two flank binding regions sit at the ends
    # (the forward one starts past the skipped start codon).
    cover: "list[tuple[int, int]]" = [(fwd_skip, fwd_skip + len(fwd_bind)),
                                      (n - len(rev_bind), n)]

    # 6. Internal mutagenic pairs — one per cluster, carrying the cured bases.
    #    Window = cluster span ± overlap_arm (clamped); the fwd primer IS the
    #    cured window, the rev its reverse-complement → a fully-complementary
    #    SOE overlap that anneals during the assembly PCR.
    warnings = list(_grammar_scrub_warnings) + list(scrub.get("warnings") or [])
    for j, cl in enumerate(clusters, start=2):
        ws = max(0, cl[0] - overlap_arm)
        we = min(n, cl[-1] + 1 + overlap_arm)
        if we - ws < 2 * overlap_arm:                 # near an end → widen in
            if ws == 0:
                we = min(n, 2 * overlap_arm)
            else:
                ws = max(0, n - 2 * overlap_arm if we == n else we - 2 * overlap_arm)
        win = cured[ws:we]
        if len(win) > _SOE_PRIMER_WARN_LEN:
            warnings.append(
                f"cluster {j - 1}: SOE mutagenic primer is {len(win)} nt "
                f"(> {_SOE_PRIMER_WARN_LEN}) — near/over the standard oligo-"
                f"synthesis limit; order as an ultramer or split the edits.")
        fj, rj = _dom_primer_pair_names("operon", j)
        primers.append({"name": fj, "seq": win, "kind": "soe-fwd",
                        "tm": round(_primer_tm(win) or 0.0, 1),
                        "covers": [ws, we]})
        primers.append({"name": rj, "seq": _rc(win), "kind": "soe-rev",
                        "tm": round(_primer_tm(_rc(win)) or 0.0, 1),
                        "covers": [ws, we]})
        cover.append((ws, we))

    # 7. CATASTROPHIC-CLASS GATE — every cure must ride a primer.
    for e in edits:
        if not any(s <= e["pos"] < q for s, q in cover):
            return {"error": (
                f"cure at +{e['pos'] + 1} ({e.get('frm')}→{e['to']}) "
                "falls outside every primer — the SOE set would not introduce "
                "it. Aborting (catastrophic-class primer safety).")}
    if _gb_find_forbidden_hits(cured, sites=forbidden):
        return {"error": "internal: forbidden site survived the cure"}

    return {"ok": True, "cured_seq": cured, "edits": edits, "primers": primers,
            "n_clusters": len(clusters), "overhangs": [op_oh5, op_oh3],
            "fwd_skip": fwd_skip,
            "amplicon_len": len(fwd_tail) + (n - fwd_skip) + len(rev_tail),
            "warnings": warnings}


def _grammar_tu_overhangs(grammar: dict) -> tuple[str, str]:
    """Return ``(tu_start, tu_end)`` — the boundary overhangs of a
    full TU under this grammar. ``tu_start`` is the first position's
    `oh5` (Promoter side); ``tu_end`` is the last position's `oh3`
    (Terminator side)."""
    positions = grammar.get("positions") or []
    if not positions:
        return ("", "")
    return (
        str(positions[0].get("oh5") or ""),
        str(positions[-1].get("oh3") or ""),
    )


def _grammar_position_overhangs(grammar: dict,
                                type_names: "tuple[str, ...]"
                                ) -> "tuple[str, str] | None":
    """Return ``(oh5, oh3)`` of the FIRST of ``type_names`` present in this
    grammar's position list (matched by part-type name), or ``None`` if none
    are defined. Lets the Native Operon designer prefer the ``OPERON`` position
    (CDS overhangs), fall back to ``CDS``, then to the TU boundary."""
    by_type = {str(p.get("type") or ""): p
               for p in (grammar.get("positions") or [])}
    for nm in type_names:
        p = by_type.get(nm)
        if p and p.get("oh5") and p.get("oh3"):
            return str(p["oh5"]), str(p["oh3"])
    return None


# ── PCR backend caps (Phase D) — shared by the hub PCR simulator (_simulate_pcr,
# which stays hub-side via its _state hook) + the agent PCR endpoint's input
# validation; relocated here so both resolve them (the early cloning re-export
# covers the hub default-arg uses).
_PCR_MIN_PRIMER_LEN     = 10       # primers shorter than this can't anneal


_PCR_MAX_PRIMER_LEN     = 80       # absurdly long primer = user error


_PCR_DEFAULT_MAX_AMPLICON = 20_000   # bp — function / agent default ceiling


# UI default for the Simulator's "Max amplicon" box: 500 bp is a common
# amplicon size, a friendlier starting point than the 20 kb long-PCR
# ceiling. UI-only — the function / agent default above is unchanged.
_PCR_UI_DEFAULT_MAX_AMPLICON = 500


_PCR_AMPLICON_HARD_CAP  = 100_000  # bp — safety cap regardless of UI input


_PCR_MAX_AMPLICONS      = 50       # cap on result count (a mispriming primer


                                   # on a repetitive template can yield 1000s)
_PCR_MAX_TEMPLATE_BP    = 5_000_000  # 5 Mb — above this we skip the run rather


                                     # than freeze the UI on chromosome-scale
                                     # inputs (genome chunks via FASTA import
                                     # routinely break this threshold).
# Pathological case: a 10-bp ACGT-only primer on a 5 Mb template can yield
# ≈ 4,768 expected hits at random; an A-rich primer on an A-rich tract can
# yield orders of magnitude more. The fwd × rev double-loop is O(N²); cap
# either side at this many positions and refuse — surfacing a clearer error
# than a multi-second UI freeze on a pure-A primer.
_PCR_MAX_PRIMER_HITS    = 5_000


# `_insilico_pcr_amplicons` ranks EVERY qualifying site pair before it caps —
# capping first kept the first `max_amplicons` pairs in SCAN order, so on a
# repeat-rich template the best product could be dropped for 50 worse ones (the
# trap `_primer_binding_sites` fell into, fixed there 2026-09-22). This bounds
# the pairs it will look at for one pathological primer pair; the site lists
# feeding it are capped upstream, so a real primer never comes near it.
_PCR_AMPLICON_RANK_BUDGET = 20_000


def _insilico_pcr_amplicons(
    sites_a: "list[dict]", sites_b: "list[dict]", total: int, *,
    circular: bool = True,
    max_amplicon: int = _PCR_DEFAULT_MAX_AMPLICON,
    min_amplicon: int = 1,
    max_amplicons: int = _PCR_MAX_AMPLICONS,
) -> "list[dict]":
    """Pair forward + reverse binding sites (POOLED across both primers) into
    amplicons — the in-silico PCR behind the Primer Check tab and
    `check-primer-pair`. Geometry mirrors `_simulate_pcr`: a product runs from
    a forward site's `foot_start` to a reverse site's `foot_start + length`,
    the reverse site downstream (clockwise on a circle). `sites_a` / `sites_b`
    are the `_primer_binding_sites` lists for primer 1 / primer 2;
    `fwd_primer` / `rev_primer` in each result record which primer (0 or 1)
    plays each role, so hetero (P1×P2) and homo (P1×P1) products are both
    surfaced honestly.

    Returns the best `max_amplicons` amplicons — ranked over every pair (up to
    `_PCR_AMPLICON_RANK_BUDGET`), THEN capped — sorted by certainty (the lower
    of the two site identities) desc, then length asc::

        {"start": int,        # amplicon 5' on the top strand, canonical [0,total)
         "length": int, "wraps": bool,
         "fwd_ident": float, "rev_ident": float, "certainty": float,
         "fwd_primer": 0|1, "rev_primer": 0|1,
         "rev_3p": int}       # reverse primer 3' end (canonical)

    `length` spans the two FOOTPRINTS: a primer's non-annealing 5' tail is in
    it only when that primer's sites were scored over the whole oligo.
    """
    if total <= 0:
        return []
    fwd = [(s, idx) for idx, lst in ((0, sites_a), (1, sites_b))
           for s in (lst or []) if s["strand"] == 1]
    rev = [(s, idx) for idx, lst in ((0, sites_a), (1, sites_b))
           for s in (lst or []) if s["strand"] == -1]
    max_amp = max(1, min(int(max_amplicon), _PCR_AMPLICON_HARD_CAP))
    cand: "list[tuple]" = []
    seen: "set[tuple[int, int, int]]" = set()
    for fs, fidx in fwd:
        f_left = fs["foot_start"]
        for rs, ridx in rev:
            r_left = rs["foot_start"]            # reverse primer 3' end
            r_len = rs["length"]
            if circular:
                length = ((r_left - f_left) % total) + r_len
            else:
                if r_left < f_left or r_left + r_len > total:
                    continue
                length = (r_left + r_len) - f_left
            # Match `_simulate_pcr`: exclude products shorter than the combined
            # primer lengths because those sites form an overlap geometry.
            lo = max(int(min_amplicon), fs["length"] + r_len)
            if length < lo or length > max_amp:
                continue
            start = f_left % total
            key = (start, (f_left + length) % total, length)
            if key in seen:
                continue
            seen.add(key)
            cand.append((-min(fs["ident_pct"], rs["ident_pct"]), length,
                         start, fs, rs, fidx, ridx, f_left))
            if len(cand) >= _PCR_AMPLICON_RANK_BUDGET:
                break
        if len(cand) >= _PCR_AMPLICON_RANK_BUDGET:
            break
    # (−certainty, length, start) is unique per amplicon (start + length fix
    # the end), so the order is total — no tie is left to scan order.
    top = _heapq.nsmallest(max(0, int(max_amplicons)), cand,
                           key=lambda c: (c[0], c[1], c[2]))
    return [{
        "start": start,
        "length": length,
        "wraps": bool(circular and (f_left + length) > total),
        "fwd_ident": fs["ident_pct"],
        "rev_ident": rs["ident_pct"],
        "certainty": -neg_cert,
        "fwd_primer": fidx,
        "rev_primer": ridx,
        "rev_3p": rs["foot_start"],
    } for neg_cert, length, start, fs, rs, fidx, ridx, f_left in top]
