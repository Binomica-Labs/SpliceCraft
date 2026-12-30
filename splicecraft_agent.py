"""splicecraft_agent — the data-only agent-API HTTP endpoint handlers (Phase D, layer L7).

The pure / data-only `_h_*` endpoint handlers (read queries + data mutations that
go through the sibling accessors, NOT the running app's widgets) extracted from
the hub, plus the agent-API helper layer they share: the `_agent_endpoint`
registration decorator, the response dict-builders (`_agent_*_dict` /
`_custom_enzyme_meta` / `_parts_bin_entry_summary` / `_history_node_to_dict`),
payload coercers / validators (`_coerce_int` / `_sanitize_bases` /
`_settings_validator_*` / `_agent_validate_custom_enzyme_payload`), the agent
path-safety checks, and the write-guard (`_agent_dirty_guard` / `_agent_save_or_500`).

The handlers register into `_state._AGENT_HANDLERS` (the shared registry) via the
decorator at import; the hub's HTTP server dispatches from that same dict. The
APP-COUPLED handlers (those that `query_one(PlasmidMap/SequencePanel/LibraryPanel)`
or touch `app._current_record` / `app.call_from_thread`) STAY hub-side and register
into the SAME dict through the re-exported decorator.

Reaches hub-pinned bits via _state: `_AGENT_HANDLERS` (registry), `_LIVE_APP_REF`
(live-app singleton, for save-failure notify), `_resolve_data_attr_hook`,
`_all_enzymes_hook`, `_cache_lock`, plus 12 deferred-handler hooks for the deep
engines that stay hub-side (in-process BLAST/HMM via pyhmmer, the alignment-
rotation picker, the PCR sim, settings-flush, the master-delete + assembly-
fragment cache busts, the experiment blob delete, the entry-vector binder). The
"deferred chase" relocated the movable blockers — active-name getters/finders →
dataaccess, the restore-from-backup engine → backup, the PCR caps → cloning — so
ALL data-only endpoints live here; only the app-coupled handlers stay hub.
`_sanitize_path` / `_ENZYME_CUT_RANGE` were relocated to L0 (util / biology) as
prerequisites. Top layer among the siblings (imports the whole domain stack ≤L3);
nothing imports it but the hub.

**The split, as of 1.3.32: 230 here, 94 hub-side, 324 registered in total.**
Those three numbers were stale for several releases (the docstring said 109 / 26
and CLAUDE.md said 202 / 82) and this is the first thing an agent reads about
this file, so they are now pinned by
`tests/test_agent_api.py::TestEndpointSplitIsDocumented` — adding an endpoint
updates one line here and the test says so. Re-derive them with::

    len(sc._AGENT_HANDLERS)                      # total
    [n for n, (fn, _w) in sc._AGENT_HANDLERS.items()
     if fn.__module__ == "splicecraft_agent"]    # data-only
"""
from __future__ import annotations

import inspect
import re
from datetime import date as _date, datetime as _datetime
from pathlib import Path

import splicecraft_state as _state
import splicecraft_opentrons as _ot2
from splicecraft_dataaccess import (_load_custom_labware, _load_protocol_collections,
                                    _save_custom_labware, _save_protocol_collections,
                                    _find_labware_collection, _find_model_collection,
                                    _find_protocol_collection,
                                    _extract_feature_entries_from_record,
                                    _get_active_labware_collection_name,
                                    _set_active_labware_collection_name,
                                    _get_active_protocol_collection_name,
                                    _set_active_protocol_collection_name)
from splicecraft_backup import (_list_pre_update_snapshots)
from splicecraft_biology import (_ENZYME_CUT_RANGE, _RNA_FOLD_MAX_LEN, _assemble_operon, _feat_len, _iupac_pattern, _rbs_design, _rbs_strength, _rc, _rna_cofold, _rna_eval_structure, _rna_fold, _seq_len, _span_full_lap_len, _span_in_span)
from splicecraft_cloning import (_cloned_plasmid_regenerated_sites, _GIBSON_ASSEMBLY_MIN_FLOOR, _GIBSON_MAX_OVERLAP_BP, _GIBSON_MIN_OVERLAP_BP, _acceptor_vector_features, _excise_fragment_pair, _excise_pcr_insert, _scrub_gb_design, _simulate_gibson_assembly, _simulate_golden_gate, _simulate_traditional_cloning_multi, _enzyme_is_type_iis)
from splicecraft_codon import (_CODON_RAMP_CODONS, _CODON_TSV_MAX_CHARS,
    _parse_codon_tsv, _codon_table_missing_aas,
    _codon_validate_external_sites, _CODON_RARE_W, _codon_relative_adaptiveness, _CODON_GC3_HIGH, _CODON_GC3_LOW, _CODON_GC3_MIN_CODONS, _CODON_GC_WINDOW_DEFAULT, _CODON_GENETIC_CODE, _CODON_MODES, _CODON_REPEAT_RUN_DEFAULT, _CODON_SCRUB_MAX_CODONS, _codon_ambiguous_stops, _codon_cai, _codon_diversify, _codon_table_for, _codon_fetch_kazusa, _codon_fix_gc_window, _codon_fix_sites, _codon_fix_splice_sites, _CODON_SPLICE_MAX_REPORT, _codon_gc, _codon_gc3, _codon_gc_window_range, _codon_hazard_motifs, _codon_kmer_set, _codon_optimize, _codon_shared_runs, _codon_tables_add, _file_build_codon_table, _genome_build_codon_table)
from splicecraft_splice import (_SPLICE_PAIR_FLOOR, _splice_model_summary,
                               _splice_pair_risk, _splice_scan,
                               _splice_scan_basis, _splice_threshold)
from splicecraft_dataaccess import (_BUILTIN_GRAMMARS, _all_grammars, _flush_dirty_mirror_before_switch, _clear_entry_vectors_for_grammar, _codon_tables_get, _codon_tables_load, _codon_tables_save, _find_gel, _find_hmm_db_entry, _find_library_entry_by_id, _get_active_collection_name, _get_active_primer_collection_name, _get_entry_vector, _get_setting, _hmm_db_name_taken, _iter_all_experiments, _iter_collections_readonly, _iter_library_readonly, _iter_parts_bin_readonly, _load_custom_enzymes, _load_custom_grammars, _load_entry_vectors, _load_enzyme_collections, _load_experiment_projects, _load_experiments, _load_feature_colors, _load_features, _load_gels, _load_hmm_db_catalog, _load_library, _library_append_unique, _load_parts_bin, _load_primer_collections, _load_primers, _load_protein_motifs, _normalise_hmm_db_entry, _sanitize_hmm_db_id, _sanitize_hmm_db_url, _save_custom_enzymes, _save_custom_grammars, _save_enzyme_collections, _save_experiment_projects, _save_experiments, _save_feature_colors, _save_features, _save_gels, _save_hmm_db_catalog, _save_parts_bin, _save_parts_bin_collections, _save_primer_collections, _save_primers, _save_protein_motifs, _search_collections_library, _set_active_primer_collection_name, _set_entry_vector, _set_setting, _typed_clone)
from splicecraft_experiments import (_EXPERIMENT_ACTIONS, _as_str_list, _tag_values, _experiment_duplicate, _experiment_html_document, _experiment_markdown_document, _experiment_project_markdown, _experiment_ref_token_ok, _experiment_search, _experiment_snippet, _experiment_search_terms, _experiment_template_markdown, _experiments_referencing, _new_experiment_id, _normalise_experiment_entry, _protocol_steps_markdown, _sanitize_experiment_id)
from splicecraft_fileio import (_ab1_path_to_record, _insdc_qualifier_name, _PLASMIDSAURUS_ZIP_MAX_BYTES, _export_commercialsaas_dna, _export_embl_to_path, _list_gbk_members_in_zip, _parse_commercialsaas_history, _plasmidsaurus_zip_to_entries)
from splicecraft_gels import (_new_gel_id, _normalise_gel_entry)
from splicecraft_history import (_HISTORY_NODE_MAX_DEPTH, _HISTORY_NODE_MAX_NODES, _history_build_steps, _history_node_warnings)
from splicecraft_crispr import (  # noqa: E402
    _CAS_VARIANTS, _cas_variant, _design_guides, _guide_cloning_oligos,
    _guide_offtargets, _score_guide,
)
from splicecraft_presets import (
    _find_preset, _preset_categories, _preset_features, _preset_matches,
    _preset_to_library_entry,
)
from splicecraft_logging import (_log, _log_event)
from splicecraft_net import (_sanitize_accession)
from splicecraft_persistence import (_refuse_export_into_data_dir, _safe_file_size_check, _safe_load_json)
from splicecraft_primer import (_mut_design_inner, _mut_design_outer, _scrub_design, _scrub_qc_primers, _scrub_qc_verify)
from splicecraft_record import (_gb_text_to_record, _normalize_primer_seq,
                                _topology_from_gb_text)
from splicecraft_search import (_ONLINE_LOOKUP_MAX_HITS, _ONLINE_LOOKUP_QUERY_MAX, _PLASMIDSAURUS_ITEMS_LIMIT, _PLASMIDSAURUS_ITEMS_TRUNCATED_HINT, _PLASMIDSAURUS_RESULT_KINDS, _delete_hmm_db_files, _europepmc_search, _fpbase_search, _hmm_db_acquire_download_slot, _hmm_db_perform_download, _hmm_db_pressed, _hmm_db_release_download_slot, _hmmer_web_hmmscan, _ncbi_blast_db_for, _ncbi_blast_online, _ncbi_db_search, _ncbi_taxid_search, _online_clean_query, _online_max_query_len, _patent_search, _plasmidsaurus_credentials, _plasmidsaurus_fetch_item_zip, _plasmidsaurus_item_has_results, _plasmidsaurus_list_items, _plasmidsaurus_oauth_token, _read_url, _sanitize_plasmidsaurus_item_code, _uniprot_search, _web_search, _web_search_provider, _wikipedia_search)
from splicecraft_kozak import _kozak_context, _kozak_model_summary
from splicecraft_cassette import (_CASSETTE_ELEMENTS, _CASSETTE_MAX_REPEAT_HITS,
                                  _CASSETTE_REPEAT_MIN,
                                  _CASSETTE_SCRUB_ROUNDS,
                                  _assemble_expression_cassette,
                                  _cassette_internal_repeats)
from splicecraft_seqanalysis import (_classify_part_from_plasmid, _check_acceptor_vector, _plan_chromosome_segments, _SEGMENT_STRATEGIES, _ev_frag_input_features, _find_orfs, _fragment_has_backbone_marker, _synthesis_lint, _fragment_backbone_marker_labels, _predict_transcript, _map_transcription)
from splicecraft_util import (_iso_instant, _variant_group_key, _PLASMID_STATUS_VALUES, _check_export_extension, _feat_bounds, _feat_label, _feat_spans, _feature_traversal, _phred_in_alignment_frame, _read_rotation_in_rows, _normalize_collection_name, _notify_save_failure, _primer_tm_safe, _degenerate_tm_bracket, _record_is_circular, _safe_color_for_write, _sanitize_feat_type, _sanitize_gel_id, _sanitize_label, _sanitize_note, _sanitize_path, _scrub_path, _ZENODO_CONCEPT_DOI, _citation_apa, _citation_bibtex, _citation_doi_url, _citation_text)
from splicecraft_widgets import (_PLASMID_STATUS_COLORS)
from splicecraft_backup import (_AGENT_BACKUP_LABELS, _PRE_UPDATE_NAME_RE, _PRE_UPDATE_SNAPSHOT_RETENTION, _create_pre_update_snapshot, _export_migrate_archive, _list_recoverable_backups, _pre_update_retention_pool, _prune_old_snapshots, _resolve_backup_label, _resolve_pre_update_backup_dir, _restore_from_backup, _restore_pre_update_snapshot, _restore_settings_preserving_trust, _run_data_dir_housekeeping)
from splicecraft_biology import (_covered_identity, _phred_trim_bounds, _read_extent_for, _read_is_clipped, _pos_in_spans, _variant_gate_pos, _digest_with_enzymes, _enzyme_aliases, _enzyme_site_methylation_targets, _methylated_base_positions, _enzyme_cuts, _enzyme_resolve_one, _enzyme_signature, _resolve_enzyme_names, _scan_restriction_sites)
from splicecraft_cloning import (_PCR_AMPLICON_HARD_CAP, _PCR_DEFAULT_MAX_AMPLICON, _PCR_MAX_AMPLICONS, _PCR_MAX_PRIMER_LEN, _PCR_MAX_TEMPLATE_BP, _PCR_MIN_PRIMER_LEN, _build_synthesis_l0_fragment, _design_gb_primers, _entry_vector_acceptor_overhangs, _grammar_position_by_type, _insilico_pcr_amplicons, _l0_part_from_syn_fragment)
from splicecraft_dataaccess import (_active_enzyme_resolution, _agent_scan_library_for_key, _find_collection, _find_enzyme_collection, _find_library_entry_by_name, _find_parts_bin, _find_project, _get_active_enzyme_collection_name, _get_active_parts_bin_name, _get_active_project_name, _load_parts_bin_collections, _set_active_enzyme_collection_name, _set_active_parts_bin_name, _set_active_project_name)
from splicecraft_fileio import (_export_fasta_to_path, _export_genbank_to_path, _export_gff_to_path, _extract_gbk_member, _fastq_count_reads, _fastq_path_to_records)
from splicecraft_fileio import fetch_protein
from splicecraft_gels import (_AGAROSE_CHOICES, _GEL_HEIGHT_MAX, _GEL_HEIGHT_MIN, _GEL_LANE_WIDTH_MAX, _GEL_LANE_WIDTH_MIN, _GEL_MAX_LANES, _agarose_mobility, _gel_bands_for_lane, _gel_resolve_enzymes, _render_gel_image)
from splicecraft_persistence import (_safe_save_json_mirror)
from splicecraft_regulatory import (_PROMOTER_MIN_SCORE, _TERM_MAX_STEM, _TERM_MIN_STEM, _TERM_MIN_U_TRACT, _TERM_U_TRACT_WINDOW, _scan_promoters, _scan_terminators)
from splicecraft_regulettuce import (_3P_MIN_SCORE, _3P_STEP, _3P_WINDOW, _TATA_WINDOW, _cis_element_catalogue, _cis_element_summary, _find_cis_element, _regulettuce_calibration, _scan_3prime_risk, _scan_cis_elements, _scan_tata_boxes)
from splicecraft_primer import (_AS_MIN_LEN, _PRIMER_CHECK_MIN_LEN, _PRIMER_CHECK_SEED_LEN, _PRIMER_ANNEAL_BELOW_TM, _PRIMER_DIMER_TM_LIMIT, _TM_PROFILES, _design_allele_specific_primer, _design_cloning_primers_raw, _design_detection_primers, _design_generic_primers, _primer_binding_sites, _primer_check_confidence, _primer_pair_qc, _primer_tm, _TM_PROFILE_DEFAULT, _tm_profile_catalog, _tm_profile_kwargs, _tm_profile_resolve)


def _custom_enzyme_meta(name: str) -> "dict | None":
    """Return the full custom-enzyme dict (incl. type, supplier) for
    ``name`` if present, else None. Used by the modal to show the
    extra columns."""
    if not isinstance(name, str) or not name:
        return None
    for entry in _load_custom_enzymes():
        if isinstance(entry, dict) and entry.get("name") == name:
            return entry
    return None


def _check_agent_read_path_ancestors(path: Path) -> "str | None":
    """Tighten read-endpoint path validation by walking every parent
    component for symlinks. Mirrors the sweep-#4 hardening in
    ``_check_agent_write_path`` but for read endpoints (Plasmidsaurus
    zip ingestion, etc.).

    Returns an error message string when an ancestor symlink would
    redirect the read; None when safe. Sweep #26 (2026-05-23) —
    closes the gap audit M8 flagged: read endpoints rejected the
    target's `~user` expansion but a parent like `Documents/zips/`
    being a symlink to `/etc` would still be followed silently by
    the downstream ``os.open``.

    The path itself does NOT need to exist — symlink refusal applies
    only to existing components.
    """
    try:
        parent = path.parent
        if not parent.exists():
            # Nothing to redirect through if it doesn't exist yet.
            return None
        resolved_parent = parent.resolve(strict=True)
    except (OSError, RuntimeError) as exc:
        return f"could not resolve parent directory: {exc}"
    try:
        lexical_parent = parent.absolute()
    except OSError as exc:
        return f"could not normalise parent directory: {exc}"
    if str(resolved_parent) != str(lexical_parent):
        return (
            f"parent path resolves through a symlink: "
            f"{lexical_parent!s} → {resolved_parent!s}"
        )
    return None


def _check_agent_write_path(path: Path) -> "str | None":
    """Tighter validation for agent write endpoints (`export-*`,
    `save`, etc.). Returns an error message string when the path is
    rejected; None when safe to write.

    Rejects:
    * Symlinks at the destination — an agent shouldn't get to write
      through a pre-placed symlink to `/etc/passwd` or similar.
    * Existing symlinks in ANY parent component up to root (TOCTOU
      defense — a racing process can't redirect the write via a
      grandparent symlink either).
    * Paths whose parent doesn't exist (forces the user to mkdir
      first rather than us auto-creating arbitrary directories).

    Audit hardening 2026-05-14: previously the agent's export
    endpoints used `_sanitize_path` only, which expands `~` and does
    nothing else — symlink-as-destination was unprotected.

    Audit sweep #4 2026-05-15: previously this only checked the
    immediate parent. A symlink at any deeper ancestor (e.g.
    `/home/<user>/Documents` → `/etc`) could redirect every write
    under it. Walk the full chain via `resolve()` so the canonical
    absolute path is what we compare; an ancestor symlink would
    yield a `resolve()` result differing from the lexical path,
    flagging the redirect.
    """
    if path.is_symlink():
        return f"refusing to write through symlink at {path!s}"
    try:
        _refuse_export_into_data_dir(path)
    except OSError as exc:
        return str(exc)
    parent = path.parent
    if not parent.exists():
        return f"parent directory does not exist: {parent!s}"
    # Resolve the parent through every symlink hop. If the result
    # differs from the lexical absolute path (modulo `..` / `.`
    # collapsing), some ancestor is a symlink.
    try:
        resolved_parent = parent.resolve(strict=True)
    except (OSError, RuntimeError) as exc:
        return f"could not resolve parent directory: {exc}"
    # Walk every ancestor segment under the parent and lstat
    # each. `parent.resolve()` follows symlinks, so if any
    # intermediate component IS a symlink, `lexical_parent` and
    # `resolved_parent` diverge. Refuse the divergence outright —
    # the user can re-target through the resolved path if they
    # actually meant to write there.
    try:
        lexical_parent = parent.absolute()
    except OSError as exc:
        return f"could not normalise parent directory: {exc}"
    if str(resolved_parent) != str(lexical_parent):
        return (
            f"parent path resolves through a symlink: "
            f"{lexical_parent!s} → {resolved_parent!s}"
        )
    # Per-segment lstat as defense in depth — `resolve()` already
    # catches symlinks via the divergence check above, but an
    # attacker swapping a regular dir for a symlink between the
    # resolve() and the open() (TOCTOU race) would slip through.
    # Walking each ancestor with lstat at least narrows the race
    # window to the open() itself.
    cur = parent
    seen: set = set()
    while True:
        try:
            if cur.is_symlink():
                return (
                    f"ancestor directory is a symlink: {cur!s}"
                )
        except OSError:
            # A permission error mid-walk is a refusal — we can't
            # tell whether an ancestor is safe.
            return f"could not stat ancestor: {cur!s}"
        if cur.parent == cur or str(cur) in seen:
            break
        seen.add(str(cur))
        cur = cur.parent
    return None


def _coerce_bool(value, *, name: str = "value") -> "bool | str":
    """Type-safe bool coercion for agent-API JSON payloads.

    Returns the bool on success, or a human-readable error message (string) on
    failure — the same `value | str` shape as `_coerce_int`, so an
    `isinstance(result, str)` guard narrows it.

    A bare `bool(value)` is the trap this exists to close: `bool("false")` is
    True, so a caller passing the STRING "false" — which shell-built JSON and
    hand-edited config do constantly — silently gets the opposite of what they
    asked for. That is merely untidy for a cosmetic flag and dangerous for a
    flag like `homopolymer_filter`, whose whole purpose is to let someone turn
    OFF a filter that could otherwise hide the variant they are hunting.

    Accepts real booleans, the usual textual spellings, and 0/1. Refuses
    anything else rather than guessing.
    """
    if isinstance(value, bool):
        return value
    if isinstance(value, int) and value in (0, 1):
        return bool(value)
    if isinstance(value, str):
        v = value.strip().lower()
        if v in ("true", "yes", "on", "1"):
            return True
        if v in ("false", "no", "off", "0"):
            return False
    return (f"'{name}' must be true or false "
            f"(got {type(value).__name__} {value!r})")


def _payload_bool(payload, key: str, default: bool) -> bool:
    """Lenient, TYPED read of a boolean flag from an agent payload.

    `bool(payload.get(key))` is the trap `_coerce_bool` documents: the STRING
    ``"false"`` (shell-built JSON, a small LLM, a GET query string) is truthy,
    so ``circular: "false"`` ran a circular analysis, ``bottom=false`` returned
    the reverse complement, ``offtarget: "no"`` searched anyway (audit
    2026-09-22). This reads the usual spellings the right way round and keeps
    the historical truthiness for anything else, so no existing caller turns
    into a 400."""
    if not isinstance(payload, dict) or key not in payload:
        return bool(default)
    v = payload.get(key)
    if v is None:
        return bool(default)
    got = _coerce_bool(v, name=key)
    return got if isinstance(got, bool) else bool(v)


def _coerce_int(value, *, name: str = "value") -> "int | str":
    """Type-safe int coercion for agent-API JSON payloads.

    Returns the integer on success, or a human-readable error message
    (string) on failure. Accepts ``bool`` / ``int`` / finite ``float``
    / digit ``str``. Rejects ``None`` / dict / list / NaN / +-Inf —
    all of which would either AttributeError on a downstream `.get`
    or raise ``OverflowError`` on a naked ``int(value)`` (the case
    that bit us when an agent sent ``{"max_hits": Infinity}`` and a
    downstream ``int(...)`` blew up before our range check).

    The return shape is ``int | str`` rather than the older
    ``tuple[int | None, str | None]`` so that a caller-side
    ``isinstance(result, str)`` guard narrows the value to ``int``
    automatically — no separate ``assert value is not None`` needed
    and no tuple unpacking that loses pyright's discriminated-union
    narrowing.
    """
    import math as _m
    if isinstance(value, bool):
        # `True` is not 1 for an API that takes coordinates and indices.
        # Coercing it silently answered a different question than the caller
        # asked, and `rbs-strength` already refused it — one policy, not two.
        return f"{name!r} must be an integer, not a boolean"
    if isinstance(value, int):
        return value
    if isinstance(value, float):
        if not _m.isfinite(value):
            return f"{name!r} must be a finite number"
        if value != int(value):
            # Truncating 1.9 to 1 loses 0.9 bp and returns 200 OK, so a model
            # that emits a fractional coordinate gets a wrong-by-one answer
            # with no indication anything was adjusted.
            return f"{name!r} must be a whole number, not {value!r}"
        return int(value)
    if isinstance(value, str):
        try:
            return int(value)
        except ValueError:
            return f"{name!r} must be an integer"
    return f"{name!r} must be an integer"


def _coerce_float(value, *, name: str = "value") -> "float | str":
    """Type-safe float coercion for agent-API JSON payloads — the counterpart
    to `_coerce_int`, with the same ``float | str`` return shape so an
    ``isinstance(result, str)`` guard narrows the value.

    **Its reason for existing is the bool.** `_coerce_int` has refused one
    since the `rbs-strength` fix, on the grounds that "`True` is not 1 for an
    API that takes coordinates and indices". Every FLOAT parameter rolled its
    own ``float(payload.get(...))``, and `float(True)` is `1.0` — which then
    passes the range check that follows, because 1.0 is a legal threshold
    everywhere it appears. So a flag became a cutoff, silently, with HTTP 200
    and no warning, on exactly the parameters where the wrong value changes a
    VERDICT rather than erroring (audit 2026-11-09):

      * `verify-against-reads {"min_identity": true}` → a 1 %-identity bar, so
        a read off an unrelated plasmid returns ``verdict: "match"``. That
        endpoint's entire job is "the reads came back — did my clone work".
      * `scan-promoters {"min_score": false}` → a 0.0 bar: MEASURED at 6,000
        "promoters" in 3 kb of random DNA, against 0 at the default. The
        thresholds in `splicecraft_regulatory` are measured, not picked, and a
        bar of 0 throws that away.
      * `map-transcription {"min_promoter_score": true}` → nothing clears the
        bar, so every gene reports ``silent``.

    NaN and ±Infinity are already refused one layer up by the JSON parser
    (`parse_constant` / `parse_float`), but they are rejected here too so the
    helper is safe for any caller, not just the HTTP one. Numeric strings are
    accepted, matching `_coerce_int`.
    """
    import math as _m
    if isinstance(value, bool):
        # The whole point. A flag is not a number; refuse rather than guess,
        # one policy with `_coerce_int`.
        return f"{name!r} must be a number, not a boolean"
    if isinstance(value, (int, float)):
        if not _m.isfinite(value):
            return f"{name!r} must be a finite number"
        return float(value)
    if isinstance(value, str):
        try:
            out = float(value)
        except ValueError:
            return f"{name!r} must be a number"
        if not _m.isfinite(out):
            # `float("nan")` / `float("inf")` parse happily from a string.
            return f"{name!r} must be a finite number"
        return out
    return f"{name!r} must be a number"


_AGENT_PHRED_MAX = 93              # Sanger FASTQ ceiling (chr 126 − 33)


def _agent_parse_read_quality(rq, cleaned_reads: "list[str]"
                              ) -> "tuple[list, str | None]":
    """Validate a ``read_quality`` payload against the reads it parallels.

    Returns ``(arrays, error)`` — one ``list[int] | None`` per read, or an
    error string for a 400. THE one validator for both
    `verify-against-reads` and `analyse-read-heterogeneity`, which had two
    copies that disagreed (audit 2026-10-24):

      * NaN / ±Infinity are floats and passed the `isinstance` test, then
        `int(v)` raised and the whole request became a scrubbed 500.
      * A negative Phred was accepted; so was one past the Sanger ceiling.
        Both then flow into the min_phred comparisons as real confidences.
      * The length was compared against the RAW read in one endpoint and the
        CLEANED read in the other, so a read with a trailing newline got a
        400 on a correctly sized array. The cleaned read is what gets
        aligned and what the array has to index, so it is the one to match.
    """
    import math
    if rq is None:
        return ([None] * len(cleaned_reads), None)
    if not isinstance(rq, list):
        return ([], "'read_quality' must be a list parallel to 'reads' "
                    "(null for a read with no quality)")
    if len(rq) != len(cleaned_reads):
        return ([], f"'read_quality' has {len(rq)} entries for "
                    f"{len(cleaned_reads)} reads — they must be parallel")
    out: list = []
    for qi, one in enumerate(rq):
        if one is None:
            out.append(None)
            continue
        if not isinstance(one, list):
            return ([], f"read_quality[{qi}] must be a list of numbers "
                        f"or null")
        vals: "list[int]" = []
        for v in one:
            if isinstance(v, bool) or not isinstance(v, (int, float)):
                return ([], f"read_quality[{qi}] must be a list of numbers "
                            f"or null")
            if isinstance(v, float) and not math.isfinite(v):
                return ([], f"read_quality[{qi}] holds {v!r} — a Phred score "
                            f"must be a finite number 0-{_AGENT_PHRED_MAX}")
            iv = int(v)
            if not (0 <= iv <= _AGENT_PHRED_MAX):
                return ([], f"read_quality[{qi}] holds {v!r} — a Phred score "
                            f"must be 0-{_AGENT_PHRED_MAX}")
            vals.append(iv)
        # One score per BASE. A short array silently left the tail of the
        # read with no quality — and the tail of a Sanger read is exactly
        # where the ragged basecalls are, so the differences the array
        # exists to discount were the ones it stopped covering
        # (audit 2026-09-22).
        if len(vals) != len(cleaned_reads[qi]):
            return ([], f"read_quality[{qi}] has {len(vals)} scores for a "
                        f"{len(cleaned_reads[qi])} base read — one per base, "
                        f"or null")
        out.append(vals)
    return (out, None)


# ── Reading a library entry without loading it (`entry`) ────────────────────
#
# A read endpoint answers about the plasmid on the CANVAS. That is the right
# default and stays the default, but it made a library unbrowsable from a
# `--read-only` attachment: `load-entry` is a write (it reseats a canvas that
# a running GUI also owns), so a guest could `list-library` every entry in
# the collection and then read none of them.
#
# `entry` says "answer about THIS library entry, do not touch the canvas".
# The whole path is a read: no lock, no mirror write, no `_apply_record`, so
# it works under `--read-only` exactly as it does under a normal launch.
# `load-entry` is deliberately NOT reclassified — a read-only guest mutating
# a shared canvas is a worse idea than this parameter (workbench spec W3,
# 2026-10-31).
#
# Three rules, each because its absence would be a wrong answer rather than a
# refusal:
#
#   1. An endpoint that does not implement `entry` REFUSES it (400, in
#      `_agent_invoke`) instead of silently answering about the canvas. Read
#      endpoints do not echo ignored keys, so the caller would have read a
#      canvas answer as an answer about their entry.
#   2. `collection` only ever qualifies `entry`. On its own it names nothing.
#   3. Every entry-targeted response carries `entry` + `collection` back, so
#      the basis of the answer is in the answer — the same discipline that
#      makes `analyse-cds` name the codon table it scored against.
_AGENT_ENTRY_PARAM_ENDPOINTS = frozenset({
    "get-sequence", "plasmid-overview", "features", "list-features",
    "get-feature", "find-feature", "list-restriction-sites", "find-orfs",
    "simulate-gel", "get-history", "check-acceptor-vector",
    # `export-region` implements `entry` and its docstring documents it
    # ("exactly as `get-sequence` does") — but it was missing here, so the
    # dispatcher refused the parameter with a 400 before the handler ran
    # (audit 2026-12-06). It stayed invisible because `test_region_export.py`
    # calls the handlers directly instead of through `_agent_invoke`, which
    # is the only layer that reads this set.
    "export-region",
    # Added 2026-12-27 ([INV-251]). Both answered about the CANVAS whatever
    # molecule the body named, and both are exactly what a read-only screen
    # over a collection wants: "does this construct carry the motif", "what
    # does this construct's message look like". `load-entry` is a WRITE, so
    # before this the only route to either answer was one a `--read-only`
    # attachment is refused.
    "find-sequence", "predict-transcript",
})
# `capture-features` was briefly added here on 2026-12-28 and taken straight
# back out: `entry` carries a works-under-`--read-only` promise ("It is a
# read ... because nothing in the path writes", test_entry_reads), and a write
# can never honour it. Harvesting from an off-canvas entry is coherent in
# itself, but it is not THIS parameter, and a second spelling of the same
# concept is what `[INV-252]` calls a catch-all. `load-entry` first.


def _agent_resolve_library_entry(key, coll_in):
    """THE name-or-id to library-entry resolution. Returns
    ``(collection_name, entry, None)`` or ``(None, None, (body, status))``.

    Shared by `load-entry` and by the `entry` parameter, so the two cannot
    disagree about which molecule a key names — which, for a key that lives
    in two collections, is the difference between an answer about one plasmid
    and an answer about another.

    The ACTIVE collection is searched first (fast path). On a miss the others
    are searched too: a UNIQUE cross-collection hit resolves and names its
    collection, an AMBIGUOUS key is a 409 listing the holders. `collection`
    pins the search to one.
    """
    key = _sanitize_label(key, max_len=200)
    if not key:
        return None, None, ({"error": "missing 'name' or 'id'"}, 400)
    if coll_in not in (None, ""):
        coll_name = _normalize_collection_name(coll_in)
        if coll_name is None:
            return None, None, ({"error": "invalid 'collection'"}, 400)
        if _find_collection(coll_name) is None:
            return None, None, ({"error": f"no collection named "
                                          f"{coll_name!r}"}, 404)
    else:
        coll_name = None
    hits = _agent_scan_library_for_key(key, coll_name)
    if not hits:
        # Sweep #26: no `available` enumeration list in the 404 body — it
        # used to leak the 50 most-recent names (an enumeration oracle).
        # Agents that want the catalog call `list-library` / `search-library`
        # deliberately. A 404 NAMING the key is the point: "no such entry"
        # and "that entry has nothing" must not read alike.
        where = (f" in collection {coll_name!r}" if coll_name
                 else " in any collection")
        return None, None, ({"error": f"no library entry matching "
                                      f"{key!r}{where}"}, 404)
    if len(hits) > 1:
        # Prefer the active collection when it's among the hits — keeps the
        # historical "active collection wins" behaviour deterministic and
        # silent. Only a genuinely cross-collection ambiguity (the key lives
        # ONLY in non-active collections, in more than one) bounces to the
        # caller for a qualifier.
        active = _get_active_collection_name()
        active_hits = [h for h in hits if h[0] == active]
        if len(active_hits) == 1:
            hits = active_hits
        else:
            holders = sorted({h[0] for h in hits})
            return None, None, ({"error":
                                 f"{key!r} matches entries in multiple "
                                 f"collections ({', '.join(holders)}) — pass "
                                 f"{{\"collection\": \"…\"}} to disambiguate",
                                 "collections": holders}, 409)
    return hits[0][0], hits[0][1], None


def _agent_entry_record(key, coll_in):
    """``(record, basis, None)`` for library entry `key`, else
    ``(None, None, (body, status))``.

    The record is parsed from the entry's stored GenBank text through the
    same `_gb_text_to_record` (and its parse cache) `load-entry` uses, and
    carries the entry's stored DISPLAY name as `_tui_display_name` — so a
    name with spaces reads back as itself and not as the underscored
    GenBank LOCUS ([INV-98]).
    """
    holder, match, err = _agent_resolve_library_entry(key, coll_in)
    if err is not None:
        return None, None, err
    assert match is not None
    gb_text = match.get("gb_text") or ""
    if not gb_text:
        return None, None, ({"error": "library entry has no stored "
                                      "sequence"}, 422)
    if not isinstance(gb_text, str):
        # A hand-edited `collections.json` can put anything here. Handing it
        # to the parser raised deep inside and came back as a scrubbed 500,
        # which reads as "SpliceCraft broke" rather than "that entry is not
        # storing text".
        return None, None, ({"error": "library entry's stored sequence is "
                                      f"not text ({type(gb_text).__name__})"},
                            422)
    try:
        rec = _gb_text_to_record(gb_text)
    except Exception as exc:
        # Sweep #27: scrub exception text. The entry's gb_text is
        # user-controlled; parse failures could reveal storage layout.
        _log.exception("agent entry-target parse failed")
        return None, None, ({"error":
                             f"parse failed: {_scrub_path(str(exc))}"}, 500)
    disp = _sanitize_label(match.get("name"), max_len=200)
    if disp:
        rec._tui_display_name = disp     # type: ignore[attr-defined]
    return rec, {"entry": disp or str(match.get("id") or ""),
                 "collection": holder}, None


def _agent_entry_selector(payload):
    """``(key, collection, err)`` — the entry a read was asked to answer
    about. `key` is None when the caller named none, i.e. the canvas is the
    target. ONE reader for the parameter, so the refusals below read the same
    whichever endpoint produced them.

    An INERT value (`null`, `""`, `[]`, `{}`, `false` — `_agent_routing_value_inert`)
    names no entry and is NOT an error: a typed client or an LLM tool layer
    fills every field it knows about, and refusing on a key's mere presence is
    how ~120 write endpoints broke for those callers (round-2 hardening,
    2026-09-25). A value that LOOKS like a selector and selects nothing — a
    whitespace string, a number — is refused, because that one is a mistake
    rather than an unset field.
    """
    if not isinstance(payload, dict):
        return None, None, None
    raw = payload.get("entry")
    coll = payload.get("collection")
    coll = None if _agent_routing_value_inert(coll) else coll
    if _agent_routing_value_inert(raw):
        if coll is not None:
            # `collection` qualifies `entry` and nothing else here. Silently
            # dropping it would answer about the canvas while the caller
            # believed it had selected a collection.
            return None, None, ({"error":
                                 "'collection' only qualifies 'entry' — pass "
                                 "{\"entry\": \"…\"} to read a library entry, "
                                 "or drop 'collection'"}, 400)
        return None, None, None
    if not isinstance(raw, str) or not raw.strip():
        return None, None, ({"error": "'entry' must be a non-empty library "
                                      "entry name or id"}, 400)
    return raw, coll, None


def _agent_target_record(app, payload):
    """Which record does this read answer about? Returns
    ``(record, basis, err)``:

    * no `entry` key → ``(the canvas record or None, None, None)`` — today's
      behaviour, unchanged, including the per-endpoint "no plasmid loaded"
      refusal the caller still owns.
    * `entry` → ``(the entry's record, {"entry", "collection"}, None)``.
    * anything unusable → ``(None, None, (body, status))``.

    `basis` is both the flag ("this is not the canvas") and the stamp the
    handler puts back on its response via `_agent_stamp_basis`.
    """
    key, coll, err = _agent_entry_selector(payload)
    if err is not None:
        return None, None, err
    if key is None:
        return getattr(app, "_current_record", None), None, None
    return _agent_entry_record(key, coll)


def _agent_stamp_basis(out, basis):
    """Name the molecule a read answered about, when it was not the canvas.
    Returns `out` so a handler can `return _agent_stamp_basis({...}, basis)`.

    It OVERWRITES `entry` / `collection`, deliberately: the basis is the
    authoritative statement of what was read, and a handler that grew a field
    of either name would be describing something else under the same key. The
    parity tests compare a canvas answer against an entry answer with the
    basis removed, so such a collision fails there rather than shipping."""
    if basis and isinstance(out, dict):
        out.update(basis)
    return out


def _agent_entry_subpayload(payload):
    """The `entry` / `collection` pair to forward to a sub-handler call, or
    `{}`. `plasmid-overview` and `find-feature` answer by calling `features`
    and `list-restriction-sites` in code; without this the inner calls would
    answer about the CANVAS while the outer one answered about the entry —
    two halves of one response describing two different plasmids.

    The entry is resolved again inside each inner call. That is a library
    lookup plus a cache-hit parse, deliberately paid rather than threading a
    record through payloads that are otherwise plain JSON.
    """
    if not isinstance(payload, dict) or "entry" not in payload:
        return {}
    sub = {"entry": payload.get("entry")}
    if payload.get("collection") not in (None, ""):
        sub["collection"] = payload.get("collection")
    return sub


def _sanitize_bases(s: "str | None", *,
                     max_len: int = 1_000_000) -> "tuple[str, str | None]":
    """Validate IUPAC DNA. Returns ``(cleaned, error_msg)``;
    ``error_msg`` is None on success. Caps at 1 MB to keep
    `_rebuild_record_with_edit` from hanging on adversarial input —
    matches the agent-API body cap so the whole request would have
    been rejected upstream anyway, but the cap-check here lets non-
    HTTP callers (modal `_gather`) reuse the same bound."""
    if s is None:
        return "", "missing 'bases'"
    s = str(s).strip().upper()
    if len(s) > max_len:
        return s, f"'bases' too long ({len(s)} > {max_len})"
    invalid = [c for c in s if c not in "ACGTNRYWSMKBDHV"]
    if invalid:
        return s, f"non-IUPAC characters: {''.join(sorted(set(invalid)))!r}"
    return s, None


def _agent_endpoint(name: str, *, write: bool = False):
    """Decorator: register a handler at `/<name>`.
    Handlers take `(app, payload)` and return either a `dict` (200) or
    `(dict, status_code)`. `write=True` flags state-mutating endpoints —
    these require the bearer token AND refuse if `app._unsaved` is True
    (unless the payload has `{"force": true}`)."""
    def deco(fn):
        _state._AGENT_HANDLERS[name] = (fn, write)
        return fn
    return deco


def _agent_save_or_500(save_fn, label: str = "library"):
    """Run `save_fn()`; on OSError/RuntimeError, return
    ``({"error": "save failed: ..."}, 500)`` so the handler can
    propagate. Returns None on success — caller pattern is
    ``err = _agent_save_or_500(...); if err: return err``.

    Per sacred invariant #7, `_safe_save_json` re-raises on disk
    failure so callers can surface; agent endpoints used to let those
    exceptions bubble up as generic 500s with no actionable detail.
    Routes through `_notify_save_failure` so the in-process UI user
    also sees the failure toast (the agent path and the GUI share an
    `app` object).
    """
    try:
        save_fn()
    except (OSError, RuntimeError) as exc:
        _notify_save_failure(_state._LIVE_APP_REF.get(), label, exc)
        return ({"error": f"save failed for {label}: {_scrub_path(str(exc))}"}, 500)
    return None


def _agent_dirty_guard(app, payload):
    """Return None if writes may proceed, else (error_dict, 409). The
    ``force`` field in the POST JSON body overrides the dirty check.
    (Writes are POST-only and the dispatcher parses only the JSON body
    for POST, so a ``?force=1`` query param is NOT honoured — pass
    ``{"force": true}`` in the body.)"""
    if getattr(app, "_unsaved", False) and not _payload_bool(payload, "force", False):
        return ({"error":
                  "unsaved changes — pass {\"force\": true} to override",
                  "dirty": True}, 409)
    return None


def _agent_ignored_keys(payload, known):
    """Body keys the handler does NOT act on — for the response's
    ``ignored`` echo (snag #14). Silent param-dropping hid real caller
    bugs: a ``save {name: …}`` that renamed nothing still returned
    ``ok: true``, so the caller believed a rename happened. Surfacing the
    unconsumed keys makes the no-op visible WITHOUT hard-rejecting
    forward-compatible callers (a 400 on an unknown key would break an
    agent written against a newer schema). ``force`` is always allowed
    (the universal dirty-guard override, applied by the dispatcher)."""
    if not isinstance(payload, dict):
        return []
    allowed = set(known) | {"force"}
    return sorted(str(k) for k in payload if k not in allowed)


# Routing / selection params that change WHERE or HOW an operation applies.
# Silently dropping one is the SC-D footgun (a call that "succeeds" while
# routing somewhere else). This is a CLOSED vocabulary of current API params —
# NOT a catch-all for unknown keys, so a newer-schema caller passing a brand-new
# key still gets the forward-compat leniency `_agent_ignored_keys` documents.
# Exact-match (case-sensitive) on the CURRENT param names — add any NEW
# routing/selection param here as it's introduced so the guard keeps covering it.
_AGENT_DANGEROUS_PARAMS = frozenset({
    "collection", "source_collection", "bin", "parts_bin",
    "enzyme", "enzymes", "orientation", "rename",
    # `carry_annotations` decides whether the saved product keeps its parents'
    # features. Only `traditional-clone` implements it; silently ignoring it
    # elsewhere hands back a feature-BARE construct to a caller who asked for
    # an annotated one and has no way to tell (blue field report #7).
    "carry_annotations",
    # `part_circular` declares each part's TOPOLOGY, which decides what the
    # digest releases — a circular part gives up two bodies, and reading it as
    # linear can hand the assembly a BACKBONE in place of the part. Only the
    # Golden Gate pair implements it; it was silently dropped by
    # `golden-gate-assemble`, which saved, `ok: true`, the very design
    # `simulate-golden-gate` had refused as ambiguous ([INV-247]).
    "part_circular",
    # `name` / `id` / `sequence` name WHICH MOLECULE the call is about, and
    # they are the three spellings a caller reaches for before `entry`
    # ([INV-251]). Measured 2026-12-27 on a live server: `find-sequence`,
    # `predict-transcript`, `span-contains` and `multi-align` each took a
    # payload naming a 2500 bp library entry and answered about the 1000 bp
    # canvas, HTTP 200, no `ignored` echo. An endpoint that DOES read the key
    # is unaffected — `_agent_unread_routing_keys` only fires on a key the
    # handler provably never reads, and that analysis was checked for false
    # negatives across all 310 endpoints before these were added (none: the
    # near-misses all read `.get("name")` off a DATA dict, not the payload).
    "name", "id", "sequence",
    # The other spellings of "which molecule" and "which collection". Added
    # 2026-12-27 after the audit that followed [INV-251]: `name`/`id`/
    # `sequence` were the three a caller reaches for FIRST, not the only
    # three. Measured against all 310 endpoints the same day — each of these
    # is read from the payload by ZERO endpoint whose key set can be
    # established, so the guard can only ever fire where the key is provably
    # ignored. `from_collection`/`to_collection` are the same routing shape
    # as `source_collection`, already here since the 2026-09-22 audit.
    #
    # DELIBERATELY NOT here, each a CURRENT param with a data meaning rather
    # than a routing one: `template` (the PCR template, read by 7), `seq`
    # (raw bases, 3), `label` (a feature's label, 6), `accession` (the NCBI
    # record to fetch, 2), `target`. Refusing those would refuse data, not a
    # mis-routing — and this set is a closed vocabulary, not a catch-all.
    "plasmid", "plasmid_name", "molecule", "construct", "record", "dna",
    "entry_name", "entry_id", "from_collection", "to_collection",
})


# ── Which payload keys can a handler read? ──────────────────────────────────
# `_agent_reject_dangerous_unknowns` needs each endpoint's accepted keys, and
# only a handful of the ~130 write endpoints passed it any — so `delete-part`
# given `{"parts_bin": "Archive"}` answered 200 and deleted from the ACTIVE bin
# (audit 2026-09-22, AA5). The dispatcher now works the set out from the
# handler itself: an AST walk that records every constant key read from the
# `payload` argument, following `payload` into the helpers it is handed to.
# Anything the walk cannot account for — `payload.items()`, `**payload`,
# `payload.get(variable)`, a callee it cannot resolve — makes the answer
# UNKNOWN (None), and an unknown endpoint is simply not checked centrally. So
# the check can refuse only a key the handler provably never reads; it can
# never refuse one it does.

# Calls that take `payload` and cannot change what a handler READS from it.
_PAYLOAD_INERT_CALLS = frozenset({"isinstance", "len", "bool", "id", "type"})
# Helpers whose SECOND argument declares the keys a handler recognises.
_PAYLOAD_DECLARING_CALLS = frozenset({
    "_agent_ignored_keys", "_agent_reject_dangerous_unknowns",
    # `_pair_first(payload, keys)` returns the first of `keys` the payload
    # carries — it reads those keys and no others, which is this set's
    # contract. Without it `check-primer-pair` answered UNKNOWN and so was
    # not guarded at all: it took `{"name": "pFoo", ...}` and checked the
    # primers against the CANVAS ([INV-251], audited 2026-12-27).
    "_pair_first", "_pair_blank"})
# Helpers called as ``f(payload, "key", …)`` that read exactly that one key.
# Every OTHER helper called that way is analysed like any callee: taking the
# constant for the key read `_agent_active_collection_only(payload,
# "delete-from-library")` — whose second argument names the ENDPOINT and which
# reads `collection` — as reading a key called "delete-from-library", and a
# `collection` the helper accepts was refused with 400.
# Helpers whose second argument IS the one payload key they read, so a
# constant there is as readable as `payload.get("key")`. `_ot2_opt_float`
# joined `_payload_bool` on 2026-12-29: it reads `payload[key]` and nothing
# else, but the walk could only see that by recursing into it, where the
# non-constant `key` made it answer None — which cost `ot2-cherrypick` its
# routing-key guard, though it picks the COLLECTION it cherry-picks from
# ([INV-256]). A reader goes in this set only if the key argument is the
# whole of its payload access; anything that also reads a fixed key of its
# own would under-report that key.
_PAYLOAD_KEYED_READERS = frozenset({"_payload_bool", "_ot2_opt_float"})
_PAYLOAD_KEYS_MAX_DEPTH = 4
_PAYLOAD_KEYS_CACHE: "dict[object, frozenset | None]" = {}
# Marks an entry of `_agent_payload_keys` that is a regex over key NAMES (an
# f-string key) rather than a key; no real key starts with a NUL.
_PAYLOAD_KEY_PATTERN = "\x00re:"


def _agent_payload_keys(fn) -> "frozenset | None":
    """The constant keys agent handler ``fn`` can read from its payload (its
    second parameter), or None when that cannot be established. Cached."""
    if fn in _PAYLOAD_KEYS_CACHE:
        return _PAYLOAD_KEYS_CACHE[fn]
    try:
        keys = _payload_keys_of(fn, 1, 0, frozenset())
    except Exception:                 # analysis must never break a request
        _log.debug("payload-key analysis failed for %r", fn, exc_info=True)
        keys = None
    _PAYLOAD_KEYS_CACHE[fn] = keys
    return keys


def _payload_keys_of(fn, param: "int | str", depth: int,
                     seen: frozenset) -> "frozenset | None":
    import ast as _ast
    import textwrap as _textwrap
    if depth > _PAYLOAD_KEYS_MAX_DEPTH or fn in seen:
        return None
    fn = inspect.unwrap(fn)
    try:
        tree = _ast.parse(_textwrap.dedent(inspect.getsource(fn)))
    except (OSError, TypeError, SyntaxError, ValueError):
        return None
    fdef = next((n for n in tree.body
                 if isinstance(n, (_ast.FunctionDef, _ast.AsyncFunctionDef))),
                None)
    if fdef is None or fdef.name != getattr(fn, "__name__", None):
        # Not the function that is running: its file changed on disk since it
        # was imported (an update under a live server), and the source read
        # back is some other function. Unknown, never another's key set.
        return None
    pos = [a.arg for a in fdef.args.posonlyargs + fdef.args.args]
    if isinstance(param, str):
        pname = param if param in pos or any(
            a.arg == param for a in fdef.args.kwonlyargs) else None
    else:
        pname = pos[param] if param < len(pos) else None
    if pname is None:
        return None
    parent = {}
    for node in _ast.walk(fdef):
        for child in _ast.iter_child_nodes(node):
            parent[child] = node
    glb = getattr(fn, "__globals__", {}) or {}
    keys: set = set()
    seen = seen | {fn}
    # `for k in ("a", "b"):` loops over constants — the key a
    # `payload.get(k)` inside one reads is one of them.
    # Only a name bound NOWHERE else: `for k in payload:` elsewhere in the same
    # function reuses `k` for any key at all.
    loop_consts: "dict[str, set]" = {}
    const_bindings: "dict[str, int]" = {}
    bindings: "dict[str, int]" = {}
    for node in _ast.walk(fdef):
        if isinstance(node, _ast.Name) and isinstance(node.ctx, _ast.Store):
            bindings[node.id] = bindings.get(node.id, 0) + 1
        elif isinstance(node, _ast.arg):
            bindings[node.arg] = bindings.get(node.arg, 0) + 1
        if (isinstance(node, (_ast.For, _ast.comprehension))
                and isinstance(node.target, _ast.Name)
                and isinstance(node.iter, (_ast.Tuple, _ast.List, _ast.Set))):
            vals = [e.value for e in node.iter.elts
                    if isinstance(e, _ast.Constant) and isinstance(e.value, str)]
            if len(vals) == len(node.iter.elts):
                loop_consts.setdefault(node.target.id, set()).update(vals)
                const_bindings[node.target.id] = (
                    const_bindings.get(node.target.id, 0) + 1)
        # `for key in _CASSETTE_ELEMENTS:` — a module-level collection of
        # strings is as constant as the inline literal above, and counting
        # only the literal form left `assemble-expression-cassette` unknown,
        # which propagated to every handler that CALLS it: `save-cassette`
        # inherited the blind spot and could not be guarded at all, while
        # touching `_get_active_collection_name` to choose where it writes
        # ([INV-254]). Resolved through the function's OWN globals, and only
        # when the collection is non-empty and every member is a string, so a
        # computed or mixed one stays unknown rather than guessed. Widening
        # an accepted-key set can only ever under-refuse, never refuse a key
        # the handler does read — the same safe direction as `[INV-252]`'s
        # three rules.
        if (isinstance(node, (_ast.For, _ast.comprehension))
                and isinstance(node.target, _ast.Name)
                and isinstance(node.iter, _ast.Name)):
            const = glb.get(node.iter.id)
            if (isinstance(const, (tuple, list, set, frozenset)) and const
                    and all(isinstance(v, str) for v in const)):
                loop_consts.setdefault(node.target.id, set()).update(const)
                const_bindings[node.target.id] = (
                    const_bindings.get(node.target.id, 0) + 1)
        # `for role, rec in (("forward", fwd), ("reverse", rev)):` — a TUPLE
        # target over constant rows. `role` is as constant here as in a plain
        # `for role in ("forward", "reverse")`, but counting only the plain
        # form left it bound 3 times and declared constant once, so the whole
        # name was discarded and `_PAIR_PRIMER_KEYS[role]` could not be read —
        # which cost `check-primer-pair` its routing-key guard ([INV-251]).
        # Per POSITION, and only when every row is constant there; a position
        # that is not (`fwd`/`rec`) simply isn't recorded, so that name still
        # fails the bindings == const_bindings test and stays unknown.
        if (isinstance(node, (_ast.For, _ast.comprehension))
                and isinstance(node.target, _ast.Tuple)
                and isinstance(node.iter, (_ast.Tuple, _ast.List, _ast.Set))
                and node.iter.elts):
            tgts = [t for t in node.target.elts if isinstance(t, _ast.Name)]
            rows = [r for r in node.iter.elts
                    if isinstance(r, (_ast.Tuple, _ast.List))
                    and len(r.elts) == len(tgts)]
            if (tgts and len(tgts) == len(node.target.elts)
                    and len(rows) == len(node.iter.elts)):
                for pos, tgt in enumerate(tgts):
                    vals: "list[str]" = []
                    for row in rows:
                        cell = row.elts[pos]
                        if (isinstance(cell, _ast.Constant)
                                and isinstance(cell.value, str)):
                            vals.append(cell.value)
                    if len(vals) == len(rows):
                        loop_consts.setdefault(tgt.id, set()).update(vals)
                        const_bindings[tgt.id] = (
                            const_bindings.get(tgt.id, 0) + 1)
    loop_consts = {k: v for k, v in loop_consts.items()
                   if bindings.get(k) == const_bindings.get(k)}

    def _const_str(node) -> "str | None":
        if isinstance(node, _ast.Constant) and isinstance(node.value, str):
            return node.value
        return None

    def _key_reads(node) -> "set | None":
        """The keys a subscript / `.get()` argument can name: a constant, a
        loop variable over constants, or an f-string — recorded as a
        `_PAYLOAD_KEY_PATTERN` pattern, which can match only keys of its
        shape (`f"{side}_collection"` never reads `collection`)."""
        k = _const_str(node)
        if k is not None:
            return {k}
        if isinstance(node, _ast.Name) and node.id in loop_consts:
            return set(loop_consts[node.id])
        if isinstance(node, _ast.JoinedStr):
            parts = []
            for v in node.values:
                if isinstance(v, _ast.Constant) and isinstance(v.value, str):
                    parts.append(re.escape(v.value))
                else:
                    parts.append(".*")
            return {_PAYLOAD_KEY_PATTERN + "".join(parts)}
        return None

    def _declared(node, _seen: "frozenset[str]" = frozenset()) -> "set | None":
        """Constant strings in a set / list / tuple literal, in a module-level
        container a Name resolves to, in a constant table lookup, or in a
        local bound exactly once to one of those."""
        if isinstance(node, (_ast.Set, _ast.List, _ast.Tuple)):
            vals = [_const_str(e) for e in node.elts]
            return None if any(v is None for v in vals) else set(vals)
        if isinstance(node, _ast.Name) and isinstance(
                glb.get(node.id), (set, frozenset, list, tuple)):
            vals = glb[node.id]
            return (set(vals) if all(isinstance(v, str) for v in vals)
                    else None)
        if (isinstance(node, _ast.BinOp)
                and isinstance(node.op, (_ast.BitOr, _ast.Add))):
            a, b = _declared(node.left, _seen), _declared(node.right, _seen)
            return None if a is None or b is None else (a | b)
        if (isinstance(node, _ast.Call) and isinstance(node.func, _ast.Name)
                and node.func.id in ("set", "frozenset") and len(node.args) == 1):
            return _declared(node.args[0], _seen)
        # `TABLE[role]` — a module-level dict of string containers indexed by
        # a constant, or by a loop variable over constants. Returns the UNION
        # of every value the index can select, which is the SAFE direction: a
        # WIDER accepted-key set can only under-refuse, never refuse a key the
        # handler does read. Anything non-constant anywhere → unknown.
        if (isinstance(node, _ast.Subscript)
                and isinstance(node.value, _ast.Name)
                and isinstance(glb.get(node.value.id), dict)):
            table = glb[node.value.id]
            sel = _key_reads(node.slice)
            if sel is None or any(s.startswith(_PAYLOAD_KEY_PATTERN)
                                  for s in sel):
                return None
            out: set = set()
            for s in sel:
                vals = table.get(s)
                if (not isinstance(vals, (set, frozenset, list, tuple))
                        or not all(isinstance(v, str) for v in vals)):
                    return None
                out |= set(vals)
            return out
        # A local bound EXACTLY ONCE, to something resolvable. One Store means
        # the name cannot be something else by the time it is read; `_seen`
        # stops `x = x` from recursing.
        if (isinstance(node, _ast.Name) and node.id not in _seen
                and bindings.get(node.id) == 1):
            for n2 in _ast.walk(fdef):
                if (isinstance(n2, _ast.Assign) and len(n2.targets) == 1
                        and isinstance(n2.targets[0], _ast.Name)
                        and n2.targets[0].id == node.id):
                    return _declared(n2.value, _seen | {node.id})
            return None
        return None

    for node in _ast.walk(fdef):
        if not (isinstance(node, _ast.Name) and node.id == pname
                and isinstance(node.ctx, _ast.Load)):
            continue
        up = parent.get(node)
        if isinstance(up, _ast.Attribute) and up.value is node:
            call = parent.get(up)
            if (up.attr in ("get", "pop") and isinstance(call, _ast.Call)
                    and call.func is up and call.args):
                ks = _key_reads(call.args[0])
                if ks is not None:
                    keys |= ks
                    continue
            return None
        if isinstance(up, _ast.Subscript) and up.value is node:
            ks = _key_reads(up.slice)
            if ks is None:
                return None
            keys |= ks
            continue
        if (isinstance(up, _ast.Compare) and len(up.ops) == 1
                and isinstance(up.ops[0], (_ast.In, _ast.NotIn))
                and up.comparators[0] is node):
            # `"key" in payload`, and the loop form
            # `for k in ("a", "b"): if k in payload` — as constant as the
            # literal, and reading only the literal left `find-orfs`
            # unanalysable and so unguarded, though it is one of the `entry`
            # reads: `find-orfs {"name": "pFoo"}` answered about the CANVAS
            # ([INV-251], audited 2026-12-27).
            ks = _key_reads(up.left)
            if ks is None:
                return None
            keys |= ks
            continue
        if isinstance(up, _ast.Call) and node in up.args:
            fname = (up.func.id if isinstance(up.func, _ast.Name) else None)
            if fname in _PAYLOAD_INERT_CALLS:
                continue
            i = up.args.index(node)
            if fname in _PAYLOAD_DECLARING_CALLS:
                if len(up.args) > i + 1:
                    decl = _declared(up.args[i + 1])
                    if decl is None:
                        return None
                    keys |= decl
                continue
            if (fname in _PAYLOAD_KEYED_READERS and len(up.args) > i + 1
                    and _const_str(up.args[i + 1]) is not None):
                # `_payload_bool(payload, "key")`.
                keys.add(_const_str(up.args[i + 1]))
                continue
            callee = glb.get(fname) if fname else None
            if not callable(callee):
                return None
            sub = _payload_keys_of(callee, i, depth + 1, seen)
            if sub is None:
                return None
            keys |= sub
            continue
        if isinstance(up, _ast.keyword) and isinstance(parent.get(up), _ast.Call):
            call = parent[up]
            fname = (call.func.id if isinstance(call.func, _ast.Name) else None)
            callee = glb.get(fname) if fname else None
            if not callable(callee) or up.arg is None:
                return None
            sub = _payload_keys_of(callee, up.arg, depth + 1, seen)
            if sub is None:
                return None
            keys |= sub
            continue
        return None
    return frozenset(keys)


# Routing keys that are FLAGS: any spelling `_payload_bool` reads as false
# asks for nothing.
_AGENT_FLAG_PARAMS = frozenset({"carry_annotations"})


def _agent_enzyme_string_list(text: str) -> "list[str]":
    """Enzymes named in ONE string (a GET query has no lists): the whole
    string when it IS an enzyme — a custom enzyme's name may hold a comma,
    and `create-custom-enzyme` accepts it — else its comma-separated parts.
    Splitting first turned ``"Cus,1"`` into an unknown ``Cus`` (round-2
    hardening, 2026-09-25)."""
    whole = str(text).strip()
    if whole and _enzyme_resolve_one(whole) is not None:
        return [whole]
    return [part.strip() for part in whole.split(",") if part.strip()]


def _agent_routing_value_inert(value, key: "str | None" = None) -> bool:
    """A routing key sent as null, "", false or an empty list / object names
    no target and changes nothing — typed clients and LLM tool calls send
    optional fields that way, and refusing them on the key's presence alone
    broke ~120 write endpoints for those callers.

    A FLAG (`_AGENT_FLAG_PARAMS`) is also inert when it reads as false the way
    the handlers read it (`_payload_bool`): ``"false"``, ``"no"``, ``0`` —
    refusing those while accepting ``false`` rejected requests v1.2.71 served
    (round-2 hardening, 2026-09-25). A NAME is never coerced: a collection
    may be called ``"0"``."""
    if value is None or value is False or (
            isinstance(value, (str, list, tuple, dict)) and not value):
        return True
    return key in _AGENT_FLAG_PARAMS and _coerce_bool(value, name=key) is False


def _agent_unread_routing_keys(fn, payload) -> "list[str]":
    """The routing/selection keys in ``payload`` that handler ``fn`` provably
    never reads (empty when it reads them all, or when that is unknown)."""
    if not isinstance(payload, dict):
        return []
    accepted = _agent_payload_keys(fn)
    if accepted is None:
        return []
    patterns = [re.compile(a[len(_PAYLOAD_KEY_PATTERN):], re.DOTALL)
                for a in accepted if a.startswith(_PAYLOAD_KEY_PATTERN)]
    return sorted(str(k) for k, v in payload.items()
                  if k in _AGENT_DANGEROUS_PARAMS and k not in accepted
                  and not any(p.fullmatch(str(k)) for p in patterns)
                  and k != "force" and not _agent_routing_value_inert(v, k))


def _agent_reject_dangerous_unknowns(payload, allowed):
    """Fail loud (400) when ``payload`` carries a routing/selection param from
    `_AGENT_DANGEROUS_PARAMS` that this endpoint does NOT accept — the "silent
    ok:true while doing something else" footgun (agent-API feedback SC-D). Any
    OTHER unknown key stays soft (forward-compat — same policy as
    `_agent_ignored_keys`). ``allowed`` is the endpoint's recognised key-set
    (the same one it passes to `_agent_ignored_keys`). Returns ``(err, 400)``
    or None; call it EARLY, before any state change."""
    if not isinstance(payload, dict):
        return None
    ok = set(allowed) | {"force"}
    bad = sorted(str(k) for k, v in payload.items()
                 if k in _AGENT_DANGEROUS_PARAMS and k not in ok
                 and not _agent_routing_value_inert(v, k))
    if bad:
        keys = ", ".join(repr(k) for k in bad)
        return ({"error":
                  f"unrecognized routing/selection parameter(s) {keys} for "
                  "this endpoint — they would change WHERE or HOW the operation "
                  "applies, but this endpoint doesn't accept them (check the "
                  "spelling / the endpoint). Nothing was changed."}, 400)
    return None


def _agent_sanitize_qualifiers(raw):
    """Validate + sanitise a feature ``qualifiers`` object from an agent
    payload. Returns ``(cleaned_dict, error_msg)`` — `error_msg` is None on
    success, in which case `cleaned_dict` is safe to merge into a SeqFeature.

    ``None`` input → ``({}, None)`` (qualifiers are optional). Keys are
    sanitised labels; each value is coerced to a LIST of sanitised strings (a
    bare string becomes a 1-element list, matching GenBank's repeated-
    qualifier model). Caps at 64 keys × 32 values/key so a hostile or
    accidental blob can't bloat the record / `.gb` export. Lets an agent set
    arbitrary GenBank qualifiers (``gene``, ``product``, ``note``, …) the way
    the AddFeatureModal's fields + colour picker do."""
    if raw is None:
        return {}, None
    if not isinstance(raw, dict):
        return None, "'qualifiers' must be an object (key -> string/list)"
    if len(raw) > 64:
        return None, "too many qualifiers (max 64)"
    out: dict = {}
    for k, v in raw.items():
        key = _sanitize_label(str(k), max_len=50)
        if not key:
            continue
        # A qualifier NAME has an INSDC charset. Accepting anything a label
        # allows meant `/my qualifier` was stored happily and then silently
        # renamed to `/my_qualifier` by the GenBank exporter — the caller asked
        # for one name and the file carried another (audit 2026-09-22). Refuse
        # here, where the caller can still fix it, rather than rename later.
        legal = _insdc_qualifier_name(key)
        if legal != key:
            return None, (f"qualifier name {key!r} is not a legal GenBank "
                          f"qualifier (letters, digits, '_' and '-'; it would "
                          f"be written as {legal!r}) — rename it")
        if isinstance(v, (list, tuple)):
            vals = [_sanitize_note(str(x), max_len=2000) for x in list(v)[:32]]
        else:
            vals = [_sanitize_note(str(v), max_len=2000)]
        out[key] = [x for x in vals if x]
    return out, None


@_agent_endpoint("get-sequence")
def _h_get_sequence(app, payload):
    """Return DNA from `[start, end)`. Body:
    ``{start, end, bottom?, entry?, collection?}``.
    `bottom: true` returns the reverse-complement (5'→3' on the
    bottom strand). Wrap-aware: `end < start` is interpreted as a
    span that wraps the origin.

    Pass ``entry`` (a library entry name or id) to read that entry's bases
    WITHOUT loading it — a pure read, so it works under ``--read-only``
    while a GUI holds the lock. The response then names the `entry` and its
    `collection`. Topology comes from whichever record was read, so a wrap
    is refused on a linear entry exactly as on a linear canvas."""
    rec, basis, err = _agent_target_record(app, payload)
    if err is not None:
        return err
    if rec is None:
        return ({"error": "no plasmid loaded"}, 422)
    seq = str(rec.seq).upper()
    n   = len(seq)
    try:
        if "start" not in payload or "end" not in payload:
            raise KeyError("start/end")
        start = _coerce_int(payload["start"], name="start")
        end = _coerce_int(payload["end"], name="end")
    except (KeyError, ValueError, TypeError, OverflowError):
        return ({"error": "missing or invalid 'start'/'end'"}, 400)
    if isinstance(start, str):
        return ({"error": start}, 400)
    if isinstance(end, str):
        return ({"error": end}, 400)
    if not (0 <= start <= n) or not (0 <= end <= n):
        return ({"error": f"start/end out of range [0, {n}]"}, 400)
    if end >= start:
        sub = seq[start:end]
    elif not _record_is_circular(rec):
        # `end < start` means "wrap the origin", and a LINEAR molecule has no
        # origin to wrap. Answering it anyway returned bases that do not exist
        # as one contiguous span on that DNA.
        return ({"error": "end < start means an origin wrap, but this record "
                          "is linear — pass end >= start"}, 400)
    else:
        sub = seq[start:] + seq[:end]
    if _payload_bool(payload, "bottom", False):
        sub = _rc(sub)
    return _agent_stamp_basis({
        "ok":     True,
        "start":  start,
        "end":    end,
        "bottom": _payload_bool(payload, "bottom", False),
        "length": len(sub),
        "seq":    sub,
    }, basis)


@_agent_endpoint("eval-rna-structure")
def _h_eval_rna_structure(app, payload):
    """Free energy of a GIVEN secondary structure on a sequence — the third of
    the trio with ``fold-rna`` (find the MFE structure) and ``cofold-rna``
    (fold two strands together). Use it to score a structure you already have:
    a published hairpin, a terminator you designed, or `fold-rna`'s answer on
    a variant of the sequence it was folded from.

    Body: ``{sequence, structure}`` (aliases ``seq`` / ``dot_bracket``).
    `structure` is dot-bracket and must be the same length as `sequence`; DNA
    ``T`` is read as RNA ``U``. Returns ``{ok, dg, length}`` — `dg` in
    kcal/mol under the same Turner-2004 model `fold-rna` uses, so the two are
    directly comparable.

    Note this evaluates the structure it is GIVEN: a structure that is not the
    MFE one scores worse than `fold-rna`'s, which is the point. It is not a
    check that your structure is the most stable one.
    """
    seq = payload.get("sequence")
    if seq is None:
        seq = payload.get("seq")
    if not isinstance(seq, str):
        return ({"error": "missing or non-string 'sequence'"}, 400)
    structure = payload.get("structure")
    if structure is None:
        structure = payload.get("dot_bracket")
    if not isinstance(structure, str):
        return ({"error": "missing or non-string 'structure' "
                          "(dot-bracket, same length as the sequence)"}, 400)
    # Capped like `fold-rna`: the evaluator itself has no length limit, and an
    # endpoint that folds up to a cap but scores without one is a hole in the
    # same wall.
    if len(seq) > _RNA_FOLD_MAX_LEN:
        return ({"error": f"sequence too long ({len(seq)} > "
                          f"{_RNA_FOLD_MAX_LEN} nt cap)"}, 400)
    try:
        dg = _rna_eval_structure(seq, structure)
    except (ValueError, KeyError, IndexError) as exc:
        return ({"error": str(exc) or "invalid structure"}, 400)
    return {"ok": True, "dg": round(float(dg), 2), "length": len(structure)}


@_agent_endpoint("fold-rna")
def _h_fold_rna(app, payload):
    """Fold a sequence to its minimum-free-energy RNA secondary structure.
    Body: ``{sequence}`` (alias ``{seq}``). DNA ``T`` is read as RNA
    ``U``. Returns ``{ok, structure, dg, length}`` — `structure` is the
    dot-bracket MFE secondary structure and `dg` the free energy in
    kcal/mol. Pure-Python Turner-2004 nearest-neighbor model (no external
    dependency); inputs must be unambiguous A/C/G/U(T) and within the
    folding length cap, else 400 with the reason."""
    seq = payload.get("sequence")
    if seq is None:
        seq = payload.get("seq")
    if not isinstance(seq, str):
        return ({"error": "missing or non-string 'sequence'"}, 400)
    try:
        structure, dg = _rna_fold(seq)
    except ValueError as exc:
        return ({"error": str(exc)}, 400)
    return {
        "ok":        True,
        "structure": structure,
        "dg":        round(dg, 2),
        "length":    len(structure),
    }


@_agent_endpoint("cofold-rna")
def _h_cofold_rna(app, payload):
    """Bound-state heterodimer ΔG of two strands. Body: ``{seq_a, seq_b}``.
    Returns ``{ok, dg}`` — the free energy (kcal/mol) of strand B bound to
    strand A (e.g. a 16S anti-SD : mRNA hybrid; DNA ``T`` read as ``U``).
    Pure-Python Turner-2004 cofold (no external dependency); ambiguous /
    over-length input → 400 with the reason."""
    a = payload.get("seq_a")
    b = payload.get("seq_b")
    if not isinstance(a, str) or not isinstance(b, str):
        return ({"error": "missing or non-string 'seq_a' / 'seq_b'"}, 400)
    try:
        dg = _rna_cofold(a, b)
    except ValueError as exc:
        return ({"error": str(exc)}, 400)
    return {"ok": True, "dg": round(dg, 2)}


@_agent_endpoint("rbs-strength")
def _h_rbs_strength(app, payload):
    """Relative E. coli translation-initiation strength of a ribosome
    binding site. Body: ``{mrna, start}`` — `start` is the 0-based index of
    the start codon (DNA ``T`` read as ``U``). Returns ``{ok, dg_total,
    dg_mrna, dg_hybrid, spacing, rel_strength}``. `rel_strength` is RELATIVE
    (only ratios between RBSs are meaningful — a biophysically-grounded
    ranking score, not an absolute rate). Bad input → 400."""
    mrna = payload.get("mrna") or payload.get("sequence")   # SC-G alias
    if not isinstance(mrna, str):
        return ({"error": "missing or non-string 'mrna'"}, 400)
    if isinstance(payload.get("start"), bool):    # JSON true/false ≠ an index
        return ({"error": "'start' must be an integer, not a boolean"}, 400)
    try:
        start = int(payload["start"])
    except (KeyError, ValueError, TypeError, OverflowError):
        return ({"error": "missing or invalid 'start' (0-based int)"}, 400)
    try:
        result = _rbs_strength(mrna, start)
    except ValueError as exc:
        return ({"error": str(exc)}, 400)
    return {"ok": True, **result}


@_agent_endpoint("design-rbs")
def _h_design_rbs(app, payload):
    """Reverse-design a 5'UTR (Shine-Dalgarno + spacer) for a target
    relative RBS strength. Body: ``{cds, target}`` — `cds` begins with the
    start codon, `target` is a non-negative relative strength (on the
    `rbs-strength` scale); optional ``{upstream}`` (5' context). Returns
    ``{ok, utr, full, sd, spacing, rel_strength, dg_total,
    achievable_min, achievable_max, on_target}`` — the design closest to
    the target (nearest achievable + `on_target=false` if out of range).
    Runs ~80 fold/cofold evaluations, so it blocks for a few seconds. Bad
    input → 400."""
    cds = payload.get("cds") or payload.get("sequence")   # SC-G alias
    if not isinstance(cds, str):
        return ({"error": "missing or non-string 'cds'"}, 400)
    target = payload.get("target")
    if not isinstance(target, (int, float)) or isinstance(target, bool):
        return ({"error": "missing or invalid 'target' (non-negative number)"}, 400)
    kw = {}
    up = payload.get("upstream")
    if isinstance(up, str):
        kw["upstream"] = up
    try:
        result = _rbs_design(cds, target, **kw)
    except ValueError as exc:
        return ({"error": str(exc)}, 400)
    return {"ok": True, **result}


# Real bacterial operons carry a handful of genes; each gene triggers a
# multi-eval context-aware RBS design (~seconds of pure-Python folding), so an
# unbounded `genes` list is an authenticated-local CPU DoS (~20k minimal genes
# fit inside the 1 MiB body cap). Cap it like the sibling assembly endpoints
# (simulate-gibson ≤64, simulate-golden-gate ≤30); the endpoint is also
# heavy-classified (`_AGENT_HEAVY_ENDPOINTS`) so a burst can't pin every worker.
_ASSEMBLE_OPERON_MAX_GENES = 32


@_agent_endpoint("assemble-operon")
def _h_assemble_operon(app, payload):
    """Assemble a contiguous bacterial operon from CDSs, each RBS
    reverse-designed (context-aware) to its target relative strength.
    Body: ``{genes: [{cds, target_strength, name?}, ...]}`` + optional
    ``{promoter, terminator}`` (DNA). Returns ``{ok, sequence, layout,
    genes}`` — `sequence` is DNA; `layout` tiles it (promoter / rbs / cds /
    terminator); `genes` reports target / achieved rel_strength /
    on_target. A target unreachable in its assembled context yields the
    nearest achievable + on_target=false. Bad input → 400."""
    genes = payload.get("genes")
    if not isinstance(genes, list) or not genes:
        return ({"error": "missing or empty 'genes' list"}, 400)
    if len(genes) > _ASSEMBLE_OPERON_MAX_GENES:
        return ({"error": f"too many genes ({len(genes)}); cap is "
                 f"{_ASSEMBLE_OPERON_MAX_GENES}. Each gene runs a multi-eval "
                 f"RBS design — split the operon or assemble in stages."}, 400)
    kw = {}
    for key in ("promoter", "terminator"):
        val = payload.get(key)
        if isinstance(val, str):
            kw[key] = val
    try:
        result = _assemble_operon(genes, **kw)
    except (ValueError, TypeError) as exc:
        return ({"error": str(exc)}, 400)
    return {"ok": True, **result}


@_agent_endpoint("assemble-expression-cassette")
def _h_assemble_expression_cassette(app, payload):
    """Assemble a EUKARYOTIC (plant nuclear) transcription unit from
    positional parts — the nuclear counterpart to `assemble-operon`.

    Body: ``{promoter, cds}`` required, plus any of ``{utr5, intron,
    signal_peptide, ctag, terminator}``. Each part is a DNA string or
    ``{name, seq}``. Order is fixed:
    promoter - utr5 - intron - signal_peptide - cds - ctag - terminator.

    Options: ``{codon_table?, protein?, scrub_motifs?=true, enzyme?="BsaI",
    grammar?="moclo_plant", forbidden_motifs?, transl_table?, scrub_rounds?,
    gc_window?, gc_min?, gc_max?, repeat_min?, repeat_exclude?,
    check_splice?=true, dry_run?}``.

    Returns ``{ok, sequence, layout, frame, scrub, overhangs, repeats,
    homopolymers, stats, warnings, dry_run}``. ``layout`` TILES the sequence
    with no gap or overlap — the same contract `assemble-operon` guarantees —
    so ``sequence[start:end]`` is exactly that element.

    It answers the four things that make a eukaryotic TU different from an
    operon: **frame** across the signal-peptide→CDS→C-tag ORF (a part whose
    length is not a multiple of 3 frameshifts everything downstream — silent
    in a plasmid map, fatal in planta), **motif hygiene** by synonymous
    rewrite, **Type IIS scar compatibility** across the part chain, and
    **internal repeats**.

    **Scrubbing only ever touches the coding block**, and needs a
    translation: pass ``codon_table`` (a raw ``{codon: [aa, count]}`` usage
    dict, the shape `list-codon-tables` reports) plus either ``protein`` or a
    coding block whose length is a multiple of 3. Without them the scrub is
    SKIPPED with a warning rather than the sequence being silently rewritten
    against a guessed frame. A motif landing in a promoter or terminator — or
    straddling a junction where no codon swap can clear it — is reported as a
    residual, never edited, because those parts have no synonymous
    representation.

    Cryptic splice sites are SCORED against the trained plant PWMs, never
    regexed (GT and AG each occur every ~16 bp by chance, so a pattern match
    flags the whole CDS), and are reported rather than auto-edited. With no
    model loaded the check says so instead of returning an empty list that
    would read as clean.

    ``dry_run`` marks the result so a caller knows not to emit files; the
    assembly is pure either way. Bad input → 400."""
    if not isinstance(payload, dict):
        return ({"error": "body must be an object"}, 400)
    parts: dict = {}
    for key in _CASSETTE_ELEMENTS:
        val = payload.get(key)
        if val is None:
            continue
        # A bare string or a {name, seq} dict; the engine validates the bases
        # and raises ValueError, which becomes a 400 below. Anything else is
        # refused here so the error names the key.
        if not isinstance(val, (str, dict)):
            return ({"error": f"'{key}' must be a DNA string or a "
                              f"{{name, seq}} object"}, 400)
        parts[key] = val
    if "promoter" not in parts or "cds" not in parts:
        return ({"error": "'promoter' and 'cds' are required"}, 400)
    kw: dict = {}
    for key in ("enzyme", "grammar"):
        val = payload.get(key)
        if val is not None:
            if not isinstance(val, str):
                return ({"error": f"'{key}' must be a string"}, 400)
            kw[key] = val
    prot = payload.get("protein")
    if prot is not None:
        if not isinstance(prot, str):
            return ({"error": "'protein' must be a string"}, 400)
        kw["protein"] = prot
    for key in ("codon_table", "forbidden_motifs"):
        val = payload.get(key)
        if val is not None:
            if not isinstance(val, dict):
                return ({"error": f"'{key}' must be an object"}, 400)
            kw[key] = val
    for key in ("scrub_motifs", "check_splice", "dry_run"):
        if key in payload:
            flag = _coerce_bool(payload.get(key), name=key)
            if isinstance(flag, str):
                return ({"error": flag}, 400)
            kw[key] = flag
    for key in ("transl_table", "scrub_rounds", "gc_window", "repeat_min"):
        if key in payload:
            num = _coerce_int(payload.get(key), name=key)
            if isinstance(num, str):
                return ({"error": num}, 400)
            kw[key] = num
    # `scrub_rounds` bounds the rewrite loop; an unbounded one on a long CDS
    # is a worker pinned for minutes, and 0 would silently disable the scrub
    # the caller just asked for.
    if "scrub_rounds" in kw and not (1 <= kw["scrub_rounds"]
                                     <= _CASSETTE_SCRUB_ROUNDS * 5):
        return ({"error": f"'scrub_rounds' must be 1-"
                          f"{_CASSETTE_SCRUB_ROUNDS * 5}"}, 400)
    for key in ("gc_min", "gc_max"):
        if key in payload:
            val = payload.get(key)
            if isinstance(val, bool) or not isinstance(val, (int, float)):
                return ({"error": f"'{key}' must be a percentage number"}, 400)
            if not (0.0 <= float(val) <= 100.0):
                return ({"error": f"'{key}' is a percentage, so it must be "
                                  f"0-100"}, 400)
            kw[key] = float(val)
    raw_excl = payload.get("repeat_exclude")
    if raw_excl is not None:
        if not isinstance(raw_excl, (list, tuple)):
            return ({"error": "'repeat_exclude' must be a list of "
                              "[start, end] spans"}, 400)
        if len(raw_excl) > _SCAN_REPEATS_MAX_EXCLUDE:
            return ({"error": f"'repeat_exclude' has {len(raw_excl)} spans "
                              f"(max {_SCAN_REPEATS_MAX_EXCLUDE}) — every "
                              f"hit is tested against all of them"}, 400)
        spans: "list[tuple[int, int]]" = []
        for span in raw_excl:
            if not isinstance(span, (list, tuple)) or len(span) != 2 \
                    or any(isinstance(v, bool) for v in span):
                return ({"error": "each 'repeat_exclude' entry must be a "
                                  "[start, end] pair of numbers"}, 400)
            a = _coerce_int(span[0], name="repeat_exclude start")
            if isinstance(a, str):
                return ({"error": a}, 400)
            b = _coerce_int(span[1], name="repeat_exclude end")
            if isinstance(b, str):
                return ({"error": b}, 400)
            if not (0 <= a < b):
                return ({"error": f"'repeat_exclude' span [{a}, {b}] must be "
                                  f"a half-open range with start < end"}, 400)
            spans.append((a, b))
        kw["repeat_exclude"] = spans
    try:
        result = _assemble_expression_cassette(**parts, **kw)
    except (ValueError, TypeError) as exc:
        return ({"error": str(exc)}, 400)
    _log_event("cassette.assemble", bp=len(result.get("sequence") or ""),
               n_elements=len(result.get("layout") or ()), via="agent")
    return {"ok": True, **result,
            "ignored": _agent_ignored_keys(payload, set(_CASSETTE_ELEMENTS) | {
                "codon_table", "protein", "scrub_motifs", "enzyme", "grammar",
                "forbidden_motifs", "transl_table", "scrub_rounds",
                "gc_window", "gc_min", "gc_max", "repeat_min",
                "repeat_exclude", "check_splice", "dry_run"})}


_EXPORT_DNA_EXTS     = (".dna",)


_EXPORT_EMBL_EXTS    = (".embl",)


@_agent_endpoint("export-commercialsaas", write=True)
def _h_export_commercialsaas(app, payload):
    """Write the current record to `path` as CommercialSaaS `.dna`.
    Body: ``{path}``. Requires the loaded record to be in the active
    library (`.dna` writer keys off the library entry's id / sidecar);
    returns 422 otherwise. Splice mode (preserves all original packets
    + updated history) when a sidecar exists; from-scratch mode
    (sequence + features + notes + history only — cosmetic packets
    omitted) otherwise. Mirrors `action_export_commercialsaas`."""
    rec = getattr(app, "_current_record", None)
    if rec is None:
        return ({"error": "no plasmid loaded"}, 422)
    path = _sanitize_path(payload.get("path"))
    if path is None:
        return ({"error": "missing 'path'"}, 400)
    if (ext_err := _check_export_extension(
            path, _EXPORT_DNA_EXTS, "CommercialSaaS .dna")) is not None:
        return ({"error": ext_err}, 400)
    err = _check_agent_write_path(path)
    if err is not None:
        return ({"error": err}, 403)
    rec_id = getattr(rec, "id", "") or ""
    # Sweep #26: targeted clone via `_find_library_entry_by_id`.
    entry = _find_library_entry_by_id(rec_id) if rec_id else None
    if entry is None:
        return ({"error": (
            "loaded plasmid is not in the library; .dna export keys "
            "off the library entry's id / sidecar. Add to library "
            "first, or use export-genbank."
        )}, 422)
    try:
        out_path = _export_commercialsaas_dna(entry, path)
    except ValueError as exc:
        # A refusal (a block over what SpliceCraft can read back, text that
        # will not parse) is the same answer every time — 422, never a 5xx a
        # client retries (round-2 hardening, 2026-09-25).
        return ({"error": f"export refused: {_scrub_path(str(exc))}"}, 422)
    except OSError as exc:
        return ({"error": f"export failed: {_scrub_path(str(exc))}"}, 500)
    try:
        size = Path(out_path).stat().st_size
    except OSError:
        size = 0
    return {"ok": True, "path": str(out_path), "bytes": size}


@_agent_endpoint("export-embl", write=True)
def _h_export_embl(app, payload):
    """Write the current record to `path` as EMBL flatfile. Body: ``{path}``.
    EMBL is a near-equivalent of GenBank — same feature model, different
    text layout. Useful for tools that consume EMBL directly (ENA
    submissions, some annotation pipelines). Returns ``{ok, path, bp,
    features}``."""
    rec = getattr(app, "_current_record", None)
    if rec is None:
        return ({"error": "no plasmid loaded"}, 422)
    path = _sanitize_path(payload.get("path"))
    if path is None:
        return ({"error": "missing 'path'"}, 400)
    if (ext_err := _check_export_extension(
            path, _EXPORT_EMBL_EXTS, "EMBL")) is not None:
        return ({"error": ext_err}, 400)
    err = _check_agent_write_path(path)
    if err is not None:
        return ({"error": err}, 403)
    try:
        result = _export_embl_to_path(rec, path)
    except (OSError, ValueError) as exc:
        return ({"error": f"export failed: {_scrub_path(str(exc))}"}, 500)
    return {"ok": True, **result}


@_agent_endpoint("export-map-image", write=True)
def _h_export_map_image(app, payload):
    """Render the LOADED plasmid's circular map to `path` as PNG or SVG. Body:
    ``{path, format?, size?, transparent?, labels?, sites?}``. ``format`` ∈
    {"png","svg"} (inferred from the path extension when omitted). Fills the
    single-plasmid gap that `bulk-export-collection` (whole collection) left.
    Path is sanitised + symlink-refused like the other exporters; the write is
    atomic. Returns ``{ok, path, fmt, bp, features, bytes}``."""
    import splicecraft_mapimage as _mi
    rec = getattr(app, "_current_record", None)
    if rec is None:
        return ({"error": "no plasmid loaded"}, 422)
    path = _sanitize_path(payload.get("path"))
    if path is None:
        return ({"error": "missing 'path'"}, 400)
    fmt = str(payload.get("format") or path.suffix[1:] or "png").lower()
    if fmt not in _mi._MAP_EXPORT_FORMATS:
        return ({"error": f"unknown format {fmt!r}; "
                          f"choose one of {sorted(_mi._MAP_EXPORT_FORMATS)}"}, 400)
    if path.suffix.lower() != f".{fmt}":
        return ({"error": f"path extension must be .{fmt} for format {fmt!r}"},
                400)
    err = _check_agent_write_path(path)
    if err is not None:
        return ({"error": err}, 403)
    size = _coerce_int(payload.get("size", 1400), name="size")
    if isinstance(size, str):
        return ({"error": size}, 400)
    show_labels = _payload_bool(payload, "labels", True)
    show_sites = _payload_bool(payload, "sites", True)
    transparent = _payload_bool(payload, "transparent", False)
    title = str(getattr(rec, "_tui_display_name", None)
                or getattr(rec, "name", "") or "")
    try:
        sites = _mi._map_sites_from_record(rec) if show_sites else []
        result = _mi.export_plasmid_map(
            path, record=rec, fmt=fmt, title=title, sites=sites,
            size=int(size), transparent=transparent,
            show_labels=show_labels, show_sites=show_sites)
    except (OSError, ValueError) as exc:
        return ({"error": f"map export failed: {_scrub_path(str(exc))}"}, 500)
    return {"ok": True, **result}


@_agent_endpoint("list-library")
def _h_list_library(app, payload):
    """Plasmid library entries. Returns name, id, length (bp),
    n_features, topology, source for each. Subset of the on-disk JSON
    tuned for an agent's "what plasmids do I have" question.

    Body: ``{collection?}``. Pass ``collection`` to scope the listing to
    ONE collection's plasmids (``404`` if no such collection, ``400`` if
    blank); omit it for the full library across all collections. P1-7
    (agent-API feedback): pre-fix a ``collection`` arg was silently ignored
    and the full library returned — the SC-D footgun where the result
    looks scoped but isn't. The response echoes the resolved
    ``collection`` when scoped.

    Sweep #26 (2026-05-25): fixed projection bug. Pre-fix the handler
    read non-existent JSON fields (`sequence`, `features`, `topology`,
    `source_path`) and returned `{length: 0, n_features: 0, topology:
    "", source_path: ""}` for every entry — the on-disk schema uses
    `size`, `n_feats`, `source` and topology lives in the GenBank
    LOCUS line. Now projects the real fields and pulls topology out
    of the LOCUS line when available (defaults to "circular" — the
    overwhelming majority of library entries).
    """
    # P1-7: scope to a single collection when asked. Resolve the name the
    # same way `load-entry` does (`_normalize_collection_name` + exact
    # match on the readonly cache view, mirroring `_find_collection`) so
    # `{collection: "RUBYFIRE"}` behaves identically across endpoints.
    coll_in = payload.get("collection")
    scope: "str | None" = None
    if coll_in not in (None, ""):
        coll_name = _normalize_collection_name(coll_in)
        if coll_name is None:
            return ({"error": "invalid 'collection'"}, 400)
        col = next((c for c in _iter_collections_readonly()
                    if isinstance(c, dict) and c.get("name") == coll_name),
                   None)
        if col is None:
            return ({"error": f"no collection named {coll_name!r}"}, 404)
        # Read-only projection of the collection's own plasmid entries —
        # never mutate them (pitfall #17).
        source_entries: "list[dict]" = [
            e for e in (col.get("plasmids") or []) if isinstance(e, dict)
        ]
        scope = coll_name
    else:
        # Sweep #25 (2026-05-23): read-only iterator — pre-fix paid full
        # library deepcopy just to project six fields. Build the output
        # list from immutable reads.
        source_entries = _iter_library_readonly()

    out: list[dict] = []
    for e in source_entries:
        # Topology from the LOCUS line's topology FIELD (whole token, that
        # line only). Library entries omit explicit topology in the JSON, so
        # it comes from the embedded gb_text; default "circular" because
        # ~99% of stored entries are plasmids. This used to be
        # `"linear" in gb_text[:200].lower()`, which also read the entry's
        # own NAME and its DEFINITION — an entry called `pLinear2` reported
        # itself linear to every agent caller.
        topology = _topology_from_gb_text(e.get("gb_text") or "")
        out.append({
            "name":        e.get("name", ""),
            "id":          e.get("id", ""),
            "length":      int(e.get("size") or 0),
            "n_features":  int(e.get("n_feats") or 0),
            "topology":    topology,
            "source":      e.get("source", "") or "",
        })
    result = {"library": out, "count": len(out)}
    if scope is not None:
        result["collection"] = scope
    return result


@_agent_endpoint("list-collections")
def _h_list_collections(app, payload):
    """Plasmid collection buckets. Returns name + plasmid count for
    each collection, and which one is currently active."""
    # Sweep #25 (2026-05-23): read-only iterator — pre-fix paid full
    # ~160 MB collections.json deepcopy just to project name +
    # n_plasmids per collection.
    cols = _iter_collections_readonly()
    active = _get_active_collection_name()
    return {
        "active": active,
        "collections": [
            {"name": c.get("name", ""),
             "n_plasmids": len(c.get("plasmids", []) or [])}
            for c in cols
        ],
    }


@_agent_endpoint("search-library")
def _h_search_library(app, payload):
    """Cross-collection plasmid name search. Body: ``{query?: str,
    limit?: int}``. Empty `query` returns the first `limit` plasmids
    across all collections (default `limit` = 200, capped at 1000).
    Each match is ``{collection, name, id, size, status, n_feats}``.

    Use `set-active-collection` + `load-entry` (or the GUI
    equivalent) to actually load a hit. The fuzzy matcher is the
    same one the library panel's in-collection search uses, so a
    query of `puc` matches `pUC19`."""
    query = payload.get("query")
    if query is not None and not isinstance(query, str):
        return ({"error": "'query' must be a string"}, 400)
    # Cap query length to 200 chars so an agent's runaway prompt
    # can't pin the fuzzy matcher (audit hardening 2026-05-14).
    if query is not None and len(query) > 200:
        return ({"error": "'query' exceeds 200-char cap"}, 400)
    raw_limit = payload.get("limit", 200)
    limit = _coerce_int(raw_limit, name="limit")
    if isinstance(limit, str):
        return ({"error": limit}, 400)
    limit = max(1, min(1000, limit))
    matches = _search_collections_library(query or "", limit=limit)
    return {"matches": matches, "count": len(matches)}


@_agent_endpoint("list-plasmidsaurus-members")
def _h_list_plasmidsaurus_members(app, payload):
    """List the GenBank-format members of a Plasmidsaurus result
    zip. Body: ``{path}``. Returns ``{members: [{name, size}, ...]}``.

    Cap-protected — zips above `_PLASMIDSAURUS_ZIP_MAX_BYTES`
    (500 MB), members above `_PLASMIDSAURUS_MEMBER_MAX_BYTES` and
    listings beyond `_PLASMIDSAURUS_MAX_MEMBERS` are refused or
    skipped to keep the picker snappy and resistant to malformed
    archives. Symlinks at the path are rejected via
    `_safe_file_size_check` upstream.

    Read-only — does not extract or align anything; the agent uses
    the returned member name with `align-plasmidsaurus-zip` to run
    the actual alignment.
    """
    raw_path = payload.get("path")
    if not isinstance(raw_path, str) or not raw_path:
        return ({"error": "missing 'path'"}, 400)
    path = _sanitize_path(raw_path)
    if path is None:
        return ({"error": "could not sanitize 'path'"}, 400)
    # Sweep #26 (2026-05-23): defense-in-depth ancestor symlink walk.
    # Pre-sweep an attacker-placed symlink at any parent (e.g.
    # `~/Documents` → `/etc`) was silently followed by the
    # downstream `os.open`.
    anc_err = _check_agent_read_path_ancestors(path)
    if anc_err is not None:
        _log.warning("agent list-plasmidsaurus-members: %s", anc_err)
        return ({"error": "zip rejected (see splicecraft log)"}, 400)
    # Sweep #25 (2026-05-23): collapse path-shape errors to a uniform
    # 400 so the differentiated error responses don't act as a
    # filesystem-state oracle (pre-fix an unauthenticated caller
    # could probe arbitrary paths via "not found" / "could not open
    # zip" / "zip too large" responses). Logs still carry detail.
    ok, reason = _safe_file_size_check(
        path, _PLASMIDSAURUS_ZIP_MAX_BYTES, "Plasmidsaurus zip",
    )
    if not ok:
        _log.warning("agent list-plasmidsaurus-members: rejected (%s): %s",
                     reason or "unsafe", path)
        return ({"error": "zip rejected (see splicecraft log)"}, 400)
    try:
        members = _list_gbk_members_in_zip(path)
    except (ValueError, OSError) as exc:
        _log.warning(
            "agent list-plasmidsaurus-members: walk failed (%s)", exc,
        )
        return ({"error": "zip rejected (see splicecraft log)"}, 400)
    return {"ok": True, "path": str(path),
            "members": members, "count": len(members)}


@_agent_endpoint("lint-synthesis")
def _h_lint_synthesis(app, payload):
    """Synthesis / assembly-readiness pre-flight for a construct — the "is it
    safe to order + assemble?" check. Body:
    ``{sequence | id | name, circular?=true, expect_cds?=false,
        forbidden_enzymes?: [str], acceptor_enzymes?: [str]}``.

    Resolves the sequence from a bare ``sequence`` OR a saved library entry
    (``id``/``name`` — its stored topology sets ``circular`` unless you pass
    ``circular`` explicitly). Scans for internal Type IIS sites (Golden Gate /
    MoClo assembly killers → errors), extreme overall + windowed GC, long
    homopolymer runs, tandem repeats, degenerate bases, and — with
    ``expect_cds`` — a clean full-length ORF. Returns ``{ok, score, warnings,
    stats}`` where ``score`` is 0-100 (100 = clean) and each ``warnings`` entry
    is ``{level, kind, message, start?, end?}``. Read-only.

    ``acceptor_enzymes`` is for a VECTOR rather than a part: an acceptor is
    supposed to carry the assembly enzyme's sites — exactly two of them — so
    the enzymes named there are checked for a count of 2 instead of for
    absence. Pass a grammar's own enzymes as ``forbidden_enzymes`` and you get
    the opposite of what you meant: a working α1 acceptor scores 20/100 and a
    4-site one 0/100, which is literally correct and backwards in intent
    (field report 2026-11-08). For the full answer on a vector — which
    fragment is the stuffer, what overhangs it presents, and which surplus
    fragment competes with a real part at a junction — use
    ``check-acceptor-vector``."""
    if "enzymes" in payload and "forbidden_enzymes" not in payload:
        # The parameter is `forbidden_enzymes`; `enzymes` was silently
        # ignored and the lint answered score 100 with no warning — a clean
        # bill of health for sites nobody checked (audit 2026-09-22).
        return ({"error": "lint-synthesis takes 'forbidden_enzymes', not "
                          "'enzymes' — nothing was checked"}, 400)
    circular = _payload_bool(payload, "circular", True)
    raw_seq = payload.get("sequence")
    if isinstance(raw_seq, str) and raw_seq.strip():
        seq, e = _sanitize_bases(raw_seq)
        if e:
            return ({"error": f"'sequence' rejected: {e}"}, 400)
    else:
        key = _sanitize_label(payload.get("id") or payload.get("name"),
                              max_len=200)
        if not key:
            return ({"error": "provide 'sequence', or 'id'/'name' of a saved "
                              "library entry to lint"}, 400)
        entry = (_find_library_entry_by_id(key)
                 or _find_library_entry_by_name(key))
        if entry is None:
            return ({"error": f"no library entry named {key!r}"}, 404)
        try:
            rec = _gb_text_to_record(entry.get("gb_text") or "")
        except Exception as exc:
            return ({"error":
                      f"couldn't parse {key!r}: {_scrub_path(str(exc))}"}, 500)
        seq = str(getattr(rec, "seq", "") or "")
        if "circular" not in payload:
            circular = (rec.annotations.get("topology") or "").lower() != "linear"
    if not seq:
        return ({"error": "sequence is empty"}, 422)
    if len(seq) > _PAIRWISE_MAX_LEN:
        return ({"error": f"sequence exceeds {_PAIRWISE_MAX_LEN:,} bp cap"}, 413)
    kwargs: dict = {}
    fenz = payload.get("forbidden_enzymes")
    if fenz is not None:
        if not isinstance(fenz, list) or not all(isinstance(x, str) and x
                                                  for x in fenz):
            return ({"error":
                      "'forbidden_enzymes' must be a list of enzyme names"}, 400)
        if len(fenz) > 32:
            return ({"error": "'forbidden_enzymes' too long (max 32)"}, 400)
        # Fail loud on an unknown/typo'd enzyme: a synthesis-SAFETY check must
        # never silently skip a site it was asked to scan for (a clean score
        # would be false confidence).
        catalog = _state._all_enzymes_hook()
        unknown = [x for x in fenz if x not in catalog]
        if unknown:
            return ({"error":
                      f"unknown enzyme(s) in 'forbidden_enzymes': {unknown[:8]}"},
                    400)
        kwargs["forbidden_enzymes"] = tuple(fenz)
    aenz = payload.get("acceptor_enzymes")
    if aenz is not None:
        if not isinstance(aenz, list) or not all(isinstance(x, str) and x
                                                  for x in aenz):
            return ({"error":
                      "'acceptor_enzymes' must be a list of enzyme names"}, 400)
        if len(aenz) > 32:
            return ({"error": "'acceptor_enzymes' too long (max 32)"}, 400)
        # Same fail-loud rule as `forbidden_enzymes`: an expectation that was
        # never evaluated must not come back as a clean score.
        catalog = _state._all_enzymes_hook()
        unknown = [x for x in aenz if x not in catalog]
        if unknown:
            return ({"error":
                      f"unknown enzyme(s) in 'acceptor_enzymes': {unknown[:8]}"},
                    400)
        kwargs["acceptor_enzymes"] = tuple(aenz)
    try:
        result = _synthesis_lint(seq, circular=circular,
                                 expect_cds=_payload_bool(payload, "expect_cds", False),
                                 **kwargs)
    except Exception as exc:
        _log.exception("agent lint-synthesis: lint failed")
        return ({"error": f"lint failed: {_scrub_path(str(exc))}"}, 500)
    return {"ok": True, **result,
            "ignored": _agent_ignored_keys(payload, {
                "sequence", "id", "name", "circular", "expect_cds",
                "forbidden_enzymes", "acceptor_enzymes"})}


@_agent_endpoint("find-orfs")
def _h_find_orfs(app, payload):
    """Six-frame ORF scan over the loaded record. Body:
    ``{min_aa?: int, include_alt_starts?: bool, entry?, collection?}``.
    ``entry`` scans a library entry instead of the canvas, without loading
    it (see `get-sequence`). Defaults: 30 aa,
    ATG only. The length cutoff is in AMINO ACIDS (`min_aa`); `min_length` /
    `min_bp` are rejected (400) so a bp-vs-aa unit mix-up can't silently return
    a default-length result. Returns
    ``{orfs: [{start, end, strand, length_aa, aa_seq}, ...]}``
    sorted by length descending. ORFs that cross the origin on a
    circular plasmid are reported with `end < start` — the same
    wrap-feature convention used elsewhere."""
    rec, basis, err = _agent_target_record(app, payload)
    if err is not None:
        return err
    if rec is None:
        return ({"error": "no plasmid loaded"}, 422)
    # find-orfs filters by AMINO-ACID length (`min_aa`). `min_length` / `min_bp`
    # are the natural-but-wrong guesses — `list-restriction-sites` uses
    # `min_length` in BASE PAIRS, so an agent reusing that key here would have
    # it silently dropped (read endpoints don't echo `ignored`) and get a
    # default-30 ORF set that LOOKS authoritative — the SC-D / SC-G footgun the
    # agent-API feedback flags as most dangerous. Fail loud so the caller fixes
    # both the key AND the aa-vs-bp unit, rather than trusting a wrong answer.
    for _wrong in ("min_length", "min_bp", "min_len"):
        if _wrong in payload:
            return ({"error":
                      f"unknown parameter {_wrong!r}; find-orfs filters by "
                      f"amino-acid length — use 'min_aa' (amino acids, "
                      f"default 30). Note: ORF length here is in aa, not bp."},
                    400)
    min_aa = _coerce_int(payload.get("min_aa", 30), name="min_aa")
    if isinstance(min_aa, str):
        return ({"error": min_aa}, 400)
    if min_aa < 1:
        return ({"error": "'min_aa' must be ≥ 1"}, 400)
    alt = _payload_bool(payload, "include_alt_starts", False)
    seq = str(rec.seq) if rec.seq is not None else ""
    if not seq:
        return _agent_stamp_basis({"orfs": [], "count": 0}, basis)
    # `_record_is_circular`, not `== "circular"`: a record with NO topology
    # annotation (a LOCUS line the writer left blank, most .dna imports) is a
    # plasmid by default everywhere else in the app — the map already draws it
    # circular. The equality test called it linear, so the map showed a site
    # across the origin that this endpoint answered `count: 0` for (audit
    # 2026-09-22).
    is_circular = _record_is_circular(rec)
    orfs = _find_orfs(
        seq,
        min_aa=min_aa,
        include_alt_starts=alt,
        circular=is_circular,
    )
    return _agent_stamp_basis({"orfs": orfs, "count": len(orfs)}, basis)


@_agent_endpoint("list-cas-variants")
def _h_list_cas_variants(app, payload):
    """The Cas nucleases ``design-guides`` supports. Returns
    ``{variants: [{key, label, pam, pam_side, guide_len, cut_offsets, notes},
    ...]}``.

    Three distinct PAM GEOMETRIES rather than a long catalogue of near
    duplicates — a short 3' PAM, a long degenerate 3' PAM, and a 5' PAM with a
    staggered cut. Use `key` as the ``variant`` argument elsewhere."""
    return {"variants": [
        {"key": k, "label": v["label"], "pam": v["pam"],
         "pam_side": v["pam_side"], "guide_len": v["guide_len"],
         "cut_offsets": list(v["cut_offsets"]), "notes": v["notes"]}
        for k, v in _CAS_VARIANTS.items()
    ]}


def _crispr_target_sequence(app, payload):
    """Resolve the sequence to scan: an explicit ``sequence``, or the loaded
    plasmid when none is given.

    Returns ``(seq, is_circular, err_tuple)``. A raw ``sequence`` is treated as
    LINEAR unless ``circular`` says otherwise, because a pasted exon is the
    common case and silently wrapping it would invent guides across a junction
    that does not exist.
    """
    raw = payload.get("sequence")
    if raw is not None:
        seq, err = _sanitize_bases(raw)
        if err:
            return ("", False, ({"error": err}, 400))
        if not seq:
            return ("", False, ({"error": "'sequence' is empty"}, 400))
        return (seq, _payload_bool(payload, "circular", False), None)
    rec = getattr(app, "_current_record", None)
    if rec is None:
        return ("", False, ({"error": "no plasmid loaded and no 'sequence' "
                                      "given"}, 422))
    seq = str(rec.seq) if rec.seq is not None else ""
    if not seq:
        return ("", False, ({"error": "loaded plasmid has no sequence"}, 422))
    circ = _record_is_circular(rec)
    return (seq, _payload_bool(payload, "circular", circ), None)


@_agent_endpoint("design-guides")
def _h_design_guides(app, payload):
    """CRISPR guide design over the loaded plasmid or a supplied sequence.

    Body: ``{sequence?, circular?, variant?: "spcas9"|"sacas9"|"lbcas12a",
    region?: [start, end], u6_driven?: bool, offtarget?: bool|str,
    max_mismatch?: int, limit?: int}``.

    Returns ``{variant, label, circular, n_found, guides: [...], truncated,
    offtarget_searched_bp}``. Each guide carries its forward-frame coordinates,
    strand, cut site, a `score` block of NAMED flags (not a fabricated
    efficiency number) and, when off-target search ran, `offtargets`.

    **`offtarget_searched_bp` is the honest scope of any off-target claim.**
    `offtarget: true` searches the target sequence itself; pass a SEQUENCE
    string to search something else (a host genome you hold). Omit it and no
    off-target claim is made at all — `offtarget_searched_bp` is then 0, so a
    caller cannot read silence as "clean". There is no genome-wide prediction
    here and none is implied; see `splicecraft_crispr`'s module docstring.
    """
    seq, circ, err = _crispr_target_sequence(app, payload)
    if err:
        return err
    variant = payload.get("variant", "spcas9")
    try:
        _cas_variant(variant)
    except ValueError as exc:
        return ({"error": str(exc)}, 400)

    region = payload.get("region")
    if region is not None:
        if (not isinstance(region, (list, tuple))) or len(region) != 2:
            return ({"error": "'region' must be [start, end] (0-based, "
                              "half-open)"}, 400)
        raw_lo = _coerce_int(region[0], name="region[0]")
        if isinstance(raw_lo, str):
            return ({"error": raw_lo}, 400)
        raw_hi = _coerce_int(region[1], name="region[1]")
        if isinstance(raw_hi, str):
            return ({"error": raw_hi}, 400)
        lo, hi = int(raw_lo), int(raw_hi)
        if lo < 0 or hi < 0 or lo > len(seq) or hi > len(seq):
            return ({"error": f"'region' out of range for a {len(seq)} bp "
                              f"sequence"}, 400)
        if lo == hi:
            return ({"error": "'region' is empty (start == end)"}, 400)
        region = (lo, hi)

    limit = _coerce_int(payload.get("limit", 50), name="limit")
    if isinstance(limit, str):
        return ({"error": limit}, 400)
    if limit < 1:
        return ({"error": "'limit' must be >= 1"}, 400)
    mm = _coerce_int(payload.get("max_mismatch", 4), name="max_mismatch")
    if isinstance(mm, str):
        return ({"error": mm}, 400)
    if not (0 <= mm <= 10):
        return ({"error": "'max_mismatch' must be 0-10"}, 400)

    ot = payload.get("offtarget")
    ot_seq = None
    if isinstance(ot, str) and ot.strip():
        cleaned, ot_err = _sanitize_bases(ot)
        if ot_err:
            return ({"error": f"'offtarget': {ot_err}"}, 400)
        ot_seq = cleaned
    elif ot is True:
        ot_seq = seq
    try:
        return _design_guides(
            seq, variant=variant, circular=circ,
            u6_driven=_payload_bool(payload, "u6_driven", True),
            region=region, offtarget_in=ot_seq, max_mismatch=mm,
            limit=limit,
        )
    except ValueError as exc:
        return ({"error": str(exc)}, 400)


@_agent_endpoint("score-guide")
def _h_score_guide(app, payload):
    """Triage a spacer you already have. Body:
    ``{guide: str, u6_driven?: bool}``.

    Returns ``{guide, gc_pct, homopolymer, self_complement, starts_with_g,
    flags, tier}``. `flags` names the mechanism behind each concern (a Pol III
    terminator truncates the transcript; a homopolymer slips in synthesis) —
    deliberately NOT an efficiency score, because a number that looks like one
    and is not would be worse than no number."""
    guide, err = _sanitize_bases(payload.get("guide"), max_len=200)
    if err:
        return ({"error": f"'guide': {err}"}, 400)
    if not guide:
        return ({"error": "'guide' is required"}, 400)
    out = _score_guide(guide, u6_driven=_payload_bool(payload, "u6_driven", True))
    out["guide"] = guide
    return out


@_agent_endpoint("guide-offtargets")
def _h_guide_offtargets(app, payload):
    """Mismatch-tolerant search for a spacer in a sequence. Body:
    ``{guide: str, sequence?, circular?, variant?, max_mismatch?: int,
    require_pam?: bool}``; `sequence` defaults to the loaded plasmid.

    Returns ``{searched_bp, max_mismatch, require_pam, hits, truncated}``.
    `searched_bp` bounds the claim — this searches WHAT YOU GAVE IT, never a
    genome. `seed_mismatches` counts mismatches in the PAM-proximal bases,
    where Cas9 tolerates them least, and hits are ordered most-dangerous
    first."""
    guide, err = _sanitize_bases(payload.get("guide"), max_len=200)
    if err:
        return ({"error": f"'guide': {err}"}, 400)
    if not guide:
        return ({"error": "'guide' is required"}, 400)
    seq, circ, serr = _crispr_target_sequence(app, payload)
    if serr:
        return serr
    variant = payload.get("variant", "spcas9")
    try:
        _cas_variant(variant)
    except ValueError as exc:
        return ({"error": str(exc)}, 400)
    mm = _coerce_int(payload.get("max_mismatch", 4), name="max_mismatch")
    if isinstance(mm, str):
        return ({"error": mm}, 400)
    if not (0 <= mm <= 10):
        return ({"error": "'max_mismatch' must be 0-10"}, 400)
    return _guide_offtargets(
        guide, seq, variant=variant, circular=circ, max_mismatch=mm,
        require_pam=_payload_bool(payload, "require_pam", True),
    )


@_agent_endpoint("guide-cloning-oligos")
def _h_guide_cloning_oligos(app, payload):
    """The annealed oligo pair that clones a spacer into a Type IIS guide
    vector. Body:
    ``{guide: str, overhang_top?, overhang_bottom?, add_g?: bool}``.

    Returns ``{top, bottom, duplex, guide, added_g, overhang_top,
    overhang_bottom}``. Body may override ``overhang_top`` / ``overhang_bottom``
    (defaults are the BbsI pair from the pX330 / pSpCas9(BB) family most lab
    guide vectors descend from; a BsmBI lentiCRISPR backbone wants different
    ones).

    The bottom oligo carries the complement of the transcription-start G as
    well as of the spacer, so both oligos come out the same length and anneal
    with no gap — writing it as `AAAC + rc(guide)` is the classic error.
    `added_g` reports whether that G was added (a guide already starting with G
    supplies its own)."""
    guide, err = _sanitize_bases(payload.get("guide"), max_len=200)
    if err:
        return ({"error": f"'guide': {err}"}, 400)
    if not guide:
        return ({"error": "'guide' is required"}, 400)
    kw = {}
    for key in ("overhang_top", "overhang_bottom"):
        if key in payload:
            val, verr = _sanitize_bases(payload.get(key), max_len=40)
            if verr:
                return ({"error": f"{key!r}: {verr}"}, 400)
            kw[key] = val
    try:
        return _guide_cloning_oligos(
            guide, add_g=_payload_bool(payload, "add_g", True), **kw)
    except ValueError as exc:
        return ({"error": str(exc)}, 400)


@_agent_endpoint("analyse-cds")
def _h_analyse_cds(app, payload):
    """Read the codon usage of an EXISTING CDS — the read half of
    ``optimize-protein``, which until now only wrote.

    Body: ``{sequence | id | name, feature?, taxid?, transl_table?,
    rare_w?, ramp_codons?}``. Pass a bare coding ``sequence``, or name a saved
    plasmid with ``id`` / ``name`` plus the CDS ``feature`` label (omit
    ``feature`` and the record's only CDS is used). ``taxid`` picks the codon
    table; the active table is used otherwise, falling back to E. coli K12.

    Returns ``{ok, source, cds_label, length_bp, n_codons, gc, gc3, cai,
    rare_pct, n_rare, tandem_rare_runs, worst_window, ramp, table, warnings}``.

      * ``cai`` is computed by the SAME function ``optimize-protein`` reports,
        against the same table, so the two can be compared directly.
      * ``rare_pct`` counts codons whose relative adaptiveness is below
        ``rare_w`` (default 0.2, echoed in the response — it is a convention,
        not a derived constant).
      * ``tandem_rare_runs`` lists consecutive rare codons, which stall a
        ribosome far more than the same codons scattered; a run is where the
        cost actually lands, and a percentage alone hides them.
      * ``worst_window`` is the lowest-CAI stretch, so a locally terrible
        region inside a healthy average is visible.
      * ``ramp`` reports the 5' end separately — a deliberately slow
        translational ramp there is normal, and averaging it into the whole
        gene flags healthy designs and hides unhealthy bodies.

    Read-only. Nothing about the sequence is changed or saved."""
    warnings: "list[str]" = []
    cds_feat = None
    tt_source = "request"
    raw_seq = payload.get("sequence")
    cds_label = None
    if isinstance(raw_seq, str) and raw_seq.strip():
        dna, err = _sanitize_bases(raw_seq)
        if err:
            return ({"error": f"'sequence' rejected: {err}"}, 400)
        source = "sequence"
    else:
        key = _sanitize_label(payload.get("id") or payload.get("name"),
                              max_len=200)
        if not key:
            return ({"error": "provide 'sequence' (a CDS) or 'id' / 'name' "
                              "naming a saved plasmid"}, 400)
        entry = (_find_library_entry_by_id(key)
                 or _find_library_entry_by_name(key))
        if entry is None:
            return ({"error": f"no library entry named {key!r}"}, 404)
        try:
            rec = _gb_text_to_record(entry.get("gb_text") or "")
        except Exception as exc:
            return ({"error": f"couldn't parse {key!r}: "
                              f"{_scrub_path(str(exc))}"}, 500)
        seq = str(getattr(rec, "seq", "") or "")
        total = len(seq)
        circular = _record_is_circular(rec)
        want = _sanitize_label(payload.get("feature"), max_len=200)
        cands = []
        for feat in (getattr(rec, "features", []) or []):
            if str(getattr(feat, "type", "")).upper() != "CDS":
                continue
            lbl = _feat_label(feat) or ""
            if want and want.lower() not in lbl.lower():
                continue
            b = _feat_bounds(feat, total, circular=circular)
            if b is None:
                continue
            cands.append((lbl, b, feat))
        if not cands:
            return ({"error": (f"no CDS feature matching {want!r} on {key!r}"
                               if want else
                               f"no CDS feature on {key!r}")}, 404)
        if len(cands) > 1:
            return ({"error": f"{len(cands)} CDS features match — pass "
                              f"'feature' to pick one: "
                              f"{sorted(c[0] or '(unlabelled)' for c in cands)}"},
                    400)
        cds_label, (fs, fe, fstrand), cds_feat = cands[0]
        # ── Exons, not the outer span ────────────────────────────────
        # A SPLICED CDS read as one contiguous block runs straight through
        # its introns: every codon after the first intron is out of frame and
        # the GC3 / CAI / rare-codon numbers are then confidently wrong for a
        # gene the caller believes was measured. Reconstruct the coding
        # sequence from the exons instead.
        #
        # The wrap-vs-splice test is the SAME one `_agent_transcript_feature_dicts`
        # uses — an origin-WRAPPING feature is also a two-part compound
        # location (sacred invariant #9), and reading its parts as exons would
        # invent an intron spanning the backbone. `e >= s` means `_feat_bounds`
        # did not already resolve the location as a wrap.
        # The spans come from `_feature_traversal`, the reader every CDS
        # consumer shares: DECLARED part order is reading order, so a spliced
        # gene whose transcript crosses bp 0 reads exon 1 first — `sort()`ing
        # the exons here scored a rotated, frame-shifted sequence for it
        # (audit 2026-09-22) — while the legacy two-part origin wrap is still
        # read by shape.
        trav = _feature_traversal(getattr(cds_feat, "location", None),
                                  len(seq), circular=circular)
        exons: "list[tuple[int, int]]" = list(trav[2]) if trav else []
        if len(exons) > 1:
            dna = "".join(seq[a:b] for a, b in exons)
            span = _feat_len(fs, fe, len(seq)) if fe != fs else len(dna)
            if len(dna) != span:
                warnings.append(
                    f"spliced CDS — {len(exons)} exons joined "
                    f"({len(dna)} bp); the {span - len(dna)} bp of "
                    f"intron between them are not counted")
        else:
            dna = (seq[fs:fe] if fe >= fs else seq[fs:] + seq[:fe])
        if (fstrand or 1) < 0:
            dna = _rc(dna)
        # ── /codon_start ─────────────────────────────────────────────
        # A CDS whose coding frame begins 1 or 2 bases into the feature (a
        # partial 5' end) reads in the WRONG FRAME otherwise — every codon,
        # and so every number in the answer, shifted by one base.
        cs_quals = getattr(cds_feat, "qualifiers", None) or {}
        cs_raw = (cs_quals.get("codon_start") or ["1"])[0]
        try:
            codon_start = int(str(cs_raw).strip())
        except (TypeError, ValueError):
            codon_start = 1
        if codon_start in (2, 3):
            dna = dna[codon_start - 1:]
            warnings.append(
                f"/codon_start={codon_start} — the first {codon_start - 1} "
                f"base(s) are outside the reading frame and were trimmed")
        source = f"{key}:{cds_label or 'CDS'}"

    if len(dna) < 3:
        return ({"error": "sequence is shorter than one codon"}, 422)
    if len(dna) % 3:
        warnings.append(f"length {len(dna)} is not a multiple of 3 — the "
                        f"trailing {len(dna) % 3} base(s) are ignored")

    # ── codon table ──────────────────────────────────────────────────
    taxid = _sanitize_label(payload.get("taxid"), max_len=40)
    if not taxid:
        taxid = str(_get_setting("active_codon_table", "") or "").strip()
    table = _codon_tables_get(taxid) if taxid else None
    if table is None:
        if taxid:
            return ({"error": f"no codon table with taxid {taxid!r}; call "
                              f"list-codon-tables"}, 404)
        tables = _codon_tables_load()
        table = tables[0] if tables else None
        if table is None:
            return ({"error": "no codon tables installed; call "
                              "add-codon-table"}, 422)
        warnings.append(f"no active codon table set — used "
                        f"{table.get('name') or table.get('taxid')}")
    raw = table.get("codons") or table.get("raw") or {}
    if not raw:
        return ({"error": f"codon table {table.get('name')!r} has no usage "
                          f"data"}, 422)
    tt = payload.get("transl_table")
    if tt is not None:
        tt = _coerce_int(tt, name="transl_table")
        if isinstance(tt, str):
            return ({"error": tt}, 400)
    elif cds_feat is not None:
        # The CDS's OWN /transl_table, as every other CDS reader honours:
        # ignoring it read a mitochondrial / ciliate gene's reassigned codons
        # as stops and dropped them from scoring — a perfect CAI for an
        # unadapted gene (audit 2026-09-22).
        _tq = (getattr(cds_feat, "qualifiers", None) or {}).get("transl_table")
        _tv = _tq[0] if isinstance(_tq, (list, tuple)) and _tq else _tq
        _ti = _coerce_int(_tv, name="transl_table") if _tv not in (None, "") else None
        if isinstance(_ti, int) and not isinstance(_ti, bool) and _ti > 0:
            tt = _ti
            tt_source = "feature"

    rare_w = _coerce_float(payload.get("rare_w", _CODON_RARE_W),
                           name="rare_w")
    if isinstance(rare_w, str):
        return ({"error": rare_w}, 400)
    if not (0.0 < rare_w <= 1.0):
        return ({"error": "'rare_w' must be in (0, 1]"}, 400)
    ramp_n = _coerce_int(payload.get("ramp_codons", _CODON_RAMP_CODONS),
                         name="ramp_codons")
    if isinstance(ramp_n, str):
        return ({"error": ramp_n}, 400)
    if ramp_n < 0:
        return ({"error": "'ramp_codons' must be >= 0"}, 400)

    try:
        weights = _codon_relative_adaptiveness(dna, raw, transl_table=tt)
        cai = _codon_cai(dna, raw, transl_table=tt)
    except Exception as exc:
        _log.exception("analyse-cds: codon scoring failed")
        return ({"error": f"codon analysis failed: "
                          f"{_scrub_path(str(exc))}"}, 500)

    rare = [w for w in weights if w["w"] < rare_w]
    # Tandem runs — consecutive CONTRIBUTING codons that are all rare. Indices
    # come from `_codon_relative_adaptiveness`, which skips stops and
    # single-codon families, so adjacency is judged on that list rather than on
    # raw codon index: a Met between two rare codons does not break the run in
    # any way a ribosome experiences.
    runs: "list[dict]" = []
    run_start = None
    for pos, w in enumerate(weights):
        is_rare = w["w"] < rare_w
        if is_rare and run_start is None:
            run_start = pos
        elif not is_rare and run_start is not None:
            if pos - run_start >= 2:
                runs.append({"start_codon": weights[run_start]["index"],
                             "length": pos - run_start,
                             "codons": [x["codon"]
                                        for x in weights[run_start:pos]]})
            run_start = None
    if run_start is not None and len(weights) - run_start >= 2:
        runs.append({"start_codon": weights[run_start]["index"],
                     "length": len(weights) - run_start,
                     "codons": [x["codon"] for x in weights[run_start:]]})
    runs.sort(key=lambda r: -r["length"])

    # Worst CAI window — a local collapse hidden inside a healthy average.
    import math as _math
    win = min(30, len(weights))
    worst = None
    if win >= 5:
        logs = [_math.log(max(x["w"], 1e-10)) for x in weights]
        acc = 0.0
        for i in range(len(logs)):
            acc += logs[i]
            if i >= win:
                acc -= logs[i - win]
            if i >= win - 1:
                val = _math.exp(acc / win)
                if worst is None or val < worst[0]:
                    worst = (val, weights[i - win + 1]["index"],
                             weights[i]["index"])

    ramp = None
    if ramp_n and len(weights) > ramp_n:
        head = [_math.log(max(x["w"], 1e-10)) for x in weights[:ramp_n]]
        tail = [_math.log(max(x["w"], 1e-10)) for x in weights[ramp_n:]]
        ramp = {
            "codons": ramp_n,
            "cai_first": round(_math.exp(sum(head) / len(head)), 4),
            "cai_rest": round(_math.exp(sum(tail) / len(tail)), 4),
        }
        ramp["slower_than_body"] = ramp["cai_first"] < ramp["cai_rest"]

    n_codons = len(dna) // 3
    _log_event("analyse.cds", n_codons=n_codons, cai=round(cai, 3),
               taxid=table.get("taxid"), via="agent")
    return {
        "ok": True,
        "source": source,
        "cds_label": cds_label,
        "length_bp": len(dna),
        "n_codons": n_codons,
        "n_scored_codons": len(weights),
        "gc": round(_codon_gc(dna), 2),
        "gc3": round(_codon_gc3(dna), 2),
        "cai": round(cai, 4),
        "rare_w": rare_w,
        "n_rare": len(rare),
        "rare_pct": (round(len(rare) * 100.0 / len(weights), 2)
                     if weights else 0.0),
        "rare_codons": [{"index": r["index"], "codon": r["codon"],
                         "aa": r["aa"], "w": round(r["w"], 4)}
                        for r in rare[:200]],
        "tandem_rare_runs": runs[:50],
        "worst_window": ({"cai": round(worst[0], 4),
                          "start_codon": worst[1],
                          "end_codon": worst[2],
                          "window_codons": win} if worst else None),
        "ramp": ramp,
        "table": {"name": table.get("name"), "taxid": table.get("taxid")},
        "transl_table": tt if tt is not None else 1,
        "transl_table_source": (tt_source if tt is not None else "default"),
        "warnings": warnings,
        "ignored": _agent_ignored_keys(payload, {
            "sequence", "id", "name", "feature", "taxid", "transl_table",
            "rare_w", "ramp_codons"}),
    }


@_agent_endpoint("list-codon-tables")
def _h_list_codon_tables(app, payload):
    """Available codon usage tables. Returns name, taxid, source
    (builtin/kazusa/user), date added and `n_codons` for each entry, plus the
    `active_taxid` field showing which is currently the persisted
    default (read by SynthesisScreen's `_init_codon_table`). Use
    the taxid as the `table` arg to ``optimize-protein``.

    `n_codons` is the total number of codons the table was COUNTED from, and
    it is reported because it is not uniform and it decides how much the table
    can be trusted: the built-in Nicotiana benthamiana table comes from 100
    CDS (43,763 codons) against tobacco's 1,534 CDS (609,684), which is plenty
    for per-codon frequencies and a thin sample of GENES. Three tables ship
    (E. coli K12 + the two Nicotiana); ``add-codon-table`` fetches any other
    host."""
    return {
        "tables": [
            {"name":   e.get("name", "?"),
             "taxid":  e.get("taxid", ""),
             "source": e.get("source", "user"),
             "added":  e.get("added", ""),
             "n_codons": sum(int(n) for _aa, n in (e.get("raw") or {}).values())}
            for e in _codon_tables_load()
        ],
        "active_taxid": str(
            _get_setting("active_codon_table", "") or "",
        ),
    }


@_agent_endpoint("set-active-codon-table", write=True)
def _h_set_active_codon_table(app, payload):
    """Persist the active codon-table preference. Body:
    ``{taxid: str}`` — pass empty string to clear (Synthesis then
    falls back to the first registry entry, K12 by convention).

    Sweep #20: the Synthesis protein tab honors this setting on
    open via `_init_codon_table`, so an agent pre-setting the
    user's preferred organism (e.g. "83333" for E. coli K12,
    "559292" for S. cerevisiae) means the next time the user
    opens Synthesis they're already in the right table. Unknown
    taxids are rejected 404; empty string is accepted (clears)."""
    taxid_raw = payload.get("taxid")
    if taxid_raw is None:
        return ({"error": "missing 'taxid'"}, 400)
    if not isinstance(taxid_raw, str):
        return ({"error": "'taxid' must be a string"}, 400)
    taxid = taxid_raw.strip()
    if taxid:
        # Verify the taxid resolves to a real registry entry —
        # otherwise the setting is dead weight.
        if _codon_tables_get(taxid) is None:
            return ({"error":
                      f"no codon table with taxid {taxid!r}; "
                      f"see list-codon-tables"}, 404)
    _set_setting("active_codon_table", taxid)
    _log_event(
        "settings.changed",
        key="active_codon_table",
        value=taxid, via="agent",
    )
    return {"ok": True, "active_taxid": taxid}


@_agent_endpoint("optimize-protein")
def _h_optimize_protein(app, payload):
    """Codon-optimize a 1-letter AA sequence to DNA using a codon
    table from the registry. Body: ``{protein, table?, stops?,
    transl_table?, mode?, hazard_hosts?, forbidden_motifs?, min_gc?,
    max_gc?, gc_window?, avoid_repeats_with?, max_repeat?,
    check_splice?, scrub_splice_sites?, splice_margin?,
    splice_external_sites?}`` where

    `hazard_hosts` pulls built-in host-expression hazards to scrub out of the
    CDS — ``"plant"`` (polyA signal AATAAA, cryptic splice donor GTRAG),
    ``"mammalian"``, ``"bacterial"`` (internal Shine-Dalgarno) — and
    `forbidden_motifs` adds your own, either ``["AATAAA", ...]`` or
    ``{"name": "MOTIF"}``. Any IUPAC pattern is accepted; the reverse
    complement is scrubbed too. `min_gc` / `max_gc` (PERCENT) then pull every
    `gc_window`-base window (default 50) into that band by further synonymous
    swaps, guarded so they cannot re-create a motif the scrub just removed.

    **The hazard motifs are a FLOOR, not a screen.** They are consensus
    STRINGS, and a string cannot rank a site: ``GTRAG`` does not match
    ``GGTAAC``, which the trained plant PWM scores at 5.602 against its
    calibrated 3.766 threshold — a donor 1.5x over the cutoff in a CDS that
    had just passed the scrub (field report 2026-11-08). So naming the
    ``"plant"`` host also runs that model and the response carries a `splice`
    block: `n_sites` / `sites` (every donor/acceptor at or above threshold,
    worst first, with its score) and `n_pairs` / `pairs` (a donor and an
    acceptor at plausible plant intron spacing — a PAIR is what actually
    excises sequence, and `in_frame_loss` marks the insidious ones that delete
    whole codons without shifting the frame). Set `check_splice: false` to
    skip the scan, or `check_splice: true` to run it for a non-plant host (the
    model is plant-trained — it is the wrong ruler for an animal cell).
    `scrub_splice_sites: true` REPAIRS what it finds by synonymous
    substitution; that one is opt-in on purpose, so the same request keeps
    returning the same DNA for a caller who has already ordered the gene. A
    site no synonym can fix stays in `splice.sites` with its score rather than
    vanishing — which is why asking to repair with ``check_splice: false`` is
    a 400 rather than an edit nobody measured.

    **Read `splice.basis` before quoting `n_sites: 0`.** The model's cutoffs
    are anchored at a ~1% decoy FALSE-POSITIVE rate, NOT at a sensitivity
    target: they admit about 46% of real donors and 33% of real acceptors. A
    clean scan therefore means "nothing clears a 1%-FPR bar", not "nothing a
    spliceosome would use". `splice_margin` (bits, default 0) lowers the bar
    for the REPAIR by that much, so a site sitting just under the cutoff —
    visible to the scan and, without this, unrepairable by the tool — gets
    fixed too. Ask for one whenever a miss is costlier than a needless
    synonymous swap, which for a gene you are about to order it usually is.
    The margin applies to the sites hunted, the "did the swap clear it" test
    and the "did the swap create a new one" guard alike, and `splice.sites` is
    re-measured at the same relaxed bar. A margin past the calibrated
    threshold is a 400 (below 0.0 bits a window stops looking like a site at
    all). It lowers the REPORTING bar by the same amount, so `splice.sites`
    always describes the bar the repair ran at — and a caller who wants to see
    what is sitting just under the cutoff without editing anything can pass a
    margin with `scrub_splice_sites` left off — but NOT with `check_splice`
    false, which turns the scan off entirely and makes the margin inert; that
    combination is warned about rather than silently dropped. `splice.basis`
    states the bar
    actually used and drops the recorded sensitivity when it was overridden,
    since that figure was measured at the calibrated cutoff and does not
    describe a different one.

    `splice_external_sites` closes the fact that the repair is CDS-LOCAL. It
    only ever sees the coding sequence, so it cannot ask whether a weakened
    site still PAIRS with a partner outside the CDS — and on a real construct
    it dropped a cryptic acceptor to 3.287, under its own bar and still above
    the real intron's acceptor at 3.248, leaving the genuine upstream donor
    paired with it and the whole 5' end of the CDS excisable. Pass the sites
    flanking the CDS as ``[{kind, offset, score}]`` — `kind` is `donor` or
    `acceptor`, `offset` is RELATIVE TO THE CDS START (negative for upstream,
    the motivating case) and `score` is the log-odds score, all three exactly
    as `scan-splice-sites` reports them. Such a site then becomes repairable
    **even when its own score is under the bar**, which is what the residual
    needed: a guard alone cannot fix a site nothing targets. A CDS that scans
    CLEAN is still checked against the list — skipping it there made the
    parameter inert on exactly the construct it exists for (an in-CDS acceptor
    at 2.642 against a 4.439 bar, still pairing with the real upstream donor
    at 5.829 for a combined 8.471 over the 8.205 gate, able to excise the
    first 48 codons). The list is
    validated whether or not the repair runs, and supplying it WITHOUT
    `scrub_splice_sites` earns a warning saying it had no effect — it only
    ever feeds the repair's acceptance test.

    When a site still pairs with one of them and **no synonym could remove
    it**, the response says so: `splice.n_sites_paired_outside_the_cds` and
    `splice.sites_paired_outside_the_cds` (each entry stamped
    `externally_paired` with the combined score), plus a warning. Neither
    `splice.sites` nor `splice.pairs` can show one — the first scans at the
    reporting bar and the survivor is under it, the second needs BOTH ends
    inside the CDS — so without those fields the answer reads exactly like a
    clean one. Both keys are present whenever `splice_external_sites` was
    supplied AND the scan ran, so a `0` there is a measurement and not a
    default. With `check_splice` false there is no scan and no `splice` block
    at all — the warning says the list had no effect rather than reporting a
    hollow `0`.

    Each entry in `splice.pairs` carries `both_above_threshold` and
    `sub_threshold_ends`: the pairing stage scans LOWER than the reporting
    stage, because a pair carries two independent pieces of evidence and
    requiring each end to clear a lone-site cutoff hid the shape that actually
    bites — a mediocre donor plus a strong acceptor.

    `avoid_repeats_with` takes DNA sequences you have ALREADY built and breaks
    any perfect-identity run of `max_repeat`+ bases (default 25) that the new
    design shares with them. Same-protein variants optimized one at a time all
    converge on the same table and end up sharing hundreds of bases, which is
    a recombination substrate when they meet in one cell; pass the panel built
    so far and each new member comes out diversified.

    The GC-window and diversify passes are heavier (roughly quadratic), so
    they are capped at 1500 codons — a protein longer than that with `min_gc`/
    `max_gc` or `avoid_repeats_with` set returns 400 (optimize it without those
    passes, or scrub in segments). The plain optimize and the motif scrub have
    no such limit.

    All of these are opt-in — omit them and the output is exactly what it was.
    Because a constraint can be physically unreachable (a Lys/Ile/Phe/Asn
    stretch has no synonym richer than one G/C per codon, so it tops out near
    33% and a 35% floor is impossible there), the response REPORTS what was
    achieved rather than implying success: `fixes` lists every swap made,
    `remaining_motifs` names any motif still present, `remaining_repeats`
    counts shared windows left, and `gc_window_min` / `gc_window_max` give the
    achieved window range. Check those, don't assume.

    The response also reports `gc3` (third-position "wobble" GC) alongside
    overall `gc`, and a `warnings` list. GC3 is where synonymous choice lives,
    so it swings far more than overall GC — and `max_cai` on an AT- or GC-biased
    host stacks that host's single most-frequent codon everywhere, collapsing
    GC3 (a silencing / mRNA-instability risk) while overall GC still looks
    healthy. When GC3 is extreme a warning says so; for such a host `frequency`
    mode (which matches the native GC3) is usually the safer choice than
    `max_cai`, or set `min_gc` to pull the wobble position back up.

    `mode` picks the strategy — ``"frequency"`` (default) matches the host's
    codon-usage DISTRIBUTION, deliberately using rare codons at their natural
    rate, so the result can score a lower CAI than the wild-type gene and an
    individual residue can get a worse synonym than a native gene used;
    ``"max_cai"`` gives every position its most-frequent synonym, which
    maximises CAI and can never downgrade a residue, at the cost of a much
    more repetitive sequence. Three tables ship (E. coli K12,
    Nicotiana tabacum, Nicotiana benthamiana) — use ``add-codon-table`` to
    fetch any other host from Kazusa by taxid, build one from an NCBI genome,
    or import a local CDS FASTA. `table`
    is a taxid (defaults to E. coli K12 = 83333) and `stops`
    (0–3, default 1) is how many stop codons to append when `protein`
    has no trailing '*'. A trailing '*' run in `protein` (1–3) is honored
    verbatim and overrides `stops`; a single stop is TAA, 2–3 are
    frequency-matched to the table's stop usage. `transl_table` is an
    optional NCBI genetic-code id (default 1 = standard); set it (e.g. 4
    Mycoplasma, 6 ciliate, a mito code) so a host with a reassigned codon
    optimises and terminates against the code it actually reads. Read-only —
    doesn't touch the loaded record."""
    protein = _sanitize_label(payload.get("protein"),
                                max_len=10_000).upper()
    if not protein:
        return ({"error": "missing 'protein'"}, 400)
    invalid_aa = [c for c in protein if c not in "ACDEFGHIKLMNPQRSTVWY*"]
    if invalid_aa:
        return ({"error":
                  f"non-canonical amino acids in 'protein': "
                  f"{''.join(sorted(set(invalid_aa)))!r}"}, 400)
    stops = _coerce_int(payload.get("stops", 1), name="stops")
    if isinstance(stops, str):
        return ({"error": "'stops' must be an integer between 0 and 3"}, 400)
    if not 0 <= stops <= 3:
        return ({"error": "'stops' must be between 0 and 3"}, 400)
    # Optional NCBI genetic-code id (transl_table): default None ⇒ standard
    # table 1. Lets a host with a reassigned codon (Mycoplasma 4, ciliate 6,
    # a mito code) optimise + terminate correctly; an unknown id degrades to
    # the standard code (with a log warning) rather than erroring.
    transl_raw = payload.get("transl_table")
    transl_table = None
    if transl_raw is not None:
        transl_table = _coerce_int(transl_raw, name="transl_table")
        if isinstance(transl_table, str):
            return ({"error": "'transl_table' must be an NCBI genetic-code "
                      "integer (e.g. 1, 4, 6, 11)"}, 400)
    mode = payload.get("mode", "frequency")
    if mode not in _CODON_MODES:
        return ({"error": f"'mode' must be one of "
                          f"{', '.join(repr(m) for m in _CODON_MODES)}"}, 400)
    # `table` is a taxid OR a table NAME. The sanitiser only passes the NCBI
    # ACCESSION charset, so an integer taxid (83333, not "83333") and every
    # name with a space or a dot ("E. coli K12", "Bacillus subtilis") came
    # back None and fell through to the E. coli DEFAULT — the codon optimizer
    # silently optimising for the wrong host, which is the one thing it must
    # never do (audit 2026-09-22). A `table` that was ASKED FOR and cannot be
    # resolved is now a 400, never a substitution.
    table_raw = payload.get("table")
    if table_raw is None or (isinstance(table_raw, str)
                             and not table_raw.strip()):
        taxid = "83333"
    elif isinstance(table_raw, bool) or not isinstance(table_raw,
                                                       (str, int)):
        return ({"error": "'table' must be a taxid or a codon-table name"},
                400)
    else:
        taxid = str(table_raw).strip()
        if len(taxid) > 200:
            return ({"error": "'table' is too long to be a taxid or a "
                              "table name"}, 400)
    entry = _codon_tables_get(taxid)
    if entry is None:
        # Point at the ADD path too: only K12 ships, so "no table for my host"
        # is the expected first result, and a caller who only hears
        # "see list-codon-tables" concludes the host is unsupported and
        # hand-builds a table instead of fetching one.
        return ({"error": f"no codon table with taxid or name {taxid!r}; "
                          f"see list-codon-tables, or add one with "
                          f"add-codon-table (source 'kazusa' fetches by "
                          f"taxid, 'genome' builds from an NCBI assembly, "
                          f"'file' from a local CDS FASTA)"}, 404)
    # ── optional scrub passes (all no-ops unless asked for) ──────────────
    scrub: "dict[str, str]" = {}
    hosts = payload.get("hazard_hosts")
    plant_host = False
    if hosts is not None:
        if not isinstance(hosts, (list, str)):
            return ({"error": "'hazard_hosts' must be a list of host names"},
                    400)
        try:
            scrub.update(_codon_hazard_motifs(hosts))
        except ValueError as exc:
            return ({"error": str(exc)}, 400)
        _host_list = [hosts] if isinstance(hosts, str) else hosts
        plant_host = any(str(h or "").strip().lower() == "plant"
                         for h in _host_list)
    # The trained plant splice PWM. The SCAN is not opt-in when a plant host is
    # named — the hazard motifs are a documented floor and `GTRAG` misses
    # donors the model scores at 1.5x threshold (field report 2026-11-08), so a
    # silent pass would read as a clean construct. The REPAIR is opt-in,
    # because the same request must keep returning the same DNA for a caller
    # who has already ordered the gene.
    scrub_splice = _payload_bool(payload, "scrub_splice_sites", False)
    check_splice = _payload_bool(payload, "check_splice",
                                 plant_host or scrub_splice)
    if scrub_splice and not check_splice:
        # A repair whose result is not measured is a claim, not a result: the
        # whole point of `splice.sites` is that a site no synonym could fix
        # comes back WITH its score. Refused rather than silently honouring
        # one half of a contradictory request.
        return ({"error": "'scrub_splice_sites' with 'check_splice': false "
                          "would repair the CDS without reporting what is "
                          "left — drop one of the two"}, 400)
    # `splice_margin` lowers the REPAIR bar (and the re-measurement with it).
    # Validated here so a bad number is a 400 naming the bound, not a
    # ValueError from inside the optimizer.
    splice_ext = payload.get("splice_external_sites")
    splice_ext = None if splice_ext is None else (
        list(splice_ext) if isinstance(splice_ext, (list, tuple))
        else splice_ext)
    # Validated UP FRONT through the one validator the repair itself uses,
    # whether or not the repair will run. Checking it only when
    # `scrub_splice_sites` happened to be on meant a malformed list was
    # accepted and ignored in silence (found verifying 1.3.18) — the
    # silently-dropped-parameter shape `_agent_ignored_keys` exists for.
    try:
        _codon_validate_external_sites(splice_ext)
    except ValueError as exc:
        return ({"error": f"'splice_external_sites': {exc}"}, 400)
    if splice_ext and not scrub_splice:
        # Accepted, valid, and about to do nothing: the sites only ever feed
        # the REPAIR's acceptance test. Said out loud rather than dropped.
        _ext_ignored_note = (
            f"{len(splice_ext)} 'splice_external_sites' entr"
            f"{'y was' if len(splice_ext) == 1 else 'ies were'} supplied but "
            f"no repair was requested, so they had NO effect — they only feed "
            f"the splice repair's acceptance test. Pass "
            f"'scrub_splice_sites': true to use them.")
    else:
        _ext_ignored_note = None
    splice_margin = payload.get("splice_margin", 0.0)
    if isinstance(splice_margin, bool):
        return ({"error": "'splice_margin' is a number of BITS, not a flag — "
                          "pass e.g. 0.5, or omit it"}, 400)
    try:
        splice_margin = float(splice_margin)
    except (TypeError, ValueError):
        return ({"error": "'splice_margin' must be a number of bits"}, 400)
    if splice_margin != splice_margin or splice_margin in (
            float("inf"), float("-inf")):
        return ({"error": "'splice_margin' must be a finite number"}, 400)
    if splice_margin < 0:
        return ({"error": "'splice_margin' must be >= 0 — it LOWERS the "
                          "repair bar"}, 400)
    if splice_margin:
        # Same bound and same refusal as `scan-splice-sites` and
        # `_codon_fix_splice_sites`: a rule that depends on which door you came
        # through is not a rule. `or 0.0` would have turned an uncalibrated
        # model into "the largest usable margin is 0", blaming the caller's
        # number for the model's missing one.
        _cal_d = _splice_threshold("donor")
        _cal_a = _splice_threshold("acceptor")
        if _cal_d is None or _cal_a is None:
            return ({"error": "this splice model records no calibrated "
                              "threshold, so 'splice_margin' has nothing to "
                              "be relative to"}, 400)
        _worst = min(_cal_d, _cal_a)
        if splice_margin > _worst:
            return ({"error": f"'splice_margin' {splice_margin:g} would put a "
                              f"bar below the 0.0-bit break-even where a "
                              f"window stops looking like a splice site at "
                              f"all; the largest usable margin is "
                              f"{_worst:g}"}, 400)
    # `splice_margin`'s VALIDATION is unconditional — deliberately, and unlike
    # `splice_external_sites` before it was fixed — but its EFFECT is not: it
    # lowers the repair bar AND the reporting bar, and both live behind
    # `check_splice`. With the scan off it does nothing, so say so rather than
    # drop it. (It is NOT inert when the scan runs without the repair: it
    # lowers the reporting bar then, which is a documented use.) A warning
    # rather than a 400, matching the `splice_external_sites` fix — the rest
    # of the request is valid work and refusing it would be unhelpfully
    # strict.
    if splice_margin and not check_splice:
        _margin_ignored_note = (
            f"'splice_margin' {splice_margin:g} was supplied but "
            f"'check_splice' is false, so no scan or repair ran and the "
            f"margin had NO effect. It lowers the bar for the cryptic-splice "
            f"scan and its repair; enable one of those to use it.")
    else:
        _margin_ignored_note = None
    motifs = payload.get("forbidden_motifs")
    if motifs is not None:
        if isinstance(motifs, dict):
            pairs = [(str(k), v) for k, v in motifs.items()]
        elif isinstance(motifs, list):
            pairs = [(str(m), m) for m in motifs]
        else:
            return ({"error": "'forbidden_motifs' must be a list of motifs "
                              "or a {name: motif} object"}, 400)
        for name, motif in pairs:
            text = str(motif or "").upper()
            if not text:
                return ({"error": "'forbidden_motifs' contains an empty "
                                  "motif"}, 400)
            try:
                _iupac_pattern(text)
            except ValueError:
                return ({"error": f"motif {text!r} is not a valid IUPAC "
                                  f"pattern"}, 400)
            scrub[name] = text
    gc_window = _CODON_GC_WINDOW_DEFAULT
    if payload.get("gc_window") is not None:
        gc_window = _coerce_int(payload["gc_window"], name="gc_window")
        if isinstance(gc_window, str):
            return ({"error": gc_window}, 400)
    if gc_window <= 0:
        return ({"error": "'gc_window' must be a positive integer"}, 400)
    bounds: "dict[str, float]" = {}
    for key in ("min_gc", "max_gc"):
        if payload.get(key) is None:
            continue
        _gc = _coerce_float(payload[key], name=key)
        if isinstance(_gc, str):
            return ({"error": f"{_gc} (percent, 0-100)"}, 400)
        bounds[key] = _gc
        if not 0.0 <= bounds[key] <= 100.0:
            return ({"error": f"'{key}' must be between 0 and 100 (percent)"},
                    400)
    refs_in = payload.get("avoid_repeats_with")
    refs: list = []
    if refs_in is not None:
        if isinstance(refs_in, str):
            refs_in = [refs_in]
        if not isinstance(refs_in, list):
            return ({"error": "'avoid_repeats_with' must be a DNA string or "
                              "a list of DNA strings"}, 400)
        for ref in refs_in:
            if not isinstance(ref, str):
                return ({"error": "'avoid_repeats_with' entries must be DNA "
                                  "strings"}, 400)
            text, err = _sanitize_bases(ref)
            if err or not text:
                return ({"error": "'avoid_repeats_with' contains a value that "
                                  "is not a DNA sequence"
                                  + (f": {err}" if err else "")}, 400)
            refs.append(text)
    max_repeat = _CODON_REPEAT_RUN_DEFAULT
    if payload.get("max_repeat") is not None:
        max_repeat = _coerce_int(payload["max_repeat"], name="max_repeat")
        if isinstance(max_repeat, str):
            return ({"error": max_repeat}, 400)
    if max_repeat <= 0:
        return ({"error": "'max_repeat' must be a positive integer"}, 400)

    # The GC-window and diversify passes are O(n²); refuse them past a
    # generous CDS length rather than pegging a worker thread (the plain
    # optimize + the linear motif scrub stay uncapped).
    n_codons = len(protein.rstrip("*"))
    if (bounds or refs) and n_codons > _CODON_SCRUB_MAX_CODONS:
        which = " and ".join(
            w for w, on in (("GC-window (min_gc/max_gc)", bool(bounds)),
                            ("repeat diversification (avoid_repeats_with)",
                             bool(refs))) if on)
        return ({"error":
                  f"{which} is limited to {_CODON_SCRUB_MAX_CODONS} codons; "
                  f"this protein is {n_codons}. Optimize without that pass, or "
                  f"scrub the CDS in segments."}, 400)

    # The engine's `remaining` — kept, because it is the only place a
    # site that survives BELOW the reporting bar while still pairing with
    # a `splice_external_sites` partner is visible (`_splice_scan` at the
    # bar cannot see it, so dropping this read makes it silent).
    splice_rem: "list[dict] | None" = None
    try:
        dna = _codon_optimize(protein, entry["raw"], stops=stops,
                              transl_table=transl_table, mode=mode)
        body = protein.rstrip("*")
        # Does `dna` actually END in a stop codon we appended? The scrub
        # passes skip their last codon when it does, so that they never
        # substitute a synthetic stop. Leaving that skip on for a STOP-FREE
        # request (`stops=0`, e.g. a domain destined for a C-terminal fusion)
        # made the last real codon unreachable: a forbidden site overlapping
        # the C-terminus came back as "cannot be removed without changing the
        # protein" when a plain synonymous swap was available. A residual Type
        # IIS site at the C-terminus is exactly what kills a Golden Gate
        # reaction, so the claim mattered.
        n_stops = (len(protein) - len(body)) or max(0, int(stops))
        has_stop = n_stops > 0
        fixes: list = []
        if scrub:
            dna, site_fixes = _codon_fix_sites(
                dna, body, entry["raw"], sites=scrub,
                has_appended_stop=has_stop,
                transl_table=transl_table)
            fixes.extend(site_fixes)
        if refs:
            dna, rep_fixes = _codon_diversify(
                dna, body, entry["raw"], refs, min_run=max_repeat,
                sites=scrub or None, has_appended_stop=has_stop,
                transl_table=transl_table)
            fixes.extend(rep_fixes)
        if bounds:
            # LAST, and guarded by BOTH the motif set and the repeat k-mers,
            # so a GC swap can't re-create a motif the scrub removed nor a
            # shared run the diversification broke. `remaining_*` below are
            # still measured on the FINAL sequence, not trusted from here.
            dna, gc_fixes = _codon_fix_gc_window(
                dna, body, entry["raw"], window=gc_window,
                min_gc=bounds.get("min_gc"), max_gc=bounds.get("max_gc"),
                sites=scrub or None, has_appended_stop=has_stop,
                transl_table=transl_table,
                avoid_kmers=_codon_kmer_set(refs, max_repeat) if refs else None,
                kmer_len=max_repeat if refs else 0)
            fixes.extend(gc_fixes)
        # LAST, after the GC band: its own guards cover the motif set (so it
        # cannot re-create a site the scrub removed), while the GC window and
        # the repeat runs are RE-MEASURED below and reported — a 1-base GC
        # excursion that is shown beats a cryptic splice site that is not.
        if scrub_splice:
            try:
                dna, splice_fixes, splice_rem = _codon_fix_splice_sites(
                    dna, body, entry["raw"], sites=scrub or None,
                    margin=splice_margin, external_sites=splice_ext,
                    has_appended_stop=has_stop, transl_table=transl_table)
            except RuntimeError as exc:
                # `_splice_scan` refuses when no model is loaded. Scoped to
                # THIS call so an unrelated RuntimeError is never labelled a
                # splice-model failure — and a repair that could not run must
                # not look like one that found nothing.
                return ({"error":
                          f"cryptic-splice scrub unavailable: {exc}"}, 503)
            fixes.extend(splice_fixes)
    except ValueError as exc:
        return ({"error": str(exc)}, 400)

    # Re-MEASURE rather than assume: a constraint can be unreachable (a
    # Lys/Ile/Phe/Asn stretch tops out near 33% GC, so a 35% floor is
    # impossible there), and reporting the achieved numbers beats implying
    # success. `remaining_motifs` does the same for the scrub.
    win_lo, win_hi = _codon_gc_window_range(dna, gc_window)
    remaining_repeats = len(_codon_shared_runs(dna, refs, max_repeat)) if refs \
        else 0
    remaining = sorted({
        name for name, motif in scrub.items()
        if _iupac_pattern(motif).search(dna)
        or _iupac_pattern(_rc(motif)).search(dna)
    })
    # GC3 (third-position GC) is where synonymous choice lives, so it swings
    # far more than overall GC — a healthy overall number can hide a collapsed
    # wobble position, which is a real silencing / mRNA-instability risk. Warn
    # when it is extreme so the caller isn't lulled by the top-line GC.
    warnings: list = []
    if _ext_ignored_note:
        warnings.append(_ext_ignored_note)
    if _margin_ignored_note:
        warnings.append(_margin_ignored_note)
    # How many of the emitted codons are terminators: a trailing '*' run in the
    # protein overrides `stops`, exactly as `_codon_optimize` documents.
    trailing_stars = len(protein) - len(protein.rstrip("*"))
    n_stop_codons = trailing_stars if trailing_stars else max(0, stops)
    # The appended terminator may not terminate. Tables 27 / 28 / 31 read one or
    # more stop codons as SENSE codons too, context-dependently — table 28 has
    # no unconditional stop at all — so a construct for such a host can read
    # straight through the codon just written. Warned, never refused: the codon
    # is still the best available choice (audit 2026-09-22).
    amb = _codon_ambiguous_stops(transl_table)
    if amb and n_stop_codons and len(dna) >= 3 * n_stop_codons:
        tail = dna[len(dna) - 3 * n_stop_codons:]
        risky = sorted({tail[i:i + 3] for i in range(0, len(tail), 3)} & set(amb))
        if risky:
            msg = (f"genetic-code table {transl_table or 1} reads "
                   f"{', '.join(risky)} as BOTH a stop and an amino acid, "
                   f"depending on context, so the terminator this design ends "
                   f"on may be read through in that host.")
            all_stops = {c for c, a in _codon_table_for(transl_table).items()
                         if a == "*"}
            if all_stops and all_stops <= set(amb):
                msg += (" Every stop codon in this code is ambiguous — there is "
                        "no unconditional terminator to use instead.")
            warnings.append(msg)
    # GC3 over the CODING BODY. The appended stops are not synonymous choices,
    # so counting their wobble base skewed the metric AND let a 30-codon protein
    # plus three stops clear a floor meant to keep GC3 off short sequences
    # (audit 2026-09-22).
    # ── Cryptic splice sites, MEASURED on the final sequence ─────────────
    # Reported whether or not the repair ran: `hazard_hosts: ["plant"]` buys a
    # 2-motif floor, and the floor is weaker than the model (field report
    # 2026-11-08 — `AAGGTAACT` at 5.602 vs a 3.766 threshold, invisible to
    # `GTRAG`). Single strand: an mRNA is read one way, so a reverse-strand
    # "site" in a CDS is not a hazard — the rule `_splice_scan` defaults to.
    splice_block: dict = {"skipped": True, "reason": "not requested"}
    if check_splice:
        try:
            # Report at the SAME bar the repair used. Scanning at the
            # calibrated cutoff while repairing at a relaxed one would show a
            # clean `sites` list for a margin the caller asked for and the
            # engine honoured — two halves of one answer disagreeing.
            _skw: dict = {"kind": "both"}
            if splice_margin:
                for _k, _n in (("donor", "donor_threshold"),
                               ("acceptor", "acceptor_threshold")):
                    _c = _splice_threshold(_k)
                    if _c is not None:
                        _skw[_n] = _c - splice_margin
            _sites = _splice_scan(dna, **_skw)
            _pairs = _splice_pair_risk(dna, **_skw)
            _relaxed = [p for p in _pairs if not p["both_above_threshold"]]
            # Sites that still pair with a caller-supplied partner OUTSIDE the
            # CDS. `_splice_pair_risk` cannot find these — both ends have to
            # be in the scanned sequence — and `_sites` cannot show them
            # either, because a site that needed `splice_external_sites` to
            # become repairable is under the bar by construction. Without this
            # read, "I asked you to watch the flanking donor and you removed
            # nothing" and "there is nothing left to remove" are the same
            # response.
            _ext_left = [h for h in (splice_rem or [])
                         if h.get("externally_paired") is not None]
            splice_block = {
                "skipped":   False,
                "model":     _splice_model_summary().get("source", "?"),
                "basis":     _splice_scan_basis(
                    donor_threshold=_skw.get("donor_threshold"),
                    acceptor_threshold=_skw.get("acceptor_threshold")),
                "scrubbed":  bool(scrub_splice),
                "margin":    splice_margin,
                "n_sites":   len(_sites),
                "sites":     _sites[:_CODON_SPLICE_MAX_REPORT],
                "n_pairs":   len(_pairs),
                "n_pairs_both_ends_above_threshold":
                    len(_pairs) - len(_relaxed),
                "pairs":     _pairs[:_CODON_SPLICE_MAX_REPORT],
            }
            if splice_ext is not None:
                # Present exactly when the question was asked, so a 0 here is
                # a measurement rather than a default.
                splice_block["n_sites_paired_outside_the_cds"] = len(_ext_left)
                splice_block["sites_paired_outside_the_cds"] = \
                    _ext_left[:_CODON_SPLICE_MAX_REPORT]
            if _ext_left:
                _worst = max(h["externally_paired"] for h in _ext_left)
                warnings.append(
                    f"{len(_ext_left)} site(s) in this CDS still PAIR with a "
                    f"site passed in splice_external_sites (worst combined "
                    f"{_worst}) and no synonymous codon could remove them — "
                    f"they score BELOW the reporting bar, so splice.sites "
                    f"cannot list them; see "
                    f"splice.sites_paired_outside_the_cds. A pair with one "
                    f"end outside the CDS still excises coding sequence, and "
                    f"only the non-coding end is left to change")
            if _sites:
                warnings.append(
                    f"{len(_sites)} cryptic splice site(s) in this CDS score "
                    f"as strongly as real plant splice sites — the "
                    f"`hazard_hosts` motifs are a FLOOR (GTRAG cannot see a "
                    f"GGTAAC donor)"
                    + ("" if scrub_splice else
                       "; pass scrub_splice_sites: true to remove them by "
                       "synonymous substitution"))
            if _pairs:
                _fl = [p for p in _pairs if p.get("in_frame_loss")]
                warnings.append(
                    f"{len(_pairs)} donor/acceptor PAIR(s) at plausible plant "
                    f"intron spacing — a pair is what actually excises "
                    f"sequence from the message"
                    + (f" ({len(_relaxed)} of them carry one end below its "
                       f"own single-site cutoff, which is the shape a "
                       f"two-cutoff test misses)" if _relaxed else "")
                    + (f"; {len(_fl)} would delete a whole number of codons, "
                       "so the product can still be antibody-positive while "
                       "being wrong" if _fl else ""))
            if not _sites and not _pairs and not _ext_left:
                # A bare 0 overstates the all-clear: see `splice.basis`.
                warnings.append(
                    "cryptic-splice scan found nothing — this model is "
                    "calibrated for a ~1% false-positive rate, not for "
                    "sensitivity (it admits ~46% of real donors and ~33% of "
                    "real acceptors; see splice.basis), so a clean scan is a "
                    "weaker statement than a clean sequence"
                    + ("" if splice_margin else
                       ". Pass splice_margin to repair sites sitting just "
                       "under the bar"))
        except (RuntimeError, ValueError) as exc:
            # Not checked must never read as clean.
            splice_block = {"skipped": True, "reason": str(exc)}
            warnings.append("cryptic-splice scan SKIPPED — " + str(exc))
    # ── Plant premature-3'-end screen on the FINAL coding sequence ───────
    # Reported whenever the splice screen runs, because the two hazards are
    # the same failure mode (the protein disappears and the DNA sequences
    # perfectly) and until now only one of them was ever mentioned. The splice
    # REPAIR refuses a swap that would add 3'-end-like sequence, but the GC
    # band and the diversify pass have no such guard and run before it — so
    # this is measured on what is actually being returned, not inferred from
    # which passes ran (field report 2026-11-08).
    three_prime_block: dict = {"skipped": True, "reason": "not requested"}
    if check_splice:
        try:
            from splicecraft_regulettuce import (
                _3P_AUC_VS_CODING, _3P_AUC_VS_GENOMIC, _3P_MIN_SCORE,
                _3P_SENSITIVITY_AT_DEFAULT, _3P_STEP, _3P_STRONG_SCORE,
                _3P_WINDOW, _scan_3prime_risk)
            if len(dna) < _3P_WINDOW:
                three_prime_block = {
                    "skipped": True,
                    "reason": (f"CDS is {len(dna)} nt, shorter than the "
                               f"{_3P_WINDOW} nt scoring window"),
                }
            else:
                # Single-stranded and linear: a CDS is read one way, as part
                # of a message. Every hit is upstream of the terminator by
                # construction, so unlike `predict-transcript` there is no
                # 3'UTR here whose hits would be the terminator doing its job.
                _regions = _scan_3prime_risk(dna, circular=False,
                                             both_strands=False)
                three_prime_block = {
                    "skipped":   False,
                    "scanned":   "cds",
                    "n_regions": len(_regions),
                    "regions":   _regions[:_CODON_SPLICE_MAX_REPORT],
                    # Same rule the splice block follows since [INV-233]: a
                    # count is unreadable without the detection power behind
                    # it, and this model's sensitivity at its default cutoff
                    # is 0.573 — so `n_regions: 0` is again a weaker
                    # statement than "clean". Stated rather than left for the
                    # caller to look up.
                    "basis": {
                        "model": "plant 3'-end composition",
                        "window": _3P_WINDOW,
                        "step": _3P_STEP,
                        "min_score": _3P_MIN_SCORE,
                        "strong_score": _3P_STRONG_SCORE,
                        "sensitivity": _3P_SENSITIVITY_AT_DEFAULT,
                        "auc_vs_coding": _3P_AUC_VS_CODING,
                        "auc_vs_genomic": _3P_AUC_VS_GENOMIC,
                        "note": (
                            "trained on PLANT sequence and calibrated against "
                            "coding sequence (AUC 0.895), which is what is "
                            "being scanned here; against plant genomic DNA it "
                            "is 0.575, so the honest claim is 'this does not "
                            "look like coding sequence'. Sensitivity at the "
                            "default cutoff is 0.573, so 0 regions is not a "
                            "guarantee. Region boundaries are quantised to "
                            "`step`, and there is deliberately no cleavage "
                            "site: a position-specific model located real "
                            "poly(A) sites WORSE than chance. Call "
                            "`regulettuce-calibration` for the full record."),
                    },
                }
                if _regions:
                    _w3 = max(_regions, key=lambda r: r.get("score", 0))
                    warnings.append(
                        f"{len(_regions)} region(s) of this CDS read like a "
                        f"plant 3' end (worst at {_w3['start']}-{_w3['end']}, "
                        f"score {_w3['score']}) — the transcript could be cut "
                        f"and polyadenylated there and the protein never "
                        f"finished. A cryptic 3' end fails exactly the way a "
                        f"cryptic splice site does, silently")
                else:
                    warnings.append(
                        "plant 3'-end scan found nothing — its sensitivity at "
                        "the default cutoff is 0.573 (see three_prime.basis), "
                        "so this is a weaker statement than a clean sequence, "
                        "the same caveat the cryptic-splice scan carries")
        except (ImportError, ValueError) as exc:
            # Not checked must never read as clean.
            three_prime_block = {"skipped": True, "reason": str(exc)}
            warnings.append("plant 3'-end scan SKIPPED — " + str(exc))

    body_dna = dna[:len(dna) - 3 * n_stop_codons] if n_stop_codons else dna
    body_codons = len(body_dna) // 3
    gc3 = round(_codon_gc3(body_dna), 2)
    if (body_codons >= _CODON_GC3_MIN_CODONS
            and (gc3 < _CODON_GC3_LOW or gc3 > _CODON_GC3_HIGH)):
        side = "well below" if gc3 < _CODON_GC3_LOW else "well above"
        msg = (f"third-position GC (GC3) is {gc3}% — {side} the typical range, "
               f"so the wobble position is nearly monotonous. That is a "
               f"silencing / mRNA-instability / synthesis-complexity risk the "
               f"overall GC ({round(_codon_gc(dna), 2)}%) hides.")
        if mode == "max_cai":
            msg += (" max_cai stacks each residue's single most-frequent codon, "
                    "which skews GC3 hardest on AT- or GC-biased hosts; "
                    "'frequency' mode matches the host's native GC3, or set "
                    "min_gc to pull it back.")
        warnings.append(msg)
    return {
        "ok":     True,
        "protein":      protein,
        "table":        taxid,
        "table_name":   entry.get("name", "?"),
        "transl_table": transl_table or 1,
        "mode":         mode,
        "dna":          dna,
        "length":       len(dna),
        "n_codons":     len(dna) // 3,
        "fixes":             fixes,
        "remaining_motifs":  remaining,
        "max_repeat":        max_repeat,
        "remaining_repeats": remaining_repeats,
        "gc_window":         gc_window,
        "gc_window_min":    round(win_lo, 2),
        "gc_window_max":    round(win_hi, 2),
        "splice":            splice_block,
        "three_prime":       three_prime_block,
        "warnings":          warnings,
        # Display/report-only metrics, matching the Synthesis + Mutato toasts.
        # Scored against the SAME genetic code the sequence was optimised under
        # so a reassigned-codon host isn't mis-scored. Additive (V1_GATE-safe).
        "cai":          round(_codon_cai(dna, entry["raw"],
                                         transl_table=transl_table), 4),
        "gc":           round(_codon_gc(dna), 2),
        "gc3":          gc3,
    }


@_agent_endpoint("list-plasmid-statuses")
def _h_list_plasmid_statuses(app, payload):
    """Return the canonical workflow-status vocabulary. Discoverability
    helper so agents don't have to hard-code `DESIGNING`/`CLONING`/
    `SEQUENCING`/`VERIFIED` strings."""
    return {
        "ok":       True,
        "statuses": list(_PLASMID_STATUS_VALUES),
        "colors":   dict(_PLASMID_STATUS_COLORS),
    }


@_agent_endpoint("list-entry-vectors")
def _h_list_entry_vectors(app, payload):
    """Return every grammar/role that currently has an assigned entry
    vector. Each item carries ``{grammar_id, role, name, size, source}``
    — `gb_text` is omitted to keep the response small; fetch it via
    `get-entry-vector` for a specific grammar.

    A single grammar can legitimately hold SEVERAL entry vectors under
    different ``role`` slots (Golden Braid's Alpha1 / Alpha2 / Omega1 /
    Omega2 acceptors, plus the empty-role L0 vector), so the listing now
    surfaces ``role`` — what looked like "the same grammar listed twice"
    two distinct roles. Genuine ``(grammar_id, role)`` duplicates are
    collapsed."""
    out = []
    seen = set()
    for e in _load_entry_vectors():
        gid = e.get("grammar_id", "")
        role = e.get("role", "") or ""
        if (gid, role) in seen:
            continue
        seen.add((gid, role))
        out.append({
            "grammar_id": gid,
            "role":       role,
            "name":       e.get("name", ""),
            "size":       e.get("size", 0),
            "source":     e.get("source", ""),
        })
    return {"ok": True, "entry_vectors": out}


@_agent_endpoint("get-entry-vector")
def _h_get_entry_vector(app, payload):
    """Return the entry vector for a grammar. Body: ``{grammar_id}``.
    Includes the full `gb_text` in the response so the agent can parse
    + render it without a follow-up call. Returns `null` for `vector`
    if the grammar has no assigned vector."""
    gid = payload.get("grammar_id")
    if not isinstance(gid, str) or not gid:
        return ({"error": "missing or non-string 'grammar_id'"}, 400)
    vec = _get_entry_vector(gid)
    return {"ok": True, "grammar_id": gid, "vector": vec}


def _agent_grammar_dict(payload: dict) -> "dict | str":
    """Coerce + validate a payload describing a cloning grammar.
    Returns the cleaned grammar dict or a string error message.

    Shape-checks each field type without auto-defaulting missing
    ones; the agent must pass everything it wants persisted. Tighter
    than the UI because we don't have an editing modal to fix up
    on save."""
    gid = payload.get("id")
    if not isinstance(gid, str) or not gid.strip():
        return "missing or non-string 'id'"
    if gid in _BUILTIN_GRAMMARS:
        return f"refusing to overwrite built-in grammar {gid!r}"
    name = payload.get("name")
    if not isinstance(name, str) or not name.strip():
        return "missing or non-string 'name'"
    enzyme = payload.get("enzyme")
    if not isinstance(enzyme, str) or not enzyme.strip():
        return "missing or non-string 'enzyme'"
    site = payload.get("site")
    if not isinstance(site, str) or not site.strip():
        return "missing or non-string 'site'"
    spacer = payload.get("spacer", "")
    pad = payload.get("pad", "")
    if not isinstance(spacer, str) or not isinstance(pad, str):
        return "'spacer' and 'pad' must be strings"
    forb = payload.get("forbidden_sites", {})
    if not isinstance(forb, dict) or not all(
            isinstance(k, str) and isinstance(v, str)
            for k, v in forb.items()):
        return "'forbidden_sites' must be {enzyme: site} string→string"
    positions = payload.get("positions")
    if not isinstance(positions, list) or not positions:
        return "missing non-empty 'positions' list"
    cleaned_positions: list[dict] = []
    for i, pos in enumerate(positions):
        if not isinstance(pos, dict):
            return f"positions[{i}] is not a dict"
        for k in ("name", "type", "oh5", "oh3"):
            if not isinstance(pos.get(k), str):
                return f"positions[{i}] missing string field {k!r}"
        cleaned_positions.append({
            "name": _sanitize_label(pos["name"]),
            "type": _sanitize_label(pos["type"]),
            "oh5":  pos["oh5"].upper(), "oh3": pos["oh3"].upper(),
            "color": _sanitize_label(pos.get("color")) or "white",
        })
    coding_types = payload.get("coding_types") or []
    if not isinstance(coding_types, list) or not all(
            isinstance(x, str) for x in coding_types):
        return "'coding_types' must be a list of strings"
    type_to_insdc = payload.get("type_to_insdc") or {}
    if not isinstance(type_to_insdc, dict) or not all(
            isinstance(k, str) and isinstance(v, str)
            for k, v in type_to_insdc.items()):
        return "'type_to_insdc' must be {part_type: insdc_type} strings"
    return {
        "id":              gid.strip(),
        "name":            _sanitize_label(name),
        "enzyme":          _sanitize_label(enzyme),
        "level_up_enzyme": (payload.get("level_up_enzyme")
                              if isinstance(payload.get("level_up_enzyme"), str)
                              else ""),
        "site":            site.strip().upper(),
        "spacer":          spacer,
        "pad":             pad,
        "forbidden_sites": dict(forb),
        "positions":       cleaned_positions,
        "coding_types":    list(coding_types),
        "type_to_insdc":   dict(type_to_insdc),
        "catalog":         [],
        "editable":        True,
    }


@_agent_endpoint("list-grammars")
def _h_list_grammars(app, payload):
    """Return every grammar (built-in + custom). Each item carries
    ``{id, name, enzyme, level_up_enzyme, editable, n_positions,
    catalog_size}``. Fetch the full grammar via `get-grammar`."""
    out = []
    for gid, g in _all_grammars().items():
        out.append({
            "id":              gid,
            "name":            g.get("name", gid),
            "enzyme":          g.get("enzyme", ""),
            "level_up_enzyme": g.get("level_up_enzyme", ""),
            "editable":        bool(g.get("editable")),
            "n_positions":     len(g.get("positions") or []),
            "catalog_size":    len(g.get("catalog") or []),
        })
    return {"ok": True, "grammars": out}


@_agent_endpoint("get-grammar")
def _h_get_grammar(app, payload):
    """Return the full grammar dict for `grammar_id`. Body:
    ``{grammar_id}``."""
    gid = payload.get("grammar_id")
    if not isinstance(gid, str) or not gid:
        return ({"error": "missing or non-string 'grammar_id'"}, 400)
    grammars = _all_grammars()
    g = grammars.get(gid)
    if g is None:
        return ({"error": f"unknown grammar id {gid!r}"}, 404)
    return {"ok": True, "grammar": g}


@_agent_endpoint("create-grammar", write=True)
def _h_create_grammar(app, payload):
    """Create a new custom grammar. Body: every field in the schema
    listed above. Returns 400 on validation failure, 409 if a grammar
    with the same id already exists. Built-in ids are reserved."""
    g = _agent_grammar_dict(payload)
    if isinstance(g, str):
        return ({"error": g}, 400)
    # Sweep #26: RMW under `_state._cache_lock`.
    with _state._cache_lock:
        custom = _load_custom_grammars()
        if any(e.get("id") == g["id"] for e in custom):
            return ({"error": (
                f"grammar id {g['id']!r} already exists; use update-grammar"
            )}, 409)
        custom.append(g)
        if (err := _agent_save_or_500(
                lambda: _save_custom_grammars(custom),
                "cloning_grammars")) is not None:
            return err
    return {"ok": True, "grammar_id": g["id"]}


@_agent_endpoint("update-grammar", write=True)
def _h_update_grammar(app, payload):
    """Replace an existing custom grammar by id. Built-in ids are
    refused (mirrors the UI's `editable=False` gate)."""
    g = _agent_grammar_dict(payload)
    if isinstance(g, str):
        return ({"error": g}, 400)
    # Sweep #26: RMW under `_state._cache_lock`.
    with _state._cache_lock:
        custom = _load_custom_grammars()
        for i, e in enumerate(custom):
            if e.get("id") == g["id"]:
                # Preserve the existing catalog list — `_agent_grammar_dict`
                # always sets `catalog: []`, but the user might have built
                # one up via Parts Bin. Keep it unless the payload
                # explicitly clears it.
                if "catalog" not in payload:
                    g["catalog"] = list(e.get("catalog") or [])
                custom[i] = g
                if (err := _agent_save_or_500(
                        lambda: _save_custom_grammars(custom),
                        "cloning_grammars")) is not None:
                    return err
                return {"ok": True, "grammar_id": g["id"]}
    return ({"error": f"unknown grammar id {g['id']!r}"}, 404)


@_agent_endpoint("delete-grammar", write=True)
def _h_delete_grammar(app, payload):
    """Delete a custom grammar by id. Built-ins are refused. Also
    clears any entry vector bound to the grammar so a future
    create-grammar with the same id starts fresh."""
    gid = payload.get("grammar_id")
    if not isinstance(gid, str) or not gid:
        return ({"error": "missing or non-string 'grammar_id'"}, 400)
    if gid in _BUILTIN_GRAMMARS:
        return ({"error": (
            f"refusing to delete built-in grammar {gid!r}"
        )}, 400)
    # Sweep #26: RMW under `_state._cache_lock`.
    with _state._cache_lock:
        custom = _load_custom_grammars()
        new_list = [e for e in custom if e.get("id") != gid]
        if len(new_list) == len(custom):
            return ({"error": f"unknown grammar id {gid!r}"}, 404)
        if (err := _agent_save_or_500(
                lambda: _save_custom_grammars(new_list),
                "cloning_grammars")) is not None:
            return err
    # Also clear the bound entry vector if any. Failure here is
    # non-fatal — the orphan record gets pruned next save.
    try:
        _set_entry_vector(gid, None)
    except (OSError, RuntimeError):
        pass
    return {"ok": True, "grammar_id": gid}


def _agent_primer_collection_list(coll):
    """SC-J: the primers belonging to collection `coll`. Returns
    ``(list, None)`` or ``(None, (error_dict, status))``. ``coll`` empty / None
    → the default (live) library via `_load_primers()`; a named collection →
    ITS OWN stored ``primers`` (so a collection is a real partition for reads,
    not just writes), 404 if it doesn't exist."""
    if coll in (None, ""):
        return _load_primers(), None
    if not isinstance(coll, str):
        return None, ({"error": "'collection' must be a string"}, 400)
    target = next((c for c in _load_primer_collections()
                   if (c.get("name") or "") == coll.strip()), None)
    if target is None:
        return None, ({"error":
                        f"no primer collection named {coll.strip()!r}"}, 404)
    return list(target.get("primers") or []), None


@_agent_endpoint("list-primers")
def _h_list_primers(app, payload):
    """Return the primer library. Each item: ``{name, sequence,
    source, tm, status, type, date, notes}``. Sequence + notes can
    be long; clients on small terminals should paginate via the
    `limit` + `offset` body params.

    Pass ``{collection: "X"}`` to list only collection X's OWN primers (SC-J);
    omit it for the default/live library. The response echoes ``collection``."""
    coll_in = payload.get("collection")
    entries, cerr = _agent_primer_collection_list(coll_in)
    if cerr is not None:
        return cerr
    assert entries is not None          # cerr is None ⇒ entries populated
    raw_limit = payload.get("limit")
    raw_offset = payload.get("offset")
    # Sweep #35 (2026-05-26): clamp pagination to sane bounds and
    # reject JSON floats / booleans. Python's list slicing already
    # tolerates out-of-range slice indices, so pre-fix `int(1e308)`
    # didn't actually DoS, but it's tidier to validate at the
    # boundary than rely on slice clamping. Booleans pass
    # `isinstance(x, int)` in Python, so they're filtered out
    # explicitly.
    _LIST_PRIMERS_LIMIT_MAX = 10_000
    def _coerce_pagination(v, default: int, cap: int) -> int:
        if isinstance(v, bool) or not isinstance(v, int):
            return default
        return max(0, min(v, cap))
    limit = _coerce_pagination(
        raw_limit, default=1000, cap=_LIST_PRIMERS_LIMIT_MAX,
    )
    offset = _coerce_pagination(
        raw_offset, default=0, cap=_LIST_PRIMERS_LIMIT_MAX,
    )
    sliced = entries[offset:offset + limit]
    out = []
    for e in sliced:
        out.append({
            "name":     e.get("name", ""),
            "sequence": e.get("sequence", ""),
            "source":   e.get("source", ""),
            "tm":       e.get("tm"),
            "status":   e.get("status", ""),
            "type":     e.get("type", ""),
            "date":     e.get("date", ""),
            "notes":    e.get("notes", ""),
        })
    return {"ok": True, "primers": out, "count": len(out),
            "total": len(entries),
            "collection": (coll_in.strip()
                           if isinstance(coll_in, str) and coll_in.strip()
                           else "")}


@_agent_endpoint("get-primer")
def _h_get_primer(app, payload):
    """Return a primer-library entry by ``{name|id}`` or exact
    (case-insensitive) ``{sequence}``. Optional ``{collection}`` scopes the
    lookup to that collection's own primers (SC-J); omit it for the default
    library. An ambiguous name returns 409 with the candidate sequences; no
    match returns 404."""
    pool, cerr = _agent_primer_collection_list(payload.get("collection"))
    if cerr is not None:
        return cerr
    assert pool is not None             # cerr is None ⇒ pool populated
    seq = payload.get("sequence")
    name = payload.get("name") or payload.get("id")
    if isinstance(seq, str) and seq.strip():
        target = seq.strip().upper()
        for e in pool:
            if (e.get("sequence") or "").upper() == target:
                return {"ok": True, "primer": e}
        return ({"error": "no primer with that sequence"}, 404)
    if isinstance(name, str) and name.strip():
        key = name.strip()
        matches = [e for e in pool if (e.get("name") or "") == key]
        if not matches:
            return ({"error": f"no primer named {key!r}"}, 404)
        if len(matches) > 1:
            return ({"error":
                      f"{key!r} matches {len(matches)} primers — pass "
                      f"{{\"sequence\": …}} to pick one",
                      "sequences": [e.get("sequence", "")
                                     for e in matches]}, 409)
        return {"ok": True, "primer": matches[0]}
    return ({"error": "missing 'name', 'id', or 'sequence'"}, 400)


_PRIMER_STATUS_VALUES: tuple = ("Designed", "Ordered", "Validated")


def _agent_primer_dict(payload: dict) -> "dict | str":
    """Coerce + validate a primer payload. Returns the cleaned dict
    or a string error. Used by both create and update paths.

    Sequence is the canonical identity field — `_dedupe_primers_by_sequence`
    treats two primers with the same uppercase sequence as duplicates
    and keeps the first.
    """
    name = _sanitize_label(payload.get("name"))
    if not name:
        return "missing or non-string 'name'"
    raw_seq = payload.get("sequence")
    if not isinstance(raw_seq, str) or not raw_seq.strip():
        return "missing or non-string 'sequence'"
    seq, seq_err = _sanitize_bases(raw_seq.upper())
    if seq_err:
        return f"'sequence' rejected: {seq_err}"
    if not seq:
        return "'sequence' empty after sanitisation"
    if len(seq) > 500:
        return "'sequence' too long (max 500 bp)"
    source = payload.get("source", "")
    if source is not None and not isinstance(source, str):
        return "'source' must be a string"
    status = payload.get("status", "Designed")
    if status and status not in _PRIMER_STATUS_VALUES:
        return (f"'status' must be one of {_PRIMER_STATUS_VALUES}")
    ptype = payload.get("type", "")
    if ptype is not None and not isinstance(ptype, str):
        return "'type' must be a string"
    notes = _sanitize_note(payload.get("notes", ""))
    tm = payload.get("tm")
    if tm is not None and not isinstance(tm, (int, float)):
        return "'tm' must be a number or null"
    return {
        "name":     name,
        "sequence": seq,
        "source":   _sanitize_label(source, max_len=300),
        "status":   status or "Designed",
        "type":     _sanitize_label(ptype),
        "tm":       tm,
        "notes":    notes or "",
        "date":     _datetime.now().strftime("%Y-%m-%d"),
    }


@_agent_endpoint("create-primer", write=True)
def _h_create_primer(app, payload):
    """Add a primer to the library. Body: ``{name, sequence, source?,
    status?, type?, tm?, notes?, collection?}``.

    Without ``collection`` the primer lands in the ACTIVE primer collection.
    With ``collection`` it's filed into that NAMED collection — and if that
    collection doesn't exist the call FAILS with 404 (create it first with
    `create-primer-collection`). SC-D: ``collection`` used to be silently
    ignored, so a primer the caller believed was filed into a project
    collection actually landed in the default — an outcome-changing param
    must never be dropped with ``ok:true``. Duplicate sequences
    (case-insensitive, within the target collection) return 409."""
    p = _agent_primer_dict(payload)
    if isinstance(p, str):
        return ({"error": p}, 400)
    target = p["sequence"]
    coll = payload.get("collection")
    # Sweep #26: RMW under `_state._cache_lock`.
    with _state._cache_lock:
        if coll not in (None, ""):
            if not isinstance(coll, str):
                return ({"error": "'collection' must be a string"}, 400)
            coll = coll.strip()
            active = _get_active_primer_collection_name() or ""
            if coll != active:
                # File into a SPECIFIC non-active named collection: write its
                # stored primers list directly (the live primers.json mirror
                # belongs to the ACTIVE collection and must stay untouched).
                colls = _load_primer_collections()
                tgt = next((c for c in colls
                            if (c.get("name") or "") == coll), None)
                if tgt is None:
                    return ({"error":
                              f"no primer collection named {coll!r}; create "
                              f"it with create-primer-collection"}, 404)
                bucket = tgt.setdefault("primers", [])
                for e in bucket:
                    if (e.get("sequence") or "").upper() == target:
                        return ({"error": (
                            f"primer with sequence {target!r} already exists "
                            f"in collection {coll!r} (name "
                            f"{e.get('name', '?')!r})"),
                            "existing_name": e.get("name", "")}, 409)
                bucket.insert(0, p)
                if (err := _agent_save_or_500(
                        lambda: _save_primer_collections(colls),
                        "primer_collections")) is not None:
                    return err
                return {"ok": True, "name": p["name"],
                        "sequence": p["sequence"], "collection": coll}
            # coll == active → fall through to the mirrored active path.
        entries = _load_primers()
        for e in entries:
            if (e.get("sequence") or "").upper() == target:
                return ({"error": (
                    f"primer with sequence {target!r} already exists "
                    f"(name {e.get('name', '?')!r}); use update-primer "
                    f"or delete-primer first."
                ), "existing_name": e.get("name", "")}, 409)
        entries.insert(0, p)  # MRU at index 0
        if (err := _agent_save_or_500(
                lambda: _save_primers(entries),
                "primers")) is not None:
            return err
    return {"ok": True, "name": p["name"], "sequence": p["sequence"],
            "collection": _get_active_primer_collection_name() or ""}


@_agent_endpoint("delete-primer", write=True)
def _h_delete_primer(app, payload):
    """Remove a primer by ``{name}`` (or ``{id}``) or exact ``{sequence}``,
    optionally scoped to a ``{collection}``. Body: one of
    ``{name}``/``{id}``/``{sequence}`` (+ optional ``collection``).

    Without ``collection`` it deletes from the default / live library; with
    ``collection`` it removes from THAT named collection's OWN primers — so
    you can prune a collection (e.g. strip stale mirror-pollution) without
    touching the default. Removing a primer that also lives in another
    collection is safe: the other copy stays. By name → the one named primer
    (409 if the name is ambiguous, listing sequences); by sequence → every
    exact match. 404 if no match. Refuses (409) to delete from a named
    collection while it's ACTIVE — switch to the default first so the live
    mirror stays consistent. Each write triggers the standard ``.bak``
    rotation (Settings → Restore from backup)."""
    seq = payload.get("sequence")
    name = payload.get("name") or payload.get("id")
    has_seq = isinstance(seq, str) and bool(seq.strip())
    has_name = isinstance(name, str) and bool(name.strip())
    if not (has_seq or has_name):
        return ({"error": "missing 'name', 'id', or 'sequence'"}, 400)
    coll = payload.get("collection")
    # Sweep #26: RMW under `_state._cache_lock`.
    with _state._cache_lock:
        named = None
        colls = None
        if coll not in (None, ""):
            if not isinstance(coll, str):
                return ({"error": "'collection' must be a string"}, 400)
            coll = coll.strip()
            if coll == (_get_active_primer_collection_name() or ""):
                return ({"error":
                          f"{coll!r} is the active primer collection — "
                          f"set-active-primer-collection to \"\" (default) "
                          f"before deleting from it, so the live mirror stays "
                          f"consistent"}, 409)
            colls = _load_primer_collections()
            named = next((c for c in colls
                          if (c.get("name") or "") == coll), None)
            if named is None:
                return ({"error":
                          f"no primer collection named {coll!r}"}, 404)
            entries = named.get("primers") or []
        else:
            entries = _load_primers()
        where = f" in collection {coll!r}" if named is not None else ""
        if has_seq:
            target = seq.strip().upper()
            new_list = [e for e in entries
                        if (e.get("sequence") or "").upper() != target]
            if len(new_list) == len(entries):
                return ({"error":
                          f"no primer with sequence {target!r}{where}"}, 404)
        else:
            key = name.strip()
            matches = [e for e in entries if (e.get("name") or "") == key]
            if not matches:
                return ({"error": f"no primer named {key!r}{where}"}, 404)
            if len(matches) > 1:
                return ({"error":
                          f"{key!r} matches {len(matches)} primers{where} — "
                          f"pass {{\"sequence\": …}} to pick one",
                          "sequences": [e.get("sequence", "")
                                         for e in matches]}, 409)
            # Remove exactly the matched primer (by identity), so a different
            # primer that happens to share its sequence is left intact.
            new_list = [e for e in entries if e is not matches[0]]
        if named is not None:
            assert colls is not None     # `named` set ⇒ colls was loaded
            named["primers"] = new_list
            if (err := _agent_save_or_500(
                    lambda: _save_primer_collections(colls),
                    "primer_collections")) is not None:
                return err
        else:
            if (err := _agent_save_or_500(
                    lambda: _save_primers(new_list), "primers")) is not None:
                return err
    return {"ok": True, "removed": len(entries) - len(new_list),
            "collection": coll if named is not None else ""}


@_agent_endpoint("delete-primers", write=True)
def _h_delete_primers(app, payload):
    """Batch-delete primers by name in ONE locked save — the machine-friendly
    path for a large cleanup (agent-API feedback SC-L), so a 600-item prune
    completes in a single call instead of N rate-limited `delete-primer`s.
    Body: ``{names: [str, …]}`` (``ids`` accepted as an alias), optional
    ``{collection}`` to scope to that named collection's OWN primers (refused
    409 if it's ACTIVE — same rule as `delete-primer`, so the live mirror
    stays consistent).

    Each name is matched against the target list: exactly one match → removed;
    zero → reported under ``not_found``; more than one → reported under
    ``ambiguous`` and NOT removed (pass the single `delete-primer {sequence}`
    to disambiguate). Every removal commits under a single ``_cache_lock`` +
    one ``.bak``-rotating save.

    Returns ``{ok, removed, removed_names, not_found, ambiguous, collection}``.
    When NOTHING was removed, ``ok`` is false and ``error`` says why (every name
    missing or ambiguous) — a batch that deleted some and skipped others stays
    ``ok: true`` with the skipped names listed."""
    names = payload.get("names")
    if names is None:
        names = payload.get("ids")
    if not isinstance(names, list) or not names:
        return ({"error": "'names' (or 'ids') must be a non-empty list"}, 400)
    if len(names) > 5000:
        return ({"error": "too many names (max 5000 per batch)"}, 400)
    cleaned = []
    for nm in names:
        if not isinstance(nm, str) or not nm.strip():
            return ({"error":
                      "'names' must contain only non-empty strings"}, 400)
        cleaned.append(nm.strip())
    coll = payload.get("collection")
    with _state._cache_lock:
        named = None
        colls = None
        if coll not in (None, ""):
            if not isinstance(coll, str):
                return ({"error": "'collection' must be a string"}, 400)
            coll = coll.strip()
            if coll == (_get_active_primer_collection_name() or ""):
                return ({"error":
                          f"{coll!r} is the active primer collection — "
                          f"set-active-primer-collection to \"\" (default) "
                          f"before deleting from it, so the live mirror stays "
                          f"consistent"}, 409)
            colls = _load_primer_collections()
            named = next((c for c in colls
                          if (c.get("name") or "") == coll), None)
            if named is None:
                return ({"error":
                          f"no primer collection named {coll!r}"}, 404)
            entries = named.get("primers") or []
        else:
            entries = _load_primers()
        # Index by name so multiplicity (→ ambiguous) is detected in one pass.
        by_name: "dict[str, list]" = {}
        for e in entries:
            by_name.setdefault(e.get("name") or "", []).append(e)
        remove_ids: "set[int]" = set()
        removed_names, not_found, ambiguous = [], [], []
        for key in cleaned:
            matches = by_name.get(key, [])
            if not matches:
                not_found.append(key)
            elif len(matches) > 1:
                ambiguous.append(key)
            else:
                # Mark by identity so a different primer sharing this one's
                # sequence is left intact (mirrors `delete-primer`).
                remove_ids.add(id(matches[0]))
                removed_names.append(key)
        if remove_ids:
            new_list = [e for e in entries if id(e) not in remove_ids]
            if named is not None:
                assert colls is not None     # `named` set ⇒ colls was loaded
                named["primers"] = new_list
                if (err := _agent_save_or_500(
                        lambda: _save_primer_collections(colls),
                        "primer_collections")) is not None:
                    return err
            else:
                if (err := _agent_save_or_500(
                        lambda: _save_primers(new_list), "primers")) is not None:
                    return err
    out = {"ok": bool(removed_names), "removed": len(removed_names),
           "removed_names": removed_names, "not_found": not_found,
           "ambiguous": ambiguous,
           "collection": coll if named is not None else ""}
    if not removed_names:
        # A prune that deleted nothing answered `ok: true, removed: 0`; a caller
        # checking only the envelope believed the primers were gone (audit
        # 2026-09-22, AA8). Name what stopped each one.
        why = []
        if not_found:
            why.append(f"{len(not_found)} not found")
        if ambiguous:
            why.append(f"{len(ambiguous)} ambiguous (more than one primer has "
                       f"that name — delete-primer by sequence instead)")
        out["error"] = "no primers were removed: " + "; ".join(why)
        # Not a 2xx: a status-checking caller read the failed prune as done.
        # 409 when a name was ambiguous — those primers still exist, and the
        # single `delete-primer` answers 409 for the same case; a 404 ("already
        # gone") is cached by the idempotency layer and read as success by a
        # delete-is-idempotent client (round-2 hardening, 2026-09-25).
        return out, (409 if ambiguous else 404)
    if not_found or ambiguous:
        out["partial"] = True
        out["warnings"] = (
            [f"{len(not_found)} name(s) not found: "
             + ", ".join(map(str, not_found[:20]))] if not_found else []) + (
            [f"{len(ambiguous)} name(s) ambiguous, not removed: "
             + ", ".join(map(str, ambiguous[:20]))] if ambiguous else [])
    return out


@_agent_endpoint("list-primer-collections")
def _h_list_primer_collections(app, payload):
    """Every named primer collection. Each item: ``{name, n_primers}``.
    The unnamed "default" collection (= top-level primers.json) is
    surfaced as ``{name: "", n_primers: <count>}`` if it has content."""
    colls = _load_primer_collections()
    out = []
    active = _get_active_primer_collection_name() or ""
    # Top-level primers -- the free-standing "default" collection. When a
    # NAMED collection is active, primers.json is that collection's live
    # mirror, so listing it too counted every primer twice (AG12).
    top = _load_primers()
    if top and not any(c.get("name") == active for c in colls):
        out.append({"name": "", "n_primers": len(top)})
    for c in colls:
        out.append({
            "name":      c.get("name", "?"),
            "n_primers": len(c.get("primers", []) or []),
        })
    return {"ok": True, "primer_collections": out, "active": active}


@_agent_endpoint("set-active-primer-collection", write=True)
def _h_set_active_primer_collection(app, payload):
    """Switch the active primer collection AND re-point the live
    ``primers.json`` mirror at it. Body: ``{name}`` where `name` is one of
    the collections from `list-primer-collections` (empty string = the
    free-standing default library).

    Setting the active pointer alone is NOT enough: ``primers.json`` is the
    live mirror of the active collection (`_save_primers` keeps them in
    lock-step), so if the switch left it holding the PREVIOUS collection's
    primers, the very next `create-primer` / `_save_primers` would mirror that
    stale content back over the newly-active collection and destroy its
    primers. So — like the plasmid `set-active-collection` handler and the
    startup restore ([INV-83]) — a switch to a NAMED collection rewrites
    ``primers.json`` from that collection's stored primers (via
    `_safe_save_json_mirror`, which permits the legitimate shrink) and busts
    the cache. Switching to the ``""`` default leaves ``primers.json`` as-is
    (it becomes the free-standing default), matching
    `_restore_primers_from_active_primer_collection`, which also no-ops for
    ``""``. If the mirror write fails the active pointer is reverted, so the
    live library and the active-name setting never disagree."""
    name = payload.get("name")
    if name is None:
        return ({"error": "missing 'name' (use \"\" for default)"}, 400)
    if not isinstance(name, str):
        return ({"error": "'name' must be a string"}, 400)
    name = name.strip()
    # Validate + swap under ONE lock so a concurrent create-primer can't
    # interleave between the pointer move and the mirror re-point.
    with _state._cache_lock:
        colls = _load_primer_collections()
        valid_names = {(c.get("name") or "") for c in colls}
        valid_names.add("")  # default sentinel
        if name not in valid_names:
            return ({"error": (
                f"unknown primer collection {name!r}; "
                f"valid: {sorted(n for n in valid_names if n)}"
            )}, 404)
        prev = _get_active_primer_collection_name() or ""
        if name != prev:
            # The ONE step every primer switch runs (hub
            # `_prepare_primer_switch`): a failed mirror's work is pushed into
            # the OUTGOING collection, and primers no collection holds — the
            # "" default's, or ones saved while the pointer named a deleted
            # collection — are kept before the live file is rewritten.
            prepare = getattr(_state, "_prepare_primer_switch_hook", None)
            if prepare is not None:
                try:
                    prepare("switch of the active primer collection")
                except Exception as exc:
                    _log.exception("agent set-active-primer-collection: the "
                                   "outgoing primer library could not be kept")
                    return ({"error": "the current primer library could not "
                                      "be kept before the switch "
                                      f"({_scrub_path(str(exc))}); nothing "
                                      "was changed"}, 500)
                colls = _load_primer_collections()
        if (err := _agent_save_or_500(
                lambda: _set_active_primer_collection_name(name or None),
                "primer_collections")) is not None:
            return err
        if name:
            # Named collection → swap the live mirror to its stored primers.
            coll = next((c for c in colls
                         if (c.get("name") or "") == name), None)
            primers = [dict(p) for p in ((coll or {}).get("primers") or [])
                       if isinstance(p, dict)]
            if (err := _agent_save_or_500(
                    lambda: _safe_save_json_mirror(
                        _state._PRIMERS_FILE, primers, "Primer library"),
                    "primer library")) is not None:
                # Mirror failed AFTER the pointer moved — revert so the live
                # library and the active-name setting stay consistent.
                _set_active_primer_collection_name(prev or None)
                return err
            _state._primers_cache = None
    return {"ok": True, "active": name}


@_agent_endpoint("create-primer-collection", write=True)
def _h_create_primer_collection(app, payload):
    """Create a new (empty) named primer collection. Body:
    ``{name, description?}``.

    The plasmid-side parallel to ``create-collection``. Primer
    collections were previously creatable only through the GUI, so an
    agent could ``set-active-primer-collection`` to *switch* but had no
    way to *make* one (set-active 404s on an unknown name, and
    ``create-primer`` files into whatever collection is already active).
    To put a project's primers in their own collection: create it here,
    switch with ``set-active-primer-collection {name}``, then
    ``create-primer``.

    A name already in use (case-insensitive) returns 409; the reserved
    default collection is the empty string and can't be re-created. The
    new collection is written as ``{name, description, primers: [],
    saved}`` — the same envelope the GUI writes."""
    name = _normalize_collection_name(payload.get("name"))
    if name is None:
        return ({"error": "missing or invalid 'name'"}, 400)
    desc = _sanitize_note(payload.get("description"), max_len=2000)
    # RMW under the cache lock: a concurrent GUI/agent create of the
    # same name can't clobber via last-writer-wins (mirrors
    # create-collection sweep #11). The case-insensitive check also
    # guards the reserved "" default, which `_normalize_collection_name`
    # already rejects as blank.
    with _state._cache_lock:
        colls = _load_primer_collections()
        existing = {(c.get("name") or "").strip().casefold() for c in colls}
        if name.casefold() in existing:
            return ({"error":
                      f"primer collection {name!r} already exists"}, 409)
        colls.append({
            "name":        name,
            "description": desc,
            "primers":     [],
            "saved":       _date.today().isoformat(),
        })
        if (err := _agent_save_or_500(
                lambda: _save_primer_collections(colls),
                "primer_collections")) is not None:
            return err
    return {"ok": True, "name": name, "n_primers": 0,
            "ignored": _agent_ignored_keys(payload, {"name", "description"})}


@_agent_endpoint("rename-primer-collection", write=True)
def _h_rename_primer_collection(app, payload):
    """Rename a primer collection. Body: ``{name, new_name}`` (both
    named collections; the reserved default is the empty string and
    can't be renamed). Matching is case-insensitive; 404 if ``name``
    is unknown, 409 if ``new_name`` collides with another collection.
    If the renamed collection is the active one the active-pointer
    follows, so later ``create-primer`` mirrors land in the right slot.
    The GUI parallel is ``_rename_primer_collection`` (active-only); the
    agent can rename any collection by name."""
    old_in = payload.get("name")
    if not isinstance(old_in, str) or not old_in.strip():
        return ({"error": "missing 'name'"}, 400)
    old = old_in.strip()
    new = _normalize_collection_name(payload.get("new_name"))
    if new is None:
        return ({"error": "missing or invalid 'new_name'"}, 400)
    # RMW under the cache lock — a concurrent GUI/agent rename of the same
    # collection can't clobber via last-writer-wins (mirrors create-).
    with _state._cache_lock:
        colls = _load_primer_collections()
        matched = next(
            (c.get("name") or "" for c in colls
             if (c.get("name") or "").strip().casefold() == old.casefold()),
            None)
        if matched is None:
            valid = sorted(c.get("name") or "" for c in colls if c.get("name"))
            return ({"error":
                      f"unknown primer collection {old!r}; valid: {valid}"},
                    404)
        if (new.casefold() != matched.casefold()
                and any((c.get("name") or "").strip().casefold()
                        == new.casefold() for c in colls)):
            return ({"error":
                      f"primer collection {new!r} already exists"}, 409)
        for c in colls:
            if (c.get("name") or "") == matched:
                c["name"] = new
                break
        if (err := _agent_save_or_500(
                lambda: _save_primer_collections(colls),
                "primer_collections")) is not None:
            return err
        if (_get_active_primer_collection_name() or "") == matched:
            _set_active_primer_collection_name(new)
            _state._settings_flush_sync_hook()
    _log_event("primer_collection.rename", old=matched, new=new, via="agent")
    return {"ok": True, "name": new, "renamed_from": matched}


@_agent_endpoint("delete-primer-collection", write=True)
def _h_delete_primer_collection(app, payload):
    """Delete a named primer collection + its primers. Body: ``{name}``.
    Refuses to delete the last remaining named collection (matches the
    GUI last-collection guard); the reserved default ("") can't be
    deleted. Matching is case-insensitive. If the deleted collection was
    active, the first remaining collection is promoted to active and the
    live ``primers.json`` mirror is swapped to its primers ([INV-83]).
    The GUI parallel is ``_delete_primer_collection`` (active-only); the
    agent can delete any non-active collection without touching the
    mirror."""
    name_in = payload.get("name")
    if not isinstance(name_in, str) or not name_in.strip():
        return ({"error": "missing 'name'"}, 400)
    name = name_in.strip()
    with _state._cache_lock:
        colls = _load_primer_collections()
        matched = next(
            (c.get("name") or "" for c in colls
             if (c.get("name") or "").strip().casefold() == name.casefold()),
            None)
        if matched is None:
            valid = sorted(c.get("name") or "" for c in colls if c.get("name"))
            return ({"error":
                      f"unknown primer collection {name!r}; valid: {valid}"},
                    404)
        if len(colls) <= 1:
            return ({"error":
                      "cannot delete the last remaining primer collection"},
                    409)
        n = len(next((c.get("primers") or [] for c in colls
                      if (c.get("name") or "") == matched), []))
        remaining = [c for c in colls if (c.get("name") or "") != matched]
        if (err := _agent_save_or_500(
                lambda: _save_primer_collections(remaining),
                "primer_collections")) is not None:
            return err
        # Auto-promote + mirror-swap stays under the same lock hold (RLock,
        # so the inner load/save re-enter safely) — mirrors the
        # delete-experiment-project auto-promote.
        promoted = ""
        if (_get_active_primer_collection_name() or "") == matched:
            promoted = remaining[0].get("name") or ""
            _set_active_primer_collection_name(promoted or None)
            _state._settings_flush_sync_hook()
            primers = [dict(p) for p in (remaining[0].get("primers") or [])
                       if isinstance(p, dict)]
            try:
                # [INV-83] Mirror-swap to the promoted collection's primers.
                _safe_save_json_mirror(
                    _state._PRIMERS_FILE, primers, "Primer library")
            except (OSError, RuntimeError) as exc:
                # Source-of-truth write already succeeded; mirror self-heals
                # on next reload. Log rather than swallow silently.
                _log.warning(
                    "agent primer-collection-delete: mirror-swap to promoted "
                    "collection failed (self-heals on next reload): %s", exc)
            _state._primers_cache = None
    _log_event("primer_collection.delete", name=matched,
                n_primers=n, via="agent", promoted=promoted)
    return {"ok": True, "deleted": matched, "n_primers": n,
            "promoted": promoted,
            "remaining": [c.get("name") or "" for c in remaining]}


@_agent_endpoint("move-primer", write=True)
def _h_move_primer(app, payload):
    """Move a primer between collections WITHOUT a create/delete round-trip
    (SC-K — that round-trip lost primers: `create-primer` rejected the
    duplicate, then the follow-up `delete-primer` removed the only copy).
    Body: ``{name|id|sequence, to, from?}``. ``to``/``from`` are collection
    names (``""`` = the default / live library).

    The live library (``primers.json``) IS the ACTIVE collection's content —
    `_save_primers` mirrors one into the other — so ``""`` and the active
    collection's own NAME address the SAME store. Both are canonicalised to
    ``""`` and the move routes through `_save_primers` (the only writer that
    keeps ``primers.json`` and the stored mirror consistent). That makes
    moving a primer OUT of (or INTO) the active collection safe: before this
    there was no such path — ``""`` was refused while a named collection was
    active, and passing the active collection's name edited its stored mirror
    directly, a change the next `_save_primers` silently reverted (leaving the
    primer duplicated).

    Resolves the primer in ``from`` (or searches every DISTINCT store when
    ``from`` is omitted; 409 if it lives in more than one), removes it there
    and adds it to ``to`` — all under ONE lock, so the primer is never
    momentarily absent. 404 if the primer or a named collection is missing;
    409 on an ambiguous name, a sequence already present in ``to``, or when
    ``to`` is the store the primer already lives in."""
    if (derr := _agent_reject_dangerous_unknowns(
            payload, {"name", "id", "sequence", "to", "from"})) is not None:
        return derr
    to_in = payload.get("to")
    if not isinstance(to_in, str):
        return ({"error":
                  "missing 'to' (collection name; \"\" = default)"}, 400)
    to_raw = to_in.strip()
    from_in = payload.get("from")
    seq = payload.get("sequence")
    name = payload.get("name") or payload.get("id")
    has_seq = isinstance(seq, str) and bool(seq.strip())
    has_name = isinstance(name, str) and bool(name.strip())
    if not (has_seq or has_name):
        return ({"error": "missing 'name', 'id', or 'sequence'"}, 400)

    def _match(p):
        if has_seq:
            return (p.get("sequence") or "").upper() == seq.strip().upper()
        return (p.get("name") or "") == name.strip()

    with _state._cache_lock:
        colls = _load_primer_collections()
        by_name = {(c.get("name") or ""): c for c in colls}
        default_list = _load_primers()
        active = _get_active_primer_collection_name() or ""

        # The live library (primers.json) IS the active collection's content
        # (`_save_primers` mirrors one into the other, [INV-50] / pitfall #10),
        # so "" and the active collection's own NAME are the SAME store.
        # Canonicalise any reference to the active collection down to "" so the
        # move routes through `_save_primers` — the ONLY writer that keeps
        # primers.json and the stored mirror consistent. Editing the active
        # collection's stored `primers` list directly (the pre-fix bug) desynced
        # it from primers.json, and the next `_save_primers` silently reverted.
        def _canon(cn):
            return "" if (cn == "" or (active and cn == active)) else cn

        def _store(cn):        # cn is a CANONICAL id ("" or a non-active name)
            if cn == "":
                return default_list
            c = by_name.get(cn)
            return c.get("primers") if c is not None else None

        # Validate + canonicalise the target.
        if to_raw and to_raw not in by_name:
            return ({"error":
                      f"no primer collection named {to_raw!r}; create it "
                      f"with create-primer-collection"}, 404)
        to_name = _canon(to_raw)
        # Resolve + canonicalise the source.
        if isinstance(from_in, str) and from_in.strip():
            from_raw = from_in.strip()
            if from_raw and from_raw not in by_name:
                return ({"error":
                          f"no primer collection named {from_raw!r}"}, 404)
            from_name = _canon(from_raw)
        elif from_in in (None, ""):
            # DISTINCT stores only: the active collection is already covered by
            # "" (same data), so exclude its name to avoid a spurious
            # "in multiple collections" 409.
            canon_stores = [""] + [n for n in by_name if n and n != active]
            cands = [cn for cn in canon_stores
                     if any(_match(p) for p in (_store(cn) or []))]
            if not cands:
                return ({"error": "primer not found in any collection"}, 404)
            if len(cands) > 1:
                return ({"error":
                          "primer is in multiple collections — pass 'from'",
                          "collections": cands}, 409)
            from_name = cands[0]
        else:
            return ({"error": "'from' must be a string"}, 400)
        if from_name == to_name:
            return ({"error":
                      f"primer already in {to_name or 'default'!r}"}, 409)
        src = _store(from_name)
        assert src is not None             # from_name validated above
        idxs = [i for i, p in enumerate(src) if _match(p)]
        if not idxs:
            return ({"error":
                      f"primer not found in {from_name or 'default'!r}"}, 404)
        if len(idxs) > 1:
            return ({"error":
                      f"ambiguous — {len(idxs)} primers match in "
                      f"{from_name or 'default'!r}; pass 'sequence'"}, 409)
        primer = dict(src[idxs[0]])
        tgt = _store(to_name)
        assert tgt is not None             # to_name validated above
        tseq = (primer.get("sequence") or "").upper()
        if any((p.get("sequence") or "").upper() == tseq for p in tgt):
            return ({"error":
                      f"a primer with that sequence already exists in "
                      f"{to_name or 'default'!r}"}, 409)
        # The move — under the single lock, so no momentary gap. Persist the
        # store the primer is ADDED to (`to`) BEFORE the store it's removed
        # from, so a crash between the two atomic writes DUPLICATES the primer
        # (recoverable) rather than LOSING it (the data-safety contract is
        # "never lose, may duplicate"). Mirror correctness holds because the
        # ordering keeps `_save_primers`' active re-mirror as the last word on
        # the active entry.
        del src[idxs[0]]
        tgt.insert(0, primer)
        if to_name == "":
            # Added to the live/active library: make primers.json + the active
            # stored mirror durable FIRST (both via `_save_primers`), then the
            # removal from the named source.
            if (e := _agent_save_or_500(
                    lambda: _save_primers(default_list), "primers")) is not None:
                return e
            if from_name != "":
                # `_save_primers` just re-mirrored the active collection into the
                # collections file from the (deduped) saved library. Refresh
                # `colls`' active entry to match, so the removal-save below keeps
                # it rather than reverting to the stale pre-move snapshot.
                if active and active in by_name:
                    by_name[active]["primers"] = _load_primers()
                if (e := _agent_save_or_500(
                        lambda: _save_primer_collections(colls),
                        "primer_collections")) is not None:
                    return e
        else:
            # Added to a NAMED collection: make that store durable FIRST, then
            # (only when the source is the live library) persist its removal.
            # `_save_primers` runs LAST here, so its re-mirror leaves the active
            # entry correct even though `colls` carried a stale copy of it.
            if (e := _agent_save_or_500(
                    lambda: _save_primer_collections(colls),
                    "primer_collections")) is not None:
                return e
            if from_name == "":
                if (e := _agent_save_or_500(
                        lambda: _save_primers(default_list), "primers")) is not None:
                    return e
    _log_event("primer.moved", name=primer.get("name", ""),
               source=from_name, dest=to_name, via="agent")
    return {"ok": True, "name": primer.get("name"),
            "sequence": primer.get("sequence"),
            "from": from_name, "to": to_name,
            "ignored": _agent_ignored_keys(
                payload, {"name", "id", "sequence", "to", "from"})}


@_agent_endpoint("list-hmm-databases")
def _h_list_hmm_databases(app, payload):
    """Every registered HMM database. Each item: ``{id, name, ready,
    builtin}`` (`ready` = pressed/usable on disk). `active` is the
    picked id used by hmmscan."""
    out = []
    for e in _load_hmm_db_catalog():
        eid = e.get("id", "")
        out.append({
            "id":      eid,
            "name":    e.get("name", eid),
            "ready":   _hmm_db_pressed(eid),
            "builtin": bool(e.get("builtin")),
        })
    return {"ok": True, "hmm_databases": out,
            "active": (_get_setting("hmm_db_active_id", "") or "")}


@_agent_endpoint("get-hmm-database")
def _h_get_hmm_database(app, payload):
    """Detail for one HMM database by `id`."""
    eid = payload.get("id")
    if not isinstance(eid, str) or not eid.strip():
        return ({"error": "missing 'id'"}, 400)
    eid = eid.strip()
    for e in _load_hmm_db_catalog():
        if e.get("id") == eid:
            return {"ok": True, "id": eid, "name": e.get("name", eid),
                    "ready": _hmm_db_pressed(eid),
                    "builtin": bool(e.get("builtin")),
                    "url": e.get("url", ""),
                    "version": e.get("version", "")}
    return ({"error": "hmm database not found"}, 404)


@_agent_endpoint("delete-hmm-database", write=True)
def _h_delete_hmm_database(app, payload):
    """Delete the DOWNLOADED files for an HMM database by `id`
    (un-downloads it; the catalog entry stays so it can be re-fetched).
    Files removal is L2-gated via `_delete_hmm_db_files`."""
    eid = payload.get("id")
    if not isinstance(eid, str) or not eid.strip():
        return ({"error": "missing 'id'"}, 400)
    eid = eid.strip()
    if eid not in {e.get("id") for e in _load_hmm_db_catalog()}:
        return ({"error": "hmm database not found"}, 404)
    try:
        removed = _delete_hmm_db_files(eid)
    except (OSError, RuntimeError) as exc:
        _log.exception("agent delete-hmm-database failed")
        return ({"error": f"delete failed: {_scrub_path(str(exc))}"}, 500)
    _log_event("hmm_db.delete", id=eid, files_removed=removed, via="agent")
    return {"ok": True, "id": eid, "files_removed": removed}


@_agent_endpoint("add-hmm-database", write=True)
def _h_add_hmm_database(app, payload):
    """Register a CUSTOM HMM database in the catalog — the headless
    equivalent of the GUI catalog modal's "Add" form
    (`HmmDbAddEditModal`). Body: ``{name, url, version_url?,
    description?}``.

    ``url`` must be a well-formed ``http(s)://`` link (no whitespace)
    pointing at a gzipped HMMER3 ``.hmm.gz``; ``http`` is downloaded only
    if the `hmm_db_allow_http` setting is on (enforced later, at download
    time). The id is derived from the name exactly as the form does
    (``name.replace(" ", "_").lower()`` → `_sanitize_hmm_db_id`); a
    colliding id (incl. a builtin) or a taken display name is refused
    (409). This REGISTERS the entry only — call `download-hmm-database`
    to fetch + index the files. Catalog write is L2-gated via
    `_save_hmm_db_catalog`."""
    name = payload.get("name")
    if not isinstance(name, str) or not name.strip():
        return ({"error": "missing or empty 'name'"}, 400)
    name = name.strip()
    url = payload.get("url")
    if not isinstance(url, str):
        return ({"error": "missing 'url'"}, 400)
    url = url.strip()
    if _sanitize_hmm_db_url(url) is None:
        return ({"error": "invalid 'url' — must be a well-formed "
                 "http(s):// link with no whitespace"}, 400)
    vurl = payload.get("version_url", "")
    if not isinstance(vurl, str):
        return ({"error": "'version_url' must be a string"}, 400)
    vurl = vurl.strip()
    if vurl and _sanitize_hmm_db_url(vurl) is None:
        return ({"error": "invalid 'version_url' — must be http(s):// "
                 "or omitted"}, 400)
    desc = payload.get("description", "")
    if not isinstance(desc, str):
        return ({"error": "'description' must be a string"}, 400)
    entry_id = _sanitize_hmm_db_id(name.replace(" ", "_").lower())
    if entry_id is None:
        return ({"error": "name can't be reduced to a valid id "
                 "(needs letters / digits / `_` / `-`)"}, 400)
    if _find_hmm_db_entry(entry_id) is not None:
        return ({"error": f"an entry with id '{entry_id}' already exists"},
                409)
    if _hmm_db_name_taken(name):
        return ({"error": f"display name '{name}' is taken"}, 409)
    normalised = _normalise_hmm_db_entry({
        "id":          entry_id,
        "name":        name[:200],
        "url":         url,
        "version_url": vurl,
        "format":      "hmm-gz",
        "builtin":     False,
        "description": desc.strip(),
    })
    if normalised is None:
        return ({"error": "entry failed validation"}, 400)
    catalog = _load_hmm_db_catalog()
    catalog.append(normalised)
    err = _agent_save_or_500(
        lambda: _save_hmm_db_catalog(catalog), "HMM database catalog")
    if err:
        return err
    _log_event("hmm_db.add", id=entry_id, via="agent")
    return {"ok": True, "id": entry_id,
            "name": normalised.get("name", entry_id)}


@_agent_endpoint("download-hmm-database", write=True)
def _h_download_hmm_database(app, payload):
    """Download + index an HMM database by `id` so hmmscan can use it —
    the headless equivalent of the GUI catalog modal's Download button.
    Body: ``{id}`` (a builtin like `pfam-a` / `ncbifam`, or a custom
    entry from `add-hmm-database`; see `list-hmm-databases`).

    Runs SYNCHRONOUSLY: the request blocks through download → decompress
    → hmmpress, so a builtin (Pfam-A ~300 MB, NCBIfam ~600 MB) can take
    minutes — size your client timeout accordingly. The cross-process
    `_HMM_DB_DOWNLOAD_INFLIGHT` slot returns 409 if the same DB is
    already downloading (e.g. a GUI download in flight). Files land in
    `<DATA_DIR>/hmm_databases/<id>/` exactly as a GUI download leaves
    them — on success the DB reports `ready: true` in
    `list-hmm-databases` and becomes selectable via
    `set-active-hmm-database`. Everything below the slot guard runs in
    the shared, L2-gated `_hmm_db_perform_download`."""
    eid = payload.get("id")
    if not isinstance(eid, str) or not eid.strip():
        return ({"error": "missing 'id'"}, 400)
    eid = eid.strip()
    entry = _find_hmm_db_entry(eid)
    if entry is None:
        return ({"error": "hmm database not found"}, 404)
    if not entry.get("url"):
        return ({"error": "catalog entry has no download URL"}, 400)
    if not _hmm_db_acquire_download_slot(eid):
        return ({"error": "a download for this database is already "
                 "running"}, 409)
    try:
        result = _hmm_db_perform_download(entry)
        _log_event("hmm_db.downloaded", id=eid,
                   n_profiles=result["n_profiles"],
                   pressed=result["pressed"], bytes=result["bytes"],
                   via="agent")
        return {"ok": True, "id": eid, "name": entry.get("name", eid),
                "n_profiles": result["n_profiles"],
                "pressed": result["pressed"], "version": result["version"],
                "sha256": result["sha256"], "bytes": result["bytes"],
                "ready": _hmm_db_pressed(eid)}
    except (OSError, ValueError, RuntimeError) as exc:
        _log.exception("agent download-hmm-database failed for %r", eid)
        _log_event("hmm_db.download.failed", id=eid,
                   error=str(exc)[:200], via="agent")
        return ({"error": f"download failed: {_scrub_path(str(exc))}"}, 500)
    except Exception as exc:
        _log.exception("agent download-hmm-database crashed for %r", eid)
        _log_event("hmm_db.download.crashed", id=eid,
                   exc_type=type(exc).__name__, via="agent")
        return ({"error": "download failed: unexpected error "
                 "(see splicecraft log)"}, 500)
    finally:
        _hmm_db_release_download_slot(eid)


# `list-plasmidsaurus-items` is the canonical name (every other list endpoint
# uses the `list-` prefix); `plasmidsaurus-items` stays as an alias for
# V1_GATE back-compat. Same handler, registered under both names.
@_agent_endpoint("list-plasmidsaurus-items")
@_agent_endpoint("plasmidsaurus-items")
def _h_plasmidsaurus_items(app, payload):
    """List your Plasmidsaurus items (sequencing orders), most-recent first,
    over the official OAuth2 REST API. Read-only; no body.

    Credentials resolve env-first (``PLASMIDSAURUS_CLIENT_ID`` /
    ``PLASMIDSAURUS_CLIENT_SECRET``) then the Settings values — returns 400
    if neither is set. Each item carries ``{code, status, order_name,
    product_name, quantity, done_date, gross, has_results}``.

    **Pick by ``has_results``, not by ``status``.** Roughly 40% of a real
    listing is shipping-label orders (``product_name:
    "ups_shipping_label"``), which are marked ``status: "complete"`` with a
    null ``done_date`` and sort to the TOP — but have no results zip, so
    feeding one to ``download-plasmidsaurus`` 404s. ``status`` also takes the
    value ``"canceled"``, likewise with nothing to download. ``has_results``
    folds all of that into one flag; ``downloadable`` counts them.

    The server truncates at 1000 items with no pagination available — if
    ``truncated`` is true, older orders exist that the API cannot reach.
    Network/credential failures surface as 502 (the secret is never echoed);
    a 429 means the account's 10-requests-per-minute budget is spent."""
    cid, sec = _plasmidsaurus_credentials()
    if not cid or not sec:
        return ({"error": "no Plasmidsaurus API credentials — set "
                 "PLASMIDSAURUS_CLIENT_ID / PLASMIDSAURUS_CLIENT_SECRET or "
                 "add them in Settings"}, 400)
    try:
        token = _plasmidsaurus_oauth_token(cid, sec)
        items = _plasmidsaurus_list_items(token)
    except (OSError, ValueError) as exc:
        _log.warning("agent plasmidsaurus-items failed: %s", exc)
        return ({"error": f"Plasmidsaurus API error: {_scrub_path(str(exc))}"},
                502)
    # `order_name` is the human-meaningful label the user typed when placing
    # the order; without it a caller only sees `plasmid_low_copy` + a date and
    # can't tell which run is which.
    fields = ("code", "status", "order_name", "product_name", "quantity",
              "done_date", "gross")
    out = []
    for it in items:
        if not isinstance(it, dict):
            continue
        row = {k: it.get(k) for k in fields}
        row["has_results"] = _plasmidsaurus_item_has_results(it)
        out.append(row)
    n_dl = sum(1 for r in out if r["has_results"])
    resp = {"ok": True, "count": len(out), "downloadable": n_dl, "items": out}
    # Truncation is about what the SERVER returned, so measure the raw list —
    # `out` drops any non-dict row, and a single junk entry in a full page
    # would otherwise put the count under the ceiling and silently retract
    # the warning on exactly the listing that needed it.
    if len(items) >= _PLASMIDSAURUS_ITEMS_LIMIT:
        resp["truncated"] = True
        resp["warning"] = _PLASMIDSAURUS_ITEMS_TRUNCATED_HINT
    _log_event("plasmidsaurus.items", count=len(out), downloadable=n_dl,
               via="agent")
    return resp


@_agent_endpoint("download-plasmidsaurus", write=True)
def _h_download_plasmidsaurus(app, payload):
    """Download a Plasmidsaurus item's ``results`` zip by item code and import
    every .gbk sample into the library. Body: ``{item_code, [kind]}``.

    ``item_code`` is the 6-char order code from ``plasmidsaurus-items`` /
    your dashboard (validated against ``^[A-Z0-9]{6}$`` before any request).
    ``kind`` defaults to ``"results"`` — only that archive carries the .gbk
    assemblies; ``reads`` / ``pod5`` are raw data with nothing to import, so
    they're refused here. Samples are ADDED as new library entries (never
    overwriting existing ones), tagged ``source: plasmidsaurus:<code>:<sample>``.

    Runs SYNCHRONOUSLY (download → parse → save) so a big run can take a
    while — size your client timeout accordingly. The zip lands in a temp
    dir and is deleted after import. Credentials resolve env-first then
    Settings (400 if unset); download/parse failures are 502, an empty/
    sampleless archive is 422."""
    if not isinstance(payload, dict):
        return ({"error": "expected a JSON object body"}, 400)
    code = _sanitize_plasmidsaurus_item_code(payload.get("item_code"))
    if code is None:
        return ({"error": "invalid or missing 'item_code' (expected 6 "
                 "characters, A-Z / 0-9)"}, 400)
    kind = payload.get("kind", "results")
    if kind not in _PLASMIDSAURUS_RESULT_KINDS:
        return ({"error": "'kind' must be one of "
                 f"{sorted(_PLASMIDSAURUS_RESULT_KINDS)}"}, 400)
    if kind != "results":
        return ({"error": "only kind='results' carries .gbk assemblies to "
                 "import; 'reads'/'pod5' are raw data"}, 400)
    cid, sec = _plasmidsaurus_credentials()
    if not cid or not sec:
        return ({"error": "no Plasmidsaurus API credentials — set "
                 "PLASMIDSAURUS_CLIENT_ID / PLASMIDSAURUS_CLIENT_SECRET or "
                 "add them in Settings"}, 400)
    import shutil
    import tempfile
    tmpdir = tempfile.mkdtemp(prefix="splicecraft-ps-")
    try:
        try:
            zip_path = _plasmidsaurus_fetch_item_zip(
                code, tmpdir, kind="results",
                client_id=cid, client_secret=sec)
        except (OSError, ValueError) as exc:
            _log.warning("agent download-plasmidsaurus fetch failed "
                         "for %s: %s", code, exc)
            return ({"error": f"download failed: {_scrub_path(str(exc))}"},
                    502)
        try:
            entries, warnings = _plasmidsaurus_zip_to_entries(
                zip_path, run_id=code)
        except (OSError, ValueError) as exc:
            return ({"error": "could not read results zip: "
                     f"{_scrub_path(str(exc))}"}, 502)
        if not entries:
            return ({"error": "no .gbk samples found in the results zip",
                     "warnings": warnings}, 422)
        # One locked read-modify-write with the id bump (`<id>_2`, …) — see
        # `_library_append_unique`. Its mirror is synchronous: deferring it
        # would open a crash window where the imports are in
        # `plasmid_library.json` but not yet in the active collection, which
        # the next launch restores the live file FROM.
        if (err := _agent_save_or_500(
                lambda: _library_append_unique(entries), "library")):
            return err
        added = [{"name": e["name"], "size": e["size"],
                  "n_feats": e["n_feats"]} for e in entries]
        _log_event("plasmidsaurus.import", item_code=code,
                   n_added=len(added), n_warn=len(warnings), via="agent")
        return {"ok": True, "item_code": code, "n_added": len(added),
                "added": added, "warnings": warnings}
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)


def _settings_validator_bool(value):
    if isinstance(value, bool):
        return value, None
    return None, "must be a boolean"


def _settings_validator_int_range(lo: int, hi: int):
    def _v(value):
        # Sweep #9 (2026-05-19): reject bool BEFORE coercing.
        # `_coerce_int(True)` returns 1 (Python truthiness), but
        # invariant #41 documents strict bool-vs-int separation
        # for settings — `_validate_settings` enforces it on the
        # disk-load path, this validator now does the same for
        # the agent-API path. Without this, `set-setting
        # min_primer_binding=true` silently succeeded with value 1.
        if isinstance(value, bool):
            return None, "must be int (got bool)"
        result = _coerce_int(value, name="value")
        if isinstance(result, str):
            return None, result
        if not (lo <= result <= hi):
            return None, f"must be in [{lo}, {hi}]"
        return result, None
    return _v


def _settings_validator_min_len_4_or_6(value):
    result = _coerce_int(value, name="value")
    if isinstance(result, str):
        return None, result
    if result not in (4, 6):
        return None, "must be 4 or 6"
    return result, None


def _settings_validator_custom_enzymes_csv(value):
    """Comma-separated list of enzyme names, each in the combined
    catalog (built-in NEB ∪ user-added custom enzymes). Whitespace
    tolerated; duplicates silently collapsed.

    Defensive parse — we'd rather drop an unknown name than reject the
    whole list, so a typo or a HF-variant rename doesn't strand the
    user. Returns the canonicalised CSV form (sorted, deduped, valid
    names only)."""
    if value is None or value == "":
        return "", None
    if not isinstance(value, str):
        return None, "must be a comma-separated string of enzyme names"
    raw_names = [
        s.strip() for s in value.replace(";", ",").split(",")
        if s and s.strip()
    ]
    catalog = _state._all_enzymes_hook()
    valid: list[str] = []
    for nm in raw_names:
        if nm in catalog and nm not in valid:
            valid.append(nm)
    return ",".join(sorted(valid)), None


def _settings_validator_enzyme_name_list(value):
    """A LIST of enzyme names, each in the combined catalog. Accepts a
    comma-separated string too, and canonicalises to a sorted, deduped list.

    **An unknown name is REFUSED, not dropped** — the opposite of
    `_settings_validator_custom_enzymes_csv` above, and deliberately so.
    That one feeds a display filter, where dropping a typo costs the user a
    missing overlay they can see. This one feeds the codon optimiser's
    forbidden-site scrub (`_codon_forbidden_sites`), where silently dropping
    a name means the site is NOT scrubbed and survives into DNA the user
    then orders — a quiet wrong answer in synthesis output, which is the
    failure class this project refuses to ship. Name the bad entry instead."""
    if value is None or value == "":
        return [], None
    if isinstance(value, str):
        raw = [s.strip() for s in value.replace(";", ",").split(",")
               if s and s.strip()]
    elif isinstance(value, (list, tuple)):
        raw = [str(s).strip() for s in value if str(s).strip()]
    else:
        return None, ("must be a list of enzyme names (or a "
                      "comma-separated string)")
    catalog = _state._all_enzymes_hook()
    unknown = [nm for nm in raw if nm not in catalog]
    if unknown:
        return None, (f"unknown enzyme(s): {', '.join(sorted(set(unknown)))}"
                      " — see `list-enzymes` for the catalog. Refused rather "
                      "than dropped: a forbidden site that is silently not "
                      "scrubbed ends up in ordered DNA.")
    return sorted(set(raw)), None


def _settings_validator_collection_name(value):
    """Empty string / null is allowed to clear the active collection.
    Otherwise route through `_normalize_collection_name`."""
    if value is None or value == "":
        return "", None
    norm = _normalize_collection_name(value)
    if norm is None:
        return None, "invalid collection name"
    return norm, None


def _settings_validator_grammar_id(value):
    if not isinstance(value, str) or not value:
        return None, "must be a non-empty string"
    # Cap defensively; grammar IDs are short identifiers.
    if len(value) > 100:
        return None, "too long (max 100 chars)"
    return value, None


def _settings_validator_text(max_len: int = 400):
    """Free text, bounded and control-character-free. `_sanitize_label` is
    deliberately NOT used: these values are prompts / model tags / slugs where
    the exact characters matter, so the validator REFUSES bad input rather
    than silently rewriting it into something the user did not type."""
    def _v(value):
        if value is None:
            return "", None
        if not isinstance(value, str):
            return None, "must be a string"
        if len(value) > max_len:
            return None, f"too long (max {max_len} chars)"
        if any(ord(ch) < 32 and ch not in "\t\n" for ch in value):
            return None, "must not contain control characters"
        return value, None
    return _v


def _settings_validator_choice(*options: str):
    """One of a fixed set. The options are echoed in the error, because an
    agent that cannot see the vocabulary guesses, and a guess that lands on a
    neighbouring word changes behaviour silently."""
    allowed = tuple(options)

    def _v(value):
        if not isinstance(value, str):
            return None, f"must be one of {', '.join(allowed)}"
        got = value.strip().lower()
        if got not in allowed:
            return None, (f"{value!r} is not valid; must be one of "
                          f"{', '.join(allowed)}")
        return got, None
    return _v


def _settings_validator_float_range(lo: float, hi: float):
    def _v(value):
        # Reject bool before int: `float(True)` is 1.0, and [PIT] bool-vs-int
        # separation applies here exactly as in `_settings_validator_int_range`.
        if isinstance(value, bool):
            return None, "must be a number (got bool)"
        if not isinstance(value, (int, float)):
            return None, "must be a number"
        val = float(value)
        if val != val or val in (float("inf"), float("-inf")):
            return None, "must be a finite number"
        if not (lo <= val <= hi):
            return None, f"must be between {lo} and {hi}"
        return val, None
    return _v


def _settings_validator_text_list(max_items: int = 500, max_len: int = 200):
    def _v(value):
        if value is None:
            return [], None
        if not isinstance(value, list):
            return None, "must be a list of strings"
        if len(value) > max_items:
            return None, f"too many entries (max {max_items})"
        out: list[str] = []
        for item in value:
            if not isinstance(item, str):
                return None, "must be a list of strings"
            if len(item) > max_len:
                return None, f"entry too long (max {max_len} chars)"
            if any(ord(ch) < 32 for ch in item):
                return None, "entries must not contain control characters"
            out.append(item)
        return out, None
    return _v


# ── Settings the agent may NOT write, and WHY ────────────────────────────────
# `get-settings` reports these by key + reason so an agent can SEE the whole
# surface without being handed the dangerous half of it. Visibility and
# control are separated on purpose ([INV-249]):
#
#   credential         — a secret. Reported as `configured: true|false`
#                        (presence only); the VALUE is never returned.
#   egress             — arms a network capability. Withheld because the
#                        protection is two-key: the human arms the gate, the
#                        agent makes the call. An agent that can do both has
#                        escalated itself — this is exactly the side door
#                        [INV-240] closed, where a sandbox reproduction
#                        re-armed these and pointed `searxng_base_url` at the
#                        cloud-metadata address 169.254.169.254.
#   target             — retargets a network host or a filesystem root the
#                        app then executes or writes against.
#   capability         — arms or steers an ACTOR that can act: a local
#                        model's tool use, its write policy, the system
#                        prompt that steers it, or an automatic connection
#                        to physical hardware. Same two-key rule as `egress`
#                        — an agent that can arm a second agent and then let
#                        it write has escalated itself by proxy. These are
#                        exactly `_MIGRATE_TRUST_SETTING_KEYS`, the set a
#                        RECEIVED migrate archive is also not allowed to
#                        decide, and the two registries are kept from
#                        contradicting each other by
#                        `test_audit_2026_12_17.py::TestTrustKeySetDoesNotDrift`.
#   dedicated_endpoint — writable, just not through this door; the endpoint
#                        that owns it does the referential checks.
#   internal           — session bookkeeping, not a user preference.
_AGENT_SETTINGS_WITHHELD: "dict[str, tuple[str, str]]" = {
    "brave_search_api_key":       ("credential", "Brave Search API key"),
    "patentsview_api_key":        ("credential", "PatentsView API key"),
    "plasmidsaurus_client_id":    ("credential", "Plasmidsaurus client id"),
    "plasmidsaurus_client_secret": ("credential",
                                    "Plasmidsaurus client secret"),
    "allow_online_lookups":       ("egress",
                                   "arms NCBI/online record lookups"),
    "allow_online_search":        ("egress", "arms online BLAST / web search"),
    "hmm_db_allow_http":          ("egress",
                                   "permits plain-HTTP HMM database fetch"),
    "searxng_base_url":           ("egress",
                                   "SSRF-shaped: the URL searches are sent to"),
    "ot2_host":                   ("target",
                                   "network address of the OT-2 robot"),
    "babs_tools_enabled":         ("capability",
                                   "arms the local model's in-process tool "
                                   "use"),
    "babs_autonomy":              ("capability",
                                   "the local model's WRITE policy once "
                                   "armed"),
    "babs_system":                ("capability",
                                   "the system prompt steering an actor that "
                                   "can take actions"),
    "ot2_autoconnect":            ("capability",
                                   "auto-connects to physical lab hardware"),
    "babs_home":                  ("target",
                                   "filesystem root of the babs engine "
                                   "checkout that SpliceCraft shells"),
    "hmm_db_path":                ("target", "HMM database storage root"),
    "active_codon_table":         ("dedicated_endpoint",
                                   "set-active-codon-table"),
    "active_parts_bin":           ("dedicated_endpoint",
                                   "set-active-parts-bin"),
    "active_primer_collection":   ("dedicated_endpoint",
                                   "set-active-primer-collection"),
    "active_project":             ("dedicated_endpoint",
                                   "set-active-experiment-project"),
    "hmm_db_active_id":           ("dedicated_endpoint",
                                   "set-active-hmm-database"),
    "crash_recovery_seen":        ("internal", "crash-recovery prompt state"),
    "last_known_latest":          ("internal", "update-check cache"),
    "last_seen_version":          ("internal", "update-check cache"),
    "last_update_check_ts":       ("internal", "update-check cache"),
    "linear_layout":              ("internal",
                                   "obsolete: dropped from the allowlist "
                                   "2026-05-08, flag is the only linear "
                                   "layout"),
}

# Allowlist of user-facing toggle settings the agent may read / write.
# Infrastructure caches (`last_known_latest`, `last_seen_version`,
# `last_update_check_ts`, `hmm_db_path`) are deliberately excluded —
# those are session bookkeeping, not user preferences.
_AGENT_SETTINGS_ALLOWLIST: "dict[str, tuple]" = {
    # key: (validator, default)
    "show_feature_tooltips": (_settings_validator_bool,                  False),
    "click_debug":           (_settings_validator_bool,                  False),
    "check_updates":         (_settings_validator_bool,                  True),
    "show_restr":            (_settings_validator_bool,                  False),
    "restr_unique_only":     (_settings_validator_bool,                  True),
    "show_connectors":       (_settings_validator_bool,                  False),
    "restr_min_len":         (_settings_validator_min_len_4_or_6,        6),
    "restr_custom_enzymes":  (_settings_validator_custom_enzymes_csv,    ""),
    "restr_use_custom_list": (_settings_validator_bool,                  False),
    "min_primer_binding":    (_settings_validator_int_range(1, 60),      15),
    "sanger_min_phred":      (_settings_validator_int_range(0, 93),      20),
    "active_collection":     (_settings_validator_collection_name,       ""),
    "active_enzyme_collection": (_settings_validator_collection_name,     ""),
    "active_grammar":        (_settings_validator_grammar_id,            "gb_l0"),
    "constructor_filter_by_grammar": (_settings_validator_bool,           True),
    # The forbidden-site list the codon optimiser scrubs by default. Without
    # it the two surfaces disagreed: the UI optimiser scrubbed the user's
    # configured enzymes (`_codon_forbidden_sites`), while `optimize-protein`
    # scrubbed nothing unless the caller passed `forbidden_motifs` — and the
    # agent could neither read the list to match it nor see that it differed.
    "codon_forbidden_enzymes": (_settings_validator_enzyme_name_list,
                                 ["BsaI"]),
    # Large-chromosome map LOD. Exposed because the right value depends on the
    # terminal and the molecule: a 200,000-feature chromosome is unusable
    # without aggregation (40 s per rotation) and a 300-feature plasmid wants
    # every feature drawn. 0 disables aggregation.
    "map_lod_feature_threshold": (_settings_validator_int_range(0, 1_000_000),
                                   2000),
    # Three user-facing GUI toggles that had no agent read OR write — a human
    # could change them in Settings and `get-settings` would not even report
    # them (audit 2026-11-09). `ascii_map` matters most: it is the `[INV-134]`
    # fallback for a terminal that cannot render the braille map, so an agent
    # driving a remote session had no way to see or set the one switch that
    # decides whether the map is legible at all. The credential / egress keys
    # (`allow_online_*`, `hmm_db_allow_http`, the API keys, `ot2_host`) stay
    # OUT on purpose, and so do the `active_*` keys that have dedicated
    # endpoints.
    "ascii_map":             (_settings_validator_bool,                  False),
    "show_button_tooltips":  (_settings_validator_bool,                  True),
    # 0 means "use the layout default"; the cap mirrors the Settings spinner.
    "seq_panel_height":      (_settings_validator_int_range(0, 200),     0),
    # ── BABS assistant configuration ([INV-249]) ─────────────────────────
    # The whole BABS surface was agent-invisible: `babs-status` reads the
    # ENGINE checkout, nothing read or wrote the tab's own configuration. An
    # agent could therefore not see which model a Babs job would run on, nor
    # set one — the exact failure [INV-246] spent a round on, where jobs ran
    # on a silently different model than the user had configured. These are
    # local preferences: a model tag, a prompt, a policy. `babs_home` is NOT
    # here — it is a filesystem root the app shells, and stays withheld.
    "babs_model":            (_settings_validator_text(200),             ""),
    "babs_agent_model":      (_settings_validator_text(200),             ""),
    "babs_model_collection": (_settings_validator_text(200),             ""),
    "babs_learn_slug":       (_settings_validator_text(200),             ""),
    "babs_recall":           (_settings_validator_bool,                True),
    "babs_show_think":       (_settings_validator_bool,               False),
    "babs_temp":             (_settings_validator_float_range(0.0, 2.0), 0.7),
    "babs_agent_protocol":   (_settings_validator_choice(
                                  "auto", "native", "json"),          "auto"),
    # NOT here, and the omissions are the point: `babs_tools_enabled`,
    # `babs_autonomy`, `babs_system` and `ot2_autoconnect` all sit in
    # `_MIGRATE_TRUST_SETTING_KEYS` because they arm or steer an actor that
    # acts — a local model's tools, its write policy, its system prompt, or a
    # connection to physical hardware. The two-key rule that keeps the egress
    # gates human-only applies to them unchanged, and the drift guard in
    # `test_audit_2026_12_17.py` caught the first draft of this list getting
    # it wrong. They are withheld with reason `capability`.
    # ── OT-2 / labware ───────────────────────────────────────────────────
    "active_labware_collection":  (_settings_validator_collection_name,  ""),
    "active_protocol_collection": (_settings_validator_collection_name,  ""),
    # Notebook spellcheck dictionary — user vocabulary, no reach beyond it.
    "experiments_custom_dict": (_settings_validator_text_list(2000, 100), []),
}


# Allowlist keys whose VALUE NAMES A LOCAL ENTITY that must already exist.
# `[INV-254]`. The withheld-key refusal above says a `dedicated_endpoint`
# "does the referential checks this door cannot" — and that was true of
# exactly one key. `active_collection` routes through the guarded switch
# below; `active_enzyme_collection` has a dedicated endpoint that refuses an
# unknown name while `set-setting` accepted one with a 200, and the other
# three had no check at any door. A pointer at a collection that does not
# exist is not inert: `_active_enzyme_allowed_set` reads a MISSING collection
# as None, and None means "scan the full master catalog" — the exact hazard
# its own docstring names ("the widest possible answer, presented as theirs"),
# which the 2026-09-22 audit closed for unresolvable enzymes and left open for
# an unresolvable collection NAME.
#
# Resolvers take the cleaned value and return None when nothing matches.
_AGENT_SETTINGS_REFERENTS: "dict[str, tuple]" = {
    "active_enzyme_collection":   (_find_enzyme_collection, "enzyme collection"),
    "active_protocol_collection": (_find_protocol_collection, "protocol collection"),
    "active_labware_collection":  (_find_labware_collection, "labware collection"),
    "babs_model_collection":      (_find_model_collection, "model collection"),
    "active_grammar":             (lambda v: _all_grammars().get(v), "grammar"),
}

# The other side of that list, by name, so a key that names something and is
# NOT checked is a decision: `test_settings_referents_are_complete` fails on
# an `active_*` key absent from both tables.
_AGENT_SETTINGS_NO_REFERENT: "dict[str, str]" = {
    "active_collection": "routed through the guarded collection switch below, "
                         "which does the same check and more",
    "babs_model": "names an Ollama model on a server that may not be running; "
                  "existence is a network question, not a local one",
    "babs_agent_model": "names an Ollama model — see `babs_model`",
    "babs_learn_slug": "names a corpus inside the separate babs checkout, "
                       "which may not be installed",
}


@_agent_endpoint("cite")
def _h_cite(app, payload):
    """How to cite the version that is actually running — the agent-side
    counterpart of ``splicecraft --citation``, which was a CLI flag with no
    endpoint beside it (`[INV-254]`).

    Body: none. Returns ``{version, released, doi, doi_url, apa, bibtex,
    text}``. `apa` and `bibtex` are ready to paste; `text` is the whole block
    the CLI prints, including the note about concept-vs-version DOIs.

    The DOI is the **concept** DOI and always resolves to the newest release.
    To cite this exact version, open the record and pick it from the version
    list — `version` here is what is running, not what the DOI points at.
    """
    version = str(_state._sc_version or "")
    released = str(_state._sc_released or "")
    return {
        "ok":       True,
        "version":  version,
        "released": released,
        "doi":      _ZENODO_CONCEPT_DOI or None,
        "doi_url":  _citation_doi_url() or None,
        "apa":      _citation_apa(version, released),
        "bibtex":   _citation_bibtex(version, released),
        "text":     _citation_text(version, released),
    }


@_agent_endpoint("ledger-verify")
def _h_ledger_verify(app, payload):
    """Recompute the provenance ledger's hash chain and report whether it is
    intact. Body: none.

    Returns ``{ok, chain_intact, n_entries, head, first_broken_seq, reason,
    malformed_tail}``. `chain_intact` means every entry still hashes to its
    recorded value and links to the one before it — i.e. nothing has been
    edited or removed since it was written.

    **It does not mean the timestamps are true.** Every `ts` in the ledger is
    this machine's own clock, which this machine's owner can set. The chain
    proves ORDER and INTEGRITY, never wall-clock time; establishing that would
    need an anchor outside the machine, which the app deliberately does not
    provide. Report this result as "the chain is intact over N entries" and
    nothing stronger. See ``[INV-250]``."""
    import splicecraft_ledger as _ledger
    res = _ledger.verify_chain()
    return {
        "ok": True,
        "chain_intact": res["ok"],
        "n_entries": res["n_entries"],
        "head": res["head"],
        "first_broken_seq": res["first_broken_seq"],
        "reason": res["reason"],
        "malformed_tail": res["malformed_tail"],
        "records": "order and integrity only; timestamps are this machine's "
                   "own clock and are not externally anchored",
    }


@_agent_endpoint("ledger-tail")
def _h_ledger_tail(app, payload):
    """Return the most recent provenance entries, oldest first within the
    window. Body: ``{limit}`` (default 50, max 1000).

    Read-only by design. There is deliberately **no** endpoint that appends an
    arbitrary entry: an actor able to author its own ledger entries can author
    its own alibi, which would make the record worth less than none. Entries
    are written by the paths that actually mutate data."""
    import splicecraft_ledger as _ledger
    limit = payload.get("limit", 50)
    limit = _coerce_int(limit, name="limit") if limit is not None else 50
    if isinstance(limit, str):
        return ({"error": limit}, 400)
    limit = max(0, min(int(limit), 1000))
    entries = _ledger.read_entries(limit=limit)
    return {"ok": True, "entries": entries, "n": len(entries),
            "head": _ledger.head_hash()}


@_agent_endpoint("get-settings")
def _h_get_settings(app, payload):
    """Return every allowlisted user-toggle setting with its current value
    and default, PLUS the keys that exist and are deliberately not writable
    through this endpoint.

    Visibility and control are separated on purpose ([INV-249]). Before this,
    a withheld key was not merely read-only — it was INVISIBLE, so an agent
    could not tell "this setting does not exist" from "this setting exists and
    you may not have it", and could not report to a user why an online lookup
    was refused. `withheld` closes that without handing over the dangerous
    half: every entry carries a `reason` (`credential` / `egress` / `target` /
    `dedicated_endpoint` / `internal`) and a short `detail`; a
    `dedicated_endpoint` entry names the endpoint that owns the key.

    **A credential's VALUE is never returned** — only `configured: true|false`,
    so an agent can say "no Plasmidsaurus credentials are set" without being
    able to read or exfiltrate one. `configured` is computed from presence and
    non-emptiness alone."""
    out = {}
    for key, (_validator, default) in _AGENT_SETTINGS_ALLOWLIST.items():
        out[key] = {
            "value":   _get_setting(key, default),
            "default": default,
        }
    withheld: dict = {}
    for key, (reason, detail) in _AGENT_SETTINGS_WITHHELD.items():
        info: dict = {"reason": reason, "detail": detail}
        if reason == "credential":
            # Presence ONLY. Never the value, never its length (a length is a
            # brute-force hint), never a prefix.
            try:
                raw = _get_setting(key, "")
            except Exception:  # noqa: BLE001 - visibility must not raise
                raw = ""
            info["configured"] = bool(
                raw if not isinstance(raw, str) else raw.strip())
        if reason == "dedicated_endpoint":
            info["endpoint"] = detail
        withheld[key] = info
    return {"ok": True, "settings": out, "withheld": withheld,
            "writable": sorted(_AGENT_SETTINGS_ALLOWLIST)}


@_agent_endpoint("set-setting", write=True)
def _h_set_setting(app, payload):
    """Persist a single user-toggle setting. Body: ``{key, value}``.
    `key` must be in the allowlist (see `get-settings`); `value` is
    type-checked + range-checked per the key's validator. Persists
    via `_set_setting`. Live in-memory app state mirrors are NOT
    refreshed here — the change takes effect on the next session
    restart for most toggles. (The GUI re-applies certain toggles
    immediately via dedicated action methods; mirroring that
    semantically across the agent surface would require dispatching
    each key to a UI-thread handler. Out of scope for v1.)

    Marked ``write=True`` so it requires the agent-API bearer token
    same as the other mutating endpoints (closes inconsistency where
    settings.json could be mutated token-free)."""
    key = payload.get("key")
    if not isinstance(key, str) or not key:
        return ({"error": "missing or non-string 'key'"}, 400)
    if key not in _AGENT_SETTINGS_ALLOWLIST:
        # A withheld key is refused by NAME and REASON, not as "unknown"
        # ([INV-249]). "Unknown setting" sends a caller off to invent the key
        # some other way — which is how `restore-backup` became a side door
        # around this very gate ([INV-240]). Saying "this exists and you may
        # not write it, because X" is both more honest and more useful: for a
        # `dedicated_endpoint` key it names the endpoint that DOES work.
        held = _AGENT_SETTINGS_WITHHELD.get(key)
        if held is not None:
            reason, detail = held
            if reason == "dedicated_endpoint":
                msg = (f"{key!r} is not writable here; use the "
                       f"{detail!r} endpoint, which does the referential "
                       f"checks this door cannot")
            elif reason == "credential":
                msg = (f"{key!r} is a credential and is never writable "
                       f"through the agent API ({detail}) — set it in "
                       f"Settings. `get-settings` reports whether one is "
                       f"configured, never its value")
            elif reason == "egress":
                msg = (f"{key!r} arms a network capability ({detail}) and is "
                       f"human-only by design: the agent must not be able to "
                       f"both arm the gate and make the call. Ask the user to "
                       f"enable it in Settings")
            elif reason == "capability":
                msg = (f"{key!r} arms or steers an actor that can act "
                       f"({detail}) and is human-only by design: an agent "
                       f"that can arm a second agent and then let it write "
                       f"has escalated itself by proxy. Ask the user to set "
                       f"it in Settings")
            elif reason == "target":
                msg = (f"{key!r} retargets where SpliceCraft connects or "
                       f"writes ({detail}) and is human-only by design")
            else:
                msg = (f"{key!r} is internal session bookkeeping ({detail}), "
                       f"not a user preference")
            return ({"error": msg, "key": key, "reason": reason,
                      "writable": sorted(_AGENT_SETTINGS_ALLOWLIST)}, 403)
        return ({"error": f"unknown setting {key!r}",
                  "available": list(_AGENT_SETTINGS_ALLOWLIST)}, 400)
    validator, _default = _AGENT_SETTINGS_ALLOWLIST[key]
    cleaned, err = validator(payload.get("value"))
    if err is not None:
        return ({"error": f"{key!r}: {err}"}, 400)
    # A pointer may be CLEARED (empty = "none selected"), but it may not be
    # aimed at something that does not exist. See `_AGENT_SETTINGS_REFERENTS`.
    referent = _AGENT_SETTINGS_REFERENTS.get(key)
    if referent is not None and cleaned:
        _resolve, _noun = referent
        if _resolve(cleaned) is None:
            return ({"error": f"no {_noun} named {cleaned!r} — {key!r} would "
                              f"point at nothing. Create it first, or pass an "
                              f"empty value to clear the pointer.",
                     "key": key, "value": cleaned}, 404)
    if key == "active_collection":
        # The pointer alone is not the switch: `plasmid_library.json` still
        # held the OLD collection, so the next ordinary save mirrored those
        # plasmids into the NEW active collection and erased what it held
        # (audit 2026-09-22). Route through the one guarded switch.
        if not cleaned:
            return ({"error": "'active_collection' can't be cleared — an "
                              "empty pointer orphans the live library; use "
                              "set-active-collection {name}"}, 400)
        switch = _state._set_active_collection_endpoint_hook
        if switch is None:                        # pragma: no cover
            return ({"error": "collection switching unavailable"}, 500)
        body = {"name": cleaned}
        if "force" in payload:
            body["force"] = payload.get("force")
        res = switch(app, body)
        if isinstance(res, tuple):
            return res
        return {"ok": True, "key": key, "value": cleaned,
                "switched": True, **{k: v for k, v in res.items()
                                     if k not in ("ok",)}}
    _set_setting(key, cleaned)
    return {"ok": True, "key": key, "value": cleaned}


@_agent_endpoint("get-feature-colors")
def _h_get_feature_colors(app, payload):
    """Return the user's custom feature-type → colour overrides. Body: `{}`.

    Each entry maps a feature `type` (e.g. ``"CDS"``, ``"promoter"``) to a
    hex colour (``#RGB`` / ``#RRGGBB``). Types NOT listed fall back to the
    built-in palette — this endpoint reports only the user's overrides (the
    same set ``set-feature-color`` writes), so an empty map means "all
    types use their defaults"."""
    return {"ok": True, "feature_colors": _load_feature_colors()}


@_agent_endpoint("set-feature-color", write=True)
def _h_set_feature_color(app, payload):
    """Set or clear the render colour for a feature type. Body:
    ``{feature_type, color}`` — `color` is a hex string (``#1f77b4`` or the
    short ``#abc`` form). Pass ``{feature_type, clear: true}`` (or
    ``color: ""``/``null``) to REMOVE the override so the type falls back to
    the built-in palette. Persisted to ``feature_colors.json``; changes how
    that type renders on every map. Clearing a type that has no override
    returns 404."""
    # Validate the RAW value first: `_sanitize_feat_type` defaults None/""
    # to "misc_feature", which would silently set a colour for the wrong
    # type on a missing key.
    ft_raw = payload.get("feature_type")
    if not isinstance(ft_raw, str) or not ft_raw.strip():
        return ({"error": "missing or invalid 'feature_type'"}, 400)
    ft = _sanitize_feat_type(ft_raw)
    clear = _payload_bool(payload, "clear", False) or payload.get("color") in (None, "")
    color = None
    if not clear:
        color = _safe_color_for_write(payload.get("color"))
        if color is None:
            return ({"error":
                      "invalid 'color' (expected hex #RGB / #RRGGBB, "
                      "or a terminal palette ref color(0)-color(255))"}, 400)
    # RMW under the cache lock so a concurrent colour edit can't clobber.
    with _state._cache_lock:
        mapping = _load_feature_colors()
        if clear:
            if ft not in mapping:
                return ({"error":
                          f"no custom colour set for type {ft!r}"}, 404)
            del mapping[ft]
        else:
            assert color is not None       # validated above (else returned 400)
            mapping[ft] = color
        if (err := _agent_save_or_500(
                lambda: _save_feature_colors(mapping),
                "Feature colors")) is not None:
            return err
    return {"ok": True, "feature_type": ft, "color": color, "cleared": clear,
            "ignored": _agent_ignored_keys(
                payload, {"feature_type", "color", "clear"})}


def _parts_bin_entry_summary(p: dict) -> dict:
    """Compact view of a parts-bin row for list endpoints. Drops the
    `gb_text` blob so a 500-entry bin doesn't return 50+ MB; agents
    that need full text call `get-part`."""
    return {
        "name":     p.get("name", ""),
        "type":     p.get("type", ""),
        "level":    p.get("level", 0),
        "position": p.get("position", ""),
        "grammar":  p.get("grammar", ""),
        "oh5":      p.get("oh5", ""),
        "oh3":      p.get("oh3", ""),
        "size":     int(p.get("size") or len(str(p.get("sequence") or ""))),
    }


def _agent_parts_bin_list(bin_name):
    """SC-M: the parts belonging to bin `bin_name`. Returns ``(list, None)``
    or ``(None, (error_dict, status))``. ``bin_name`` empty / None → the ACTIVE
    bin (live); a named bin → ITS OWN stored ``parts`` (so a bin is a real
    partition for reads), 404 if it doesn't exist. Parallels
    `_agent_primer_collection_list`."""
    if bin_name in (None, ""):
        return list(_iter_parts_bin_readonly()), None
    if not isinstance(bin_name, str):
        return None, ({"error": "'bin' must be a string"}, 400)
    b = _find_parts_bin(bin_name.strip())
    if b is None:
        return None, ({"error":
                        f"no parts bin named {bin_name.strip()!r}"}, 404)
    return list(b.get("parts") or []), None


@_agent_endpoint("list-parts")
def _h_list_parts(app, payload):
    """List parts in a parts bin. Optional body:
    ``{bin?, grammar?: str, level?: int, position?: str}``. Pass ``{bin: "X"}``
    to list only bin X's OWN parts (SC-M); omit it for the active bin. Returns
    compact rows (no `gb_text`); call `get-part` for full content."""
    parts_src, berr = _agent_parts_bin_list(payload.get("bin"))
    if berr is not None:
        return berr
    assert parts_src is not None         # berr is None ⇒ parts_src is populated
    grammar = payload.get("grammar")
    level   = payload.get("level")
    position = payload.get("position")
    if level is not None:
        lvl = _coerce_int(level, name="level")
        if isinstance(lvl, str):
            return ({"error": lvl}, 400)
    else:
        lvl = None
    if grammar is not None and not isinstance(grammar, str):
        return ({"error": "'grammar' must be string"}, 400)
    if position is not None and not isinstance(position, str):
        return ({"error": "'position' must be string"}, 400)
    rows = []
    # `_parts_bin_entry_summary` builds a fresh dict from `p.get(...)` reads.
    for p in parts_src:
        if grammar and (p.get("grammar") or "") != grammar:
            continue
        if lvl is not None and int(p.get("level") or 0) != lvl:
            continue
        if position and (p.get("position") or "") != position:
            continue
        rows.append(_parts_bin_entry_summary(p))
    return {"ok": True, "parts": rows, "count": len(rows),
            "bin": (payload.get("bin") or "").strip()
                   if isinstance(payload.get("bin"), str) else ""}


@_agent_endpoint("get-part")
def _h_get_part(app, payload):
    """Fetch a single part by `name` (and optional `grammar` to
    disambiguate when two grammars carry a part with the same name).
    Returns the full entry including `gb_text` + `sequence` so the
    agent can parse it locally.

    Body: ``{name, grammar?, bin?}``. Pass ``{bin: "X"}`` to read bin X's own
    parts; omit it for the active bin — the same selector `list-parts` takes.
    Parts are keyed ``(name, grammar)`` PER BIN, so holding the same part name
    in two bins is the normal use of bins: without this the endpoint answered
    out of the active bin and returned a DIFFERENT part under the requested
    name, with HTTP 200 and nothing to signal the substitution (audit
    2026-11-09). The response echoes the resolved ``bin``."""
    name = _sanitize_label(payload.get("name"), max_len=200)
    if not name:
        return ({"error": "missing 'name'"}, 400)
    grammar = payload.get("grammar")
    if grammar is not None and not isinstance(grammar, str):
        return ({"error": "'grammar' must be string"}, 400)
    bin_in = payload.get("bin")
    parts_src, berr = _agent_parts_bin_list(bin_in)
    if berr is not None:
        return berr
    assert parts_src is not None         # berr is None ⇒ parts_src is populated
    for p in parts_src:
        if p.get("name") != name:
            continue
        if grammar and (p.get("grammar") or "") != grammar:
            continue
        out = {"ok": True, "part": p}
        if bin_in not in (None, ""):
            out["bin"] = str(bin_in)
        return out
    where = (f" in bin {str(bin_in)!r}" if bin_in not in (None, "")
             else " in the active bin")
    return ({"error": f"no part named {name!r}"
              + (f" in grammar {grammar!r}" if grammar else "") + where}, 404)


def _agent_part_dict(payload: dict) -> "dict | str":
    """Coerce + validate a parts-bin payload. Returns the cleaned
    dict or a string error message. Full parity with `PartEditModal`'s
    Edit-mode form: ``{name, sequence|gb_text, grammar?, type?, level?,
    position?, oh5?, oh3?, backbone?, marker?, fwd_primer?, rev_primer?,
    notes?}``. One of ``sequence``/``gb_text`` must be present so the part
    has content; everything else is optional. ``fwd_primer``/``rev_primer``
    are IUPAC DNA (≤1 kb) and their Tms are DERIVED on save (the modal
    never lets a user type a Tm directly)."""
    name = _sanitize_label(payload.get("name"), max_len=200)
    if not name:
        return "missing or non-string 'name'"
    grammar = payload.get("grammar", "")
    if grammar is not None and not isinstance(grammar, str):
        return "'grammar' must be a string"
    sequence = payload.get("sequence")
    gb_text  = payload.get("gb_text")
    if not isinstance(sequence, str) and not isinstance(gb_text, str):
        return "must provide 'sequence' or 'gb_text'"
    if sequence is not None and not isinstance(sequence, str):
        return "'sequence' must be a string"
    if gb_text is not None and not isinstance(gb_text, str):
        return "'gb_text' must be a string"
    clean_seq = ""
    if isinstance(sequence, str):
        clean_seq, seq_err = _sanitize_bases(sequence.upper())
        if seq_err:
            return f"'sequence' rejected: {seq_err}"
    elif isinstance(gb_text, str):
        try:
            rec = _gb_text_to_record(gb_text)
            clean_seq = str(rec.seq).upper()
        except Exception as exc:
            return f"gb_text parse failed: {exc}"
    if not clean_seq:
        return "no usable sequence after sanitisation"
    ptype = payload.get("type", "")
    if ptype is not None and not isinstance(ptype, str):
        return "'type' must be a string"
    level = _coerce_int(payload.get("level", 0), name="level")
    if isinstance(level, str):
        return level
    position = payload.get("position", "")
    if position is not None and not isinstance(position, str):
        return "'position' must be a string"
    oh5 = payload.get("oh5", "")
    oh3 = payload.get("oh3", "")
    for label, val in (("oh5", oh5), ("oh3", oh3)):
        if val is not None and not isinstance(val, str):
            return f"{label!r} must be a string"
    # Vector + domestication-primer fields — the PartEditModal exposes these
    # in its Edit mode (backbone / selection marker / forward + reverse
    # domestication primers), so the agent must be able to set them too. The
    # Tms are DERIVED from the primer sequences (matching the modal, which
    # never lets the user type a Tm directly), so they're not request params.
    backbone = payload.get("backbone", "")
    marker   = payload.get("marker", "")
    for label, val in (("backbone", backbone), ("marker", marker)):
        if val is not None and not isinstance(val, str):
            return f"{label!r} must be a string"
    clean_fwd = clean_rev = ""
    for label, raw in (("fwd_primer", payload.get("fwd_primer", "")),
                        ("rev_primer", payload.get("rev_primer", ""))):
        if raw in (None, ""):
            continue
        if not isinstance(raw, str):
            return f"{label!r} must be a string"
        cleaned, perr = _sanitize_bases(raw.upper(), max_len=1000)
        if perr:
            return f"{label!r} rejected: {perr}"
        if label == "fwd_primer":
            clean_fwd = cleaned
        else:
            clean_rev = cleaned

    def _tm(seq: str) -> float:
        if not seq:
            return 0.0
        tm = _primer_tm_safe(seq)
        return round(float(tm), 1) if tm is not None else 0.0

    notes = _sanitize_note(payload.get("notes", ""))
    return {
        "name":       name,
        "grammar":    _sanitize_label(grammar),
        "type":       _sanitize_label(ptype),
        "level":      int(level),
        "position":   _sanitize_label(position),
        "oh5":        (oh5 or "").upper(),
        "oh3":        (oh3 or "").upper(),
        "backbone":   _sanitize_label(backbone, max_len=120),
        "marker":     _sanitize_label(marker, max_len=120),
        "fwd_primer": clean_fwd,
        "rev_primer": clean_rev,
        "fwd_tm":     _tm(clean_fwd),
        "rev_tm":     _tm(clean_rev),
        "sequence":   clean_seq,
        "size":       len(clean_seq),
        "gb_text":    gb_text if isinstance(gb_text, str) else "",
        "notes":      notes or "",
        "date":       _datetime.now().strftime("%Y-%m-%d"),
    }


@_agent_endpoint("create-part", write=True)
def _h_create_part(app, payload):
    """Add a part to a parts bin. Body: see `_agent_part_dict` for the part
    schema, plus optional ``{bin}``.

    Without ``bin`` the part lands in the ACTIVE bin. With ``bin`` it's filed
    into that NAMED bin — and if the bin doesn't exist the call FAILS with 404
    (create it first with `create-parts-bin`). SC-M: ``bin`` used to be
    silently ignored, so a part the caller believed was filed into a project
    bin actually landed in the active one. Returns 409 if a part with the same
    ``(name, grammar)`` already exists in the target bin."""
    p = _agent_part_dict(payload)
    if isinstance(p, str):
        return ({"error": p}, 400)
    bin_in = payload.get("bin")
    # Sweep #26: RMW under `_state._cache_lock`.
    with _state._cache_lock:
        if bin_in not in (None, ""):
            if not isinstance(bin_in, str):
                return ({"error": "'bin' must be a string"}, 400)
            bin_name = bin_in.strip()
            if bin_name != (_get_active_parts_bin_name() or ""):
                # File into a SPECIFIC non-active named bin: write its stored
                # parts list directly (the live parts_bin.json mirror belongs
                # to the ACTIVE bin and must stay untouched).
                bins = _load_parts_bin_collections()
                tgt = next((b for b in bins
                            if (b.get("name") or "") == bin_name), None)
                if tgt is None:
                    return ({"error":
                              f"no parts bin named {bin_name!r}; create it "
                              f"with create-parts-bin"}, 404)
                bucket = tgt.setdefault("parts", [])
                for e in bucket:
                    if (e.get("name") == p["name"]
                            and (e.get("grammar") or "") == p["grammar"]):
                        return ({"error":
                                  f"part {p['name']!r} already exists in bin "
                                  f"{bin_name!r} (grammar {p['grammar']!r}); "
                                  f"use update-part or rename."}, 409)
                bucket.append(p)
                if (err := _agent_save_or_500(
                        lambda: _save_parts_bin_collections(bins),
                        "parts_bin_collections")) is not None:
                    return err
                out = {"ok": True, "name": p["name"],
                       "grammar": p["grammar"], "bin": bin_name}
                _agent_add_junction_warning(out, p)
                return out
            # bin == active → fall through to the mirrored active path.
        entries = _load_parts_bin()
        for e in entries:
            if (e.get("name") == p["name"]
                    and (e.get("grammar") or "") == p["grammar"]):
                return ({"error": (
                    f"part {p['name']!r} already exists in grammar "
                    f"{p['grammar']!r}; use update-part or rename."
                )}, 409)
        entries.append(p)
        if (err := _agent_save_or_500(
                lambda: _save_parts_bin(entries),
                "parts_bin")) is not None:
            return err
    out = {"ok": True, "name": p["name"], "grammar": p["grammar"],
           "bin": _get_active_parts_bin_name() or ""}
    _agent_add_junction_warning(out, p)
    return out


@_agent_endpoint("make-l0-part-from-fragment", write=True)
def _h_make_l0_part_from_fragment(app, payload):
    """Turn a saved synthetic fragment into a Level-0 PART **and the L0
    plasmid it lives on**, by cloning it into the grammar's entry vector. Body:
    ``{fragment, part_type, [grammar], [name], [bin], [collection],
    [product_name], [save_plasmid]}``.

    ``fragment`` is a library entry id or name — a FRAG built by Synthesis →
    L0 Fragment (or ``design-synthesis-fragment``), i.e. one already wrapped
    in the grammar's Type IIS ends. ``part_type`` is the position the part
    will occupy (``CDS``, ``Promoter``, …); its fusion overhangs come from
    THAT grammar's position table, never from guessing at the sequence — which
    is what makes the two-tier nested layout come out right. ``grammar``
    defaults to the active one; ``bin`` routes exactly as in `create-part`.

    The clone is SIMULATED, not assembled by hand ([INV-127]): both the
    fragment and the entry vector are digested with the grammar's enzyme, the
    released insert is ligated into the surviving backbone, and the circle is
    closed. Anything that can't happen is a 400 naming the cause — a plain
    (unwrapped) fragment, a part type this grammar doesn't define (the error
    lists the ones it does), a part type whose overhangs aren't on this
    fragment, or a grammar with no entry vector assigned. 409 if a part of
    that ``(name, grammar)`` already exists.

    **Both artifacts are kept**, because the point of cloning a fragment is to
    end up holding the plasmid: the part goes to the bin, and the circular L0
    plasmid is SAVED to the library (active collection, or the one named by
    ``collection``) with its construction lineage attached, so History shows
    the insert and the entry vector it came from. That save is delegated to
    `domesticate-part` — the same engine the GUI Domesticator uses — so there
    is one definition of what an L0 clone is. The plasmid is named
    ``<part> (L0)`` so it can't be mistaken for the FRAGMENT it came from
    (which usually sits in the library under the part's own name);
    ``product_name`` overrides that, and a clash gets a ``-2`` suffix rather
    than overwriting anything. Pass ``save_plasmid: false`` to file only the
    part.

    The part's stored ``sequence`` is the body BETWEEN its overhangs, matching
    what `create-part` and the Domesticator file — `oh5`/`oh3` are held apart
    and re-added by the assembly, so the part re-clones through
    `_clone_part_into_entry_vector` into the very plasmid saved here.

    ``via`` is an internal label for the log line only (the Constructor button
    routes through this same handler and passes ``"ui"``); it defaults to
    ``"agent"`` and changes nothing about what is built."""
    if not isinstance(payload, dict):
        return ({"error": "expected a JSON object body"}, 400)
    known = {"fragment", "part_type", "grammar", "name", "bin", "collection",
             "product_name", "save_plasmid", "via"}
    # A mistyped `bin`/`collection` would silently route the part or the
    # plasmid somewhere else and still answer ok (SC-D).
    if (derr := _agent_reject_dangerous_unknowns(payload, known)) is not None:
        return derr
    # Guard ONCE, up front (`domesticate-parts`' pattern): the delegated save
    # guards too, and finding out the canvas is dirty AFTER the part is filed
    # would leave the two artifacts out of step.
    guard = _agent_dirty_guard(app, payload)
    if guard is not None:
        return guard
    frag_ref = payload.get("fragment")
    if not isinstance(frag_ref, str) or not frag_ref.strip():
        return ({"error": "missing or non-string 'fragment' "
                 "(library entry id or name)"}, 400)
    part_type = payload.get("part_type")
    if not isinstance(part_type, str) or not part_type.strip():
        return ({"error": "missing or non-string 'part_type'"}, 400)
    entry = (_find_library_entry_by_id(frag_ref)
             or _find_library_entry_by_name(frag_ref))
    if entry is None:
        return ({"error": f"no library entry {frag_ref!r}"}, 404)
    gid = payload.get("grammar")
    if gid in (None, ""):
        gid = _get_setting("active_grammar", "gb_l0") or "gb_l0"
    if not isinstance(gid, str):
        return ({"error": "'grammar' must be a string"}, 400)
    # `_all_grammars()` is keyed BY id — iterating it yields keys, not dicts.
    grammar = _all_grammars().get(gid)
    if not isinstance(grammar, dict):
        return ({"error": f"no grammar {gid!r}"}, 404)
    vec = _get_entry_vector(gid)
    if not isinstance(vec, dict) or not str(vec.get("gb_text") or ""):
        return ({"error": f"grammar {gid!r} has no entry vector assigned — "
                 f"set one first (Settings → Entry Vectors, or "
                 f"set-entry-vector)."}, 400)
    save_plasmid = payload.get("save_plasmid", True)
    if not isinstance(save_plasmid, bool):
        return ({"error": "'save_plasmid' must be true or false"}, 400)
    # Confirm the destination EXISTS before anything is filed. `domesticate-
    # part`'s `_agent_resolve_save_dest` is still the resolver that routes the
    # save — this only moves the "no such collection" failure ahead of the
    # part, so a typo can't leave a part filed with no plasmid beside it.
    coll_in = payload.get("collection")
    if coll_in not in (None, ""):
        # Same resolution as every other endpoint here: normalise, then exact
        # match on the readonly cache view (mirrors `_find_collection`).
        coll_name = _normalize_collection_name(coll_in)
        if coll_name is None:
            return ({"error": "invalid 'collection'"}, 400)
        if not any(isinstance(c, dict) and c.get("name") == coll_name
                   for c in _iter_collections_readonly()):
            return ({"error": f"no collection named {coll_name!r}"}, 404)
    try:
        frag_rec = _gb_text_to_record(str(entry.get("gb_text") or ""))
        vec_rec = _gb_text_to_record(str(vec.get("gb_text") or ""))
    except Exception as exc:                       # noqa: BLE001 — reported
        return ({"error": f"could not parse a record: {exc}"}, 400)
    # A CIRCULAR entry is not a synthesis fragment, and digesting one as if it
    # were linear is not an error — it happily "releases" whatever sits
    # between two sites, so pointing this at a plasmid (pUPD2 itself, say)
    # would file its stuffer as a part. Refuse by name instead.
    if _record_is_circular(frag_rec):
        return ({"error":
                  f"{entry.get('name') or frag_ref!r} is a circular plasmid, "
                  f"not a linear synthesis fragment — this builds a part from "
                  f"a FRAG wrapped in {grammar.get('enzyme') or 'Type IIS'} "
                  f"ends (Synthesis → L0 Fragment)."}, 400)
    try:
        built = _l0_part_from_syn_fragment(
            str(frag_rec.seq), str(vec_rec.seq), grammar=grammar,
            part_type=part_type.strip(),
            name=str(payload.get("name") or entry.get("name") or "part"),
        )
    except ValueError as exc:
        return ({"error": str(exc)}, 400)
    # Delegate the actual filing so bin routing, the (name, grammar) dedup
    # and the save-failure path stay in ONE place (`create-part`).
    res = _h_create_part(app, {
        "name":     built["name"],
        "sequence": built["sequence"],
        "grammar":  built["grammar"],
        "type":     built["type"],
        "position": built["position"],
        "oh5":      built["oh5"],
        "oh3":      built["oh3"],
        "level":    0,
        "bin":      payload.get("bin"),
    })
    if isinstance(res, tuple):          # (error_dict, status) — pass through
        return res
    # ── The plasmid the part lives on ────────────────────────────────────
    # Delegated to `domesticate-part` (via the shared registry — this sibling
    # can't import the hub) rather than saving our own simulated record: that
    # handler already owns the two-tier nesting, the fail-loud "no stub"
    # policy, name/id dedup against the destination, the L0 lineage history
    # and collection routing. `_clone_part_into_entry_vector` under it
    # rebuilds the identical circle we simulated — pinned by
    # `test_the_filed_part_reclones_into_the_same_plasmid` — so delegating
    # costs a second digest and buys one definition of an L0 clone.
    saved: "dict | None" = None
    plasmid_error = ""
    if save_plasmid:
        dom = _state._AGENT_HANDLERS.get("domesticate-part")
        if dom is None:                 # registry gutted — should be unreachable
            plasmid_error = "the domesticate-part engine is unavailable"
        else:
            dres = dom[0](app, {
                "name":     built["name"],
                "sequence": built["sequence"],
                "oh5":      built["oh5"],
                "oh3":      built["oh3"],
                "grammar":  built["grammar"],
                "type":     built["type"],
                # Synthesised, not amplified: there are no domestication
                # primers to attach, and inventing some would put a PCR that
                # never happened into the construct's History.
                "collection":   payload.get("collection"),
                # Distinct from the FRAGMENT it was built from, which is
                # usually sitting in the library under exactly this name —
                # letting them collide would leave the user with "MyFrag" and
                # a dedup-suffixed "MyFrag-2" and no way to tell which is the
                # plasmid. Mirrors the Domesticator's "(domesticated)" tag.
                "product_name": (payload.get("product_name")
                                 or f"{built['name']} (L0)"),
                "force":        True,   # guarded once, at the top
            })
            if isinstance(dres, tuple):
                plasmid_error = str((dres[0] or {}).get(
                    "error", "the L0 plasmid could not be saved"))
                _log.warning("part.from_fragment: part %r filed but the "
                             "plasmid save failed: %s",
                             built["name"], plasmid_error)
            else:
                saved = dres
    via = payload.get("via")
    _log_event("part.from_fragment", grammar=gid, part_type=built["type"],
               nested=built["nested"], plasmid_saved=bool(saved),
               via="ui" if via == "ui" else "agent")
    out = dict(res)
    out.update({
        "part_type":   built["type"],
        "position":    built["position"],
        "oh5":         built["oh5"],
        "oh3":         built["oh3"],
        "insert_len":  built["insert_len"],
        "part_len":    len(built["sequence"]),
        "nested":      built["nested"],
        # The saved artifact's own length when there is one — the same circle
        # either way (`test_the_filed_part_reclones_into_the_same_plasmid`),
        # but a number that came off a real entry beats one that didn't.
        "plasmid_len": ((saved or {}).get("length")
                        or len(built["cloned_seq"])),
        "entry_vector": vec.get("name") or "",
        # The plasmid half of the result. `saved_id` is None when the part
        # filed but the plasmid didn't — reported rather than swallowed,
        # since the caller is now holding one artifact instead of two.
        "saved_name":  (saved or {}).get("saved_name"),
        "saved_id":    (saved or {}).get("saved_id"),
        "collection":  (saved or {}).get("collection"),
        "ignored":     _agent_ignored_keys(payload, known),
    })
    if plasmid_error:
        out["plasmid_error"] = plasmid_error
    return out


def _agent_add_junction_warning(out: dict, part: dict) -> None:
    """Warn — as the Part editor does — when this part's clone would carry a
    Type IIS site formed at a junction (CL8). Judged on the stub product, the
    same one the editor and "Copy Cloned Sequence" check; best-effort."""
    seq = str(part.get("sequence") or "")
    oh5, oh3 = str(part.get("oh5") or ""), str(part.get("oh3") or "")
    if not (seq and oh5 and oh3):
        return
    try:
        from splicecraft_cloning import _simulate_cloned_plasmid
        regen = _cloned_plasmid_regenerated_sites(
            _simulate_cloned_plasmid(seq, oh5, oh3, str(part.get("type") or "")),
            seq, oh5)
    except Exception:
        _log.debug("junction check failed for part %r", part.get("name"),
                   exc_info=True)
        return
    if regen:
        out["junction_sites"] = regen
        out.setdefault("warnings", []).append(
            f"a {', '.join(sorted({d['enzyme'] for d in regen}))} site forms "
            f"at a junction of this part's clone — it would be cut in its own "
            f"assembly. Re-domesticate to remove it.")


@_agent_endpoint("update-part", write=True)
def _h_update_part(app, payload):
    """Update an existing part. Body: `{name, grammar?, ...new fields}`.
    Lookup is by `(name, grammar)`; if grammar is omitted matches the
    first part by name across all grammars."""
    p_new = _agent_part_dict(payload)
    if isinstance(p_new, str):
        return ({"error": p_new}, 400)
    target_grammar = p_new["grammar"]
    # Sweep #26: RMW under `_state._cache_lock`.
    with _state._cache_lock:
        entries = _load_parts_bin()
        for i, e in enumerate(entries):
            if e.get("name") != p_new["name"]:
                continue
            if target_grammar and (e.get("grammar") or "") != target_grammar:
                continue
            # Preserve original date so update doesn't masquerade as add.
            p_new["date"] = e.get("date") or p_new["date"]
            entries[i] = p_new
            if (err := _agent_save_or_500(
                    lambda: _save_parts_bin(entries),
                    "parts_bin")) is not None:
                return err
            out = {"ok": True, "name": p_new["name"],
                   "grammar": p_new["grammar"]}
            _agent_add_junction_warning(out, p_new)
            return out
    return ({"error": (
        f"no part {p_new['name']!r}"
        + (f" in grammar {target_grammar!r}" if target_grammar else "")
    )}, 404)


@_agent_endpoint("create-parts-bin", write=True)
def _h_create_parts_bin(app, payload):
    """Create a new (empty) named parts bin (SC-M) — the parts-side parallel
    to `create-collection` / `create-primer-collection`. Body:
    ``{name, description?}``.

    Parts bins were creatable only in the GUI, so an agent could
    `set-active-parts-bin` to *switch* but not *make* one. To put a project's
    parts in their own bin: create it here, then file with
    ``create-part {bin}`` (or switch to it with `set-active-parts-bin`). A name
    already in use (case-insensitive) returns 409."""
    name = _normalize_collection_name(payload.get("name"))
    if name is None:
        return ({"error": "missing or invalid 'name'"}, 400)
    desc = _sanitize_note(payload.get("description"), max_len=2000)
    with _state._cache_lock:
        bins = _load_parts_bin_collections()
        if any((b.get("name") or "").strip().casefold() == name.casefold()
               for b in bins):
            return ({"error": f"parts bin {name!r} already exists"}, 409)
        bins.append({
            "name":        name,
            "description": desc,
            "parts":       [],
            "saved":       _date.today().isoformat(),
        })
        if (err := _agent_save_or_500(
                lambda: _save_parts_bin_collections(bins),
                "parts_bin_collections")) is not None:
            return err
    return {"ok": True, "name": name, "n_parts": 0,
            "ignored": _agent_ignored_keys(payload, {"name", "description"})}


@_agent_endpoint("rename-parts-bin", write=True)
def _h_rename_parts_bin(app, payload):
    """Rename a parts bin. Body: ``{name, new_name}``. Matching is
    case-insensitive; 404 if ``name`` is unknown, 409 if ``new_name``
    collides with another bin. If the renamed bin is the active one the
    active-pointer follows so later ``create-part`` mirrors land in the
    right slot. The parts parallel to ``rename-primer-collection``."""
    old_in = payload.get("name")
    if not isinstance(old_in, str) or not old_in.strip():
        return ({"error": "missing 'name'"}, 400)
    old = old_in.strip()
    new = _normalize_collection_name(payload.get("new_name"))
    if new is None:
        return ({"error": "missing or invalid 'new_name'"}, 400)
    with _state._cache_lock:
        bins = _load_parts_bin_collections()
        matched = next(
            (b.get("name") or "" for b in bins
             if (b.get("name") or "").strip().casefold() == old.casefold()),
            None)
        if matched is None:
            valid = sorted(b.get("name") or "" for b in bins if b.get("name"))
            return ({"error": f"unknown parts bin {old!r}; valid: {valid}"},
                    404)
        if (new.casefold() != matched.casefold()
                and any((b.get("name") or "").strip().casefold()
                        == new.casefold() for b in bins)):
            return ({"error": f"parts bin {new!r} already exists"}, 409)
        for b in bins:
            if (b.get("name") or "") == matched:
                b["name"] = new
                break
        if (err := _agent_save_or_500(
                lambda: _save_parts_bin_collections(bins),
                "parts_bin_collections")) is not None:
            return err
        if _get_active_parts_bin_name() == matched:
            _set_active_parts_bin_name(new)
            _state._settings_flush_sync_hook()
    _log_event("parts_bin.rename", old=matched, new=new, via="agent")
    return {"ok": True, "name": new, "renamed_from": matched}


@_agent_endpoint("delete-parts-bin", write=True)
def _h_delete_parts_bin(app, payload):
    """Delete a named parts bin + its parts. Body: ``{name}``. Refuses to
    delete the last remaining bin (one must always exist). Matching is
    case-insensitive. If the deleted bin was active, the first remaining
    bin is promoted to active and the live ``parts_bin.json`` mirror is
    swapped to its parts ([INV-83]). The parts parallel to
    ``delete-primer-collection`` / ``delete-experiment-project``."""
    name_in = payload.get("name")
    if not isinstance(name_in, str) or not name_in.strip():
        return ({"error": "missing 'name'"}, 400)
    name = name_in.strip()
    with _state._cache_lock:
        bins = _load_parts_bin_collections()
        matched = next(
            (b.get("name") or "" for b in bins
             if (b.get("name") or "").strip().casefold() == name.casefold()),
            None)
        if matched is None:
            valid = sorted(b.get("name") or "" for b in bins if b.get("name"))
            return ({"error": f"unknown parts bin {name!r}; valid: {valid}"},
                    404)
        if len(bins) <= 1:
            return ({"error":
                      "cannot delete the last remaining parts bin"}, 409)
        n = len(next((b.get("parts") or [] for b in bins
                      if (b.get("name") or "") == matched), []))
        remaining = [b for b in bins if (b.get("name") or "") != matched]
        if (err := _agent_save_or_500(
                lambda: _save_parts_bin_collections(remaining),
                "parts_bin_collections")) is not None:
            return err
        promoted = ""
        if _get_active_parts_bin_name() == matched:
            promoted = remaining[0].get("name") or ""
            _set_active_parts_bin_name(promoted or None)
            _state._settings_flush_sync_hook()
            parts = [p for p in (remaining[0].get("parts") or [])
                     if isinstance(p, dict)]
            try:
                # [INV-83] Mirror-swap to the promoted bin's parts.
                _safe_save_json_mirror(
                    _state._PARTS_BIN_FILE, parts, "Parts bin")
            except (OSError, RuntimeError) as exc:
                _log.warning(
                    "agent parts-bin-delete: mirror-swap to promoted bin "
                    "failed (self-heals on next reload): %s", exc)
            _state._parts_bin_cache = None
            _state._clear_assembly_fragment_cache_hook()
    _log_event("parts_bin.delete", name=matched,
                n_parts=n, via="agent", promoted=promoted)
    return {"ok": True, "deleted": matched, "n_parts": n,
            "promoted": promoted,
            "remaining": [b.get("name") or "" for b in remaining]}


@_agent_endpoint("move-part", write=True)
def _h_move_part(app, payload):
    """Move a part between bins without a create/delete round-trip (SC-M, the
    parts analog of `move-primer`). Body: ``{name|id, to, from?, grammar?}``.

    Identifies the part by ``name`` (+ optional ``grammar`` to disambiguate),
    removes it from ``from`` (auto-found if omitted; 409 if it's in more than
    one bin) and adds it to ``to`` — atomically, under one lock. The active
    bin's live mirror is re-synced when touched, so a move into/out of the
    active bin stays consistent. 404 if the part or a bin is missing; 409 on an
    ambiguous name or a ``(name, grammar)`` collision in ``to``."""
    if (derr := _agent_reject_dangerous_unknowns(
            payload, {"name", "id", "to", "from", "grammar"})) is not None:
        return derr
    to_in = payload.get("to")
    if not isinstance(to_in, str) or not to_in.strip():
        return ({"error": "missing 'to' (a parts bin name)"}, 400)
    to_name = to_in.strip()
    name = _sanitize_label(payload.get("name") or payload.get("id"),
                            max_len=200)
    if not name:
        return ({"error": "missing 'name' or 'id'"}, 400)
    grammar = payload.get("grammar")
    if grammar is not None and not isinstance(grammar, str):
        return ({"error": "'grammar' must be a string"}, 400)
    from_in = payload.get("from")

    def _match(pp):
        if pp.get("name") != name:
            return False
        if grammar and (pp.get("grammar") or "") != grammar:
            return False
        return True

    with _state._cache_lock:
        bins = _load_parts_bin_collections()
        by_name = {(b.get("name") or ""): b for b in bins}
        active = _get_active_parts_bin_name() or ""
        if to_name not in by_name:
            return ({"error":
                      f"no parts bin named {to_name!r}; create it with "
                      f"create-parts-bin"}, 404)
        if isinstance(from_in, str) and from_in.strip():
            from_name = from_in.strip()
            if from_name not in by_name:
                return ({"error": f"no parts bin named {from_name!r}"}, 404)
        elif from_in in (None, ""):
            cands = [bn for bn, b in by_name.items()
                     if any(_match(pp) for pp in (b.get("parts") or []))]
            if not cands:
                return ({"error": "part not found in any bin"}, 404)
            if len(cands) > 1:
                return ({"error": "part is in multiple bins — pass 'from'",
                          "bins": cands}, 409)
            from_name = cands[0]
        else:
            return ({"error": "'from' must be a string"}, 400)
        if from_name == to_name:
            return ({"error": f"part already in {to_name!r}"}, 409)
        src = by_name[from_name].get("parts") or []
        idxs = [i for i, pp in enumerate(src) if _match(pp)]
        if not idxs:
            return ({"error": f"part {name!r} not found in {from_name!r}"}, 404)
        if len(idxs) > 1:
            return ({"error":
                      f"{name!r} matches {len(idxs)} parts in {from_name!r} — "
                      f"pass 'grammar' to pick one"}, 409)
        part = dict(src[idxs[0]])
        tgt = by_name[to_name].setdefault("parts", [])
        if any(pp.get("name") == part.get("name")
               and (pp.get("grammar") or "") == (part.get("grammar") or "")
               for pp in tgt):
            return ({"error":
                      f"a part {part.get('name')!r} (grammar "
                      f"{part.get('grammar')!r}) already exists in "
                      f"{to_name!r}"}, 409)
        del by_name[from_name]["parts"][idxs[0]]
        tgt.append(part)
        if (err := _agent_save_or_500(
                lambda: _save_parts_bin_collections(bins),
                "parts_bin_collections")) is not None:
            return err
        # Re-sync the live mirror if the ACTIVE bin's parts changed. Idempotent
        # on the canonical record (writes the same parts back), and keeps
        # parts_bin.json from drifting from the bin it mirrors.
        #
        # The move is COMMITTED above (the bins file is the source of truth).
        # A mirror failure here used to answer 500 "save failed" for a move
        # that had happened, and left the pre-move parts in the cache for the
        # next parts save to write back over it — losing a part moved INTO the
        # active bin (audit 2026-09-22, D9). Re-seat the cache from the
        # committed bin instead; the next launch restores the file from it.
        mirror_warning = ""
        if active in (from_name, to_name) and active in by_name:
            ab = [p for p in (by_name[active].get("parts") or [])
                  if isinstance(p, dict)]
            try:
                _save_parts_bin(ab)
            except (OSError, RuntimeError) as exc:
                _state._parts_bin_cache = _typed_clone(ab)
                mirror_warning = (
                    f"the move IS saved, but the parts-bin file could not be "
                    f"refreshed ({_scrub_path(str(exc))}). This session and the "
                    f"next launch both read the bin from the saved collection.")
    out = {"ok": True, "name": name, "from": from_name, "to": to_name,
           "grammar": part.get("grammar"),
           "ignored": _agent_ignored_keys(
               payload, {"name", "id", "to", "from", "grammar"})}
    if mirror_warning:
        out["warnings"] = [mirror_warning]
    return out


def _agent_feature_dict(payload: dict) -> "dict | str":
    """Coerce + validate a feature-library payload. Schema:
    `{name, sequence, feature_type?, strand?, color?, notes?}`.
    Sequence is the canonical identity field for dedupe purposes.
    """
    name = _sanitize_label(payload.get("name"), max_len=200)
    if not name:
        return "missing or non-string 'name'"
    raw_seq = payload.get("sequence")
    if not isinstance(raw_seq, str) or not raw_seq.strip():
        return "missing or non-string 'sequence'"
    seq, seq_err = _sanitize_bases(raw_seq.upper())
    if seq_err:
        return f"'sequence' rejected: {seq_err}"
    if not seq:
        return "'sequence' empty after sanitisation"
    if len(seq) > 100_000:
        return "'sequence' too long (max 100 kb)"
    ftype = payload.get("feature_type", "misc_feature")
    if ftype is not None and not isinstance(ftype, str):
        return "'feature_type' must be a string"
    strand = _coerce_int(payload.get("strand", 1), name="strand")
    if isinstance(strand, str) or strand not in (-1, 0, 1):
        return "'strand' must be -1, 0, or 1"
    color = payload.get("color")
    if color is not None and not isinstance(color, str):
        return "'color' must be a string"
    notes = _sanitize_note(payload.get("notes", ""))
    return {
        "name":         name,
        "sequence":     seq,
        "feature_type": _sanitize_feat_type(ftype),
        "strand":       int(strand),
        "color":        _sanitize_label(color),
        "notes":        notes or "",
    }


@_agent_endpoint("list-feature-library")
def _h_list_feature_library(app, payload):
    """Return the feature library. Each item: ``{name, feature_type,
    strand, sequence_length, color}``. Sequences themselves can be
    long; agents needing the raw bases call `get-feature-library`.

    Named `list-feature-library` (not `list-features`) to avoid
    collision with the record-level feature endpoints (`add-feature`,
    `delete-feature`, `update-feature`, `get-feature`) which all
    operate on the LOADED record, not the persistent snippet library."""
    rows = []
    for e in _load_features():
        rows.append({
            "name":            e.get("name", ""),
            "feature_type":    e.get("feature_type", ""),
            "strand":          int(e.get("strand", 1)),
            "sequence_length": len(e.get("sequence", "") or ""),
            "color":           e.get("color", ""),
        })
    return {"ok": True, "features": rows, "count": len(rows)}


@_agent_endpoint("get-feature-library")
def _h_get_feature_library(app, payload):
    """Fetch a feature-library entry by (name, feature_type). Body:
    `{name, feature_type?}`. If feature_type is omitted, matches the
    first entry by name. Returns the full entry including `sequence`
    + `notes` so the agent can use it for downstream substring/BLAST
    matches.

    Named `get-feature-library` to disambiguate from `get-feature`
    which fetches a feature on the loaded record by idx."""
    name = _sanitize_label(payload.get("name"), max_len=200)
    if not name:
        return ({"error": "missing or non-string 'name'"}, 400)
    ftype = payload.get("feature_type")
    if ftype is not None and not isinstance(ftype, str):
        return ({"error": "'feature_type' must be a string"}, 400)
    for e in _load_features():
        if e.get("name") != name:
            continue
        if ftype and (e.get("feature_type") or "") != ftype:
            continue
        return {"ok": True, "feature": e}
    return ({"error": (
        f"no feature named {name!r}"
        + (f" of type {ftype!r}" if ftype else "")
    )}, 404)


@_agent_endpoint("create-feature-library", write=True)
def _h_create_feature_library(app, payload):
    """Add a feature snippet to the persistent feature library. Body:
    see `_agent_feature_dict` for the schema. Returns 409 if a
    feature with the same (name, feature_type) already exists — pick
    a different name or use `update-feature-library`.

    Named `create-feature-library` to disambiguate from `add-feature`
    which adds a feature to the loaded record."""
    f = _agent_feature_dict(payload)
    if isinstance(f, str):
        return ({"error": f}, 400)
    # Sweep #26: RMW under `_state._cache_lock`.
    with _state._cache_lock:
        entries = _load_features()
        for e in entries:
            if (e.get("name") == f["name"]
                    and (e.get("feature_type") or "") == f["feature_type"]):
                return ({"error": (
                    f"feature {f['name']!r} (type {f['feature_type']!r}) "
                    f"already exists; use update-feature or pick a "
                    f"different name."
                )}, 409)
        entries.append(f)
        if (err := _agent_save_or_500(
                lambda: _save_features(entries),
                "features")) is not None:
            return err
    return {"ok": True, "name": f["name"],
            "feature_type": f["feature_type"]}


@_agent_endpoint("list-feature-presets")
def _h_list_feature_presets(app, payload):
    """List the built-in feature presets — the shipped, GenBank-verified
    catalogue of common plasmid elements (markers, origins, promoters,
    terminators, polyA signals, reporters, tags, recombination sites).

    Body (all optional): ``{category, search, include_sequence}``.
    ``category`` must be one of the names in `categories`; ``search``
    matches name / type / category / description / aliases. Sequences are
    omitted unless ``include_sequence`` is true, because the full catalogue
    is ~35 kb of bases — fetch one with `get-feature-preset` instead.

    Presets are READ-ONLY and are NOT part of the user's feature library;
    `list-feature-library` still returns only the user's own entries. Copy
    one across with `import-feature-preset`."""
    category = payload.get("category")
    if category is not None and not isinstance(category, str):
        return ({"error": "'category' must be a string"}, 400)
    known = _preset_categories()
    if category and category not in known:
        return ({"error": (
            f"unknown category {category!r}; known: {list(known)}"
        )}, 400)
    search = payload.get("search")
    if search is not None and not isinstance(search, str):
        return ({"error": "'search' must be a string"}, 400)
    want_seq = payload.get("include_sequence", False)
    if not isinstance(want_seq, bool):
        # Strict, because it changes the response SHAPE. The sibling
        # `annotate-from-presets` validates its boolean the same way; two
        # endpoints in one family disagreeing about what a flag accepts is
        # exactly what an agent trips over.
        return ({"error": "'include_sequence' must be a boolean"}, 400)
    rows = []
    for p in _preset_features():
        if category and p.get("category") != category:
            continue
        if search and not _preset_matches(p, search):
            continue
        row = {
            "name":            p.get("name", ""),
            "feature_type":    p.get("feature_type", ""),
            "category":        p.get("category", ""),
            "strand":          int(p.get("strand", 1)),
            "color":           p.get("color", ""),
            "sequence_length": len(p.get("sequence", "") or ""),
            "description":     p.get("description", ""),
            "source":          p.get("source", ""),
            "aliases":         list(p.get("aliases") or []),
        }
        if want_seq:
            row["sequence"] = p.get("sequence", "")
        rows.append(row)
    return {"ok": True, "presets": rows, "count": len(rows),
            "categories": list(known)}


@_agent_endpoint("get-feature-preset")
def _h_get_feature_preset(app, payload):
    """Fetch one built-in preset by name, including its bases. Body:
    ``{name, feature_type?}``. Name match is exact but case-insensitive.
    404 when there is no such preset."""
    name = payload.get("name")
    if not isinstance(name, str) or not name.strip():
        return ({"error": "missing or non-string 'name'"}, 400)
    ftype = payload.get("feature_type")
    if ftype is not None and not isinstance(ftype, str):
        return ({"error": "'feature_type' must be a string"}, 400)
    preset = _find_preset(name, ftype)
    if preset is None:
        return ({"error": f"no preset named {name!r}"}, 404)
    return {"ok": True, "preset": preset}


@_agent_endpoint("import-feature-preset", write=True)
def _h_import_feature_preset(app, payload):
    """Copy one or more built-in presets into the user's feature library.

    Body: ``{name}`` OR ``{names: [...]}`` — passing both is a 400 rather
    than a silent choice. Repeats within ``names`` collapse to one import, so
    ``count`` always equals the number of entries the library gained.
    Each preset becomes an ordinary
    library entry (provenance folded into ``qualifiers.note``), replacing
    any existing entry with the same (name, feature_type) — the same
    latest-write-wins rule `create-feature-library` uses on a rename.
    404 if any requested name is unknown, and nothing is written in that
    case: the import is all-or-nothing rather than half-applied."""
    names = payload.get("names")
    if names is not None and payload.get("name") is not None:
        # Fail loud rather than pick one. A caller that sent both does not
        # agree with itself about what to import, and silently honouring
        # `names` while dropping `name` is the ignored-outcome-key footgun
        # the agent API has been bitten by before.
        return ({"error": "pass 'name' OR 'names', not both"}, 400)
    if names is None:
        one = payload.get("name")
        if not isinstance(one, str) or not one.strip():
            return ({"error": "missing 'name' or 'names'"}, 400)
        names = [one]
    if not isinstance(names, list) or not names:
        return ({"error": "'names' must be a non-empty list of strings"}, 400)
    if len(names) > 500:
        return ({"error": "'names' capped at 500 entries per call"}, 400)
    resolved: list[dict] = []
    missing: list[str] = []
    seen_keys: set = set()
    for n in names:
        if not isinstance(n, str) or not n.strip():
            return ({"error": "every entry in 'names' must be a string"}, 400)
        preset = _find_preset(n)
        if preset is None:
            missing.append(n)
            continue
        # De-duplicate on the resolved identity, not the spelling: "loxP"
        # twice, or "loxP" and "LOXP", are one import. Without this the
        # response reported `count: 2, replaced: 1` for a library that
        # gained exactly one entry, which is a lie an agent would act on.
        key = (preset.get("name"), preset.get("feature_type"))
        if key in seen_keys:
            continue
        seen_keys.add(key)
        resolved.append(preset)
    if missing:
        return ({"error": f"unknown preset(s): {missing}"}, 404)
    if not resolved:
        return ({"error": "no presets to import"}, 400)
    try:
        new_entries = [_preset_to_library_entry(p) for p in resolved]
    except (TypeError, ValueError) as exc:
        return ({"error": f"could not convert preset: {exc}"}, 400)
    # RMW under the cache lock so a concurrent feature write can't be lost.
    with _state._cache_lock:
        entries = _load_features()
        replaced = 0
        for entry in new_entries:
            key = (entry.get("name"), entry.get("feature_type"))
            before = len(entries)
            entries = [e for e in entries
                       if (e.get("name"), e.get("feature_type")) != key]
            replaced += before - len(entries)
            entries.append(entry)
        if (err := _agent_save_or_500(
                lambda: _save_features(entries),
                "features")) is not None:
            return err
    return {"ok": True, "imported": [e["name"] for e in new_entries],
            "count": len(new_entries), "replaced": replaced}


@_agent_endpoint("capture-features", write=True)
def _h_capture_features(app, payload):
    """Capture a plasmid's annotated features INTO the user's feature library,
    so they can be re-annotated onto other constructs. `[INV-254]`.

    Body: ``{names?: [...], types?: [...]}``. With no filter every
    non-``source`` feature is captured; ``names`` selects by label and
    ``types`` by feature type (both may be given, and a feature must match
    both to be taken).

    Captures from the LOADED record, like every other feature write
    (``add-feature``, ``update-feature``, ``delete-feature``). It takes no
    ``entry``: that parameter carries a works-under-``--read-only`` promise
    which a write cannot honour. To harvest a library entry, ``load-entry``
    it first.

    **This is the only way into the feature library besides
    ``import-feature-preset``.** ``add-feature`` / ``add-features`` annotate
    the LOADED RECORD and write nothing to the library; the two were easy to
    confuse because the library is what `list-feature-library` lists.

    Each captured feature becomes an ordinary library entry whose `sequence`
    is the feature's own 5'→3' DNA — reverse-strand features store the
    revcomp, and a spliced or origin-spanning feature is assembled in
    TRAVERSAL order, so an exon-joined gene captures as the gene and not as a
    cyclically rotated one (`[INV-182]` / `[INV-221]`; this is the same
    extraction the Add Feature modal's "Import from library plasmid" uses).

    Replaces any existing entry with the same ``(name, feature_type)`` —
    latest-write-wins, the rule ``import-feature-preset`` and
    ``create-feature-library`` already use. 404 if a requested `names` entry
    is not on the molecule, and nothing is written in that case: the capture
    is all-or-nothing rather than half-applied.

    Presets are NOT touched. They live in code, never in `features.json`, and
    only `_load_features_with_presets` ever merges the two for a read-only
    browse view — so what is saved here is the user's own library alone.
    """
    record = getattr(app, "_current_record", None)
    if record is None:
        return ({"error": "no plasmid loaded — load-entry or load-file "
                          "first, then capture from it"}, 400)

    names = payload.get("names")
    if names is not None:
        if not isinstance(names, list) or not names:
            return ({"error": "'names' must be a non-empty list of strings"}, 400)
        for n in names:
            if not isinstance(n, str) or not n.strip():
                return ({"error": "every entry in 'names' must be a string"}, 400)
    types = payload.get("types")
    if types is not None:
        if not isinstance(types, list) or not types:
            return ({"error": "'types' must be a non-empty list of strings"}, 400)
        for t in types:
            if not isinstance(t, str) or not t.strip():
                return ({"error": "every entry in 'types' must be a string"}, 400)

    try:
        extracted = _extract_feature_entries_from_record(record)
    except (TypeError, ValueError, AttributeError) as exc:
        return ({"error": f"could not read features: {exc}"}, 400)

    want_names = {n.strip().casefold() for n in names} if names else None
    want_types = {t.strip().casefold() for t in types} if types else None
    resolved: "list[dict]" = []
    seen_keys: set = set()
    for ent in extracted:
        nm = str(ent.get("name") or "")
        ft = str(ent.get("feature_type") or "")
        if want_names is not None and nm.strip().casefold() not in want_names:
            continue
        if want_types is not None and ft.strip().casefold() not in want_types:
            continue
        # Same identity-not-spelling dedupe as `import-feature-preset`: two
        # features with one name and type are one entry, and reporting
        # `count: 2` for a library that gained one is a lie a caller acts on.
        key = (nm, ft)
        if key in seen_keys:
            continue
        seen_keys.add(key)
        resolved.append(ent)

    if want_names is not None:
        found = {str(e.get("name") or "").strip().casefold() for e in resolved}
        unmatched = sorted(n for n in want_names if n not in found)
        if unmatched:
            return ({"error": f"no feature(s) named {unmatched} on this "
                              f"molecule", "unmatched": unmatched}, 404)
    if not resolved:
        return ({"error": "no features to capture (the molecule has none "
                          "matching, or carries only a 'source' feature)"}, 400)
    if len(resolved) > 500:
        return ({"error": f"capped at 500 features per call "
                          f"({len(resolved)} matched) — narrow it with "
                          f"'names' or 'types'", "matched": len(resolved)}, 400)

    # RMW under the cache lock so a concurrent feature write can't be lost.
    with _state._cache_lock:
        entries = _load_features()
        replaced = 0
        for entry in resolved:
            key = (entry.get("name"), entry.get("feature_type"))
            before = len(entries)
            entries = [e for e in entries
                       if (e.get("name"), e.get("feature_type")) != key]
            replaced += before - len(entries)
            entries.append(entry)
        if (err := _agent_save_or_500(
                lambda: _save_features(entries), "features")) is not None:
            return err
    return {"ok": True,
            "captured": [str(e.get("name") or "") for e in resolved],
            "count": len(resolved), "replaced": replaced}


@_agent_endpoint("update-feature-library", write=True)
def _h_update_feature_library(app, payload):
    """Update a feature-library entry, looked up by (name,
    feature_type). Body: every field in `_agent_feature_dict`'s
    schema; missing fields preserve existing values.

    Named `update-feature-library` (not `update-feature`) because
    `update-feature` is already taken by the record-level handler
    that edits features on the loaded plasmid map."""
    name = _sanitize_label(payload.get("name"), max_len=200)
    if not name:
        return ({"error": "missing or non-string 'name'"}, 400)
    ftype = payload.get("feature_type")
    if ftype is not None and not isinstance(ftype, str):
        return ({"error": "'feature_type' must be a string"}, 400)
    # Sweep #26: RMW under `_state._cache_lock`.
    with _state._cache_lock:
        entries = _load_features()
        target_idx = None
        for i, e in enumerate(entries):
            if e.get("name") != name:
                continue
            if ftype and (e.get("feature_type") or "") != ftype:
                continue
            target_idx = i
            break
        if target_idx is None:
            return ({"error": (
                f"no feature named {name!r}"
                + (f" of type {ftype!r}" if ftype else "")
            )}, 404)
        # Merge: take existing entry as base, overlay user-provided
        # fields. `_agent_feature_dict` requires sequence — patch it
        # to use the existing sequence if the payload omits it.
        base = entries[target_idx]
        merged = {**base, **payload}
        # Default sequence/feature_type from existing if missing.
        if "sequence" not in payload:
            merged["sequence"] = base.get("sequence", "")
        if "feature_type" not in payload:
            merged["feature_type"] = base.get("feature_type", "misc_feature")
        f = _agent_feature_dict(merged)
        if isinstance(f, str):
            return ({"error": f}, 400)
        entries[target_idx] = f
        if (err := _agent_save_or_500(
                lambda: _save_features(entries),
                "features")) is not None:
            return err
    return {"ok": True, "name": f["name"],
            "feature_type": f["feature_type"]}


@_agent_endpoint("delete-feature-library", write=True)
def _h_delete_feature_library(app, payload):
    """Remove a feature-library entry by (name, feature_type). Body:
    `{name, feature_type?}`. Named `delete-feature-library` so it
    doesn't collide with `delete-feature` (which removes a feature
    from the loaded record)."""
    name = _sanitize_label(payload.get("name"), max_len=200)
    if not name:
        return ({"error": "missing or non-string 'name'"}, 400)
    ftype = payload.get("feature_type")
    if ftype is not None and not isinstance(ftype, str):
        return ({"error": "'feature_type' must be a string"}, 400)
    # Sweep #26: RMW under `_state._cache_lock`.
    with _state._cache_lock:
        entries = _load_features()
        new_list = [
            e for e in entries
            if not (e.get("name") == name
                    and (not ftype or (e.get("feature_type") or "") == ftype))
        ]
        if len(new_list) == len(entries):
            return ({"error": (
                f"no feature named {name!r}"
                + (f" of type {ftype!r}" if ftype else "")
            )}, 404)
        if (err := _agent_save_or_500(
                lambda: _save_features(new_list),
                "features")) is not None:
            return err
    return {"ok": True, "removed": len(entries) - len(new_list)}


@_agent_endpoint("classify-part")
def _h_classify_part(app, payload):
    """Classify a candidate part by digest-overhang matching, without
    persisting. Body: ``{sequence, circular?: bool = true,
    features?: list}`` — same interface `_classify_part_from_plasmid`
    uses internally. Returns the (grammar, position, type, level,
    oh5, oh3) tuple if a match is found, or `match=null` if not.
    """
    seq = payload.get("sequence")
    if not isinstance(seq, str) or not seq.strip():
        return ({"error": "missing or non-string 'sequence'"}, 400)
    seq_clean = "".join(ch for ch in seq.upper()
                          if ch in "ACGTRYWSMKBDHVN")
    if not seq_clean:
        return ({"error": "no IUPAC bases in 'sequence'"}, 400)
    # Cap input size so a multi-MB paste can't pin the classifier on
    # multiple-grammar digest loops.
    if len(seq_clean) > 1_000_000:
        return ({"error": "sequence exceeds 1 Mbp cap for classifier"},
                413)
    circular = _payload_bool(payload, "circular", True)
    raw_feats = payload.get("features") or []
    if not isinstance(raw_feats, list):
        return ({"error": "'features' must be a list"}, 400)
    # Sweep #26: defense-in-depth length cap on the features list.
    # Pre-fix the only upstream bound was the 1 MiB body cap — a
    # payload of ~50k micro-dicts would saturate the classifier's
    # inner loops without exceeding the body cap.
    if len(raw_feats) > 10_000:
        return ({"error":
                  "'features' too long (max 10,000 entries)"}, 413)
    feats = [f for f in raw_feats if isinstance(f, dict)]
    try:
        result = _classify_part_from_plasmid(
            seq_clean, circular=circular, features=feats,
        )
    except Exception as exc:
        _log.exception("agent classify-part: classifier failed")
        return ({"error": f"classification failed: {_scrub_path(str(exc))}"},
                500)
    return {"ok": True, "match": result}


@_agent_endpoint("add-codon-table", write=True)
def _h_add_codon_table(app, payload):
    """Add or replace a codon-usage table. Body either fetches from
    Kazusa or stamps a raw dict directly:

      * Fetch:   ``{taxid: str, name?: str, source: "kazusa"}``
      * Genome:  ``{source: "genome", accession|taxid: str,
                   mode?: "heg"|"genome", name?: str}``
      * File:    ``{source: "file", path: str, mode?: "heg"|"genome",
                   name?: str}`` — build from a LOCAL CDS FASTA (offline)
      * TSV:     ``{source: "tsv", name: str, text: str, taxid?: str}`` —
                   a pasted / exported usage table (tab, comma or
                   whitespace delimited), parsed offline
      * Raw:     ``{name: str, taxid?: str, raw: {<codon>: count, ...}}``

    The Kazusa fetch is size-capped at `_KAZUSA_MAX_RESPONSE_BYTES`
    and timeout-bounded; the genome build downloads the CDS from the
    NCBI Datasets API (size-capped at `_NCBI_CDS_ZIP_MAX_BYTES`,
    default ``mode="heg"`` → ribosomal-protein bias); the raw path
    caps at 64 codons, validates each value is a non-negative int, and
    derives each codon's amino acid from the standard genetic code so
    the stored table is the canonical ``{codon: (aa, count)}`` shape the
    optimizer consumes (snag #17).

    The ``tsv`` source exists because `raw` cannot express the usual
    export: it takes integer counts, and a frequency-per-thousand table
    has fractional values. Choosing the count column and its scale is
    then the caller's problem, and it is the one decision with a recorded
    way to silently invert a host's codon preference — so it stays in
    `_parse_codon_tsv`, which decides it ONCE for the whole file.
    """
    source = payload.get("source", "user")
    if not isinstance(source, str):
        return ({"error": "'source' must be string"}, 400)
    if source == "kazusa":
        taxid_raw = payload.get("taxid")
        if not isinstance(taxid_raw, str) or not taxid_raw.strip():
            return ({"error": "'taxid' required for kazusa source"}, 400)
        taxid = _sanitize_label(taxid_raw, max_len=32)
        if not taxid or not taxid.isdigit():
            return ({"error": "'taxid' must be a digit string"}, 400)
        name_in = _sanitize_label(payload.get("name"), max_len=200)
        try:
            raw, msg = _codon_fetch_kazusa(taxid)
        except Exception as exc:
            _log.exception("agent add-codon-table: Kazusa fetch failed")
            return ({"error": f"Kazusa fetch failed: {_scrub_path(str(exc))}"}, 502)
        if raw is None:
            return ({"error": msg or "Kazusa returned no data"}, 502)
        display = name_in or f"Species (taxid {taxid})"
        try:
            entry = _codon_tables_add(display, taxid, raw, source="kazusa")
        except (OSError, RuntimeError) as exc:
            _log.exception("agent add-codon-table: save failed")
            _notify_save_failure(_state._LIVE_APP_REF.get(),
                                  "Codon tables", exc)
            return ({"error": f"save failed: {_scrub_path(str(exc))}"}, 500)
        return {"ok": True, "entry": {
            "name":   entry["name"],
            "taxid":  entry["taxid"],
            "source": entry["source"],
        }}
    if source == "genome":
        # Build from an NCBI genome's CDS — accession (GCF_…/GCA_…) or taxid.
        query_raw = payload.get("accession") or payload.get("taxid")
        if not isinstance(query_raw, str) or not query_raw.strip():
            return ({"error": "'accession' or 'taxid' required for genome "
                              "source"}, 400)
        query = _sanitize_accession(query_raw) or ""
        if not query:
            return ({"error": "invalid 'accession' or 'taxid'"}, 400)
        mode = payload.get("mode", "heg")
        if mode not in ("heg", "genome"):
            return ({"error": "'mode' must be 'heg' or 'genome'"}, 400)
        name_in = _sanitize_label(payload.get("name"), max_len=200)
        try:
            raw, msg, meta = _genome_build_codon_table(query, mode)
        except Exception as exc:
            _log.exception("agent add-codon-table: genome build failed")
            return ({"error": f"genome build failed: {_scrub_path(str(exc))}"}, 502)
        if raw is None or meta is None:
            return ({"error": msg or "genome build returned no data"}, 502)
        display = (name_in or meta.get("organism")
                   or meta.get("accession") or "Genome codon table")
        try:
            entry = _codon_tables_add(display, meta.get("taxid", ""), raw,
                                      source="genome")
        except (OSError, RuntimeError) as exc:
            _log.exception("agent add-codon-table: save failed")
            _notify_save_failure(_state._LIVE_APP_REF.get(),
                                  "Codon tables", exc)
            return ({"error": f"save failed: {_scrub_path(str(exc))}"}, 500)
        return {"ok": True, "message": msg, "entry": {
            "name":   entry["name"],
            "taxid":  entry["taxid"],
            "source": entry["source"],
        }}
    if source == "file":
        # Build from a LOCAL CDS FASTA on disk — offline, no NCBI.
        path_raw = payload.get("path")
        if not isinstance(path_raw, str) or not path_raw.strip():
            return ({"error": "'path' required for file source"}, 400)
        mode = payload.get("mode", "heg")
        if mode not in ("heg", "genome"):
            return ({"error": "'mode' must be 'heg' or 'genome'"}, 400)
        p = _sanitize_path(path_raw)
        if p is None:
            return ({"error": "invalid 'path'"}, 400)
        # Agent read-endpoint hardening: refuse an ancestor symlink redirect.
        ancestor_err = _check_agent_read_path_ancestors(p)
        if ancestor_err:
            return ({"error": ancestor_err}, 400)
        name_in = _sanitize_label(payload.get("name"), max_len=200)
        try:
            raw, msg, meta = _file_build_codon_table(p, mode)
        except Exception as exc:
            _log.exception("agent add-codon-table: file build failed")
            return ({"error": f"file build failed: {_scrub_path(str(exc))}"}, 502)
        if raw is None or meta is None:
            return ({"error": msg or "file build returned no data"}, 400)
        display = name_in or meta.get("organism") or "Codon table from file"
        try:
            entry = _codon_tables_add(display, meta.get("taxid", ""), raw,
                                      source="file")
        except (OSError, RuntimeError) as exc:
            _log.exception("agent add-codon-table: save failed")
            _notify_save_failure(_state._LIVE_APP_REF.get(),
                                  "Codon tables", exc)
            return ({"error": f"save failed: {_scrub_path(str(exc))}"}, 500)
        return {"ok": True, "message": msg, "entry": {
            "name":   entry["name"],
            "taxid":  entry["taxid"],
            "source": entry["source"],
        }}
    if source == "tsv":
        # A pasted / exported usage table, parsed by THE parser the Import
        # tab uses. This is not sugar over the `raw` path: `raw` takes
        # ``{codon: count}`` as non-negative INTEGERS, and the usual export
        # is frequency-per-thousand with fractional values (15.3 beside
        # 25.0). Getting those into `raw` means the caller first decides
        # which column is the count and how to scale it — the one decision
        # `_parse_codon_tsv` documents as having gone wrong before, scaling
        # the fractional rows by 1000 and leaving the whole-numbered ones
        # alone, putting one synonymy family 1000x apart and INVERTING the
        # host's codon preference. The optimizer this feeds is
        # mission-critical, so the scale decision stays in the one function
        # that has tests for it rather than being re-derived per caller.
        text = payload.get("text")
        if not isinstance(text, str) or not text.strip():
            return ({"error": "missing 'text' (the codon-usage table) for "
                              "tsv source"}, 400)
        if len(text) > _CODON_TSV_MAX_CHARS:
            return ({"error": f"'text' exceeds the {_CODON_TSV_MAX_CHARS:,}"
                              f"-character codon-table cap"}, 413)
        name_in = _sanitize_label(payload.get("name"), max_len=200)
        if not name_in:
            return ({"error": "missing 'name'"}, 400)
        try:
            raw = _parse_codon_tsv(text)
        except ValueError as exc:
            # The parser's messages name the offending line and why, and
            # they are the actionable part of the answer — surfaced rather
            # than flattened to "bad table", exactly as the Import tab's
            # status line does.
            return ({"error": f"codon table rejected: {exc}"}, 422)
        # A table that cannot encode some residue at all is refused HERE
        # rather than at design time: `_codon_optimize` raises only for a
        # protein that happens to contain the missing one, so a stored
        # partial table reads as fine until the first construct that needs
        # it. Same rule the Kazusa path has enforced since 2026-05-27, now
        # applied to arbitrary pasted text too ([INV-257]).
        gaps = _codon_table_missing_aas(raw)
        if gaps:
            return ({"error":
                      f"codon table rejected: no codon for "
                      f"{', '.join(gaps)} — a table that cannot encode a "
                      f"residue optimizes every protein WITHOUT it and then "
                      f"fails on the first one that needs it, naming the "
                      f"amino acid rather than the table. Paste the full "
                      f"usage table (all 64 codons, zero-count rows "
                      f"included).",
                      "missing_aas": gaps,
                      "n_codons": len(raw)}, 422)
        taxid_raw = payload.get("taxid", "")
        taxid = (_sanitize_label(taxid_raw, max_len=32) if taxid_raw else "")
        try:
            entry = _codon_tables_add(name_in, taxid, raw, source="user")
        except (OSError, RuntimeError) as exc:
            _log.exception("agent add-codon-table: save failed")
            _notify_save_failure(_state._LIVE_APP_REF.get(),
                                  "Codon tables", exc)
            return ({"error": f"save failed: {_scrub_path(str(exc))}"}, 500)
        return {"ok": True, "entry": {
            "name":   entry["name"],
            "taxid":  entry["taxid"],
            "source": entry["source"],
        }, "n_codons": len(raw)}
    # Raw path.
    name_in = _sanitize_label(payload.get("name"), max_len=200)
    if not name_in:
        return ({"error": "missing 'name'"}, 400)
    raw = payload.get("raw")
    if not isinstance(raw, dict):
        return ({"error": "'raw' must be a dict of {codon: count}"}, 400)
    if len(raw) > 64:
        return ({"error": "'raw' has more than 64 codons"}, 400)
    valid = set("ACGTU")
    cleaned: dict = {}
    for codon, count in raw.items():
        if not isinstance(codon, str) or len(codon) != 3:
            return ({"error": f"bad codon {codon!r} — must be 3-char str"},
                    400)
        if set(codon.upper()) - valid:
            return ({"error": f"non-IUPAC codon {codon!r}"}, 400)
        n = _coerce_int(count, name=f"raw[{codon!r}]")
        if isinstance(n, str):
            return ({"error": n}, 400)
        if n < 0:
            return ({"error": f"negative count for codon {codon!r}"}, 400)
        # Snag #17: the registry shape is ``{codon: (aa, count)}`` (see
        # `_parse_codon_tsv`), NOT ``{codon: count}``. Storing a bare int
        # used to "succeed" here, then crash the MISSION-CRITICAL codon
        # optimizer later with "cannot unpack non-iterable int object"
        # when it did ``for codon, (aa, n) in raw.items()``. Derive the
        # amino acid from the standard genetic code so the table is valid
        # and immediately usable. `.get` guards the (already excluded by
        # the IUPAC check above) non-ACGT-after-fold case.
        folded = codon.upper().replace("U", "T")
        aa = _CODON_GENETIC_CODE.get(folded)
        if aa is None:
            return ({"error": f"{codon!r} is not a valid codon"}, 400)
        cleaned[folded] = (aa, n)
    taxid_raw = payload.get("taxid", "")
    taxid = (_sanitize_label(taxid_raw, max_len=32) if taxid_raw else "")
    try:
        entry = _codon_tables_add(name_in, taxid, cleaned, source="user")
    except (OSError, RuntimeError) as exc:
        _log.exception("agent add-codon-table: save failed")
        return ({"error": f"save failed: {_scrub_path(str(exc))}"}, 500)
    return {"ok": True, "entry": {
        "name":   entry["name"],
        "taxid":  entry["taxid"],
        "source": entry["source"],
    }}


@_agent_endpoint("delete-codon-table", write=True)
def _h_delete_codon_table(app, payload):
    """Remove a codon-usage table by `taxid` or `name`. Built-in
    tables (source='builtin') cannot be removed."""
    key_raw = payload.get("taxid") or payload.get("name")
    if not isinstance(key_raw, str) or not key_raw.strip():
        return ({"error": "missing 'taxid' or 'name'"}, 400)
    key = key_raw.strip().lower()
    # Sweep #26: RMW under `_state._cache_lock`.
    with _state._cache_lock:
        entries = _codon_tables_load()
        target = None
        for e in entries:
            if (str(e.get("taxid") or "").lower() == key
                    or str(e.get("name") or "").lower() == key):
                target = e
                break
        if target is None:
            return ({"error": f"no codon table for {key_raw!r}"}, 404)
        if (target.get("source") or "") == "builtin":
            return ({"error": "built-in codon tables cannot be removed"}, 409)
        kept = [e for e in entries
                if (e.get("taxid") or e.get("name")) !=
                   (target.get("taxid") or target.get("name"))]
        try:
            _codon_tables_save(kept)
        except (OSError, RuntimeError) as exc:
            _log.exception("agent delete-codon-table: save failed")
            _notify_save_failure(_state._LIVE_APP_REF.get(),
                                  "Codon tables", exc)
            return ({"error": f"save failed: {_scrub_path(str(exc))}"}, 500)
    return {"ok": True, "removed": {
        "name":   target.get("name", ""),
        "taxid":  target.get("taxid", ""),
    }}


def _history_node_to_dict(node) -> "dict | None":
    """Convert a `_CommercialSaaSHistoryNode` tree to a plain-dict JSON
    shape. Mirrors the viewer's per-node fields so an agent gets the
    same surface the UI sees without driving a TUI.

    Sweep #10 (2026-05-20): iterative DFS with explicit depth + node
    caps. Pre-fix this recursed through `node.parents`, blowing the
    Python recursion limit (~1000) on hostile `.dna` imports carrying
    deeply-nested `<HistoryTree>` blocks (32 MB cap can yield 3M+
    nodes). Sibling helpers `walk`, `_history_node_count`,
    `HistoryScreen.populate` were already iterative for this exact
    reason; this one was overlooked.
    """
    if node is None:
        return None

    def _shell(n) -> dict:
        # Every modelled field, so an agent reading `get-history` sees
        # exactly what the History viewer shows. The pre-2026-08-04 shape
        # carried 6 keys and dropped the date, the node identity, the PCR
        # primers, the run conditions, the end chemistry and the primer
        # BINDING record — i.e. most of what a `.dna` actually documents.
        return {
            "name":       getattr(n, "name", "") or "",
            "operation":  getattr(n, "operation", "") or "",
            "seq_len":    int(getattr(n, "seq_len", 0) or 0),
            "circular":   bool(getattr(n, "circular", False)),
            "regenerated_sites": list(
                getattr(n, "regenerated_sites", []) or []
            ),
            "input_summaries":   list(
                getattr(n, "input_summaries", []) or []
            ),
            "node_id":       int(getattr(n, "node_id", 0) or 0),
            "date":          getattr(n, "date", "") or "",
            "resurrectable": bool(getattr(n, "resurrectable", False)),
            "oligos":        list(getattr(n, "oligos", []) or []),
            "primers":       list(getattr(n, "primer_details", []) or []),
            "hybridization_params": dict(
                getattr(n, "hybridization_params", {}) or {}),
            "parameters":    list(getattr(n, "parameters", []) or []),
            "end_modifications": dict(
                getattr(n, "end_modifications", {}) or {}),
            "sticky_ends":   dict(getattr(n, "sticky_ends", {}) or {}),
            "custom_map_label": getattr(n, "custom_map_label", "") or "",
            "feature_snapshot_count": int(
                getattr(n, "feature_snapshot_count", 0) or 0),
            "source_collapsed": bool(getattr(n, "source_collapsed", False)),
            # Backstop, same as the viewer's "Other recorded fields": a
            # field this codebase doesn't model still reaches the caller.
            "extra_attributes": dict(
                getattr(n, "extra_attributes", {}) or {}),
            "other_children": [
                {"tag": t, "count": c}
                for t, c in (getattr(n, "other_children", []) or [])
            ],
            "parents":    [],
        }

    root_dict = _shell(node)
    # Stack frame: (source_node, target_dict_under_construction, depth).
    stack: list = [(node, root_dict, 0)]
    n_seen = 1
    truncated = False
    while stack:
        src, dst, depth = stack.pop()
        if depth >= _HISTORY_NODE_MAX_DEPTH:
            # Bail out the parents-walk at this branch — root_dict
            # still carries the upstream shape. Mark on dst so the
            # caller surfaces a "history truncated" hint.
            dst["_truncated"] = "depth_cap"
            truncated = True
            continue
        for p in (getattr(src, "parents", []) or []):
            if n_seen >= _HISTORY_NODE_MAX_NODES:
                dst["_truncated"] = "node_cap"
                truncated = True
                break
            child_dict = _shell(p)
            dst["parents"].append(child_dict)
            n_seen += 1
            stack.append((p, child_dict, depth + 1))
    if truncated:
        root_dict["_truncated_at_node"] = n_seen
    return root_dict


@_agent_endpoint("get-history")
def _h_get_history(app, payload):
    """Return the construction-history tree for a library entry as
    nested JSON. Body: ``{name}`` (or ``{id}``, or ``{entry}``). Returns
    ``history=null`` when the entry has no recorded history (NOT a 404).

    This endpoint always answered about a LIBRARY ENTRY rather than the
    canvas, so it needed nothing to work under ``--read-only``; ``entry`` is
    accepted as a spelling of ``name``/``id`` purely so one uniform "pass
    `entry`" rule covers every read that can answer about an entry. Passing
    both is a 422 rather than a silent precedence."""
    if not _agent_routing_value_inert(payload.get("entry")):
        if (not _agent_routing_value_inert(payload.get("name"))
                or not _agent_routing_value_inert(payload.get("id"))):
            return ({"error":
                      "pass EITHER 'entry' or 'name'/'id' — they select the "
                      "same thing, and preferring one silently would answer "
                      "about an entry you did not ask for"}, 422)
    sel_key, sel_coll, sel_err = _agent_entry_selector(payload)
    if sel_err is not None:
        return sel_err
    basis = None
    if sel_key is not None:
        # `entry` resolves through the SHARED resolver, so it reaches other
        # collections and answers an ambiguous key with a 409 — identical to
        # `entry` on every other read. The legacy `name`/`id` path below is
        # left exactly as it was: it searches the active collection's mirror,
        # and changing that under callers who pass `name` would be a silent
        # change of scope.
        holder, entry, err = _agent_resolve_library_entry(sel_key, sel_coll)
        if err is not None:
            return err
        assert entry is not None
        basis = {"entry": _sanitize_label(entry.get("name"), max_len=200)
                          or str(entry.get("id") or ""),
                 "collection": holder}
        name = str(entry.get("name") or "")
        eid = str(entry.get("id") or "")
    else:
        name = _sanitize_label(payload.get("name"), max_len=200)
        eid_raw = payload.get("id")
        eid = (_sanitize_label(eid_raw, max_len=200)
               if isinstance(eid_raw, str) else "")
        if not name and not eid:
            return ({"error": "missing 'name' or 'id'"}, 400)
        # Targeted finder clones only the matched entry instead of
        # `_load_library()` deep-cloning the ENTIRE active-collection cache
        # just to read one entry's history_xml — the per-call full-clone
        # anti-pattern that sweep #11's `_find_library_entry_by_*` helpers
        # exist to kill (this read-only handler was missed). `id` wins over
        # `name`, matching the diff-plasmid precedence.
        entry = _find_library_entry_by_id(eid) if eid else None
        if entry is None and name:
            entry = _find_library_entry_by_name(name)
        if entry is None:
            return ({"error": f"no entry matching name={name!r} id={eid!r}"},
                    404)
    xml = entry.get("history_xml") or ""
    if not xml:
        return _agent_stamp_basis({"ok": True, "history": None,
                                   "name": entry.get("name"),
                                   "id": entry.get("id")}, basis)
    try:
        root = _parse_commercialsaas_history(xml)
    except ValueError as exc:
        _log.warning("agent get-history: malformed history_xml: %s", exc)
        return ({"error": f"malformed history XML: {exc}"}, 422)
    # Check the ROOT node's claims against the entry's actual bases — the
    # one node we can identify with certainty (an ancestor is only a name
    # and a length in the record, and resolving that to a library entry can
    # land on the wrong molecule). STRICTLY READ-ONLY: this reports a
    # disagreement, it never edits the sequence or the history to resolve
    # one. A parse failure just means no check, never a failed request.
    warnings: "list[str]" = []
    try:
        seq = str(getattr(
            _gb_text_to_record(entry.get("gb_text") or ""), "seq", "") or "")
        # `_parse_commercialsaas_history` returns None for a `<HistoryTree>`
        # with no `<Node>` — nothing to check against.
        if seq and root is not None:
            warnings = _history_node_warnings(
                root, seq, enzymes=_state._all_enzymes_hook())
    except Exception:
        _log.debug("agent get-history: consistency check skipped for %r",
                    entry.get("name"), exc_info=True)
    return _agent_stamp_basis({
        "ok": True,
        "name": entry.get("name"),
        "id":   entry.get("id"),
        "history": _history_node_to_dict(root),
        # Claims the record makes that the sequence doesn't support.
        # Empty list = everything checks out.
        "warnings": warnings,
    }, basis)


# check-primer's bases, read STRICTLY. The old filter kept every IUPAC letter
# and dropped the rest, so a label rode along as bases: "CmR-R: ATG…" was
# checked as CMRRATG…, and a Tm for an oligo nobody ordered came back without
# a word. Separators, primes and numbering can't be mistaken for bases and are
# dropped; a FASTA header line is dropped whole; label punctuation, a second
# FASTA record, or a letter that is not a base means text is mixed in — refused.
_CHECK_PRIMER_IUPAC = frozenset("ACGTRYWSMKBDHVN")


def _check_primer_bases(raw, what: str) -> "tuple[str, str | None]":
    lines = str(raw).splitlines()
    headers = [ln for ln in lines if ln.lstrip().startswith(">")]
    if len(headers) > 1:
        return "", f"'{what}' holds more than one FASTA record — pass one sequence"
    text = "\n".join(ln for ln in lines if not ln.lstrip().startswith(">"))
    if any(ch in text for ch in ":=<>"):
        return "", (f"'{what}' looks like it carries a label — pass only the "
                    f"bases")
    # dU pairs like dT: a USER-cloning primer carries deoxyuridine, and the
    # binding matcher (`_normalize_dna_for_align`) already reads U as T — this
    # was the one primer path that refused it. The caller is TOLD (the
    # response carries `read_u_as_t`), so it is never a silent reinterpretation.
    text = text.upper().replace("U", "T")
    bad = sorted({ch for ch in text.upper()
                  if ch.isalpha() and ch not in _CHECK_PRIMER_IUPAC})
    if bad:
        return "", (f"'{what}' has letters that are not DNA bases "
                    f"({''.join(bad)!r}) — pass only the sequence")
    return "".join(ch for ch in text.upper() if ch in _CHECK_PRIMER_IUPAC), None


def _raw_has_u(raw) -> bool:
    """Did the caller's BASES carry a U (read as T)? A FASTA header line is not
    bases — ">Primer_UP …" must not stamp `read_u_as_t` on a U-free oligo."""
    return any("U" in ln.upper() for ln in str(raw).splitlines()
               if not ln.lstrip().startswith(">"))


def _agent_tm_profile(payload) -> "tuple[str, tuple | None]":
    """The request's `tm_profile` as a canonical key, or a 400 naming the
    choices. Absent / null / blank → the default; spelling is forgiven
    (`_tm_profile_resolve`) but an unknown name is REFUSED — a quiet
    fall-back would return numbers under conditions the caller didn't ask for.
    """
    raw = payload.get("tm_profile")
    key = _tm_profile_resolve(raw)
    if key is None:
        return "", ({"error": f"unknown 'tm_profile' {str(raw)[:40]!r} — use "
                              f"{' or '.join(_TM_PROFILES)} (list-tm-profiles "
                              f"shows the conditions behind each)"}, 400)
    return key, None


def _agent_primer_site_rows(sites) -> "list[dict]":
    """`_primer_binding_sites` rows as check-primer / check-primer-pair report
    them: orientation named, identity to 1 dp, the confidence glyph."""
    rows = []
    for s in sites:
        glyph, _color = _primer_check_confidence(s.get("ident_pct"))
        rows.append({
            "orientation": "forward" if s.get("strand") == 1 else "reverse",
            "strand":      s.get("strand"),
            "foot_start":  s.get("foot_start"),
            "length":      s.get("length"),
            "ident_pct":   round(float(s.get("ident_pct") or 0.0), 1),
            "mismatches":  s.get("mismatches"),
            "confidence":  glyph,
        })
    return rows


@_agent_endpoint("check-primer")
def _h_check_primer(app, payload):
    """Check ONE primer against a template: melting temp, GC%, and every
    3'-anchored binding site (both strands, wrap-aware on a circular
    template). Body: ``{primer, template?, circular?: bool = true,
    min_identity?: float = 0, max_sites?: int = 50, tm_profile?: str}``.

    `tm_profile` picks the reaction conditions `tm` (and `tm_range`) are
    computed under — ``primer3_default`` (the default: what every SpliceCraft
    screen shows) or ``benchling_compatible`` (Benchling's default settings,
    ~4-5 °C lower); list-tm-profiles spells out both. The response names the
    profile it used. For a whole PAIR — both Tms, hairpins, dimers and the
    products — use check-primer-pair.

    `template` defaults to the LOADED plasmid (with its own topology). With
    no template and nothing loaded, the melting temperature and GC% are
    still returned — `binds` is then null and a `note` says binding was not
    checked — so "what is this primer's Tm?" never needs a sequence.

    `sequence` is read as the TEMPLATE when `primer` is given, and as the
    PRIMER when it isn't (there is nothing to check without one — the
    response then carries `primer_from: "sequence"`); a lone `sequence`
    longer than 1000 characters is refused, not guessed at.

    The read-only analog of the GUI "Primer Check" tab for a single
    oligo: `simulate-pcr` needs a PAIR; this answers "does this one
    primer anneal, where, and how well." A site requires an EXACT match
    over the primer's 3' seed; identity is then scored over the FULL
    primer, so a primer carrying a 5' tail (cloning / mutagenesis)
    still reports its site with the tail counted as mismatches. Use it
    to confirm a designed primer binds exactly once (unique) before
    saving, or to locate where a mystery oligo lands.

    Read-only — never touches the loaded record or any saved file.
    Returns ``{ok, primer, length, tm, gc_pct, circular, n_sites,
    binds, best_identity, sites:[{orientation, strand, foot_start,
    length, ident_pct, mismatches, confidence}]}`` — `foot_start` is the
    0-based footprint start on the cleaned template; sites are
    best-first (highest identity)."""
    tm_profile, err = _agent_tm_profile(payload)
    if err:
        return err
    primer_raw = payload.get("primer")
    template_raw = payload.get("template")
    seq_raw = payload.get("sequence")
    read_seq_as_primer = False
    if primer_raw is None and isinstance(seq_raw, str) and seq_raw.strip():
        # A lone `sequence` can only be the oligo — there is nothing to check
        # without one — and it is what a caller (a local model on the Babs
        # bench, twice) sends for "what's the Tm of ACGT…". Anything longer
        # than a primer is refused rather than guessed at.
        if len(seq_raw) > 1000:
            return ({"error": "missing 'primer' — a lone 'sequence' is read as "
                              f"the primer, and this one is {len(seq_raw)} "
                              "characters; pass the oligo as 'primer' and a "
                              "template as 'template'"}, 400)
        primer_raw, read_seq_as_primer = seq_raw, True
    if not isinstance(primer_raw, str) or not primer_raw.strip():
        return ({"error": "missing or non-string 'primer'"}, 400)
    if template_raw is None and not read_seq_as_primer:
        template_raw = seq_raw
    if template_raw is not None and not isinstance(template_raw, str):
        return ({"error": "'template' must be a string"}, 400)
    _iupac = "ACGTRYWSMKBDHVN"
    primer, bad = _check_primer_bases(primer_raw,
                                      "sequence" if read_seq_as_primer else "primer")
    if bad:
        return ({"error": bad}, 400)
    had_u = _raw_has_u(primer_raw)
    if not primer:
        return ({"error": "no IUPAC bases in 'primer'"}, 400)
    if len(primer) > 1000:
        return ({"error": "'primer' too long (max 1000 bp)"}, 413)
    # A degenerate oligo is a mix: `tm` is its WEAKEST member's Tm (what the
    # anneal must respect) and `tm_range` says how far the mix spreads — both
    # under the requested profile, and on the template-less path too.
    bracket = _degenerate_tm_bracket(
        primer, **_tm_profile_kwargs(tm_profile))
    tm_extra = ({"tm_range": [round(bracket[0], 1), round(bracket[1], 1)],
                 "tm_note": "degenerate oligo: tm is the weakest member's "
                            "nearest-neighbour Tm; tm_range spans the mix"}
                if bracket is not None else {})
    u_extra = ({"read_u_as_t": True,
                "note_u": "deoxyuridine (U) read as T for binding and Tm"}
               if had_u else {})
    loaded_default = False
    # Topology to assume when the caller declares none — see `digest`: set
    # here rather than by rebinding `payload`, which blinds the central
    # routing-key guard to the whole endpoint ([INV-251]).
    circular_default = True
    if template_raw is None or not template_raw.strip():
        rec = getattr(app, "_current_record", None)
        loaded = str(getattr(rec, "seq", "") or "") if rec is not None else ""
        if not loaded:
            gc = sum(1 for c in primer if c in "GCS")
            return {
                "ok": True, "primer": primer, "length": len(primer),
                "tm": _primer_tm(primer, tm_profile),
                "tm_profile": tm_profile,
                **tm_extra,
                "gc_pct": round(100.0 * gc / len(primer), 1),
                "binds": None, "n_sites": 0, "sites": [],
                "note": "no template given and no plasmid loaded — melting "
                        "temperature and GC% only; binding was not checked",
                **u_extra,
                **({"primer_from": "sequence"} if read_seq_as_primer else {}),
            }
        template_raw = loaded
        loaded_default = True
        if payload.get("circular") is None:
            circular_default = _record_is_circular(rec)
    if loaded_default:              # our own record: read it as always
        template = "".join(ch for ch in template_raw.upper() if ch in _iupac)
    else:
        template, bad = _check_primer_bases(
            template_raw, "template" if payload.get("template") is not None else "sequence")
        if bad:
            return ({"error": bad}, 400)
    if not template:
        return ({"error": "no IUPAC bases in 'template'"}, 400)
    if len(template) > _PAIRWISE_MAX_LEN:
        return ({"error":
                  f"'template' exceeds {_PAIRWISE_MAX_LEN:,} bp cap"}, 413)
    circular = _payload_bool(payload, "circular", circular_default)
    min_identity = _coerce_float(payload.get("min_identity", 0.0),
                                 name="min_identity")
    if isinstance(min_identity, str):
        return ({"error": min_identity}, 400)
    if not (0.0 <= min_identity <= 100.0):
        return ({"error": "'min_identity' must be in [0, 100]"}, 400)
    max_sites = _coerce_int(payload.get("max_sites", 50), name="max_sites")
    if isinstance(max_sites, str):
        return ({"error": max_sites}, 400)
    max_sites = max(1, min(max_sites, 500))
    try:
        # One more than we show, so a capped list SAYS it is capped.
        sites = _primer_binding_sites(
            primer, template, len(template), circular=circular,
            min_identity_pct=min_identity, max_sites=max_sites + 1,
        )
    except ValueError as exc:
        return ({"error": f"alignment failed: {_scrub_path(str(exc))}"}, 400)
    truncated = len(sites) > max_sites
    out_sites = _agent_primer_site_rows(sites[:max_sites])
    # S = G|C, so count it toward GC for the ambiguous-base case.
    gc = sum(1 for c in primer if c in "GCS")
    gc_pct = round(100.0 * gc / len(primer), 1)
    best = max((s["ident_pct"] for s in out_sites), default=None)
    return {
        "ok":            True,
        "primer":        primer,
        "length":        len(primer),
        "tm":            _primer_tm(primer, tm_profile),
        "tm_profile":    tm_profile,
        **tm_extra,
        "gc_pct":        gc_pct,
        "circular":      circular,
        "n_sites":       len(out_sites),
        "binds":         bool(out_sites),
        "best_identity": best,
        "sites":         out_sites,
        "truncated":     truncated,
        **u_extra,
        **({"template": "the loaded plasmid"} if loaded_default else {}),
        **({"primer_from": "sequence"} if read_seq_as_primer else {}),
    }


# check-primer-pair's key spellings, canonical first (simulate-pcr's aliases).
_PAIR_PRIMER_KEYS = {
    "forward": ("forward_primer", "fwd_primer", "forward", "fwd"),
    "reverse": ("reverse_primer", "rev_primer", "reverse", "rev"),
}
_PAIR_BINDING_KEYS = {
    "forward": ("forward_binding", "fwd_binding"),
    "reverse": ("reverse_binding", "rev_binding"),
}
_PAIR_TEMPLATE_KEYS = ("template", "template_seq", "sequence")
_PAIR_MAX_SITES = 50            # per primer, as check-primer's default
_PAIR_MISPRIME_MIN_IDENT = 80.0  # the "other site" floor amplify-feature warns at
_PAIR_HETERO = ("forward+reverse", "reverse+forward")


def _pair_first(payload, keys):
    """(key, value) of the first of `keys` present with a non-empty value."""
    for k in keys:
        v = payload.get(k)
        if v is not None and v != "":
            return k, v
    return keys[0], None


def _pair_blank(payload, keys) -> bool:
    """True when one of `keys` is present but EMPTY — the caller named the
    field and left it blank, which is an error rather than a default.

    A helper rather than an inline `any(payload.get(k) == "" for k in keys)`
    because the inline form reads the payload under a key the key-set walk
    cannot pin down, which cost this endpoint its routing-key guard entirely
    ([INV-251]); as a declaring call it reads exactly `keys`."""
    return any(payload.get(k) == "" for k in keys)


@_agent_endpoint("check-primer-pair")
def _h_check_primer_pair(app, payload):
    """Check one PCR primer PAIR as a whole: the Tm of each annealing arm and
    their difference, the secondary structures Primer3 screens for (hairpin,
    self-dimers, the primer-dimer between the two), where each primer binds,
    and every product the two make — including one primer making a product
    on its own. Body: ``{forward_primer, reverse_primer, forward_binding?,
    reverse_binding?, template?, circular?, tm_profile?,
    max_amplicon?: int = 20000}``.

    Primers are the whole oligos as ordered, 5'→3' (aliases `fwd_primer` /
    `forward` / `fwd` and `rev_primer` / `reverse` / `rev`). A 5' tail — RE
    site, Gibson overlap, USER site — is fine: name the 3' ANNEALING arm
    with `forward_binding` / `reverse_binding` (a 3' suffix of the oligo)
    and the Tm, GC% and binding sites come from the arm while the hairpin
    and dimers use the whole oligo; a product's `product_bp` adds the tails
    back. Without an arm the whole oligo is the arm, so a tail reads as
    mismatches in the site identity, and a warning says so.

    `template` (aliases `template_seq` / `sequence`) defaults to the LOADED
    plasmid with its own topology, like check-primer; with neither, the
    thermodynamics still come back (`binds` null, a `note` says binding was
    not checked). `tm_profile` picks the conditions every Tm in the response
    is computed under (list-tm-profiles; default ``primer3_default``, what
    the app shows everywhere). Secondary structure is always judged in PCR
    buffer, with Mg2+, whatever the profile.

    Returns ``{ok, tm_profile, template_bp, circular, forward, reverse, pair,
    dg_units, anneal_ref_c, dimer_tm_limit, warnings}``:

      * ``forward`` / ``reverse`` — ``primer, length, binding,
        binding_length, tail, tm, gc_pct, hairpin_dg, hairpin_tm,
        homodimer_dg, homodimer_tm, homodimer_3p_dg, homodimer_3p_tm,
        n_sites, binds, best_identity, sites, truncated`` (+ ``tm_range``
        for a degenerate arm, ``read_u_as_t`` when a U was read as T).
      * ``pair`` — ``tm_delta, heterodimer_dg, heterodimer_tm,
        heterodimer_3p_dg, heterodimer_3p_tm, n_amplicons, amplicons,
        amplicons_truncated, product, single_product``. Each amplicon is
        ``{start, end, wraps, template_bp, product_bp, primers, certainty,
        fwd_ident, rev_ident}``: `primers` is ``"forward+reverse"`` for the
        pair's own product (``"reverse+forward"`` if their names are
        swapped), ``"forward+forward"`` / ``"reverse+reverse"`` for a product
        ONE primer makes by binding both strands. `product` is the best
        two-primer product; `single_product` is true when it is the ONLY
        product, false when there are others (or none), null when the capped
        searches could not settle it.
      * ``warnings`` — plain-language flags: a hairpin still folded at
        `anneal_ref_c` (the conventional anneal, 5 °C under the lower arm's
        Tm in PCR buffer), a dimer stable above `dimer_tm_limit` (47 °C,
        Primer3's own limit) — both judged on the structure's MELTING
        TEMPERATURE, not its ΔG — arm Tms more than 5 °C apart, a primer that
        doesn't bind or also primes elsewhere (≥80 % identity), extra
        products, any check that could not run. Empty = nothing to flag.

    ΔG is kcal/mol at 37 °C; ``None`` means NOT measured (a warning says
    why), never "no structure", which reads 0. Read-only.
    """
    tm_profile, err = _agent_tm_profile(payload)
    if err:
        return err

    # ── the two oligos and their annealing arms ─────────────────────────
    oligos: "dict[str, dict]" = {}
    for role in ("forward", "reverse"):
        keys = _PAIR_PRIMER_KEYS[role]
        key, raw = _pair_first(payload, keys)
        if not isinstance(raw, str) or not raw.strip():
            return ({"error": f"missing or non-string '{keys[0]}' (aliases: "
                              f"{', '.join(keys[1:])})"}, 400)
        full, bad = _check_primer_bases(raw, key)
        if bad:
            return ({"error": bad}, 400)
        if not full:
            return ({"error": f"no IUPAC bases in '{key}'"}, 400)
        if len(full) > 1000:
            return ({"error": f"'{key}' too long (max 1000 nt)"}, 413)
        bkeys = _PAIR_BINDING_KEYS[role]
        bkey, braw = _pair_first(payload, bkeys)
        if braw is None and _pair_blank(payload, bkeys):
            return ({"error": f"'{bkeys[0]}' must be a non-empty string"}, 400)
        if braw is None:
            binding = full
        else:
            if not isinstance(braw, str) or not braw.strip():
                return ({"error": f"'{bkey}' must be a non-empty string"}, 400)
            binding, bad = _check_primer_bases(braw, bkey)
            if bad:
                return ({"error": bad}, 400)
            if not binding:
                return ({"error": f"no IUPAC bases in '{bkey}'"}, 400)
            if not full.endswith(binding):
                return ({"error": f"'{bkey}' must be a 3' suffix of '{key}' "
                                  f"— the annealing arm is the 3' END of the "
                                  f"oligo, the tail is everything 5' of it"},
                        400)
        if len(binding) < _PRIMER_CHECK_MIN_LEN:
            what = bkey if braw is not None else key
            return ({"error": f"'{what}' anneals over only {len(binding)} nt "
                              f"— a primer needs at least "
                              f"{_PRIMER_CHECK_MIN_LEN}"}, 400)
        oligos[role] = {
            "full": full, "binding": binding, "arm_given": braw is not None,
            "had_u": _raw_has_u(raw) or (isinstance(braw, str)
                                         and _raw_has_u(braw)),
        }

    max_amplicon = _coerce_int(
        payload.get("max_amplicon", _PCR_DEFAULT_MAX_AMPLICON),
        name="max_amplicon")
    if isinstance(max_amplicon, str):
        return ({"error": max_amplicon}, 400)
    if not (1 <= max_amplicon <= _PCR_AMPLICON_HARD_CAP):
        return ({"error": f"'max_amplicon' must be in [1, "
                          f"{_PCR_AMPLICON_HARD_CAP}]"}, 400)

    # ── the template: given, else the loaded plasmid, else none ─────────
    tkey, template_raw = _pair_first(payload, _PAIR_TEMPLATE_KEYS)
    if template_raw is not None and not isinstance(template_raw, str):
        return ({"error": f"'{tkey}' must be a string"}, 400)
    loaded_default = False
    circular_default = True
    template: "str | None" = None
    if template_raw is None or not template_raw.strip():
        rec = getattr(app, "_current_record", None)
        loaded = str(getattr(rec, "seq", "") or "") if rec is not None else ""
        if loaded:
            # Our own record: read it as always (no label strictness).
            template = "".join(ch for ch in loaded.upper()
                               if ch in _CHECK_PRIMER_IUPAC)
            loaded_default = True
            circular_default = _record_is_circular(rec)
    else:
        template, bad = _check_primer_bases(template_raw, tkey)
        if bad:
            return ({"error": bad}, 400)
    if template is not None:
        if not template:
            return ({"error": "no IUPAC bases in 'template'"}, 400)
        if len(template) > _PAIRWISE_MAX_LEN:
            return ({"error": f"'template' exceeds {_PAIRWISE_MAX_LEN:,} bp "
                              f"cap"}, 413)
    circular = _payload_bool(payload, "circular", circular_default)

    # ── thermodynamics (no template needed) ─────────────────────────────
    fo, ro = oligos["forward"], oligos["reverse"]
    try:
        qc = _primer_pair_qc(fo["full"], ro["full"],
                             fwd_binding=fo["binding"],
                             rev_binding=ro["binding"], tm_profile=tm_profile)
    except ValueError as exc:
        return ({"error": _scrub_path(str(exc))}, 400)
    warnings: "list[str]" = qc["warnings"]
    fwd, rev, pair = qc["forward"], qc["reverse"], qc["pair"]
    for role, rec_out in (("forward", fwd), ("reverse", rev)):
        if oligos[role]["had_u"]:
            rec_out["read_u_as_t"] = True
            rec_out["note_u"] = ("deoxyuridine (U) read as T for binding, Tm "
                                 "and structure")

    note = None
    if template is None:
        for rec_out in (fwd, rev):
            rec_out.update(n_sites=0, binds=None, best_identity=None,
                           sites=[], truncated=False)
        pair.update(n_amplicons=None, amplicons=[], amplicons_truncated=False,
                    product=None, single_product=None)
        note = ("no template given and no plasmid loaded — Tm and secondary "
                "structure only; binding and products were not checked")
    else:
        n = len(template)
        site_lists: "dict[str, list]" = {}
        for role, rec_out in (("forward", fwd), ("reverse", rev)):
            try:
                # One more than we keep, so a capped list SAYS it is capped.
                sites = _primer_binding_sites(
                    oligos[role]["binding"], template, n, circular=circular,
                    max_sites=_PAIR_MAX_SITES + 1)
            except ValueError as exc:
                return ({"error": f"alignment failed: "
                                  f"{_scrub_path(str(exc))}"}, 400)
            truncated = len(sites) > _PAIR_MAX_SITES
            site_lists[role] = sites[:_PAIR_MAX_SITES]
            rows = _agent_primer_site_rows(site_lists[role])
            best = max((r["ident_pct"] for r in rows), default=None)
            rec_out.update(n_sites=len(rows), binds=bool(rows),
                           best_identity=best, sites=rows,
                           truncated=truncated)
            arm = _PAIR_BINDING_KEYS[role][0]
            if not rows:
                warnings.append(
                    f"the {role} primer does not anneal to the template — no "
                    f"exact match over its 3'-terminal "
                    f"{min(_PRIMER_CHECK_SEED_LEN, len(oligos[role]['binding']))}"
                    f" nt on either strand")
                continue
            if truncated:
                warnings.append(
                    f"the {role} primer anneals at more than "
                    f"{_PAIR_MAX_SITES} sites — only the best "
                    f"{_PAIR_MAX_SITES} were paired, so uniqueness is not "
                    f"established")
            others = sum(1 for r in rows[1:]
                         if r["ident_pct"] >= _PAIR_MISPRIME_MIN_IDENT)
            if others:
                warnings.append(
                    f"the {role} primer also matches {others} other site(s) "
                    f"≥{_PAIR_MISPRIME_MIN_IDENT:.0f}% — risk of mispriming")
            if not oligos[role]["arm_given"] and best is not None \
                    and best < 100.0:
                warnings.append(
                    f"the {role} primer matches its best site at {best}% — "
                    f"if its 5' end is a tail, give {arm} so the Tm and "
                    f"identity come from the annealing arm alone")

        amps = _insilico_pcr_amplicons(
            site_lists["forward"], site_lists["reverse"], n,
            circular=circular, max_amplicon=max_amplicon,
            max_amplicons=_PCR_MAX_AMPLICONS + 1)
        amps_truncated = len(amps) > _PCR_MAX_AMPLICONS
        # Sites were scored over the ARM, so an arm's footprint leaves its
        # oligo's 5' tail out of the span — the product carries it anyway.
        tails = (len(fo["full"]) - len(fo["binding"]),
                 len(ro["full"]) - len(ro["binding"]))
        names = ("forward", "reverse")
        rows_a: "list[dict]" = []
        for a in amps[:_PCR_MAX_AMPLICONS]:
            end = a["start"] + a["length"]
            if circular:
                end = end % n or n       # ends on the origin → `n`, not 0
            rows_a.append({
                "start": a["start"], "end": end, "wraps": a["wraps"],
                "template_bp": a["length"],
                "product_bp": (a["length"] + tails[a["fwd_primer"]]
                               + tails[a["rev_primer"]]),
                "primers": f"{names[a['fwd_primer']]}+"
                           f"{names[a['rev_primer']]}",
                "certainty": round(float(a["certainty"]), 1),
                "fwd_ident": round(float(a["fwd_ident"]), 1),
                "rev_ident": round(float(a["rev_ident"]), 1),
            })
        product = next((r for r in rows_a if r["primers"] in _PAIR_HETERO),
                       None)
        trunc_sites = bool(fwd["truncated"] or rev["truncated"])
        single: "bool | None"
        if amps_truncated or len(rows_a) >= 2:
            single = False
        elif trunc_sites:
            single = None
        else:
            single = product is not None
        pair.update(n_amplicons=len(rows_a), amplicons=rows_a,
                    amplicons_truncated=amps_truncated, product=product,
                    single_product=single)
        if amps_truncated:
            warnings.append(
                f"more than {_PCR_MAX_AMPLICONS} candidate products — the "
                f"list was cut there, so uniqueness is not established")
        if product is None:
            if fwd["binds"] and rev["binds"]:
                warnings.append(
                    f"the two primers make no product together within "
                    f"{max_amplicon:,} bp — they must anneal to opposite "
                    f"strands with their 3' ends facing each other")
        elif len(rows_a) > 1:
            solo = sorted({r["primers"].split("+")[0] for r in rows_a
                           if r["primers"] not in _PAIR_HETERO})
            extra = (f" — incl. the {' and '.join(solo)} primer on its own "
                     f"(it binds both strands)" if solo else "")
            warnings.append(
                f"{len(rows_a) - 1}{'+' if amps_truncated else ''} other "
                f"product(s) besides the {product['product_bp']:,} bp "
                f"one{extra} — see `amplicons`")

    _log_event("primers.check_pair", template_bp=len(template or ""),
               circular=circular, tm_profile=tm_profile,
               fwd_len=len(fo["full"]), rev_len=len(ro["full"]),
               n_amplicons=pair.get("n_amplicons"), n_warnings=len(warnings))
    return {
        "ok": True,
        "tm_profile": tm_profile,
        **({"template": "the loaded plasmid"} if loaded_default else {}),
        "template_bp": len(template) if template is not None else None,
        "circular": circular if template is not None else None,
        "forward": fwd,
        "reverse": rev,
        "pair": pair,
        "dg_units": qc["dg_units"],
        "anneal_ref_c": qc["anneal_ref_c"],
        "dimer_tm_limit": qc["dimer_tm_limit"],
        "warnings": warnings,
        **({"note": note} if note else {}),
    }


@_agent_endpoint("list-tm-profiles")
def _h_list_tm_profiles(app, payload):
    """The Tm profiles `check-primer`, `check-primer-pair` and
    `design-primers` accept as ``tm_profile``. Returns ``{ok, default,
    profiles: [{key, label, default, monovalent_mm, mg_mm, dntp_mm, oligo_nm,
    method, about}, ...], note}`` — the reaction conditions each melting
    temperature is computed under, so you can see what a number came from
    and match another tool's. Read-only."""
    return {
        "ok": True,
        "default": _TM_PROFILE_DEFAULT,
        "profiles": _tm_profile_catalog(),
        "note": ("A profile moves the Tm only. Hairpins and dimers are always "
                 "judged in PCR buffer (with Mg2+): a hairpin is flagged when "
                 "it is still folded at the anneal "
                 f"({_PRIMER_ANNEAL_BELOW_TM:.0f} °C under the lower primer "
                 "Tm), a dimer when it is stable above "
                 f"{_PRIMER_DIMER_TM_LIMIT:.0f} °C (Primer3's own limit)."),
    }

@_agent_endpoint("check-primer-duplicates")
def _h_check_primer_duplicates(app, payload):
    """Scan the primer library for duplicate sequences. Returns a
    list of groups where multiple entries share the same canonical
    primer sequence — useful for an agent to flag before saving a
    designed primer. Empty list when the library is clean.

    Read-only (no `write=True`) — running it via the agent doesn't
    mutate state. The on-launch `PrimerDuplicatesModal` (sweep #3)
    does the dedupe, but it's splash-time only; this endpoint lets
    an agent inspect anytime.
    """
    entries = _load_primers()
    by_seq: dict = {}
    for e in entries:
        if not isinstance(e, dict):
            continue
        seq = _normalize_primer_seq(e.get("sequence") or "")
        if not seq:
            continue
        by_seq.setdefault(seq, []).append({
            "name":     e.get("name", ""),
            "sequence": seq,
            "tm":       e.get("tm"),
            "primer_type": e.get("primer_type", ""),
            "source":   e.get("source", ""),
        })
    duplicates = [grp for grp in by_seq.values() if len(grp) > 1]
    return {
        "ok": True,
        "duplicates": duplicates,
        "n_groups": len(duplicates),
        "n_total_entries": len(entries),
    }


@_agent_endpoint("list-pre-update-snapshots")
def _h_list_pre_update_snapshots(app, payload):
    """List pre-update snapshots created by `splicecraft update`.
    Returns each snapshot's id, from_version, mtime, and counts —
    same data the `--restore-pre-update` CLI shows."""
    snaps = _list_pre_update_snapshots()
    rows = []
    for s in snaps:
        rows.append({
            "id":                  s.get("id", ""),
            "path":                str(s.get("path", "")),
            "mtime":               s.get("mtime"),
            "from_version":        s.get("from_version", "?"),
            "from_python_version": s.get("from_python_version", "?"),
            "from_platform":       s.get("from_platform", "?"),
            "schema_version":      s.get("schema_version", 1),
            "n_files":             s.get("n_files", 0),
            "n_dirs":              s.get("n_dirs", 0),
            "total_size":          s.get("total_size", 0),
        })
    return {"ok": True, "snapshots": rows, "count": len(rows)}


@_agent_endpoint("simulate-gibson")
def _h_simulate_gibson(app, payload):
    """Dry-run a Gibson assembly without saving. Body:
    ``{fragments: [{name, sequence, features?}, ...],
        min_overlap?: int = 15, circular?: bool = true}``.

    Returns the full simulator result dict (overlaps, errors,
    warnings, product features, product sequence). Read-only — pair
    with ``gibson-assemble`` to commit.
    """
    fragments = payload.get("fragments")
    if not isinstance(fragments, list):
        return ({"error": "'fragments' must be a list"}, 400)
    if len(fragments) > 64:
        return ({"error": "too many fragments (max 64)"}, 400)
    cleaned: list[dict] = []
    for i, f in enumerate(fragments):
        if not isinstance(f, dict):
            return ({"error": f"fragment[{i}] is not a dict"}, 400)
        seq = f.get("sequence")
        if not isinstance(seq, str):
            return ({"error": f"fragment[{i}].sequence missing or "
                      "non-string"}, 400)
        if len(seq) > 1_000_000:
            return ({"error": f"fragment[{i}] exceeds 1 Mbp"}, 413)
        name = _sanitize_label(f.get("name"), max_len=80) or f"F{i+1}"
        feats_raw = f.get("features") or []
        if not isinstance(feats_raw, list):
            return ({"error": f"fragment[{i}].features must be a list"},
                    400)
        cleaned.append({
            "name":     name,
            "sequence": seq,
            "features": [x for x in feats_raw if isinstance(x, dict)],
        })
    min_overlap = _coerce_int(
        payload.get("min_overlap", _GIBSON_MIN_OVERLAP_BP),
        name="min_overlap",
    )
    if isinstance(min_overlap, str):
        return ({"error": min_overlap}, 400)
    # 2026-05-27 (audit-5 GB M3): bump min_overlap floor from 1 to
    # 10 bp at the agent endpoint. Pre-fix `min_overlap=1` was
    # accepted — a chain of four fragments all ending in `A` and
    # starting with `A` would "assemble" into junk with a 1-bp
    # overlap. Real Gibson assemblies use 20-40 bp homology; 10 bp
    # is already permissive while refusing the obvious abuse.
    # Shared with `GibsonAssemblyPane._min_overlap()` since the 2026-11-27
    # audit found the GUI still flooring at 1 while this door refused it.
    _GIBSON_AGENT_MIN_FLOOR = _GIBSON_ASSEMBLY_MIN_FLOOR
    if not (_GIBSON_AGENT_MIN_FLOOR <= min_overlap <= _GIBSON_MAX_OVERLAP_BP):
        return ({"error": f"min_overlap out of range "
                  f"[{_GIBSON_AGENT_MIN_FLOOR}, "
                  f"{_GIBSON_MAX_OVERLAP_BP}] (1-9 bp overlaps would "
                  f"accept biologically meaningless assemblies)"}, 400)
    circular = _payload_bool(payload, "circular", True)
    try:
        result = _simulate_gibson_assembly(
            cleaned, min_overlap=min_overlap, circular=circular,
        )
    except Exception as exc:
        _log.exception("agent simulate-gibson: simulator failed")
        return ({"error": f"simulator failed: {_scrub_path(str(exc))}"}, 500)
    # See `simulate-golden-gate`: `ok` is the assembly's verdict, not the
    # simulator's exit status. A Gibson dry run that found no usable overlap
    # reports `ok: false` with the reason in `result`.
    return {"ok": bool(result.get("success")), "result": result}


_SC_STRAND_QUAL_CARRY = "SpliceCraft_strand"


def _agent_carry_feature_dicts(rec) -> "list[dict]":
    """Convert a SeqRecord's annotations into the simple
    ``{start, end, strand, type, label, color}`` dicts the traditional-cloning
    engine carries through a digest→ligate (the same shape
    `_gibson_record_from_result` reads back). Skips the ``source`` feature;
    wrap features are emitted with ``end < start`` so the engine's
    `_split_features_at_cuts` halves them at the origin. Feeds
    ``carry_annotations`` on `traditional-clone`.

    A SPLICED feature also carries ``parts`` — its exons in forward-traversal
    order (`_feat_spans`). Without it the flat ``(start, end)`` pair is the
    gene's OUTER bounds, so a carried two-exon CDS was annotated straight
    through its intron: a 48 bp gene shipped as 72 bp, translating to
    ``MAEAKGFEVSLI*FFQRLDLKAW*`` where the parent reads ``MAEAKGFERLDLKAW*``
    — a premature stop, presented as the product's own annotation. The whole
    digest → ligate chain now shifts and clips the exon list alongside the
    bounds. See `[INV-221]`."""
    out: "list[dict]" = []
    total = _seq_len(rec)
    _circular = _record_is_circular(rec)
    for f in getattr(rec, "features", None) or []:
        if getattr(f, "type", "") == "source":
            continue
        spans = _feat_spans(f, total, circular=_circular)
        if spans is None:
            continue
        s, e, strand, parts = spans
        quals = getattr(f, "qualifiers", {}) or {}
        label = (quals.get("label") or quals.get("product") or [f.type])[0]
        # `int(strand or 1)` turned every ARROWLESS parent feature into a
        # forward-pointing one on the clone: 0 is a real strand value, not
        # a falsy default. The double-stranded convention rides a
        # qualifier rather than the location, so read it back to the dict
        # model's `2` or it degrades to arrowless here (2026-09-12).
        sc_q = quals.get(_SC_STRAND_QUAL_CARRY)
        dict_strand = 0 if strand is None else int(strand)
        if (isinstance(sc_q, list) and sc_q
                and str(sc_q[0]).strip().lower() == "double"):
            dict_strand = 2
        d = {"start": int(s), "end": int(e), "strand": dict_strand,
             "type": f.type, "label": str(label)[:200]}
        if parts:
            d["parts"] = parts
        color = (quals.get("ApEinfo_fwdcolor") or [""])[0] or ""
        if color:
            d["color"] = str(color)
        note = (quals.get("note") or [None])[0]
        if note:
            d["note"] = str(note)
        out.append(d)
    return out


def _agent_carry_clean_bases(seq: str) -> str:
    """Uppercase + strip to the IUPAC alphabet (matching `_sanitize_bases`'s
    cleaning) so a passed ``vector_seq`` and a saved entry's stored sequence
    compare on equal footing for the carry_annotations exact-match gate."""
    return "".join(c for c in (seq or "").upper() if c in "ACGTRYWSMKBDHVN")


def _agent_resolve_carry_entry(name, coll_in, which):
    """Resolve ``name`` to ONE library entry for a ``carry_annotations``
    source, searching EVERY collection (active first) the way `load-entry`
    and `transfer-annotations` do. Returns ``(entry, None)`` or
    ``(None, (err, status))``.

    Was active-collection-only, via the `_find_library_entry_by_*`
    mirror finders. A vector in one collection and an insert in another
    therefore could not be named in the same `traditional-clone` call, so
    the caller had to create a staging collection, copy both parents in,
    clone, move the product out and delete the staging collection (agent
    field report 2026-09-12). `transfer-annotations` already resolved
    across collections and its docstring argued the case."""
    coll: "str | None" = None
    if coll_in not in (None, ""):
        coll = _normalize_collection_name(coll_in)
        if coll is None:
            return None, ({"error": f"invalid {which}_collection"}, 400)
        if not any(isinstance(c, dict) and c.get("name") == coll
                    for c in _iter_collections_readonly()):
            return None, ({"error":
                            f"no collection named {coll!r}"}, 404)
    hits = _agent_scan_library_for_key(name, coll)
    if not hits and coll is None:
        # Live active-mirror fallback: a fresh/minimal state can hold the
        # entry in the mirror without a materialised collection for the
        # scan to walk (same fallback `transfer-annotations` keeps).
        fb = (_find_library_entry_by_id(name)
              or _find_library_entry_by_name(name))
        if fb is not None:
            hits = [(_get_active_collection_name() or "", fb)]
    if not hits:
        where = (f" in collection {coll!r}" if coll else " in any collection")
        return None, ({"error": f"no library entry named {name!r}{where} to "
                                f"carry {which} annotations from"}, 404)
    if len(hits) > 1:
        active = _get_active_collection_name()
        active_hits = [h for h in hits if h[0] == active]
        if len(active_hits) == 1:
            hits = active_hits
        else:
            holders = sorted({h[0] for h in hits})
            return None, ({"error":
                            f"{name!r} matches entries in multiple "
                            f"collections ({', '.join(holders)}) — pass "
                            f"{{\"{which}_collection\": \"…\"}} to "
                            f"disambiguate",
                            "collections": holders}, 409)
    return hits[0][1], None


def _agent_carry_source_features(payload, vec_seq, ins_seq):
    """Source feature dicts for ``carry_annotations`` on `traditional-clone`
    from the ``vector_name`` / ``insert_name`` library entries the caller
    already passes for lineage. Returns
    ``(vec_feats, ins_feats, warnings, carried, err)`` where ``carried`` is
    ``{"vector": bool, "insert": bool, "any": bool}`` and ``err`` is
    ``(dict, status)`` or None. A no-op unless ``carry_annotations`` is set.

    Names resolve across EVERY collection (pass ``vector_collection`` /
    ``insert_collection`` to pin one; 409 on a genuine ambiguity), so a
    backbone and an insert filed apart need no staging copy.

    Fail-loud where it matters (agent-API feedback — never a silent ok:true):
      * ``carry_annotations:true`` with NEITHER name → 400 (nothing to source
        from).
      * A named entry that doesn't resolve → 404 (the caller named a
        non-existent entry).
    Soft-skip (reported in ``warnings`` AND in the per-side ``carried``
    flags, never corrupts coordinates):
      * A named entry whose stored sequence doesn't EXACTLY match the passed
        seq — carrying rotated/edited coordinates would mis-place every feature
        ([INV-127] catastrophic-class), so that side is skipped with a warning.
        Rotation-matching is intentionally NOT attempted.

    Pass ``carry_strict: true`` to turn that skip into a 422 instead. The
    soft skip is right by default (half an annotation set beats none), but
    it made the natural failure a call that answers ``ok: true`` with a
    product missing half its features, signalled only inside a nested
    ``warnings`` list — so a caller checking ``ok`` sails past it. The
    per-side ``carried`` flags are the cheap check; ``carry_strict`` is the
    loud one."""
    if not _payload_bool(payload, "carry_annotations", False):
        return [], [], [], {"vector": False, "insert": False, "any": False}, None
    vname = _sanitize_label(payload.get("vector_name"), max_len=200)
    iname = _sanitize_label(payload.get("insert_name"), max_len=200)
    if not vname and not iname:
        return None, None, None, None, (
            {"error": "carry_annotations:true needs 'vector_name' and/or "
                      "'insert_name' to source features from a saved library "
                      "entry"}, 400)
    strict = _payload_bool(payload, "carry_strict", False)
    warnings: "list[str]" = []
    carried = {"vector": False, "insert": False, "any": False}

    def _one(name, target_clean, which):
        """-> (feats, err). Records the per-side outcome in `carried`."""
        if not name:
            return [], None
        # Two explicit keys, not `f"{which}_collection"`: the routing guard
        # reads the handler's source, and a key it cannot spell out became the
        # pattern `.*_collection`, which let a stray `source_collection` pass
        # as read (round-2 hardening, 2026-09-25).
        coll = (payload.get("vector_collection") if which == "vector"
                else payload.get("insert_collection"))
        entry, err = _agent_resolve_carry_entry(name, coll, which)
        if err is not None:
            return None, err
        # `err is None` ⇒ the entry is populated; assert so pyright narrows
        # it off the (dict | None) union the tuple return widens to.
        assert entry is not None

        def _skip(msg):
            warnings.append(msg)
            if strict:
                return None, ({"error": msg, "carried": dict(carried)}, 422)
            return [], None

        gb = entry.get("gb_text") or ""
        if not gb:
            return _skip(f"{which} entry {name!r} has no stored sequence; "
                          "annotations not carried")
        try:
            rec = _gb_text_to_record(gb)
        except Exception:
            return _skip(f"{which} entry {name!r} could not be parsed; "
                          "annotations not carried")
        if _agent_carry_clean_bases(str(getattr(rec, "seq", "") or "")) \
                != target_clean:
            return _skip(
                f"{which}_seq doesn't match saved entry {name!r} "
                "(rotation-matching not supported) — annotations not carried; "
                "pass the entry's sequence verbatim")
        feats = _agent_carry_feature_dicts(rec)
        if feats:
            carried[which] = True
            carried["any"] = True
        return feats, None

    vec_feats, verr = _one(vname, _agent_carry_clean_bases(vec_seq), "vector")
    if verr is not None:
        return None, None, None, None, verr
    ins_feats, ierr = _one(iname, _agent_carry_clean_bases(ins_seq), "insert")
    if ierr is not None:
        return None, None, None, None, ierr
    return vec_feats, ins_feats, warnings, carried, None


def _agent_traditional_cloning_candidates(payload):
    """Shared digest + ligate core for `simulate-traditional-cloning` /
    `traditional-clone`. Returns ``(info, None)`` on success or
    ``(None, (error_dict, status))`` on a validation / biology failure.

    `info` = ``{insert, n_vector_fragments, products, incompatible}`` where
    ``products`` lists every COMPATIBLE ligation product (each with its full
    `features`, so the write path can build a record) and ``incompatible``
    lists the ``(vector_frag_idx, orientation)`` pairs whose sticky ends
    didn't match — surfaced for diagnostics.

    A LINEAR insert (default) is excised as the purified middle fragment
    (`_excise_pcr_insert` — the bench "cut + gel-purify the off-cuts" step,
    so primer pad / outside-the-cut bases never reach the product). A CIRCULAR
    insert (``insert_circular=true`` — cutting a cassette OUT of a plasmid) is
    digested with `_excise_fragment_pair` into its candidate fragments, EACH a
    candidate cassette (`insert_frag_idx`). The vector is likewise digested
    with `_excise_fragment_pair`, which REFUSES an ambiguous ≥3-cut circular
    digest. EVERY (vector fragment × insert fragment × orientation) is tried —
    nothing is picked by size (the never-assume-the-smaller-fragment rule); the
    caller disambiguates with ``vector_frag_idx`` / ``insert_frag_idx``."""
    vec_seq, e = _sanitize_bases(payload.get("vector_seq"))
    if e:
        return None, ({"error": f"'vector_seq' rejected: {e}"}, 400)
    ins_seq, e = _sanitize_bases(payload.get("insert_seq"))
    if e:
        return None, ({"error": f"'insert_seq' rejected: {e}"}, 400)
    vec_enz = payload.get("vector_enzymes")
    ins_enz = payload.get("insert_enzymes")
    if (not isinstance(vec_enz, list) or not (1 <= len(vec_enz) <= 6)
            or not all(isinstance(x, str) and x for x in vec_enz)):
        return None, ({"error":
                        "'vector_enzymes' must be a list of 1-6 enzyme "
                        "names"}, 400)
    if (not isinstance(ins_enz, list) or not (1 <= len(ins_enz) <= 2)
            or not all(isinstance(x, str) and x for x in ins_enz)):
        return None, ({"error":
                        "'insert_enzymes' must be a list of 1 or 2 enzyme "
                        "names"}, 400)
    # Resolve names the same way `list-restriction-sites` does — exact first,
    # then case-insensitively — so `bsai` and `BsaI` behave identically here
    # and the error suggests the real spelling instead of just refusing. The
    # RESOLVED names replace the caller's, because the digest engine looks
    # enzymes up by exact catalog key.
    resolved_by_field: "dict[str, list[str]]" = {}
    for grp, field in ((vec_enz, "vector_enzymes"), (ins_enz, "insert_enzymes")):
        resolved, unknown = _resolve_enzyme_names(grp)
        if unknown:
            return None, _agent_unknown_enzyme_error(unknown, field=field)
        resolved_by_field[field] = resolved
    vec_enz = resolved_by_field["vector_enzymes"]
    ins_enz = resolved_by_field["insert_enzymes"]
    # carry_annotations (agent-API feedback): lift the vector/insert entries'
    # own features onto the ligated product so a raw cut/ligate clone isn't
    # feature-bare (no follow-up transfer-annotations pass needed). Sourced
    # from the `vector_name`/`insert_name` entries; fails loud when it can't be
    # honored, soft-skips (reported) on a seq mismatch. No-op (empty) unless
    # `carry_annotations` is set — the engine already splits + shifts these onto
    # the product coordinates.
    (carry_vec_feats, carry_ins_feats, carry_warnings,
     carried_sides, carry_err) = _agent_carry_source_features(
        payload, vec_seq, ins_seq)
    if carry_err is not None:
        return None, carry_err
    vector_circular = _payload_bool(payload, "vector_circular", True)
    insert_circular = _payload_bool(payload, "insert_circular", False)
    enz_l = ins_enz[0]
    enz_r = ins_enz[1] if len(ins_enz) > 1 else ins_enz[0]
    # 1) Build the candidate insert fragment(s).
    #   * Linear insert (default — a PCR product): the unambiguous purified
    #     MIDDLE fragment (`_excise_pcr_insert`), so primer pad / off-cut bases
    #     never reach the product. ONE candidate (insert_frag_idx 0).
    #   * Circular insert (`insert_circular=true` — excising a cassette OUT of a
    #     plasmid, e.g. an Ω multigene): a 2-cut digest leaves TWO fragments and
    #     EITHER could be the cassette, so enumerate both (insert_frag_idx 0/1)
    #     and let the caller pick — the same never-assume-the-smaller-fragment
    #     rule the vector side honours (a ≥3-cut circular insert is refused).
    if insert_circular:
        ins_frags, ierr = _excise_fragment_pair(
            ins_seq, list(ins_enz), circular=True,
            features=carry_ins_feats, source_label="insert")
        if ierr is not None:
            return None, ({"error": f"insert: {ierr['error']}",
                            "cuts": ierr.get("cuts", [])}, 422)
    else:
        single, ierr = _excise_pcr_insert(ins_seq, enz_l, enz_r,
                                            features=carry_ins_feats,
                                            source_label="insert")
        if ierr is not None:
            return None, ({"error": f"insert: {ierr}"}, 422)
        assert single is not None          # ierr is None ⇒ frag is populated
        ins_frags = [single]
    # 2) Digest the vector — refuses an ambiguous ≥3-cut circular digest.
    vec_frags, verr = _excise_fragment_pair(
        vec_seq, list(vec_enz), circular=vector_circular,
        features=carry_vec_feats, source_label="vector")
    if verr is not None:
        return None, ({"error": f"vector: {verr['error']}",
                        "cuts": verr.get("cuts", [])}, 422)
    # 3) Try every (vector fragment × insert fragment × orientation); keep the
    #    compatible ones, each tagged with BOTH fragment indices.
    products: list = []
    incompatible: list = []
    for vi, vfrag in enumerate(vec_frags):
        for ii, ifrag in enumerate(ins_frags):
            try:
                result = _simulate_traditional_cloning_multi([ifrag], vfrag)
            except Exception as exc:
                _log.exception("agent traditional-cloning: simulate failed")
                return None, ({"error":
                                f"simulator failed: {_scrub_path(str(exc))}"},
                              500)
            for orient in ("forward", "reverse"):
                prod = result.get(orient) or {}
                tag = {"vector_frag_idx": vi, "insert_frag_idx": ii,
                       "orientation": orient}
                if prod.get("compatible"):
                    top = prod.get("top_seq", "")
                    products.append({
                        **tag,
                        "length":     len(top),
                        "n_features": len(prod.get("features") or []),
                        "sequence":   top,
                        "features":   prod.get("features") or [],
                        # Off-target closures for THIS vector fragment
                        # (empty vector, double insert, …) — the same
                        # report the Constructor shows [INV-192]. Per
                        # product because it depends on which digest
                        # fragment plays the backbone.
                        "self_ligation": result.get("self_ligation"),
                    })
                else:
                    incompatible.append(tag)
    # Per-candidate insert summary (insert_frag_idx → length + cut ends).
    insert_fragments = [
        {"insert_frag_idx": ii,
         "length":      len(f.get("top_seq", "")),
         "left_enzyme":  (f.get("left")  or {}).get("enzyme", "") or enz_l,
         "right_enzyme": (f.get("right") or {}).get("enzyme", "") or enz_r}
        for ii, f in enumerate(ins_frags)]
    return ({
        # `insert` keeps the single-fragment summary for back-compat (the
        # linear/default case has exactly one candidate); `insert_fragments`
        # lists every candidate — the disambiguation set when the insert is
        # circular.
        "insert": {"length": len(ins_frags[0].get("top_seq", "")),
                   "left_enzyme": enz_l, "right_enzyme": enz_r},
        "insert_fragments":   insert_fragments,
        "n_vector_fragments": len(vec_frags),
        "n_insert_fragments": len(ins_frags),
        # Canonical catalog spellings of what was actually used — the write
        # path re-digests the vector for its backbone-marker check and must
        # not re-resolve the caller's raw names a second time.
        "vector_enzymes":     list(vec_enz),
        "insert_enzymes":     list(ins_enz),
        "products":           products,
        "incompatible":       incompatible,
        "carry_warnings":     carry_warnings,
        # Per-side outcome, not just an any-of bool: a caller that checks
        # `ok` alone must still be able to see that ONE parent's features
        # were skipped (agent field report 2026-09-12).
        "carried":             carried_sides,
        "annotations_carried": bool((carried_sides or {}).get("any")),
    }, None)


def _agent_vector_backbone_flags(payload, vec_enzymes, circular):
    """Which digested vector fragments carry a bacterial-backbone marker (an
    origin of replication or a resistance gene)?

    Returns ``(flags, why)`` — ``flags[i]`` is True when vector fragment `i`
    carries one and ``why[i]`` names the features that said so — or
    ``(None, {})`` when the vector's annotations aren't available to judge
    from. **Every failure path here is SOFT.** This feeds a convenience
    default on `traditional-clone`; if it can't tell, the caller just gets the
    409 it would have got anyway. It must never turn a workable clone into an
    error.

    Deliberately independent of ``carry_annotations``: knowing WHICH half of a
    digest is the backbone and putting the parent's features onto the product
    are different questions, and a caller shouldn't have to ask for the second
    to get the first. It reuses `carry_annotations`' exact-sequence gate for
    the same reason that gate exists — markers read off a rotated or edited
    entry would be attributed to the wrong fragment ([INV-127]).

    It does NOT look at fragment size. A stacked-TU insert can outgrow its
    carrier vector, which is exactly why the size heuristic is banned here."""
    name = _sanitize_label(payload.get("vector_name"), max_len=200)
    if not name:
        return None, {}
    entry = (_find_library_entry_by_id(name)
             or _find_library_entry_by_name(name))
    if entry is None or not (entry.get("gb_text") or ""):
        return None, {}
    try:
        rec = _gb_text_to_record(entry["gb_text"])
    except Exception:
        return None, {}
    vec_seq, err = _sanitize_bases(payload.get("vector_seq"))
    if err:
        return None, {}
    if (_agent_carry_clean_bases(str(getattr(rec, "seq", "") or ""))
            != _agent_carry_clean_bases(vec_seq)):
        return None, {}
    feats = _agent_carry_feature_dicts(rec)
    if not feats:
        return None, {}
    try:
        frags, ferr = _excise_fragment_pair(
            vec_seq, list(vec_enzymes), circular=circular,
            features=feats, source_label="vector")
    except Exception:                       # pragma: no cover - defensive
        return None, {}
    if ferr is not None or not frags:
        return None, {}
    flags: "list[bool]" = []
    why: "dict[int, str]" = {}
    for i, f in enumerate(frags):
        hit = _fragment_has_backbone_marker(f)
        flags.append(hit)
        if hit:
            why[i] = ", ".join(_fragment_backbone_marker_labels(f)[:4])
    return flags, why


@_agent_endpoint("simulate-traditional-cloning")
def _h_simulate_traditional_cloning(app, payload):
    """Dry-run a traditional restriction-cloning reaction: digest a vector
    and an insert with the chosen enzymes, then ligate. Body:
    ``{vector_seq, vector_enzymes, insert_seq, insert_enzymes,
    vector_circular?=true, insert_circular?=false}``.

    `insert_enzymes` is 1 or 2 enzyme names (the sites flanking the cassette).
    A LINEAR insert (default — e.g. a PCR product whose primers add the sites)
    is excised as the purified middle fragment. Set ``insert_circular=true`` to
    cut a cassette OUT of a PLASMID (e.g. an Ω multigene): the insert is
    digested like the vector, leaving TWO candidate fragments — each surfaced
    in ``insert_fragments`` with an ``insert_frag_idx`` — and NEITHER is picked
    by size. `vector_enzymes` digests the backbone — a circular vector (or
    insert) must cut EXACTLY twice (an ambiguous ≥3-cut digest is REFUSED with
    the cut list). Type IIS enzymes (BsaI / BbsI / BsmBI …) are refused for the
    insert — use the Golden-Braid path (`design-gb-part` /
    `scrub-plasmid method:golden_braid`).

    EVERY (vector fragment × insert fragment × orientation) is tried; the
    response lists every COMPATIBLE product as ``{vector_frag_idx,
    insert_frag_idx, orientation, length, n_features, sequence,
    self_ligation}`` (nothing is picked by size). ``incompatible`` lists the
    combos whose sticky ends didn't match.

    ``self_ligation`` is the off-target report for that product's backbone
    fragment: ``vector_self_closes`` (the empty vector re-circularises —
    single-enzyme, blunt, or a compatible-cohesive pair such as SalI/XhoI;
    with ``empty_vector_bp`` and the re-closed joint's ``vector_self_junction``
    so you know whether a diagnostic digest linearises empty colonies),
    ``double_insert`` (tandem / inverted two-copy inserts also close),
    ``orientation_ambiguous``, and a ``risks`` list of ``{kind, severity,
    message, advice}``; ``clean: true`` with a ``clean_note`` when nothing
    off-target closes. Read-only — pair with `traditional-clone` to save a
    chosen product."""
    info, err = _agent_traditional_cloning_candidates(payload)
    if err is not None:
        return err
    assert info is not None             # err is None ⇒ info is populated
    # Trim the verbose per-feature lists from the read response (the write
    # path recomputes them); keep the product sequence for inspection.
    products = [{k: v for k, v in p.items() if k != "features"}
                for p in info["products"]]
    return {"ok": True,
            "insert":              info["insert"],
            "insert_fragments":    info["insert_fragments"],
            "n_vector_fragments":  info["n_vector_fragments"],
            "n_insert_fragments":  info["n_insert_fragments"],
            "products":            products,
            "incompatible":        info["incompatible"],
            "annotations_carried": info["annotations_carried"],
            "carried":             info.get("carried", {}),
            "carry_warnings":      info["carry_warnings"],
            "ignored": _agent_ignored_keys(payload, {
                "vector_seq", "vector_enzymes", "insert_seq",
                "insert_enzymes", "vector_circular", "insert_circular",
                "carry_annotations", "carry_strict", "vector_name",
                "insert_name", "vector_collection", "insert_collection"})}


def _agent_gg_carry_features(payload, parts, vseq):
    """Source per-part + vector feature dicts for ``carry_annotations`` on
    `golden-gate-assemble`. Returns
    ``(part_features, vector_features, warnings, carried, err)``.

    Same contract as `_agent_carry_source_features` on `traditional-clone`,
    one layer wider: each part and the vector may carry a ``name`` (the
    spec shape ``{sequence, name?}`` already used for lineage) naming the
    library entry to lift features from, resolved across EVERY collection
    and gated on an EXACT sequence match so coordinates can never be
    mis-placed. ``collection`` inside a part spec (or ``vector_collection``)
    pins one.

    Before this there was no supported way to get an annotated one-pot
    product at all: the endpoint 400'd on ``carry_annotations`` and pointed
    at `transfer-annotations` (sequence-similarity — wrong instrument, and
    its 30 bp floor drops every promoter/RBS/overhang) or
    `assemble-into-entry-vector` (needs a grammar-registered entry vector,
    which a custom UPD acceptor is not). 26 saved one-pot products landed
    with zero features (agent field report 2026-09-12)."""
    if not _payload_bool(payload, "carry_annotations", False):
        return None, None, [], {"vector": False, "parts": [], "any": False}, None
    raw_parts = payload.get("parts") or []
    strict = _payload_bool(payload, "carry_strict", False)
    warnings: "list[str]" = []
    carried = {"vector": False, "parts": [False] * len(parts), "any": False}
    # Asking to carry annotations with nothing to carry them FROM is a
    # caller error, not an empty result — same fail-loud rule
    # `traditional-clone` applies to a missing vector_name/insert_name.
    _named = [r for r in ([payload.get("vector")] + list(raw_parts))
               if isinstance(r, dict) and str(r.get("name") or "").strip()]
    if not _named and not str(payload.get("vector_name") or "").strip():
        return None, None, None, None, (
            {"error": "carry_annotations:true needs a 'name' on the vector "
                      "and/or at least one part (pass each input as "
                      '{"sequence": …, "name": "<library entry>"}) to source '
                      "features from a saved library entry"}, 400)

    def _spec(raw):
        """-> (name, collection) from a part/vector spec."""
        if isinstance(raw, dict):
            nm = _sanitize_label(raw.get("name"), max_len=200)
            return nm, raw.get("collection")
        return "", None

    def _one(name, coll_in, clean_seq, which):
        if not name:
            warnings.append(
                f"{which} has no 'name' — pass {{\"sequence\": …, "
                f"\"name\": \"<library entry>\"}} to carry its features")
            return [], None
        entry, err = _agent_resolve_carry_entry(name, coll_in, which)
        if err is not None:
            return None, err
        # `err is None` ⇒ the entry is populated; assert so pyright narrows
        # it off the (dict | None) union the tuple return widens to.
        assert entry is not None

        def _skip(msg):
            warnings.append(msg)
            if strict:
                return None, ({"error": msg, "carried": dict(carried)}, 422)
            return [], None

        gb = entry.get("gb_text") or ""
        if not gb:
            return _skip(f"{which} entry {name!r} has no stored sequence; "
                          "annotations not carried")
        try:
            rec = _gb_text_to_record(gb)
        except Exception:
            return _skip(f"{which} entry {name!r} could not be parsed; "
                          "annotations not carried")
        if _agent_carry_clean_bases(str(getattr(rec, "seq", "") or "")) \
                != clean_seq:
            return _skip(
                f"{which} sequence doesn't match saved entry {name!r} "
                "(rotation-matching not supported) — annotations not "
                "carried; pass the entry's sequence verbatim")
        return _agent_carry_feature_dicts(rec), None

    vname, vcoll = _spec(payload.get("vector"))
    if not vname:
        vname = _sanitize_label(payload.get("vector_name"), max_len=200)
        vcoll = payload.get("vector_collection")
    vec_feats, err = _one(vname, vcoll, _agent_carry_clean_bases(vseq),
                           "vector")
    if err is not None:
        return None, None, None, None, err
    if vec_feats:
        carried["vector"] = True
        carried["any"] = True

    part_feats: "list[list[dict]]" = []
    for i, pseq in enumerate(parts):
        raw = raw_parts[i] if i < len(raw_parts) else None
        pname, pcoll = _spec(raw)
        feats, err = _one(pname, pcoll,
                           _agent_carry_clean_bases(pseq), f"part {i + 1}")
        if err is not None:
            return None, None, None, None, err
        part_feats.append(feats or [])
        if feats:
            carried["parts"][i] = True
            carried["any"] = True
    return part_feats, vec_feats, warnings, carried, None


def _agent_golden_gate_inputs(payload):
    """Parse + validate a Golden Gate payload ``{parts, vector, enzyme?}``.
    Returns ``(parts, vector_seq, enzyme, None)`` or
    ``(None, None, None, (error_dict, status))``. Each part / the vector may be
    a bare sequence string or ``{sequence}``."""
    parts = payload.get("parts")
    if not isinstance(parts, list) or not parts:
        return None, None, None, (
            {"error": "'parts' must be a non-empty list of sequences"}, 400)
    if len(parts) > 30:
        return None, None, None, ({"error": "too many parts (max 30)"}, 400)
    clean: list = []
    for i, p in enumerate(parts):
        raw = (p if isinstance(p, str)
               else p.get("sequence") if isinstance(p, dict) else None)
        seq, err = _sanitize_bases(raw)
        if err:
            return None, None, None, ({"error": f"part[{i}]: {err}"}, 400)
        clean.append(seq)
    vraw = payload.get("vector")
    vraw = (vraw if isinstance(vraw, str)
            else vraw.get("sequence") if isinstance(vraw, dict) else None)
    vseq, verr = _sanitize_bases(vraw)
    if verr:
        return None, None, None, ({"error": f"'vector': {verr}"}, 400)
    enzyme = _sanitize_label(payload.get("enzyme") or "BsaI", max_len=40)
    # Resolve case + commercial synonyms the same way every other enzyme
    # input does — the digest engines key on the CATALOG spelling, so
    # `Eco31I` (Thermo's BsaI) has to become `BsaI` here or the reaction is
    # simulated with an enzyme that cuts nothing.
    match = _enzyme_resolve_one(enzyme)
    if match is None:
        return None, None, None, ({"error": f"unknown enzyme {enzyme!r}"}, 400)
    return clean, vseq, match[0], None


def _agent_gg_part_circular(payload, parts):
    """Parse ``part_circular`` — the per-part topology declaration shared by
    `simulate-golden-gate` (the preview) and `golden-gate-assemble` (the
    save). Returns ``(list[bool] | None, None)`` or ``(None, (err, status))``.

    Parts are digested as LINEAR fragments when it is absent. A part handed
    over as a whole circular PLASMID releases two bodies instead of one, and
    there is no sequence-only way to tell the two shapes apart (measured:
    every shape releases exactly two two-cut bodies read as a circle), so the
    caller declares it.

    **This lives here, not in a handler, because it used to live in the
    preview ALONE** — the save neither honoured the key nor refused it
    (`part_circular` was missing from the save's allow-list AND from
    `_AGENT_DANGEROUS_PARAMS`, and the save builds no ``ignored`` echo), so a
    part declared circular was re-read as LINEAR on the way to the library:
    `simulate-golden-gate` refused the design as ambiguous and
    `golden-gate-assemble`, handed the SAME payload, saved it ``ok: true``.
    One parser, both callers, so the pair cannot disagree again — the
    docstring's promise that the save "extends `simulate-golden-gate`" is
    only true if the shared keys are parsed once. See [INV-247]."""
    raw = payload.get("part_circular")
    if raw is None:
        return None, None
    if not isinstance(raw, (list, tuple)):
        return None, ({"error": "'part_circular' must be a list of booleans, "
                                "one per part"}, 400)
    if len(raw) != len(parts):
        return None, ({"error": f"'part_circular' has {len(raw)} entries "
                                f"but {len(parts)} parts were supplied — pass "
                                f"one per part, in the same order"}, 400)
    flags: "list[bool]" = []
    for idx, v in enumerate(raw):
        flag = _coerce_bool(v, name=f"part_circular[{idx}]")
        if isinstance(flag, str):
            return None, ({"error": flag}, 400)
        flags.append(flag)
    return flags, None


@_agent_endpoint("simulate-golden-gate")
def _h_simulate_golden_gate(app, payload):
    """Dry-run a Golden Gate / MoClo (Type IIS) one-pot assembly. Body:
    ``{parts: [seq, …], vector, enzyme?="BsaI", part_circular?: [bool, …]}``.

    **Parts are digested as LINEAR fragments** unless ``part_circular`` says
    otherwise (one boolean per part, same order). That matters: a part handed
    over as a whole circular PLASMID whose cassette spans bp 0 releases its
    BACKBONE as the "part", and the assembly then reports ``ok: true`` for a
    product that does not contain the part. ``result.parts_released`` reports
    what each part actually gave up — length, overhang pair and the topology
    it was read as — because there is no way to tell a linear fragment from a
    plasmid from the bases alone (every shape releases two two-cut bodies when
    read as a circle). A part declared circular that releases two fragments is
    REFUSED naming both, rather than one being picked by size.

    Digests each part + the vector with the Type IIS enzyme (BsaI / BsmBI /
    BbsI / SapI / Esp3I) and chains the released fragments by their 4 nt
    overhangs into a circular product — parts may be in ANY order, the
    overhangs set the order. Each part must release exactly one fragment
    (flank it with two inward enzyme sites).

    **The vector may be cut more than twice.** A destination plasmid carrying
    background enzyme sites is released as several pieces, and the real
    one-pot reaction puts ALL of them back around the parts; the design stays
    determinate as long as the overhangs are unique. Every released vector
    piece goes into the chain, and ``n_vector_fragments`` /
    ``n_vector_fragments_used`` say how many there were and how many the
    product kept.

    The ``result`` carries ``{ok, product_seq, length, n_parts, order,
    junctions:[{overhang}], n_residual_sites, n_vector_sites,
    n_vector_fragments, n_vector_fragments_used, vector_cut_bp, warnings,
    errors}`` — `warnings` flags a non-unique junction overhang, more than
    one circle that can form from the same fragments, or a residual enzyme
    site (it would be re-cut). When nothing closes, the error lists the
    vector's cut positions and EVERY fragment's two overhangs (plus
    ``vector_fragment_overhangs`` / ``part_overhangs``) so the dangling one
    is visible, instead of asserting the parts are at fault. Read-only —
    pair with `golden-gate-assemble` to save.

    ``carry_annotations: true`` previews the product's FEATURE map too,
    sourced from the ``name`` on each ``{sequence, name?}`` part / vector
    spec, exactly as `golden-gate-assemble` saves it (``result.features``,
    plus ``carried`` / ``carry_warnings``). The pair takes the same payload
    on purpose: a preview that silently dropped the key would disagree with
    the save that honoured it."""
    parts, vseq, enzyme, err = _agent_golden_gate_inputs(payload)
    if err is not None:
        return err
    assert parts is not None and vseq is not None and enzyme is not None
    (part_feats, vec_feats, carry_warnings,
     carried, carry_err) = _agent_gg_carry_features(payload, parts, vseq)
    if carry_err is not None:
        return carry_err
    # Per-part topology — parsed by the helper `golden-gate-assemble` shares,
    # so the preview and the save read the key identically ([INV-247]).
    part_circ, circ_err = _agent_gg_part_circular(payload, parts)
    if circ_err is not None:
        return circ_err
    try:
        result = _simulate_golden_gate(
            parts, vseq, enzyme=enzyme,
            part_features=part_feats, vector_features=vec_feats,
            part_circular=part_circ)
    except Exception as exc:
        _log.exception("agent simulate-golden-gate: assembler failed")
        return ({"error": f"assembler failed: {_scrub_path(str(exc))}"}, 500)
    # `ok` reports whether the ASSEMBLY worked, not whether the simulator
    # ran. Hardcoding it True meant a dry run that failed to close a circle
    # still answered `ok: true` at the top level while `result.ok` said
    # false — so the natural `if r["ok"]:` accepted a design that cannot be
    # built, and callers had to write `r.get("ok") or
    # r.get("result", {}).get("ok")` to get a straight answer (blue field
    # report #4). Still HTTP 200: the request was served, the reaction it
    # modelled is what failed. `errors`/`warnings` explain why.
    return {"ok": bool(result.get("ok")), "result": result,
            "carried": carried, "carry_warnings": carry_warnings,
            "annotations_carried": bool((carried or {}).get("any")),
            "ignored": _agent_ignored_keys(
                payload, {"parts", "vector", "enzyme", "carry_annotations",
                           "carry_strict", "vector_name",
                           "vector_collection",
                           # Was MISSING, so an honoured `part_circular` came
                           # back listed as ignored — the response flatly
                           # contradicting the topology it had just acted on
                           # ([INV-247]). `ignored` exists to make a no-op
                           # visible; a false entry on the one key guarding
                           # the backbone-as-part footgun teaches a careful
                           # caller to distrust a parameter that works.
                           "part_circular"})}


_AGENT_MUT_RE = re.compile(r"^([A-Z])(\d{1,5})([A-Z\*])$")


@_agent_endpoint("design-mutagenesis")
def _h_design_mutagenesis(app, payload):
    """Design SOE-PCR primers for a single-site mutation. Body:
    ``{cds_dna, mutation, codon_taxid?}``. `mutation` is a string
    like ``"W140F"`` (WT-aa, 1-based position, mutant-aa).

    Returns ``{outer, inner}`` — the outer + inner primer pairs
    `_mut_design_outer` / `_mut_design_inner` produce. The agent is
    free to save the result via `update-primer` or by setting up a
    Constructor save flow.
    """
    cds_dna = payload.get("cds_dna") or payload.get("sequence")  # SC-G alias
    if not isinstance(cds_dna, str) or not cds_dna.strip():
        return ({"error": "missing or non-string 'cds_dna'"}, 400)
    cds_clean = "".join(ch for ch in cds_dna.upper()
                          if ch in "ACGTRYWSMKBDHVN")
    if not cds_clean:
        return ({"error": "no IUPAC bases in 'cds_dna'"}, 400)
    if len(cds_clean) > 30_000:
        return ({"error": "'cds_dna' exceeds 30 kbp cap"}, 413)
    if len(cds_clean) % 3 != 0:
        return ({"error": f"'cds_dna' length {len(cds_clean)} is not a "
                  "multiple of 3 (CDS must be whole codons)"}, 400)
    mut_raw = payload.get("mutation")
    if not isinstance(mut_raw, str):
        return ({"error": "missing or non-string 'mutation'"}, 400)
    m = _AGENT_MUT_RE.match(mut_raw.strip())
    if m is None:
        return ({"error": f"mutation {mut_raw!r} doesn't match the "
                  "pattern '<WT-aa><1-based-pos><mut-aa>' "
                  "(e.g. 'W140F')"}, 400)
    wt_aa, pos_str, mut_aa = m.group(1), m.group(2), m.group(3)
    pos = int(pos_str)
    if pos < 1:
        return ({"error": "mutation position must be >= 1"}, 400)
    if (pos - 1) * 3 + 3 > len(cds_clean):
        return ({"error": f"mutation position {pos} is past the end of "
                  f"the {len(cds_clean) // 3}-aa CDS"}, 400)
    codon_taxid = payload.get("codon_taxid")
    codon_raw = None
    if codon_taxid is not None:
        if not isinstance(codon_taxid, str):
            return ({"error": "'codon_taxid' must be string"}, 400)
        entry = _codon_tables_get(codon_taxid)
        if entry is None:
            return ({"error": f"unknown codon_taxid {codon_taxid!r}"},
                    404)
        codon_raw = entry.get("raw")
    try:
        outer = _mut_design_outer(cds_clean)
        inner = _mut_design_inner(cds_clean, pos, mut_aa, wt_aa,
                                    codon_table=codon_raw)
    except (ValueError, RuntimeError) as exc:
        return ({"error": f"mutagenesis design failed: {exc}"}, 422)
    except Exception as exc:
        _log.exception("agent design-mutagenesis: unexpected failure")
        return ({"error": f"unexpected failure: {_scrub_path(str(exc))}"}, 500)
    return {"ok": True, "mutation": mut_raw, "outer": outer, "inner": inner}


def _record_to_scrub_feats(record) -> "list[dict]":
    """Build scrub-compatible feature dicts (type/start/end/strand, plus
    codon_start/transl_table/_exons for CDS) from a SeqRecord for the
    headless agent path — the subset of `PlasmidMap._parse` that
    `_scrub_design` consumes, using the hardened `_feat_bounds` for
    wrap-aware coordinates. CDS features carry their reading frame so the
    scrub stays protein-preserving without a mounted UI."""
    total = _seq_len(record)
    circular = _record_is_circular(record)
    out: "list[dict]" = []
    for feat in getattr(record, "features", []) or []:
        if feat.type == "source":
            continue
        b = _feat_bounds(feat, total, circular=circular)
        if b is None:
            continue
        start, end, strand = b
        d: dict = {"type": feat.type, "start": start, "end": end,
                   "strand": strand or 1, "label": _feat_label(feat)}
        loc = getattr(feat, "location", None)
        try:
            from Bio.SeqFeature import CompoundLocation
            # Spliced CDS: pass exon parts so `_translate_cds` splices introns
            # out before checking that a scrub edit is synonymous.
            #
            # The test MUST mirror `PlasmidMap._parse` — a TWO-part join is the
            # commonest spliced CDS there is (one intron), and the old
            # `len(parts) > 2` gate skipped every one of them. The scrub then
            # read exon 2 through the intron in a shifted frame and cheerfully
            # accepted an edit that changes the real protein. Exclude only the
            # shapes where the parts are not exons: an origin WRAP (the two
            # halves are already encoded in start/end) and a CONTIGUOUS split
            # (abutting parts — no intron, nothing spliced out).
            if isinstance(loc, CompoundLocation) and len(loc.parts) >= 2:
                # Same geometry as `PlasmidMap._parse` (`_feature_traversal`):
                # exons in FORWARD traversal order, so a spliced gene whose
                # transcript crosses bp 0 is checked in its real frame.
                trav = _feature_traversal(loc, total, circular=circular)
                fwd = list(trav[2]) if trav else []
                is_contiguous = all(
                    fwd[i][1] == fwd[i + 1][0]
                    or (fwd[i][1] == total and fwd[i + 1][0] == 0)
                    for i in range(len(fwd) - 1)
                )
                if len(fwd) >= 2 and not is_contiguous:
                    d["_exons"] = [(int(a), int(b)) for a, b in fwd]
        except (ImportError, TypeError, ValueError):
            pass
        if feat.type.upper() == "CDS":
            try:
                cs = int((feat.qualifiers.get("codon_start", ["1"]) or ["1"])[0])
                if cs in (2, 3):
                    d["codon_start"] = cs
            except (TypeError, ValueError, IndexError):
                pass
            try:
                tt = int((feat.qualifiers.get("transl_table", ["1"])
                          or ["1"])[0])
                if tt and tt != 1:
                    d["transl_table"] = tt
            except (TypeError, ValueError, IndexError):
                pass
        out.append(d)
    return out


@_agent_endpoint("scrub-plasmid")
def _h_scrub_plasmid(app, payload):
    """Plan a clone-free restriction-site scrub. Body:
    ``{seq?, features?, enzymes?, overlap?, method?, circular?, codon_taxid?}``.

    With no ``seq``, scrubs the plasmid currently on the canvas (using its
    CDS features so the cure stays synonymous / protein-preserving). When
    ``seq`` is given, pass ``features`` (a list of ``{type,start,end,strand,
    codon_start?,transl_table?}`` dicts) to protect overlapping CDSes —
    WITHOUT them every site is treated as non-coding and a coding site could
    change a protein. ``enzymes`` is a list of names (default BsaI/Esp3I/BbsI)
    — matched case-insensitively, commercial synonyms accepted (``Eco31I`` is
    ``BsaI``), and an unrecognised name is a **400**, never a scrub that
    quietly removes nothing and reports `ok: true` with an empty
    ``sites_removed``; ``overlap`` is ``"improved"`` (default) or
    ``"classic"``; ``codon_taxid`` (a registered codon-usage table id) makes
    coding cures prefer that host's frequent synonymous codons.

    ``method`` picks the re-circularization route: ``"quikchange"`` (default —
    one whole-plasmid amplicon that self-circularises) or ``"golden_braid"``
    (split into BsaI-tailed PCR fragments that a Golden Gate reaction
    reassembles seamlessly; BsaI is force-cured as the assembly enzyme).

    QuikChange returns ``{ok, method, enzymes, cured_seq, edits,
    sites_removed, sites_skipped, n_rounds, rounds, warnings}``. Golden Braid
    returns ``{ok, method, enzyme, cured_seq, edits, sites_removed,
    sites_skipped, n_fragments, fragments, verified, warnings, errors}`` —
    each fragment carrying its BsaI-tailed primer pair + junction overhangs.
    Design-only: never mutates the canvas or any file.
    """
    seq = payload.get("seq")
    feats: "list[dict]" = []
    if seq is not None:
        if not isinstance(seq, str) or not seq.strip():
            return ({"error": "'seq' must be a non-empty string"}, 400)
        feats_in = payload.get("features", [])
        if feats_in is None:
            feats_in = []
        if not isinstance(feats_in, list) or not all(
                isinstance(f, dict) for f in feats_in):
            return ({"error": "'features' must be a list of feature dicts"}, 400)
        feats = []
        for _i, _f in enumerate(feats_in):
            _f = dict(_f)
            for _k in ("start", "end"):
                if _f.get(_k) is not None:
                    _v = _coerce_int(_f[_k], name=f"features[{_i}].{_k}")
                    if isinstance(_v, str):
                        return ({"error": _v}, 400)
                    _f[_k] = _v
            feats.append(_f)
    else:
        rec = getattr(app, "_current_record", None)
        if rec is None:
            return ({"error": "no 'seq' provided and no plasmid is loaded"}, 400)
        seq = str(rec.seq)
        try:
            feats = _record_to_scrub_feats(rec)
        except Exception:
            _log.exception("scrub endpoint: feature extraction failed")
            feats = []
    if len(seq) > 1_000_000:
        return ({"error": "'seq' exceeds the 1 Mbp cap"}, 413)
    enzymes = payload.get("enzymes")
    if enzymes is not None:
        # `_scrub_resolve_sites` SKIPS a name the catalog doesn't know, so an
        # unrecognised (or merely mis-cased, or supplier-named) enzyme used to
        # scrub nothing and answer `ok: true, sites_removed: []` — which reads
        # as "your plasmid is already clean". Same vacuous pass
        # `list-restriction-sites` refuses, in the endpoint where being wrong
        # costs the most. [INV-189]
        if (shape_err := _agent_check_enzyme_list(enzymes)) is not None:
            return shape_err
        resolved_enz, unknown_enz = _resolve_enzyme_names(enzymes)
        if unknown_enz:
            return _agent_unknown_enzyme_error(
                unknown_enz, hint=" — call 'list-enzymes' for the catalog")
        if not resolved_enz:
            return ({"error":
                      "'enzymes' is empty — omit the key to scrub the "
                      "default set (BsaI / Esp3I / BbsI)"}, 400)
        enzymes = resolved_enz
    overlap = payload.get("overlap", "improved")
    if overlap not in ("improved", "classic"):
        return ({"error": "'overlap' must be 'improved' or 'classic'"}, 400)
    method = payload.get("method", "quikchange")
    if method not in ("quikchange", "golden_braid"):
        return ({"error": "'method' must be 'quikchange' or 'golden_braid'"}, 400)
    circular = payload.get("circular", True)
    if not isinstance(circular, bool):
        return ({"error": "'circular' must be a boolean"}, 400)
    codon_taxid = payload.get("codon_taxid")
    codon_raw = None
    if codon_taxid is not None:
        if not isinstance(codon_taxid, str):
            return ({"error": "'codon_taxid' must be a string"}, 400)
        entry = _codon_tables_get(codon_taxid)
        if entry is None:
            return ({"error": f"unknown codon_taxid {codon_taxid!r}"}, 404)
        codon_raw = entry.get("raw")
    rounds: list = []
    try:
        if method == "golden_braid":
            plan = _scrub_gb_design(seq, feats, enzymes, circular=circular,
                                    codon_raw=codon_raw)
        else:
            plan = _scrub_design(seq, feats, enzymes, circular=circular,
                                 codon_raw=codon_raw)
            if plan.get("ok"):
                for i, cl in enumerate(plan.get("clusters", []), 1):
                    rounds.append(_scrub_qc_primers(
                        plan["cured_seq"], cl["positions"],
                        circular=circular, overlap=overlap, round_no=i))
                if any(not r.get("error") for r in rounds):
                    qv_ok, _qv = _scrub_qc_verify(
                        plan.get("orig_seq", ""), plan["cured_seq"],
                        rounds, len(plan["cured_seq"]))
                    plan["verified"] = qv_ok
    except Exception as exc:
        _log.exception("agent scrub-plasmid: unexpected failure")
        return ({"error": f"unexpected failure: {_scrub_path(str(exc))}"}, 500)
    if method == "golden_braid":
        return {
            "ok": plan.get("ok", False),
            "method": "golden_braid",
            "enzyme": plan.get("enzyme", "BsaI"),
            "cured_seq": plan.get("cured_seq", ""),
            "edits": plan.get("edits", []),
            "sites_removed": plan.get("sites_removed", []),
            "sites_skipped": plan.get("sites_skipped", []),
            "n_fragments": plan.get("n_fragments", 0),
            "fragments": plan.get("fragments", []),
            "verified": plan.get("verified", False),
            # Longest homopolymer run in the CURED sequence. The cure scorer
            # avoids lengthening one, but where every silent option does, the
            # caller has to be able to see it rather than assert it by hand.
            "max_homopolymer_run": plan.get("max_homopolymer_run", 0),
            "warnings": plan.get("warnings", []),
            "errors": plan.get("errors", []),
        }
    return {
        "ok": plan.get("ok", False),
        "method": "quikchange",
        "verified": plan.get("verified", False),
        "enzymes": plan.get("enzymes", []),
        "cured_seq": plan.get("cured_seq", ""),
        "edits": plan.get("edits", []),
        "sites_removed": plan.get("sites_removed", []),
        "sites_skipped": plan.get("sites_skipped", []),
        "n_rounds": plan.get("n_rounds", 0),
        "rounds": rounds,
        "max_homopolymer_run": plan.get("max_homopolymer_run", 0),
        "warnings": plan.get("warnings", []),
    }


@_agent_endpoint("get-experiment")
def _h_get_experiment(app, payload):
    """Fetch one notebook entry (full body + metadata) by id.

    Body: ``{id, project?}``. Pass ``{project: "X"}`` to read project X's own
    notebook; omit it for the active project — the same selector
    `list-experiments` takes. Without it the endpoint could only ever see the
    active project, so an agent that had just written an entry into a named
    project could not read it back (audit 2026-11-09). The response echoes the
    resolved ``project``."""
    eid = _sanitize_experiment_id(payload.get("id"))
    if eid is None:
        return ({"error": "missing or invalid 'id'"}, 400)
    proj_in = payload.get("project")
    src, perr = _agent_project_experiments_list(proj_in)
    if perr is not None:
        return perr
    assert src is not None               # perr is None ⇒ src is populated
    for e in src:
        if e.get("id") == eid:
            out = {"experiment": _typed_clone(e)}
            if proj_in not in (None, ""):
                out["project"] = str(proj_in)
            return out
    where = (f" in project {str(proj_in)!r}" if proj_in not in (None, "")
             else " in the active project")
    return ({"error": f"no experiment with id {eid!r}{where}"}, 404)


@_agent_endpoint("create-experiment", write=True)
def _h_create_experiment(app, payload):
    """Create a new notebook entry. Body:
    ``{title?: str = "Untitled entry",
        body_md?: str = "",
        tags?: list[str] = [],
        project?: str}``.

    ``project`` files the entry into that named project (404 if no such
    project); omit it for the active one. It was implemented but documented as
    "the active project" only, so an agent reading the contract believed it
    had to `set-active-experiment-project` first — mutating global state a
    human may be sharing in the same session — or create-then-`move-experiment`
    (audit 2026-11-09). Every sibling endpoint documents the same selector.

    Routes through `_normalise_experiment_entry` so size caps + tag
    dedup + plasmid/action/gel xref extraction apply automatically.
    Returns the freshly-stamped entry id."""
    title = payload.get("title") or "Untitled entry"
    body  = payload.get("body_md") or ""
    tags  = payload.get("tags") or []
    if not isinstance(tags, list):
        return ({"error": "'tags' must be a list of strings"}, 400)
    proj_in = payload.get("project")
    # Sweep #26: RMW under `_state._cache_lock`.
    with _state._cache_lock:
        # Determine the target store: a SPECIFIC named project (SC-M-class —
        # `project` used to be silently ignored, filing into the active one),
        # or the active project's live store.
        named_proj = None
        projs = None
        if proj_in not in (None, ""):
            if not isinstance(proj_in, str):
                return ({"error": "'project' must be a string"}, 400)
            pname = proj_in.strip()
            if pname != (_get_active_project_name() or ""):
                projs = _load_experiment_projects()
                named_proj = next((p for p in projs
                                   if (p.get("name") or "") == pname), None)
                if named_proj is None:
                    return ({"error":
                              f"no experiment project named {pname!r}; create "
                              f"it with create-experiment-project"}, 404)
                entries = named_proj.setdefault("experiments", [])
            else:
                entries = _load_experiments()
        else:
            entries = _load_experiments()
        existing_ids: set[str] = {
            e.get("id") for e in entries if e.get("id")  # type: ignore[misc]
        }
        new_id = _new_experiment_id(existing_ids)
        entry = _normalise_experiment_entry({
            "id":      new_id,
            "title":   title if isinstance(title, str) else "",
            "body_md": body  if isinstance(body, str)  else "",
            "tags":    tags,
        }, fresh=True)
        entries.append(entry)
        if named_proj is not None:
            assert projs is not None     # `named_proj` set ⇒ projs was loaded
            err = _agent_save_or_500(
                lambda: _save_experiment_projects(projs),
                "experiment_projects")
        else:
            err = _agent_save_or_500(
                lambda: _save_experiments(entries), "Experiments")
        if err:
            return err
    _log_event("experiments.new", eid=new_id, via="agent")
    return {"ok": True, "id": new_id, "experiment": _typed_clone(entry),
            "project": (proj_in.strip()
                        if isinstance(proj_in, str) and proj_in.strip()
                        else _get_active_project_name() or "")}


@_agent_endpoint("update-experiment", write=True)
def _h_update_experiment(app, payload):
    """Update an existing notebook entry. Body:
    ``{id: str, title?: str, body_md?: str, tags?: list[str]}``.
    Fields not supplied keep their prior value. Re-normalises so
    body-byte cap / tag dedup / xref extraction stay consistent."""
    eid = _sanitize_experiment_id(payload.get("id"))
    if eid is None:
        return ({"error": "missing or invalid 'id'"}, 400)
    # Sweep #26: RMW under `_state._cache_lock`.
    with _state._cache_lock:
        entries = _load_experiments()
        for i, e in enumerate(entries):
            if e.get("id") != eid:
                continue
            merged = dict(e)
            if "title" in payload:
                t = payload["title"]
                merged["title"] = t if isinstance(t, str) else ""
            if "body_md" in payload:
                b = payload["body_md"]
                merged["body_md"] = b if isinstance(b, str) else ""
            if "tags" in payload:
                tg = payload["tags"]
                if not isinstance(tg, list):
                    return ({"error": "'tags' must be a list of strings"}, 400)
                merged["tags"] = tg
            entries[i] = _normalise_experiment_entry(merged, fresh=False)
            err = _agent_save_or_500(
                lambda: _save_experiments(entries), "Experiments",
            )
            if err:
                return err
            _log_event("experiments.save", eid=eid, via="agent")
            return {"ok": True, "experiment": _typed_clone(entries[i])}
    return ({"error": f"no experiment with id {eid!r}"}, 404)


@_agent_endpoint("create-experiment-project", write=True)
def _h_create_experiment_project(app, payload):
    """Create a new (empty) experiment project. Body:
    ``{name: str, description?: str = ""}``. Active-project pointer
    is NOT modified by this endpoint — call
    ``set-active-experiment-project`` afterwards if you want to
    work in the new project."""
    name = _sanitize_label(payload.get("name"), max_len=200)
    if not name:
        return ({"error": "missing 'name'"}, 400)
    desc = _sanitize_note(payload.get("description"))
    # Sweep #26: RMW under `_state._cache_lock`. Pre-fix the name-collision
    # check ran outside the lock so two concurrent creates with the
    # same name could both pass and both append.
    with _state._cache_lock:
        projs = _load_experiment_projects()
        if any((p.get("name") or "").strip() == name for p in projs):
            return ({"error":
                      f"project named {name!r} already exists"}, 409)
        projs.append({
            "name":        name,
            "description": desc,
            "experiments": [],
            "saved":       _date.today().isoformat(),
        })
        err = _agent_save_or_500(
            lambda: _save_experiment_projects(projs),
            "Experiment projects",
        )
        if err:
            return err
    _log_event("project.created", name=name, via="agent")
    return {"ok": True, "name": name}


@_agent_endpoint("list-gels")
def _h_list_gels(app, payload):
    """List every saved gel snapshot. Returns id, name, lane count,
    agarose %, and timestamps per gel (omits per-lane detail — fetch
    via ``get-gel``)."""
    out: "list[dict]" = []
    for g in _load_gels():
        lanes = g.get("lanes") or []
        n_lanes = len(lanes) if isinstance(lanes, list) else 0
        out.append({
            "id":          g.get("id", ""),
            "name":        g.get("name", ""),
            "n_lanes":     n_lanes,
            "agarose_pct": g.get("agarose_pct", 1.0),
            "created_at":  g.get("created_at", ""),
            "updated_at":  g.get("updated_at", ""),
        })
    return {"gels": out}


@_agent_endpoint("get-gel")
def _h_get_gel(app, payload):
    """Fetch one saved gel snapshot (full lane payload + notes)."""
    gid = _sanitize_gel_id(payload.get("id"))
    if gid is None:
        return ({"error": "missing or invalid 'id'"}, 400)
    entry = _find_gel(gid)
    if entry is None:
        return ({"error": f"no gel with id {gid!r}"}, 404)
    return {"gel": _typed_clone(entry)}


@_agent_endpoint("create-gel", write=True)
def _h_create_gel(app, payload):
    """Save a new gel snapshot. Body:
    ``{name: str, lanes: list[dict], agarose_pct?: float = 1.0,
        notes?: str = ""}``.
    Routes through `_normalise_gel_entry` (caps + clamps). Returns
    the freshly-stamped id."""
    name = payload.get("name")
    if not isinstance(name, str) or not name.strip():
        return ({"error": "missing 'name'"}, 400)
    name = name.strip()
    lanes = payload.get("lanes") or []
    if not isinstance(lanes, list):
        return ({"error": "'lanes' must be a list of dicts"}, 400)
    # Sweep #26 (2026-05-25): hold `_state._cache_lock` across the load +
    # mutate + save so concurrent agent calls can't both pass the
    # name-collision check and both append. Pre-fix two simultaneous
    # `create-gel` calls each loaded the same snapshot, each appended,
    # each saved — the second save's `_typed_clone(entries)` overwrote
    # the first's gel from the cache. RLock allows the nested re-entry
    # from `_save_gels`'s own locking.
    with _state._cache_lock:
        gels = _load_gels()
        if any((g.get("name") or "").strip() == name for g in gels):
            return ({"error": f"gel named {name!r} already exists"}, 409)
        existing_gel_ids: set[str] = {
            g.get("id") for g in gels if g.get("id")  # type: ignore[misc]
        }
        new_id = _new_gel_id(existing_gel_ids)
        entry = _normalise_gel_entry({
            "id":          new_id,
            "name":        name,
            "lanes":       lanes,
            "agarose_pct": payload.get("agarose_pct", 1.0),
            "notes":       payload.get("notes", ""),
        }, fresh=True)
        gels.append(entry)
        err = _agent_save_or_500(lambda: _save_gels(gels), "Gels")
    if err:
        return err
    _log_event("gel.created", gid=new_id, name=name, via="agent")
    return {"ok": True, "id": new_id, "gel": _typed_clone(entry)}


@_agent_endpoint("update-gel", write=True)
def _h_update_gel(app, payload):
    """Replace a saved gel's fields by id. Body:
    ``{id: str, name?: str, lanes?: list[dict],
        agarose_pct?: float, notes?: str}``. Fields not supplied
    keep their prior value. Re-normalises through `_normalise_gel_entry`."""
    gid = _sanitize_gel_id(payload.get("id"))
    if gid is None:
        return ({"error": "missing or invalid 'id'"}, 400)
    # Sweep #26: RMW under `_state._cache_lock` so concurrent renames /
    # field-merges don't drop each other's updates.
    with _state._cache_lock:
        gels = _load_gels()
        for i, g in enumerate(gels):
            if g.get("id") != gid:
                continue
            merged = dict(g)
            if "name" in payload:
                nm = payload["name"]
                if not isinstance(nm, str) or not nm.strip():
                    return ({"error":
                              "'name' must be a non-empty string"}, 400)
                new_name = nm.strip()
                if new_name != merged.get("name") and any(
                    (other.get("name") or "").strip() == new_name
                    for j, other in enumerate(gels) if j != i
                ):
                    return ({"error":
                              f"gel named {new_name!r} already exists"}, 409)
                merged["name"] = new_name
            if "lanes" in payload:
                ln = payload["lanes"]
                if not isinstance(ln, list):
                    return ({"error": "'lanes' must be a list"}, 400)
                merged["lanes"] = ln
            if "agarose_pct" in payload:
                merged["agarose_pct"] = payload["agarose_pct"]
            if "notes" in payload:
                nt = payload["notes"]
                merged["notes"] = nt if isinstance(nt, str) else ""
            gels[i] = _normalise_gel_entry(merged, fresh=False)
            err = _agent_save_or_500(lambda: _save_gels(gels), "Gels")
            if err:
                return err
            _log_event("gel.renamed", gid=gid, via="agent") \
                if "name" in payload else None
            return {"ok": True, "gel": _typed_clone(gels[i])}
    return ({"error": f"no gel with id {gid!r}"}, 404)


@_agent_endpoint("delete-gel", write=True)
def _h_delete_gel(app, payload):
    """Delete a saved gel snapshot by id."""
    gid = _sanitize_gel_id(payload.get("id"))
    if gid is None:
        return ({"error": "missing or invalid 'id'"}, 400)
    # Sweep #26: RMW under `_state._cache_lock` so a concurrent create-gel
    # can't insert into the snapshot we read but didn't persist.
    with _state._cache_lock:
        gels = _load_gels()
        new_gels = [g for g in gels if g.get("id") != gid]
        if len(new_gels) == len(gels):
            return ({"error": f"no gel with id {gid!r}"}, 404)
        err = _agent_save_or_500(
            lambda: _save_gels(new_gels), "Gels",
        )
    if err:
        return err
    _log_event("gel.deleted", gid=gid, via="agent")
    return {"ok": True, "id": gid, "remaining": len(new_gels)}


@_agent_endpoint("list-protein-motifs")
def _h_list_protein_motifs(app, payload):
    """List the merged protein-motif library (built-ins + user
    overrides). Each entry carries name, feature_type, sequence,
    color, description. Sourced from `_load_protein_motifs`."""
    return {"motifs": [
        {
            "name":         m.get("name", ""),
            "feature_type": m.get("feature_type", "Motif"),
            "sequence":     m.get("sequence", ""),
            "color":        m.get("color", ""),
            "description":  m.get("description", ""),
        }
        for m in _load_protein_motifs()
    ]}


@_agent_endpoint("set-protein-motif", write=True)
def _h_set_protein_motif(app, payload):
    """Create or override a protein motif. Body:
    ``{name: str, sequence: str, feature_type?: str = "Motif",
        color?: str = "", description?: str = ""}``.

    Persists only the user-modified entries (built-ins stay in code);
    `_load_protein_motifs` merges on read. If `name` matches a
    built-in, the user override replaces it in the merged list."""
    raw_name = payload.get("name")
    if not isinstance(raw_name, str) or not raw_name.strip():
        return ({"error": "missing 'name'"}, 400)
    # Sweep #26: defense-in-depth — route name + feature_type +
    # description + color through `_sanitize_label` so an agent
    # cannot smuggle terminal escape codes into the on-disk JSON.
    name = _sanitize_label(raw_name.strip(), max_len=200)
    if not name:
        return ({"error": "missing 'name'"}, 400)
    seq = payload.get("sequence")
    if not isinstance(seq, str) or not seq.strip():
        return ({"error": "missing 'sequence'"}, 400)
    seq = seq.strip().upper()
    # Same single-letter AA validation as `_h_optimize_protein`.
    invalid = [c for c in seq if c not in "ACDEFGHIKLMNPQRSTVWY*"]
    if invalid:
        return ({"error":
                  "non-canonical amino acids in 'sequence': "
                  f"{''.join(sorted(set(invalid)))!r}"}, 400)
    raw_ftype = payload.get("feature_type") or "Motif"
    ftype = (
        _sanitize_label(raw_ftype, max_len=200) or "Motif"
        if isinstance(raw_ftype, str) else "Motif"
    )
    raw_color = payload.get("color") or ""
    color = _sanitize_label(raw_color, max_len=64) if isinstance(raw_color, str) else ""
    raw_desc = payload.get("description") or ""
    desc = _sanitize_label(raw_desc, max_len=2000) if isinstance(raw_desc, str) else ""
    # Sweep #26: RMW under `_state._cache_lock` so concurrent set-protein-motif
    # calls can't both load the user file, both append/override, and
    # both save — second save wins.
    with _state._cache_lock:
        # Load existing user file directly (NOT the merged list, which
        # includes built-ins). `_load_protein_motifs` merges on read, so
        # we re-read the raw user file to know which entries to persist.
        try:
            user_entries, _ = _safe_load_json(
                _state._PROTEIN_MOTIFS_FILE, "Protein motifs",
            )
        except Exception as exc:
            _log.exception("agent set-protein-motif: load failed")
            return ({"error": f"load failed: {_scrub_path(str(exc))}"}, 500)
        user_entries = [
            e for e in user_entries if isinstance(e, dict)
        ]
        # Drop any existing entry with the same name (copy-on-write).
        user_entries = [
            e for e in user_entries if e.get("name") != name
        ]
        user_entries.append({
            "name":         name,
            "feature_type": ftype,
            "sequence":     seq,
            "color":        color,
            "description":  desc,
        })
        err = _agent_save_or_500(
            lambda: _save_protein_motifs(user_entries),
            "Protein motifs",
        )
        if err:
            return err
    _log_event("synthesis.protein.motif_edit", name=name, via="agent")
    return {"ok": True, "name": name}


@_agent_endpoint("delete-protein-motif", write=True)
def _h_delete_protein_motif(app, payload):
    """Delete a user-stored protein motif override. Built-in
    motifs cannot be deleted — only user overrides. If `name`
    matches a built-in but the user has not edited it, returns 404
    (nothing to delete). If the user has overridden a built-in,
    deleting the override restores the original built-in entry."""
    name = payload.get("name")
    if not isinstance(name, str) or not name.strip():
        return ({"error": "missing 'name'"}, 400)
    name = name.strip()
    # Sweep #26: RMW under `_state._cache_lock`.
    with _state._cache_lock:
        try:
            user_entries, _ = _safe_load_json(
                _state._PROTEIN_MOTIFS_FILE, "Protein motifs",
            )
        except Exception as exc:
            _log.exception("agent delete-protein-motif: load failed")
            return ({"error": f"load failed: {_scrub_path(str(exc))}"}, 500)
        user_entries = [
            e for e in user_entries if isinstance(e, dict)
        ]
        new_entries = [e for e in user_entries if e.get("name") != name]
        if len(new_entries) == len(user_entries):
            return ({"error":
                      f"no user-stored override for {name!r} "
                      "(built-ins cannot be deleted)"}, 404)
        err = _agent_save_or_500(
            lambda: _save_protein_motifs(new_entries),
            "Protein motifs",
        )
        if err:
            return err
    _log_event(
        "synthesis.protein.motif_edit",
        name=name, action="delete", via="agent",
    )
    return {"ok": True, "name": name}


_ENZYME_IUPAC_ALPHABET = frozenset("ACGTRYSWKMBDHVN")


def _agent_validate_custom_enzyme_payload(payload: dict) -> "dict | str":
    """Validate + canonicalise an agent-supplied custom-enzyme dict.
    Returns the persistable dict on success or an error string on
    failure — mirrors `AddCustomEnzymeModal._validate` so the agent
    surface accepts the same shape the UI does."""
    name = _sanitize_label(payload.get("name"), max_len=200)
    if not name:
        return "missing or non-string 'name'"
    if not (1 <= len(name) <= 64):
        return "'name' must be 1-64 characters"
    site = payload.get("site")
    if not isinstance(site, str) or not site.strip():
        return "missing or non-string 'site'"
    site = site.strip().upper()
    if not (4 <= len(site) <= 30):
        return "'site' must be 4-30 characters"
    bad = set(site) - _ENZYME_IUPAC_ALPHABET
    if bad:
        return f"'site' has non-IUPAC characters: {''.join(sorted(bad))!r}"
    fwd_raw = payload.get("fwd_cut")
    rev_raw = payload.get("rev_cut")
    if fwd_raw is None or rev_raw is None:
        return "missing 'fwd_cut' or 'rev_cut'"
    try:
        fwd_cut = int(fwd_raw)
        rev_cut = int(rev_raw)
    except (TypeError, ValueError):
        return "'fwd_cut' and 'rev_cut' must be integers"
    # Sweep #26: shared `_ENZYME_CUT_RANGE` constant — was hardcoded
    # ±30 in two places.
    lo, hi = -_ENZYME_CUT_RANGE, len(site) + _ENZYME_CUT_RANGE
    if not (lo <= fwd_cut <= hi) or not (lo <= rev_cut <= hi):
        return f"cut positions must be in {lo}..{hi}"
    ftype = _sanitize_label(payload.get("type"), max_len=64) or "other"
    supplier = _sanitize_label(payload.get("supplier"), max_len=64)
    return {
        "name":     name,
        "site":     site,
        "fwd_cut":  fwd_cut,
        "rev_cut":  rev_cut,
        "type":     ftype,
        "supplier": supplier,
    }


@_agent_endpoint("list-custom-enzymes")
def _h_list_custom_enzymes(app, payload):
    """List every user-added custom enzyme. Built-in NEB enzymes are
    NOT included — fetch the combined view via list-restriction-sites
    or `_state._all_enzymes_hook()` introspection. Each item carries name, site,
    fwd_cut, rev_cut, type, supplier."""
    return {"ok": True, "enzymes": _load_custom_enzymes()}


@_agent_endpoint("get-custom-enzyme")
def _h_get_custom_enzyme(app, payload):
    """Return a single custom enzyme by `name`. Body: ``{name}``."""
    name = payload.get("name")
    if not isinstance(name, str) or not name.strip():
        return ({"error": "missing or non-string 'name'"}, 400)
    name = name.strip()
    meta = _custom_enzyme_meta(name)
    if meta is None:
        return ({"error": f"unknown custom enzyme {name!r}"}, 404)
    return {"ok": True, "enzyme": meta}


@_agent_endpoint("create-custom-enzyme", write=True)
def _h_create_custom_enzyme(app, payload):
    """Add a new custom enzyme. Body:
    ``{name, site, fwd_cut, rev_cut, type?, supplier?}``. Returns 409
    if `name` collides with an existing built-in OR custom enzyme.
    Mirrors `AddCustomEnzymeModal` validation rules.

    Sweep #25 (2026-05-23) — Built-in NEB enzyme names are
    intentionally reserved: ``create-custom-enzyme`` refuses any
    name in ``_state._all_enzymes_hook()``, and ``update-custom-enzyme`` only
    matches existing CUSTOM entries (not built-ins). The earlier
    "add a custom enzyme with the same name to override" note
    in this docstring was aspirational — the actual implementation
    treats built-in names as read-only. Users wanting an alternate
    cut convention for a known enzyme name should append a suffix
    (e.g. ``BsaI-isoschiz``) instead.

    Sweep #25 (2026-05-23): collision-check + load + append + save
    wrapped in ``_state._cache_lock`` so two concurrent agent calls can't
    both pass the collision check on an identical cache snapshot and
    then both append (silently dropping the first writer's entry on
    the second save). RLock allows re-entry from ``_save_custom_enzymes``.
    Matches the worker-side RMW pattern from INV-51.
    """
    payload_or_err = _agent_validate_custom_enzyme_payload(payload)
    if isinstance(payload_or_err, str):
        return ({"error": payload_or_err}, 400)
    with _state._cache_lock:
        if payload_or_err["name"] in _state._all_enzymes_hook():
            return ({"error":
                      f"enzyme {payload_or_err['name']!r} already exists; "
                      "use update-custom-enzyme to modify"}, 409)
        entries = _load_custom_enzymes()
        entries.append(payload_or_err)
        if (err := _agent_save_or_500(
                lambda: _save_custom_enzymes(entries),
                "Custom enzymes")) is not None:
            return err
    _log_event("custom_enzyme.added",
                name=payload_or_err["name"], via="agent")
    return {"ok": True, "name": payload_or_err["name"]}


@_agent_endpoint("update-custom-enzyme", write=True)
def _h_update_custom_enzyme(app, payload):
    """Replace an existing custom enzyme by `name`. Built-in NEB
    enzymes are not editable via this endpoint (refuse with 400) —
    add a custom enzyme with the same name to override.

    Sweep #25: full RMW under ``_state._cache_lock`` (see
    ``_h_create_custom_enzyme`` docstring for rationale).
    """
    payload_or_err = _agent_validate_custom_enzyme_payload(payload)
    if isinstance(payload_or_err, str):
        return ({"error": payload_or_err}, 400)
    name = payload_or_err["name"]
    with _state._cache_lock:
        entries = _load_custom_enzymes()
        for i, e in enumerate(entries):
            if e.get("name") == name:
                entries[i] = payload_or_err
                if (err := _agent_save_or_500(
                        lambda: _save_custom_enzymes(entries),
                        "Custom enzymes")) is not None:
                    return err
                return {"ok": True, "name": name}
    return ({"error": f"unknown custom enzyme {name!r}"}, 404)


@_agent_endpoint("delete-custom-enzyme", write=True)
def _h_delete_custom_enzyme(app, payload):
    """Delete a custom enzyme by `name`. Built-in NEB enzymes are
    refused. Any enzyme collection that referenced the deleted name
    keeps the stale row — `_active_enzyme_allowed_set` filters
    against `_state._all_enzymes_hook()` so the stale name is dropped at
    scan time without separate housekeeping.

    Sweep #25: full RMW under ``_state._cache_lock`` (see
    ``_h_create_custom_enzyme`` docstring for rationale).
    """
    name = payload.get("name")
    if not isinstance(name, str) or not name.strip():
        return ({"error": "missing or non-string 'name'"}, 400)
    name = name.strip()
    with _state._cache_lock:
        entries = _load_custom_enzymes()
        new_entries = [e for e in entries if e.get("name") != name]
        if len(new_entries) == len(entries):
            return ({"error": f"unknown custom enzyme {name!r}"}, 404)
        if (err := _agent_save_or_500(
                lambda: _save_custom_enzymes(new_entries),
                "Custom enzymes")) is not None:
            return err
    _log_event("custom_enzyme.deleted", name=name, via="agent")
    return {"ok": True, "name": name}


@_agent_endpoint("list-enzyme-collections")
def _h_list_enzyme_collections(app, payload):
    """List every enzyme collection (named subset of the master
    catalog). Each item carries ``{name, enzymes: [str, ...]}``."""
    return {"ok": True, "collections": _load_enzyme_collections()}


@_agent_endpoint("create-enzyme-collection", write=True)
def _h_create_enzyme_collection(app, payload):
    """Create a new enzyme collection. Body:
    ``{name, enzymes?: [str, ...] = []}``. Returns 409 if a collection
    with the same name already exists. Unknown enzyme names are
    accepted at create time (they're filtered at scan time by
    `_active_enzyme_allowed_set` so the user can add custom enzymes
    later and have them participate retroactively)."""
    name = payload.get("name")
    if not isinstance(name, str) or not name.strip():
        return ({"error": "missing or non-string 'name'"}, 400)
    name = name.strip()
    enzymes = payload.get("enzymes") or []
    if not isinstance(enzymes, list) or not all(
            isinstance(e, str) for e in enzymes):
        return ({"error": "'enzymes' must be a list of strings"}, 400)
    # Sweep #25: full RMW under `_state._cache_lock` (see
    # `_h_create_custom_enzyme` docstring for rationale).
    with _state._cache_lock:
        entries = _load_enzyme_collections()
        if any(e.get("name") == name for e in entries):
            return ({"error":
                      f"enzyme collection {name!r} already exists; "
                      "use update-enzyme-collection to modify"}, 409)
        entries.append({"name": name, "enzymes": sorted(set(enzymes))})
        if (err := _agent_save_or_500(
                lambda: _save_enzyme_collections(entries),
                "Enzyme collections")) is not None:
            return err
    return {"ok": True, "name": name}


@_agent_endpoint("clear-entry-vectors-for-grammar", write=True)
def _h_clear_entry_vectors_for_grammar(app, payload):
    """Drop every entry-vector binding for one grammar id. Body:
    ``{grammar_id: str}``. Used by grammar-delete flows; agents
    rarely need this directly but it round-trips for symmetry."""
    gid = payload.get("grammar_id")
    if not isinstance(gid, str) or not gid:
        return ({"error": "missing 'grammar_id'"}, 400)
    try:
        n = _clear_entry_vectors_for_grammar(gid)
    except (OSError, RuntimeError) as exc:
        return ({"error": f"clear failed: {_scrub_path(str(exc))}"}, 500)
    _log_event(
        "entry_vector.cleared",
        grammar=gid, n_cleared=n, via="agent",
    )
    return {"ok": True, "grammar_id": gid, "n_cleared": n}


# Deferred data handlers (Phase D: relocated-blocker + hooked-engine endpoints)
# Hard cap on per-side sequence length to keep DP memory bounded.
# 200 kb on each side = ~80 GB if naive O(NM); Biopython's aligner is
# smarter than that but we still don't want the user pasting a
# chromosome.
_PAIRWISE_MAX_LEN = 200_000


# Output formats accepted by the bulk-export helper. Each maps to a
# writer function + canonical extension. Keep in sync with the format
# Select in `BulkExportCollectionModal` and the agent endpoint's
# `format` validation.
_BULK_EXPORT_FORMATS: dict = {
    "genbank": ("gb",   "GenBank"),
    "embl":    ("embl", "EMBL"),
    "fasta":   ("fa",   "FASTA"),
    "dna":     ("dna",  "CommercialSaaS .dna"),
    "png":     ("png",  "Map image (PNG)"),
    "svg":     ("svg",  "Map image (SVG)"),
}


# Module-level cache globals that hold cleared persisted state. Every
# entry MUST exist as `_<name>_cache: ... | None = None` somewhere in
# this module — `_perform_master_delete` looks them up by name and
# resets to None so the next read re-loads from (now empty) disk.
# Adding a new cache? Append it here AND to `_protect_user_data` in
# tests/conftest.py.
_MASTER_DELETE_CACHE_ATTRS: tuple = (
    "_library_cache",
    "_collections_cache",
    "_parts_bin_cache",
    "_parts_bin_collections_cache",
    "_primers_cache",
    "_primer_collections_cache",
    "_primer_usage_cache",            # sweep #20: was missed, primer use-count map
    "_features_cache",
    "_feature_colors_cache",
    "_feature_library_index_cache",   # sweep #20: was missed, feature-library lookup index
    "_grammars_cache",
    "_entry_vectors_cache",
    "_codon_tables_cache",
    "_settings_cache",
    "_experiments_cache",
    "_experiment_projects_cache",
    "_gels_cache",
    "_protein_motifs_cache",   # sweep #15: protein-motif user overrides
    "_custom_enzymes_cache",      # user-added restriction enzymes
    "_enzyme_collections_cache",  # enzyme-set collections
    "_hmm_db_catalog_cache",      # sweep #28: HMM database registry
    "_protein_collections_cache",  # named protein-sequence collections (operon workbench)
    "_model_collections_cache",   # BABS model-picker collections (INV-139)
    "_protocol_collections_cache",  # OT-2 saved protocol designs
    "_custom_labware_cache",      # OT-2 custom labware definitions
)


# Per-lane source kinds. The UI surfaces these in a Select dropdown.
_LANE_SOURCES: tuple[tuple[str, str], ...] = (
    ("Empty",          "empty"),
    ("Ladder",         "ladder"),
    ("Plasmid (uncut)", "plasmid"),
    ("Digest",         "digest"),
    ("PCR amplicon",   "pcr"),
)


_TOOLS_FILTER_MAX = 25


@_agent_endpoint("tools")
def _h_tools(app, payload):
    """Self-describe: every endpoint with its read/write mode and full
    request-body documentation. Body (all optional):
    ``{filter?: str, brief?: bool}``.

    `filter` ranks by name and docstring (a name hit weighs 3, a doc hit 1),
    returns the best 25 and reports the honest ``total_matches`` alongside
    ``capped`` — so a budgeted caller can search for a VERB
    (``{"filter": "primer"}``) instead of reading the whole ~150 KB
    catalogue or guessing a name. ``brief: true`` drops `doc_full` from a
    filtered page for a cheap name-and-summary scan. Unfiltered, the full
    list comes back as before, now with `count` / `total_matches`.

    Each entry is ``{name, method, write, doc, doc_full}`` — ``doc`` is
    the one-line summary; ``doc_full`` (snag #19) is the COMPLETE
    docstring, which documents the request body (required / optional
    keys, aliases, enums, size caps) so a caller forms a correct request
    in one round-trip instead of N trial-and-error 400s.

    Global error-shape contract every endpoint follows:
      * Success     → ``200`` with handler-specific JSON.
      * Bad input   → ``400`` with ``{"error": "..."}`` describing the
                       field that failed validation.
      * Auth        → ``401`` for write endpoints called without the
                       bearer token.
      * Missing     → ``404`` when the requested object (library entry,
                       collection, hmm file) doesn't exist.
      * Stale ref   → ``409`` when the request was valid at receive time
                       but the canvas record / library state moved on
                       before apply (audit sweep #4 added this to
                       `transfer-annotations`; mirrors
                       `replace-sequence`). Retry against current state.
      * Loaded?     → ``422`` for endpoints that need a record loaded
                       but `_current_record is None`.
      * Save fail   → ``500`` with ``{"error": "save failed for X: ..."}``
                       when the disk write raised (disk-full, RO mount,
                       EACCES). The in-process UI user ALSO sees a
                       failure toast via `_notify_save_failure`. Agent
                       endpoints route through `_agent_save_or_500` so
                       the shape is uniform across 7 write paths
                       (delete-from-library, create/delete/rename-
                       collection, set-active-collection,
                       bulk-import-folder, set-plasmid-status).
      * Crash       → ``500`` with ``{"error": "...", "type": "..."}``
                       (the dispatcher's catch-all).
    """
    # `/tools` is served unauthenticated and AHEAD of the dispatcher's
    # envelope wrapper (which adds the universal `data`/`_stale` fields),
    # so it deliberately returns a bare ``{endpoints: [...]}`` — no `data`
    # mirror. It is ONE of the two pre-envelope bare responses (the other is
    # `/healthz`, the readiness probe); the "every response carries `data`"
    # contract holds only for AUTHENTICATED endpoints (docs/agent-api.md).
    # Duplicating this response's `doc_full` corpus under `data` would double
    # the single largest payload in the API (~150 KB → ~300 KB) for zero
    # ergonomic gain — a client calling the discovery endpoint reads
    # `endpoints` by name.
    #
    # `filter` is the BUDGETED form of discovery. The unfiltered payload is
    # ~150 KB of `doc_full`, which is the whole catalogue and also far more
    # than most callers can afford to read in one go — and a catalogue that
    # does not survive the channel is the `[INV-202]` failure: there, every
    # tool result was sliced at 6000 chars, so a model saw 51 of 264
    # endpoints as truncated JSON with no sign anything was missing, and
    # concluded features did not exist. Ranked name-and-doc matching with an
    # honest `total_matches` is what that invariant built for the local
    # model; this exposes the same thing over HTTP so no caller has to
    # choose between 150 KB and guessing a name.
    _filter = payload.get("filter") if isinstance(payload, dict) else None
    _terms: "list[str]" = []
    if isinstance(_filter, str) and _filter.strip():
        _terms = [t for t in re.split(r"[^a-z0-9]+", _filter.lower()) if t]
    _brief = _payload_bool(payload, "brief", False) if _terms else False

    def _rank(name: str, doc: str) -> int:
        """Name hits weigh 3, doc hits 1 — the ranking `[INV-202]` measured."""
        nm, dc = name.lower(), doc.lower()
        return sum((3 if t in nm else 0) + (1 if t in dc else 0)
                   for t in _terms)

    rows = [
        {
            "name":   name,
            "method": "POST" if write else "GET",
            "write":  write,
            "doc":    (fn.__doc__ or "").strip().split("\n")[0],
            # Snag #19: the FULL docstring, not just its first line. Each
            # handler's body shape (required/optional keys, aliases,
            # enums, caps) is documented in prose here — emitting it lets
            # an agent get the request schema in ONE self-describe call
            # instead of N trial-and-error 400s. `inspect.getdoc` strips
            # the uniform leading indentation so it reads cleanly.
            "doc_full": inspect.getdoc(fn) or "",
        }
        for name, (fn, write) in sorted(_state._AGENT_HANDLERS.items())
    ]
    if not _terms:
        # Deliberately still the BARE `{endpoints: [...]}` it has always been.
        # `/tools` is served ahead of the dispatcher's envelope and a client
        # may rely on that exact shape (`test_tools_handler_returns_bare_shape`
        # pins it), so the unfiltered reply gains nothing — `len(endpoints)` is
        # the count. The extra `count` / `total_matches` / `capped` keys ride
        # only on the FILTERED reply, which is new surface and breaks nothing.
        return {"endpoints": rows}
    scored = [(r, _rank(r["name"], r["doc_full"])) for r in rows]
    hits = sorted((r for r, s in scored if s > 0),
                  key=lambda r: (-_rank(r["name"], r["doc_full"]), r["name"]))
    # `total_matches` is the TRUE count, reported even when the page is
    # capped, so "25 shown" can never be read as "25 exist".
    out = hits[:_TOOLS_FILTER_MAX]
    if _brief:
        out = [{k: v for k, v in r.items() if k != "doc_full"} for r in out]
    return {"endpoints": out, "count": len(out),
            "total_matches": len(hits), "filter": _filter,
            "capped": len(hits) > len(out)}


_EXPORT_GENBANK_EXTS = (".gb", ".gbk", ".genbank")


_EXPORT_GFF_EXTS     = (".gff", ".gff3")


_EXPORT_FASTA_EXTS   = (".fa", ".fasta", ".fna")


@_agent_endpoint("export-genbank", write=True)
def _h_export_genbank(app, payload):
    """Write the current record to `path` as GenBank. Body: ``{path}``.
    Path may be relative (resolved against $HOME). Doesn't change the
    record's `_source_path`, so subsequent `save` calls still target
    the original location."""
    rec = getattr(app, "_current_record", None)
    if rec is None:
        return ({"error": "no plasmid loaded"}, 422)
    path = _sanitize_path(payload.get("path"))
    if path is None:
        return ({"error": "missing 'path'"}, 400)
    if (ext_err := _check_export_extension(
            path, _EXPORT_GENBANK_EXTS, "GenBank")) is not None:
        return ({"error": ext_err}, 400)
    err = _check_agent_write_path(path)
    if err is not None:
        return ({"error": err}, 403)
    try:
        result = _export_genbank_to_path(rec, path)
    except (OSError, ValueError) as exc:
        return ({"error": f"export failed: {_scrub_path(str(exc))}"}, 500)
    return {"ok": True, **result}


@_agent_endpoint("export-gff", write=True)
def _h_export_gff(app, payload):
    """Write the current record to `path` as GFF3. Body: ``{path}``.
    Wrap features become two GFF3 rows joined by a shared `ID=...`
    attribute. Returns ``{ok, path, bp, features}``."""
    rec = getattr(app, "_current_record", None)
    if rec is None:
        return ({"error": "no plasmid loaded"}, 422)
    path = _sanitize_path(payload.get("path"))
    if path is None:
        return ({"error": "missing 'path'"}, 400)
    if (ext_err := _check_export_extension(
            path, _EXPORT_GFF_EXTS, "GFF3")) is not None:
        return ({"error": ext_err}, 400)
    err = _check_agent_write_path(path)
    if err is not None:
        return ({"error": err}, 403)
    try:
        result = _export_gff_to_path(rec, path)
    except OSError as exc:
        return ({"error": f"export failed: {_scrub_path(str(exc))}"}, 500)
    return {"ok": True, **result}


@_agent_endpoint("export-fasta", write=True)
def _h_export_fasta(app, payload):
    """Write the current sequence to `path` as FASTA. Body: ``{path}``.
    Single-record FASTA with the plasmid name as the header."""
    rec = getattr(app, "_current_record", None)
    if rec is None:
        return ({"error": "no plasmid loaded"}, 422)
    path = _sanitize_path(payload.get("path"))
    if path is None:
        return ({"error": "missing 'path'"}, 400)
    if (ext_err := _check_export_extension(
            path, _EXPORT_FASTA_EXTS, "FASTA")) is not None:
        return ({"error": ext_err}, 400)
    err = _check_agent_write_path(path)
    if err is not None:
        return ({"error": err}, 403)
    try:
        # The DISPLAY name, not the underscored LOCUS slug — a FASTA header
        # has neither the 16-character limit nor the no-space rule. [INV-98]
        result = _export_fasta_to_path(
            (getattr(rec, "_tui_display_name", None)
             or rec.name or rec.id or "plasmid"),
            str(rec.seq),
            path,
        )
    except (OSError, ValueError) as exc:
        return ({"error": f"export failed: {_scrub_path(str(exc))}"}, 500)
    return {"ok": True, **result}


@_agent_endpoint("bulk-export-collection", write=True)
def _h_bulk_export_collection(app, payload):
    """Write every plasmid in `collection` to `dir` as files of
    `format`. Body: ``{collection, format, dir}``. ``format`` ∈
    {"genbank", "embl", "fasta", "dna"}. Returns ``{ok, total,
    written, failures, dir}`` mirroring `_bulk_export_collection`.
    Per-entry failures don't abort the batch — each is reported in
    the `failures` list. Path is sanitised + symlink-refused via the
    same checks `export-genbank` uses on the target dir."""
    coll = payload.get("collection")
    if not coll or not isinstance(coll, str):
        return ({"error": "missing 'collection'"}, 400)
    fmt = payload.get("format")
    if not isinstance(fmt, str) or fmt not in _BULK_EXPORT_FORMATS:
        return ({"error": (
            f"unknown format {fmt!r}; "
            f"choose one of {sorted(_BULK_EXPORT_FORMATS)}"
        )}, 400)
    target = _sanitize_path(payload.get("dir"))
    if target is None:
        return ({"error": "missing 'dir'"}, 400)
    if target.exists() and not target.is_dir():
        return ({"error": f"target is not a directory: {target}"}, 400)
    err = _check_agent_write_path(target)
    if err is not None:
        return ({"error": err}, 403)
    try:
        result = _state._bulk_export_collection_hook(coll, fmt, target)
    except (OSError, ValueError) as exc:
        return ({"error": f"bulk export failed: {_scrub_path(str(exc))}"}, 500)
    return {"ok": True, **result}


@_agent_endpoint("find-sequence")
def _h_find_sequence(app, payload):
    """Locate a DNA subsequence / IUPAC motif on the loaded record. Body:
    ``{query, both_strands?, max_hits?}``.

    * ``query`` — ACGT/U or IUPAC bases (e.g. ``GAATTC``, ``GGWCC``,
      ``NNNGATCNNN``); case-insensitive, U treated as T.
    * ``both_strands`` — also search the reverse-complement strand (default
      ``true``); reverse hits report the FORWARD coordinate with ``strand: -1``
      (sacred invariant #2). A palindromic match is reported ONCE, on the
      forward strand (mirrors invariant #1).
    * ``max_hits`` — cap on returned hits (default 100, max 10000).

    Wrap-aware on a circular plasmid (a motif spanning the origin is found).
    Matches are non-overlapping (``re.finditer``). Returns ``hits:
    [{start, end, strand, match, wraps}]`` — 0-based half-open ``[start, end)``
    in FORWARD coordinates; ``end <= start`` with ``wraps: true`` when the hit
    crosses the origin. Read-only — does not change the record.

    Pass ``entry`` (a library entry's name or id, optionally qualified by
    ``collection``) to search THAT entry instead of the canvas, without
    loading it — the `[INV-230]` parameter. Screening a collection for a
    motif otherwise had to `load-entry` each one, which is a write and is
    refused outright under `--read-only`; and a caller who named the molecule
    any other way used to get the canvas back with a 200 ([INV-251])."""
    rec, basis, err = _agent_target_record(app, payload)
    if err is not None:
        return err
    if rec is None:
        return ({"error": "no plasmid loaded"}, 422)
    raw = payload.get("query")
    if not isinstance(raw, str) or not raw.strip():
        return ({"error": "missing 'query' (ACGT / IUPAC bases)"}, 400)
    q = raw.strip().upper().replace("U", "T")
    if not re.fullmatch(r"[ACGTRYSWKMBDHVN]+", q):
        return ({"error": "'query' must be ACGT / IUPAC bases"}, 400)
    seq = str(getattr(rec, "seq", "") or "").upper()
    n = len(seq)
    if n == 0 or len(q) > n:
        return _agent_stamp_basis(
            {"ok": True, "query": q, "n_hits": 0, "hits": []}, basis)
    both = payload.get("both_strands", True)
    if not isinstance(both, bool):
        both = str(both).strip().lower() not in ("false", "0", "no", "off", "")
    max_hits = _coerce_int(payload.get("max_hits", 100), name="max_hits")
    if isinstance(max_hits, str):
        return ({"error": max_hits}, 400)
    max_hits = max(1, min(int(max_hits), 10000))
    circular = _record_is_circular(rec)
    extra = (len(q) - 1) if circular else 0
    search = (seq + seq[:extra]) if extra else seq
    hits: "list[dict]" = []
    seen: "set[tuple[int, int]]" = set()

    def _scan(pattern, strand) -> bool:
        for m in pattern.finditer(search):
            s = m.start()
            if s >= n:                       # duplicate from the wrap region
                break
            e = s + len(q)
            wraps = e > n
            end = (e - n) if wraps else e
            key = (s, end)
            if key in seen:                  # palindrome already found forward
                continue
            seen.add(key)
            hits.append({"start": s, "end": end, "strand": strand,
                         "match": m.group(), "wraps": wraps})
            if len(hits) >= max_hits:
                return True
        return False

    full = _scan(_iupac_pattern(q), 1)
    if both and not full:
        _scan(_iupac_pattern(_rc(q)), -1)
    hits.sort(key=lambda h: (h["start"], -h["strand"]))
    return _agent_stamp_basis(
        {"ok": True, "query": q, "circular": circular,
         "n_hits": len(hits), "hits": hits[:max_hits]}, basis)


@_agent_endpoint("export-migrate-archive", write=True)
def _h_export_migrate_archive(app, payload):
    """Package ALL user data into one portable, compressed ``.zip`` (backup, or
    moving to another machine). Body: ``{path, include_hmm?}``. ``path`` must end
    in ``.zip``; ``include_hmm`` (default false) bundles the large HMM databases
    too (re-derivable from the always-included catalog otherwise).

    READ-ONLY with respect to the data dir — it only copies user data OUT, never
    modifies it. The inverse (IMPORT) is deliberately NOT exposed over the agent
    API: it replaces ALL data, the same risk class as Master Delete. Returns
    ``{path, bytes, n_files, n_dirs, included_hmm}``."""
    path = _sanitize_path(payload.get("path"))
    if path is None:
        return ({"error": "missing 'path'"}, 400)
    if (ext_err := _check_export_extension(
            path, (".zip",), "migrate archive")) is not None:
        return ({"error": ext_err}, 400)
    err = _check_agent_write_path(path)
    if err is not None:
        return ({"error": err}, 403)
    include_hmm = _payload_bool(payload, "include_hmm", False)
    try:
        result = _export_migrate_archive(path, include_hmm=include_hmm)
    except OSError as exc:
        return ({"error": f"export failed: {_scrub_path(str(exc))}"}, 500)
    return {"ok": True, **result,
            "ignored": _agent_ignored_keys(payload, {"path", "include_hmm"})}


def _site_wraps(rec_start, rec_end) -> bool:
    """An origin-spanning site has its recognition END at a LOWER coordinate
    than its start — that, and only that, is the wrap."""
    return (isinstance(rec_start, int) and isinstance(rec_end, int)
            and rec_end < rec_start)


@_agent_endpoint("list-restriction-sites")
def _h_list_restriction_sites(app, payload):
    """Scan the loaded record for restriction sites. Body:
    ``{enzymes?: [str, ...], min_length?: int, unique_only?: bool,
       respect_active_collection?: bool = true, entry?, collection?}``.

    ``entry`` scans a library entry instead of the canvas, without loading it
    (see `get-sequence`); the active ENZYME collection still applies, since
    that is a preference about which enzymes you own, not about which
    molecule is on screen.

    Default scans the combined catalog (built-in NEB ∪ user-added
    custom enzymes) with `min_length=4` and `unique_only=False`.

    When ``enzymes`` is omitted AND ``respect_active_collection`` is
    true (the default), the agent endpoint mirrors the UI overlay: if
    the user has set an active enzyme collection, only those enzymes
    surface in the result. Pass ``respect_active_collection=false`` to
    force a full-catalog scan regardless. Explicit ``enzymes`` always
    wins.

    Returns each hit as ``{enzyme, start, end, strand, cut_bp,
    bottom_cut_bp, site, wraps}`` — `cut_bp`/`bottom_cut_bp` are absolute
    top-strand coordinates of the two strand cuts, `site` the recognition
    sequence, so fragment sizes can be checked without a private table of
    cut offsets.

    **An unknown enzyme name is a 400, never an empty result.** Names are
    matched case-insensitively against the combined catalog; anything that
    doesn't match comes back as `unknown_enzymes` with near-miss
    suggestions. This matters because the failure it replaces was
    wrong-answer-shaped: a typo used to return `count: 0`, which reads as
    "no sites here" rather than "I never looked".

    **Isoschizomers resolve by the name you asked for.** The scan collapses
    enzymes that share a recognition site and cut (BsmBI / Esp3I / BsmBI-v2,
    BsaI / BspTNI, EcoRI / EcoRI-HF) onto ONE label so the map stays
    readable; asking for a name on the losing side of that collapse used to
    return nothing. Named enzymes now go into the scan as the hand-picked
    set, and every hit is reported under each requested spelling.
    `equivalent_enzymes` lists the names that cut identically but weren't
    asked for.

    **Commercial synonyms resolve too.** The same enzyme is sold under
    different names by different suppliers — Thermo's `Eco31I` is NEB's
    `BsaI`, `LguI` is `SapI`, `AarI` is `PaqCI` — and the scan now accepts
    either. Hits come back labelled with the name YOU asked for.

    **NEOschizomers stay apart.** XmaI (`C^CCGGG`) and SmaI (`CCC^GGG`) read
    the same six bases and leave different ends, so they are NOT
    interchangeable and this endpoint reports both — even though the plasmid
    map deliberately draws one bar for the pair. Same for Acc65I/KpnI,
    ApaI/PspOMI, NheI/BmtI, KasI/NarI, AatII/ZraI, SacI/Eco53kI.

    Note that `min_length` does not apply to an explicit `enzymes` list (a
    hand-picked short cutter is kept) — passing both returns a `warnings`
    entry saying so."""
    rec, basis, err = _agent_target_record(app, payload)
    if err is not None:
        return err
    if rec is None:
        return ({"error": "no plasmid loaded"}, 422)
    enzymes = payload.get("enzymes")
    # Accept the singular `enzyme` as an alias and a bare string under
    # either key (agent-API feedback P1-3): the natural first guess is
    # `{enzyme: "BsaI"}`, and silently dropping it (then scanning the whole
    # catalog) is the SC-D "ignored routing param" footgun — the result
    # looks authoritative while answering a different question.
    if enzymes is None and payload.get("enzyme") not in (None, ""):
        enzymes = payload.get("enzyme")
    if isinstance(enzymes, str):
        # `?enzymes=EcoRI,BamHI` — a GET query string has no lists; split it
        # the way `digest` does.
        enzymes = _agent_enzyme_string_list(enzymes)
    resolved: "list[str]" = []
    if enzymes is not None:
        # Shape, size and element type up front. A mixed-type list (e.g.
        # `[1, 2.5, null]`) used to build a set whose `not in` check silently
        # filtered every hit to zero; the size cap bounds the name resolution
        # below.
        if (shape_err := _agent_check_enzyme_list(enzymes)) is not None:
            return shape_err
        # Every requested name must BE an enzyme. Pre-fix an unrecognised
        # name — a typo, or an isoschizomer spelling the scan files under a
        # different label — filtered every hit away and returned
        # `{"sites": [], "count": 0}`, so "check this construct carries no
        # Esp3I site" answered "clean" without ever having scanned for one.
        # A safety check that cannot fail is worse than no check at all, so
        # an unknown name is a 400 now. An empty list is refused for the
        # same reason: it reads as "no enzymes matched", not "scan
        # everything".
        resolved, unknown = _resolve_enzyme_names(enzymes)
        if unknown:
            return _agent_unknown_enzyme_error(
                unknown, hint=" — call 'list-enzymes' for the catalog, or "
                               "'create-custom-enzyme' to add one")
        if not resolved:
            return ({"error":
                      "'enzymes' is empty — omit the key to scan the "
                      "catalog"}, 400)
    min_len = _coerce_int(payload.get("min_length", 4),
                            name="min_length")
    if isinstance(min_len, str):
        return ({"error": min_len}, 400)
    # A `min_length` longer than the longest recognition site in the catalog
    # can only ever return zero sites — and `count: 0` reads as "this
    # construct is clean", not as "that filter excluded every enzyme there
    # is". Same vacuous-pass shape as an unrecognised enzyme name, so it gets
    # the same refusal. The bound is read from the catalog so it can't go
    # stale when a longer-site enzyme is added.
    try:
        longest_site = max((len(str(v[0])) for v in
                            (_state._all_enzymes_hook() or {}).values()),
                           default=0)
    except Exception:                       # pragma: no cover - hook absent
        longest_site = 0
    if longest_site and min_len > longest_site:
        return ({"error":
                  f"min_length {min_len} is longer than the longest "
                  f"recognition site in the catalog ({longest_site} bp), so "
                  "this would report zero sites for every enzyme — check the "
                  "units (min_length is in BASE PAIRS)"}, 400)
    min_len = max(0, min_len)
    unique = _payload_bool(payload, "unique_only", False)
    respect_active = _payload_bool(payload, "respect_active_collection", True)
    seq = str(rec.seq)
    is_circular = _record_is_circular(rec)
    warnings: "list[str]" = []

    # A hand-picked name list goes INTO the scan as `allowed_enzymes` rather
    # than being post-filtered off a full-catalog scan. `_scan_restriction_
    # sites_impl` collapses isoschizomers and HF/v2 variants that land on the
    # same span (its `placed` set) so the map doesn't stack three bars on one
    # CGTCTC — which means a post-filter for "Esp3I" loses to the catalog-
    # order winner "BsmBI" and comes back empty. `allowed_enzymes` runs
    # BEFORE that collapse, and is also exactly what the UI overlay passes,
    # so this endpoint now genuinely mirrors it rather than claiming to.
    if resolved:
        allowed: "frozenset[str] | None" = frozenset(resolved)
        if "min_length" in payload:
            warnings.append(
                "'min_length' does not apply when 'enzymes' is given — a "
                "hand-picked list keeps short recognition sites")
    elif respect_active:
        allowed, _unres = _active_enzyme_resolution()
        if _unres:
            warnings.append(
                f"the active enzyme collection names "
                f"{len(_unres)} enzyme(s) the catalog does not know "
                f"({', '.join(_unres[:5])}"
                f"{' …' if len(_unres) > 5 else ''}) — they were not scanned")
        if allowed is not None and not allowed:
            warnings.append(
                "the active enzyme collection resolved to NO known enzymes, "
                "so nothing was scanned (it is not a full-catalog scan)")
    else:
        allowed = None

    # `distinct_cuts=True`: this is a QUERY, so a NEOschizomer must not be
    # swallowed by the render's one-bar-per-span collapse. XmaI (`C^CCGGG`)
    # and SmaI (`CCC^GGG`) recognise the same six bases and leave DIFFERENT
    # ends, so answering `{"enzymes": ["XmaI", "SmaI"]}` with only whichever
    # the catalog lists first reads as "no XmaI site" on a plasmid that has
    # one. Same family as the isoschizomer loss [INV-187] fixed; the map keeps
    # collapsing (default False) because there one bar per span is the point.
    sites = _scan_restriction_sites(
        seq, min_recognition_len=min_len,
        unique_only=unique, circular=is_circular,
        allowed_enzymes=allowed, distinct_cuts=True,
    )

    # Re-expand the collapse for the names the caller actually asked about:
    # the scan emits ONE label per (span, recognition site), so a request
    # naming both BsmBI and Esp3I comes back labelled BsmBI only. Report the
    # hit under every requested name that cuts identically — the names
    # differ, the biology does not. `display` is what the CALLER typed (its
    # canonical spelling): a commercial synonym scans under its catalog
    # target, and reporting `BsaI` rows to someone who asked for `Eco31I`
    # would leave their `s["enzyme"] == "Eco31I"` filter empty — the same
    # silent zero one layer down.
    want_by_sig: "dict[tuple | None, list[str]]" = {}
    display_names: "list[str]" = []
    for raw in (enzymes or []):
        match = _enzyme_resolve_one(raw)
        if match is None:                   # already 400'd above
            continue
        catalog_name, display = match
        names = want_by_sig.setdefault(_enzyme_signature(catalog_name), [])
        if display not in names:
            names.append(display)
        if display not in display_names:
            display_names.append(display)

    out = []
    for s in sites:
        if s.get("type") != "resite":
            continue
        label = s.get("label", "")
        # Skip the unlabeled wrap continuation — sacred invariant #6 emits an
        # origin-spanning site as a labeled tail piece PLUS an unlabeled head
        # piece, and counting code must count only the labeled one. Pre-fix an
        # unfiltered scan emitted the head as a phantom `{"enzyme": ""}` row,
        # so `count` disagreed with itself depending on whether the caller
        # passed an enzyme filter.
        if not label:
            continue
        for nm in (want_by_sig.get(_enzyme_signature(label), [label])
                   if resolved else [label]):
            # The scan emits ONE label per (span, recognition site), which is
            # right for the MAP and wrong for a query: an UNFILTERED listing
            # showed only `BsmBI` and a caller looking for `Esp3I` read the
            # plasmid as not carrying it. Naming an enzyme explicitly already
            # re-expanded the collapse (INV-187); the unnamed listing now
            # carries the other spellings alongside (audit 2026-09-22).
            other = [a for a in _enzyme_aliases(nm) if a != nm]
            row = {
                "enzyme":        nm,
                "start":         s.get("start"),
                "end":           s.get("end"),
                "strand":        s.get("strand", 1),
                "cut_bp":        s.get("top_cut_bp", -1),
                # Bottom-strand cut + recognition sequence ride along so a
                # script can check fragment-size arithmetic without keeping a
                # private table of cut offsets (blue field report #6).
                "bottom_cut_bp": s.get("bottom_cut_bp", -1),
                "site":          (_enzyme_signature(nm) or ("", 0, 0))[0],
                # An origin-spanning site has its recognition END at a LOWER
                # coordinate than its start — that, and only that, is the wrap.
                # Testing `end == len(seq)` instead (as this did until the
                # 2026-09-22 audit) also caught the ordinary site whose last
                # base IS the molecule's last base, which does not wrap at all:
                # a plasmid ending in GAATTC reported `wraps: true`.
                "wraps":         _site_wraps(s.get("rec_start"),
                                             s.get("rec_end")),
                # False for a site at the end of a LINEAR molecule whose cut
                # falls past the end: the site is there, it cleaves nothing.
                "cuts":          not s.get("cut_outside", False),
            }
            if other:
                row["aliases"] = other
            out.append(row)

    # `allowed_enzymes` deliberately overrides `unique_only` inside the
    # scanner ("unique cutters of MY hand-picked list" hides the multi-cutter
    # the user just typed in), so re-apply it here for callers that asked.
    if unique and allowed is not None:
        counts: "dict[str, int]" = {}
        for r in out:
            counts[r["enzyme"]] = counts.get(r["enzyme"], 0) + 1
        out = [r for r in out if counts[r["enzyme"]] == 1]

    uncut = sorted({r["enzyme"] for r in out if not r["cuts"]})
    if uncut:
        warnings = list(warnings or [])
        warnings.append(
            f"{', '.join(uncut)}: a site sits so close to an end of this "
            f"linear molecule that the cut falls outside it — the recognition "
            f"sequence is present (and cuts once the fragment is cloned), but "
            f"it cleaves nothing here (`cuts: false`)")

    # Dam / Dcm methylation context, WARN ONLY (audit 2026-09-22). Plasmid DNA
    # from any ordinary cloning strain is Dam+ Dcm+ methylated, and a digest
    # that silently ignores that fails at the bench with nothing on screen to
    # explain it. Reported per site, as the PRECONDITION only — whether a given
    # enzyme is actually blocked is laboratory fact per enzyme, not something
    # sequence can answer.
    meth_pos = _methylated_base_positions(seq, circular=is_circular)
    if meth_pos:
        methylated: "set[str]" = set()
        for r in out:
            site_len = len(r.get("site") or "")
            rs = r.get("start")
            if not isinstance(rs, int) or site_len <= 0:
                continue
            hits = sorted({meth_pos[(rs + i) % len(seq)]
                           for i in range(site_len)
                           if (rs + i) % len(seq) in meth_pos})
            if hits:
                r["methylation_context"] = hits
                methylated.add(r["enzyme"])
        if methylated:
            warnings = list(warnings or [])
            warnings.append(
                f"{', '.join(sorted(methylated))}: at least one site contains a "
                f"base that Dam (GATC) or Dcm (CCWGG) methylates, so plasmid "
                f"grown in an ordinary dam+/dcm+ strain carries a methyl group "
                f"inside it (`methylation_context` names which). Whether that "
                f"blocks the enzyme is per-enzyme — BclI is blocked, BamHI and "
                f"BglII are not, DpnI requires it — so check your supplier's "
                f"methylation-sensitivity table before trusting the digest")
    resp: dict = {"sites": out, "count": len(out)}
    if resolved:
        # Report the spellings the ROWS are labelled with — for a commercial
        # synonym that is the caller's own name, and the catalog's name for it
        # then shows up under `equivalent_enzymes` (so `Eco31I` → scanned
        # Eco31I, equivalent BsaI/BspTNI: the answer says what it looked for
        # AND what that enzyme is otherwise called).
        resp["enzymes_scanned"] = display_names or resolved
        # Names that cut identically to a requested one. A zero-site answer is
        # only trustworthy if the caller knows which spellings it covered.
        eq = sorted({a for nm in resolved for a in _enzyme_aliases(nm)}
                    - set(display_names or resolved))
        if eq:
            resp["equivalent_enzymes"] = eq
    if warnings:
        resp["warnings"] = warnings
    return _agent_stamp_basis(resp, basis)


def _agent_enzyme_dict(name: str, site: str, fwd_cut: int,
                       rev_cut: int, custom_names: "set[str]") -> dict:
    """One catalog row for `list-enzymes`.

    `fwd_cut` / `rev_cut` are the catalog's own offsets from the START of the
    recognition site to the top- and bottom-strand cut. Everything else is
    derived from them with the SAME rule `_enzyme_cuts_impl` uses (blunt when
    the two coincide, 5' when the top cut comes first, 3' when it doesn't), so
    a script checking fragment arithmetic against this row can't disagree with
    the digest engine that produced the fragments."""
    site_u   = str(site).upper()
    site_len = len(site_u)
    overhang = rev_cut - fwd_cut
    kind = "blunt" if overhang == 0 else ("5'" if overhang > 0 else "3'")
    # Human notation: a within-site cutter carries a caret at the top-strand
    # cut (SalI G^TCGAC); one that reaches outside gets REBASE's offset form
    # (BsaI GGTCTC(1/5), BaeI (10/15)ACNNNNGTAYC for an upstream cutter).
    if 0 < fwd_cut < site_len:
        notation = site_u[:fwd_cut] + "^" + site_u[fwd_cut:]
    elif fwd_cut < 0:
        notation = "({}/{}){}".format(-fwd_cut, -rev_cut, site_u)
    else:
        notation = "{}({}/{})".format(
            site_u, fwd_cut - site_len, rev_cut - site_len)
    return {
        "name":            name,
        "site":            site_u,
        "recognition_len": site_len,
        "fwd_cut":         fwd_cut,
        "rev_cut":         rev_cut,
        "notation":        notation,
        "overhang_len":    abs(overhang),
        "overhang_kind":   kind,
        "type_iis":        _enzyme_is_type_iis(name),
        "custom":          name in custom_names,
        # Catalog names that cut identically. The scan collapses these onto
        # one label, so a caller needs to know which spellings a result
        # already covers.
        "aliases":         [a for a in _enzyme_aliases(name) if a != name],
        # Methylase systems whose target is inside this recognition site for
        # EVERY matching sequence, so a plasmid from an ordinary dam+/dcm+
        # strain is methylated inside every site of this enzyme. The PRE-
        # CONDITION for blocking, never the verdict: BclI is blocked by Dam,
        # BamHI and BglII contain GATC and are not, and DpnI requires it
        # (audit 2026-09-22).
        "methylation_targets": _enzyme_site_methylation_targets(site_u),
    }


def _agent_transcript_feature_dicts(rec) -> "list[dict]":
    """`_agent_carry_feature_dicts`' shape PLUS the location parts.

    A spliced CDS or mRNA is a compound location, and the gaps between its
    parts ARE the introns — the standard GenBank way of saying so. The
    carry-annotations shape drops them (a digest only needs outer bounds),
    and dropping them here would silently turn a spliced transcript into an
    unspliced one, which is the exact failure `predict-transcript` exists to
    prevent.

    An ORIGIN-WRAPPING feature is ALSO a two-part compound location (sacred
    invariant #9), so `parts` is emitted only when `_feat_bounds` did not
    already resolve the location as a wrap — otherwise every feature crossing
    bp 0 would be read as carrying an intron it doesn't have."""
    out: "list[dict]" = []
    total = _seq_len(rec)
    # Topology matters here: on a LINEAR record the two-part shape that looks
    # like an origin wrap is a spliced feature, and resolving it as a wrap
    # suppressed the `parts` emit below — silently turning a spliced
    # transcript into an unspliced one.
    _circular = _record_is_circular(rec)
    for f in getattr(rec, "features", None) or []:
        if getattr(f, "type", "") == "source":
            continue
        bounds = _feat_bounds(f, total, circular=_circular)
        if bounds is None:
            continue
        s, e, strand = bounds
        quals = getattr(f, "qualifiers", {}) or {}
        label = (quals.get("label") or quals.get("product") or [f.type])[0]
        # 0 is a strand, not a falsy default — see `_agent_carry_feature_dicts`.
        # 2 is the ◀▶ "both ways" marker, carried in a qualifier because
        # Biopython holds only ±1 / 0 — dropped here, a bidirectional element
        # arrived as "no strand".
        _both = (quals.get("SpliceCraft_strand") or [None])[0] == "double"
        d = {"start": int(s), "end": int(e),
             "strand": 2 if _both else (0 if strand is None else int(strand)),
             "type": f.type, "label": str(label)[:200]}
        if e >= s:                       # not a wrap — parts may be exons
            parts: "list[list[int]]" = []
            for part in (getattr(getattr(f, "location", None), "parts", None)
                         or []):
                try:
                    parts.append([int(part.start), int(part.end)])
                except (TypeError, ValueError, AttributeError):
                    parts = []
                    break
            if len(parts) > 1:
                d["parts"] = parts
        out.append(d)
    return out


# Caps shared by every endpoint that takes a list of enzyme names. 500
# matches `digest`'s existing limit; the echo cap keeps a validation error
# from becoming a megabyte response when the payload carries a huge string.
_AGENT_MAX_ENZYME_NAMES = 500
_AGENT_NAME_ECHO_MAX = 64
# Longest an enzyme NAME may be. The catalog's longest is 10 characters and
# `create-custom-enzyme` caps at 40; this is the shape gate that stops a
# multi-megabyte string being lowercased and hashed on its way to "unknown".
_AGENT_MAX_ENZYME_NAME_LEN = 64


def _agent_unknown_enzyme_error(unknown, *, field: str = "enzymes",
                                hint: str = ""):
    """The 400 body for unrecognised enzyme name(s), in ONE place.

    `unknown` is `_resolve_enzyme_names`' second return value. Names are
    CLAMPED before they reach the message and only the first few are quoted:
    a caller can send thousands of bad names, each arbitrarily long, and
    echoing them verbatim turns a validation error into a denial of service
    against whoever reads the response. `n_unknown` reports the real total so
    the truncation can't be mistaken for the whole story."""
    shown = unknown[:10]
    bits = []
    for want, near in shown:
        clipped = want[:_AGENT_NAME_ECHO_MAX]
        if len(want) > _AGENT_NAME_ECHO_MAX:
            clipped += "…"
        bits.append(repr(clipped) + (
            " (did you mean " + ", ".join(near) + "?)" if near else ""))
    more = len(unknown) - len(shown)
    body = {
        "error": (f"unknown enzyme(s) in '{field}': " + "; ".join(bits)
                  + (f" (+{more} more)" if more else "") + hint),
        "unknown_enzymes": [w[:_AGENT_NAME_ECHO_MAX] for w, _ in shown],
        "n_unknown": len(unknown),
    }
    return (body, 400)


def _agent_check_enzyme_list(names, *, field: str = "enzymes"):
    """Shape + size check for an enzyme-name list. Returns an error tuple or
    None. Bounds the list BEFORE resolution so the per-name near-miss search
    can't be turned into a CPU sink."""
    if not isinstance(names, list):
        return ({"error": f"'{field}' must be a list (or a single string)"},
                400)
    if len(names) > _AGENT_MAX_ENZYME_NAMES:
        return ({"error": f"too many enzyme names in '{field}' "
                          f"(max {_AGENT_MAX_ENZYME_NAMES})"}, 400)
    if not all(isinstance(e, str) for e in names):
        return ({"error": f"'{field}' must contain only strings"}, 400)
    # No enzyme name is anywhere near this long (the longest in the catalog is
    # 10 characters, and a custom one is capped at 40), so a longer string is
    # a payload error — refuse it on SHAPE rather than lowercasing and hashing
    # a megabyte on the way to "unknown enzyme".
    if any(len(e) > _AGENT_MAX_ENZYME_NAME_LEN for e in names):
        return ({"error": f"an enzyme name in '{field}' exceeds "
                          f"{_AGENT_MAX_ENZYME_NAME_LEN} characters"}, 400)
    return None


def _agent_resolve_scan_target(app, payload, *, want_record: bool = False):
    """Resolve the molecule a regulatory scan runs over.

    Returns ``(seq, circular, record_or_None, label, None)`` or
    ``("", True, None, "", (error_dict, status))``.

    As with `_agent_resolve_read_reference`, the error path carries sentinels
    rather than ``None`` so the success values keep concrete types; the fifth
    element is the one every caller checks.

    Accepts a bare ``sequence``, a saved plasmid by ``id`` / ``name``, or —
    when neither is given — the currently loaded record. `want_record` makes a
    bare sequence an error, because a scan that needs FEATURES cannot get them
    from loose bases and silently scanning with an empty feature list would
    report every gene as absent rather than saying the input was wrong.
    """
    raw = payload.get("sequence")
    if isinstance(raw, str) and raw.strip():
        if want_record:
            return ("", True, None, "",
                    ({"error": "this endpoint needs annotations — pass 'id' "
                               "or 'name' for a saved plasmid, or load one, "
                               "rather than a bare 'sequence'"}, 400))
        seq, err = _sanitize_bases(raw)
        if err:
            return ("", True, None, "",
                    ({"error": f"'sequence' rejected: {err}"}, 400))
        return (seq, _payload_bool(payload, "circular", True), None,
                "sequence", None)
    key = _sanitize_label(payload.get("id") or payload.get("name"),
                          max_len=200)
    if key:
        entry = (_find_library_entry_by_id(key)
                 or _find_library_entry_by_name(key))
        if entry is None:
            return ("", True, None, "",
                    ({"error": f"no library entry named {key!r}"}, 404))
        try:
            rec = _gb_text_to_record(entry.get("gb_text") or "")
        except Exception as exc:
            return ("", True, None, "",
                    ({"error": f"couldn't parse {key!r}: "
                               f"{_scrub_path(str(exc))}"}, 500))
        label = entry.get("name") or key
    else:
        rec = getattr(app, "_current_record", None)
        if rec is None:
            return ("", True, None, "",
                    ({"error": "no plasmid loaded and no 'id' / 'name' / "
                               "'sequence' given"}, 422))
        # Same resolution order as `PlasmidApp._record_display_name`, which
        # is hub-side and so out of reach here: the TYPED display name first,
        # LOCUS only as a fallback. Never `record.name` alone — the LOCUS is
        # a sanitised, underscore-bearing 28-column field, not the name the
        # user gave the plasmid ([INV-98]).
        label = (_sanitize_label(getattr(rec, "_tui_display_name", None),
                                 max_len=200)
                 or _sanitize_label(getattr(rec, "name", None), max_len=200)
                 or _sanitize_label(getattr(rec, "id", None), max_len=200)
                 or "?")
    seq = str(getattr(rec, "seq", "") or "")
    if not seq:
        return ("", True, None, "",
                ({"error": f"{label!r} has no sequence"}, 422))
    if len(seq) > _PAIRWISE_MAX_LEN:
        return ("", True, None, "",
                ({"error": f"{label!r} exceeds {_PAIRWISE_MAX_LEN:,} bp"},
                 413))
    circular = _payload_bool(payload, "circular", _record_is_circular(rec))
    return (seq, circular, rec, label, None)


@_agent_endpoint("scan-promoters")
def _h_scan_promoters(app, payload):
    """Scan for sigma-70 (-35 / spacer / -10) promoters.

    Body: ``{sequence | id | name, circular?, both_strands?=true,
    min_score?=0.75, limit?}``. Coordinates are FORWARD-strand and 0-based for
    hits on either strand; on a circular molecule a promoter spanning the
    origin is found at its real start.

    Each hit: ``{start, end, strand, minus35, minus35_start, spacer, minus10,
    minus10_start, tss, score, strength, components, model}``.

    **`score` ranks, it does not predict.** It is a composite of named
    components — how well each hexamer matches the consensus weighted by which
    positions are conserved, the spacer geometry, and an extended -10 bonus —
    and `components` breaks it out so a caller can show its working. There is
    no trained model behind it and it is not a transcription rate. What it IS
    good for is the question that gets asked: "does this insert carry a
    cryptic promoter, and how does it compare with the others?"

    `min_score` is calibrated rather than arbitrary: at the 0.75 default,
    random DNA yields about one hit per kb per strand, while real promoters
    from the built-in preset catalogue score 0.69-1.00 (median 0.77). Raise it
    to 0.90 for unambiguous promoters only (~1 chance hit per 50 kb); lower it
    to hunt weak ones and expect the noise. Read-only."""
    seq, circular, _rec, label, err = _agent_resolve_scan_target(app, payload)
    if err is not None:
        return err
    both = payload.get("both_strands")
    if both is None:
        both = True
    else:
        both = _coerce_bool(both, name="both_strands")
        if isinstance(both, str):
            return ({"error": both}, 400)
    min_score = payload.get("min_score")
    if min_score is not None:
        min_score = _coerce_float(min_score, name="min_score")
        if isinstance(min_score, str):
            return ({"error": min_score}, 400)
        if not (0.0 <= min_score <= 1.0):
            return ({"error": "'min_score' must be in [0, 1]"}, 400)
    limit = _coerce_int(payload.get("limit", 500), name="limit")
    if isinstance(limit, str):
        return ({"error": limit}, 400)
    if limit < 1:
        return ({"error": "'limit' must be >= 1"}, 400)
    try:
        hits = _scan_promoters(seq, circular=circular, both_strands=both,
                               min_score=min_score)
    except Exception as exc:
        _log.exception("scan-promoters failed")
        return ({"error": f"scan failed: {_scrub_path(str(exc))}"}, 500)
    _log_event("scan.promoters", length=len(seq), n_hits=len(hits),
               via="agent")
    return {"ok": True, "plasmid": label, "length": len(seq),
            "circular": circular, "both_strands": both,
            "min_score": (_PROMOTER_MIN_SCORE if min_score is None
                          else min_score),
            "n_hits": len(hits), "truncated": len(hits) > limit,
            "hits": hits[:limit],
            "ignored": _agent_ignored_keys(payload, {
                "sequence", "id", "name", "circular", "both_strands",
                "min_score", "limit"})}


@_agent_endpoint("scan-terminators")
def _h_scan_terminators(app, payload):
    """Scan for intrinsic (Rho-independent) terminators: a stem-loop followed
    by a U-tract.

    Body: ``{sequence | id | name, circular?, both_strands?=true, min_stem?=5,
    min_u_tract?=4, limit?}``. Coordinates are FORWARD-strand and 0-based for
    hits on either strand.

    Each hit: ``{start, end, strand, hairpin_start, hairpin_end, stem_len,
    loop_len, u_tract, u_tract_start, dg, efficiency}``.

    **ONE RECORD PER HAIRPIN.** Overlapping stem/loop registers of the same
    structure are merged to the best one — a scan that reports every register
    separately turns a single hairpin into twenty-odd "terminators", which is
    worse than not scanning.

    ``dg`` is a real Turner-2004 fold of the hairpin in kcal/mol (``null`` if
    it could not be folded), not a heuristic. ``efficiency`` is a coarse named
    tier — ``strong`` / ``moderate`` / ``weak`` — calibrated so that `strong`
    covers every real intrinsic terminator in the built-in preset catalogue
    (rrnB T1, T7 Tphi, lambda t0, T7Te, BBa_B1008: dg -12.1 to -31.3) while
    random DNA reaches it about once per 25 kb. Never a percentage: how well a
    terminator works in vivo depends on the polymerase and the strain.

    Rho-DEPENDENT termination is not modelled and is not attempted — it has no
    hairpin signature to scan for. Read-only."""
    seq, circular, _rec, label, err = _agent_resolve_scan_target(app, payload)
    if err is not None:
        return err
    both = payload.get("both_strands")
    if both is None:
        both = True
    else:
        both = _coerce_bool(both, name="both_strands")
        if isinstance(both, str):
            return ({"error": both}, 400)
    min_stem = _coerce_int(payload.get("min_stem", _TERM_MIN_STEM),
                           name="min_stem")
    if isinstance(min_stem, str):
        return ({"error": min_stem}, 400)
    # The ceilings are the scanner's own search bounds, not round numbers. A
    # `min_stem` above `_TERM_MAX_STEM` (or a `min_u_tract` past the window the
    # tract is measured in) can only ever return zero hits — and "0 terminators"
    # reads as "this construct has no terminator", not as "that filter excluded
    # every candidate there is". Same vacuous-pass refusal as an out-of-range
    # `min_length` on `list-restriction-sites`.
    if not (2 <= min_stem <= _TERM_MAX_STEM):
        return ({"error": f"'min_stem' must be 2-{_TERM_MAX_STEM} — the "
                          f"scanner searches stems up to {_TERM_MAX_STEM} bp, "
                          f"so a higher floor would report zero terminators "
                          f"for every sequence"}, 400)
    min_u = _coerce_int(payload.get("min_u_tract", _TERM_MIN_U_TRACT),
                        name="min_u_tract")
    if isinstance(min_u, str):
        return ({"error": min_u}, 400)
    if not (1 <= min_u <= _TERM_U_TRACT_WINDOW):
        return ({"error": f"'min_u_tract' must be 1-{_TERM_U_TRACT_WINDOW} — "
                          f"the U-tract is measured over a "
                          f"{_TERM_U_TRACT_WINDOW}-base window, so a higher "
                          f"floor would report zero terminators for every "
                          f"sequence"}, 400)
    limit = _coerce_int(payload.get("limit", 500), name="limit")
    if isinstance(limit, str):
        return ({"error": limit}, 400)
    if limit < 1:
        return ({"error": "'limit' must be >= 1"}, 400)
    try:
        hits = _scan_terminators(seq, circular=circular, both_strands=both,
                                 min_stem=min_stem, min_u_tract=min_u)
    except Exception as exc:
        _log.exception("scan-terminators failed")
        return ({"error": f"scan failed: {_scrub_path(str(exc))}"}, 500)
    _log_event("scan.terminators", length=len(seq), n_hits=len(hits),
               via="agent")
    return {"ok": True, "plasmid": label, "length": len(seq),
            "circular": circular, "both_strands": both,
            "min_stem": min_stem, "min_u_tract": min_u,
            "n_hits": len(hits), "truncated": len(hits) > limit,
            "hits": hits[:limit],
            "ignored": _agent_ignored_keys(payload, {
                "sequence", "id", "name", "circular", "both_strands",
                "min_stem", "min_u_tract", "limit"})}


# The repeat scan indexes every `min_len`-mer and then walks the reverse
# complement, so cost grows with length while the INTERESTING answer does not:
# past this the honest move is to scan the insert rather than the chromosome.
# Chosen to match `_synthesis_lint`'s own 200 kb ceiling so the two agree about
# what counts as a construct.
_SCAN_REPEATS_MAX_BP = 200_000
# Below ~20 bp every sequence repeats by chance (4^20 is ~1e12, but a 10-mer
# recurs every ~1 Mb and an 8-mer every ~65 kb), so a lower floor reports
# noise as a hazard — the same "is finding this informative" discipline
# `splicecraft_regulettuce` applies to its cis-element rates.
_SCAN_REPEATS_MIN_LEN = 20
# `_cassette_internal_repeats` tests each hit against EVERY excluded span
# (`any(...)`), so the list is a per-hit multiplier. A construct has a handful
# of intentionally-duplicated elements — a flanking MAR pair is the motivating
# case — so a list past this is not describing one. Bounded for the same
# reason `_CODON_MAX_EXTERNAL_SITES` is.
_SCAN_REPEATS_MAX_EXCLUDE = 256


@_agent_endpoint("scan-repeats")
def _h_scan_repeats(app, payload):
    """Find long internal DIRECT and INVERTED repeats in one molecule.

    Body: ``{sequence | id | name, min_length?=100, exclude?, limit?}``.
    ``exclude`` is a list of ``[start, end]`` spans whose repeats against each
    OTHER are intentional (a deliberately duplicated flanking pair being the
    motivating case); a hit is dropped only when BOTH copies sit inside
    excluded spans, so an excluded element that accidentally repeats against
    the promoter is still reported.

    Each hit: ``{kind: "direct"|"inverted", length, positions, seq_head}``.
    ``length`` is the MAXIMAL run, not the seed length, and one repeat is one
    finding — reporting each of the ``run - min_length + 1`` overlapping
    windows separately once ranked a 100 bp direct repeat above a 1200 bp
    hairpin and called it "1101 internal repeats".

    **Why this is its own endpoint.** `lint-synthesis` already screens
    repeats, but only TANDEM ones with a unit of at most
    ``repeat_unit_max`` (4) bases repeated ``repeat_min_copies`` (5) times —
    i.e. microsatellites up to ~20 bp, which are a synthesis-vendor problem.
    The hazard this scan covers is the opposite scale: two copies of the same
    250 bp terminator, or a promoter duplicated head-to-head, anywhere in the
    construct. A direct repeat recombines out the DNA between its copies; an
    inverted repeat folds into the hairpin that seeds silencing. In a
    clonally-propagated host neither can be segregated away, so it is a
    permanent liability rather than an F2 inconvenience — and until this
    endpoint existed the detector for it (`_cassette_internal_repeats`) was
    reachable from no door in the application.

    Coordinates are 0-based forward-strand. ``positions`` lists up to 8
    starts; an inverted hit's second copy is reported at its forward-strand
    start, so both entries index the same strand (sacred invariant #2).
    Results are capped at ``limit`` findings, and the engine itself stops at
    500 (``_CASSETTE_MAX_REPEAT_HITS``) — low-complexity input (an AT-rich
    terminator pair) has a genuinely enormous number of distinct alignments
    and every one of them is the same actionable fact; ``engine_capped`` says
    when that ceiling was reached. Read-only; nothing is modified."""
    seq, _circ, _rec, label, err = _agent_resolve_scan_target(app, payload)
    if err is not None:
        return err
    if len(seq) > _SCAN_REPEATS_MAX_BP:
        return ({"error": f"sequence is {len(seq)} bp; the repeat scan is "
                          f"capped at {_SCAN_REPEATS_MAX_BP} bp because it "
                          f"indexes every k-mer and then walks the reverse "
                          f"complement. Scan the insert or the T-DNA rather "
                          f"than a whole chromosome."}, 400)
    min_len = _coerce_int(payload.get("min_length", _CASSETTE_REPEAT_MIN),
                          name="min_length")
    if isinstance(min_len, str):
        return ({"error": min_len}, 400)
    # A floor below the noise level would report chance matches as a hazard,
    # and "47 internal repeats" on a clean construct is worse than no scan.
    # Refused rather than clamped: silently substituting a different number
    # answers a question the caller did not ask.
    if min_len < _SCAN_REPEATS_MIN_LEN:
        return ({"error": f"'min_length' must be >= {_SCAN_REPEATS_MIN_LEN} — "
                          f"shorter k-mers recur by chance in any sequence "
                          f"(an 8-mer about every 65 kb), so the hits would "
                          f"be noise rather than a recombination hazard"}, 400)
    raw_excl = payload.get("exclude")
    exclude: "list[tuple[int, int]]" = []
    if raw_excl is not None:
        if not isinstance(raw_excl, (list, tuple)):
            return ({"error": "'exclude' must be a list of [start, end] "
                              "spans"}, 400)
        if len(raw_excl) > _SCAN_REPEATS_MAX_EXCLUDE:
            return ({"error": f"'exclude' has {len(raw_excl)} spans (max "
                              f"{_SCAN_REPEATS_MAX_EXCLUDE}) — every hit is "
                              f"tested against all of them, and a construct "
                              f"does not have that many intentionally "
                              f"duplicated elements"}, 400)
        for span in raw_excl:
            if not isinstance(span, (list, tuple)) or len(span) != 2:
                return ({"error": "each 'exclude' entry must be a "
                                  "[start, end] pair"}, 400)
            # `int(True)` is 1, so a flag would silently become a coordinate.
            # Same refusal the splice keywords make.
            if any(isinstance(v, bool) for v in span):
                return ({"error": "'exclude' coordinates are numbers, not "
                                  "flags"}, 400)
            a = _coerce_int(span[0], name="exclude start")
            if isinstance(a, str):
                return ({"error": a}, 400)
            b = _coerce_int(span[1], name="exclude end")
            if isinstance(b, str):
                return ({"error": b}, 400)
            if not (0 <= a < b <= len(seq)):
                return ({"error": f"'exclude' span [{a}, {b}] is not a "
                                  f"half-open range inside 0-{len(seq)}"}, 400)
            exclude.append((a, b))
    limit = _coerce_int(payload.get("limit", 100), name="limit")
    if isinstance(limit, str):
        return ({"error": limit}, 400)
    if limit < 1:
        return ({"error": "'limit' must be >= 1"}, 400)
    try:
        hits = _cassette_internal_repeats(seq, min_len,
                                          exclude=exclude or None)
    except Exception as exc:
        _log.exception("scan-repeats failed")
        return ({"error": f"scan failed: {_scrub_path(str(exc))}"}, 500)
    n_direct = sum(1 for h in hits if h.get("kind") == "direct")
    _log_event("scan.repeats", length=len(seq), min_length=min_len,
               n_hits=len(hits), via="agent")
    return {"ok": True, "plasmid": label, "length": len(seq),
            "min_length": min_len, "n_hits": len(hits),
            "n_direct": n_direct, "n_inverted": len(hits) - n_direct,
            # The engine's own cap is a separate ceiling from `limit`, and a
            # caller who cannot tell them apart would read a capped scan as a
            # complete one.
            "engine_capped": len(hits) >= _CASSETTE_MAX_REPEAT_HITS,
            "truncated": len(hits) > limit,
            "hits": hits[:limit],
            "ignored": _agent_ignored_keys(payload, {
                "sequence", "id", "name", "circular", "min_length",
                "exclude", "limit"})}


@_agent_endpoint("list-cis-elements")
def _h_list_cis_elements(app, payload):
    """The curated plant cis-regulatory element catalogue.

    Body: ``{}``. Returns every element with the measurement that decides
    whether finding it means anything: ``{name, consensus, length,
    responds_to, aliases, promoter_rate, null_rate, enrichment,
    informativeness, palindromic}``.

    ``promoter_rate`` is the fraction of 3,089 verified plant promoters (400 bp
    upstream of a TSS confirmed by an annotated 5'UTR) carrying the element on
    either strand; ``null_rate`` is the same over 12,000 composition-matched
    windows from the same genome; ``enrichment`` is their ratio.

    **Read `informativeness` before reporting a hit.** ``ubiquitous`` means the
    element is in 80%+ of random DNA — `GT1-motif` is in 94.8% of random 400 bp
    windows, so a promoter carrying one is not evidence of anything.
    ``depleted`` means real promoters avoid it. Only ``enriched`` and ``weak``
    are worth presenting as findings. Read-only."""
    rows = _cis_element_catalogue()
    by_class = {}
    for r in rows:
        by_class[r["informativeness"]] = by_class.get(
            r["informativeness"], 0) + 1
    return {"ok": True, "n_elements": len(rows),
            "by_informativeness": by_class, "elements": rows,
            "ignored": _agent_ignored_keys(payload, set())}


@_agent_endpoint("scan-cis-elements")
def _h_scan_cis_elements(app, payload):
    """Find curated plant cis-regulatory elements, with the chance count.

    Body: ``{sequence | id | name, circular?, both_strands?=true, names?,
    min_enrichment?, include_uninformative?=true, limit?}``. Coordinates are
    FORWARD-strand and 0-based for hits on either strand; on a circular
    molecule an element spanning the origin is found at its real start.

    Each hit: ``{name, consensus, start, end, strand, match, length,
    enrichment, informativeness, responds_to, model}``. ``strand`` is 1, -1, or
    **0** when the same bases read as the element either way (every palindromic
    consensus) — one duplex, one record.

    **Always report `summary` beside `hits`.** A 6 bp motif occurs by chance
    about every 2 kb per strand, so a 10 kb plasmid carries a handful of nearly
    every element in the catalogue and a bare hit list reads as a finding when
    it is arithmetic. ``summary`` gives ``observed`` against ``expected`` on
    THIS sequence's own base composition, plus a coarse ``verdict``. A hit is a
    statement about the sequence, never a prediction that the factor binds:
    occupancy depends on chromatin and tissue, which a string does not carry.
    Read-only."""
    seq, circular, _rec, label, err = _agent_resolve_scan_target(app, payload)
    if err is not None:
        return err
    both = payload.get("both_strands")
    if both is None:
        both = True
    else:
        both = _coerce_bool(both, name="both_strands")
        if isinstance(both, str):
            return ({"error": both}, 400)
    inc = payload.get("include_uninformative")
    if inc is None:
        inc = True
    else:
        inc = _coerce_bool(inc, name="include_uninformative")
        if isinstance(inc, str):
            return ({"error": inc}, 400)
    names = payload.get("names")
    if names is not None:
        if isinstance(names, str):
            names = [names]
        if not isinstance(names, list) or not names:
            return ({"error": "'names' must be a non-empty list of "
                              "element names"}, 400)
        if len(names) > 200:
            return ({"error": "'names' accepts at most 200 entries"}, 400)
        unknown = [n for n in names if _find_cis_element(str(n)) is None]
        if unknown:
            return ({"error": f"unknown cis-element(s): "
                              f"{', '.join(map(str, unknown[:5]))}. Call "
                              f"list-cis-elements for the catalogue."}, 400)
        names = [str(n) for n in names]
    min_enr = payload.get("min_enrichment")
    if min_enr is not None:
        min_enr = _coerce_float(min_enr, name="min_enrichment")
        if isinstance(min_enr, str):
            return ({"error": min_enr}, 400)
        if min_enr < 0:
            return ({"error": "'min_enrichment' must be >= 0"}, 400)
    limit = _coerce_int(payload.get("limit", 2000), name="limit")
    if isinstance(limit, str):
        return ({"error": limit}, 400)
    if limit < 1:
        return ({"error": "'limit' must be >= 1"}, 400)
    try:
        # ONE uncapped scan feeds both the summary's arithmetic and the
        # (capped) hit list below. Scanning twice doubled the cost of this
        # endpoint for no new information.
        hits = _scan_cis_elements(seq, circular=circular, both_strands=both,
                                  names=names, min_enrichment=min_enr,
                                  include_uninformative=inc,
                                  max_hits_per_element=10 ** 9)
        summary = _cis_element_summary(seq, circular=circular,
                                       both_strands=both, names=names,
                                       include_uninformative=inc, hits=hits)
    except ValueError as exc:
        return ({"error": str(exc)}, 400)
    except Exception as exc:
        _log.exception("scan-cis-elements failed")
        return ({"error": f"scan failed: {_scrub_path(str(exc))}"}, 500)
    _log_event("scan.cis_elements", length=len(seq), n_hits=len(hits),
               via="agent")
    return {"ok": True, "plasmid": label, "length": len(seq),
            "circular": circular, "both_strands": both,
            "include_uninformative": inc,
            "n_hits": len(hits), "truncated": len(hits) > limit,
            "hits": hits[:limit], "summary": summary,
            "ignored": _agent_ignored_keys(payload, {
                "sequence", "id", "name", "circular", "both_strands", "names",
                "min_enrichment", "include_uninformative", "limit"})}


@_agent_endpoint("scan-tata-boxes")
def _h_scan_tata_boxes(app, payload):
    """TATA-box candidates positioned against a start site.

    Body: ``{sequence | id | name, anchors, circular?, window?=[-60,-10],
    limit?}``. ``anchors`` is **required**: a list of start sites to measure
    from — an integer position (forward strand) or ``{position, strand, label}``
    — typically a transcription start if known, otherwise a CDS start.

    **The scan refuses to run unanchored, and that is deliberate.** ``TATAWA``
    occurs once per 429 bp of real plant genomic DNA, so chance alone puts ~47
    of them on a 10 kb plasmid read on both strands. Position is the entire
    signal: against 3,089 verified plant TSSs the hits peak sharply in -40..-31
    (3.17x enriched over composition-matched windows), and outside an anchor
    there is nothing to measure that offset from.

    Each hit: ``{start, end, strand, match, anchor, anchor_label, offset,
    in_peak, tier, model}``. ``offset`` is in the ANCHOR's frame (negative =
    upstream), so a reverse-strand anchor's upstream hits lie at HIGHER forward
    coordinates and still report a negative offset. ``tier`` is ``peak`` inside
    -40..-31 and ``window`` otherwise. There is no score: the measurement
    supports a positional claim, not a promoter strength. Read-only."""
    seq, circular, _rec, label, err = _agent_resolve_scan_target(app, payload)
    if err is not None:
        return err
    raw = payload.get("anchors")
    if raw is None:
        return ({"error": "'anchors' is required: a list of start-site "
                          "positions (int) or {position, strand, label} "
                          "objects. An unanchored TATAWA scan returns chance "
                          "hits -- one per 429 bp of real plant DNA."}, 400)
    if isinstance(raw, (int, float)) or isinstance(raw, dict):
        raw = [raw]
    if not isinstance(raw, list) or not raw:
        return ({"error": "'anchors' must be a non-empty list"}, 400)
    if len(raw) > 500:
        return ({"error": "'anchors' accepts at most 500 entries"}, 400)
    anchors = []
    for a in raw:
        if isinstance(a, dict):
            pos = _coerce_int(a.get("position"), name="anchor position")
            if isinstance(pos, str):
                return ({"error": pos}, 400)
            strand = _coerce_int(a.get("strand", 1), name="anchor strand")
            if isinstance(strand, str):
                return ({"error": strand}, 400)
            if strand not in (1, -1):
                return ({"error": "anchor 'strand' must be 1 or -1"}, 400)
            anchors.append({"position": pos, "strand": strand,
                            "label": _sanitize_label(a.get("label") or "")})
        else:
            pos = _coerce_int(a, name="anchor position")
            if isinstance(pos, str):
                return ({"error": pos}, 400)
            anchors.append({"position": pos, "strand": 1, "label": ""})
    window = payload.get("window")
    if window is not None:
        if not isinstance(window, (list, tuple)) or len(window) != 2:
            return ({"error": "'window' must be [low, high], both offsets "
                              "relative to the anchor"}, 400)
        lo = _coerce_int(window[0], name="window low")
        if isinstance(lo, str):
            return ({"error": lo}, 400)
        hi = _coerce_int(window[1], name="window high")
        if isinstance(hi, str):
            return ({"error": hi}, 400)
        if lo > hi:
            return ({"error": "'window' must be [low, high] with low <= "
                              "high"}, 400)
        window = (lo, hi)
    limit = _coerce_int(payload.get("limit", 500), name="limit")
    if isinstance(limit, str):
        return ({"error": limit}, 400)
    if limit < 1:
        return ({"error": "'limit' must be >= 1"}, 400)
    try:
        hits = _scan_tata_boxes(seq, anchors=anchors, circular=circular,
                                window=window)
    except ValueError as exc:
        return ({"error": str(exc)}, 400)
    except Exception as exc:
        _log.exception("scan-tata-boxes failed")
        return ({"error": f"scan failed: {_scrub_path(str(exc))}"}, 500)
    _log_event("scan.tata", length=len(seq), n_anchors=len(anchors),
               n_hits=len(hits), via="agent")
    return {"ok": True, "plasmid": label, "length": len(seq),
            "circular": circular, "n_anchors": len(anchors),
            "window": list(window or _TATA_WINDOW),
            "n_hits": len(hits), "truncated": len(hits) > limit,
            "hits": hits[:limit],
            "ignored": _agent_ignored_keys(payload, {
                "sequence", "id", "name", "anchors", "circular", "window",
                "limit"})}


@_agent_endpoint("scan-3prime-risk")
def _h_scan_3prime_risk(app, payload):
    """Regions that read like a plant 3'-end — where a message would be cut.

    Body: ``{sequence | id | name, circular?, window?=160, step?=20,
    min_score?=0.64, both_strands?=true, limit?}``.

    The question: *is there a stretch of this construct a plant would treat as
    the end of the message?* A cryptic 3' end inside a transgene truncates the
    transcript — the protein disappears and the DNA sequences perfectly.

    Each hit: ``{start, end, length, score, at_fraction, best_t_fraction,
    strand, tier, model}``, FORWARD-strand and wrap-aware. ``tier`` is
    ``strong`` / ``moderate``.

    **There is no cleavage-site field, and that is a finding rather than an
    omission.** A position-specific model trained on 600 real plant poly(A)
    sites — the method that works for splice donors — located them BELOW
    chance: its argmax fell within 20 nt of the true site in 27.2% of held-out
    3' regions against 29.1% expected at random. Do not report a predicted
    poly(A) position from this endpoint; report the region.

    Calibration: AUC 0.895 against coding sequence, 0.575 against plant
    genomic DNA. The honest claim is "this does not look like coding
    sequence", **not** "this does not look like plant DNA" — plant intergenic
    DNA is AT-rich too, so a hit inside a backbone means much less than one
    inside a CDS being designed. Boundaries are quantised to ``step``; pass
    ``step=1`` for base resolution. Read-only."""
    seq, circular, _rec, label, err = _agent_resolve_scan_target(app, payload)
    if err is not None:
        return err
    both = payload.get("both_strands")
    if both is None:
        both = True
    else:
        both = _coerce_bool(both, name="both_strands")
        if isinstance(both, str):
            return ({"error": both}, 400)
    window = _coerce_int(payload.get("window", _3P_WINDOW), name="window")
    if isinstance(window, str):
        return ({"error": window}, 400)
    if not (20 <= window <= 100000):
        return ({"error": "'window' must be in [20, 100000]"}, 400)
    step = _coerce_int(payload.get("step", _3P_STEP), name="step")
    if isinstance(step, str):
        return ({"error": step}, 400)
    if not (1 <= step <= window):
        return ({"error": "'step' must be in [1, window]"}, 400)
    min_score = payload.get("min_score")
    if min_score is not None:
        min_score = _coerce_float(min_score, name="min_score")
        if isinstance(min_score, str):
            return ({"error": min_score}, 400)
        if not (0.0 <= min_score <= 1.0):
            return ({"error": "'min_score' must be in [0, 1]"}, 400)
    limit = _coerce_int(payload.get("limit", 500), name="limit")
    if isinstance(limit, str):
        return ({"error": limit}, 400)
    if limit < 1:
        return ({"error": "'limit' must be >= 1"}, 400)
    # Cost is (length / step) * window character-operations, not window COUNT
    # — a cap on the count alone would wave through a step-1 scan of a
    # megabase (160M ops, ~30 s on a worker thread). Measured: 200 kb at the
    # default step of 20 is 1.6M ops in ~345 ms, so a 50M budget is a couple
    # of seconds at worst.
    work = (len(seq) // max(1, step)) * window
    if work > 50_000_000:
        return ({"error": f"scan too large: (length / step) * window is "
                          f"{work:,} and the cap is 50,000,000. Raise "
                          f"'step', shrink 'window', or scan a region."}, 400)
    try:
        hits = _scan_3prime_risk(seq, circular=circular, window=window,
                                 step=step, min_score=min_score,
                                 both_strands=both)
    except Exception as exc:
        _log.exception("scan-3prime-risk failed")
        return ({"error": f"scan failed: {_scrub_path(str(exc))}"}, 500)
    _log_event("scan.three_prime", length=len(seq), n_hits=len(hits),
               via="agent")
    return {"ok": True, "plasmid": label, "length": len(seq),
            "circular": circular, "both_strands": both,
            "window": window, "step": step,
            "min_score": (_3P_MIN_SCORE if min_score is None else min_score),
            "predicts_cleavage_site": False,
            "n_hits": len(hits), "truncated": len(hits) > limit,
            "hits": hits[:limit],
            "ignored": _agent_ignored_keys(payload, {
                "sequence", "id", "name", "circular", "both_strands",
                "window", "step", "min_score", "limit"})}


@_agent_endpoint("regulettuce-calibration")
def _h_regulettuce_calibration(app, payload):
    """Every measurement behind the plant cis-regulatory scanners.

    Body: ``{}``. Returns the reference sets and their sizes, the catalogue
    breakdown, the TATA and 3'-end thresholds with their sensitivity and
    false-positive rates, and **``not_modelled``** — the three models that
    were built, measured and refused, each with the number that killed it.

    Call this before quoting any score from `scan-cis-elements`,
    `scan-tata-boxes` or `scan-3prime-risk`. An annotator's refusals are as
    informative as its findings, and reporting a plant promoter strength or a
    poly(A) position from this subsystem would be reporting something it
    measured itself unable to do. Read-only."""
    return {"ok": True, **_regulettuce_calibration(),
            "ignored": _agent_ignored_keys(payload, set())}


@_agent_endpoint("map-transcription")
def _h_map_transcription(app, payload):
    """Walk the circle from every promoter to every CDS — "what ELSE
    transcribes this gene?"

    Body: ``{id? | name?, circular?, include_predicted?=true,
    min_promoter_score?, max_distance?}``. Omit `id`/`name` to use the loaded
    plasmid. Needs an annotated record (CDS features), so a bare sequence is
    refused rather than silently answered with no genes.

    **Why this is not `predict-transcript`.** That endpoint reconstructs the
    mature message of ONE unit, and to do it the caller must already name the
    promoter driving the CDS. It therefore cannot answer the question that
    costs bench time: a plasmid is a circle, every promoter on it transcribes
    until something stops it, and on a construct with no designed insulators
    that can be the whole way round. Checking terminators DOWNSTREAM of a
    cassette — the natural thing to do — cannot see a read-through, because
    the read-through arrives from behind.

    Returns ``{ok, length, circular, n_promoters, n_terminators, n_cds,
    promoters, terminators, genes, warnings}``. Per gene: ``reachable_from``
    (each ``{promoter, distance_bp, direction, terminators_between,
    readthrough}``), ``primary``, ``silent``, plus ``host_driven_by`` /
    ``silent_in_host`` / ``host_primary``.

    ``readthrough`` is ``clear`` / ``attenuated`` / ``blocked`` — a coarse
    named call over the terminators in the way, never a percentage.

    **`silent` and `silent_in_host` are different claims and the gap between
    them is the point.** `silent` means nothing at all is aimed at the gene.
    `silent_in_host` means nothing the HOST polymerase can read reaches it —
    so a T7-only cassette is `silent_in_host` in a strain with no T7 RNAP,
    UNLESS something else on the circle reads through into it, which is
    exactly the case that looks like a mystery at the bench. Each promoter
    carries ``host_recognised`` with the ``host_basis`` that decided it.

    With `include_predicted` (default true), scanned sigma-70 promoters and
    intrinsic terminators are folded in beside the annotated ones, each tagged
    ``source``. Read-only, heavy."""
    seq, circular, rec, label, err = _agent_resolve_scan_target(
        app, payload, want_record=True)
    if err is not None:
        return err
    inc = payload.get("include_predicted")
    if inc is None:
        inc = True
    else:
        inc = _coerce_bool(inc, name="include_predicted")
        if isinstance(inc, str):
            return ({"error": inc}, 400)
    min_score = payload.get("min_promoter_score")
    if min_score is not None:
        min_score = _coerce_float(min_score, name="min_promoter_score")
        if isinstance(min_score, str):
            return ({"error": min_score}, 400)
        if not (0.0 <= min_score <= 1.0):
            return ({"error": "'min_promoter_score' must be in [0, 1]"}, 400)
    max_distance = payload.get("max_distance")
    if max_distance is not None:
        max_distance = _coerce_int(max_distance, name="max_distance")
        if isinstance(max_distance, str):
            return ({"error": max_distance}, 400)
        if max_distance < 1:
            return ({"error": "'max_distance' must be >= 1"}, 400)
    feats = _agent_transcript_feature_dicts(rec)
    try:
        out = _map_transcription(seq, feats, circular=circular,
                                 include_predicted=inc,
                                 min_promoter_score=min_score,
                                 max_distance=max_distance)
    except Exception as exc:
        _log.exception("map-transcription failed")
        return ({"error": f"map failed: {_scrub_path(str(exc))}"}, 500)
    out["plasmid"] = label
    out["ignored"] = _agent_ignored_keys(payload, {
        "id", "name", "circular", "include_predicted", "min_promoter_score",
        "max_distance", "host"})
    return out


@_agent_endpoint("initiation-model")
def _h_initiation_model(app, payload):
    """The calibration behind every Kozak / initiation score this API reports.

    Body: ``{}``. Returns the window, the provenance of the reference set, the
    held-out AUCs for BOTH the trained matrix and the -3/+4 consensus rule it
    is reported beside, the per-species and leave-one-species-out tables, the
    tier cuts with the upstream-ATG rate each admits, and **``refused``** —
    what the model deliberately does not do, each entry with the number that
    settled it.

    Read this before quoting a `kozak` block from `predict-transcript`. Two
    entries in particular change how a result should be read: the model
    produces **no initiation rate and no yield number** (it ranks contexts and
    reports a percentile against real plant starts), and the scored window
    **stops at +4** because extending it discriminates better by reading
    coding-vs-UTR base composition rather than initiation context. Read-only."""
    return {"ok": True, "model": _kozak_model_summary(),
            "ignored": _agent_ignored_keys(payload, set())}


@_agent_endpoint("score-initiation-context")
def _h_score_initiation_context(app, payload):
    """Score the translation-initiation context of an ATG in a message.

    Body: ``{sequence, position?, limit?=500}``. `sequence` is the mRNA (or a
    leader you are designing) — NOT a plasmid; a transcription unit on a
    loaded record goes through `predict-transcript`, which splices first.
    `position` is the 0-based offset of the ATG to headline; omit it to
    headline the first ATG in `sequence`.

    Returns ``{ok, position, codon, context, atgs, n_atgs}``. `context` is the
    full scored block for `position`: the -6..+4 window as the literature
    prints it, the consensus rule's `score` / `strength`, and a `pwm` block
    carrying the trained matrix's `score`, `percentile` ("stronger than N% of
    real plant start codons"), `tier` and the measured `uatg_rate` for that
    tier. `atgs` lists EVERY ATG in `sequence` with `rank` 1 for the strongest
    context — which is the question the consensus rule cannot answer, since
    13% of upstream ATGs share its top bucket and it cannot order them.

    `pwm.score` is `null`, with `pwm.note` saying which, when the ATG sits
    closer than its window to the 5' end, when `position` holds no ATG, or
    when the window carries a non-ACGT base. It is never a 0.0 standing in for
    'no answer' — 0.0 is a real score meaning 'as likely a start as an
    upstream ATG'. `rank` is `null` for the same ATGs, because a partial
    window sums fewer log-odds terms and ordering it against a full one would
    compare numbers that do not mean the same thing. Call `initiation-model`
    for what the score is calibrated against. Read-only."""
    seq, err = _sanitize_bases(payload.get("sequence"))
    if err is not None:
        return ({"error": err.replace("'bases'", "'sequence'")}, 400)
    if len(seq) < 4:
        return ({"error": "'sequence' must be at least 4 nt"}, 400)
    limit = _coerce_int(payload.get("limit", 500), name="limit")
    if isinstance(limit, str):
        return ({"error": limit}, 400)
    limit = max(1, min(int(limit), 5000))

    starts = []
    i = seq.find("ATG")
    while i != -1:
        starts.append(i)
        i = seq.find("ATG", i + 1)

    pos = payload.get("position")
    if pos is None:
        if not starts:
            return ({"error": "no ATG in 'sequence' — pass 'position' to "
                              "score a specific offset anyway"}, 400)
        pos = starts[0]
    else:
        pos = _coerce_int(pos, name="position")
        if isinstance(pos, str):
            return ({"error": pos}, 400)
        pos = int(pos)
        if not 0 <= pos <= len(seq) - 3:
            return ({"error": f"'position' must be between 0 and "
                              f"{len(seq) - 3} for a {len(seq)} nt sequence"},
                    400)

    rows = []
    for a in starts[:limit]:
        k = _kozak_context(seq, a)
        rows.append({"position": a, "context": k["context"],
                     "strength": k["strength"], "score": k["score"],
                     "pwm_score": k["pwm"]["score"],
                     "percentile": k["pwm"]["percentile"],
                     "tier": k["pwm"]["tier"], "rank": None,
                     "note": k["pwm"]["note"]})
    for rank, row in enumerate(
            sorted((r for r in rows if r["pwm_score"] is not None),
                   key=lambda r: (-r["pwm_score"], r["position"])), start=1):
        row["rank"] = rank
    out = {"ok": True, "position": pos, "codon": seq[pos:pos + 3],
           "context": _kozak_context(seq, pos), "atgs": rows,
           "n_atgs": len(starts),
           "ignored": _agent_ignored_keys(
               payload, {"sequence", "position", "limit"})}
    if len(starts) > limit:
        out["truncated"] = (f"{len(starts)} ATGs found; the first {limit} by "
                            "position are listed, so `rank` orders only those")
    return out


# Two boundaries per intron, so this is thousands of introns' worth: ample for
# any real record, and a bound on how much integer coercion one request buys.
_SPLICE_MAX_ANNOTATED_EDGES = 20_000


@_agent_endpoint("splice-model")
def _h_splice_model(app, payload):
    """The calibration behind every cryptic-splice number this API reports.

    Body: ``{}``. Returns the window geometry, the provenance of the training
    set, the per-kind held-out AUC, and — the part that changes how a result
    should be read — the `basis`: each cutoff with the SENSITIVITY it buys.

    **The cutoffs are anchored at a ~1% decoy false-positive rate, not at a
    sensitivity target.** They admit about 46% of real donors and 33% of real
    acceptors, so `n_sites: 0` from `optimize-protein` or `predict-transcript`
    means "nothing clears a 1%-FPR bar" and NOT "nothing a spliceosome would
    use". A real intron's own 3' site scoring 3.2 against the 4.439 acceptor
    bar is a 0.33-sensitivity test behaving as measured, not a defect. Read
    this before quoting a clean scan, and use `splice_margin`
    (`optimize-protein`) or an explicit threshold (`scan-splice-sites`) when a
    miss costs more than a needless synonymous swap.

    `pair_floor` and `pair_combined_threshold` report the relaxed bar the
    PAIRING stage uses: a pair carries two independent pieces of evidence, so
    its ends are found below the single-site cutoff and gated on their
    combined score instead. Read-only."""
    summary = _splice_model_summary()
    basis = _splice_scan_basis()
    _d, _a = _splice_threshold("donor"), _splice_threshold("acceptor")
    return {"ok": True,
            "model": summary,
            "basis": basis,
            "pair_floor": _SPLICE_PAIR_FLOOR,
            "pair_combined_threshold": (None if _d is None or _a is None
                                        else round(_d + _a, 3)),
            "ignored": _agent_ignored_keys(payload, set())}


@_agent_endpoint("scan-splice-sites")
def _h_scan_splice_sites(app, payload):
    """Score every cryptic splice site in a sequence with the trained plant
    model, and pair them into excisable introns.

    Body: ``{sequence, kind?="both", donor_threshold?, acceptor_threshold?,
    margin?, both_strands?=false, annotated_edges?, limit?=200}``. `sequence`
    is DNA as transcribed — the sense strand of a message or a CDS, NOT a
    plasmid; a transcription unit on a loaded record goes through
    `predict-transcript`, which splices first and knows where the real intron
    boundaries are.

    Returns ``{ok, n_sites, sites, n_pairs, pairs, basis}``. Each site is
    ``{kind, position, score, threshold, above_calibrated, window, strand}``
    with `position` the 0-based offset of the GT or AG on the FORWARD strand,
    worst-first. Each pair adds `intron_len`, `combined_score`,
    `in_frame_loss` (an excision that is a multiple of 3 — the insidious kind,
    deleting whole residues without shifting the frame, so the product can
    still be antibody-positive while being wrong), `both_above_threshold`,
    `sub_threshold_ends` and `annotated_ends`.

    **`margin` (bits) lowers both cutoffs**, and is the keyword to reach for
    first: the calibrated bars sit at a ~1% decoy false-positive rate and
    admit under half of real donors, so the default scan is specific rather
    than sensitive. `basis` ships that detection power WITH the counts, and
    drops the recorded sensitivity when a cutoff was overridden, because the
    figure was measured at the calibrated bar and does not describe another
    one. `donor_threshold` / `acceptor_threshold` set a bar outright and win
    over `margin`.

    `both_strands` defaults to false and should usually stay there: an mRNA is
    single-stranded and only the sense strand is spliced, so a reverse-strand
    "site" in a CDS is not a hazard.

    `annotated_edges` is a list of positions that are REAL intron boundaries,
    **0-based and on the same basis as the `position` each site reports** —
    i.e. what `predict-transcript`'s feature `start`/`end` give you directly,
    with no +/-1. (Reading them as 1-based silently shifts the set by one and
    the real donor then looks cryptic, which is what happened on 2026-11-08.)
    Each pair reports which of its ends sits on one, so the real donor
    reaching past its own partner to a cryptic acceptor is not read as a fully
    cryptic hazard. Read-only."""
    seq, err = _sanitize_bases(payload.get("sequence"))
    if err is not None:
        return ({"error": err.replace("'bases'", "'sequence'")}, 400)
    if len(seq) < 4:
        return ({"error": "'sequence' must be at least 4 nt"}, 400)

    kind = str(payload.get("kind") or "both").strip().lower()
    if kind not in ("both", "donor", "acceptor"):
        return ({"error": "'kind' must be 'both', 'donor' or 'acceptor'"}, 400)

    def _num(key):
        v = payload.get(key)
        if v is None:
            return None, None
        if isinstance(v, bool):
            # `float(True)` is 1.0 — a flag would silently become a specific
            # bar the caller never chose.
            return None, (f"'{key}' is a number of BITS, not a flag — pass "
                          f"e.g. 0.5, or omit it")
        try:
            f = float(v)
        except (TypeError, ValueError):
            return None, f"'{key}' must be a number of bits"
        if f != f or f in (float("inf"), float("-inf")):
            return None, f"'{key}' must be a finite number"
        return f, None

    margin, e = _num("margin")
    if e:
        return ({"error": e}, 400)
    if margin is not None and margin < 0:
        return ({"error": "'margin' must be >= 0 — it LOWERS the bar"}, 400)
    if margin:
        # Same bound as `optimize-protein`'s `splice_margin` and
        # `_codon_fix_splice_sites`: below the 0.0-bit break-even a window
        # stops looking like a site at all, and a scan that reports every
        # GT/AG is the regex failure this whole model exists to avoid. An
        # explicit `donor_threshold` / `acceptor_threshold` is NOT bounded —
        # that is a deliberate override, not a relative convenience.
        _cal_d = _splice_threshold("donor")
        _cal_a = _splice_threshold("acceptor")
        if _cal_d is None or _cal_a is None:
            # Nothing for a margin to be relative to. Say that, rather than
            # computing a bound of 0.0 and blaming the caller's number.
            return ({"error": "this splice model records no calibrated "
                              "threshold, so 'margin' has nothing to be "
                              "relative to — pass 'donor_threshold' / "
                              "'acceptor_threshold' outright"}, 400)
        _worst = min(_cal_d, _cal_a)
        if margin > _worst:
            return ({"error": f"'margin' {margin:g} would put a bar below the "
                              f"0.0-bit break-even where a window stops "
                              f"looking like a splice site at all; the largest "
                              f"usable margin is {_worst:g}. Pass "
                              f"'donor_threshold'/'acceptor_threshold' to set "
                              f"a bar outright."}, 400)
    d_thr, e = _num("donor_threshold")
    if e:
        return ({"error": e}, 400)
    a_thr, e = _num("acceptor_threshold")
    if e:
        return ({"error": e}, 400)
    # An explicit threshold wins; `margin` is relative to the calibrated bar.
    if margin:
        if d_thr is None:
            _c = _splice_threshold("donor")
            d_thr = None if _c is None else _c - margin
        if a_thr is None:
            _c = _splice_threshold("acceptor")
            a_thr = None if _c is None else _c - margin

    edges = payload.get("annotated_edges")
    edge_set: set = set()
    if edges is not None:
        if not isinstance(edges, (list, tuple)):
            return ({"error": "'annotated_edges' must be a list of "
                              "0-based positions"}, 400)
        # Bounded: a real molecule has two boundaries per intron, so a list
        # longer than this is not an annotation. Unbounded, it is a cheap way
        # to make the server coerce millions of integers.
        if len(edges) > _SPLICE_MAX_ANNOTATED_EDGES:
            return ({"error": f"'annotated_edges' has {len(edges)} entries "
                              f"(max {_SPLICE_MAX_ANNOTATED_EDGES}) — that is "
                              f"more boundaries than any annotated molecule "
                              f"has"}, 400)
        for v in edges:
            iv = _coerce_int(v, name="annotated_edges entry")
            if isinstance(iv, str):
                return ({"error": iv}, 400)
            edge_set.add(int(iv))

    limit = _coerce_int(payload.get("limit", 200), name="limit")
    if isinstance(limit, str):
        return ({"error": limit}, 400)
    limit = max(1, min(int(limit), 5000))

    skw: dict = {"kind": kind}
    if d_thr is not None:
        skw["donor_threshold"] = d_thr
    if a_thr is not None:
        skw["acceptor_threshold"] = a_thr
    if _payload_bool(payload, "both_strands", False):
        skw["both_strands"] = True

    try:
        sites = _splice_scan(seq, **skw)
        pairs = _splice_pair_risk(seq, annotated_edges=edge_set, **skw)
    except RuntimeError as exc:
        # No trained model, or no calibrated cutoff. Must never read as clean.
        return ({"error": f"cryptic-splice scan unavailable: {exc}"}, 503)
    except ValueError as exc:
        return ({"error": str(exc)}, 400)

    out = {"ok": True,
           "n_sites": len(sites), "sites": sites[:limit],
           "n_pairs": len(pairs), "pairs": pairs[:limit],
           "n_pairs_both_ends_above_threshold":
               len([p for p in pairs if p["both_above_threshold"]]),
           "basis": _splice_scan_basis(donor_threshold=d_thr,
                                       acceptor_threshold=a_thr),
           "ignored": _agent_ignored_keys(
               payload, {"sequence", "kind", "donor_threshold",
                         "acceptor_threshold", "margin", "both_strands",
                         "annotated_edges", "limit"})}
    if len(sites) > limit or len(pairs) > limit:
        out["truncated"] = (f"{len(sites)} site(s) and {len(pairs)} pair(s) "
                            f"found; the {limit} worst of each are listed")
    return out


@_agent_endpoint("predict-transcript")
def _h_predict_transcript(app, payload):
    """Reconstruct the MATURE mRNA of an annotated transcription unit on the
    loaded record, and score translation initiation on it.

    Body: ``{promoter?, cds?, terminator?, tx_start?, tx_end?,
    check_splice?=true, check_three_prime?=true, min_uorf_aa?=1,
    include_sequences?=true}``. Set
    ``include_sequences: false`` to drop `pre_mrna` / `mature_mrna` / the UTR
    sequences and keep only the coordinates and verdicts — a long unit
    otherwise puts three copies of itself in the response, which a screening
    loop over a whole collection doesn't need. Each of `promoter` / `cds` /
    `terminator` takes a feature index (as `list-features` numbers them) or a
    label; omit one to pick by feature type — the longest CDS, and the nearest
    promoter/terminator on the same strand, measured AROUND the circle rather
    than by raw coordinate order. `tx_start` / `tx_end` bound the unit
    directly (plus-strand coordinates) when the record annotates no promoter
    or terminator.

    **Why this exists.** When a construct carries a genomic 5'UTR intron, the
    biology depends on the SPLICED leader while every check written against
    the plasmid sequence sees the unspliced one — so an upstream-ATG screen
    reports intronic ATGs that splicing removes. They look exactly like real
    uORF hazards. The response separates the two: ``uorfs`` are the ones a
    ribosome actually meets on the mature message, and
    ``removed_by_splicing`` names each ATG that is in the DNA and is NOT in
    the message, with the intron that removes it.

    Returns ``{ok, unit, pre_mrna, mature_mrna, spliced, exons, introns,
    five_utr, cds, three_utr, kozak, uorfs, removed_by_splicing, splice,
    warnings}``. Transcript coordinates are offsets into `mature_mrna`
    (`removed_by_splicing` is in `pre_mrna` offsets and also carries the
    genomic position). The unit is taken to run from the END of the promoter
    (a promoter is bound, not transcribed) to the end of the terminator, and
    it is rotation- and strand-invariant — the same construct answers
    identically whichever way it is drawn.

    **Introns come from ANNOTATION only** — `intron` features, or the gaps
    between a spliced location's parts. Nothing here predicts where a
    spliceosome would cut; `splice` carries a separate ADVISORY scan of the
    pre-mRNA with the calibrated plant PWM, marking sites that coincide with
    an annotated boundary so only genuinely cryptic ones are reported. If the
    model is unavailable the scan reports `skipped` with a reason — never
    an empty list that would read as clean.

    Pass ``entry`` (a library entry's name or id, optionally qualified by
    ``collection``) to answer about THAT entry instead of the canvas, without
    loading it — the `[INV-230]` parameter. Screening a shelf of constructs
    for uORFs otherwise had to `load-entry` each one, which is a write and is
    refused outright under `--read-only`; and a caller who named the molecule
    any other way used to get the canvas back with a 200 ([INV-251])."""
    rec, basis, err = _agent_target_record(app, payload)
    if err is not None:
        return err
    if rec is None:
        return ({"error": "no plasmid loaded"}, 422)
    for key in ("promoter", "cds", "terminator"):
        v = payload.get(key)
        if v is not None and not isinstance(v, (int, str)) or isinstance(v, bool):
            return ({"error": f"'{key}' must be a feature index or a label"},
                    400)
    bounds: "dict[str, int]" = {}
    for key in ("tx_start", "tx_end"):
        if payload.get(key) is None:
            continue
        v = _coerce_int(payload.get(key), name=key)
        if isinstance(v, str):
            return ({"error": v}, 400)
        bounds[key] = int(v)
    if len(bounds) == 1:
        return ({"error": "pass BOTH 'tx_start' and 'tx_end', or neither"},
                400)
    min_uorf_aa = _coerce_int(payload.get("min_uorf_aa", 1),
                              name="min_uorf_aa")
    if isinstance(min_uorf_aa, str):
        return ({"error": min_uorf_aa}, 400)
    try:
        result = _predict_transcript(
            str(rec.seq),
            _agent_transcript_feature_dicts(rec),
            circular=_record_is_circular(rec),
            promoter=payload.get("promoter"),
            cds=payload.get("cds"),
            terminator=payload.get("terminator"),
            tx_start=bounds.get("tx_start"),
            tx_end=bounds.get("tx_end"),
            check_splice=_payload_bool(payload, "check_splice", True),
            check_three_prime=_payload_bool(payload, "check_three_prime",
                                            True),
            min_uorf_aa=max(0, int(min_uorf_aa)),
        )
    except Exception as exc:
        _log.exception("agent predict-transcript failed")
        return ({"error":
                  f"transcript prediction failed: {_scrub_path(str(exc))}"},
                500)
    if isinstance(result, dict) and not _payload_bool(
            payload, "include_sequences", True):
        # The message itself is the point of this endpoint, so it ships by
        # default — but a screening loop over a whole collection only wants
        # the verdicts, and a long transcription unit puts three copies of
        # itself in the response. Mirrors `digest`'s `include_fragment_seq`.
        for key in ("pre_mrna", "mature_mrna"):
            result.pop(key, None)
        for block in ("five_utr", "three_utr"):
            if isinstance(result.get(block), dict):
                result[block].pop("seq", None)
    if not result.get("ok"):
        # The unit couldn't be read — 422, with the reason. Never a partial
        # transcript: half a message answered confidently is the failure mode
        # this endpoint was written to remove.
        return (_agent_stamp_basis(
                    {"error": result.get("error",
                                         "could not read a transcription "
                                         "unit from this record"),
                     "warnings": result.get("warnings", [])}, basis), 422)
    return _agent_stamp_basis(result, basis)


@_agent_endpoint("list-enzymes")
def _h_list_enzymes(app, payload):
    """Look up the restriction-enzyme catalog: recognition site, cut offsets,
    overhang and isoschizomers, with no sequence involved.

    Body: ``{names?: [str, ...] | str, search?: str, type_iis_only?: bool,
    custom_only?: bool, limit?: int = 500}``.

    Covers the COMBINED catalog — built-in NEB plus the user's custom
    enzymes (``list-custom-enzymes`` returns only the latter). Exists so a
    script can verify a digest's fragment sizes against the enzyme's real
    offsets instead of hardcoding a private table of them (blue field report
    #6), and so `list-restriction-sites`'s "unknown enzyme" 400 has somewhere
    to point.

    * ``names`` — exact rows, matched case-insensitively. An unrecognised
      name is a 400 with near-miss suggestions, matching
      `list-restriction-sites`; use ``search`` for open-ended lookup.
    * ``search`` — case-insensitive substring over the name AND the
      recognition site, so ``"GGTCTC"`` finds BsaI and its isoschizomers.

    Each row is ``{name, site, recognition_len, fwd_cut, rev_cut, notation,
    overhang_len, overhang_kind, type_iis, custom, aliases}``. `fwd_cut` /
    `rev_cut` are offsets from the start of the recognition site to the top-
    and bottom-strand cut; `notation` renders them the way REBASE does
    (``G^TCGAC``, ``GGTCTC(1/5)``)."""
    catalog = _state._all_enzymes_hook() or {}
    names = payload.get("names")
    if isinstance(names, str):
        names = [names]
    if names is not None:
        if (shape_err := _agent_check_enzyme_list(
                names, field="names")) is not None:
            return shape_err
        resolved, unknown = _resolve_enzyme_names(names)
        if unknown:
            return _agent_unknown_enzyme_error(unknown, field="names")
        wanted = resolved
    else:
        wanted = sorted(catalog)

    search = payload.get("search")
    if search is not None and not isinstance(search, str):
        return ({"error": "'search' must be a string"}, 400)
    limit = _coerce_int(payload.get("limit", 500), name="limit")
    if isinstance(limit, str):
        return ({"error": limit}, 400)
    limit = max(1, min(int(limit), 2000))
    type_iis_only = _payload_bool(payload, "type_iis_only", False)
    custom_only   = _payload_bool(payload, "custom_only", False)
    custom_names = {str(e.get("name")) for e in _load_custom_enzymes()
                    if isinstance(e, dict) and e.get("name")}

    rows = []
    needle = (search or "").strip().upper()
    for name in wanted:
        entry = catalog.get(name)
        if not entry:
            continue
        try:
            site, fwd_cut, rev_cut = entry
            row = _agent_enzyme_dict(name, str(site), int(fwd_cut),
                                     int(rev_cut), custom_names)
        except (TypeError, ValueError):
            # A corrupt custom enzyme — same tolerance as the scan-catalog
            # rebuild, which skips it rather than failing the whole read.
            continue
        if needle and needle not in name.upper() and needle not in row["site"]:
            continue
        if type_iis_only and not row["type_iis"]:
            continue
        if custom_only and not row["custom"]:
            continue
        rows.append(row)

    truncated = len(rows) > limit
    return {"enzymes": rows[:limit], "count": min(len(rows), limit),
            "total": len(rows), "truncated": truncated}


def _agent_parse_span(spec, label: str):
    """Coerce one span spec into ``(start, end)`` or return an error string.

    Accepts ``{start, end}``, ``{bp}`` (a single base — the half-open span
    ``[bp, bp+1)``), or a two-element ``[start, end]`` list."""
    if isinstance(spec, (list, tuple)):
        if len(spec) != 2:
            return None, f"'{label}' as a list must be [start, end]"
        spec = {"start": spec[0], "end": spec[1]}
    if not isinstance(spec, dict):
        return None, f"'{label}' must be an object with start/end (or bp)"
    if "bp" in spec and "start" not in spec:
        bp = _coerce_int(spec.get("bp"), name=f"{label}.bp")
        if isinstance(bp, str):
            return None, bp
        return (int(bp), int(bp) + 1), None
    if "start" not in spec or "end" not in spec:
        return None, f"'{label}' needs both 'start' and 'end' (or 'bp')"
    start = _coerce_int(spec.get("start"), name=f"{label}.start")
    if isinstance(start, str):
        return None, start
    end = _coerce_int(spec.get("end"), name=f"{label}.end")
    if isinstance(end, str):
        return None, end
    return (int(start), int(end)), None


@_agent_endpoint("span-contains")
def _h_span_contains(app, payload):
    """Circular-aware containment: does a span contain a base or another
    span, on a molecule where either may cross the origin?

    Body: ``{outer: {start, end}, inner: {start, end} | {bp} | [...],
    length?: int}``.

    `length` defaults to the loaded record's; pass it to work on
    coordinates from somewhere else. Spans are half-open ``[start, end)``,
    the same convention `list-features` and `list-restriction-sites` report,
    and a span with ``end <= start`` crosses the origin.

    `inner` may be one span or a list of them, and the response is always
    the same shape: ``{results: [{start, end, length, wraps, contains}],
    all_contained, outer: {start, end, length, wraps}, length}``. One span
    in, one row out — there is no separate single-span response to branch on.

    This exists because ``(x - a) % L < (b - a) % L`` is the kind of
    arithmetic that looks right and isn't: the obvious linear form
    ``a <= x < b`` reports every base of an origin-spanning T-DNA, marker or
    operon as OUTSIDE it, and a construct that is actually correct fails the
    check (blue field report #2). It shares `_feat_len` with the rest of the
    app, so containment and reported length cannot disagree."""
    length = payload.get("length")
    if length is None:
        rec = getattr(app, "_current_record", None)
        if rec is None:
            return ({"error":
                      "no plasmid loaded — pass 'length' to test coordinates "
                      "without one"}, 422)
        total = _seq_len(rec)
    else:
        coerced = _coerce_int(length, name="length")
        if isinstance(coerced, str):
            return ({"error": coerced}, 400)
        total = int(coerced)
    if total <= 0:
        return ({"error": "'length' must be > 0"}, 400)

    if "outer" not in payload:
        return ({"error": "missing 'outer'"}, 400)
    outer, err = _agent_parse_span(payload.get("outer"), "outer")
    if err is not None:
        return ({"error": err}, 400)
    assert outer is not None
    # RAW coordinates are what `_span_in_span` needs: it detects a FULL LAP
    # (`[0, total)`, a whole-molecule "backbone" annotation) from the unreduced
    # pair, and taking `% total` first turns that into `(0, 0)` — an empty span
    # that contains nothing, which is the one case the helper was hardened for
    # (audit 2026-09-22). The reduced pair is kept for DISPLAY only.
    o_raw_start, o_raw_end = outer[0], outer[1]
    o_start, o_end = outer[0] % total, outer[1] % total
    o_len = _span_full_lap_len(o_raw_start, o_raw_end, total)

    if "inner" not in payload:
        return ({"error": "missing 'inner'"}, 400)
    raw_inner = payload.get("inner")
    # A bare [start, end] pair is one span, not a list of two specs — only a
    # list whose members are themselves dicts/lists is a batch.
    many = (isinstance(raw_inner, list)
            and all(isinstance(x, (dict, list, tuple)) for x in raw_inner))
    specs = list(raw_inner) if many else [raw_inner]
    if len(specs) > 1000:
        return ({"error": "too many 'inner' spans (max 1000)"}, 400)
    # An empty list would answer `all_contained: true` having checked
    # nothing — "everything fits" is exactly the wrong reading of "I was
    # given nothing to check".
    if not specs:
        return ({"error": "'inner' is empty — nothing to test"}, 400)

    # Coordinates are circular, so a negative or past-the-end value is
    # normalised rather than refused (`-1` meaning the last base is genuinely
    # useful). But a value far outside the molecule is far more often a units
    # or off-by-a-plasmid mistake than an intentional lap, and the answer that
    # comes back looks equally confident either way — so say when it happened.
    out_of_range = sum(1 for v in (outer[0], outer[1]) if not 0 <= v < total)
    results = []
    for k, spec in enumerate(specs):
        span, err = _agent_parse_span(spec, f"inner[{k}]" if many else "inner")
        if err is not None:
            return ({"error": err}, 400)
        assert span is not None
        out_of_range += sum(1 for v in span if not 0 <= v < total)
        i_start, i_end = span[0] % total, span[1] % total
        results.append({
            "start":    i_start,
            "end":      i_end,
            "length":   _span_full_lap_len(span[0], span[1], total),
            "wraps":    bool(i_end < i_start),
            "contains": _span_in_span(span[0], span[1],
                                      o_raw_start, o_raw_end, total),
        })

    resp = {
        "results":       results,
        "all_contained": all(r["contains"] for r in results),
        "outer": {
            "start":  o_start,
            "end":    o_end,
            "length": o_len,
            "wraps":  bool(o_end < o_start),
        },
        "length": total,
    }
    if out_of_range:
        resp["warnings"] = [
            f"{out_of_range} coordinate(s) were outside [0, {total}) and were "
            "wrapped around the molecule — check the units if that wasn't "
            "intended"]
    return resp


@_agent_endpoint("digest")
def _h_digest(app, payload):
    """Digest a RAW sequence with restriction enzymes and report the cuts
    + resulting fragments with their overhangs — the overhang-aware QC a
    Golden-Braid / restriction build needs, on ANY sequence, without a
    sandboxed `import splicecraft` (agent-API feedback P1-4).

    Operates on the sequence in the BODY, not the loaded canvas, so an
    agent can verify a junction or a dropout overhang it just designed.

    Body: ``{sequence|seq, enzymes[]|enzyme, circular?=true,
             include_fragment_seq?=false}``.

    * ``sequence`` — IUPAC DNA, capped at 5 Mb (``seq`` accepted as alias).
      Omitted → the LOADED plasmid, with its own topology unless
      ``circular`` is given; the reply then carries
      ``sequence_from: "the loaded plasmid"``.
    * ``enzymes`` — list of names from the combined catalog (built-in NEB ∪
      your custom enzymes); a singular ``enzyme`` string is accepted. Names
      the catalog doesn't know are reported under ``unknown_enzymes`` (and
      contribute no cuts) rather than silently dropped.
    * ``circular`` (default ``true``) — origin-spanning cuts + fragment
      count (a circular molecule with N cuts → N fragments; linear → N+1).
      **The default is wrong for an amplicon.** A plasmid is the right
      assumption for the loaded canvas, but a PCR product, gBlock, oligo
      or excised piece is LINEAR and needs ``circular: false``: left
      circular, the scan invents cuts across the join and fuses the two
      end pieces into one. Both are now labelled ``wraps`` and, when the
      topology was never declared, named in ``warnings``.
    * ``include_fragment_seq`` (default ``false``) — include each fragment's
      top-strand sequence; off by default so a megabase digest doesn't echo
      its whole self back.

    Returns:
      * ``cuts`` — ``[{enzyme, top, bottom, kind, overhang_seq, wraps}]``
        in cut order; ``top``/``bottom`` are absolute 0-based top/bottom-strand
        cut coordinates, ``kind`` ∈ ``5'`` / ``3'`` / ``blunt``. ``wraps``
        marks a cut that exists only because the molecule was treated as a
        circle (site across the join, or a Type IIS reach past an end) — real
        on a plasmid, a phantom on a linear piece.
      * ``fragments`` — ``[{index, start, end, length, wraps, left, right}]``
        in cut order around the molecule (5'→3' for linear);
        ``left``/``right`` are ``{overhang_seq, kind, enzyme}`` (the
        empty-enzyme ``linear`` kind marks a free end of a linear input).
        ``start``/``end`` are absolute 0-based half-open coordinates on the
        input, so ``(sequence+sequence)[start : start+length]`` is the
        fragment for every fragment — including the one ``wraps`` marks,
        which is the JOIN of the input's 3' and 5' ends rather than a
        contiguous slice (at most one fragment can be that). ``seq`` is
        added per fragment only when ``include_fragment_seq`` is set.
      * ``n_cuts``, ``n_fragments``, ``circular``, ``unknown_enzymes``.
      * ``warnings`` — present only when ``circular`` was left to default
        AND the answer turns on it (some cut or fragment wraps).

    NB the in-process helper `_digest_with_enzymes` returns a BARE LIST of
    fragments keyed ``top_seq`` — no outer dict, no ``length``/``index``.
    The wrapper, the ``length`` field and the cut list are this endpoint's
    presentation of it; a script driving the library directly gets the
    other shape.
      * ``resolved_enzymes`` — present only when a requested name is a
        commercial synonym (Thermo's ``Eco31I`` is NEB's ``BsaI``, ``LguI``
        is ``SapI``, ``AarI`` is ``PaqCI``): ``{asked: catalog_name}``, so
        the name in ``cuts[].enzyme`` can be traced back to the one you sent.
    """
    raw = (payload.get("sequence")
           if payload.get("sequence") not in (None, "")
           else payload.get("seq"))
    # No sequence → the LOADED plasmid, with its own topology. Otherwise the
    # only way to digest "this plasmid" was to paste all of it into the call
    # — for a small local model that is hundreds of generated tokens (minutes
    # on a CPU) and a chance to garble every base of it.
    from_loaded = False
    # The topology to assume when the caller declares none. A bare body
    # sequence is read as a plasmid; the LOADED record brings its own.
    # This used to be done by rebinding `payload` to `{**payload, ...}`,
    # which cost the endpoint its central routing-key guard entirely:
    # `_agent_payload_keys` cannot follow the parameter through a rebind, so
    # it answered UNKNOWN, and an UNKNOWN endpoint is not checked at all —
    # `digest {"name": "pFoo"}` digested the CANVAS, 200, no `ignored`
    # ([INV-251], audited 2026-12-27).
    circular_default = True
    if raw in (None, ""):
        rec = getattr(app, "_current_record", None)
        loaded = str(getattr(rec, "seq", "") or "") if rec is not None else ""
        if loaded:
            raw, from_loaded = loaded, True
            if payload.get("circular") is None:
                circular_default = _record_is_circular(rec)
    # `_sanitize_bases` enforces the cap (and IUPAC charset) itself — pass
    # the 5 Mb digest ceiling so it bounds the work (an HTTP caller is also
    # limited by the ~1 MiB JSON body cap upstream).
    bases, berr = _sanitize_bases(raw, max_len=_PCR_MAX_TEMPLATE_BP)
    if berr is not None:
        # `_sanitize_bases` speaks "'bases'"; this endpoint's field is
        # 'sequence' — translate so the error names a key the agent sent.
        return ({"error": berr.replace("'bases'", "'sequence'")}, 400)
    if not bases:
        return ({"error": "missing/empty 'sequence' (IUPAC DNA), and no "
                           "plasmid is loaded to digest instead"}, 400)
    enzymes = payload.get("enzymes")
    if enzymes is None and payload.get("enzyme") not in (None, ""):
        enzymes = payload.get("enzyme")
    if isinstance(enzymes, str):
        # A GET query string has no lists, so `?enzymes=EcoRI,BamHI` is the
        # natural spelling — and taking it as ONE name resolved to nothing,
        # digesting with no enzyme and reporting 0 cuts with the whole string
        # in `unknown_enzymes` (audit 2026-09-22).
        enzymes = _agent_enzyme_string_list(enzymes)
    if not isinstance(enzymes, list) or not enzymes:
        return ({"error":
                  "'enzymes' must be a non-empty list (or 'enzyme' a string)"},
                400)
    if len(enzymes) > 500:
        return ({"error": "too many enzymes (max 500)"}, 400)
    if not all(isinstance(e, str) and e for e in enzymes):
        return ({"error": "'enzymes' must contain only non-empty strings"}, 400)
    circular = _payload_bool(payload, "circular", circular_default)
    include_seq = _payload_bool(payload, "include_fragment_seq", False)
    # Did the caller DECLARE a topology? Checked AFTER the loaded-record branch
    # above, which fills `circular` in from the record — so this is True only
    # for a BODY sequence sent with no `circular` key, the one case where the
    # answer rests on an assumption nobody made. A loaded record always
    # declares (its own LOCUS, or the app-wide unannotated⇒circular rule the
    # map already draws), so digesting the canvas stays warning-free.
    topology_assumed = payload.get("circular") is None and not from_loaded

    # Report names the catalog doesn't know (they contribute no cuts) so a
    # typo'd enzyme is visible instead of silently scanning nothing — the
    # SC-D "looks authoritative while answering a different question" trap.
    # Resolve the same way `list-restriction-sites` does — exact first, then
    # case-insensitively — so `bsai` cuts here too. This endpoint keeps its
    # REPORT-don't-error contract (a caller digesting with a long list wants
    # the cuts it can get plus a list of what was skipped), so only genuinely
    # unrecognised names land in `unknown_enzymes`; the resolved spellings are
    # what the engines actually receive, since they look enzymes up by exact
    # catalog key.
    resolved, unresolved = _resolve_enzyme_names(enzymes)
    unknown = sorted({w[:_AGENT_NAME_ECHO_MAX] for w, _ in unresolved})
    if not resolved:
        # Report-don't-error is for a LONG list with a typo in it. When NOTHING
        # resolved there is nothing to digest with, and answering 200 with 0
        # cuts and one uncut fragment read as "this enzyme doesn't cut here"
        # (audit 2026-09-22, AA6).
        return ({"error": f"none of the requested enzymes is in the catalog: "
                          f"{', '.join(unknown)} — nothing was digested",
                 "unknown_enzymes": unknown}, 400)

    try:
        cuts = _enzyme_cuts(bases, resolved, circular=circular)
        frags = _digest_with_enzymes(bases, resolved, circular=circular)
    except Exception as exc:
        _log.exception("agent digest failed")
        return ({"error": f"digest failed: {_scrub_path(str(exc))}"}, 500)

    cuts_out = [{
        "enzyme":       c.get("enzyme", ""),
        "top":          c.get("top"),
        "bottom":       c.get("bot"),
        "kind":         c.get("kind", ""),
        "overhang_seq": c.get("overhang_seq", ""),
        "wraps":        bool(c.get("wraps", False)),
    } for c in cuts]

    frags_out = []
    for i, f in enumerate(frags):
        left  = f.get("left",  {}) or {}
        right = f.get("right", {}) or {}
        top_seq = f.get("top_seq", "") or ""
        entry = {
            "index":  i,
            "length": len(top_seq),
            # Where this fragment came from on the input. `(seq+seq)[start :
            # start+length]` is the fragment, so a caller can locate every
            # piece without asking for `include_fragment_seq` — and `wraps`
            # names the one fragment that is the JOIN of the input's 3' and 5'
            # ends rather than a contiguous slice of it.
            #
            # NOT `_site_wraps` (= `end < start`), which is right for a SITE
            # and wrong for a fragment both ways round: the single-cut full-lap
            # fragment has `end == start` and IS a join, while a fragment
            # ending exactly at the origin reduces to `end < start` and is a
            # plain contiguous 3' slice. The engine computes it from the
            # unreduced span; don't unify the two.
            "start":  int(f.get("start", 0)),
            "end":    int(f.get("end", 0)),
            "wraps":  bool(f.get("wraps", False)),
            "left":  {"overhang_seq": left.get("overhang_seq", ""),
                       "kind": left.get("kind", ""),
                       "enzyme": left.get("enzyme", "")},
            "right": {"overhang_seq": right.get("overhang_seq", ""),
                       "kind": right.get("kind", ""),
                       "enzyme": right.get("enzyme", "")},
        }
        if include_seq:
            entry["seq"] = top_seq
        frags_out.append(entry)

    out: dict = {
        "cuts":            cuts_out,
        "fragments":       frags_out,
        "n_cuts":          len(cuts_out),
        "n_fragments":     len(frags_out),
        "circular":        circular,
        "unknown_enzymes": unknown,
    }
    # An undeclared topology that CHANGES the answer. The `wraps` fields above
    # are unconditional data; this is the judgement, and it fires only when the
    # caller never said which molecule they meant — warning on every digest of
    # a declared plasmid would just train the reader to skip `warnings`.
    #
    # Worth saying out loud because the failure is silent in the direction that
    # matters: digest an AMPLICON with the circular default and the two end
    # pieces fuse into one origin-spanning fragment while the insert-bearing
    # internal fragment stays byte-identical — so "my insert came out" passes
    # either way and only the fragment COUNT differs. A tail error in an end
    # piece can verify clean and get ordered (field report, 2026-10-08).
    wrap_cuts = [c for c in cuts_out if c["wraps"]]
    wrap_frag = next((f for f in frags_out if f["wraps"]), None)
    if topology_assumed and (wrap_cuts or wrap_frag is not None):
        warnings = [
            "'circular' was not given and defaulted to true, and this answer "
            "depends on it — pass circular:false if this sequence is a linear "
            "molecule (a PCR product, gBlock, oligo or excised fragment)"]
        if wrap_cuts:
            names = sorted({c["enzyme"] for c in wrap_cuts})
            shown = ", ".join(names[:6]) + ("…" if len(names) > 6 else "")
            warnings.append(
                f"{len(wrap_cuts)} of {len(cuts_out)} cut(s) ({shown}) exist "
                "only because the sequence was treated as circular: the "
                "recognition site spans the join, or a Type IIS reach puts "
                "the cut past an end. On a linear molecule the enzyme does "
                "not cut there at all")
        if wrap_frag is not None:
            warnings.append(
                f"fragment {wrap_frag['index']} spans the origin — it is the "
                f"join of the sequence's 3' end (bp {wrap_frag['start']}.."
                f"{len(bases)}) and its 5' start (bp 0..{wrap_frag['end']}), "
                "which on a linear molecule are two separate fragments")
        out["warnings"] = warnings
    # `cuts[].enzyme` carries the CATALOG name (the engines key on it), so a
    # caller who digested with a commercial synonym would find their own
    # spelling nowhere in the answer and read that as "it didn't cut". Say
    # which name each one became.
    renamed = {}
    for raw in enzymes:
        match = _enzyme_resolve_one(raw)
        if match is not None and match[0] != match[1]:
            renamed[match[1]] = match[0]
    if renamed:
        out["resolved_enzymes"] = renamed
    if from_loaded:
        out["sequence_from"] = "the loaded plasmid"
    return out


@_agent_endpoint("diff-plasmid")
def _h_diff_plasmid(app, payload):
    """Pairwise alignment of the loaded record against another plasmid
    in the library. Body: ``{target_id, mode?, circular?}``.

    `circular` (default ``auto`` — detected from the target's topology
    annotation) gates the rotation picker. Pass ``false`` to skip
    rotation; pass ``true`` to force it even when the target's
    topology isn't annotated.

    Runs the same `_pick_best_rotation` pipeline `_diff_align_worker`
    uses (canvas_axis="query"): tries plain forward, plain RC,
    query-rotation (forward + RC), target-rotation (forward + RC).
    Picks whichever crosses ``_ROTATION_EARLY_STOP_PCT`` first or has
    the highest overall identity. Returns the full result plus
    rotation metadata so an agent can replicate the alignment:

      * ``picked_rotation``  — ``"none"`` / ``"query"`` / ``"target"``.
      * ``query_rotation``   — bp offset applied to the query (0 unless
                               ``picked_rotation == "query"``).
      * ``target_rotation``  — bp offset applied to the target (0 unless
                               ``picked_rotation == "target"``).
      * ``inverted_segments`` — spans where the query matches the target's
                               REVERSE COMPLEMENT (an insert cloned the
                               wrong way round), each
                               ``{t_start, t_end, q_start, q_end, length,
                               identity_pct, forward_identity_pct}``.
                               Forward alignment scores such a region like
                               unrelated sequence, so identity alone reads
                               it as plain divergence ([INV-193]).
      * ``query_rc``         — bool: was the query reverse-complemented
                               to find this alignment?
      * ``rotation_offset``  — back-compat field: equals
                               ``target_rotation`` (the legacy single-
                               rotation API only rotated the target).

    Skips the UI and feeds an agent the same numbers
    `AlignmentScreen` surfaces — a "how similar are pUC19 and my new
    construct" question can be answered in one round-trip."""
    rec = getattr(app, "_current_record", None)
    if rec is None:
        return ({"error": "no plasmid loaded"}, 422)
    target_id = _sanitize_label(   # SC-G: accept source_id / id aliases
        payload.get("target_id") or payload.get("source_id")
        or payload.get("id"), max_len=200)
    if not target_id:
        return ({"error": "missing 'target_id'"}, 400)
    mode = payload.get("mode", "global")
    if mode not in ("global", "local"):
        return ({"error": "'mode' must be 'global' or 'local'"}, 400)
    # Sweep #25: helper avoids the per-call full-library deepcopy.
    target_entry = _find_library_entry_by_id(target_id)
    if target_entry is None:
        return ({"error": f"no library entry id={target_id!r}"}, 404)
    gb_text = target_entry.get("gb_text", "")
    if not gb_text:
        return ({"error": "target entry has no gb_text"}, 422)
    try:
        target_record = _gb_text_to_record(gb_text)
    except Exception as exc:
        # Sweep #27: scrub exception text.
        _log.warning("agent diff-plasmid: target parse failed (%s)", exc)
        return ({"error": f"target parse failed: {_scrub_path(str(exc))}"},
                500)
    # Auto-detect circular from topology annotation; agents can override
    # with an explicit `circular` boolean.
    is_circular = _payload_bool(payload, "circular",
                                _record_is_circular(target_record))
    query_seq = str(rec.seq)
    target_seq = str(target_record.seq)
    # Pre-cap both seqs at `_PAIRWISE_MAX_LEN` BEFORE the picker runs.
    # `_pick_best_rotation` may double the target inside
    # `_find_circular_alignment_offset` (t + t) — a 50 MB library entry
    # would otherwise allocate 100 MB before reaching the alignment cap.
    if (len(query_seq) > _PAIRWISE_MAX_LEN
            or len(target_seq) > _PAIRWISE_MAX_LEN):
        return ({
            "error": (
                f"sequence too long for diff "
                f"(query={len(query_seq):,}, target={len(target_seq):,}, "
                f"cap={_PAIRWISE_MAX_LEN:,})"
            ),
        }, 413)
    # Use the same picker the UI workers use — INV-72 (2026-05-25)
    # closes the agent/UI divergence: pre-sweep this endpoint ran
    # bare `_pairwise_align` after a single `_find_circular_alignment_
    # offset` call, so agents missed RC-orientation detection +
    # the multi-rotation best-of-N pick that `_diff_align_worker`
    # gained in `[INV-71]`. canvas_axis="query" matches the UI flow:
    # the loaded record is the query, the picked library entry is
    # the target.
    try:
        result = _state._pick_best_rotation_hook(
            query_seq, target_seq,
            is_circular=is_circular,
            mode=mode, canvas_axis="query",
        )
    except ValueError as exc:
        return ({"error": f"alignment rejected: {exc}"}, 400)
    except Exception as exc:
        _log.exception("diff-plasmid: pick_best_rotation raised")
        return ({"error": f"alignment failed: {_scrub_path(str(exc))}"}, 500)
    picked = result.get("picked_rotation", "none")
    target_rotation = int(result.get("target_rotation") or 0)
    return {
        "ok":              True,
        "target_id":       target_id,
        # The library's own display name, not the LOCUS form of it: a caller
        # that feeds this back as a name lookup must get a hit, and
        # "My_plasmid_v2" does not resolve "My plasmid v2" ([INV-98]).
        "target_name":     (target_entry.get("name")
                            or target_record.name
                            or target_record.id or ""),
        "circular":        is_circular,
        # Back-compat: the legacy single-rotation API exposed
        # `rotation_offset` as the bp the target was rotated by.
        # Picker may instead rotate the query or pick "none" — in
        # those cases `rotation_offset` is 0 and the new
        # `query_rotation` / `picked_rotation` fields tell the full
        # story.
        "rotation_offset": target_rotation,
        "picked_rotation": picked,
        "query_rotation":  int(result.get("query_rotation") or 0),
        "target_rotation": target_rotation,
        "query_rc":        bool(result.get("query_rc", False)),
        "result":          result,
    }


_VERIFY_READS_MAX = 200   # one alignment per read — cap the batch size
# Below this many reference bases a read says nothing a verdict can rest on.
_VERIFY_MIN_COVERED_BP = 20


def _agent_resolve_read_reference(payload):
    """Resolve the reference a read-comparison endpoint works against.

    Returns ``(ref_seq, circular, None)`` on success, or
    ``("", True, (error_dict, status))`` to return straight to the caller.

    The error path carries harmless SENTINELS rather than ``None`` so the
    success values keep their concrete types. A caller that checks the third
    element (as every caller does) never reads them, and typing them
    ``str | None`` would force an assert at each callsite to say something the
    control flow already guarantees.

    Accepts a bare ``reference`` sequence, or ``reference_id`` /
    ``reference_name`` naming a saved plasmid (whose stored topology then sets
    ``circular`` unless the body overrides it). Shared by
    `verify-against-reads` and `analyse-read-heterogeneity` rather than copied:
    two resolvers that disagree about what ``circular`` defaults to would make
    the same reads answer differently depending on which endpoint asked, and a
    wrong topology silently re-frames every coordinate in the answer.
    """
    circular_override = payload.get("circular")
    circular = _payload_bool(payload, "circular", True)
    ref_raw = payload.get("reference")
    if isinstance(ref_raw, str) and ref_raw.strip():
        ref_seq, e = _sanitize_bases(ref_raw)
        if e:
            return ("", True, ({"error": f"'reference' rejected: {e}"}, 400))
    else:
        key = _sanitize_label(payload.get("reference_id")
                              or payload.get("reference_name"), max_len=200)
        if not key:
            return ("", True,
                    ({"error": "provide 'reference' (a sequence) or "
                               "'reference_id' / 'reference_name'"}, 400))
        entry = (_find_library_entry_by_id(key)
                 or _find_library_entry_by_name(key))
        if entry is None:
            return ("", True,
                    ({"error": f"no library entry named {key!r}"}, 404))
        try:
            rec = _gb_text_to_record(entry.get("gb_text") or "")
        except Exception as exc:
            return ("", True,
                    ({"error": f"couldn't parse {key!r}: "
                               f"{_scrub_path(str(exc))}"}, 500))
        ref_seq = str(getattr(rec, "seq", "") or "")
        if circular_override is None:
            circular = (rec.annotations.get("topology") or "").lower() != "linear"
    if not ref_seq:
        return ("", True, ({"error": "reference sequence is empty"}, 422))
    if len(ref_seq) > _PAIRWISE_MAX_LEN:
        return ("", True,
                ({"error": f"reference exceeds {_PAIRWISE_MAX_LEN:,} bp"}, 413))
    return (ref_seq, circular, None)


@_agent_endpoint("verify-against-reads")
def _h_verify_against_reads(app, payload):
    """Verify a designed construct against sequencing reads — the "I built X, I
    got reads back, do they match?" check. Body:
    ``{reference | reference_id | reference_name, reads: [str, ...],
        circular?, mode?="global", min_identity?=99.0}``.

    ``read_quality`` (optional) is a per-read list of per-base Phred arrays,
    PARALLEL to ``reads`` — pass ``null`` for a read that has none. When given,
    each read also gets a ``quality`` verdict splitting its differences into the
    ones the read actually SUPPORTS and the ones sitting in unreliable
    basecalls, and ``read_quality`` in the response carries them. Both ends of a
    Sanger read are ragged, so without this a good clone can score as divergent
    on instrument noise. ``min_phred`` (default 20) is the cutoff.

    ``reference`` is a bare sequence, OR resolve a saved plasmid via
    ``reference_id`` / ``reference_name`` (its stored topology sets
    ``circular`` unless you pass ``circular``). Each read in ``reads`` (bare
    sequences — Nanopore / Sanger / a Plasmidsaurus consensus) is aligned to
    the reference with the SAME rotation + RC-aware picker the Plasmidsaurus
    aligner and the UI use, and its identity% reported. Returns
    ``{ok, reference_len, n_reads, min_identity, verdict, circular,
    reads:[{index, length, identity_pct, covered_identity_pct, covered_bp,
    coverage_pct, partial, rc, inversions, inverted_bp, passes}],
    summary:{mean, min, max, n_pass, n_fail, n_inverted}}``. A read with
    nothing to compare also carries ``no_data: true`` (see ``verdict``).

    **Partial reads.** ``identity_pct`` is BLAST-style over the whole alignment,
    so for a read that covers part of the reference the bases it never reached
    count against it — a PERFECT 800 bp Sanger read of a 5 kb plasmid scores
    ~16%. ``covered_identity_pct`` is the identity over the bases the read
    actually has, ``coverage_pct`` how much of the reference that was, and
    ``partial`` says which case you are in. ``passes`` is judged on the COVERED
    identity for a partial read, so a good Sanger read passes — and a
    ``warnings`` entry then says the verdict confirms the sequenced windows
    only, because "match" on 16% coverage is not a verified plasmid. The union
    of what every read covered, and what nobody did, is in ``consensus``.

    ``verdict`` is "match" when EVERY read ≥ ``min_identity``; "inverted" when
    every read that falls short does so because part of it matches the
    reference BACKWARDS; "inconclusive" when EVERY read had no comparable
    base at all (a trace that came back all ``N``, marked ``no_data`` and
    named in ``warnings``) — "mismatch" there says the construct is wrong on
    the word of a read that says nothing, which costs a good clone, the same
    rule `analyse-read-heterogeneity` applies with ``no_reads``; else
    "mismatch" (failing reads flagged ``passes:false``). ``inversions`` lists each such span as
    ``{t_start, t_end, q_start, q_end, length, identity_pct,
    forward_identity_pct}`` in reference coordinates — an insert cloned the
    wrong way round otherwise scores like an unrelated plasmid, so identity
    alone can't separate "wrong construct" from "right construct, wrong
    orientation" ([INV-193]). ``rc`` means the WHOLE read aligned as the
    reverse complement. Read-only, heavy — one alignment per read, capped at
    200 reads."""
    mode = payload.get("mode", "global")
    if mode not in ("global", "local"):
        return ({"error": "'mode' must be 'global' or 'local'"}, 400)
    min_identity = _coerce_float(payload.get("min_identity", 99.0),
                                 name="min_identity")
    if isinstance(min_identity, str):
        return ({"error": min_identity}, 400)
    if not (0.0 <= min_identity <= 100.0):
        return ({"error": "'min_identity' must be in [0, 100]"}, 400)
    ref_seq, circular, ref_err = _agent_resolve_read_reference(payload)
    if ref_err is not None:
        return ref_err
    reads = payload.get("reads")
    if not isinstance(reads, list) or not reads:
        return ({"error": "'reads' must be a non-empty list of sequences"}, 400)
    if len(reads) > _VERIFY_READS_MAX:
        return ({"error": f"too many reads (max {_VERIFY_READS_MAX})"}, 413)
    clean_reads = []
    for i, r in enumerate(reads):
        rs, e = _sanitize_bases(r if isinstance(r, str) else "")
        if e or not rs:
            return ({"error": f"reads[{i}] rejected: {e or 'empty'}"}, 400)
        if len(rs) > _PAIRWISE_MAX_LEN:
            return ({"error": f"reads[{i}] exceeds {_PAIRWISE_MAX_LEN:,} bp"},
                    413)
        clean_reads.append(rs)
    # Per-read Phred arrays, parallel to `reads`. Validated up front so a
    # malformed entry is a 400 naming the read rather than a traceback halfway
    # through the alignment loop.
    read_quals, _rq_err = _agent_parse_read_quality(
        payload.get("read_quality"), clean_reads)
    if _rq_err is not None:
        return ({"error": _rq_err}, 400)
    min_phred = _coerce_int(payload.get("min_phred", 20), name="min_phred")
    if isinstance(min_phred, str):
        return ({"error": min_phred}, 400)
    if not (0 <= min_phred <= 93):
        return ({"error": "'min_phred' must be 0-93"}, 400)
    out_reads = []
    _consensus_inputs: list = []
    for i, rs in enumerate(clean_reads):
        try:
            res = _state._pick_best_rotation_hook(
                rs, ref_seq, is_circular=circular, mode=mode,
                canvas_axis="target")
            # Coerce inside the try: a non-numeric identity_pct would otherwise
            # escape the scrubbed-500 guard as a raw float() traceback.
            ident = round(float(res.get("identity_pct") or 0.0), 2)
        except ValueError as exc:
            return ({"error": f"reads[{i}] alignment rejected: {exc}"}, 400)
        except Exception as exc:
            _log.exception("verify-against-reads: alignment raised")
            return ({"error": f"alignment failed: {_scrub_path(str(exc))}"}, 500)
        # Inverted spans [INV-193] — a read whose insert went in backwards
        # scores like an unrelated plasmid, so identity alone reports it as
        # a plain mismatch and the caller cannot tell "wrong construct" from
        # "right construct, wrong way round".
        inv = [s for s in (res.get("inverted_segments") or [])
               if isinstance(s, dict)]
        # Keep the alignment itself so the cross-read rollup below needs no
        # second pass: one read agreeing with itself is not evidence, and the
        # caller cannot combine per-read identities into per-variant support.
        _entry = {"result": res, "axis": "target",
                  "query_label": f"read {i + 1}"}
        # Basecall quality, when the caller supplied it for this read. Computed
        # HERE because the per-base array cannot be persisted anywhere — a
        # library entry is `gb_text` — so it is consumed while in hand and
        # reduced to a verdict the consensus can reuse.
        one_q = read_quals[i] if i < len(read_quals) else None
        if one_q:
            one_q = _phred_in_alignment_frame(one_q, res)
        if one_q:
            try:
                _entry["quality"] = _state._trace_verification_summary_hook(
                    res.get("aligned_q") or "", res.get("aligned_t") or "",
                    one_q, min_phred=min_phred,
                    frame_shift=_read_rotation_in_rows(res),
                    circular=circular, clipped=_read_is_clipped(res))
            except Exception:
                _log.exception("verify-against-reads: quality summary failed")
        _consensus_inputs.append(_entry)
        # Identity over the bases this read actually COVERS, alongside the
        # BLAST-style figure over the whole alignment. A Sanger read — which the
        # body documents as an input — covers a fraction of a plasmid, and every
        # base it never reached is a gap column in the semi-global alignment, so
        # `identity_pct` for a PERFECT 800 bp read of a 5 kb plasmid is ~16% and
        # the default `min_identity` of 99 made it `passes: false`. The alignment
        # was taught about partial reads; the metric was not (audit 2026-09-22).
        cov_ident, cov_bp = _covered_identity(res, len(ref_seq),
                                              circular=circular)
        ref_len = len(ref_seq) or 1
        coverage_pct = round(100.0 * cov_bp / ref_len, 2)
        partial = cov_bp < ref_len
        # Every read is judged on its own extent, indels included: a partial
        # read on what it read, a full one on all of it. `identity_pct` stays
        # exactly as it was for every existing caller. A read with no base to
        # compare (all `N`) is no answer — it used to fall back to
        # `identity_pct`, which counts an `N` as a match, and pass — and so
        # is one too short to say anything: "A", "AC" and "GATTACA" all
        # verified as `match` (round-2 hardening, 2026-09-25).
        too_short = 0 < cov_bp < min(_VERIFY_MIN_COVERED_BP, len(ref_seq))
        judged = cov_ident if cov_bp > 0 and not too_short else None
        # Is anything wrong BESIDES the orientation? An inverted block scores
        # as mismatch across its whole length, so `covered_identity_pct` with
        # it included cannot answer that — and `inverted` is defined as "the
        # bases are right, the orientation isn't". Re-measured with the
        # inverted spans dropped from both sides of the ratio.
        rest_ident, rest_bp = (cov_ident, cov_bp)
        if inv:
            rest_ident, rest_bp = _covered_identity(
                res, len(ref_seq), circular=circular,
                exclude=_state._inverted_spans_hook(res, "target"))
        rest_ok = (rest_bp >= min(_VERIFY_MIN_COVERED_BP, len(ref_seq))
                   and rest_ident >= min_identity)
        out_reads.append({"index": i, "length": len(rs), "identity_pct": ident,
                          "covered_identity_pct": cov_ident,
                          "covered_bp": cov_bp,
                          "coverage_pct": coverage_pct,
                          "partial": bool(partial),
                          **({"too_short": True} if too_short else {}),
                          # Nothing to compare at all (a trace that came back
                          # all `N`, or a read the aligner placed over no
                          # reference base). `passes: false` alone reads as
                          # "compared and disagreed" — the sibling
                          # `too_short` marker exists for exactly this and
                          # stopped one base short of zero.
                          **({"no_data": True} if cov_bp <= 0 else {}),
                          "rc": bool(res.get("query_rc", False)),
                          "inversions": inv,
                          "inverted_bp": sum(
                              max(0, int(s.get("length") or 0)) for s in inv),
                          # Identity outside the inverted spans, so a caller
                          # can see what `inverted` does and does not claim.
                          **({"identity_outside_inversions_pct": rest_ident,
                              "covered_bp_outside_inversions": rest_bp,
                              # True when the inversion is the ONLY thing
                              # wrong — what the `inverted` verdict means.
                              "inversions_only": bool(rest_ok)}
                             if inv else {}),
                          "passes": (judged is not None
                                     and judged >= min_identity)})
    idents = [r["identity_pct"] for r in out_reads]
    n_pass = sum(1 for r in out_reads if r["passes"])
    n_inverted = sum(1 for r in out_reads if r["inversions"])
    # "inverted" is a THIRD verdict, not a flavour of mismatch: the bases are
    # right and the orientation isn't, which is a different next step at the
    # bench (re-screen colonies) from a failed build (start over). Only
    # reported when every read that falls short does so for THAT reason.
    # The cross-read rollup, computed BEFORE the verdict because it is the
    # only thing that can see what the reads AGREE on. Per-read identity
    # cannot: a 100 bp deletion in a 10 kb plasmid is 99.0% covered identity,
    # which clears the default threshold, so two reads both carrying it
    # verified as `match` while `consensus.verdict` in the very same response
    # read `confirmed` for that deletion and both trace verdicts said
    # `real_changes` (audit 2026-10-24). An identity threshold alone cannot
    # express "no indel", and a response must not contradict itself.
    consensus = _state._multi_read_summary_hook(
        _consensus_inputs, len(ref_seq), circular=circular)
    _min_support = max(1, int(consensus.get("min_support") or 2))
    # What stops a `match`: a difference the reads AGREE on (any type), or an
    # INDEL that more reads show than contradict. `min_identity` is a
    # tolerance for substitution-level noise — that is what a sequencing
    # error floor looks like — and an indel is categorically not noise, so a
    # single read carrying a confident 100 bp deletion blocks the verdict
    # even though nothing corroborates it yet. A tolerated SNP still passes.
    confirmed = [
        v for v in (consensus.get("variants") or [])
        if isinstance(v, dict)
        and (int(v.get("support") or 0) >= _min_support
             or (v.get("type") in ("insertion", "deletion")
                 and int(v.get("support") or 0)
                 > int(v.get("contradicted") or 0)))]
    if out_reads and all(r.get("no_data") for r in out_reads):
        # Every read carried no comparable base, so there is no evidence
        # either way. `mismatch` claimed the construct was WRONG from a trace
        # that came back all no-calls, which costs a good clone — the same
        # "no data is not a verdict" rule `analyse-read-heterogeneity`
        # applies with `no_reads` at `covered_bp: 0`.
        verdict = "inconclusive"
    elif n_pass == len(out_reads) and not confirmed:
        verdict = "match"
    elif n_inverted and all(
            r["passes"] or r.get("inversions_only") for r in out_reads):
        # "inverted" is reported only when the inversion is the ONLY thing
        # wrong. Accepting any read that merely HAS an inversion called a
        # read with an inversion plus an unrelated 400 bp deletion
        # `inverted` at 82.7% covered identity, and the verdict is defined
        # as "the bases are right, the orientation isn't".
        verdict = "inverted"
    else:
        verdict = "mismatch"
    _log_event("verify.reads.agent", n_reads=len(out_reads), verdict=verdict,
               min_identity=min_identity, n_inverted=n_inverted, via="agent")
    # A partial read that PASSES says its own window matches — nothing about the
    # rest of the plasmid. Reporting `verdict: "match"` for it without saying so
    # is the most dangerous sentence this endpoint can produce: it turns a
    # plasmid nobody read past bp 800 into a confirmed construct. The union of
    # what the reads covered is in `consensus`; this names the shortfall.
    warnings: "list[str]" = []
    nodata = [r for r in out_reads if r.get("no_data")]
    if nodata:
        warnings.append(
            f"{len(nodata)} of {len(out_reads)} read(s) gave no comparable "
            f"base — every position was a no-call (`N`) or fell outside the "
            f"reference. Those reads are evidence of nothing; re-sequence "
            f"rather than reading them as a failed build.")
    partials = [r for r in out_reads if r.get("partial")]
    if partials and verdict == "match":
        widest = max(r["coverage_pct"] for r in partials)
        warnings.append(
            f"every read matches the reference over the bases it COVERS, but "
            f"{len(partials)} of {len(out_reads)} read(s) are partial (the "
            f"widest covers {widest}% of the reference). This confirms the "
            f"sequenced windows only — see `consensus` for the union of what "
            f"was read and what nobody covered.")
    if confirmed and n_pass == len(out_reads):
        _top = "; ".join(
            f"{v.get('type', '?')} of {v.get('length', 1)} bp at bp "
            f"{v.get('target_pos', '?')} "
            f"({v.get('support', 0)}/{v.get('depth', 0)} reads)"
            for v in confirmed[:5])
        warnings.append(
            f"every read clears {min_identity}% over the bases it covers, "
            f"but the reads show {len(confirmed)} difference(s) from the "
            f"reference that the threshold cannot express — {_top}. A 100 bp "
            f"deletion in a 10 kb plasmid is 99% identity. The verdict is "
            f"'mismatch' for that reason; see `consensus.variants`.")
    shorts = [r["index"] for r in out_reads if r.get("too_short")]
    if shorts:
        warnings.append(
            f"read(s) {', '.join(str(i) for i in shorts[:10])} cover fewer "
            f"than {_VERIFY_MIN_COVERED_BP} bp of the reference — too little "
            f"to verify anything, so they do not pass")
    resp_extra = {"warnings": warnings} if warnings else {}
    return {"ok": True, "reference_len": len(ref_seq), **resp_extra,
            "n_reads": len(out_reads), "min_identity": min_identity,
            "verdict": verdict, "circular": circular, "reads": out_reads,
            "summary": {"mean": round(sum(idents) / len(idents), 2),
                        "min": min(idents), "max": max(idents),
                        "n_pass": n_pass, "n_fail": len(out_reads) - n_pass,
                        "n_inverted": n_inverted},
            # Cross-read rollup: which differences the reads AGREE on, how much
            # of the reference they actually covered, and what nobody read.
            # Per-read identity cannot answer any of those — two reads at 99.9%
            # might disagree about entirely different bases. Computed above,
            # because the verdict depends on it.
            "consensus": consensus,
            "read_quality": [e.get("quality") for e in _consensus_inputs],
            "ignored": _agent_ignored_keys(payload, {
                "reference", "reference_id", "reference_name", "reads",
                "circular", "mode", "min_identity", "read_quality",
                "min_phred"})}


# ── Sub-consensus read heterogeneity ──────────────────────────────────
# `read-consensus` answers "do my reads agree with each other", and
# `verify-against-reads` answers "do my reads match the design". Neither
# answers "is what I sequenced ONE thing" — a consensus is a single read, so a
# population of escapers each carrying a different inactivating mutation,
# none of them dominant, consenses back to wild type and reads as clean.
_HETERO_READS_MAX = 400          # one full alignment per read — bound the batch
# A read count alone does NOT bound the work: the rotation-aware aligner costs
# roughly 0.18 s per read against a 3 kb reference and 4.5 s against 30 kb
# (measured), so 400 reads on a 30 kb molecule is half an hour in ONE request
# — long enough to pin a worker thread past any client timeout. The real
# budget is reads x reference length, and it is enforced rather than hoped for.
#
# 1,000,000 bp-reads works out to ~330 reads on a 3 kb plasmid, ~100 on 10 kb
# and ~33 on 30 kb, each landing in the 60-150 s range. `max_reads` can only
# LOWER this, never raise it; a caller who needs more depth on a large
# molecule subsamples and calls again. Whenever the budget bites, the response
# says so in `capped_by` and in a warning — a quietly truncated read set would
# change every allele fraction in the answer without saying why.
_HETERO_WORK_BUDGET_BP = 1_000_000
_HETERO_MIN_FRACTION_DEFAULT = 0.01     # 1% — below this is basecall noise
# A position this much of the population disagrees at is not a "minor" variant
# any more; the sample is substantially not one thing.
_HETERO_MIXED_FRACTION = 0.25

# ── Platform noise, and why the verdict cannot be a COUNT ─────────────
# The first cut called `mixed` when 5+ positions cleared 1%. Measured against a
# simulated but realistic CLONAL nanopore run (30 reads, 3 kb, homopolymer-
# biased indels), that rule produced: verdict `mixed`, 1,347 positions, 78% of
# them inside a homopolymer, 72% indels, top fraction 0.304 — i.e. it cleared
# the count rule AND the 0.25 dominant-fraction rule, on a sample that was one
# clone. A heterogeneity call that says `mixed` for every long-read dataset is
# worth exactly as much as one that always says `clean`.
#
# Two things fix it, and both are about the SHAPE of the evidence:
#
#   1. HOMOPOLYMER CONTEXT. Nanopore miscalls run LENGTH, so indels pile into
#      homopolymers. Those observations are still REPORTED (a real frameshift
#      can live in a homopolymer, and hiding it would be worse), flagged
#      `context: "homopolymer"` — they just don't get a vote, because the
#      platform cannot distinguish them from its own error mode.
#   2. DISTRIBUTION SHAPE, not a count. A genuine sub-population is a
#      HAPLOTYPE: every read from the escaper carries ALL of that clone's
#      differences, so those positions share one fraction and appear as a MODE.
#      Platform noise is independent per position and decays monotonically from
#      the floor. So the test is "is there a bump", not "are there many".
_HETERO_PLATFORMS = ("ont", "illumina", "sanger", "unknown")
# Per-platform defaults: (noise_floor, homopolymer_filter).
# `noise_floor` is the fraction below which a call does not get a VOTE in the
# verdict. It is not `min_fraction` — that still controls what is REPORTED, so
# lowering the reporting floor never silently changes the verdict.
_HETERO_PLATFORM_PROFILE = {
    # Long reads: ~1-2% substitution but heavy homopolymer indel noise, which
    # on a 30x pile reaches 20-30% at individual positions.
    "ont":      (0.10, True),
    # Short reads: substitutions dominate, indels are rare and homopolymer
    # slippage is far less severe.
    "illumina": (0.02, False),
    # Few reads, ragged ends already handled by `min_phred`; slippage exists
    # but a Sanger pile is too shallow for a fraction to mean much below 5%.
    "sanger":   (0.05, False),
    # Caller did not say. A homopolymer INDEL is a suspect call on every
    # platform — all three slip in runs, long reads just far more — so it is
    # muted here too rather than letting an undeclared nanopore run read
    # `mixed` on its own error mode. Nothing is hidden: those calls are still
    # in `positions` with `context: "homopolymer"`, counted in
    # `n_muted_homopolymer`, and a warning fires when muting removed anything.
    # Screening for a frameshift IN a homopolymer tract is the one case that
    # wants `homopolymer_filter: false`, and the warning says so.
    "unknown":  (0.05, True),
}
# Homopolymer run length at which a platform starts miscalling it.
_HETERO_HOMOPOLYMER_MIN_RUN = 4
# Shape test. Fractions above the noise floor are binned; noise decays
# monotonically, a haplotype makes a bump. A bin must beat the one below it by
# this many observations to count as a mode rather than binning jitter.
_HETERO_SHAPE_BIN = 0.05
# Coverage below which the verdict is reported with an explicit caveat. A
# heterogeneity call describes the bases the reads REACHED, and reads covering
# 3.8% of a plasmid answered `clonal` with nothing to distinguish that from a
# fully covered clonal culture (audit 2026-10-24). Not a refusal: partial
# coverage is a normal Sanger / amplicon situation and the answer is still
# useful — it just must not be read as a statement about the whole molecule.
_HETERO_LOW_COVERAGE_PCT = 50.0
_HETERO_MODE_MIN_EXCESS = 2
# A mode of one position is not a mode.
_HETERO_MODE_MIN_POSITIONS = 2


def _hetero_homopolymer_run(seq: str, pos: int, *, circular: bool) -> int:
    """Length of the homopolymer run the reference carries AT `pos`.

    1 for an isolated base, 0 for an out-of-range or ambiguous one. Walks both
    ways from `pos`, wrapping on a circular molecule (a run straddling the
    origin is still one run) and bounded by the sequence length so a
    single-base molecule cannot loop forever.
    """
    n = len(seq)
    if n == 0 or not (0 <= pos < n):
        return 0
    b = seq[pos]
    if b not in "ACGT":
        return 0
    run = 1
    i = pos
    while run < n:
        j = i - 1
        if j < 0:
            if not circular:
                break
            j = n - 1
        if seq[j] != b:
            break
        run += 1
        i = j
    i = pos
    while run < n:
        j = i + 1
        if j >= n:
            if not circular:
                break
            j = 0
        if seq[j] != b:
            break
        run += 1
        i = j
    return run


def _hetero_homopolymer_context(seq: str, pos: int, *, circular: bool,
                                min_run: int) -> int:
    """Longest homopolymer run touching `pos` or either neighbour, else 0.

    The neighbours matter: a run-length miscall reports its indel at the run's
    EDGE as often as inside it, so testing only `pos` misses half of them.
    """
    n = len(seq)
    if n == 0:
        return 0
    best = 0
    for d in (-1, 0, 1):
        p = pos + d
        if circular:
            p %= n
        elif not (0 <= p < n):
            continue
        best = max(best, _hetero_homopolymer_run(seq, p, circular=circular))
    return best if best >= min_run else 0


def _hetero_shape(fractions: "list[float]", floor: float = 0.0,
                  max_fraction: "float | None" = None) -> dict:
    """Is this distribution a decaying noise tail, or does it carry a MODE?

    Returns ``{n, max_fraction, bins, monotonic_decay, mode_fraction}``.

    Independent per-position error decays monotonically away from the floor.
    A real sub-population is linked — every read of the escaper carries all of
    its differences — so its positions share one fraction and stack into a bin
    that stands ABOVE the bin below it. `mode_fraction` is the centre of the
    lowest such bin, or None when the distribution just decays.

    **`fractions` must include the calls BELOW the noise floor**, because they
    are the baseline the mode is judged against. Binning only the above-floor
    calls makes the first bin empty by construction, so anything just above
    the floor looks like a mode standing over nothing — which made a clonal
    nanopore pile read `mixed` on its own substitution noise. Conversely,
    discarding the sub-floor tail loses the decay that tells eight escaper
    mutations sharing one fraction apart from a noise skirt.

    A mode is only honoured at or above `floor`: below it, a bump is noise
    structure, not a sub-population worth reporting. The EVIDENCE for a mode is
    the calls at or above the floor, not the bin they share: judging by the bin
    centre let a custom floor that falls inside a bin build a mode from calls
    all below it (floor 0.07: six calls at 0.051-0.065 reported a mode at
    0.075 and the verdict `mixed`), and drop a real one just above it (audit
    2026-09-22). A reported mode is never below the floor. `max_fraction`
    reports the VOTING maximum when one is supplied, since that is what the
    dominant test keys on.
    """
    if not fractions:
        return {"n": 0, "max_fraction": round(float(max_fraction or 0.0), 4),
                "max_observed_fraction": 0.0,
                "bins": [], "monotonic_decay": True, "mode_fraction": None}
    # The bin index with a tolerance: 0.15 / 0.05 is 2.9999999999999996 in
    # binary floating point, so a fraction ON an edge fell into the bin below.
    def _bin(f: float) -> int:
        return int(f / _HETERO_SHAPE_BIN + 1e-9)
    top = max(fractions)
    n_bins = max(1, _bin(top) + 1)
    counts = [0] * n_bins
    above = [0] * n_bins            # the members at or above the floor
    for f in fractions:
        b = min(n_bins - 1, max(0, _bin(f)))
        counts[b] += 1
        if f >= floor:
            above[b] += 1
    mode = None
    for i in range(1, n_bins):
        # A bin's centre can sit past 1.0 for the topmost bin (a fraction of
        # exactly 1.0 lands in [1.00, 1.05)), and a reported "mode_fraction"
        # above 1 is not a fraction. Clamp to the bin's own upper edge.
        centre = min(1.0, (i + 0.5) * _HETERO_SHAPE_BIN)
        if (above[i] >= _HETERO_MODE_MIN_POSITIONS
                and above[i] - counts[i - 1] >= _HETERO_MODE_MIN_EXCESS):
            mode = round(max(centre, floor), 4)
            break
    bins = [{"from": round(i * _HETERO_SHAPE_BIN, 4),
             "to": round(min(1.0, (i + 1) * _HETERO_SHAPE_BIN), 4),
             "n": counts[i]} for i in range(n_bins)]
    return {"n": len(fractions),
            # The VOTING maximum — what the dominant test keys on — alongside
            # the maximum actually present in the binned baseline. Reporting
            # only the former left `max_fraction: 0.0` sitting next to
            # populated bins, which a caller cannot reconcile.
            "max_fraction": round(float(top if max_fraction is None
                                        else max_fraction), 4),
            "max_observed_fraction": round(float(top), 4),
            "bins": bins,
            "monotonic_decay": mode is None, "mode_fraction": mode}


@_agent_endpoint("list-assembly-strategies")
def _h_list_assembly_strategies(app, payload):
    """The assembly chemistries `plan-chromosome-segments` can plan for, with
    the overlap sizes each one actually needs. Body: ``{}``.

    The sizes are the chemistry's, not a preference: Gibson's exonuclease
    chew-back works on tens of bases, yeast homologous recombination wants far
    longer homology and takes many pieces per round, and Golden Gate fuses on
    a 4 nt sticky end. They give materially different segment plans, which is
    why the strategy is a required choice rather than a default."""
    return {"ok": True, "strategies": [
        {"name": k, "label": v["label"],
         "overlap_bp": v["overlap_bp"],
         "overlap_min": v["overlap_min"], "overlap_max": v["overlap_max"],
         "junction_tm_range": ([v["tm_lo"], v["tm_hi"]]
                                if v["tm_lo"] is not None else None),
         "forbidden_enzymes": list(v["forbidden"])}
        for k, v in sorted(_SEGMENT_STRATEGIES.items())],
        "count": len(_SEGMENT_STRATEGIES)}


@_agent_endpoint("plan-chromosome-segments")
def _h_plan_chromosome_segments(app, payload):
    """Cut a long target into orderable, assemblable segments and prove the
    junctions are unambiguous — the design half of chromosome-scale work.
    Body: ``{sequence | name | id, strategy, segment_bp?, overlap_bp?,
    circular?=true, lint?=true, forbidden_enzymes?, max_segments?,
    include_sequences?=false}``.

    Give `sequence` for a small target, or `name` / `id` to read a LIBRARY
    entry — which is the usual path, because a chromosome does not fit in the
    1 MiB request body.

    **The junction analysis is the answer, not the segment list.** Boundaries
    are arithmetic; what decides whether a build works is whether every
    junction is UNIQUE. Two junctions sharing an overlap — or one being
    another's reverse complement — give an assembly that is chemically happy
    and structurally wrong: segments swap or insert inverted, and it surfaces
    after sequencing, not before. So a duplicate is an `error` and
    `ok: false`; read `n_ambiguous_junctions` before anything else.

    Each junction reports its homology length, GC, and Tm where the chemistry
    cares, plus — when the target is small enough to search exhaustively —
    whether that overlap occurs ANYWHERE ELSE in the molecule, which long
    homology arms make more dangerous rather than less. Above
    ~20 Mbp that search is skipped and `offtarget_checked: false` SAYS so,
    rather than letting "none found" mean "never looked".

    Per-segment synthesis readiness reuses the same lint a single ordered
    fragment gets. Forbidden sites come from the STRATEGY: only Golden Gate
    consults an internal Type IIS site, so flagging them for a Gibson build
    would be 281 errors per 20 kb of ordinary sequence.

    Boundaries are NUDGED, not just taken: each cut moves within `nudge_bp`
    (strategy default) to the nearest position whose junction is unused, not
    the reverse complement of one already used, and not palindromic. That is
    what makes a buildable plan possible for ordinary sequence — Golden Gate's
    4 nt leaves only 256 overhangs, so arbitrary cuts collide constantly.
    Segment lengths therefore vary around `segment_bp`, and `warnings` says
    how many moved. Pass `nudge_bp: 0` to take the arithmetic cuts exactly as
    given, which is how you see the collisions a fixed layout would have had.

    `include_sequences: true` returns each segment's bases (large — a
    2,000-segment plan is tens of MB); omit it for the plan and junction
    report alone, then fetch the segments you want to order. Read-only."""
    seq = payload.get("sequence")
    if isinstance(seq, str) and seq.strip():
        clean, berr = _sanitize_bases(seq)
        if berr:
            return ({"error": f"'sequence': {berr}"}, 400)
        target = clean
        src = "payload"
    else:
        key_id = payload.get("id")
        key_name = payload.get("name")
        if key_id is None and key_name is None:
            return ({"error": "give 'sequence', or 'name' / 'id' of a "
                              "library entry (a chromosome will not fit in "
                              "the request body)"}, 400)
        entry = None
        for e in _iter_library_readonly():
            if not isinstance(e, dict):
                continue
            if key_id is not None and str(e.get("id") or "") == str(key_id):
                entry = e
                break
            if key_name is not None and str(e.get("name") or "") == str(key_name):
                entry = e
                break
        if entry is None:
            return ({"error": f"no library entry matching "
                              f"{key_id or key_name!r}"}, 404)
        try:
            rec = _gb_text_to_record(entry.get("gb_text") or "")
        except Exception as exc:
            return ({"error": f"could not parse that entry: "
                              f"{_scrub_path(str(exc))}"}, 500)
        target = str(getattr(rec, "seq", "") or "")
        src = f"library:{entry.get('name') or entry.get('id')}"
    if not target:
        return ({"error": "the target has no sequence"}, 422)

    strategy = str(payload.get("strategy") or "").strip().lower()
    if not strategy:
        return ({"error": "missing 'strategy' — see list-assembly-strategies. "
                          "The chemistry sets the overlap size, so there is "
                          "no sensible default"}, 400)
    if strategy not in _SEGMENT_STRATEGIES:
        return ({"error": f"unknown strategy {strategy!r}; choose one of "
                          f"{sorted(_SEGMENT_STRATEGIES)}"}, 400)
    kw = {}
    for key, lo, hi in (("segment_bp", 1, 50_000_000),
                        ("overlap_bp", 1, 100_000),
                        ("max_segments", 1, 100_000),
                        ("nudge_bp", 0, 1_000_000)):
        if payload.get(key) is not None:
            v = _coerce_int(payload.get(key), name=key)
            if isinstance(v, str):
                return ({"error": v}, 400)
            if not (lo <= v <= hi):
                return ({"error": f"'{key}' {v} is outside {lo}..{hi}"}, 400)
            kw[key] = v
    forb = payload.get("forbidden_enzymes")
    if forb is not None:
        if not isinstance(forb, list):
            return ({"error": "'forbidden_enzymes' must be a list"}, 400)
        kw["forbidden_enzymes"] = [str(x) for x in forb]
    try:
        plan = _plan_chromosome_segments(
            target, strategy=strategy, circular=_payload_bool(
                payload, "circular", True),
            lint=_payload_bool(payload, "lint", True), **kw)
    except Exception as exc:
        _log.exception("agent plan-chromosome-segments: planner failed")
        return ({"error": f"planner failed: {_scrub_path(str(exc))}"}, 500)
    if not _payload_bool(payload, "include_sequences", False):
        for sg in (plan.get("segments") or []):
            sg.pop("seq", None)
        plan["sequences_omitted"] = True
    plan["source"] = src
    return plan


@_agent_endpoint("read-trace")
def _h_read_trace(app, payload):
    """Base-call a Sanger `.ab1` / `.abi` trace and return its sequence WITH
    per-base Phred quality. Body: ``{path, trim?: bool}``.

    This is the input `verify-against-reads`' ``read_quality`` exists for, and
    until now it could not be obtained over HTTP at all: that endpoint takes
    quality only as an inline array, `analyse-read-heterogeneity` accepts a
    `reads_path` but refuses anything that isn't FASTQ, and `load-file` parses
    `.ab1` happily yet drops `letter_annotations["phred_quality"]` on the
    floor. So the one trace format a Sanger user actually has was readable by
    the GUI's "Check against canvas" button and by nothing else. Feed
    ``bases`` + ``phred_quality`` straight into `verify-against-reads` to get
    the trace-quality split (`[INV-197]`): a mismatch under a low-quality
    basecall is an instrument artefact, not a mutation, and that distinction
    is the whole reason to carry quality at all.

    ``trim: true`` additionally reports ``trimmed_span`` — the first and last
    base at or above the user's `sanger_min_phred` setting — so a caller can
    cut the ragged ends the way the GUI does. The bases themselves are
    returned UNTRIMMED either way: trimming silently would change every
    coordinate in the answer.

    Read-only, and no egress — the file is read from a server-side path.
    Returns ``{ok, name, length, bases, phred_quality, mean_phred,
    min_phred, trimmed_span?}``."""
    path = _sanitize_path(payload.get("path"))
    if path is None:
        return ({"error": "missing 'path'"}, 400)
    if path.suffix.lower() not in (".ab1", ".abi"):
        return ({"error": "path must end in .ab1 or .abi"}, 400)
    if _check_agent_read_path_ancestors(path) is not None:
        _log.warning("agent read-trace: refused (ancestor symlink): %s", path)
        return ({"error": "refused: a parent directory is a symlink"}, 403)
    if not path.exists():
        return ({"error": f"no such file: {_scrub_path(str(path))}"}, 404)
    try:
        rec = _ab1_path_to_record(str(path))
    except ValueError as exc:
        return ({"error": f"could not read the trace: "
                          f"{_scrub_path(str(exc))}"}, 400)
    except OSError as exc:
        return ({"error": f"read failed: {_scrub_path(str(exc))}"}, 500)
    bases = str(getattr(rec, "seq", "") or "")
    qual = list((getattr(rec, "letter_annotations", None)
                 or {}).get("phred_quality") or [])
    out = {"ok": True,
           "name": str(getattr(rec, "id", "") or path.stem),
           "length": len(bases), "bases": bases,
           "phred_quality": [int(q) for q in qual],
           "mean_phred": (round(sum(qual) / len(qual), 1) if qual else None),
           "min_phred": (min(qual) if qual else None)}
    if _payload_bool(payload, "trim", False) and qual:
        floor = _get_setting("sanger_min_phred", 20)
        try:
            floor = int(floor)
        except (TypeError, ValueError):
            floor = 20
        # THE GUI'S trim, not a re-derived one. `_phred_trim_bounds` slides a
        # window in from each end and stops on the first whose MEAN clears
        # the floor; picking the outermost base at or above it instead let a
        # single lucky Q25 base hold 75 Q5 tail bases inside the "usable"
        # span — [15, 576] where the GUI trims to (9, 500) (audit
        # 2026-10-24). Two trims that disagree make the docstring's promise
        # ("the way the GUI does") false.
        start, end = _phred_trim_bounds(qual, min_phred=floor)
        out["trimmed_span"] = ([start, end] if end > start else None)
        out["trim_min_phred"] = floor
    return out


@_agent_endpoint("analyse-read-heterogeneity")
def _h_analyse_read_heterogeneity(app, payload):
    """Per-base ALLELE FRACTIONS from raw reads — "is this culture one thing?"

    Body: ``{reference | reference_id | reference_name,
    reads_path | reads: [str, ...], read_quality?, min_fraction?=0.01,
    min_phred?=20, max_reads?, circular?, mode?="global"}``.

    `reads_path` points at a FASTQ (`.fastq` / `.fq`); its per-base Phred
    arrays are read straight off the file, which is the normal way to call
    this. `reads` passes sequences inline instead, with optional parallel
    `read_quality` arrays — the same shape `verify-against-reads` takes.

    **Why this is not `read-consensus`.** That endpoint reads the alignments
    STORED on a plasmid, and a Plasmidsaurus consensus is one read: depth 1
    everywhere, so anything below the consensus is invisible. A heterogeneous
    population — many different mutations, none dominant — consenses to wild
    type and reads as a clean, clonal culture. Only the raw reads carry that
    signal, and only as a FRACTION: `alt_reads / depth`.

    Returns ``{ok, reference_len, n_reads, reads_source, circular, mean_depth,
    covered_bp, covered_pct, uncovered_spans, verdict, positions, thresholds,
    n_positions, n_filtered_low_quality, dropped_reads}`` where each entry of
    `positions` is ``{pos, type, ref, alt, alt_reads, low_quality_reads,
    depth, fraction, observed_fraction, mean_phred, contradicted}``, sorted
    by descending fraction. `fraction` is scored on the basecalls that
    passed `min_phred`; `observed_fraction` is what the reads showed before
    that filter, and the two differ exactly where `low_quality_reads` is
    non-zero.

    `verdict` is:
      * ``clonal`` — nothing above `min_fraction`; the reads are one sequence.
      * ``minor_variants`` — a sub-population exists but is small and focal.
      * ``mixed`` — a position at/above 25% of the reads, OR 5+ distinct
        positions carrying real sub-populations (the escaper signature).
      * ``inconclusive`` — clonal among the basecalls that passed
        `min_phred`, while a position whose every observation fell below it
        shows a SUBSTANTIAL apparent mixture (at/above `mixed_fraction`).
        These reads cannot answer the question; lower `min_phred` to have
        those calls judged. A smaller apparent fraction in poor basecalls is
        the instrument's error floor and stays `clonal` — with a warning.
      * ``no_reads`` — nothing aligned, or nothing covered.

    A verdict only ever describes the bases the reads REACHED and the
    basecalls good enough to judge; `covered_pct` and the warnings say how
    far that goes. Nothing is muted silently — every position the verdict
    could not count is still listed, with `muted_by` naming the reason
    (``homopolymer`` / ``fixed_difference`` / ``low_quality`` /
    ``noise_floor``) and a warning saying what was set aside.

    **`fraction`'s denominator is every read that COVERED the base**, including
    the ones that disagreed, so a variant inside a region only two reads reached
    cannot read as 100%. `mean_phred` is the mean basecall quality of the reads
    SUPPORTING the call; observations whose backing basecall is below
    `min_phred` are excluded from `alt_reads` and counted in
    `n_filtered_low_quality`, because at 1% every instrument's error floor
    otherwise looks like a sub-population. An observation with no quality at
    all is counted (unknown is not the same as bad).

    The thresholds that produced `verdict` are echoed in `thresholds` — they
    are conventions, not a calibrated model, and a caller re-deriving its own
    call from `positions` should be able to see exactly what these were.
    Read-only, heavy — one alignment per read."""
    ref_seq, circular, ref_err = _agent_resolve_read_reference(payload)
    if ref_err is not None:
        return ref_err
    mode = payload.get("mode", "global")
    if mode not in ("global", "local"):
        return ({"error": "'mode' must be 'global' or 'local'"}, 400)
    min_fraction = _coerce_float(
        payload.get("min_fraction", _HETERO_MIN_FRACTION_DEFAULT),
        name="min_fraction")
    if isinstance(min_fraction, str):
        return ({"error": min_fraction}, 400)
    if not (0.0 < min_fraction <= 1.0):
        return ({"error": "'min_fraction' must be in (0, 1]"}, 400)
    min_phred = _coerce_int(payload.get("min_phred", 20), name="min_phred")
    if isinstance(min_phred, str):
        return ({"error": min_phred}, 400)
    if not (0 <= min_phred <= 93):
        return ({"error": "'min_phred' must be 0-93"}, 400)
    platform = payload.get("platform", "unknown")
    if not isinstance(platform, str) or \
            platform.strip().lower() not in _HETERO_PLATFORMS:
        return ({"error": f"'platform' must be one of "
                          f"{', '.join(_HETERO_PLATFORMS)}"}, 400)
    platform = platform.strip().lower()
    _default_floor, _default_hp = _HETERO_PLATFORM_PROFILE[platform]
    noise_floor = payload.get("noise_floor")
    if noise_floor is None:
        noise_floor = _default_floor
    else:
        noise_floor = _coerce_float(noise_floor, name="noise_floor")
        if isinstance(noise_floor, str):
            return ({"error": noise_floor}, 400)
        if not (0.0 <= noise_floor <= 1.0):
            return ({"error": "'noise_floor' must be in [0, 1]"}, 400)
    hp_filter = payload.get("homopolymer_filter")
    if hp_filter is None:
        hp_filter = _default_hp
    else:
        hp_filter = _coerce_bool(hp_filter, name="homopolymer_filter")
        if isinstance(hp_filter, str):
            return ({"error": hp_filter}, 400)
    hp_min_run = _coerce_int(
        payload.get("homopolymer_min_run", _HETERO_HOMOPOLYMER_MIN_RUN),
        name="homopolymer_min_run")
    if isinstance(hp_min_run, str):
        return ({"error": hp_min_run}, 400)
    if not (2 <= hp_min_run <= 50):
        return ({"error": "'homopolymer_min_run' must be 2-50"}, 400)
    max_reads = _coerce_int(payload.get("max_reads", _HETERO_READS_MAX),
                            name="max_reads")
    if isinstance(max_reads, str):
        return ({"error": max_reads}, 400)
    if not (1 <= max_reads <= _HETERO_READS_MAX):
        return ({"error": f"'max_reads' must be 1-{_HETERO_READS_MAX}"}, 400)
    # Work budget — see `_HETERO_WORK_BUDGET_BP`. Applied here so it bounds
    # BOTH read sources, and only ever downwards.
    budget_reads = max(1, _HETERO_WORK_BUDGET_BP // max(1, len(ref_seq)))
    # WHICH limit is the binding one. Whether it actually CAPPED anything is a
    # different question, answered once the read count is known: reporting
    # `capped_by: "max_reads"` merely because the caller passed the parameter
    # told them their fractions came from a truncated set when every read they
    # supplied had been used (audit 2026-09-22).
    # The default `max_reads` caps too: 450 inline reads at the default 400
    # reported `capped_by: None` beside a warning that 50 were left out.
    cap_source = "max_reads"
    if budget_reads < max_reads:
        max_reads = budget_reads
        cap_source = "work_budget"

    # ── Reads: a FASTQ on disk, or inline sequences ──────────────────
    reads_path = payload.get("reads_path")
    inline = payload.get("reads")
    if reads_path is not None and inline is not None:
        return ({"error": "pass 'reads_path' OR 'reads', not both"}, 400)
    seqs: "list[str]" = []
    quals: "list" = []
    dropped: "list[dict]" = []
    fastq_count_note = ""
    if reads_path is not None:
        p = _sanitize_path(reads_path)
        if p is None:
            return ({"error": "'reads_path' is not a usable path"}, 400)
        if not p.exists():
            return ({"error": f"no such file: {_scrub_path(str(p))}"}, 404)
        if p.suffix.lower() not in (".fastq", ".fq"):
            return ({"error": f"'reads_path' must be .fastq / .fq "
                              f"(got {p.suffix or 'no extension'!r}). Per-base "
                              f"quality is what separates a real 1% variant "
                              f"from the instrument's error floor, and only "
                              f"FASTQ carries it."}, 400)
        try:
            recs = _fastq_path_to_records(str(p), max_reads=max_reads)
        except ValueError as exc:
            return ({"error": f"could not read FASTQ: "
                              f"{_scrub_path(str(exc))}"}, 400)
        except OSError as exc:
            return ({"error": f"could not read FASTQ: "
                              f"{_scrub_path(str(exc))}"}, 500)
        source = "fastq"
        for i, rec in enumerate(recs[:max_reads]):
            rs, e = _sanitize_bases(str(getattr(rec, "seq", "") or ""))
            if e or not rs:
                dropped.append({"index": i, "reason": e or "empty"})
                continue
            if len(rs) > _PAIRWISE_MAX_LEN:
                dropped.append({"index": i, "reason": "over length cap"})
                continue
            seqs.append(rs)
            q = (getattr(rec, "letter_annotations", {}) or {}).get(
                "phred_quality")
            quals.append([int(v) for v in q] if q else None)
        n_available = len(recs)
        if n_available >= max_reads:
            # The loader stops AT `max_reads`, so a file of 1,500 reads and
            # one of 400 both came back as 400: the truncation was silent,
            # and every fraction below changes with it. Count the rest.
            n_total, count_err = _fastq_count_reads(str(p))
            n_available = max(n_available, n_total)
            if count_err:
                fastq_count_note = (
                    f"the FASTQ could not be read past read {n_total:,} "
                    f"({_scrub_path(count_err)}); the reads used come from "
                    f"before that point")
    else:
        if not isinstance(inline, list) or not inline:
            return ({"error": "provide 'reads_path' (a FASTQ) or 'reads' "
                              "(a non-empty list of sequences)"}, 400)
        source = "inline"
        rq = payload.get("read_quality")
        if rq is not None:
            if not isinstance(rq, list):
                return ({"error": "'read_quality' must be a list parallel to "
                                  "'reads' (null for a read with no quality)"},
                        400)
            if len(rq) != len(inline):
                return ({"error": f"'read_quality' has {len(rq)} entries for "
                                  f"{len(inline)} reads — they must be "
                                  f"parallel"}, 400)
        for i, r in enumerate(inline[:max_reads]):
            rs, e = _sanitize_bases(r if isinstance(r, str) else "")
            if e or not rs:
                return ({"error": f"reads[{i}] rejected: {e or 'empty'}"}, 400)
            if len(rs) > _PAIRWISE_MAX_LEN:
                return ({"error": f"reads[{i}] exceeds "
                                  f"{_PAIRWISE_MAX_LEN:,} bp"}, 413)
            seqs.append(rs)
        # THE shared validator, against the reads that will actually be
        # aligned — `rq` parallels the full `inline` list, so it is sliced to
        # the ones `max_reads` kept.
        quals, _rq_err = _agent_parse_read_quality(
            rq[:len(seqs)] if isinstance(rq, list) else None, seqs)
        if _rq_err is not None:
            return ({"error": _rq_err}, 400)
        n_available = len(inline)

    thresholds = {"min_fraction": min_fraction, "min_phred": min_phred,
                  "mixed_fraction": _HETERO_MIXED_FRACTION,
                  "platform": platform, "noise_floor": noise_floor,
                  "homopolymer_filter": hp_filter,
                  "homopolymer_min_run": hp_min_run,
                  "shape_bin": _HETERO_SHAPE_BIN}
    hetero_warnings: "list[str]" = []
    if n_available > max_reads:
        hetero_warnings.append(
            f"{n_available} reads available but only {max_reads} were used"
            + (f" — the {_HETERO_WORK_BUDGET_BP:,} bp-read work budget allows "
               f"{max_reads} against a {len(ref_seq):,} bp reference. Every "
               f"fraction below is computed from those {max_reads} reads."
               if cap_source == "work_budget"
               else f" ('max_reads'). Every fraction below is computed from "
                    f"those {max_reads} reads."))
    if fastq_count_note:
        hetero_warnings.append(fastq_count_note)
    if dropped:
        hetero_warnings.append(f"{len(dropped)} read(s) were unusable and "
                               f"excluded; see 'dropped_reads'")
    base = {"ok": True, "reference_len": len(ref_seq), "circular": circular,
            "reads_source": source, "reads_available": n_available,
            "max_reads": max_reads,
            # None unless reads were genuinely left out.
            "capped_by": (cap_source if n_available > max_reads else None),
            "work_budget_bp": _HETERO_WORK_BUDGET_BP,
            "warnings": hetero_warnings,
            "thresholds": thresholds,
            "dropped_reads": dropped,
            "ignored": _agent_ignored_keys(payload, {
                "reference", "reference_id", "reference_name", "reads",
                "reads_path", "read_quality", "min_fraction", "min_phred",
                "max_reads", "circular", "mode", "platform", "noise_floor",
                "homopolymer_filter", "homopolymer_min_run"})}
    if not seqs:
        return {**base, "n_reads": 0, "mean_depth": 0.0, "covered_bp": 0,
                "covered_pct": 0.0,
                "uncovered_spans": [[0, len(ref_seq)]] if ref_seq else [],
                "verdict": "no_reads", "positions": [], "n_positions": 0,
                "n_filtered_low_quality": 0, "n_no_call_observations": 0,
                "n_counted_in_verdict": 0, "n_muted_homopolymer": 0,
                "n_muted_low_quality": 0,
                "n_below_noise_floor": 0, "platform": platform,
                "distribution": _hetero_shape([])}

    # ── Align every read, then reuse the cross-read rollup ───────────
    aligned: "list[dict]" = []
    for i, rs in enumerate(seqs):
        try:
            res = _state._pick_best_rotation_hook(
                rs, ref_seq, is_circular=circular, mode=mode,
                canvas_axis="target")
        except ValueError as exc:
            return ({"error": f"reads[{i}] alignment rejected: {exc}"}, 400)
        except Exception as exc:
            _log.exception("analyse-read-heterogeneity: alignment raised")
            return ({"error": f"alignment failed: "
                              f"{_scrub_path(str(exc))}"}, 500)
        aligned.append({"result": res, "axis": "target",
                        "query_label": f"read {i + 1}"})
    # `_multi_read_summary` owns the per-bp depth sweep, the coverage and the
    # uncovered spans — the denominator of every fraction below. Reused rather
    # than re-derived: a second depth sweep that disagreed with the one
    # `read-consensus` reports would make the two endpoints contradict each
    # other about the same reads.
    roll = _state._multi_read_summary_hook(aligned, len(ref_seq),
                                           circular=circular)
    # Keyed with `_variant_group_key`, the SAME function `_multi_read_summary`
    # groups its buckets with. The rollup keys indels on their left-normalised
    # position (so one homopolymer deletion is one event, not three), and a
    # second keying scheme here missed every one of those buckets — every
    # position silently dropped for want of a depth (audit 2026-09-22).
    depth_of = {_variant_group_key(v): v
                for v in (roll.get("variants") or [])}

    # ── Quality-filtered per-position tally ──────────────────────────
    # Support is recounted HERE rather than taken from the rollup because a
    # fraction is only as meaningful as the basecalls behind it: at 1% the
    # error floor of every instrument looks like a sub-population.
    tally: dict = {}
    n_filtered = 0
    n_no_call = 0
    for i, entry in enumerate(aligned):
        res = entry["result"]
        aq = res.get("aligned_q") or ""
        at = res.get("aligned_t") or ""
        q = quals[i] if i < len(quals) else None
        if q:
            q = _phred_in_alignment_frame(q, res)
        # THIS read's extent. Gating on "some read's rollup has this key"
        # counted one read's unread remainder — a global alignment reports it
        # as a deletion — as support, whenever normalisation filed it under the
        # same key as another read's real deletion; and counting no-calls
        # before any gate tallied reference ambiguity codes (an NNK site) that
        # no read ever reached (audit 2026-09-24).
        extent = _read_extent_for(res, len(ref_seq), circular=circular)
        # ONE vote per read per event (the rollup counts the same way): the
        # two halves of an indel the rows split across bp 0 share a key, and
        # one read was tallied twice (round-2 hardening, 2026-09-25).
        seen_keys: set = set()
        for v in _state._alignment_variants_in_axis_hook(
                entry, circular=circular):
            if v.get("type") == "truncated":
                continue
            # The same gate the per-read verdict and the rollup use: an
            # insertion after the last base of a circle is at bp 0, and one
            # past either end of a linear reference is overhang ([INV-213]).
            if extent and not _pos_in_spans(
                    _variant_gate_pos(v, len(ref_seq), circular), extent):
                continue
            key = _variant_group_key(v)
            if key in seen_keys:
                continue
            seen_keys.add(key)
            # A NO-CALL IS NOT AN ALLELE. A basecaller that emits `N` is saying
            # it could not read that base, and counting it as a difference
            # turns one ordinary read with a ten-base N run into a ten-position
            # "10% sub-population" and the whole sample into `mixed`. Real
            # long-read data carries N runs routinely, so this fired on almost
            # every genuine dataset. An ambiguity code in the REFERENCE is the
            # same problem from the other side: every read then looks variant
            # against a base the reference does not actually specify.
            # Counted, not silently dropped — ambiguous coverage is a fact
            # about the data the caller should see.
            _alt = str(v.get("alt", "") or "")
            _ref = str(v.get("ref", "") or "")
            if (_alt and any(c not in "ACGT" for c in _alt)) or \
                    (_ref and any(c not in "ACGT" for c in _ref)):
                n_no_call += 1
                continue
            if key not in depth_of:
                # The rollup has no depth for it (its bucket cap, or nothing to
                # compare against) — no fraction can be formed.
                continue
            ph = None
            if q:
                try:
                    ph = _state._variant_phred_hook(v, aq, at, q)
                except Exception:
                    _log.exception("analyse-read-heterogeneity: phred lookup "
                                   "failed")
                    ph = None
            slot = tally.setdefault(key, {"n": 0, "lowq": 0, "phred_sum": 0,
                                          "phred_n": 0})
            if ph is not None and ph < min_phred:
                # MUTED, NOT DROPPED. Dropping it removed the position from
                # the answer entirely, and since the read stays in the
                # rollup's `depth` there was nothing left to form a fraction
                # from: a true 50/50 mixture basecalled at Q15 — ordinary for
                # older ONT — came back `clonal`, `positions: []`, no
                # warning. That is the false-clonal direction this endpoint
                # calls dangerous. Kept as support the verdict does not get
                # to count, the same shape `homopolymer` / `noise_floor` /
                # `fixed_difference` already use (audit 2026-10-24).
                n_filtered += 1
                slot["lowq"] += 1
                continue
            slot["n"] += 1
            if ph is not None:
                slot["phred_sum"] += ph
                slot["phred_n"] += 1

    positions: "list[dict]" = []
    for key, slot in tally.items():
        _kind, pos, _kref, alt = key
        vtype = _kind
        ref_v = depth_of[key]
        d = int(ref_v.get("depth") or 0)
        if d <= 0:
            continue
        frac = min(1.0, slot["n"] / d)
        # What the reads SHOWED, before the quality filter: the same support
        # with the sub-`min_phred` observations added back. Only used to
        # decide whether the position is worth reporting at all — every
        # threshold below still judges `frac`, so a poor basecall can never
        # manufacture a verdict.
        obs_frac = min(1.0, (slot["n"] + slot["lowq"]) / d)
        lowq_only = slot["lowq"] > 0 and slot["n"] == 0
        # Heterogeneity is about the MINOR allele: a position where EVERY
        # read carries the alt is a clone that differs from the reference,
        # not a mixture. Judging the alt fraction called a perfectly clonal
        # culture `mixed` whenever it carried one real change (audit
        # 2026-09-22). `min_fraction` still filters by the alt fraction, so
        # a fixed difference is reported — as `fixed`, outside the verdict.
        minor = min(frac, 1.0 - frac)
        fixed = frac >= 1.0 - noise_floor
        if frac < min_fraction and obs_frac < min_fraction:
            continue
        # Homopolymer context. Reported for EVERY call so a caller can see it
        # regardless of platform; it only removes a vote when the filter is on
        # AND the call is an indel, which is the error mode it describes. A
        # SUBSTITUTION inside a homopolymer is not a run-length miscall and
        # keeps its vote.
        hp_len = _hetero_homopolymer_context(ref_seq, pos, circular=circular,
                                             min_run=hp_min_run)
        is_indel = vtype != "snp"
        muted = bool(hp_filter and hp_len and is_indel)
        positions.append({
            "pos":          pos,
            "type":         vtype,
            "ref":          ref_v.get("ref", ""),
            "alt":          alt,
            "alt_reads":    slot["n"],
            "low_quality_reads": slot["lowq"],
            "depth":        d,
            "fraction":     round(frac, 4),
            "observed_fraction": round(obs_frac, 4),
            "minor_fraction": round(minor, 4),
            "fixed":        fixed,
            "contradicted": max(0, d - slot["n"] - slot["lowq"]),
            "mean_phred":   (round(slot["phred_sum"] / slot["phred_n"], 1)
                             if slot["phred_n"] else None),
            "context":      ("homopolymer" if hp_len else None),
            "homopolymer_len": hp_len or None,
            # Whether this call got a VOTE in the verdict, and if not, WHY.
            # Reported per position so "why is this mixed / not mixed" is
            # answerable from the response alone rather than by re-deriving
            # the thresholds. The homopolymer filter is checked first because
            # it is the reason a caller can turn off.
            "counted_in_verdict": bool(not muted and not fixed
                                       and not lowq_only
                                       and minor >= noise_floor),
            "muted_by": ("homopolymer" if muted
                         else "fixed_difference" if fixed
                         else "low_quality" if lowq_only
                         else "noise_floor" if minor < noise_floor
                         else None),
        })
    positions.sort(key=lambda p: (-p["fraction"], p["pos"]))

    n_pos = len(positions)
    # ── Verdict: SHAPE, not count ────────────────────────────────────
    # Only calls that earned a vote are judged. `mixed` needs either one
    # substantial sub-population (a position at/above `mixed_fraction`) or a
    # MODE in the distribution — a bin standing above the one below it, which
    # is what a linked haplotype looks like and what independent per-position
    # error does not. A long decaying tail of low-fraction calls is platform
    # noise no matter how many entries it has.
    voting = [p for p in positions if p["counted_in_verdict"]]
    # The shape baseline is every call the platform filter did NOT mute —
    # including the sub-floor tail, which is what makes a decay recognisable
    # as a decay. Homopolymer-muted calls are left out: they are the
    # instrument's error mode, and letting them pad the low bins would mask a
    # real cluster sitting just above them.
    shape = _hetero_shape(
        [p["minor_fraction"] for p in positions
         if p["muted_by"] not in ("homopolymer", "fixed_difference",
                                  "low_quality")],
        noise_floor,
        max_fraction=max((p["minor_fraction"] for p in voting), default=0.0))
    n_fixed = sum(1 for p in positions if p["muted_by"] == "fixed_difference")
    if n_fixed:
        hetero_warnings.append(
            f"{n_fixed} position(s) differ from the reference in (nearly) "
            f"every read — the culture is uniform there, but it is NOT the "
            f"reference sequence. They are listed with fixed=true and do not "
            f"count as heterogeneity.")
    if roll.get("truncated"):
        hetero_warnings.append(
            "the per-variant table hit its cap — variants first seen after "
            "that point were not tallied, so this answer may be incomplete")
    n_muted_hp = sum(1 for p in positions if p["muted_by"] == "homopolymer")
    n_below_floor = sum(1 for p in positions
                        if p["muted_by"] == "noise_floor")
    n_muted_lowq = sum(1 for p in positions if p["muted_by"] == "low_quality")
    _covered_bp_pre = int(roll.get("covered_bp") or 0)
    if not _covered_bp_pre:
        # `clonal` means "the reads are one sequence". With nothing covered
        # there are no reads to say that about: three all-N reads aligned and
        # then reported `clonal` at `covered_bp: 0` with no warning, which
        # reads as a clean result (audit 2026-10-24). Same answer the
        # endpoint already gives when nothing aligns at all.
        verdict = "no_reads"
    elif not voting and any(
            p["muted_by"] == "low_quality"
            and min(p["observed_fraction"],
                    1.0 - p["observed_fraction"]) >= _HETERO_MIXED_FRACTION
            for p in positions):
        # Clonal among the basecalls good enough to judge, while a position
        # nothing could be read at looks like a SUBSTANTIAL mixture. `clonal`
        # is the one answer this must not give there: 10 of 20 reads calling
        # the same alternate base is not a Q15 error floor producing the same
        # miscall ten times, it is a sub-population whose reads are
        # individually unreliable and collectively conclusive. Reported as its
        # own verdict rather than scored, because the honest statement is that
        # these reads cannot answer the question — not a fraction derived from
        # basecalls the caller's own threshold rejected (audit 2026-10-24).
        #
        # The bar is `_HETERO_MIXED_FRACTION`, the endpoint's own definition
        # of a substantial sub-population — NOT `min_fraction`, which is the
        # REPORTING floor. At `min_fraction` this fired on a 10% apparent alt
        # in Q5 basecalls, which is exactly the instrument error floor the
        # quality filter exists to remove: 10 reads of 100 at a ~32% per-base
        # error rate. Below this bar the long-standing behaviour stands (the
        # filter removes it, the verdict is `clonal`) — but no longer in
        # silence: the warning below names every filtered observation.
        verdict = "inconclusive"
    elif not voting:
        verdict = "clonal"
    elif (shape["max_fraction"] >= _HETERO_MIXED_FRACTION
            or shape["mode_fraction"] is not None):
        verdict = "mixed"
    else:
        verdict = "minor_variants"

    # Muting is never silent: it is the one thing that can turn a genuinely
    # mixed sample into `clonal`, and a frameshift escaper in a polyA tract is
    # exactly the case that lives in a homopolymer.
    if n_muted_hp:
        hetero_warnings.append(
            f"{n_muted_hp} indel call(s) inside a homopolymer run were "
            f"reported but NOT counted towards the verdict — every platform "
            f"miscalls run length, long reads most of all. They are in "
            f"`positions` with context 'homopolymer'. If you are screening "
            f"for a frameshift INSIDE a homopolymer tract, re-run with "
            f"homopolymer_filter: false.")
    # The noise floor is the other way a real sub-population can vanish, and
    # it fails in the DANGEROUS direction: a false `mixed` costs a re-screen,
    # a false `clonal` lets an escaper through. So whenever the floor removed
    # something and the answer was not `mixed`, say what the biggest excluded
    # call was — that is the number that tells a caller whether anything
    # worth looking at was dropped.
    # Quality filtering is the third way a real sub-population can vanish,
    # and the only one that can remove ALL support for a position: those
    # reads stay in the rollup's `depth`, so nothing is left to form a
    # fraction from and the position used to disappear outright.
    if n_filtered and verdict != "mixed":
        _lowq_top = max((p["observed_fraction"] for p in positions
                         if p["muted_by"] == "low_quality"), default=0.0)
        hetero_warnings.append(
            f"{n_filtered} observation(s) were basecalled below Q{min_phred} "
            f"and did not count towards the verdict"
            + (f" — {n_muted_lowq} position(s) are reported with "
               f"muted_by 'low_quality' and NO usable support at all, the "
               f"largest showing {_lowq_top:g} of its reads. The verdict "
               f"below is what the reads that passed the quality filter say, "
               f"not what the sample is."
               if n_muted_lowq else
               ". Their positions are still reported, scored on the reads "
               "that passed.")
            + " If the run is genuinely low-quality, re-run with a lower "
              "min_phred to see those calls judged.")
    if not _covered_bp_pre:
        hetero_warnings.append(
            "no read covered any base of the reference — there is nothing to "
            "judge, so this is 'no_reads' rather than 'clonal'")
    elif roll.get("covered_pct", 0.0) < _HETERO_LOW_COVERAGE_PCT:
        hetero_warnings.append(
            f"the reads cover only {roll.get('covered_pct', 0.0):g}% of the "
            f"reference — this verdict says nothing about the "
            f"{100.0 - float(roll.get('covered_pct', 0.0)):g}% no read "
            f"reached; see 'uncovered_spans'")
    if n_below_floor and verdict != "mixed":
        _top_cut = max((p["fraction"] for p in positions
                        if p["muted_by"] == "noise_floor"), default=0.0)
        hetero_warnings.append(
            f"{n_below_floor} call(s) were reported but fell below the "
            f"{noise_floor:g} noise floor for platform '{platform}' and did "
            f"not count towards the verdict — the highest was {_top_cut:g}. "
            f"If this is short-read data, pass platform: \"illumina\" (floor "
            f"{_HETERO_PLATFORM_PROFILE['illumina'][0]:g}) or set "
            f"noise_floor explicitly.")
    # The nanopore signature, measured rather than assumed: if most calls are
    # indels sitting in homopolymers, this is long-read data and the caller
    # should say so — the platform profile changes the noise floor, and an
    # undeclared run gets judged against a floor built for short reads.
    if platform == "unknown" and n_pos >= 20:
        _sig = sum(1 for p in positions
                   if p["type"] != "snp" and p["context"] == "homopolymer")
        if _sig >= 0.5 * n_pos:
            hetero_warnings.append(
                f"{_sig * 100 // n_pos}% of the calls are indels inside "
                f"homopolymers — the signature of long-read data. Pass "
                f"platform: \"ont\" so the noise floor matches the "
                f"instrument; judged as 'unknown' this verdict may overstate "
                f"heterogeneity.")

    total_bp = int(roll.get("total_bp") or len(ref_seq))
    covered_bp = int(roll.get("covered_bp") or 0)
    _log_event("analyse.heterogeneity", n_reads=len(seqs), verdict=verdict,
               n_positions=n_pos, source=source, via="agent")
    return {**base, "n_reads": len(seqs),
            "mean_depth": roll.get("mean_depth", 0.0),
            "max_depth": roll.get("max_depth", 0),
            "covered_bp": covered_bp,
            "covered_pct": roll.get("covered_pct", 0.0),
            "uncovered_spans": roll.get("uncovered_spans") or [],
            "total_bp": total_bp,
            "verdict": verdict, "positions": positions, "n_positions": n_pos,
            "n_filtered_low_quality": n_filtered,
            "n_no_call_observations": n_no_call,
            # The verdict's working, so it can be checked rather than trusted.
            "n_counted_in_verdict": len(voting),
            "n_muted_homopolymer": n_muted_hp,
            "n_muted_low_quality": n_muted_lowq,
            "n_below_noise_floor": n_below_floor,
            "distribution": shape,
            "platform": platform}


@_agent_endpoint("align-plasmidsaurus-zip")
def _h_align_plasmidsaurus_zip(app, payload):
    """Align a Plasmidsaurus zip member against a library plasmid.
    Body: ``{path, member, target_id?, target_name?, mode?, circular?}``.

    Either `target_id` (library entry id) or `target_name` is
    required. `mode` is ``global`` (default) or ``local``.
    `circular` defaults to the target's topology annotation;
    passing it explicitly overrides the auto-detect.

    Runs the same pipeline `_align_worker` uses in the UI:
    extract the `.gbk` member from the zip, parse it as a
    SeqRecord, find the circular alignment offset against the
    target via `_find_circular_alignment_offset`, run
    `_pairwise_align`. Returns the alignment result plus the
    rotation offset so the agent can map matches back to the
    target's original coordinates.

    Read-only — does not register an overlay in the UI or persist
    anything. The library is consulted to resolve the target only.
    """
    raw_path = payload.get("path")
    if not isinstance(raw_path, str) or not raw_path:
        return ({"error": "missing 'path'"}, 400)
    member = payload.get("member")
    if not isinstance(member, str) or not member:
        return ({"error": "missing 'member' (zip member filename)"}, 400)
    target_id_raw = payload.get("target_id")
    target_name_raw = payload.get("target_name")
    target_id = (_sanitize_label(target_id_raw, max_len=200)
                 if isinstance(target_id_raw, str) else "")
    target_name = (_sanitize_label(target_name_raw, max_len=200)
                   if isinstance(target_name_raw, str) else "")
    if not target_id and not target_name:
        return ({"error": "missing 'target_id' or 'target_name'"}, 400)
    mode = payload.get("mode", "global")
    if mode not in ("global", "local"):
        return ({"error": "'mode' must be 'global' or 'local'"}, 400)
    path = _sanitize_path(raw_path)
    if path is None:
        return ({"error": "could not sanitize 'path'"}, 400)
    # Sweep #26 (2026-05-23): defense-in-depth ancestor symlink walk
    # (see `_h_list_plasmidsaurus_members` rationale).
    anc_err = _check_agent_read_path_ancestors(path)
    if anc_err is not None:
        _log.warning("agent align-plasmidsaurus-zip: %s", anc_err)
        return ({"error": "zip rejected (see splicecraft log)"}, 400)
    # Sweep #25 (2026-05-23): collapse path errors to a uniform 400
    # (see `_h_list_plasmidsaurus_members` rationale).
    ok, reason = _safe_file_size_check(
        path, _PLASMIDSAURUS_ZIP_MAX_BYTES, "Plasmidsaurus zip",
    )
    if not ok:
        _log.warning("agent align-plasmidsaurus-zip: rejected (%s): %s",
                     reason or "unsafe", path)
        return ({"error": "zip rejected (see splicecraft log)"}, 400)
    # Resolve the target in the active library. Cross-collection
    # search isn't this endpoint's job — agents should
    # `set-active-collection` first when the target lives elsewhere.
    # Sweep #25: id-then-name helpers avoid the per-call full-library
    # deepcopy. id takes precedence (matches pre-sweep semantics —
    # `target_id` was checked first on each iteration).
    target_entry: "dict | None" = None
    if target_id:
        target_entry = _find_library_entry_by_id(target_id)
    if target_entry is None and target_name:
        target_entry = _find_library_entry_by_name(target_name)
    if target_entry is None:
        descriptor = (f"id={target_id!r}" if target_id
                      else f"name={target_name!r}")
        return ({"error": f"no library entry matching {descriptor}"},
                404)
    # Sweep #26 (2026-05-23): capture the resolved id so the post-
    # alignment re-check can detect a concurrent library mutation
    # (target deleted/renamed mid-flight). The alignment itself runs
    # against the snapshot we extracted above, but the result's
    # `target_name` would otherwise reflect the pre-rename name with
    # no way for the agent to detect the drift.
    resolved_target_id = target_entry.get("id") or ""
    # The LIBRARY DISPLAY name as resolved, which is what a rename changes.
    # `target_record.name` is the GenBank LOCUS form of it — spaces become
    # underscores ([INV-98]) — so comparing the two reported a rename on
    # every entry whose name holds a space: `_target_renamed_to: "Test
    # plasmid v2"` when nothing had been renamed (audit 2026-10-24).
    resolved_target_name = target_entry.get("name") or ""
    gb_text_target = target_entry.get("gb_text") or ""
    if not gb_text_target:
        return ({"error": "target entry has no gb_text"}, 422)
    try:
        target_record = _gb_text_to_record(gb_text_target)
    except Exception as exc:
        # Sweep #27: scrub exception text on all three parse paths.
        _log.warning("agent align-plasmidsaurus: target parse failed (%s)",
                      exc)
        return ({"error": f"target parse failed: {_scrub_path(str(exc))}"},
                500)
    # Extract + parse the zip member.
    try:
        gb_text_query = _extract_gbk_member(path, member)
    except ValueError as exc:
        _log.warning("agent align-plasmidsaurus: extract failed (%s)", exc)
        return ({"error": "could not extract member (see splicecraft log)"},
                422)
    except Exception as exc:
        _log.exception("agent align-plasmidsaurus-zip: extract failed")
        return ({"error": "extract failed (see splicecraft log)",
                 "type":  type(exc).__name__}, 500)
    try:
        query_record = _gb_text_to_record(gb_text_query)
    except Exception as exc:
        _log.warning("agent align-plasmidsaurus: query parse failed (%s)",
                      exc)
        return ({"error": f"query parse failed: {_scrub_path(str(exc))}"},
                422)
    query_seq = str(query_record.seq)
    target_seq = str(target_record.seq)
    if not query_seq or not target_seq:
        return ({"error": "query or target sequence is empty"}, 422)
    # Length-cap before kicking off the C-loop alignment. Even though
    # `_pairwise_align` enforces the same cap, surfacing it as 413
    # here gives a clearer error than a generic "rejected" downstream.
    if len(query_seq) > _PAIRWISE_MAX_LEN:
        return ({"error": f"query exceeds {_PAIRWISE_MAX_LEN:,} bp"},
                413)
    if len(target_seq) > _PAIRWISE_MAX_LEN:
        return ({"error": f"target exceeds {_PAIRWISE_MAX_LEN:,} bp"},
                413)
    # Circular rotation: same auto-detect as `diff-plasmid`.
    is_circular = _payload_bool(payload, "circular",
                                _record_is_circular(target_record))
    # INV-72 (2026-05-25): use the same picker the UI uses. Pre-sweep
    # this endpoint ran bare `_pairwise_align` after a single
    # `_find_circular_alignment_offset` call — agents missed the
    # RC-orientation + multi-rotation best-of-N pick that `_align_worker`
    # gained in `[INV-71]`. canvas_axis defaults to "target" (matches
    # the UI: the read is the query, the library entry is the target).
    try:
        result = _state._pick_best_rotation_hook(
            query_seq, target_seq,
            is_circular=is_circular,
            mode=mode, canvas_axis="target",
        )
    except ValueError as exc:
        return ({"error": f"alignment rejected: {exc}"}, 400)
    except Exception as exc:
        _log.exception("align-plasmidsaurus-zip: pick_best_rotation raised")
        return ({"error": f"alignment failed: {_scrub_path(str(exc))}"}, 500)
    # Sweep #26 (2026-05-23): post-alignment drift check. If the
    # target entry was deleted between resolve and alignment
    # completion (multi-second CPU-bound `_pairwise_align`), surface
    # 410 Gone — the alignment result is technically valid but the
    # named target no longer exists, so any agent follow-up against
    # it (set-active, load-entry) would 404.
    if resolved_target_id:
        current = _find_library_entry_by_id(resolved_target_id)
        if current is None:
            return ({"error": (
                "target deleted mid-flight; alignment ran against "
                "the resolved snapshot but the library entry is gone"
            ), "target_id": resolved_target_id}, 410)
        # If rename happened, the result still ships, but flag the
        # drift in the payload so the agent's follow-ups can use the
        # current name.
        current_name = current.get("name") or ""
        if current_name and current_name != resolved_target_name:
            result = dict(result)
            result["_target_renamed_to"] = current_name
    picked = result.get("picked_rotation", "none")
    target_rotation = int(result.get("target_rotation") or 0)
    query_rotation = int(result.get("query_rotation") or 0)
    _log_event(
        "alignment.agent",
        path=str(path), member=member,
        target=target_record.name or target_record.id or "",
        identity_pct=round(float(result.get("identity_pct") or 0), 1),
        picked_rotation=picked,
        query_rotation=query_rotation,
        target_rotation=target_rotation,
        query_rc=bool(result.get("query_rc", False)),
        mode=mode,
    )
    return {
        "ok":              True,
        "path":            str(path),
        "member":          member,
        "query_name":      query_record.name or query_record.id or "",
        "target_id":       target_entry.get("id") or "",
        # The library's own display name, not the LOCUS form of it: a caller
        # that feeds this back as `target_name` must get a hit, and
        # "Test_plasmid_v2" does not resolve "Test plasmid v2".
        "target_name":     (resolved_target_name
                            or target_record.name
                            or target_record.id or ""),
        "circular":        is_circular,
        # Back-compat: `rotation_offset` mirrors `target_rotation`
        # (the legacy single-rotation API only ever rotated the target).
        # New `picked_rotation` / `query_rotation` / `query_rc` fields
        # carry the full picker decision so agents can replicate the
        # alignment.
        "rotation_offset": target_rotation,
        "picked_rotation": picked,
        "query_rotation":  query_rotation,
        "target_rotation": target_rotation,
        "query_rc":        bool(result.get("query_rc", False)),
        "result":          result,
    }


@_agent_endpoint("blast")
def _h_blast(app, payload):
    """In-process BLASTN / BLASTP against the user's plasmid
    collections. Body: ``{query, program?, collections?, max_hits?,
    six_frame?, backend?}``. ``program`` is auto-detected from the
    query alphabet when omitted; ``collections`` defaults to all
    collections; ``max_hits`` defaults to 25 (capped at 500);
    ``six_frame`` enables BLASTP six-frame ORF indexing (off by
    default); ``backend`` is ``auto`` / ``pyhmmer`` / ``pure``.

    Snag #18: the in-process DB is built from the chosen collections, so
    a large WHOLE library can exceed the DB build cap and 400. Pass
    ``collections`` to scope the DB to just the collection(s) you're
    searching — that both avoids the cap and speeds the build.

    Read-only — never touches the loaded record or any saved file.
    Hits are returned as a list of dicts (subject name + collection,
    coords, score, identity %, alignment fragments)."""
    raw_query = payload.get("query")
    if not raw_query or not isinstance(raw_query, str):
        return ({"error": "missing or non-string 'query'"}, 400)
    program_hint = str(payload.get("program") or "").lower()
    if program_hint and program_hint not in ("blastn", "blastp"):
        return ({"error": "'program' must be 'blastn' or 'blastp'"}, 400)
    program, cleaned = _state._detect_query_program_hook(raw_query, program_hint)
    if not cleaned:
        return ({"error": "query is empty after sanitisation"}, 400)

    # Validate collections list — must be a JSON array of strings,
    # capped at a sane size so a malicious payload can't make us scan
    # 10,000 names.
    coll_raw = payload.get("collections")
    coll_names: "list[str] | None" = None
    if coll_raw is not None:
        if not isinstance(coll_raw, list):
            return ({"error": "'collections' must be a list of names"}, 400)
        if len(coll_raw) > 100:
            return ({"error": "'collections' too long (max 100)"}, 400)
        coll_names = []
        for n in coll_raw:
            norm = _normalize_collection_name(n)
            if norm is None:
                return ({"error":
                          f"invalid collection name in list: {n!r}"}, 400)
            coll_names.append(norm)

    max_hits = _coerce_int(payload.get("max_hits", 25),
                             name="max_hits")
    if isinstance(max_hits, str):
        return ({"error": max_hits}, 400)
    max_hits = max(1, min(max_hits, 500))

    six_frame = _payload_bool(payload, "six_frame", False)
    backend = str(payload.get("backend") or "auto").lower()
    if backend not in ("auto", "pyhmmer", "pure"):
        return ({"error": "'backend' must be 'auto' / 'pyhmmer' / 'pure'"},
                400)

    try:
        db = _state._blast_get_db_hook(program, coll_names, six_frame=six_frame)
        hits = _state._blast_search_hook(cleaned, db, max_hits=max_hits, backend=backend)
    except Exception as exc:
        _log.exception("agent-api blast failed")
        return ({"error": f"blast failed: {exc}",
                 "type": type(exc).__name__}, 500)

    return {
        "ok":           True,
        "program":      program,
        "backend":      backend,
        "query_length": len(cleaned),
        "n_hits":       len(hits),
        "hits":         hits,
    }


@_agent_endpoint("hmmscan")
def _h_hmmscan(app, payload):
    """Scan a query AA sequence against a HMMER 3 profile DB. Body:
    ``{query, hmm_path, max_hits?}``. ``hmm_path`` must point at a
    readable .hmm / .h3m / .h3p file on the server filesystem; the
    file is read lazily so Pfam-scale DBs don't pre-fetch into RAM.
    Returns hits in the same shape as ``blast``.

    Path safety (audit sweep #4 2026-05-15): `hmm_path` is routed
    through `_safe_file_size_check` (2 GB cap, symlink rejection,
    `S_ISREG` check) before opening — without this an agent caller
    could pass `/dev/zero` or a symlink to it and DoS the worker
    via `pyhmmer.HMMFile`'s streaming read."""
    raw_query = payload.get("query")
    if not raw_query or not isinstance(raw_query, str):
        return ({"error": "missing or non-string 'query'"}, 400)
    hmm_path = _sanitize_path(payload.get("hmm_path"))
    if hmm_path is None:
        return ({"error": "missing 'hmm_path'"}, 400)
    # Sweep #11 (2026-05-20): collapse "file-not-acceptable" responses
    # to a generic 400 so an unauthenticated caller can't probe
    # filesystem state via the error differential (pre-fix the
    # responses for "not found" / "not a regular file" / "too large"
    # were distinguishable, letting a local attacker enumerate which
    # paths exist + what kind). The detail still lands in the log
    # for the SpliceCraft user's own diagnostic bundle.
    _HMMSCAN_HMM_MAX_BYTES = 2 * 1024 * 1024 * 1024  # 2 GB
    _generic_rejection = (
        {"error": "hmm file not acceptable (see splicecraft log)"}, 400,
    )
    # Ancestor-symlink parity (audit 2026-06-30): the size/symlink check below
    # covers the target itself, but a PARENT being a symlink (Documents → /etc)
    # would still redirect the open. Same generic rejection — no probe leak.
    if _check_agent_read_path_ancestors(hmm_path) is not None:
        _log.info("hmmscan: refused path (ancestor symlink): %s", hmm_path)
        return _generic_rejection
    if not hmm_path.exists():
        _log.info("hmmscan: refused path (not found): %s", hmm_path)
        return _generic_rejection
    # Symlink + size + regular-file check. Asymmetric vs
    # `_h_load_file` which already routes through `_safe_file_size_check`;
    # without this, `pyhmmer.HMMFile(/dev/zero)` streams forever and an
    # agent caller can DoS the worker. Cap at 2 GB — real Pfam-A.hmm
    # bundles weigh in around 1.3 GB so this is generous but bounded.
    ok, reason = _safe_file_size_check(
        hmm_path, _HMMSCAN_HMM_MAX_BYTES, "hmm file",
    )
    if not ok:
        _log.info(
            "hmmscan: refused path %s — %s", hmm_path, reason,
        )
        return _generic_rejection
    max_hits = _coerce_int(payload.get("max_hits", 25),
                             name="max_hits")
    if isinstance(max_hits, str):
        return ({"error": max_hits}, 400)
    max_hits = max(1, min(max_hits, 500))
    try:
        hits = _state._hmmscan_run_hook(raw_query, str(hmm_path), max_hits=max_hits)
    except FileNotFoundError as exc:
        # Sweep #26: collapse the TOCTOU race-window 404 to a uniform
        # log-only message. The sibling `_safe_file_size_check` /
        # path-shape checks earlier in the handler already returned
        # the same opaque string; matching the wording here closes
        # the path-existence oracle that an attacker could probe
        # via "file removed between exists() and open()" races.
        _log.warning("agent hmmscan: %s", _scrub_path(str(exc)))
        return ({"error": "hmm file not acceptable (see splicecraft log)"},
                404)
    except ValueError as exc:
        return ({"error": _scrub_path(str(exc))}, 400)
    except Exception as exc:
        _log.exception("agent-api hmmscan failed")
        return ({"error": f"hmmscan failed: {_scrub_path(str(exc))}",
                 "type": type(exc).__name__}, 500)
    return {"ok": True, "n_hits": len(hits), "hits": hits}


# ── Online search (NCBI BLAST URL-API + EBI HMMER web) ─────────────────────
# Off by default. The TWO-KEY egress gate: (1) the human arms
# `allow_online_search` (Settings → "Allow agent online BLAST/HMMER" — the
# setting is DELIBERATELY absent from `_AGENT_SETTINGS_ALLOWLIST`, so an
# autonomous agent cannot flip it on itself), AND (2) an agent calls the
# endpoint by name. Even when armed, the engines route through the hardened
# opener (`_online_http` → `_build_hardened_url_opener`) whose egress is
# fail-closed-gated by `_state._demo_block_network_hook`, so the web demo
# (DEMO_MODE) stays offline regardless. Both are HEAVY (a remote job can
# block several minutes) and so sit in `_AGENT_HEAVY_ENDPOINTS` (hub) to
# bound concurrency. The in-process `blast` / `hmmscan` never consult the
# gate — they keep everything local.
_ONLINE_SEARCH_MAX_HITS = 100          # polite cap for a public service
_VALID_ONLINE_BLAST_PROGRAMS = frozenset(
    {"blastn", "blastp", "blastx", "tblastn", "tblastx"})


def _online_search_armed() -> bool:
    """The human half of the two-key gate: True only when the user has armed
    `allow_online_search` (Settings → "Allow agent online BLAST/HMMER", or a
    hand-edited settings.json). Read live at call time so a fresh toggle takes
    effect without a restart."""
    return bool(_get_setting("allow_online_search", False))


def _online_search_refusal():
    """Uniform 403 for a disarmed online-search call, pointing at the human-
    only arming path so the caller knows it can't self-enable."""
    return ({"error":
              "online search is disarmed — an agent may not send sequences "
              "off-box. The SpliceCraft user must enable Settings → \"Allow "
              "agent online BLAST/HMMER\" (or set allow_online_search in "
              "settings.json) first. The in-process `blast` / `hmmscan` "
              "endpoints stay available and never leave the machine."}, 403)


# ── Online reference-database lookups (Babs / agent-API) ───────────────────
# A SEPARATE egress gate from `allow_online_search` above: these lookups send
# only a short QUERY STRING to public databases (FPbase, UniProt, Europe PMC,
# NCBI, Wikipedia, patents, the web) — never the user's sequence. Armed by the
# human-only `allow_online_lookups` setting (NOT in `_AGENT_SETTINGS_ALLOWLIST`,
# so an autonomous agent can't self-arm). Read-only, but egress → arm-required.
def _online_lookups_armed() -> bool:
    """True only when the user has armed `allow_online_lookups` (Settings →
    "Allow Babs online database lookups", or a hand-edited settings.json).
    Read live so a fresh toggle takes effect without a restart."""
    return bool(_get_setting("allow_online_lookups", False))


def _online_lookups_refusal():
    """Uniform 403 for a disarmed online-lookup call, telling the caller the
    human-only path to arm it (so Babs can relay it to the user)."""
    return ({"error":
              "online lookups are disarmed — Babs may not query external "
              "databases. The SpliceCraft user must enable Settings → \"Allow "
              "Babs online database lookups\" (or set allow_online_lookups in "
              "settings.json) first. Only a short query string is ever sent; "
              "your sequences never leave the machine."}, 403)


def _validate_lookup_payload(payload, cap):
    """Validate the shared ``{query, max_hits?}`` body. Returns
    ``(query, max_hits, None)`` on success or ``(None, 0, (err, status))`` so a
    caller can ``if err: return err``. `cap` bounds max_hits per service."""
    q = payload.get("query")
    if not isinstance(q, str) or not q.strip():
        return None, 0, ({"error": "missing or non-string 'query'"}, 400)
    q = q.strip()
    if len(q) > _ONLINE_LOOKUP_QUERY_MAX:
        return None, 0, ({"error":
                          f"'query' too long (max "
                          f"{_ONLINE_LOOKUP_QUERY_MAX} chars)"}, 400)
    n = _coerce_int(payload.get("max_hits", 10), name="max_hits")
    if isinstance(n, str):
        return None, 0, ({"error": n}, 400)
    return q, max(1, min(n, cap)), None


def _online_lookup_error(exc, label):
    """Map an engine exception to an agent-API error tuple. Network / upstream
    failures (RuntimeError, incl. the rate-limit hints) → 502; anything else is
    logged and 500'd. Paths scrubbed either way."""
    if isinstance(exc, RuntimeError):
        return ({"error": f"{label} lookup failed: {_scrub_path(str(exc))}"}, 502)
    _log.exception("agent-api %s failed", label)
    return ({"error": f"{label} lookup failed: {_scrub_path(str(exc))}",
             "type": type(exc).__name__}, 500)


@_agent_endpoint("blast-online")
def _h_blast_online(app, payload):
    """Remote NCBI BLAST via the public URL API. Body:
    ``{query, program?, database?, max_hits?}``.

    EGRESS WARNING: this SHIPS your query sequence to NCBI's servers
    (unlike the in-process `blast`, which never leaves the box). Refused
    403 unless the SpliceCraft user has armed Settings → "Allow agent
    online BLAST/HMMER" — an autonomous agent cannot enable it itself
    (the setting is not in the agent allowlist).

    ``program`` is one of blastn / blastp / blastx / tblastn / tblastx
    (auto-detected as blastn or blastp from the query alphabet when
    omitted; the translated programs need an explicit ask); ``database``
    defaults to NCBI `nt` (nucleotide programs) or `nr` (protein) and
    may be any short NCBI db name; ``max_hits`` defaults to 25, capped
    at 100. Blocks until NCBI returns (up to a few minutes) or errors —
    502 on a network / server failure. Read-only; never touches the
    loaded record or any saved file. Hits: accession, description,
    identity %, e-value, bit score, query/subject coords."""
    if not _online_search_armed():
        return _online_search_refusal()
    raw_query = payload.get("query")
    if not raw_query or not isinstance(raw_query, str):
        return ({"error": "missing or non-string 'query'"}, 400)
    program_hint = str(payload.get("program") or "").lower().strip()
    if program_hint:
        if program_hint not in _VALID_ONLINE_BLAST_PROGRAMS:
            return ({"error":
                      f"'program' must be one of "
                      f"{sorted(_VALID_ONLINE_BLAST_PROGRAMS)}"}, 400)
        program = program_hint
    else:
        # Auto-detect blastn/blastp from the alphabet (the in-process
        # detector); the three translated programs need an explicit ask.
        program, _unused = _state._detect_query_program_hook(raw_query, "")
    cleaned = _online_clean_query(raw_query, program)
    if not cleaned:
        return ({"error": "query is empty after sanitisation"}, 400)
    cap = _online_max_query_len(program)
    if len(cleaned) > cap:
        return ({"error":
                  f"query is {len(cleaned):,} chars; NCBI's {program} limit "
                  f"is {cap:,} — search a shorter region"}, 413)
    database = payload.get("database")
    if database in (None, ""):
        database = _ncbi_blast_db_for(program)
    elif not isinstance(database, str):
        return ({"error": "'database' must be a string"}, 400)
    else:
        database = database.strip()
        # NCBI db NAMES (not paths): letters/digits/_.- only. No slash and no
        # ".." so a hostile `database` can't smuggle a path-ish token into the
        # outbound DATABASE param.
        if (not database or len(database) > 64 or ".." in database
                or not re.fullmatch(r"[A-Za-z0-9_.-]+", database)):
            return ({"error":
                      "'database' must be a short NCBI db name "
                      "(e.g. nt, nr, refseq_rna)"}, 400)
    max_hits = _coerce_int(payload.get("max_hits", 25), name="max_hits")
    if isinstance(max_hits, str):
        return ({"error": max_hits}, 400)
    max_hits = max(1, min(max_hits, _ONLINE_SEARCH_MAX_HITS))
    try:
        hits = _ncbi_blast_online(cleaned, program, database, max_hits)
    except RuntimeError as exc:
        # Network / NCBI-server error (timeout, rejected job, 5xx). Upstream
        # failure, not a caller bug → 502.
        return ({"error": f"NCBI BLAST failed: {_scrub_path(str(exc))}"}, 502)
    except Exception as exc:
        _log.exception("agent-api blast-online failed")
        return ({"error": f"blast-online failed: {_scrub_path(str(exc))}",
                 "type": type(exc).__name__}, 500)
    return {"ok": True, "program": program, "database": database,
            "query_length": len(cleaned), "n_hits": len(hits), "hits": hits}


@_agent_endpoint("hmmer-web")
def _h_hmmer_web(app, payload):
    """Remote hmmscan vs Pfam via the EBI HMMER web API. Body:
    ``{query, max_hits?}`` — `query` is a PROTEIN sequence.

    EGRESS WARNING: this SHIPS your protein query to EBI's servers
    (unlike the in-process `hmmscan` against a locally-downloaded Pfam
    database). Refused 403 unless the SpliceCraft user has armed
    Settings → "Allow agent online BLAST/HMMER"; an autonomous agent
    cannot enable it itself.

    ``max_hits`` defaults to 25, capped at 100. Blocks until EBI
    returns (up to a few minutes) or errors — 502 on a network / server
    failure. Read-only. Hits: Pfam accession + family name +
    description, e-value, bit score, # domains, clan."""
    if not _online_search_armed():
        return _online_search_refusal()
    raw_query = payload.get("query")
    if not raw_query or not isinstance(raw_query, str):
        return ({"error": "missing or non-string 'query'"}, 400)
    protein = _online_clean_query(raw_query, "hmmscan")
    if not protein:
        return ({"error": "query is empty after sanitisation"}, 400)
    cap = _online_max_query_len("hmmscan")
    if len(protein) > cap:
        return ({"error":
                  f"query is {len(protein):,} aa; the cap is {cap:,}"}, 413)
    max_hits = _coerce_int(payload.get("max_hits", 25), name="max_hits")
    if isinstance(max_hits, str):
        return ({"error": max_hits}, 400)
    max_hits = max(1, min(max_hits, _ONLINE_SEARCH_MAX_HITS))
    try:
        hits = _hmmer_web_hmmscan(protein, max_hits)
    except RuntimeError as exc:
        return ({"error": f"EBI HMMER failed: {_scrub_path(str(exc))}"}, 502)
    except Exception as exc:
        _log.exception("agent-api hmmer-web failed")
        return ({"error": f"hmmer-web failed: {_scrub_path(str(exc))}",
                 "type": type(exc).__name__}, 500)
    return {"ok": True, "query_length": len(protein),
            "n_hits": len(hits), "hits": hits}


@_agent_endpoint("fpbase-search")
def _h_fpbase_search(app, payload):
    """Search FPbase (fpbase.org) for FLUORESCENT PROTEINS by name. Body:
    ``{query, max_hits?}`` (`query` is a substring, e.g. "mCherry", "GFP").

    Requires the user to arm Settings → "Allow Babs online database lookups"
    (403 otherwise); only the query string is sent — never your sequence.
    Read-only. Each hit: name, spectra (ex/em maxima, quantum yield, extinction
    coefficient, brightness), oligomerization, switch type, GenBank/UniProt
    xrefs, the amino-acid sequence, and the FPbase URL."""
    if not _online_lookups_armed():
        return _online_lookups_refusal()
    query, n, err = _validate_lookup_payload(payload, _ONLINE_LOOKUP_MAX_HITS)
    if err:
        return err
    assert query is not None  # validated non-None above; narrows for the engine
    try:
        results = _fpbase_search(query, n)
    except Exception as exc:
        return _online_lookup_error(exc, "fpbase-search")
    return {"ok": True, "source": "FPbase", "query": query,
            "count": len(results), "results": results}


@_agent_endpoint("uniprot-search")
def _h_uniprot_search(app, payload):
    """Search UniProtKB for PROTEINS. Body: ``{query, max_hits?}`` (`query` is
    a UniProt query, e.g. "Cas9", "NPTII", "gene:BAR AND organism_id:3702").

    Requires arming Settings → "Allow Babs online database lookups" (403
    otherwise); only the query string leaves the box. Read-only. Each hit:
    accession, protein name, organism, the curated FUNCTION annotation,
    keywords, reviewed (Swiss-Prot) flag, and the UniProt URL."""
    if not _online_lookups_armed():
        return _online_lookups_refusal()
    query, n, err = _validate_lookup_payload(payload, _ONLINE_LOOKUP_MAX_HITS)
    if err:
        return err
    assert query is not None  # validated non-None above; narrows for the engine
    try:
        results = _uniprot_search(query, n)
    except Exception as exc:
        return _online_lookup_error(exc, "uniprot-search")
    return {"ok": True, "source": "UniProt", "query": query,
            "count": len(results), "results": results}


@_agent_endpoint("literature-search")
def _h_literature_search(app, payload):
    """Search the scientific literature via Europe PMC (PubMed + PMC +
    preprints). Body: ``{query, max_hits?}``.

    Requires arming Settings → "Allow Babs online database lookups" (403
    otherwise); only the query string leaves the box. Read-only. Each hit:
    title, authors, journal, year, DOI/PMID/PMCID, a truncated abstract,
    open-access flag, and a resolvable URL."""
    if not _online_lookups_armed():
        return _online_lookups_refusal()
    query, n, err = _validate_lookup_payload(payload, _ONLINE_LOOKUP_MAX_HITS)
    if err:
        return err
    assert query is not None  # validated non-None above; narrows for the engine
    try:
        results = _europepmc_search(query, n)
    except Exception as exc:
        return _online_lookup_error(exc, "literature-search")
    return {"ok": True, "source": "Europe PMC", "query": query,
            "count": len(results), "results": results}


@_agent_endpoint("genbank-search")
def _h_genbank_search(app, payload):
    """Search NCBI for SEQUENCE RECORDS by term. Body:
    ``{query, db?, max_hits?}`` — `db` is "nucleotide" (default) or "protein".

    Requires arming Settings → "Allow Babs online database lookups" (403
    otherwise); only the query string leaves the box. Read-only. Returns
    `total_matches` plus records (accession, title, organism, length, URL) —
    feed a hit's accession to the `fetch` endpoint to load the full record."""
    if not _online_lookups_armed():
        return _online_lookups_refusal()
    query, n, err = _validate_lookup_payload(payload, _ONLINE_LOOKUP_MAX_HITS)
    if err:
        return err
    assert query is not None  # validated non-None above; narrows for the engine
    db = str(payload.get("db") or "nucleotide").lower().strip()
    if db == "nuccore":
        db = "nucleotide"
    if db not in ("nucleotide", "protein"):
        return ({"error": "'db' must be 'nucleotide' or 'protein'"}, 400)
    try:
        results, total = _ncbi_db_search(query, db, n)
    except Exception as exc:
        return _online_lookup_error(exc, "genbank-search")
    return {"ok": True, "source": "NCBI", "db": db, "query": query,
            "total_matches": total, "count": len(results), "results": results}


@_agent_endpoint("fetch-protein")
def _h_fetch_protein(app, payload):
    """Fetch a PROTEIN record from NCBI by accession (``db=protein``).
    Body: ``{accession}``. `[INV-254]`.

    The gap this closes is visible one docstring up: ``genbank-search`` takes
    ``db: "protein"`` and tells the caller to feed a hit's accession to
    ``fetch`` — which is nucleotide-only, so a protein hit had nowhere to go,
    while ``blast`` and ``hmmscan`` both take protein queries.

    Requires arming Settings → "Allow Babs online database lookups" (403
    otherwise); only the accession leaves the box. Read-only — unlike
    ``fetch`` this loads nothing onto the canvas, because a protein is not a
    molecule the map can draw. Returns ``{accession, description, sequence,
    length}`` with `sequence` the uppercase amino-acid string; feed it
    straight to ``blast`` / ``hmmscan``, or to ``optimize-protein`` to design
    a coding sequence for it.
    """
    if not _online_lookups_armed():
        return _online_lookups_refusal()
    accession = _sanitize_accession(payload.get("accession"))
    if accession is None:
        return ({"error": "missing or invalid 'accession' "
                          "(expected [A-Za-z0-9._-]{1,32})"}, 400)
    try:
        description, sequence = fetch_protein(accession)
    except ValueError as exc:
        # NCBI answered, but not with one matching record — a caller's
        # mistake, not a transport failure.
        return ({"error": str(exc), "accession": accession}, 404)
    except Exception as exc:
        return _online_lookup_error(exc, "fetch-protein")
    return {"ok": True, "accession": accession, "description": description,
            "sequence": sequence, "length": len(sequence)}


@_agent_endpoint("taxon-search")
def _h_taxon_search(app, payload):
    """Resolve an ORGANISM NAME to an NCBI taxid. Body:
    ``{query, max_hits?}``.

    The missing half of codon-table work over HTTP: `add-codon-table`
    requires a DIGIT taxid, so "build a codon table for Saccharomyces
    cerevisiae" was not expressible without already knowing 4932. The GUI has had this since
    it shipped (`NcbiTaxonPickerModal` fires whenever the Kazusa field gets a
    non-numeric query); this is the side door to the same engine.

    Uses the cascading search `_ncbi_taxid_search_terms` builds — strictest
    term first, then auto-wildcarded partials, then a genus-typo rescue via
    the species epithet — so a slightly wrong name surfaces RELATED taxa
    instead of a dead end. `term_used` reports which term actually hit, so a
    caller can see it matched something looser than it asked for rather than
    trusting a lucky-looking first row.

    Requires arming Settings → "Allow Babs online database lookups" (403
    otherwise). Gated like every other `*-search`, not like `fetch`: only a
    query string leaves the box, but a query string an autonomous agent
    composed is exactly what the gate exists to hold. Pass a numeric taxid
    straight to `add-codon-table` if lookups are disarmed. Read-only."""
    if not _online_lookups_armed():
        return _online_lookups_refusal()
    query, n, err = _validate_lookup_payload(payload, _ONLINE_LOOKUP_MAX_HITS)
    if err:
        return err
    assert query is not None  # validated non-None above
    if query.strip().isdigit():
        return ({"error": f"{query!r} is already a taxid — pass it straight "
                          f"to `add-codon-table` as 'taxid'"}, 400)
    try:
        hits, total, msg = _ncbi_taxid_search(query, retmax=max(1, n))
    except Exception as exc:
        return _online_lookup_error(exc, "taxon-search")
    return {"ok": True, "source": "NCBI Taxonomy", "query": query,
            "total_matches": total, "count": len(hits),
            "hits": [{"taxid": str(h.get("taxid") or ""),
                       "name": str(h.get("name") or "")} for h in hits],
            "term_used": msg}


@_agent_endpoint("wikipedia-search")
def _h_wikipedia_search(app, payload):
    """Search Wikipedia for encyclopedic background. Body:
    ``{query, max_hits?}``.

    Requires arming Settings → "Allow Babs online database lookups" (403
    otherwise); only the query string leaves the box. Read-only. Each hit:
    title, a lead-section summary (or search snippet), and the article URL."""
    if not _online_lookups_armed():
        return _online_lookups_refusal()
    query, n, err = _validate_lookup_payload(payload, _ONLINE_LOOKUP_MAX_HITS)
    if err:
        return err
    assert query is not None  # validated non-None above; narrows for the engine
    try:
        results = _wikipedia_search(query, n)
    except Exception as exc:
        return _online_lookup_error(exc, "wikipedia-search")
    return {"ok": True, "source": "Wikipedia", "query": query,
            "count": len(results), "results": results}


@_agent_endpoint("web-search")
def _h_web_search(app, payload):
    """General web search. Body: ``{query, max_hits?}``.

    Requires arming Settings → "Allow Babs online database lookups" (403
    otherwise); only the query string leaves the box. Read-only. Each hit:
    title, url, snippet.

    Three providers, highest precedence first, and `provider` in the response
    always names the one that answered:

    * **SearXNG (self-hosted)** when `searxng_base_url` is set in Settings —
      open-source, keyless, and the query never leaves a box you run. Note
      that SearXNG's JSON API is OFF by default: add `json` to its
      `search: formats:` list or it answers 403.
    * **Brave** when `brave_search_api_key` is set (hosted, robust).
    * **DuckDuckGo** otherwise — keyless, BEST-EFFORT and rate-limited (a 502
      with a "rate-limited" hint if blocked).

    Both of those settings are human-only: they are egress configuration, so
    they are deliberately absent from the agent settings allowlist and an
    agent can neither read nor set them."""
    if not _online_lookups_armed():
        return _online_lookups_refusal()
    query, n, err = _validate_lookup_payload(payload, _ONLINE_LOOKUP_MAX_HITS)
    if err:
        return err
    assert query is not None  # validated non-None above; narrows for the engine
    brave_key = (_get_setting("brave_search_api_key", "") or "").strip()
    searxng_url = (_get_setting("searxng_base_url", "") or "").strip()
    try:
        results = _web_search(query, n, brave_key, searxng_url)
    except Exception as exc:
        return _online_lookup_error(exc, "web-search")
    return {"ok": True, "source": "web", "query": query,
            "provider": _web_search_provider(brave_key, searxng_url),
            "count": len(results), "results": results}


def _url_host(url) -> str:
    """Just the hostname of a URL, for privacy-preserving egress logging — no
    path or query string (a query can carry sensitive search terms)."""
    try:
        from urllib.parse import urlsplit
        return urlsplit(str(url)).hostname or "?"
    except (ValueError, TypeError):
        return "?"


@_agent_endpoint("read-url")
def _h_read_url(app, payload):
    """Open ONE web page and return its readable text (HTML → text; NO
    JavaScript). Body: ``{url, max_chars?}``.

    Pairs with web-search: open a result URL and actually READ the page, not
    just its snippet. Requires arming Settings → "Allow Babs online database
    lookups" (403 otherwise); only the URL is sent. Read-only, egress.
    SSRF-hardened — public http(s) hosts only (private / loopback / link-local
    refused) on the initial URL AND every redirect hop, the response size is
    capped, and page scripts are never run. Binary pages (PDF, images,
    downloads) are refused with a 502. ``max_chars`` bounds the returned text
    (default 20000, hard max 100000). Returns ``{url (final, post-redirect),
    title, content_type, text, chars, truncated}``."""
    if not _online_lookups_armed():
        return _online_lookups_refusal()
    url = payload.get("url")
    if not isinstance(url, str) or not url.strip():
        return {"error": "missing or non-string 'url'"}, 400
    mc = payload.get("max_chars")
    if mc is not None:
        mc = _coerce_int(mc, name="max_chars")
        if isinstance(mc, str):
            return {"error": mc}, 400
    try:
        data = _read_url(url) if mc is None else _read_url(url, mc)
    except Exception as exc:
        # Audit arbitrary-URL egress (host only — no query string) so a failed
        # fetch is diagnosable from the log the user attaches to a bug report.
        _log_event("agent.read_url.fail", host=_url_host(url),
                   reason=_scrub_path(str(exc))[:200], via="agent")
        return _online_lookup_error(exc, "read-url")
    _log_event("agent.read_url.ok", host=_url_host(data.get("url") or url),
               content_type=data.get("content_type"), chars=data.get("chars"),
               truncated=data.get("truncated"), via="agent")
    return {"ok": True, "source": "web", **data}


@_agent_endpoint("patent-search")
def _h_patent_search(app, payload):
    """Search patents. Body: ``{query, max_hits?}``.

    Requires arming Settings → "Allow Babs online database lookups" (403
    otherwise); only the query string leaves the box. Read-only. Uses the
    official PatentsView API when a `patentsview_api_key` is set in Settings
    (robust, US patents); otherwise falls back to Google Patents' keyless XHR
    endpoint, which is BEST-EFFORT and rate-limited (a 502 with a "rate-limited"
    hint if blocked). Returns `total_matches` plus records (number, title,
    snippet, assignee, dates, Google Patents URL)."""
    if not _online_lookups_armed():
        return _online_lookups_refusal()
    query, n, err = _validate_lookup_payload(payload, _ONLINE_LOOKUP_MAX_HITS)
    if err:
        return err
    assert query is not None  # validated non-None above; narrows for the engine
    pv_key = (_get_setting("patentsview_api_key", "") or "").strip()
    try:
        results, total = _patent_search(query, n, pv_key)
    except Exception as exc:
        return _online_lookup_error(exc, "patent-search")
    return {"ok": True, "source": "patents", "query": query,
            "provider": "PatentsView" if pv_key else "Google Patents (best-effort)",
            "total_matches": total, "count": len(results), "results": results}


@_agent_endpoint("list-parts-bins")
def _h_list_parts_bins(app, payload):
    """Every named parts bin. Each item: ``{name, n_parts, description}``;
    `active` is the currently-selected bin name (empty if none)."""
    out = []
    for b in _load_parts_bin_collections():
        out.append({
            "name":        b.get("name", "?"),
            "n_parts":     len(b.get("parts", []) or []),
            "description": str(b.get("description") or "")[:200],
        })
    return {"ok": True, "parts_bins": out,
            "active": _get_active_parts_bin_name() or ""}


@_agent_endpoint("set-active-parts-bin", write=True)
def _h_set_active_parts_bin(app, payload):
    """Switch the active parts bin. Body: ``{name}`` (one of
    `list-parts-bins`). The named bin in `parts_bin_collections.json` is
    the source of truth; its parts are mirrored into the live
    `parts_bin.json` via `_safe_save_json_mirror` so the switch may
    legitimately shrink the mirror without tripping the L3 guard
    ([INV-83]). RMW under `_state._cache_lock`, matching `PartsBinPickerModal`."""
    name = payload.get("name")
    if not isinstance(name, str) or not name.strip():
        return ({"error": "missing 'name'"}, 400)
    name = name.strip()
    with _state._cache_lock:
        target = _find_parts_bin(name)
        if target is None:
            valid = [b.get("name") for b in _load_parts_bin_collections()]
            return ({"error":
                      f"unknown parts bin {name!r}; "
                      f"valid: {sorted(v for v in valid if v)}"}, 404)
        # Push a previous failed mirror's work into the OUTGOING container
        # before the live file is rewritten (audit 2026-09-22).
        try:
            _flush_dirty_mirror_before_switch("parts_bin")
        except RuntimeError as exc:
            return ({"error": _scrub_path(str(exc))}, 500)
        prev = _get_active_parts_bin_name()
        _set_active_parts_bin_name(name)
        _state._settings_flush_sync_hook()
        raw_parts = target.get("parts", [])
        if not isinstance(raw_parts, list):
            raw_parts = []
        target_parts = [p for p in raw_parts if isinstance(p, dict)]
        err = _agent_save_or_500(
            lambda: _safe_save_json_mirror(
                _state._PARTS_BIN_FILE, target_parts, "Parts bin"),
            "Parts bin")
        if err:
            # Mirror failed AFTER the pointer moved — revert so the active name
            # and the live parts_bin.json can't disagree (the desync would
            # clobber the target bin on the next save). [INV-161]
            _set_active_parts_bin_name(prev)
            _state._settings_flush_sync_hook()
            return err
        _state._parts_bin_cache = None
        _state._clear_assembly_fragment_cache_hook()
    _log_event("parts_bin.switch", name=name, via="agent")
    return {"ok": True, "active": name, "n_parts": len(target_parts)}


@_agent_endpoint("set-active-hmm-database", write=True)
def _h_set_active_hmm_database(app, payload):
    """Pick the active HMM database. Body: ``{id}`` (one of
    `list-hmm-databases`). Persists the `hmm_db_active_id` setting."""
    eid = payload.get("id")
    if not isinstance(eid, str) or not eid.strip():
        return ({"error": "missing 'id'"}, 400)
    eid = eid.strip()
    if eid not in {e.get("id") for e in _load_hmm_db_catalog()}:
        return ({"error": "hmm database not found"}, 404)
    _set_setting("hmm_db_active_id", eid)
    _state._settings_flush_sync_hook()
    _log_event("hmm_db.set_active", id=eid, via="agent")
    return {"ok": True, "active": eid}


@_agent_endpoint("list-backups")
def _h_list_backups(app, payload):
    """List recoverable backups for user-data files. Body: ``{label?}``.

    WITH ``label`` (one of plasmid_library / collections / parts_bin /
    parts_bin_collections / primers / primer_collections / features /
    feature_colors / grammars / entry_vectors / codon_tables / settings
    / experiments / experiment_projects / gels / protein_motifs /
    custom_enzymes / enzyme_collections / hmm_databases) returns the
    individual backup rows from the four-layer JSON safety net:
    `legacy_bak` (`<file>.bak`), `rotating_bak` (timestamped),
    `snapshot` (daily), `lost_entries` (shrink-guard spillover). Newest
    first.

    WITHOUT ``label`` (snag #6) returns a per-label SUMMARY across every
    user-data file — ``{labels: [{label, target_path, count, newest},
    ...], total}`` — so this "list" verb no longer requires an argument.
    Drill into a specific label for the full rows.
    """
    raw_label = payload.get("label")
    if raw_label in (None, ""):
        summary = []
        for lbl in sorted(_AGENT_BACKUP_LABELS):
            path, _msg = _resolve_backup_label(lbl)
            if path is None:
                continue
            rows = _list_recoverable_backups(path)
            summary.append({
                "label":       lbl,
                "target_path": str(path),
                "count":       len(rows),
                # Rows are newest-first, so [0] is the most recent.
                "newest":      (str(rows[0].get("mtime_str") or "")
                                if rows else ""),
            })
        return {"ok": True, "labels": summary,
                "total": sum(row["count"] for row in summary)}
    path, msg = _resolve_backup_label(raw_label)
    if path is None:
        return ({"error": msg}, 400)
    rows = []
    for b in _list_recoverable_backups(path):
        rows.append({
            "kind":        b.get("kind", ""),
            "source_path": str(b.get("source_path", "")),
            "n_entries":   int(b.get("n_entries") or 0),
            "mtime_str":   str(b.get("mtime_str") or ""),
        })
    return {"ok": True, "label": msg, "target_path": str(path),
            "backups": rows, "count": len(rows)}


@_agent_endpoint("restore-backup", write=True)
def _h_restore_backup(app, payload):
    """Restore one user-data file from a chosen backup. Body:
    ``{label, source_path}`` where ``source_path`` must come from a
    prior `list-backups` response (verified to belong to one of the
    four backup tiers for the same target).

    Triggers a fresh rotating backup of the current state as part of
    `_safe_save_json`'s atomic write, so the pre-restore data is
    NOT lost. Caches for the restored label are busted afterwards.
    """
    guard = _agent_dirty_guard(app, payload)
    if guard is not None:
        return guard
    path, msg = _resolve_backup_label(payload.get("label"))
    if path is None:
        return ({"error": msg}, 400)
    src_raw = payload.get("source_path")
    if not isinstance(src_raw, str) or not src_raw:
        return ({"error": "missing 'source_path'"}, 400)
    # Verify the source_path matches one of the registered backup
    # rows — otherwise an agent could read or write arbitrary files
    # under the user's uid via this endpoint.
    src = Path(src_raw).expanduser()
    legitimate = {Path(b["source_path"])
                  for b in _list_recoverable_backups(path)}
    if src not in legitimate:
        return ({"error": "source_path is not a registered backup for "
                  f"label {msg!r}"}, 403)
    # ONE critical section from the preparation to the reconcile: a save that
    # lands between them reads the restored pointer while the caches still
    # hold the old container, and writes the old plasmids into the new one
    # (round-2 hardening, 2026-09-25). RLock — every step re-enters freely.
    with _state._cache_lock:
        return _restore_backup_locked(path, src, msg)


def _restore_backup_locked(path, src, msg):
    prepare = getattr(_state, "_prepare_mirrors_for_restore_hook", None)
    if prepare is not None:
        try:
            prepare(path, src)
        except (RuntimeError, OSError) as exc:
            return ({"error": f"restore refused: {_scrub_path(str(exc))}"}, 409)
    kept_local: "list[str]" = []
    try:
        if msg == "settings":
            # A whole settings generation carries the egress gates, the
            # SearXNG URL and every API credential — all withheld from
            # `_AGENT_SETTINGS_ALLOWLIST` on purpose. Keep this machine's
            # values for those; restore the rest (audit 2026-12-17).
            n, kept_local = _restore_settings_preserving_trust(
                path, src, label=msg)
        else:
            n = _restore_from_backup(path, src, label=msg)
    except ValueError as exc:
        return ({"error": f"unreadable backup: {exc}"}, 422)
    except OSError as exc:
        _log.exception("agent restore-backup: write failed")
        return ({"error": f"restore write failed: {_scrub_path(str(exc))}"}, 500)
    # Bust the in-memory cache for the restored label so the next
    # read picks up the restored content.
    cache_attr = {
        "plasmid_library":       "_library_cache",
        "collections":           "_collections_cache",
        "parts_bin":             "_parts_bin_cache",
        "parts_bin_collections": "_parts_bin_collections_cache",
        "primers":               "_primers_cache",
        "primer_collections":    "_primer_collections_cache",
        "features":              "_features_cache",
        "feature_colors":        "_feature_colors_cache",
        "grammars":              "_grammars_cache",
        "entry_vectors":         "_entry_vectors_cache",
        "codon_tables":          "_codon_tables_cache",
        "settings":              "_settings_cache",
        "experiments":           "_experiments_cache",
        "experiment_projects":   "_experiment_projects_cache",
        "gels":                  "_gels_cache",
        "protein_motifs":        "_protein_motifs_cache",
        "custom_enzymes":        "_custom_enzymes_cache",
        "enzyme_collections":    "_enzyme_collections_cache",
        "hmm_db_catalog":        "_hmm_db_catalog_cache",
        "protein_collections":   "_protein_collections_cache",
        "model_collections":     "_model_collections_cache",
        "protocol_collections":  "_protocol_collections_cache",
        "custom_labware":        "_custom_labware_cache",
    }.get(msg)
    if cache_attr is not None:
        _state._reset_master_delete_cache_hook(cache_attr)
    # Mirror files (plasmid_library / primers / parts_bin) revert on the next
    # launch unless the restore is written through into the owning active
    # collection — reconcile via the hub hook (guarded for the import window).
    reconcile = getattr(_state, "_reconcile_mirror_after_restore_hook", None)
    if reconcile is not None:
        reconcile(path)
    out = {"ok": True, "label": msg, "entries_restored": n,
           "source_path": str(src)}
    if kept_local:
        # Name what the restore did NOT change, so a caller cannot read a
        # partial restore as a total one.
        out["kept_local_settings"] = kept_local
        out["note"] = ("these settings decide egress, credentials or where "
                       "code runs, so this machine's values were kept; only "
                       "the human can change them")
    return out


@_agent_endpoint("restore-pre-update-snapshot", write=True)
def _h_restore_pre_update_snapshot(app, payload):
    """Restore a pre-update snapshot by id (or "latest"). Body:
    ``{id?: str}``. When ``id`` is missing or "latest", restores the
    newest snapshot.

    Same sacred four checks as the CLI path (schema version ≤
    current, attr in `_USER_DATA_FILE_ATTRS`, name regex
    `_PRE_UPDATE_NAME_RE`, SHA-256 re-verify before `os.replace`).
    """
    guard = _agent_dirty_guard(app, payload)
    if guard is not None:
        return guard
    raw_id = payload.get("id") or "latest"
    if not isinstance(raw_id, str):
        return ({"error": "'id' must be string"}, 400)
    raw_id = raw_id.strip() or "latest"
    if raw_id != "latest":
        # Enforce the regex on the wire boundary so a malformed id
        # never reaches `_restore_pre_update_snapshot`'s validator.
        if not _PRE_UPDATE_NAME_RE.match(raw_id):
            return ({"error": f"id {raw_id!r} fails the pre-update "
                      "snapshot name regex"}, 400)
    try:
        if raw_id == "latest":
            snaps = _list_pre_update_snapshots()
            if not snaps:
                return ({"error": "no pre-update snapshots available"},
                        404)
            target = snaps[0]["path"]
        else:
            target = raw_id
        report = _restore_pre_update_snapshot(target)
    except FileNotFoundError as exc:
        return ({"error": f"snapshot not found: {exc}"}, 404)
    except ValueError as exc:
        return ({"error": f"snapshot rejected: {exc}"}, 422)
    except OSError as exc:
        _log.exception("agent restore-pre-update-snapshot: write failed")
        return ({"error": f"restore write failed: {_scrub_path(str(exc))}"}, 500)
    # Bust every cached user-data so post-restore reads see the
    # restored state. Sweep #25 (2026-05-23) — drives the enumeration
    # from `_MASTER_DELETE_CACHE_ATTRS` so new caches enroll
    # automatically. Pre-sweep this list was hand-maintained and
    # drifted: sweep #20 added `_state._primer_usage_cache` +
    # `_state._feature_library_index_cache` (derived caches that must reset
    # when their source data changes); sweep #20 also added
    # `_state._primer_collections_cache`. None propagated here. Settings
    # cache IS reset here (unlike the UI restore path) because the
    # `splicecraft update --restore` flow is invoked outside the
    # running app session.
    for cache_attr in _MASTER_DELETE_CACHE_ATTRS:
        _state._reset_master_delete_cache_hook(cache_attr)
    return {"ok": True, "report": report}


# The marker that distinguishes a snapshot THIS endpoint took from one
# `splicecraft update` took for an upgrade rollback. Both live in the same
# retention pool, and the difference decides whether a prune is routine or
# is eating the user's only way back from a bad upgrade.
_AGENT_SNAPSHOT_VERSION_PREFIX = "agent-"


def _agent_snapshot_is_recovery_copy(snap: dict) -> bool:
    """True when `snap` is a recovery copy THIS door did not take — a
    `splicecraft update` rollback, or the pre-restore undo copy
    `restore-pre-update-snapshot` makes. Those are the ones whose loss the
    user cannot ask for again; one this endpoint took, it can simply retake."""
    return not str(snap.get("from_version") or "").startswith(
        _AGENT_SNAPSHOT_VERSION_PREFIX)


@_agent_endpoint("snapshot-data", write=True)
def _h_snapshot_data(app, payload):
    """Take a complete, restorable snapshot of the user's data RIGHT NOW —
    the thing to call before a risky batch. Body: ``{force?: bool}``.

    Snapshots every user-data file and directory into a fresh timestamped
    directory OUTSIDE the data dir, with a manifest and per-file SHA-256,
    and returns its ``id``. That id goes straight to
    ``restore-pre-update-snapshot``, so create → ``list-pre-update-snapshots``
    → restore is one loop an agent can drive on its own.

    Captures what is ON DISK. An unsaved canvas edit is not in it (that is
    the point: the snapshot is the state you can get back to), so this does
    NOT refuse on a dirty canvas — ``force`` here means something else, below.

    **Not the daily snapshot.** `_snapshot_data_files` writes one copy per
    file per CALENDAR DAY into ``<data-dir>/snapshots/`` and skips a file
    whose copy for today already exists. Every launch takes it, so calling
    it mid-session writes nothing at all (measured: second same-day call
    returns ``[]`` and the copy on disk still holds the PRE-batch bytes).
    A door onto that would answer ``ok`` while leaving the agent with a
    safety net that does not cover anything it just did — so this endpoint
    wraps the complete snapshot instead, which is fresh on every call.

    **Retention is shared with `splicecraft update`.** The pool keeps
    `_PRE_UPDATE_SNAPSHOT_RETENTION` snapshots, oldest pruned first, and
    upgrade-rollback copies sit in the same pool (sacred invariant #39), as
    does the pre-restore undo copy `restore-pre-update-snapshot` leaves.
    ``pruned`` always reports what this call removed, by id and version — a
    recovery copy that silently stopped existing is the whole hazard here.
    If the call would prune the LAST copy this door did not take, it is
    refused with a 409 instead; ``{"force": true}`` accepts that. One
    snapshot before a batch never trips it; a loop of five is stopped on the
    iteration that would leave the user with none.
    """
    keep = _PRE_UPDATE_SNAPSHOT_RETENTION
    # Check-then-act under the same lock the snapshot copy loop takes. The
    # agent server is threaded, so two `snapshot-data` calls in flight could
    # otherwise each read a pool in which a rollback survives, and between
    # them prune every one — the exact loss the 409 below exists to stop.
    # `_state._cache_lock` is an RLock, so the nested acquire inside
    # `_create_pre_update_snapshot` re-enters freely on this thread.
    with _state._cache_lock:
        return _snapshot_data_locked(payload, keep)


def _snapshot_data_locked(payload, keep: int):
    """The body of `snapshot-data`, with `_state._cache_lock` already held."""
    before = _list_pre_update_snapshots()
    # Predict from the list the SWEEP reads, not the one the listing reads.
    # `_list_pre_update_snapshots` skips a snapshot whose manifest is
    # missing, oversized or unparseable; `_enforce_pre_update_retention`
    # counts and prunes it regardless. Predicting from the listing therefore
    # under-counts the pool, and this guard measured 0 doomed while the sweep
    # went on to delete an update rollback — reporting it only afterwards, in
    # `pruned`. Proven on a pool of 4 manifest-less dirs + 1 rollback
    # ([INV-257], 2026-12-29).
    try:
        pool = _pre_update_retention_pool(_resolve_pre_update_backup_dir())
    except OSError:
        pool = []
    by_path = {str(s.get("path") or ""): s for s in before}
    # `_create_pre_update_snapshot` adds one and then prunes to `keep`, so
    # the oldest `len(pool) + 1 - keep` are the ones about to go. The pool is
    # newest-first, so they are the tail.
    n_doomed = max(0, len(pool) + 1 - keep)
    doomed_paths = [p for _m, p in pool[len(pool) - n_doomed:]] if n_doomed else []
    # A doomed directory the listing never saw is not restorable anyway, so
    # it is not a recovery copy — but it still occupies a slot, which is why
    # the COUNT had to come from the pool.
    doomed = [by_path[str(p)] for p in doomed_paths if str(p) in by_path]
    rollbacks = [s for s in before if _agent_snapshot_is_recovery_copy(s)]
    doomed_rollbacks = [s for s in doomed
                        if _agent_snapshot_is_recovery_copy(s)]
    if (rollbacks and len(doomed_rollbacks) >= len(rollbacks)
            and not _payload_bool(payload, "force", False)):
        # "Recovery snapshot this door did not take" rather than
        # "upgrade rollback": a pre-restore snapshot (taken by
        # `restore-pre-update-snapshot` so a bad restore can be undone) is
        # not an upgrade's, and it is the MOST time-critical copy in the
        # pool. Both are protected by the same rule, so both are named by it.
        plural = "" if len(rollbacks) == 1 else "s"
        return ({"error":
                  f"this snapshot would prune the last {len(rollbacks)} "
                  f"recovery snapshot{plural} this door did not take "
                  f"({', '.join(str(s.get('from_version') or '?') for s in rollbacks)})"
                  f" — the pool is at its limit of {keep} and prunes "
                  f"oldest-first. Restore or export what you still need via "
                  f"`list-pre-update-snapshots`, or pass "
                  f"{{\"force\": true}} to accept losing "
                  f"{'it' if len(rollbacks) == 1 else 'them'}.",
                  "keep": keep,
                  # Every directory the sweep would take, named from the
                  # POOL — a manifest-less one is unrestorable but still
                  # costs a slot, so omitting it would understate the cost.
                  "would_prune": [p.name for p in doomed_paths],
                  }, 409)
    try:
        # `retention` passed EXPLICITLY, not left to the engine's default:
        # that default is bound at def time in `splicecraft_backup`, so the
        # `keep` this handler reasons about — and names in its refusal — would
        # be a PREDICTION made from a different copy of the number. Handing
        # the engine the same value makes the prediction and the action one
        # thing, and is what lets a test move the retention at all.
        snap = _create_pre_update_snapshot(
            f"{_AGENT_SNAPSHOT_VERSION_PREFIX}{_state._sc_version}",
            retention=keep)
    except (OSError, RuntimeError) as exc:
        # RuntimeError as well as OSError: the L2 write chokepoint refuses an
        # unauthorised write with one, and a refusal that reached the caller
        # as a bare traceback instead of a scrubbed message would read as a
        # crash rather than as a policy answer. Mirrors `reclaim-disk`.
        _log.exception("agent snapshot-data: snapshot failed")
        return ({"error": f"snapshot failed: {_scrub_path(str(exc))}"}, 500)
    after = _list_pre_update_snapshots()
    # Diff the POOL, for the same reason the prediction reads it: a pruned
    # manifest-less directory is invisible to the listing, and a cost the
    # caller is not told about is the whole hazard here. `from_version`
    # comes from the listing where it knew one.
    try:
        after_pool = {str(p) for _m, p in
                      _pre_update_retention_pool(_resolve_pre_update_backup_dir())}
    except OSError:
        after_pool = set()
    pruned = [{"id": p.name,
               "from_version": str(
                   (by_path.get(str(p)) or {}).get("from_version") or "?")}
              for _m, p in pool if str(p) not in after_pool]
    mine = next((s for s in after if str(s.get("path") or "") == str(snap)),
                None) or {}
    return {"ok": True,
            "id": snap.name,
            "path": str(snap),
            "n_files": mine.get("n_files", 0),
            "n_dirs": mine.get("n_dirs", 0),
            "total_size": mine.get("total_size", 0),
            # What this call cost, always — a prune the caller is not told
            # about is a recovery copy that silently stopped existing.
            "pruned": pruned,
            "keep": keep,
            "count": len(after),
            "restore_with": "restore-pre-update-snapshot",
            "ignored": _agent_ignored_keys(payload, ())}


@_agent_endpoint("reclaim-disk", write=True)
def _h_reclaim_disk(app, payload):
    """Reclaim the disk the safety nets have accumulated. Body: ``{}``.

    Runs exactly what every launch runs — compress older timestamped
    backups, enforce the backup count/byte caps, bound the
    ``lost_entries/`` spillover, GC orphaned sequence blobs — and then
    prunes expired DAILY snapshots on the same
    retention the launch path uses. **It can only do what a relaunch would
    already do**, which is what makes it safe to expose: no parameter widens
    what is deleted, because there is nothing an agent should be able to
    delete here that a launch would not.

    Returns ``bytes_before`` / ``bytes_after`` / ``reclaimed`` for the data
    dir, and ``snapshots_pruned``. Synchronous and CPU-heavy — compressing a
    large backup takes seconds (launch runs it on a daemon thread for that
    reason); the agent server is threaded, so a long call does not block
    other requests.

    Nothing recoverable is removed that the caps would not have removed at
    the next launch: `_safe_save_json`'s ``.bak`` rotation, the daily
    snapshots inside retention, and the pre-update snapshots are untouched.
    """
    data_dir = _state._DATA_DIR

    def _dir_bytes(root) -> int:
        total = 0
        try:
            for p in root.rglob("*"):
                try:
                    if p.is_file():
                        total += p.stat().st_size
                except OSError:
                    continue
        except OSError:
            return total
        return total

    before_bytes = _dir_bytes(data_dir)
    snap_dir = data_dir / _state._SNAPSHOT_DIR_NAME
    n_snaps_before = len(list(snap_dir.glob("*"))) if snap_dir.is_dir() else 0
    try:
        _run_data_dir_housekeeping(data_dir)
    except (OSError, RuntimeError) as exc:
        _log.exception("agent reclaim-disk: housekeeping failed")
        return ({"error": f"housekeeping failed: {_scrub_path(str(exc))}"},
                500)
    # The daily-snapshot tier prunes only from `_snapshot_data_files`, i.e.
    # once per launch. A long-lived `--agent` daemon therefore never reaps
    # it. Same retention constant, same refuse-unauthorised-delete gate; the
    # launch function is left alone rather than taught a new deletion.
    try:
        if snap_dir.is_dir():
            _prune_old_snapshots(snap_dir)
    except (OSError, RuntimeError) as exc:
        _log.exception("agent reclaim-disk: snapshot prune failed")
        return ({"error": f"snapshot prune failed: {_scrub_path(str(exc))}"},
                500)
    n_snaps_after = len(list(snap_dir.glob("*"))) if snap_dir.is_dir() else 0
    after_bytes = _dir_bytes(data_dir)
    return {"ok": True,
            "bytes_before": before_bytes,
            "bytes_after": after_bytes,
            # Housekeeping COMPRESSES as well as prunes, so this is net
            # reclaimed, not bytes deleted. Negative is possible in
            # principle (a compressed copy written beside an original that
            # another step then keeps) and is reported as it measured.
            "reclaimed": before_bytes - after_bytes,
            "snapshots_pruned": max(0, n_snaps_before - n_snaps_after),
            "ignored": _agent_ignored_keys(payload, ())}


@_agent_endpoint("simulate-pcr")
def _h_simulate_pcr(app, payload):
    """Run an in-silico PCR. Body:
    ``{template_seq, fwd_primer, rev_primer,
        circular?: bool = true,
        max_amplicon?: int = 20000}``.
    Natural-guess aliases accepted: ``template`` / ``sequence`` →
    ``template_seq``; ``forward`` / ``fwd`` → ``fwd_primer``;
    ``reverse`` / ``rev`` → ``rev_primer``.

    Binding model is exact-match (no mismatch tolerance, no Tm-aware
    annealing — see `_simulate_pcr` for the contract). Primers must be
    10–80 bp, ACGT only. Templates above ``_PCR_MAX_TEMPLATE_BP``
    (5 Mb) are refused rather than risking a chromosome-scale find.
    Returns up to ``_PCR_MAX_AMPLICONS`` (50) amplicons sorted by
    length descending; the ``capped`` field flags mispriming runaway.
    The reply echoes ``circular`` so the answer says which molecule was
    simulated.

    ``template_seq`` is always body-supplied, so the ``circular: true``
    default is an assumption every time — and a pair that brackets the
    join yields an amplicon marked ``wraps: true`` which, on a template
    that is really LINEAR, is a product no tube ever contains (the
    polymerase runs off the end). When the topology was left to default
    and some amplicon wraps, ``warnings`` says so. Pass
    ``circular: false`` for a PCR product, gBlock or genomic fragment.

    Read-only. To SAVE one of these amplicons as a linear library entry,
    pass the same payload to `save-amplicon` with a `name` (and the
    `amplicon_index` you saw here) — it re-runs this simulation and files
    the product with its primer_bind features, so the preview and the save
    can never disagree about what was built.
    """
    # Natural-guess aliases (ergonomics nit) — canonical name wins when
    # present, else fall back. `or` is safe: an empty/missing canonical
    # is invalid anyway, so deferring to an alias only ever helps.
    template = (payload.get("template_seq")
                or payload.get("template") or payload.get("sequence"))
    if not isinstance(template, str):
        return ({"error": "missing or non-string 'template_seq' "
                  "(aliases: template / sequence)"}, 400)
    if len(template) > _PCR_MAX_TEMPLATE_BP:
        return ({"error": f"'template_seq' exceeds "
                  f"{_PCR_MAX_TEMPLATE_BP:,} bp PCR-sim cap"}, 413)
    fwd = (payload.get("fwd_primer")
           or payload.get("forward") or payload.get("fwd"))
    rev = (payload.get("rev_primer")
           or payload.get("reverse") or payload.get("rev"))
    if not isinstance(fwd, str) or not isinstance(rev, str):
        return ({"error": "missing or non-string 'fwd_primer' / "
                  "'rev_primer' (aliases: forward/fwd, reverse/rev)"}, 400)
    fwd_clean = fwd.upper().strip()
    rev_clean = rev.upper().strip()
    if not fwd_clean or not rev_clean:
        return ({"error": "'fwd_primer' and 'rev_primer' must be "
                  "non-empty"}, 400)
    if len(fwd_clean) < _PCR_MIN_PRIMER_LEN or \
            len(rev_clean) < _PCR_MIN_PRIMER_LEN:
        return ({"error": f"primers must be at least "
                  f"{_PCR_MIN_PRIMER_LEN} bp"}, 400)
    if len(fwd_clean) > _PCR_MAX_PRIMER_LEN or \
            len(rev_clean) > _PCR_MAX_PRIMER_LEN:
        return ({"error": f"primers must be at most "
                  f"{_PCR_MAX_PRIMER_LEN} bp"}, 400)
    if any(c not in "ACGT" for c in fwd_clean):
        return ({"error": "'fwd_primer' must be ACGT only "
                  "(IUPAC ambiguity not supported)"}, 400)
    if any(c not in "ACGT" for c in rev_clean):
        return ({"error": "'rev_primer' must be ACGT only "
                  "(IUPAC ambiguity not supported)"}, 400)
    max_amp = _coerce_int(payload.get("max_amplicon",
                                        _PCR_DEFAULT_MAX_AMPLICON),
                           name="max_amplicon")
    if isinstance(max_amp, str):
        return ({"error": max_amp}, 400)
    if not (1 <= max_amp <= _PCR_AMPLICON_HARD_CAP):
        return ({"error": f"'max_amplicon' must be in "
                  f"[1, {_PCR_AMPLICON_HARD_CAP}]"}, 400)
    circular = _payload_bool(payload, "circular", True)
    try:
        amps = _state._simulate_pcr_hook(template, fwd_clean, rev_clean,
                              circular=circular, max_amplicon=max_amp)
    except ValueError as exc:
        # The simulator's refusals (a primer that binds thousands of times)
        # are answers about THIS input, not server faults.
        return ({"error": _scrub_path(str(exc))}, 422)
    except Exception as exc:
        _log.exception("agent simulate-pcr: simulator failed")
        return ({"error": f"simulator failed: {_scrub_path(str(exc))}"}, 500)
    _log_event("simulator.pcr.agent",
                template_bp=len(template),
                circular=circular,
                fwd_len=len(fwd_clean), rev_len=len(rev_clean),
                max_amplicon=max_amp,
                n_amplicons=len(amps),
                capped=(len(amps) >= _PCR_MAX_AMPLICONS))
    out = {
        "ok":         True,
        "n":          len(amps),
        "capped":     len(amps) >= _PCR_MAX_AMPLICONS,
        # Echo the topology the simulation actually used. `template_seq` is
        # always body-supplied here (there is no loaded-record fallback), so
        # the circular default is an assumption EVERY time — and without this
        # echo a caller could not tell from the answer which molecule was
        # simulated. `digest` has echoed it all along; this half didn't.
        "circular":   circular,
        "amplicons":  amps,
    }
    # An amplicon that crosses the join exists only on a circle. The
    # per-amplicon `wraps` flag has always said so, but when the caller never
    # declared a topology the product may be a phantom: on a linear template
    # the polymerase runs off the end and there is no band at all. Same
    # judgement-vs-data split as `digest` — warn only on an ASSUMED topology,
    # so a declared plasmid stays quiet (field report, 2026-10-08).
    if payload.get("circular") is None:
        n_wrap = sum(1 for a in amps if isinstance(a, dict) and a.get("wraps"))
        if n_wrap:
            out["warnings"] = [
                "'circular' was not given and defaulted to true: "
                f"{n_wrap} of {len(amps)} amplicon(s) cross the join and "
                "exist only on a circular template — pass circular:false if "
                "this template is linear (a PCR product, gBlock or genomic "
                "fragment), where no such product forms"]
    return out


@_agent_endpoint("simulate-gel")
def _h_simulate_gel(app, payload):
    """Render an in-silico agarose gel. Body:
    ``{lanes:           [{name?, source, detail?}, ...],
        agarose_pct?:    float = 1.0,
        template_seq?:   str = "",
        template_circular?: bool = true,
        pcr_amplicon?:   dict | null = null,
        height?:         int = 22,
        lane_width?:     int = 7,
        include_image?:  bool = false,
        entry?:          str,
        collection?:     str}``.

    `source` is one of ``"empty" | "ladder" | "plasmid" | "digest" |
    "pcr"``. `detail` semantics depend on source: ladder → ladder
    name (``"1 kb Plus"``, ``"1 kb"``, ``"100 bp"``,
    ``"Lambda/HindIII"``); digest → comma-separated enzyme names;
    plasmid/pcr/empty → ignored. `pcr_amplicon` is the output of
    ``simulate-pcr`` (when source = ``"pcr"``).

    Returns structured band data per lane (bp / form / mobility /
    display row). When ``include_image=true``, also returns the
    rendered gel as a plain-text string (one line per row).

    The template is ALWAYS supplied by the caller — this endpoint never
    reads the canvas — so it already worked under ``--read-only``. Passing
    ``entry`` fills the template from a library entry so a plasmid in the
    library can be run on a lane without fetching its bases first. ``entry``
    together with a non-empty ``template_seq`` is a 422: two templates, and
    silently preferring one would run a digest on a molecule the caller did
    not name. With ``entry`` the topology is the ENTRY's own, whatever
    ``template_circular`` says — a boolean's unset value is `false` for most
    typed clients, so refusing one would reject requests that meant nothing
    by it. The response always echoes the ``template_circular`` it used, so
    the answer says which molecule it ran.

    Read-only.
    """
    lanes = payload.get("lanes")
    if not isinstance(lanes, list):
        return ({"error": "'lanes' must be a list"}, 400)
    if not lanes:
        return ({"error": "'lanes' must contain at least one lane"}, 400)
    if len(lanes) > _GEL_MAX_LANES:
        return ({"error": f"too many lanes (max {_GEL_MAX_LANES})"}, 400)
    cleaned_lanes: list[dict] = []
    for i, lane in enumerate(lanes):
        if not isinstance(lane, dict):
            return ({"error": f"lanes[{i}] must be a dict"}, 400)
        src = lane.get("source")
        if not isinstance(src, str) or not src:
            return ({"error": f"lanes[{i}].source missing or "
                      "non-string"}, 400)
        valid_sources = {kind for _, kind in _LANE_SOURCES}
        if src.lower() not in valid_sources:
            return ({"error": f"lanes[{i}].source {src!r} not in "
                      f"{sorted(valid_sources)}"}, 400)
        name = _sanitize_label(lane.get("name"), max_len=80) or f"L{i+1}"
        detail = lane.get("detail", "")
        if not isinstance(detail, str):
            return ({"error": f"lanes[{i}].detail must be a string"},
                    400)
        if len(detail) > 200:
            return ({"error": f"lanes[{i}].detail exceeds 200 chars"},
                    400)
        if src.lower() == "digest":
            # A typo'd enzyme used to draw the UNCUT template with ok:true —
            # an answer to a digest nobody asked for.
            _names, _unknown = _gel_resolve_enzymes(detail)
            if _unknown:
                return ({"error": f"lanes[{i}]: unknown enzyme(s) "
                                  f"{', '.join(_unknown)} — see list-enzymes"},
                        400)
            if not _names:
                return ({"error": f"lanes[{i}]: a digest lane needs at least "
                                  f"one enzyme in 'detail'"}, 400)
        cleaned_lanes.append({
            "name":   name,
            "source": src.lower(),
            "detail": detail,
        })
    template = payload.get("template_seq", "")
    if not isinstance(template, str):
        return ({"error": "'template_seq' must be a string"}, 400)
    entry_rec, basis, err = _agent_target_record(app, payload)
    if err is not None:
        return err
    if basis is not None:
        if template:
            return ({"error":
                      "pass EITHER 'entry' or 'template_seq' — both name a "
                      "template, and picking one for you would run these "
                      "lanes on a molecule you did not name"}, 422)
        template = str(getattr(entry_rec, "seq", "") or "")
        if len(template) > _PCR_MAX_TEMPLATE_BP:
            return ({"error": f"entry sequence exceeds "
                      f"{_PCR_MAX_TEMPLATE_BP:,} bp cap"}, 413)
    if len(template) > _PCR_MAX_TEMPLATE_BP:
        return ({"error": f"'template_seq' exceeds "
                  f"{_PCR_MAX_TEMPLATE_BP:,} bp cap"}, 413)
    template_circular = (_record_is_circular(entry_rec) if basis is not None
                         else _payload_bool(payload, "template_circular", True))
    pcr_amplicon = payload.get("pcr_amplicon")
    if pcr_amplicon is not None and not isinstance(pcr_amplicon, dict):
        return ({"error": "'pcr_amplicon' must be a dict or null"}, 400)
    agarose = _coerce_float(payload.get("agarose_pct", 1.0),
                            name="agarose_pct")
    if isinstance(agarose, str):
        return ({"error": agarose}, 400)
    # _agarose_mobility snaps to nearest configured %, but reject
    # absurdly out-of-range values up front so the agent gets a
    # clear error instead of silent snapping.
    if not (0.1 <= agarose <= 10.0):
        return ({"error": "'agarose_pct' must be in [0.1, 10.0]"}, 400)
    height = _coerce_int(payload.get("height", 22), name="height")
    if isinstance(height, str):
        return ({"error": height}, 400)
    if not (_GEL_HEIGHT_MIN <= height <= _GEL_HEIGHT_MAX):
        return ({"error": f"'height' must be in "
                  f"[{_GEL_HEIGHT_MIN}, {_GEL_HEIGHT_MAX}]"}, 400)
    lane_width = _coerce_int(payload.get("lane_width", 7),
                              name="lane_width")
    if isinstance(lane_width, str):
        return ({"error": lane_width}, 400)
    if not (_GEL_LANE_WIDTH_MIN <= lane_width <= _GEL_LANE_WIDTH_MAX):
        return ({"error": f"'lane_width' must be in "
                  f"[{_GEL_LANE_WIDTH_MIN}, "
                  f"{_GEL_LANE_WIDTH_MAX}]"}, 400)
    include_image = _payload_bool(payload, "include_image", False)
    # Compute per-lane bands + mobility.
    lane_results: list[dict] = []
    try:
        for li, lane in enumerate(cleaned_lanes):
            bands = _gel_bands_for_lane(
                lane,
                template_seq=template,
                template_circular=template_circular,
                pcr_amplicon=pcr_amplicon,
            )
            band_info: list[dict] = []
            for bp, form in bands:
                mob = _agarose_mobility(bp, agarose, dna_form=form)
                row = max(0, min(height - 1, int(round(mob * (height - 1)))))
                band_info.append({
                    "bp":       bp,
                    "form":     form,
                    "mobility": mob,
                    "row":      row,
                })
            lane_results.append({
                "index":  li,
                "name":   lane["name"],
                "source": lane["source"],
                "detail": lane["detail"],
                "bands":  band_info,
            })
    except Exception as exc:
        _log.exception("agent simulate-gel: band computation failed")
        return ({"error": f"band computation failed: {_scrub_path(str(exc))}"}, 500)
    response: dict = _agent_stamp_basis({
        "ok":          True,
        "agarose_pct": min(_AGAROSE_CHOICES,
                            key=lambda g: abs(g - agarose)),
        # Echoed, not just consumed: with `entry` the topology comes from the
        # entry and a `template_circular` the caller sent is not used, so the
        # answer has to say which it ran — a supercoiled band on what the
        # caller thinks is a linear fragment is the whole lane misread.
        "template_circular": bool(template_circular),
        "height":      height,
        "lane_width":  lane_width,
        "lanes":       lane_results,
    }, basis)
    if include_image:
        try:
            rt = _render_gel_image(
                cleaned_lanes,
                template_seq=template,
                template_circular=template_circular,
                pcr_amplicon=pcr_amplicon,
                agarose_pct=agarose,
                height=height,
                lane_width=lane_width,
            )
            # `Text.plain` strips Rich styles — agent gets a plain
            # ASCII rendering it can paste into a terminal.
            response["image"] = rt.plain
        except Exception as exc:
            _log.exception("agent simulate-gel: image render failed")
            return ({"error": f"image render failed: {_scrub_path(str(exc))}"}, 500)
    source_mix: dict[str, int] = {}
    for lane in cleaned_lanes:
        source_mix[lane["source"]] = source_mix.get(lane["source"], 0) + 1
    _log_event("simulator.gel.agent",
                n_lanes=len(cleaned_lanes),
                agarose_pct=agarose,
                template_bp=len(template),
                sources=source_mix,
                include_image=include_image)
    return response


def _agent_entry_vector_check(grammar, gid, role, part):
    """For `design-gb-part`'s ``check_entry_vector``: would the designed
    ``part`` (its 4-nt ``oh5``/``oh3``) actually drop into the CONFIGURED entry
    vector for ``(gid, role)``? Digests that vector with the grammar's Type IIS
    enzyme and checks whether either released fragment's acceptor overhangs
    match the part's — in either orientation — using the exact `overhang_seq`
    equality that real ligation uses (the STRICT compatibility rule of
    `_clone_part_into_entry_vector`'s primer path).

    NB we deliberately do NOT run the full clone engine: it has a synthetic-
    insert FALLBACK that force-fits a closed product even when the overhangs
    don't match, so "it produced a plasmid" can't answer "is this compatible?".
    The overhang match is the actual MoClo/Golden-Braid compatibility criterion.

    Advisory — NEVER fails the design; the verdict rides in the response so a
    mismatch surfaces at DESIGN time not only at the clone step (agent-API
    feedback P1-5 residual)."""
    role = role or ""
    oh5 = (part.get("oh5") or "").upper()
    oh3 = (part.get("oh3") or "").upper()
    ev = _get_entry_vector(gid, role)
    if ev is None:
        return {"configured": False, "role": role,
                "part_oh5": oh5, "part_oh3": oh3,
                "note": f"no entry vector configured for grammar {gid!r}"
                        + (f" role {role!r}" if role else "")
                        + " — nothing to check the part against"}
    ev_name = ev.get("name") or "?"
    enzyme = grammar.get("enzyme") if isinstance(grammar, dict) else None
    if not enzyme:
        return {"configured": True, "checkable": False, "vector_name": ev_name,
                "role": role, "part_oh5": oh5, "part_oh3": oh3,
                "note": f"grammar {gid!r} declares no Type IIS enzyme to "
                        "digest the entry vector with"}
    try:
        ev_rec = _gb_text_to_record(ev.get("gb_text") or "")
        ev_seq = str(getattr(ev_rec, "seq", "") or "").upper()
        frags, err = (_excise_fragment_pair(
                          ev_seq, [enzyme], circular=True,
                          features=_ev_frag_input_features(ev_rec))
                      if ev_seq else ([], {"error": "no sequence"}))
    except Exception as exc:
        _log.exception("agent design-gb-part: entry-vector digest failed")
        return {"configured": True, "checkable": False, "vector_name": ev_name,
                "role": role, "part_oh5": oh5, "part_oh3": oh3,
                "note": f"couldn't digest entry vector: {_scrub_path(str(exc))}"}
    if err is not None or len(frags) != 2:
        return {"configured": True, "checkable": False, "vector_name": ev_name,
                "role": role, "enzyme": enzyme, "part_oh5": oh5, "part_oh3": oh3,
                "note": f"digesting {ev_name!r} with {enzyme} didn't yield a "
                        "clean 2-fragment acceptor (misconfigured / extra "
                        "sites?)"}
    # The stuffer (smaller fragment) carries the acceptor's boundary overhangs;
    # report them either way. Compatibility checks BOTH fragments (fwd + RC),
    # matching how the real clone locates the dropout regardless of size.
    # Report the DROPOUT's overhangs (its boundary == the acceptor's): identify
    # it by marker-ABSENCE, not size — size mislabels an acceptor whose dropout
    # outgrew its backbone. Fall back to the smaller fragment when the marker
    # signal is ambiguous. If a fragment actually MATCHES the part below, report
    # ITS overhangs so `compatible` and the shown overhangs never disagree.
    non_marker = [f for f in frags if not _fragment_has_backbone_marker(f)]
    stuffer = (non_marker[0] if len(non_marker) == 1
               else min(frags, key=lambda f: len(f.get("top_seq", ""))))
    acc5 = ((stuffer.get("left") or {}).get("overhang_seq") or "").upper()
    acc3 = ((stuffer.get("right") or {}).get("overhang_seq") or "").upper()
    orientation = None
    for f in frags:
        fl = ((f.get("left") or {}).get("overhang_seq") or "").upper()
        fr = ((f.get("right") or {}).get("overhang_seq") or "").upper()
        if not (oh5 and oh3 and fl and fr):
            continue
        if oh5 == fl and oh3 == fr:
            orientation = "forward"; acc5, acc3 = fl, fr; break
        if oh5 == _rc(fr) and oh3 == _rc(fl):
            orientation = "reverse"; acc5, acc3 = _rc(fr), _rc(fl); break
    compatible = orientation is not None
    return {"configured": True, "checkable": True, "compatible": compatible,
            "orientation": orientation, "vector_name": ev_name, "role": role,
            "enzyme": enzyme, "acceptor_oh5": acc5, "acceptor_oh3": acc3,
            "part_oh5": oh5, "part_oh3": oh3,
            "note": ("part overhangs match the acceptor — it will drop in"
                     if compatible else
                     f"part overhangs {oh5}/{oh3} don't match the {ev_name!r} "
                     f"acceptor {acc5}/{acc3} — it won't assemble into that "
                     "vector")}


def _agent_entry_vector_shape_warning(gid: str, grammar: dict,
                                      enzyme: str) -> "str | None":
    """Why the configured L0 entry vector for `gid` could not be read as an
    acceptor — or None when there is no vector, or it is fine.

    `_entry_vector_acceptor_overhangs` answers None for BOTH "nothing is
    configured" and "the configured vector does not cut to a clean
    2-fragment acceptor", and its callers treat both as "use the classic
    one-tier layout". For a vector with four sites of the assembly enzyme
    that is a design silently built against the wrong vector (field report
    2026-11-08). This separates the two cases so the design can SAY it.
    """
    try:
        ev = _get_entry_vector(gid, "")
    except Exception:
        _log.exception("entry-vector shape check: lookup failed")
        return None
    if not isinstance(ev, dict) or not (ev.get("gb_text") or ""):
        return None                      # nothing configured — not a problem
    try:
        rec = _gb_text_to_record(ev.get("gb_text") or "")
        res = _check_acceptor_vector(
            str(getattr(rec, "seq", "") or ""),
            circular=_record_is_circular(rec), grammar=grammar,
            features=_acceptor_vector_features(rec), enzymes=[enzyme])
    except Exception:
        _log.exception("entry-vector shape check: digest failed")
        return None
    row = next((r for r in res.get("enzymes", []) if r.get("enzyme") == enzyme),
               None)
    if row is None or row.get("usable"):
        return None
    name = ev.get("name") or "(unnamed)"
    return (f"the configured L0 entry vector {name!r} is not a clean {enzyme} "
            f"acceptor ({row.get('note') or 'no single stuffer'}), so this "
            f"design used the one-tier layout — run check-acceptor-vector on "
            f"it before building")


@_agent_endpoint("design-gb-part")
def _h_design_gb_part(app, payload):
    """Design Golden Braid / MoClo domestication primers. Body:
    ``{template, start, end, part_type, grammar?, target_tm?,
        codon_taxid?, check_entry_vector?, entry_vector_role?}``.

    `template` is the source DNA sequence; `start`/`end` are 0-based
    half-open coords (wrap-aware: end < start means origin-spanning
    on a circular plasmid). `part_type` must be a position type in
    the named grammar (default `gb_l0`). When `part_type` is a
    coding type and `codon_taxid` resolves to a codon table,
    internal forbidden sites are silently repaired via synonymous
    substitution.

    If a singleton L0 entry vector is CONFIGURED for the grammar and its
    external acceptor overhangs differ from the grammar's category overhangs
    (a two-tier Golden-Braid UPD vector — external CTCG/TGAG vs category
    AATG/GCTT), the primers are automatically NESTED: the Type IIS cut presents
    the external pair so the fragment enters the vector, with the category pair
    one layer in (released later by the vector's own nested sites). The
    fragment's actual cut overhangs come back as ``result.entry_oh5`` /
    ``entry_oh3``. With no entry vector configured (or one whose overhangs
    already equal the category pair) the classic one-tier design is unchanged.

    Pass ``check_entry_vector: true`` to validate the designed part's 4-nt
    overhangs against the CONFIGURED entry vector for the grammar (agent-API
    feedback) — the design digests that vector, reads its acceptor overhangs,
    and reports whether the part will actually drop in, so a mismatch surfaces
    HERE instead of only at the clone step. ``entry_vector_role`` picks a
    Golden-Braid role (``Alpha1`` / ``Alpha2`` / ``Omega1`` / ``Omega2``;
    default ``""`` = the singleton L0 acceptor). The verdict rides under
    ``result.entry_vector_check`` (``compatible`` / ``acceptor_oh5`` /
    ``acceptor_oh3`` / ``part_oh5`` / ``part_oh3`` / ``note``); it's advisory
    and never fails the design.

    Returns the `_design_gb_primers` dict (insert_seq, primer pairs,
    mutations list, overhang labels).
    """
    template = payload.get("template") or payload.get("sequence")  # SC-G alias
    if not isinstance(template, str) or not template.strip():
        return ({"error": "missing or non-string 'template'"}, 400)
    template_clean = "".join(ch for ch in template.upper()
                              if ch in "ACGTRYWSMKBDHVN")
    if not template_clean:
        return ({"error": "no IUPAC bases in 'template'"}, 400)
    if len(template_clean) > _PAIRWISE_MAX_LEN:
        return ({"error": f"'template' exceeds "
                  f"{_PAIRWISE_MAX_LEN:,} bp cap"}, 413)
    start = _coerce_int(payload.get("start"), name="start")
    if isinstance(start, str):
        return ({"error": start}, 400)
    end = _coerce_int(payload.get("end"), name="end")
    if isinstance(end, str):
        return ({"error": end}, 400)
    n = len(template_clean)
    if not (0 <= start < n) or not (0 < end <= n):
        return ({"error": f"start/end out of range for "
                  f"{n}-bp template"}, 400)
    # 2026-05-27 (audit-5 domesticator M2): accept optional `strand`
    # parameter. The GUI's `_resolve_source` already respects the
    # feature strand (H1 fix); programmatic callers can now do the
    # same. Strand = -1 means the CDS is on the bottom strand; we
    # RC the slice before passing to `_design_gb_primers` so codon
    # repair runs in the right frame.
    strand = _coerce_int(payload.get("strand", 1), name="strand")
    if isinstance(strand, str) or strand not in (1, -1):
        return ({"error": "'strand' must be 1 or -1"}, 400)
    if strand == -1:
        # Wrap-aware slice + RC. Mirrors `_resolve_source`'s logic.
        if end < start:
            fwd_slice = (template_clean[start:n] + template_clean[:end])
        else:
            fwd_slice = template_clean[start:end]
        template_clean = _rc(fwd_slice)
        start = 0
        end = len(template_clean)
        n = len(template_clean)
    part_type = payload.get("part_type")
    if not isinstance(part_type, str) or not part_type:
        return ({"error": "missing 'part_type'"}, 400)
    gid = payload.get("grammar", "gb_l0")
    if not isinstance(gid, str):
        return ({"error": "'grammar' must be string"}, 400)
    grammar = _all_grammars().get(gid)
    if grammar is None:
        return ({"error": f"unknown grammar id {gid!r}"}, 404)
    target_tm = _coerce_float(payload.get("target_tm", 60.0),
                              name="target_tm")
    if isinstance(target_tm, str):
        return ({"error": target_tm}, 400)
    if not (40.0 <= target_tm <= 90.0):
        return ({"error": "'target_tm' must be in [40, 90] °C"}, 400)
    codon_raw = None
    codon_taxid = payload.get("codon_taxid")
    if codon_taxid is not None:
        if not isinstance(codon_taxid, str):
            return ({"error": "'codon_taxid' must be string"}, 400)
        entry = _codon_tables_get(codon_taxid)
        if entry is None:
            return ({"error": f"unknown codon_taxid {codon_taxid!r}"},
                    404)
        codon_raw = entry.get("raw")
    # Two-tier Golden-Braid nesting: derive the destination L0 acceptor's
    # EXTERNAL overhangs from the configured entry vector (role="" = the
    # singleton domestication vector) and nest the grammar's category overhangs
    # inside them, so the designed fragment actually drops into that vector.
    # None (no vector configured / not cleanly digestible) → classic one-tier.
    enzyme = grammar.get("enzyme") if isinstance(grammar, dict) else None
    entry_overhangs = (_entry_vector_acceptor_overhangs(gid, "", enzyme)
                       if enzyme else None)
    shape_warning = (_agent_entry_vector_shape_warning(gid, grammar, enzyme)
                     if enzyme and entry_overhangs is None else None)
    try:
        result = _design_gb_primers(
            template_clean, start, end, part_type,
            target_tm=target_tm, codon_raw=codon_raw, grammar=grammar,
            entry_overhangs=entry_overhangs,
        )
    except Exception as exc:
        _log.exception("agent design-gb-part: design failed")
        return ({"error": f"design failed: {_scrub_path(str(exc))}"}, 500)
    if isinstance(result, dict) and result.get("error"):
        return ({"error": result["error"]}, 422)
    # Optional entry-vector compatibility check (agent-API feedback): does the
    # part's (oh5, oh3) actually match the configured acceptor? Advisory —
    # attached to the result, never fails the design.
    if isinstance(result, dict) and _payload_bool(payload,
                                                  "check_entry_vector", False):
        role = payload.get("entry_vector_role", "") or ""
        if not isinstance(role, str):
            return ({"error": "'entry_vector_role' must be a string"}, 400)
        try:
            result["entry_vector_check"] = _agent_entry_vector_check(
                grammar, gid, role,
                {"oh5": result.get("entry_oh5") or result.get("oh5") or "",
                 "oh3": result.get("entry_oh3") or result.get("oh3") or ""})
        except Exception as exc:
            _log.exception("agent design-gb-part: entry-vector check failed")
            result["entry_vector_check"] = {
                "checkable": False,
                "note": f"entry-vector check failed: {_scrub_path(str(exc))}"}
    if shape_warning and isinstance(result, dict):
        result.setdefault("warnings", []).append(shape_warning)
    return {"ok": True, "result": result}


@_agent_endpoint("design-synthesis-fragment")
def _h_design_synthesis_fragment(app, payload):
    """Wrap a sequence in the correct nested overhangs so the directly-
    SYNTHESISED fragment (order it as a gBlock — no PCR) becomes a Level-0 part
    once cloned into the configured UPD/pUPD entry vector with the grammar's
    Type IIS enzyme. The direct-synthesis counterpart to ``design-gb-part``
    (which designs PCR domestication primers for an existing template).

    Body: ``{sequence, part_type?, oh5?, oh3?, grammar?="gb_l0"}``.
      * ``sequence`` — the insert to wrap (IUPAC DNA).
      * ``part_type`` — a grammar POSITION type (``CDS`` / ``Promoter`` /
        ``Terminator`` …) whose category overhangs flank the insert; OR
      * ``oh5`` / ``oh3`` — CUSTOM 4-nt category overhangs (override part_type).
      * ``grammar`` — cloning grammar id (default ``gb_l0``).

    Auto-nests exactly like ``design-gb-part``: if the grammar's configured L0
    entry vector exposes EXTERNAL overhangs that differ from the category pair
    (a two-tier UPD vector — e.g. external CTCG/TGAG vs category AATG/GCTT), the
    category pair nests inside so the fragment cuts to the vector's external
    overhangs. With no entry vector configured, the category overhangs are used
    directly (one-tier).

    Returns ``{ok, result}`` — result = ``{fragment, length, oh5, oh3,
    entry_oh5, entry_oh3, part_type, enzyme, nested, entry_vector,
    internal_sites}``. ``entry_oh5``/``entry_oh3`` are the fragment's ACTUAL
    Type IIS-cut overhangs (what enters the vector); ``internal_sites`` (when
    non-empty) flags grammar-forbidden recognition sites in the insert that make
    the fragment self-cut — scrub them (codon-optimise) before ordering."""
    seq, serr = _sanitize_bases(payload.get("sequence") or payload.get("template"))
    if serr is not None:
        return ({"error": f"'sequence': {serr}"}, 400)
    if not seq:
        return ({"error": "missing/empty 'sequence'"}, 400)
    if len(seq) > _PAIRWISE_MAX_LEN:
        return ({"error": f"'sequence' exceeds {_PAIRWISE_MAX_LEN:,} bp cap"}, 413)
    gid = payload.get("grammar", "gb_l0")
    if not isinstance(gid, str):
        return ({"error": "'grammar' must be a string"}, 400)
    grammar = _all_grammars().get(gid)
    if grammar is None:
        return ({"error": f"unknown grammar id {gid!r}"}, 404)
    # Category overhangs: explicit oh5/oh3 override a part_type lookup.
    part_type = payload.get("part_type") or ""
    if payload.get("oh5") is not None or payload.get("oh3") is not None:
        # `_sanitize_bases` permits full IUPAC; a Type IIS sticky end must be
        # ACGT-only (ambiguous bases won't ligate) — match the GUI modal's
        # ACGT filter so an agent/Babs caller can't design a non-cloneable frag.
        c5, e5 = _sanitize_bases(payload.get("oh5"), max_len=8)
        c3, e3 = _sanitize_bases(payload.get("oh3"), max_len=8)
        _acgt = set("ACGT")
        if (e5 is not None or e3 is not None or len(c5) != 4 or len(c3) != 4
                or not set(c5) <= _acgt or not set(c3) <= _acgt):
            return ({"error": "custom 'oh5'/'oh3' must each be exactly "
                     "4 ACGT bases"}, 400)
        cat5, cat3 = c5, c3
    elif part_type:
        if not isinstance(part_type, str):
            return ({"error": "'part_type' must be a string"}, 400)
        pos = _grammar_position_by_type(grammar, part_type)
        if pos is None:
            avail = ", ".join(p.get("type", "?")
                              for p in grammar.get("positions", []))
            return ({"error": f"part_type {part_type!r} not in grammar "
                     f"{gid!r}. Available: {avail}"}, 400)
        cat5, cat3 = pos.get("oh5", ""), pos.get("oh3", "")
        # A position with blank overhangs (malformed custom grammar) would yield
        # an un-cloneable "L0 part" with no fusion sites — reject like the modal
        # (which filters positions lacking oh5/oh3).
        if len(cat5) != 4 or len(cat3) != 4:
            return ({"error": f"grammar position {part_type!r} has no valid "
                     "4-nt fusion overhangs"}, 400)
    else:
        return ({"error": "supply either 'part_type' or custom "
                 "'oh5'+'oh3'"}, 400)
    enzyme = grammar.get("enzyme") or ""
    ext = _entry_vector_acceptor_overhangs(gid, "", enzyme) if enzyme else None
    shape_warning = (_agent_entry_vector_shape_warning(gid, grammar, enzyme)
                     if enzyme and ext is None else None)
    try:
        result = _build_synthesis_l0_fragment(
            seq, cat5, cat3, grammar=grammar,
            part_type=part_type, entry_overhangs=ext)
    except Exception as exc:
        _log.exception("agent design-synthesis-fragment: build failed")
        return ({"error": f"build failed: {_scrub_path(str(exc))}"}, 500)
    ev = _get_entry_vector(gid, "")
    result["entry_vector"] = (ev.get("name") if isinstance(ev, dict) else "") or ""
    # A 4+ nt 5' overhang ending in ATG CARRIES the start codon (Golden
    # Braid's AATG = A spacer + ATG), so a body that also opens on ATG
    # duplicates it. On the typed path `_fuse_overhang_body` collapses the
    # redundant one; a CUSTOM overhang has no part type, so the same insert
    # with the same overhangs came out 3 bp longer reading
    # `CTCG·AATG·ATG·…` — an extra Met, and [INV-136] through another door
    # (audit 2026-10-24). Custom overhangs mean VERBATIM, so this is said
    # rather than silently fixed — the same call the user made for the
    # force-fit warning, and the caller may genuinely want M-M.
    if (not part_type and cat5.upper().endswith("ATG") and len(cat5) >= 4
            and seq[:3].upper() == "ATG"):
        result.setdefault("warnings", []).append(
            f"the custom 5' overhang {cat5!r} ends in ATG, which IS the "
            f"start codon, and the body also opens on ATG — the fragment "
            f"carries two (M-M). Custom overhangs are taken verbatim, so "
            f"nothing was removed; drop the body's leading ATG to get the "
            f"single start codon a typed {('CDS')!r} part produces.")
    if shape_warning:
        result.setdefault("warnings", []).append(shape_warning)
    return {"ok": True, "result": result}


_AS_OFF_TARGET_MAX = 20          # named off-target templates per call
_AS_SEED_LEN = 12                # 3'-anchor length for a binding call


def _agent_design_allele_specific(template: str, payload,
                                  tm_profile: str = _TM_PROFILE_DEFAULT):
    """`design-primers` with ``mode: "allele_specific"``.

    Body: ``{template, variant_pos, alt_base?, orientation?="auto",
    partner_primer?, off_targets?, target_tm?=60, destabilize?=false,
    circular?=false, tm_profile?}`` — `tm_profile` puts `target_tm` and every
    reported Tm (the primer's and the partner's) on that profile's scale.

    Designs the DISCRIMINATING primer — the one whose 3'-terminal base sits on
    the variant — and reports how specific it actually is. ``off_targets`` is
    ``{name: sequence}`` (or a list of ``{name, sequence}``); every template
    given, plus the main one, is searched for 3'-seeded binding sites, because
    "this primer is allele-specific" is a claim about where it does NOT bind
    and cannot be made from the primer alone.

    ``partner_primer`` is the common (non-discriminating) primer of the pair;
    when given, its binding sites are reported too and the expected product
    size is computed.
    """
    variant_pos = _coerce_int(payload.get("variant_pos"), name="variant_pos")
    if isinstance(variant_pos, str):
        return ({"error": variant_pos}, 400)
    n = len(template)
    if not (0 <= variant_pos < n):
        return ({"error": f"'variant_pos' {variant_pos} out of range for a "
                          f"{n}-bp template"}, 400)
    alt_raw = payload.get("alt_base")
    alt_base = None
    if alt_raw is not None:
        if not isinstance(alt_raw, str) or len(alt_raw.strip()) != 1 \
                or alt_raw.strip().upper() not in "ACGT":
            return ({"error": "'alt_base' must be a single A/C/G/T base"}, 400)
        alt_base = alt_raw.strip().upper()
    orientation = payload.get("orientation", "auto")
    if orientation not in ("auto", "fwd", "rev"):
        return ({"error": "'orientation' must be 'auto', 'fwd' or 'rev'"}, 400)
    target_tm = _coerce_float(payload.get("target_tm", 60.0),
                              name="target_tm")
    if isinstance(target_tm, str):
        return ({"error": target_tm}, 400)
    if not (40.0 <= target_tm <= 90.0):
        return ({"error": "'target_tm' must be in [40, 90] °C"}, 400)
    circular = _payload_bool(payload, "circular", False)
    destabilize = _payload_bool(payload, "destabilize", False)

    best = _design_allele_specific_primer(
        template, variant_pos, alt_base=alt_base, orientation=orientation,
        target_tm=target_tm, destabilize=destabilize, circular=circular,
        tm_profile=tm_profile)
    if best is None:
        return ({"error": f"could not place an allele-specific primer at "
                          f"{variant_pos} — the template has fewer than "
                          f"{_AS_MIN_LEN} bases on the needed side (pass "
                          f"circular: true if it wraps)"}, 422)

    # ── Specificity: where ELSE does this 3' end anchor? ─────────────
    off_raw = payload.get("off_targets")
    templates: "list[tuple[str, str]]" = [("template", template)]
    if off_raw is not None:
        items = []
        if isinstance(off_raw, dict):
            items = list(off_raw.items())
        elif isinstance(off_raw, list):
            for e in off_raw:
                if not isinstance(e, dict):
                    return ({"error": "'off_targets' list entries must be "
                                      "{name, sequence} objects"}, 400)
                items.append((e.get("name"), e.get("sequence")))
        else:
            return ({"error": "'off_targets' must be {name: sequence} or a "
                              "list of {name, sequence}"}, 400)
        if len(items) > _AS_OFF_TARGET_MAX:
            return ({"error": f"too many off_targets (max "
                              f"{_AS_OFF_TARGET_MAX})"}, 413)
        for nm, sq in items:
            nm = _sanitize_label(nm, max_len=120) or "?"
            clean, err = _sanitize_bases(sq if isinstance(sq, str) else "")
            if err or not clean:
                return ({"error": f"off_target {nm!r} rejected: "
                                  f"{err or 'empty'}"}, 400)
            if len(clean) > _PAIRWISE_MAX_LEN:
                return ({"error": f"off_target {nm!r} exceeds "
                                  f"{_PAIRWISE_MAX_LEN:,} bp"}, 413)
            templates.append((nm, clean))

    def _covers(site, pos, total):
        """Does this footprint span `pos`, wrapping if circular?"""
        if total <= 0:
            return False
        off = (pos - site["foot_start"]) % total
        return off < site["length"]

    specificity: "list[dict]" = []
    n_intended = 0
    n_off = 0
    for name, seq in templates:
        try:
            sites = _primer_binding_sites(best["seq"], seq, len(seq),
                                          circular=circular,
                                          seed_len=_AS_SEED_LEN)
        except ValueError as exc:
            return ({"error": f"binding check on {name!r} failed: {exc}"}, 400)
        rows = []
        for s in sites:
            # The INTENDED site is the one on the main template whose
            # footprint covers the variant. Everything else with a full 3'
            # seed is a specificity risk, because the seed is precisely what
            # allele-specific PCR stakes its discrimination on.
            intended = (name == "template"
                        and _covers(s, variant_pos, len(seq)))
            if intended:
                n_intended += 1
            else:
                n_off += 1
            rows.append({"strand": s["strand"], "start": s["foot_start"],
                         "ident_pct": s["ident_pct"],
                         "mismatches": s["mismatches"],
                         "intended": intended})
        specificity.append({"name": name, "n_sites": len(sites),
                            "sites": rows[:10]})
    # A primer carrying the NON-reference allele should NOT exact-seed on the
    # reference template — that failure to bind IS the discrimination, so it
    # is reported as a property rather than as a missing site.
    discriminates = (n_intended == 0) and not best["matches_template"]
    n_extra = n_off

    partner = None
    partner_raw = payload.get("partner_primer")
    if partner_raw is not None:
        pseq, err = _sanitize_bases(partner_raw
                                    if isinstance(partner_raw, str) else "")
        if err or not pseq:
            return ({"error": f"'partner_primer' rejected: "
                              f"{err or 'empty'}"}, 400)
        try:
            psites = _primer_binding_sites(pseq, template, n,
                                           circular=circular,
                                           seed_len=_AS_SEED_LEN)
        except ValueError as exc:
            return ({"error": f"'partner_primer' check failed: {exc}"}, 400)
        product = None
        if psites:
            p0 = psites[0]
            if best["orientation"] == "fwd" and p0["strand"] == -1:
                product = (p0["foot_start"] + p0["length"]
                           - best["binding_start"]) % (n or 1)
            elif best["orientation"] == "rev" and p0["strand"] == 1:
                product = (best["binding_end"] - p0["foot_start"]) % (n or 1)
        partner = {
            # The default profile keeps the reading this field always had.
            "seq": pseq, "tm": (_primer_tm_safe(pseq)
                                if tm_profile == _TM_PROFILE_DEFAULT
                                else _primer_tm(pseq, tm_profile)),
            "n_sites": len(psites),
            "strand": (psites[0]["strand"] if psites else None),
            "product_size": product,
        }

    warnings: "list[str]" = []
    if best["clamp_note"]:
        warnings.append(best["clamp_note"])
    if n_extra > 0:
        warnings.append(f"{n_extra} additional 3'-seeded binding site(s) "
                        f"found — allele specificity depends on the 3' end "
                        f"being unique, so check the `specificity` block "
                        f"before ordering")
    if best["matches_template"] and alt_base is not None:
        warnings.append(f"'alt_base' {best['allele']} is the base the "
                        f"template already carries at {variant_pos} — this "
                        f"primer is specific for the REFERENCE allele")

    _log_event("primers.allele_specific", variant_pos=variant_pos,
               orientation=best["orientation"], gc_clamp=best["gc_clamp"],
               n_off_targets=len(templates) - 1, via="agent")
    return {"ok": True, "mode": "allele_specific", "tm_profile": tm_profile,
            "result": best,
            "specificity": specificity, "partner": partner,
            "gc_clamp": best["gc_clamp"], "clamp_note": best["clamp_note"],
            # `discriminates` True means the primer's 3' seed does NOT match
            # the reference template — the intended behaviour for a primer
            # designed against a non-reference allele, and the thing a caller
            # would otherwise have to infer from an empty site list.
            "discriminates": discriminates,
            "n_intended_sites": n_intended,
            "n_offtarget_sites": n_off,
            "warnings": warnings,
            "ignored": _agent_ignored_keys(payload, {
                "template", "sequence", "mode", "variant_pos", "alt_base",
                "orientation", "partner_primer", "off_targets", "target_tm",
                "destabilize", "circular", "tm_profile"})}


@_agent_endpoint("design-primers")
def _h_design_primers(app, payload):
    """Primer-pair design over a target region. Body:
    ``{template, start?, end?, mode?: "detection"|"cloning"|"generic"|"allele_specific",
        target_tm?: float, site_5?: str, site_3?: str, tm_profile?: str}``.

    Wraps `_design_detection_primers`, `_design_cloning_primers_raw`,
    and `_design_generic_primers`:

      * **detection** (default) — picks a diagnostic amplicon WITHIN
        the selected region (no overhangs). Returns `fwd_seq`/`rev_seq`
        + `product_size`. Needs a region ≥ the minimum product size.
      * **cloning** — requires `site_5` + `site_3` recognition-site
        strings and appends them to the primers as RE-cloning tails.
        Returns `fwd_full`/`rev_full` (tail + binding) + `fwd_binding`/
        `rev_binding`. For cloning-grammar overhangs (Golden Braid /
        MoClo Type IIS) use `design-gb-part` instead.
      * **generic** — binding-only primers (NO tails / RE sites /
        overhangs): the forward anneals at the region start, the
        reverse (reverse-complement) at the end. The whole amplicon is
        the selected region. Returns `fwd_seq`/`rev_seq` +
        `fwd_pos`/`rev_pos`. Needs ≥ 18 bp.

    All modes return `fwd_tm`/`rev_tm`. `tm_profile` (list-tm-profiles)
    puts `target_tm` and those Tms on one profile's scale in EVERY mode —
    ``primer3_default`` (the default, what the app shows) or
    ``benchling_compatible`` (Benchling's defaults, ~4-5 °C lower, so the
    same target designs longer arms); an unknown name is a 400. The primer
    dict is under `result`, with `mode` and `tm_profile` echoed alongside.

    Detection, cloning and generic responses also carry `qc` — the
    check-primer-pair thermodynamics of the designed pair (each primer's
    hairpin and self-dimers, the primer-dimer between them, the Tm
    difference, with `qc.warnings` flagging anything Primer3's own 47 °C
    structure limit would reject), the same check the Primer Design screen
    shows under a result.
    """
    template = payload.get("template") or payload.get("sequence")  # SC-G alias
    if not isinstance(template, str) or not template.strip():
        return ({"error": "missing or non-string 'template'"}, 400)
    template_clean = "".join(ch for ch in template.upper()
                              if ch in "ACGTRYWSMKBDHVN")
    if not template_clean:
        return ({"error": "no IUPAC bases in 'template'"}, 400)
    if len(template_clean) > _PAIRWISE_MAX_LEN:
        return ({"error": f"'template' exceeds "
                  f"{_PAIRWISE_MAX_LEN:,} bp cap"}, 413)
    # The Tm profile is read FIRST: allele-specific dispatches below, and a
    # profile it skipped would be one it silently ignored.
    tm_profile, err = _agent_tm_profile(payload)
    if err:
        return err
    # Allele-specific is dispatched BEFORE start/end are parsed: it is anchored
    # on a single base, not a region, so requiring a region it never uses would
    # be a mandatory parameter with no meaning.
    if payload.get("mode") == "allele_specific":
        return _agent_design_allele_specific(template_clean, payload,
                                             tm_profile)
    start = _coerce_int(payload.get("start"), name="start")
    if isinstance(start, str):
        return ({"error": start}, 400)
    end = _coerce_int(payload.get("end"), name="end")
    if isinstance(end, str):
        return ({"error": end}, 400)
    n = len(template_clean)
    if not (0 <= start < n) or not (0 < end <= n):
        return ({"error": f"start/end out of range for "
                  f"{n}-bp template"}, 400)
    mode = payload.get("mode", "detection")
    if mode not in ("cloning", "detection", "generic", "allele_specific"):
        return ({"error":
                  "'mode' must be 'cloning', 'detection', 'generic', or "
                  "'allele_specific'"},
                400)
    target_tm = _coerce_float(payload.get("target_tm", 60.0),
                              name="target_tm")
    if isinstance(target_tm, str):
        return ({"error": target_tm}, 400)
    if not (40.0 <= target_tm <= 90.0):
        return ({"error": "'target_tm' must be in [40, 90] °C"}, 400)
    try:
        if mode == "detection":
            result = _design_detection_primers(
                template_clean, start, end, target_tm=target_tm,
                tm_profile=tm_profile,
            )
        elif mode == "generic":
            # Binding-only primers (no tails / RE sites / overhangs): the
            # forward anneals at the region start, the reverse at the end.
            result = _design_generic_primers(
                template_clean, start, end, target_tm=target_tm,
                tm_profile=tm_profile,
            )
        else:
            site_5 = payload.get("site_5", "")
            site_3 = payload.get("site_3", "")
            if not isinstance(site_5, str) or not isinstance(site_3, str):
                return ({"error": "cloning mode requires 'site_5' + "
                          "'site_3' recognition-site strings"}, 400)
            result = _design_cloning_primers_raw(
                template_clean, start, end,
                site_5=site_5.upper(), site_3=site_3.upper(),
                target_tm=target_tm, tm_profile=tm_profile,
            )
    except Exception as exc:
        _log.exception("agent design-primers: design failed")
        return ({"error": f"design failed: {_scrub_path(str(exc))}"}, 500)
    if isinstance(result, dict) and result.get("error"):
        return ({"error": result["error"]}, 422)
    # The pair QC the Primer Design screen shows under a result: the whole
    # oligos' structures, the arms' Tms (cloning mode carries a 5' tail).
    qc = None
    try:
        if mode == "cloning":
            qc = _primer_pair_qc(result["fwd_full"], result["rev_full"],
                                 fwd_binding=result["fwd_binding"],
                                 rev_binding=result["rev_binding"],
                                 tm_profile=tm_profile)
        else:
            qc = _primer_pair_qc(result["fwd_seq"], result["rev_seq"],
                                 tm_profile=tm_profile)
    except (KeyError, TypeError, ValueError):
        _log.exception("agent design-primers: pair QC failed (%s)", mode)
    return {"ok": True, "mode": mode, "tm_profile": tm_profile,
            "result": result, "qc": qc}


def _agent_project_experiments_list(project):
    """SC-M-class: the experiments belonging to project `project`. Empty/None
    → the ACTIVE project (live); a named project → its OWN stored experiments
    (a real partition for reads), 404 if missing. Parallels
    `_agent_primer_collection_list`/`_agent_parts_bin_list`."""
    if project in (None, ""):
        return list(_load_experiments()), None
    if not isinstance(project, str):
        return None, ({"error": "'project' must be a string"}, 400)
    p = _find_project(project.strip())
    if p is None:
        return None, ({"error":
                        f"no experiment project named {project.strip()!r}"}, 404)
    return list(p.get("experiments") or []), None


@_agent_endpoint("list-experiments")
def _h_list_experiments(app, payload):
    """List entries in an experiment project's notebook. Pass ``{project: "X"}``
    to list only project X's own entries (SC-M); omit it for the active
    project. Returns id, title, tag list, timestamps + body byte length per
    entry (omits `body_md` itself to keep responses small — fetch via
    ``get-experiment``)."""
    src, perr = _agent_project_experiments_list(payload.get("project"))
    if perr is not None:
        return perr
    assert src is not None               # perr is None ⇒ src is populated
    out: "list[dict]" = []
    for e in src:
        body = e.get("body_md") or ""
        body_bytes = len(body.encode("utf-8", errors="replace")) \
            if isinstance(body, str) else 0
        out.append({
            "id":          e.get("id", ""),
            "title":       e.get("title", ""),
            "tags":        _tag_values(e.get("tags")),
            "created_at":  e.get("created_at", ""),
            "updated_at":  e.get("updated_at", ""),
            "body_bytes":  body_bytes,
            "attached_plasmid_ids": _as_str_list(
                e.get("attached_plasmid_ids")),
            "attached_gel_ids":     _as_str_list(e.get("attached_gel_ids")),
            "attached_actions":     _as_str_list(e.get("attached_actions")),
            "image_paths":          _as_str_list(e.get("image_paths")),
        })
    pj = payload.get("project")
    return {"experiments": out,
            "active_project": _get_active_project_name() or "",
            "project": (pj.strip() if isinstance(pj, str) and pj.strip()
                        else "")}


@_agent_endpoint("delete-experiment", write=True)
def _h_delete_experiment(app, payload):
    """Delete a notebook entry by id, optionally scoped to a ``{project}``.
    Without ``project`` it deletes from the active project; with ``project`` it
    removes from THAT named project (SC-M). Refuses (409) to delete from a named
    project while it's ACTIVE — switch away first. Removes the attachment dir
    (`_EXPERIMENTS_DIR/<id>/`) too. Body: ``{id, project?}``."""
    eid = _sanitize_experiment_id(payload.get("id"))
    if eid is None:
        return ({"error": "missing or invalid 'id'"}, 400)
    proj_in = payload.get("project")
    # Sweep #26: RMW under `_state._cache_lock`.
    with _state._cache_lock:
        if proj_in not in (None, ""):
            if not isinstance(proj_in, str):
                return ({"error": "'project' must be a string"}, 400)
            pname = proj_in.strip()
            if pname == (_get_active_project_name() or ""):
                return ({"error":
                          f"{pname!r} is the active experiment project — "
                          f"set-active-experiment-project to another before "
                          f"deleting from it, so the live mirror stays "
                          f"consistent"}, 409)
            projs = _load_experiment_projects()
            tgt = next((p for p in projs
                        if (p.get("name") or "") == pname), None)
            if tgt is None:
                return ({"error":
                          f"no experiment project named {pname!r}"}, 404)
            entries = tgt.get("experiments") or []
            new_entries = [e for e in entries if e.get("id") != eid]
            if len(new_entries) == len(entries):
                return ({"error":
                          f"no experiment with id {eid!r} in project "
                          f"{pname!r}"}, 404)
            tgt["experiments"] = new_entries
            err = _agent_save_or_500(
                lambda: _save_experiment_projects(projs),
                "experiment_projects")
            if err:
                return err
            try:
                _state._delete_experiment_attach_dir_hook(eid)
            except OSError as exc:
                _log.warning("agent delete-experiment: attach cleanup "
                             "failed: %s", exc)
            return {"ok": True, "id": eid, "remaining": len(new_entries),
                    "project": pname}
        entries = _load_experiments()
        new_entries = [e for e in entries if e.get("id") != eid]
        if len(new_entries) == len(entries):
            return ({"error": f"no experiment with id {eid!r}"}, 404)
        err = _agent_save_or_500(
            lambda: _save_experiments(new_entries), "Experiments",
        )
        if err:
            return err
    try:
        _state._delete_experiment_attach_dir_hook(eid)
    except OSError as exc:
        _log.warning(
            "agent delete-experiment: attach dir cleanup failed: %s",
            exc,
        )
    _log_event("experiments.delete", eid=eid, via="agent")
    return {"ok": True, "id": eid,
            "remaining": len(new_entries)}


@_agent_endpoint("move-experiment", write=True)
def _h_move_experiment(app, payload):
    """Move a notebook entry between projects without a create/delete round-trip
    (SC-M, the experiment analog of `move-primer`/`move-part`). Body:
    ``{id, to, from?}``. Removes the entry from ``from`` (auto-found if omitted;
    409 if it's in more than one project) and adds it to ``to`` — atomically.
    The active project's live mirror is re-synced when touched. 404 if the entry
    or a project is missing; 409 on an ambiguous id or an id already in ``to``."""
    if (derr := _agent_reject_dangerous_unknowns(
            payload, {"id", "to", "from"})) is not None:
        return derr
    eid = _sanitize_experiment_id(payload.get("id"))
    if eid is None:
        return ({"error": "missing or invalid 'id'"}, 400)
    to_in = payload.get("to")
    if not isinstance(to_in, str) or not to_in.strip():
        return ({"error": "missing 'to' (an experiment project name)"}, 400)
    to_name = to_in.strip()
    from_in = payload.get("from")
    with _state._cache_lock:
        projs = _load_experiment_projects()
        by_name = {(p.get("name") or ""): p for p in projs}
        active = _get_active_project_name() or ""
        if to_name not in by_name:
            return ({"error":
                      f"no experiment project named {to_name!r}; create it "
                      f"with create-experiment-project"}, 404)
        if isinstance(from_in, str) and from_in.strip():
            from_name = from_in.strip()
            if from_name not in by_name:
                return ({"error":
                          f"no experiment project named {from_name!r}"}, 404)
        elif from_in in (None, ""):
            cands = [pn for pn, p in by_name.items()
                     if any(e.get("id") == eid
                            for e in (p.get("experiments") or []))]
            if not cands:
                return ({"error": "experiment not found in any project"}, 404)
            if len(cands) > 1:
                return ({"error":
                          "experiment is in multiple projects — pass 'from'",
                          "projects": cands}, 409)
            from_name = cands[0]
        else:
            return ({"error": "'from' must be a string"}, 400)
        if from_name == to_name:
            return ({"error": f"experiment already in {to_name!r}"}, 409)
        src = by_name[from_name].get("experiments") or []
        idxs = [i for i, e in enumerate(src) if e.get("id") == eid]
        if not idxs:
            return ({"error":
                      f"experiment {eid!r} not found in {from_name!r}"}, 404)
        entry = dict(src[idxs[0]])
        tgt = by_name[to_name].setdefault("experiments", [])
        if any(e.get("id") == eid for e in tgt):
            return ({"error":
                      f"an experiment with id {eid!r} already exists in "
                      f"{to_name!r}"}, 409)
        del by_name[from_name]["experiments"][idxs[0]]
        tgt.append(entry)
        if (err := _agent_save_or_500(
                lambda: _save_experiment_projects(projs),
                "experiment_projects")) is not None:
            return err
        # Re-sync the live mirror if the ACTIVE project's entries changed.
        if active in (from_name, to_name) and active in by_name:
            ab = by_name[active].get("experiments") or []
            if (err := _agent_save_or_500(
                    lambda: _save_experiments(ab), "Experiments")) is not None:
                return err
    return {"ok": True, "id": eid, "from": from_name, "to": to_name,
            "ignored": _agent_ignored_keys(payload, {"id", "to", "from"})}


@_agent_endpoint("list-experiment-projects")
def _h_list_experiment_projects(app, payload):
    """List experiment projects + the currently active one.
    Returns project name, description, save-stamp, and entry count
    per project (no body content — fetch via ``list-experiments``
    after switching active)."""
    projs = _load_experiment_projects()
    out: "list[dict]" = []
    for p in projs:
        raw_entries = p.get("experiments") or []
        n = len(raw_entries) if isinstance(raw_entries, list) else 0
        out.append({
            "name":        p.get("name", ""),
            "description": p.get("description", ""),
            "saved":       p.get("saved", ""),
            "n_entries":   n,
        })
    return {"projects": out,
            "active": _get_active_project_name() or ""}


@_agent_endpoint("set-active-experiment-project", write=True)
def _h_set_active_experiment_project(app, payload):
    """Switch the active experiment project. Body: ``{name: str}``.
    Mirrors the GUI flow (invariant #43 + sweep #9): updates the
    active-pointer, forces a sync settings flush, then writes the
    target project's entries into `experiments.json`. Power-loss
    safe across the two writes."""
    name = payload.get("name")
    if not isinstance(name, str) or not name:
        return ({"error": "missing 'name'"}, 400)
    # Sweep #26 (2026-05-25): hold `_state._cache_lock` across the
    # (find-target → set-pointer → save-disk → null-cache) flow so
    # a concurrent `_save_experiments` from another thread can't
    # interleave: pre-fix the OTHER thread's save could complete +
    # reseat `_state._experiments_cache` between our `_safe_save_json` and
    # our `_state._experiments_cache = None`, leaving the
    # cache in the OTHER thread's freshly-saved state — which the
    # next `_load_experiments` would then return, masking our
    # project switch. RLock allows the nested re-entry from
    # `_settings_flush_sync` (which may touch `_set_setting`'s
    # locked path).
    with _state._cache_lock:
        target = _find_project(name)
        if target is None:
            return ({"error": f"no project named {name!r}"}, 404)
        # Push a previous failed mirror's work into the OUTGOING container
        # before the live file is rewritten (audit 2026-09-22).
        try:
            _flush_dirty_mirror_before_switch("experiments")
        except RuntimeError as exc:
            return ({"error": _scrub_path(str(exc))}, 500)
        raw_entries = target.get("experiments") or []
        if not isinstance(raw_entries, list):
            raw_entries = []
        target_entries = [e for e in raw_entries if isinstance(e, dict)]
        prev = _get_active_project_name()
        _set_active_project_name(name)
        _state._settings_flush_sync_hook()
        try:
            # [INV-83, sweep #27] Agent project-switch mirror-swap;
            # source-of-truth is experiment_projects.json.
            _safe_save_json_mirror(
                _state._EXPERIMENTS_FILE, target_entries, "Experiments",
            )
        except (OSError, RuntimeError) as exc:
            # Mirror failed AFTER the pointer moved — revert so the active name
            # and the live experiments.json can't disagree (the desync would
            # clobber the target project on the next save). [INV-161]
            _set_active_project_name(prev)
            _state._settings_flush_sync_hook()
            _notify_save_failure(
                _state._LIVE_APP_REF.get(), "Experiments", exc,
            )
            return ({"error": f"save failed: {_scrub_path(str(exc))}"}, 500)
        _state._experiments_cache = None
    return {"ok": True, "active": name,
            "n_entries": len(target_entries)}


@_agent_endpoint("rename-experiment-project", write=True)
def _h_rename_experiment_project(app, payload):
    """Rename a project. Body: ``{name: str, new_name: str}``. If
    the renamed project is the active one, the active-pointer
    follows so subsequent ``_save_experiments`` mirrors land in the
    correct slot."""
    old = payload.get("name")
    if not isinstance(old, str) or not old.strip():
        return ({"error": "missing 'name'"}, 400)
    old = old.strip()
    new = _sanitize_label(payload.get("new_name"), max_len=200)
    if not new:
        return ({"error": "missing 'new_name'"}, 400)
    if old == new:
        return ({"error": "old and new names are identical"}, 400)
    # Sweep #26: RMW under `_state._cache_lock`.
    with _state._cache_lock:
        projs = _load_experiment_projects()
        if not any((p.get("name") or "").strip() == old for p in projs):
            return ({"error": f"no project named {old!r}"}, 404)
        if any((p.get("name") or "").strip() == new for p in projs):
            return ({"error": f"name {new!r} already taken"}, 409)
        for p in projs:
            if p.get("name") == old:
                p["name"]  = new
                p["saved"] = _date.today().isoformat()
                break
        err = _agent_save_or_500(
            lambda: _save_experiment_projects(projs),
            "Experiment projects",
        )
        if err:
            return err
        if _get_active_project_name() == old:
            _set_active_project_name(new)
            _state._settings_flush_sync_hook()
    _log_event("project.renamed", old=old, new=new, via="agent")
    return {"ok": True, "name": new}


@_agent_endpoint("delete-experiment-project", write=True)
def _h_delete_experiment_project(app, payload):
    """Delete a project + its entries. Body: ``{name: str}``.
    Refuses to delete the last remaining project (matches the GUI
    last-project guard). If the deleted project was active,
    promotes the first remaining project to active."""
    name = payload.get("name")
    if not isinstance(name, str) or not name.strip():
        return ({"error": "missing 'name'"}, 400)
    name = name.strip()
    # Sweep #26: RMW under `_state._cache_lock`.
    with _state._cache_lock:
        projs = _load_experiment_projects()
        if not any((p.get("name") or "").strip() == name for p in projs):
            return ({"error": f"no project named {name!r}"}, 404)
        if len(projs) <= 1:
            return ({"error":
                      "cannot delete the last remaining project"}, 409)
        was_active = _get_active_project_name() == name
        new_projs = [p for p in projs if p.get("name") != name]
        err = _agent_save_or_500(
            lambda: _save_experiment_projects(new_projs),
            "Experiment projects",
        )
        if err:
            return err
        # The auto-promote + mirror-swap must stay under the same
        # _state._cache_lock hold (RLock, so the inner load/save re-enter
        # safely) — otherwise a concurrent _save_experiments can
        # reseat the cache between our save and the cache-null below,
        # desyncing cache from disk. Matches the locked UI sibling
        # ExperimentProjectsPickerModal._do_delete.
        promoted = ""
        if was_active and new_projs:
            promoted = new_projs[0].get("name") or ""
            _set_active_project_name(promoted)
            _state._settings_flush_sync_hook()
            raw_entries = new_projs[0].get("experiments") or []
            if not isinstance(raw_entries, list):
                raw_entries = []
            target_entries = [
                e for e in raw_entries if isinstance(e, dict)
            ]
            try:
                # [INV-83, sweep #27] Agent project-delete auto-promotes;
                # mirror-swap to the promoted project's entries.
                _safe_save_json_mirror(
                    _state._EXPERIMENTS_FILE, target_entries, "Experiments",
                )
            except (OSError, RuntimeError) as exc:
                # The primary source-of-truth write (the projects file) already
                # succeeded above; this mirror self-heals on the next reload.
                # Log it rather than swallowing silently so a recurring failure
                # is at least visible in the diagnostic trail.
                _log.warning(
                    "agent project-delete: mirror-swap to promoted project "
                    "failed (self-heals on next reload): %s", exc)
            _state._experiments_cache = None
    _log_event("project.deleted", name=name, via="agent",
                promoted=promoted)
    return {"ok": True, "name": name, "promoted": promoted}


# ── Notebook search / backlinks / protocol / export (2026-09-17) ────────────
# The read side of the lab notebook. Until these landed, the `attached_*`
# xrefs were rebuilt on every save and read by nothing, and the only way to
# find an entry by its contents was to `get-experiment` each id in turn.

def _agent_experiment_rows(payload) -> "tuple[list[tuple[str, dict]] | None, tuple | None]":
    """`[(project, entry), …]` for the scope named in `payload`.

    ``{project: "X"}`` scopes to one project, ``{all_projects: true}``
    spans every project, and the default is the active project only —
    the same scoping `list-experiments` uses, plus the cross-project
    option the GUI's Ctrl+F search has.
    """
    if _payload_bool(payload, "all_projects", False):
        if payload.get("project"):
            return None, ({"error": "pass 'project' or 'all_projects', "
                                     "not both"}, 400)
        return _iter_all_experiments(), None
    src, perr = _agent_project_experiments_list(payload.get("project"))
    if perr is not None:
        return None, perr
    assert src is not None
    pname = payload.get("project") or (_get_active_project_name() or "")
    return [(pname, e) for e in src], None


def _agent_experiment_hit(project: str, entry: dict, *,
                           fields=(), snippet: str = "") -> dict:
    """Search-result row. Carries no `body_md` (a hit list of 1 MB bodies
    is not a response) — `get-experiment` fetches the text."""
    body = entry.get("body_md") or ""
    return {
        "id":         entry.get("id", ""),
        "title":      entry.get("title", ""),
        "project":    project,
        "tags":       _tag_values(entry.get("tags")),
        "created_at": entry.get("created_at", ""),
        "updated_at": entry.get("updated_at", ""),
        "body_bytes": len(body.encode("utf-8", errors="replace"))
                      if isinstance(body, str) else 0,
        "matched_in": list(fields),
        "snippet":    snippet,
    }


@_agent_endpoint("search-experiments")
def _h_search_experiments(app, payload):
    """Full-text search across notebook entries. Body:
    ``{query?: str, tags?: list[str], project?: str,
       all_projects?: bool, limit?: int}``.

    `query` terms must ALL appear, in the title, tags or body (AND
    across terms, OR across fields) — so ``"gibson failed"`` finds the
    Gibson entry that mentions failure without matching every entry
    that says "gibson". `tags` narrows to entries carrying ALL the named
    tags and works on its own, which is the "show me every Gibson entry"
    browse. Returns `matched_in` (which fields hit) and a `snippet` of
    body context per row; `body_md` itself comes from
    ``get-experiment``."""
    rows, err = _agent_experiment_rows(payload)
    if err is not None:
        return err
    assert rows is not None
    query = payload.get("query") or ""
    if not isinstance(query, str):
        return ({"error": "'query' must be a string"}, 400)
    tags = payload.get("tags") or []
    if not isinstance(tags, list):
        return ({"error": "'tags' must be a list of strings"}, 400)
    # An EMPTY tag is not a criterion. `tags: [""]` passed the "did you give me
    # anything" check and then matched every entry, so a filter returned the whole
    # notebook and read as a search result (audit 2026-09-22) — while the
    # equivalent `tags: []` correctly 400s. Drop the blanks, then re-check.
    tags = [t for t in tags if isinstance(t, str) and t.strip()]
    if not query.strip() and not tags:
        return ({"error": "pass 'query' and/or 'tags' — an empty tag is not a "
                          "filter, and searching with no criteria would return "
                          "the whole notebook"}, 400)
    limit = _coerce_int(payload.get("limit", 200), name="limit")
    if isinstance(limit, str):
        return ({"error": limit}, 400)
    limit = max(1, min(2000, limit))
    # Search per project so each hit keeps naming the project it came
    # from, then re-rank globally (score, then recency).
    grouped: "dict[str, list[dict]]" = {}
    for proj, e in rows:
        grouped.setdefault(proj, []).append(e)
    scored: "list[tuple[int, float, str, dict, list]]" = []
    for proj, entries in grouped.items():
        for h in _experiment_search(entries, query, tags=tags):
            scored.append((h["score"],
                           _iso_instant(h["entry"].get("updated_at")),
                           proj, h["entry"], h["fields"]))
    scored.sort(key=lambda s: (s[0], s[1]), reverse=True)
    terms = _experiment_search_terms(query)
    out = [
        _agent_experiment_hit(
            proj, e, fields=fields,
            snippet=_experiment_snippet(e.get("body_md"), terms),
        )
        for _sc, _up, proj, e, fields in scored[:limit]
    ]
    return {"experiments": out, "count": len(out),
            "truncated": len(scored) > limit,
            "scope": ("all" if _payload_bool(payload, "all_projects", False)
                      else (payload.get("project")
                            or _get_active_project_name() or ""))}


@_agent_endpoint("experiment-backlinks")
def _h_experiment_backlinks(app, payload):
    """Which notebook entries reference an object — the reverse of the
    `@plasmid` / `!action` / `&gel` body tags. Body:
    ``{ref: str | list[str], kind?: "plasmid"|"action"|"gel",
       project?: str, all_projects?: bool}``.

    `ref` accepts a list so a plasmid can be asked for by BOTH its
    library entry id and its display name: the GUI's `Plasmid ref`
    button writes the id, while a hand-typed `@ref` is usually the name.
    Matching is case-insensitive.

    Refs are re-extracted from each body rather than read from the
    stored `attached_*` xref — the xref is rebuilt on every save, but a
    hand-edited `experiments.json` can carry a stale one, and answering
    "nothing references that" when something does is the failure this
    endpoint exists to prevent."""
    ref = payload.get("ref")
    refs = [ref] if isinstance(ref, str) else ref
    if not isinstance(refs, list) or not any(
            isinstance(r, str) and r.strip() for r in refs):
        return ({"error": "missing 'ref' (string or list of strings)"}, 400)
    kind = payload.get("kind") or "plasmid"
    if kind not in ("plasmid", "action", "gel"):
        return ({"error": "'kind' must be one of "
                           "plasmid, action, gel"}, 400)
    rows, err = _agent_experiment_rows(payload)
    if err is not None:
        return err
    assert rows is not None
    grouped: "dict[str, list[dict]]" = {}
    for proj, e in rows:
        grouped.setdefault(proj, []).append(e)
    out: "list[dict]" = []
    for proj, entries in grouped.items():
        for e in _experiments_referencing(entries, refs, kind=kind):
            out.append(_agent_experiment_hit(proj, e))
    out.sort(key=lambda h: _iso_instant(h.get("updated_at")), reverse=True)
    return {"experiments": out, "count": len(out), "kind": kind,
            "ref": [r for r in refs if isinstance(r, str) and r.strip()]}


@_agent_endpoint("get-plasmid-protocol")
def _h_get_plasmid_protocol(app, payload):
    """A plasmid's recorded construction history as a bench protocol.
    Body: ``{id: str, collection?: str}``.

    Reads the same `_history_build_steps` the History viewer renders, so
    the answer is what the program actually recorded doing — not a
    reconstruction. Returns the structured `steps` AND a `markdown`
    rendering ready to paste into a notebook entry.

    Only names that resolve in the library become `@refs` in the
    markdown; the rest stay inline code, so the protocol never plants a
    dangling ref. Steps the program never saw — transformation,
    miniprep, sequencing — are absent by construction; use
    ``experiment-step-template`` for those."""
    key = payload.get("id") or payload.get("name")
    if not isinstance(key, str) or not key.strip():
        return ({"error": "missing 'id'"}, 400)
    key = key.strip()
    coll = payload.get("collection")
    if coll is not None and not isinstance(coll, str):
        return ({"error": "'collection' must be a string"}, 400)
    hits = _agent_scan_library_for_key(key, coll)
    if not hits:
        return ({"error": f"no library plasmid named {key!r}"
                           + (f" in collection {coll!r}" if coll else "")},
                404)
    _coll_name, entry = hits[0]
    name = entry.get("name") or key
    history_xml = entry.get("history_xml")
    if not history_xml:
        return ({"error": f"no construction history recorded for {name!r}"},
                404)
    try:
        root = _parse_commercialsaas_history(history_xml)
    except ValueError as exc:
        return ({"error": f"malformed history: {exc}"}, 422)
    if root is None:
        return ({"error": f"history for {name!r} is empty"}, 404)
    steps = _history_build_steps(root)
    known: "set[str]" = set()
    for s in steps:
        cands = [s.get("product"), s.get("backbone")]
        cands += list(s.get("inputs") or [])
        for c in cands:
            if (isinstance(c, str) and c and c not in known
                    and _experiment_ref_token_ok(c)
                    and _agent_scan_library_for_key(c)):
                known.add(c)
    return {
        "plasmid": name,
        "collection": _coll_name,
        "n_steps": len(steps),
        "steps": [
            {"op": s.get("op", ""), "product": s.get("product", ""),
             "inputs": list(s.get("inputs") or []),
             "backbone": s.get("backbone", ""),
             "enzymes": list(s.get("enzymes") or []),
             "where": s.get("where", ""),
             "seq_len": s.get("seq_len", 0),
             "circular": bool(s.get("circular"))}
            for s in steps
        ],
        "markdown": _protocol_steps_markdown(
            steps, product=name, known_ids=known),
    }


@_agent_endpoint("experiment-step-template")
def _h_experiment_step_template(app, payload):
    """A heading-per-step skeleton for the named bench actions. Body:
    ``{actions: list[str], heading?: str}``.

    The counterpart to ``get-plasmid-protocol``: that one emits what the
    program DID, this one emits the steps you are ABOUT to do, as empty
    headings carrying their `!action` tags in catalog order. Unknown
    action ids are accepted (the catalog is curated, not enforced) and
    titled by the id. Returns `markdown` to prepend/append to a body via
    ``update-experiment``; ``list-experiment-actions`` names the
    catalog."""
    actions = payload.get("actions")
    if not isinstance(actions, list) or not any(
            isinstance(a, str) and a.strip() for a in actions):
        return ({"error": "missing 'actions' (list of action ids)"}, 400)
    heading = payload.get("heading") or ""
    if not isinstance(heading, str):
        return ({"error": "'heading' must be a string"}, 400)
    picked = [a.strip() for a in actions
              if isinstance(a, str) and a.strip()]
    known = {row[1] for row in _EXPERIMENT_ACTIONS}
    md = _experiment_template_markdown(
        picked, _EXPERIMENT_ACTIONS, heading=heading,
    )
    return {"markdown": md, "actions": picked,
            "unknown_actions": [a for a in picked if a not in known]}


@_agent_endpoint("list-experiment-actions")
def _h_list_experiment_actions(app, payload):
    """The curated bench-action catalog behind the `!<id>` body tags —
    `[{group, id, description}, …]`. Curated, not enforced: a body may
    carry any `!my-step` tag that matches the ref pattern."""
    return {"actions": [
        {"group": g, "id": a, "description": d}
        for g, a, d in _EXPERIMENT_ACTIONS
    ], "count": len(_EXPERIMENT_ACTIONS)}


@_agent_endpoint("export-experiment")
def _h_export_experiment(app, payload):
    """Render a notebook entry — or a whole project — as a document.
    Body: ``{id?: str, project?: str, format?: "markdown"|"html"}``.

    Returns the document TEXT rather than writing a file, so the caller
    chooses the destination (and no agent path-safety check is needed).

    Markdown copies each body verbatim — cross-ref sigils intact, so an
    exported entry pastes back into a new one with working refs — and
    adds a metadata header, a resolved References block and the
    attachment list around it. HTML renders the documented markdown
    subset into a standalone page with the stylesheet inlined.

    Image attachments are referenced by their stored filename; the
    bytes are not embedded (that is the GUI export's job, where the
    attachment directory is at hand). Use ``get-experiment`` +
    ``list-experiments`` for the raw fields."""
    # Type-check BEFORE `.lower()`: `(payload.get("format") or "markdown")`
    # passes a truthy non-string straight through, so `{"format": 1}` used
    # to raise AttributeError — a 500 where a 400 belongs (found by
    # junk-payload fuzzing, 2026-09-17).
    fmt_raw = payload.get("format")
    if fmt_raw is None or fmt_raw == "":
        fmt_raw = "markdown"
    if not isinstance(fmt_raw, str):
        return ({"error": "'format' must be a string "
                           "('markdown' or 'html')"}, 400)
    fmt = fmt_raw.lower()
    if fmt not in ("markdown", "md", "html"):
        return ({"error": "'format' must be 'markdown' or 'html'"}, 400)
    eid_in = payload.get("id")
    src, perr = _agent_project_experiments_list(payload.get("project"))
    if perr is not None:
        return perr
    assert src is not None
    project = payload.get("project") or (_get_active_project_name() or "")
    if eid_in is not None:
        eid = _sanitize_experiment_id(eid_in)
        if eid is None:
            return ({"error": "invalid 'id'"}, 400)
        entry = next((e for e in src if e.get("id") == eid), None)
        if entry is None:
            return ({"error": f"no experiment with id {eid!r}"
                               + (f" in project {project!r}" if project
                                  else "")}, 404)
        entries = [entry]
    else:
        entries = sorted(src, key=lambda e: _iso_instant(e.get("updated_at")),
                          reverse=True)
        if not entries:
            return ({"error": "no entries to export"}, 404)
    if fmt == "html":
        text = _experiment_html_document(
            entries,
            title=(entries[0].get("title") if len(entries) == 1
                    else project),
            project=project,
        )
    elif len(entries) == 1:
        text = _experiment_markdown_document(entries[0], project=project)
    else:
        text = _experiment_project_markdown(entries, project=project)
    return {"format": "html" if fmt == "html" else "markdown",
            "project": project, "n_entries": len(entries),
            "bytes": len(text.encode("utf-8", errors="replace")),
            "document": text}


@_agent_endpoint("duplicate-experiment", write=True)
def _h_duplicate_experiment(app, payload):
    """Copy a notebook entry under a fresh id — "start from the write-up
    I already have". Body: ``{id: str, title?: str}``.

    Operates on the ACTIVE project only, and refuses a ``project`` key
    rather than quietly duplicating whatever shares that id in the
    active project: unlike `create-experiment`, this both READS and
    WRITES, and doing that against a non-active project's stored entries
    while the live mirror holds the active one is the desync `[INV-161]`
    guards. Switch with ``set-active-experiment-project``, or duplicate
    here and ``move-experiment`` the copy.

    Image attachments are deliberately NOT copied: they live in a
    per-entry directory keyed by entry id, so carrying the paths over
    would point the copy into the ORIGINAL's directory — deleting either
    entry would then break the other's images. `attachments_copied` is
    always false and says so rather than leaving the caller to find
    out."""
    eid = _sanitize_experiment_id(payload.get("id"))
    if eid is None:
        return ({"error": "missing or invalid 'id'"}, 400)
    if payload.get("project"):
        return ({"error":
                  "duplicate-experiment works on the ACTIVE project only — "
                  "set-active-experiment-project first, or duplicate here "
                  "and move-experiment the copy"}, 400)
    title = payload.get("title")
    if title is not None and not isinstance(title, str):
        return ({"error": "'title' must be a string"}, 400)
    # Sweep #26: RMW under `_state._cache_lock`.
    with _state._cache_lock:
        entries = _load_experiments()
        src = next((e for e in entries if e.get("id") == eid), None)
        if src is None:
            return ({"error": f"no experiment with id {eid!r}"}, 404)
        new_id = _new_experiment_id(
            {i for i in (e.get("id") for e in entries)
             if isinstance(i, str)})
        copy = _experiment_duplicate(src, new_id=new_id, title=title)
        entries.append(copy)
        err = _agent_save_or_500(lambda: _save_experiments(entries),
                                  "experiments")
        if err:
            return err
    _log_event("experiments.duplicated", src=eid, eid=new_id, via="agent")
    return {"ok": True, "id": new_id, "source_id": eid,
            "title": copy.get("title", ""),
            "attachments_copied": False,
            "n_entries": len(entries)}


@_agent_endpoint("get-enzyme-collection")
def _h_get_enzyme_collection(app, payload):
    """Return one enzyme collection by `name`. Body: ``{name}``."""
    name = payload.get("name")
    if not isinstance(name, str) or not name.strip():
        return ({"error": "missing or non-string 'name'"}, 400)
    name = name.strip()
    coll = _find_enzyme_collection(name)
    if coll is None:
        return ({"error": f"unknown enzyme collection {name!r}"}, 404)
    return {"ok": True, "collection": coll}


@_agent_endpoint("update-enzyme-collection", write=True)
def _h_update_enzyme_collection(app, payload):
    """Replace an existing enzyme collection by `name`. Body:
    ``{name, enzymes?: [str, ...], new_name?: str}``. ``new_name``
    renames the collection (and updates the active pointer if it
    matched). Omitting ``enzymes`` keeps the existing list."""
    name = payload.get("name")
    if not isinstance(name, str) or not name.strip():
        return ({"error": "missing or non-string 'name'"}, 400)
    name = name.strip()
    new_name = payload.get("new_name")
    if new_name is not None:
        new_name = _sanitize_label(new_name, max_len=200)
        if not new_name:
            return ({"error": "'new_name' must be a non-empty string"}, 400)
    enzymes_arg = payload.get("enzymes")
    if enzymes_arg is not None:
        if not isinstance(enzymes_arg, list) or not all(
                isinstance(e, str) for e in enzymes_arg):
            return ({"error":
                      "'enzymes' must be a list of strings"}, 400)
    # Sweep #25: full RMW under `_state._cache_lock` (see
    # `_h_create_custom_enzyme` docstring for rationale).
    with _state._cache_lock:
        entries = _load_enzyme_collections()
        for i, e in enumerate(entries):
            if e.get("name") == name:
                updated = dict(e)
                if new_name is not None:
                    # Reject rename onto an already-taken name.
                    if new_name != name and any(
                            x.get("name") == new_name for x in entries):
                        return ({"error":
                                  f"name {new_name!r} already exists"}, 409)
                    updated["name"] = new_name
                if enzymes_arg is not None:
                    updated["enzymes"] = sorted(set(enzymes_arg))
                entries[i] = updated
                if (err := _agent_save_or_500(
                        lambda: _save_enzyme_collections(entries),
                        "Enzyme collections")) is not None:
                    return err
                # Update active pointer on rename.
                if new_name is not None and new_name != name and \
                        _get_active_enzyme_collection_name() == name:
                    _set_active_enzyme_collection_name(new_name)
                return {"ok": True, "name": updated["name"]}
    return ({"error": f"unknown enzyme collection {name!r}"}, 404)


@_agent_endpoint("delete-enzyme-collection", write=True)
def _h_delete_enzyme_collection(app, payload):
    """Delete an enzyme collection by `name`. If the deleted
    collection was the active one, clears the active pointer."""
    name = payload.get("name")
    if not isinstance(name, str) or not name.strip():
        return ({"error": "missing or non-string 'name'"}, 400)
    name = name.strip()
    # Sweep #25: full RMW under `_state._cache_lock` (see
    # `_h_create_custom_enzyme` docstring for rationale).
    with _state._cache_lock:
        entries = _load_enzyme_collections()
        new_entries = [e for e in entries if e.get("name") != name]
        if len(new_entries) == len(entries):
            return ({"error": f"unknown enzyme collection {name!r}"}, 404)
        if (err := _agent_save_or_500(
                lambda: _save_enzyme_collections(new_entries),
                "Enzyme collections")) is not None:
            return err
    if _get_active_enzyme_collection_name() == name:
        _set_active_enzyme_collection_name(None)
    return {"ok": True, "name": name}


@_agent_endpoint("get-active-enzyme-collection")
def _h_get_active_enzyme_collection(app, payload):
    """Return the currently active enzyme collection name (or
    ``None`` if no collection is active — the scanner then uses the
    full catalog)."""
    return {"ok": True, "name": _get_active_enzyme_collection_name()}


# Read-only `get-active-*` counterparts for the `set-active-*` family.
# Pre-2026-06-22 only enzyme-collection had a getter, so an agent had to
# infer the active item from list flags to no-op safely. Each getter
# mirrors its setter's response key.


@_agent_endpoint("get-active-collection")
def _h_get_active_collection(app, payload):
    """Return the active plasmid collection name (or ``None`` if none is
    active). Read-only counterpart to ``set-active-collection``."""
    return {"ok": True, "name": _get_active_collection_name()}


@_agent_endpoint("get-active-codon-table")
def _h_get_active_codon_table(app, payload):
    """Return the active codon-table taxid preference (empty string if
    unset → Synthesis falls back to the first registry entry, K12 by
    convention). Counterpart to ``set-active-codon-table``."""
    return {"ok": True, "taxid": _get_setting("active_codon_table", "")}


@_agent_endpoint("get-active-primer-collection")
def _h_get_active_primer_collection(app, payload):
    """Return the active primer collection name (or ``None``).
    Counterpart to ``set-active-primer-collection``."""
    return {"ok": True, "name": _get_active_primer_collection_name()}


@_agent_endpoint("get-active-parts-bin")
def _h_get_active_parts_bin(app, payload):
    """Return the active parts-bin name (or ``None``). Counterpart to
    ``set-active-parts-bin``."""
    return {"ok": True, "name": _get_active_parts_bin_name()}


@_agent_endpoint("get-active-experiment-project")
def _h_get_active_experiment_project(app, payload):
    """Return the active experiment-project name (or ``None``).
    Counterpart to ``set-active-experiment-project``."""
    return {"ok": True, "name": _get_active_project_name()}


@_agent_endpoint("get-active-hmm-database")
def _h_get_active_hmm_database(app, payload):
    """Return the active HMM database id (empty string if unset).
    Counterpart to ``set-active-hmm-database``."""
    return {"ok": True, "active": _get_setting("hmm_db_active_id", "")}


@_agent_endpoint("set-active-enzyme-collection", write=True)
def _h_set_active_enzyme_collection(app, payload):
    """Set or clear the active enzyme collection pointer. Body:
    ``{name: str | null}`` — ``null`` clears the pointer. Refuses
    names that don't resolve to an existing collection."""
    name = payload.get("name")
    if name is not None and (not isinstance(name, str) or not name.strip()):
        return ({"error":
                  "'name' must be a non-empty string or null"}, 400)
    if isinstance(name, str):
        name = name.strip()
        if _find_enzyme_collection(name) is None:
            return ({"error":
                      f"unknown enzyme collection {name!r}"}, 404)
    _set_active_enzyme_collection_name(name)
    return {"ok": True, "name": name}


# The protocol / labware active pointers, `[INV-254]`. Every other collection
# type had this pair; these two were reachable only through `set-setting`,
# which checked the NAME'S FORMAT and never that the collection existed.
# Mirrors the enzyme-collection pair above exactly, including `null` to clear.


@_agent_endpoint("get-active-protocol-collection")
def _h_get_active_protocol_collection(app, payload):
    """Return the active protocol-collection name (``""`` when none is
    selected). The AUTOLAB workbench saves and lists protocols against it."""
    return {"ok": True, "name": _get_active_protocol_collection_name()}


@_agent_endpoint("set-active-protocol-collection", write=True)
def _h_set_active_protocol_collection(app, payload):
    """Set or clear the active protocol collection. Body:
    ``{name: str | null}`` — ``null`` clears the pointer. Refuses a name that
    does not resolve to an existing collection."""
    name = payload.get("name")
    if name is not None and (not isinstance(name, str) or not name.strip()):
        return ({"error": "'name' must be a non-empty string or null"}, 400)
    if isinstance(name, str):
        name = name.strip()
        if _find_protocol_collection(name) is None:
            return ({"error": f"unknown protocol collection {name!r}"}, 404)
    _set_active_protocol_collection_name(name or "")
    return {"ok": True, "name": name or ""}


@_agent_endpoint("get-active-labware-collection")
def _h_get_active_labware_collection(app, payload):
    """Return the active labware-collection name (``""`` when none is
    selected). Custom labware definitions are grouped by it."""
    return {"ok": True, "name": _get_active_labware_collection_name()}


@_agent_endpoint("set-active-labware-collection", write=True)
def _h_set_active_labware_collection(app, payload):
    """Set or clear the active labware collection. Body:
    ``{name: str | null}`` — ``null`` clears the pointer. Refuses a name that
    does not resolve to an existing collection."""
    name = payload.get("name")
    if name is not None and (not isinstance(name, str) or not name.strip()):
        return ({"error": "'name' must be a non-empty string or null"}, 400)
    if isinstance(name, str):
        name = name.strip()
        if _find_labware_collection(name) is None:
            return ({"error": f"unknown labware collection {name!r}"}, 404)
    _set_active_labware_collection_name(name or "")
    return {"ok": True, "name": name or ""}


@_agent_endpoint("auto-detect-entry-vectors", write=True)
def _h_auto_detect_entry_vectors(app, payload):
    """Run the Type-IIS-digest auto-detection pass across every
    library entry and bind newly-detected acceptors to their grammar
    roles. Body: ``{grammar_ids?: list[str] = <all>}``.

    Sacred — existing user bindings are NEVER clobbered (invariant
    #47). Returns the consolidated ``summary`` string, the
    ``grammar_ids`` actually scanned and how many library entries were
    examined, so an empty summary can be told apart from a scan that
    never ran. Use ``list-entry-vectors`` afterwards to see the new
    bindings."""
    grammar_ids = payload.get("grammar_ids")
    if grammar_ids is not None and not isinstance(grammar_ids, list):
        return ({"error":
                  "'grammar_ids' must be a list of grammar id strings"
                }, 400)
    if grammar_ids is not None:
        # Each id reaches `_all_grammars().get(gid)`, so a dict or a list in
        # here raised `TypeError: unhashable type` out of the handler as a
        # 500 — the only 5xx in ~7,700 hostile-payload calls. And an UNKNOWN
        # id was worse than a crash: it answered `{"ok": true, "summary": ""}`,
        # the same answer as "nothing to detect", so a typo read as a clean
        # scan. `check-acceptor-vector` 404s the same bad id; match it
        # (audit 2026-12-17).
        bad_type = [g for g in grammar_ids if not isinstance(g, str)]
        if bad_type:
            return ({"error": "'grammar_ids' must be a list of grammar id "
                              "strings", "offending": bad_type[:5]}, 400)
        known = set(_all_grammars())
        unknown = [g for g in grammar_ids if g not in known]
        if unknown:
            return ({"error": f"unknown grammar id(s): {unknown}",
                     "available": sorted(known)}, 404)
    entries = _load_library()
    summary = _state._auto_bind_entry_vectors_from_entries_hook(
        entries,
        grammar_ids=grammar_ids,
    )
    return {"ok": True, "summary": summary,
            "grammar_ids": (list(grammar_ids) if grammar_ids is not None
                            else sorted(_all_grammars())),
            "entries_scanned": len(entries)}


# ── OT-2 (Opentrons) liquid-handler endpoints ───────────────────────────────────
# Compile a plate-transfer plan to an Opentrons protocol, analyse it on the robot
# (server-side simulate — no motion), watch the robot's full state / sensors for a
# crash, and — gated behind an explicit confirm + a clean analysis + a pre-flight
# health check — run it on real hardware. The compiler + client live in the
# app-free `splicecraft_opentrons` sibling; these endpoints are its data / network
# surface. See docs/agent-api.md.

def _agent_ot2_host(payload):
    """Resolve the OT-2 host: explicit ``host`` in the body, else the persisted
    ``ot2_host`` setting. Returns "" if neither is set."""
    return str(payload.get("host") or _get_setting("ot2_host", "") or "").strip()


def _agent_ot2_plan(payload):
    """The transfer plan: the ``plan`` object if present, else the payload itself
    (so a caller can send the plan fields at the top level)."""
    plan = payload.get("plan")
    return plan if isinstance(plan, dict) else payload


@_agent_endpoint("ot2-compile")
def _h_ot2_compile(app, payload):
    """Compile a plate-transfer plan into an Opentrons OT-2 protocol (offline —
    no robot needed). Validates the plan against the built-in deck catalog first.

    Body: a transfer plan, either under ``plan`` or at the top level::

        {"pipette": "p300_single", "mount": "left",
         "tips": {"labware": "tiprack_300", "slot": 8},
         "labware": {"src": {"labware": "eppi_24", "slot": 1},
                     "dst": {"labware": "plate_24", "slot": 2}},
         "transfers": [{"from": "src:A1", "to": "dst:A1", "volume": 50}],
         "new_tip": "always"}

    Or a multi-step protocol via ``steps`` (which takes precedence over
    ``transfers``) — an ordered sequence of typed operations::

        "steps": [
          {"type": "transfer", "from": "src:A1", "to": "dst:A1", "volume": 50,
           "mix_after": [3, 30], "blow_out": true, "touch_tip": true},
          {"type": "distribute", "from": "src:A1", "to": ["dst:A1", "dst:A2"], "volume": 40},
          {"type": "consolidate", "from": ["src:A1", "src:A2"], "to": "dst:B1", "volume": 60},
          {"type": "mix", "at": "dst:A1", "volume": 100, "repetitions": 5},
          {"type": "delay", "seconds": 30, "message": "incubate"},
          {"type": "pause", "message": "swap plates"},
          {"type": "comment", "text": "done"}]

    A control-only protocol (delay / pause / comment) needs no tips or labware.

    Friendly labware aliases (``tiprack_300``, ``eppi_24``, ``plate_24``,
    ``plate_96``, ``reservoir_12`` …) expand to canonical Opentrons load names.

    Returns ``{ok, summary, valid, errors, warnings, protocol?}`` — ``protocol``
    (the ``.py`` text) is present only when the plan validates. An invalid plan
    answers ``ok: false`` with an ``error`` naming how many problems ``errors``
    lists — nothing was compiled. Always re-check with ``ot2-analyze`` before
    running on hardware.
    """
    plan = _agent_ot2_plan(payload)
    if not isinstance(plan, dict):
        return ({"error": "missing transfer plan (send plan fields or a 'plan' object)"}, 400)
    try:
        report = _ot2._ot2_validate_plan(plan)
        summary = _ot2._ot2_plan_summary(plan)
        valid = not report["errors"]
        # `ok` is the OUTCOME: an invalid plan compiled nothing, and answering
        # `ok: true` beside `valid: false` let a caller that checks only the
        # envelope carry on with no protocol (audit 2026-09-22, AA8).
        out = {"ok": valid, "summary": summary, "valid": valid,
               "errors": report["errors"], "warnings": report["warnings"]}
        if valid:
            out["protocol"] = _ot2._ot2_compile_protocol(plan)
        else:
            n = len(report["errors"])
            out["error"] = (f"the plan has {n} error{'s' if n != 1 else ''} — "
                            f"see `errors`; no protocol was compiled")
            # A 4xx as well as `ok: false`: a status-checking caller (the CLI
            # exits 0 on any 2xx) otherwise went on with no protocol.
            return out, 422
    except _ot2.OT2Error as exc:
        return ({"error": str(exc)}, 400)
    return out


@_agent_endpoint("ot2-discover")
def _h_ot2_discover(app, payload):
    """Find OT-2 robots reachable from this machine — "where is the robot",
    which every other ``ot2-*`` endpoint needs a host for and none could
    answer. The GUI has had `OT2DiscoverModal` since the driver landed; until
    `[INV-253]` the agent had nothing, and because ``ot2_host`` is withheld
    from the settings allowlist it could neither find the robot nor be told
    where it was.

    Merges mDNS responders, a bounded sweep of this machine's own ``/24``
    (USB link-local included) and the persisted ``ot2_host``, then CONFIRMS
    every candidate with a real ``GET /health`` carrying an Opentrons version
    signature — so a random service listening on :31950 is never reported as
    a robot.

    Body, all optional: ``{"mdns"?: true, "probe_timeout"?: 0.8,
    "max_hosts"?: 1024}``.

    Returns ``{robots: [{host, name, model, fw_version, api_version,
    system_version, serial, source}], n, probed, mdns}``. **``probed`` is the
    number of addresses actually contacted**, reported beside the result for
    the same reason `guide-offtargets` reports ``searched_bp``: an empty
    ``robots`` means "nothing answered on the addresses named here", NEVER
    "this network has no OT-2", and from the list alone a caller cannot tell
    those two apart. ``max_hosts`` caps the SUBNET SWEEP, so ``probed`` can
    exceed it by the handful of mDNS responders and the persisted host, which
    are named candidates rather than swept ones.

    There is deliberately NO caller-supplied host list. `_ot2_discover`
    exempts its ``extra_hosts`` from the LAN-address filter (they are the
    user's own config, not discovery), so taking one here would hand an agent
    a probe it could aim off-LAN. To contact one specific robot use
    ``ot2-status`` with ``host``, which goes through the full address gate.
    A ``host`` / ``hosts`` / ``extra_hosts`` key is **refused by name** rather
    than ignored: silently sweeping the whole LAN for a caller that asked
    about one address is a well-formed request answered about something else.
    """
    import urllib.error

    # Refused, not dropped. `host` is a legitimate key on every OTHER `ot2-*`
    # endpoint, so a caller reaching for it here is making a reasonable
    # mistake and must be told, not quietly given a different answer.
    #
    # DO NOT fold these into `[k for k in (...) if k in payload]`. That reads
    # better and costs this endpoint its routing-key guard: written as a
    # comprehension, `_agent_payload_keys` answers None and the dispatcher
    # treats None as NOT CHECKED, so every `[INV-251]` selector (`name`,
    # `id`, `collection`, …) goes from a 400 back to silence. Measured both
    # ways on 2026-12-28 — spelled out it reads all six keys. `[INV-252]`'s
    # rule, one construct further out: a tidier handler that cannot be
    # analysed is a handler that is no longer protected.
    aimed = []
    if "host" in payload:
        aimed.append("host")
    if "hosts" in payload:
        aimed.append("hosts")
    if "extra_hosts" in payload:
        aimed.append("extra_hosts")
    if aimed:
        return ({"error": f"{', '.join(repr(k) for k in aimed)} not accepted "
                          f"here: discovery searches this machine's own "
                          f"network and takes no address list. To contact one "
                          f"robot, pass 'host' to 'ot2-status'.",
                 "refused": aimed}, 400)

    mdns = payload.get("mdns", True)
    if not isinstance(mdns, bool):
        return ({"error": "'mdns' must be true or false"}, 400)

    probe_timeout = _ot2._OT2_DISCOVER_PROBE_TIMEOUT
    if payload.get("probe_timeout") is not None:
        probe_timeout = _coerce_float(payload["probe_timeout"],
                                      name="probe_timeout")
        if isinstance(probe_timeout, str):
            return ({"error": probe_timeout}, 400)
        # Refused, not clamped: a silent engine cap reports a sweep the caller
        # did not ask for and cannot see (the open `assemble-expression-cassette`
        # item from the 2026-12-17 audit — don't add a second one).
        if not 0.1 <= probe_timeout <= 5.0:
            return ({"error": "'probe_timeout' must be between 0.1 and 5.0 "
                              "seconds", "given": probe_timeout}, 400)

    max_hosts = _ot2._OT2_DISCOVER_MAX_HOSTS
    if payload.get("max_hosts") is not None:
        max_hosts = _coerce_int(payload["max_hosts"], name="max_hosts")
        if isinstance(max_hosts, str):
            return ({"error": max_hosts}, 400)
        if not 1 <= max_hosts <= _ot2._OT2_DISCOVER_MAX_HOSTS:
            return ({"error": "'max_hosts' must be between 1 and "
                              f"{_ot2._OT2_DISCOVER_MAX_HOSTS}",
                     "given": max_hosts,
                     "cap": _ot2._OT2_DISCOVER_MAX_HOSTS}, 400)

    persisted = str(_get_setting("ot2_host", "") or "").strip()
    probed = {"total": 0}

    def _on_progress(done, total):
        probed["total"] = total

    try:
        robots = _ot2._ot2_discover(
            probe_timeout=probe_timeout, max_hosts=max_hosts, use_mdns=mdns,
            extra_hosts=[persisted] if persisted else None,
            on_progress=_on_progress)
    except urllib.error.URLError as exc:
        # The fail-closed egress hook — a web-demo session never scans a LAN.
        return ({"error": f"OT-2 discovery is unavailable here: "
                          f"{getattr(exc, 'reason', exc)}"}, 403)
    except _ot2.OT2Error as exc:
        return ({"error": str(exc)}, 502)
    return {"ok": True, "robots": robots, "n": len(robots),
            "probed": probed["total"], "mdns": mdns}


@_agent_endpoint("ot2-deck-map")
def _h_ot2_deck_map(app, payload):
    """Render a transfer plan's DECK as a text grid — slots 1-11 plus the
    fixed trash in 12 — showing which labware sits in each slot. Offline and
    pure: no robot, no motion, nothing persisted.

    Body: a transfer plan, under ``plan`` or at the top level (exactly the
    shape ``ot2-compile`` takes).

    This is NOT ``ot2-plate-map``. That one maps a plasmid collection onto a
    single labware's WELLS ("which plasmid is in which well"); this one
    answers "what is on the deck, and where".
    """
    try:
        deck = _ot2._ot2_render_deck(_agent_ot2_plan(payload))
    except _ot2.OT2Error as exc:
        return ({"error": str(exc)}, 400)
    return {"ok": True, "deck": deck}


@_agent_endpoint("ot2-status")
def _h_ot2_status(app, payload):
    """Full OT-2 state snapshot — the monitoring surface. Reports reachability +
    versions, pipette OK flags + volume specs, motor engagement, deck / instrument
    calibration health, attached modules and their sensor readings, robot settings
    (variables), the status light, and — for the active run or a given
    ``run_id`` — live run / command state, plus any detected ``faults`` and an
    ``ok`` verdict (so a crash is visible directly).

    Body: ``{"host": "192.168.1.56", "run_id"?: "..."}`` (``host`` falls back to
    the persisted ``ot2_host`` setting).
    """
    host = _agent_ot2_host(payload)
    if not host:
        return ({"error": "no OT-2 host (pass 'host' or set the 'ot2_host' setting)"}, 400)
    run_id = payload.get("run_id")
    return _ot2._ot2_state(host, run_id=str(run_id) if run_id else None)


@_agent_endpoint("ot2-analyze")
def _h_ot2_analyze(app, payload):
    """Compile (if given a plan) and analyse a protocol on the robot itself — the
    robot's built-in simulate. Catches deck / labware / tip errors a run would
    hit, WITHOUT any motion. The pre-flight before ``ot2-run``.

    Body: ``{"host": ..., "plan"|<plan fields>}`` or
    ``{"host": ..., "protocol": "<py text>"}``. Returns ``{result, status, errors,
    commands, pipettes, labware, protocol_id}``; ``result`` is ``"ok"`` /
    ``"not-ok"``.
    """
    host = _agent_ot2_host(payload)
    if not host:
        return ({"error": "no OT-2 host (pass 'host' or set the 'ot2_host' setting)"}, 400)
    protocol = payload.get("protocol")
    if not (isinstance(protocol, str) and protocol.strip()):
        try:
            protocol = _ot2._ot2_compile_protocol(_agent_ot2_plan(payload))
        except _ot2.OT2Error as exc:
            return ({"error": f"cannot compile plan: {exc}"}, 400)
    try:
        return _ot2._ot2_analyze(host, protocol)
    except _ot2.OT2Error as exc:
        return ({"error": str(exc)}, 502)


@_agent_endpoint("ot2-run", write=True)
def _h_ot2_run(app, payload):
    """Run a plate-transfer protocol on the OT-2 — GATED PHYSICAL ACTUATION.

    Refuses to move the gantry unless BOTH the robot's own analysis passes AND the
    body carries ``{"confirm": true}`` — and it also refuses on an already-faulted
    robot (pre-flight state check). Throughout the run it monitors full robot
    state and, the instant a fault is detected (a failed command, an instrument
    fault, …), halts the run and reports it.

    Body: ``{"host": ..., "plan"|<plan fields> | "protocol": "<py>",
    "confirm": true, "wait"?: true, "stop_on_fault"?: true}``.

    * ``confirm`` (default false) — without it you get a dry, analysis-only result
      and NO motion.
    * ``wait`` (default true) — block until the run finishes and return the final
      result (``crashed``, ``faults``, ``run_status``, ``failed_commands``). Pass
      ``wait: false`` to start it and return immediately with ``run_id``, then
      poll ``ot2-status`` with that ``run_id`` to watch it live.

    A ``write`` endpoint: needs the agent bearer token; a dirty library blocks it
    unless you also pass ``{"force": true}``.
    """
    host = _agent_ot2_host(payload)
    if not host:
        return ({"error": "no OT-2 host (pass 'host' or set the 'ot2_host' setting)"}, 400)
    protocol = payload.get("protocol")
    offset_plan = None
    if not (isinstance(protocol, str) and protocol.strip()):
        plan = _agent_ot2_plan(payload)
        try:
            protocol = _ot2._ot2_compile_protocol(plan)
        except _ot2.OT2Error as exc:
            return ({"error": f"cannot compile plan: {exc}"}, 400)
        offset_plan = plan   # so any per-labware offsets in the plan are applied
    try:
        res = _ot2._ot2_run_protocol(
            host, protocol,
            confirm=_payload_bool(payload, "confirm", False),
            poll=_payload_bool(payload, "wait", True),
            stop_on_fault=_payload_bool(payload, "stop_on_fault", True),
            offset_plan=offset_plan,
        )
    except _ot2.OT2Error as exc:
        return ({"error": str(exc)}, 502)
    # Explicit `ok`: without it the envelope called a failed, stopped or
    # refused run a success (the dispatcher leaves an explicit `ok` alone).
    return _agent_ot2_run_envelope(res)


def _agent_ot2_run_envelope(res):
    """An `ot2-run` / `ot2-position-check` result with an explicit ``ok``.

    Without it the envelope called a failed, stopped or refused run a success
    (the dispatcher leaves an explicit ``ok`` alone). A run that did not do
    what was asked answers 422: with HTTP 200 a status-checking caller
    (`splicecraft-cli` exits 0 on any 2xx) read a crashed run as done. Never a
    5xx or a 409 — neither is cached for an idempotent retry, and clients
    retry both, so the retry would move the robot through the protocol again
    over wells the failed run had already filled."""
    ok, why = _ot2._ot2_run_outcome(res)
    res = {**res, "ok": ok}
    if not ok:
        res["error"] = why
        return res, 422
    return res


@_agent_endpoint("ot2-run-control", write=True)
def _h_ot2_run_control(app, payload):
    """Pause / resume / stop the OT-2's current run — MANUAL run control (the
    counterpart to ``ot2-run``'s automatic stop-on-fault). Lets you hold a run to
    intervene, resume it, or abort it without waiting for a fault.

    Body: ``{"host": ..., "action": "pause"|"resume"|"stop", "run_id"?: "..."}``.
    The active run is resolved automatically when ``run_id`` is omitted (so this
    also controls a run started from the Opentrons App).

    A ``write`` endpoint: needs the agent bearer token; a dirty library blocks it
    unless you also pass ``{"force": true}``.
    """
    host = _agent_ot2_host(payload)
    if not host:
        return ({"error": "no OT-2 host (pass 'host' or set the 'ot2_host' setting)"}, 400)
    action = str(payload.get("action", "") or "").strip().lower()
    if action not in ("pause", "resume", "stop", "cancel"):
        return ({"error": "missing/invalid 'action' (use pause | resume | stop)"}, 400)
    rid = payload.get("run_id")
    try:
        rid = str(rid) if rid else _ot2._ot2_active_run(host, strict=True)
    except _ot2.OT2Error as exc:
        # NOT "nothing is running": the robot could not be asked.
        return ({"error": str(exc)}, 502)
    if not rid:
        return ({"error": "no active run to control (nothing is running on the robot)"}, 409)
    try:
        return _ot2._ot2_run_control(host, action, run_id=rid)
    except _ot2.OT2Error as exc:
        return ({"error": str(exc)}, 502)


def _ot2_opt_float(payload, key, default=None):
    """Read an optional float from an OT-2 payload.

    Returns the float, ``None`` when the key is genuinely ABSENT or null, or an
    error STRING the caller turns into a 400 — the `_coerce_float` shape.

    It used to return ``None`` for an unparseable value too, which every
    caller reads as "the key was omitted" (audit 2026-11-09). So
    ``{"final_volume": "50 uL"}`` silently dropped the documented top-up-to-
    volume branch and returned 200 with sample volumes only — the requested
    well volume vanished with no warning. And ``{"target_ng": true}`` became
    1 ng BEFORE the engine saw it, defeating `_ot2_normalize_volumes`' own
    `_pos` guard, which refuses a bool on purpose. These volumes feed
    `ot2-compile` → `ot2-run` on a real robot, so a silently-substituted
    number is a mis-pipetted plate.
    """
    if key not in payload:
        return default
    v = payload.get(key)
    if v is None:
        # An explicit null is the documented way to say "use the default".
        return default
    return _coerce_float(v, name=key)


@_agent_endpoint("ot2-normalize")
def _h_ot2_normalize(app, payload):
    """Compute per-sample volumes to NORMALISE concentration across a set of wells —
    the everyday plate-prep task (equalise DNA mass, or hit a target ng/µL). Pure
    compute; no robot needed.

    Body::

        {"items": [{"name": "pGFP-1", "well": "A1", "concentration": 82.0}, ...],
         "target_ng": 200,          # OR "target_conc": 20 + "final_volume": 20
         "final_volume"?: 20,       # µL, required for target_conc / diluent top-up
         "pipette"?: "p300_single", # its min/max default the volume floor/ceiling
         "min_vol"?, "max_vol"?, "resolution"?: 0.1,
         # optional — also emit transfer steps ready for ot2-compile:
         "src"?: "src", "dst"?: "dst", "dst_labware"?: "plate_96",
         "dst_wells"?: ["A1", ...], "diluent_ref"?: "buf:A1", "new_tip"?: "always"}

    Returns ``{normalized: [{name, well, sample_ul, diluent_ul, achieved_ng,
    achieved_conc, ok, warning}], warnings, n_ok}`` — plus ``steps`` when a
    ``src`` + ``dst`` (+ wells) target is given. Concentrations too low/high to hit
    target within the pipette range are flagged, never silently dropped.
    """
    items = payload.get("items")
    if not isinstance(items, list) or not items:
        return ({"error": "missing 'items' (a list of {name, well, concentration})"}, 400)
    spec = _ot2._OT2_PIPETTES.get(str(payload.get("pipette", "p300_single")))
    # Each is float | None | error-string; a bad number is a 400 naming the
    # key, never a silent fall-back to the default (which is what made a
    # mistyped `final_volume` vanish).
    _vols: dict = {}
    for _key, _dflt in (("min_vol", spec[0] if spec else 0.0),
                        ("max_vol", spec[1] if spec else None),
                        ("target_ng", None), ("target_conc", None),
                        ("final_volume", None), ("resolution", 0.1)):
        _got = _ot2_opt_float(payload, _key, _dflt)
        if isinstance(_got, str):
            return ({"error": _got}, 400)
        _vols[_key] = _got
    # `min_vol`/`resolution` must be real numbers for the engine's arithmetic,
    # but `or 0.0` / `or 0.1` turned an EXPLICIT 0 back into the default —
    # silent substitution, the `cycles or 30` shape. A zero resolution means
    # "do not round", which `_round` already handles, so pass it through and
    # only substitute when the value is genuinely absent.
    min_vol = _vols["min_vol"] if _vols["min_vol"] is not None else 0.0
    resolution = _vols["resolution"] if _vols["resolution"] is not None else 0.1
    try:
        normalized = _ot2._ot2_normalize_volumes(
            items,
            target_ng=_vols["target_ng"],
            target_conc=_vols["target_conc"],
            final_volume=_vols["final_volume"],
            min_vol=min_vol, max_vol=_vols["max_vol"],
            resolution=resolution)
    except _ot2.OT2Error as exc:
        return ({"error": str(exc)}, 400)
    n_off = sum(1 for r in normalized
                if r.get("ok") and not r.get("on_target"))
    out = {"ok": True, "normalized": normalized,
           "n_ok": sum(1 for r in normalized if r.get("ok")),
           # `n_ok` counts wells a transfer was PLANNED for; `n_on_target` counts
           # the ones that actually reach the requested amount. A clamped, under-
           # target well is `ok` and NOT on target, and reading only `n_ok` said
           # the plate normalised when part of it did not (audit 2026-09-22).
           "n_on_target": sum(1 for r in normalized if r.get("on_target")),
           "warnings": [f"{r['name'] or r.get('well')}: {r['warning']}"
                        for r in normalized if r.get("warning")]}
    if n_off:
        out["warnings"].insert(0, (
            f"{n_off} of {out['n_ok']} planned well(s) do NOT reach the target "
            f"(volume clamped to the pipette's range, or the stock is too "
            f"dilute) — they are still transferred, at the concentration each "
            f"row's `achieved_conc` reports"))
    src, dst = payload.get("src"), payload.get("dst")
    if src and dst:
        same_plate = str(src).strip() == str(dst).strip()
        dst_wells = payload.get("dst_wells")
        explicit_wells = isinstance(dst_wells, list) and bool(dst_wells)
        if not explicit_wells:
            dst_wells = _ot2._ot2_entry_wells({"labware": str(payload.get("dst_labware", "") or "")})
        diluent_ref = str(payload["diluent_ref"]) if payload.get("diluent_ref") else None
        if same_plate and not explicit_wells:
            # Same plate on both ends and the destinations left to default: they
            # fill from A1, straight over the samples still to be read (audit
            # 2026-09-22).
            return ({"error": f"'src' and 'dst' are the same labware "
                              f"({str(src).strip()!r}) and no 'dst_wells' were "
                              f"given — the destinations would fill from A1, over "
                              f"the samples the normalise still has to read. "
                              f"Name the destination wells, or use a second "
                              f"plate."}, 400)
        # A dilution target with no diluent well would build undiluted samples while
        # the `normalized` preview reports the diluted concentration — warn loudly.
        if not diluent_ref and any((r.get("diluent_ul") or 0) > 0
                                   for r in normalized if r.get("ok")):
            out["warnings"].append(
                "samples need diluent to reach target but no 'diluent_ref' was given — "
                "the steps deliver undiluted sample only; set 'diluent_ref' (e.g. 'buf:A1')")
        nt = str(payload.get("new_tip", "always")).lower()
        if nt not in _ot2._OT2_NEW_TIP:
            # Same rule as `ot2-cherrypick`: `_ot2_normalize_step` would
            # silently swap an unknown spelling for the plan default, so the
            # emitted steps would name a tip policy the robot will not run.
            return ({"error": f"unknown 'new_tip' {nt!r} — expected one of "
                              f"{', '.join(_ot2._OT2_NEW_TIP)}"}, 400)
        out["steps"] = _ot2._ot2_normalize_steps(
            normalized, src_id=str(src), dst_id=str(dst),
            dst_wells=[str(w) for w in (dst_wells or [])],
            diluent_ref=diluent_ref, new_tip=nt)
        # No destination may land on a well that already holds something: on
        # one plate, EVERY item's well (a sample the normalise skipped is still
        # in its well — only the wells a step reads were checked, so a skipped
        # sample was pipetted into), and on either plate the diluent well (a
        # diluent on the destination plate was never checked when the plates
        # differed, so a sample went into the diluent and every later dilution
        # drew from it). One plate for both is fine while no well is both —
        # refusing it outright (the first fix) refused column 1 into column 7.
        occupied = [diluent_ref] if diluent_ref else []
        if same_plate:
            occupied += [f"{str(src).strip()}:{it.get('well')}" for it in items
                         if isinstance(it, dict) and it.get("well")]
        clash = _ot2_same_plate_clash(out["steps"], str(dst).strip(), occupied)
        if clash:
            return ({"error": f"{', '.join(clash[:6])}"
                              f"{' …' if len(clash) > 6 else ''} on "
                              f"{str(dst).strip()!r} would be both read and "
                              f"written — a destination must never be a "
                              f"sample's well or the diluent well. Choose "
                              f"other destination wells, or use a second "
                              f"plate."}, 400)
    return out


def _ot2_same_plate_clash(steps, plate: str, occupied) -> "list[str]":
    """The wells of ``plate`` that a normalise's ``steps`` would write into
    while they already hold something — a step's source, or any ``occupied``
    reference (``"plate:A1"``: the samples, the diluent) — in canonical
    spelling."""
    def _key(ref) -> "str | None":
        lid, sep, well = str(ref or "").partition(":")
        if not sep or lid.strip() != plate:
            return None
        parsed = _ot2._ot2_parse_well(well)
        return (f"{_ot2._ROW_LETTERS[parsed[0]]}{parsed[1]}"
                if parsed is not None else well.strip().upper())
    written = {k for k in (_key(s.get("to")) for s in steps) if k}
    read = {k for k in (_key(s.get("from")) for s in steps) if k}
    read |= {k for k in (_key(r) for r in (occupied or [])) if k}
    return sorted(written & read)


@_agent_endpoint("ot2-plate-map")
def _h_ot2_plate_map(app, payload):
    """Map a plasmid collection onto a labware's wells (row-major) — the "a plate IS
    a collection" link. Body: ``{"collection": "MyPlasmids", "labware": "eppi_24"}``.
    Returns ``{map: {well: {id, name}}, wells, n, overflow}`` (``overflow`` = how
    many plasmids didn't fit). Feed the wells into ``ot2-normalize`` / ``ot2-compile``
    to cherry-pick or replate the collection by identity, not bare coordinates.
    """
    coll = _normalize_collection_name(payload.get("collection"))
    if coll is None:
        return ({"error": "missing or invalid 'collection'"}, 400)
    col = next((c for c in _iter_collections_readonly()
                if isinstance(c, dict) and c.get("name") == coll), None)
    if col is None:
        return ({"error": f"no collection named {coll!r}"}, 404)
    labware = str(payload.get("labware", "") or "")
    if not labware:
        return ({"error": "missing 'labware' (a load name or alias)"}, 400)
    wells = _ot2._ot2_entry_wells({"labware": labware})
    if not wells:
        return ({"error": f"unknown labware {labware!r} — no known geometry"}, 400)
    plasmids = [p for p in (col.get("plasmids") or []) if isinstance(p, dict)]
    mapping = {w: {"id": p.get("id", ""), "name": p.get("name", "")}
               for w, p in zip(wells, plasmids)}
    return {"ok": True, "collection": coll,
            "labware": _ot2._ot2_resolve_labware(labware), "map": mapping,
            "wells": wells, "n": len(mapping),
            "overflow": max(0, len(plasmids) - len(wells))}


@_agent_endpoint("ot2-cherrypick")
def _h_ot2_cherrypick(app, payload):
    """Build the equal-volume cherry-pick / replate steps — pull named
    plasmids off a plated collection into a fresh plate. Pure compute; no
    robot needed. Feed ``steps`` to ``ot2-compile`` → ``ot2-run``.

    Body::

        {"src": "src", "dst": "dst", "volume": 5,
         # the source wells, EITHER by identity on a plated collection…
         "collection": "MyPlasmids", "labware"?: "plate_96",
         "pick"?: ["pGFP-1", "pRFP-3"],   # names or ids; omit = the lot
         # …OR as bare coordinates:
         "wells": ["A1", "B2"],
         "dst_labware"?: "plate_96", "dst_wells"?: ["A1", ...],
         "new_tip"?: "always", "allow_partial"?: false}

    ``ot2-plate-map`` answers "which well is pGFP-1 in"; this answers "move
    these six into a new plate", using the SAME row-major mapping, so the
    coordinates cannot disagree between the two doors. That mapping is the
    reason this is not just a transfer list the caller could write itself.

    Returns ``{steps, picks: [{well, to, name, id}], n, unplaced}``.
    ``unplaced`` is never silent: more picks than destination wells is a 422
    naming both counts, and ``allow_partial`` turns it into a reported list
    rather than a refusal. A ``pick`` that names nothing on the plate is a
    404 naming it — a typo'd plasmid must not quietly become a shorter run.
    """
    src_raw, dst_raw = payload.get("src"), payload.get("dst")
    if not isinstance(src_raw, str) or not src_raw.strip():
        return ({"error": "missing 'src' (the source labware id on the deck)"},
                400)
    if not isinstance(dst_raw, str) or not dst_raw.strip():
        return ({"error": "missing 'dst' (the destination labware id)"}, 400)
    src, dst = src_raw.strip(), dst_raw.strip()
    new_tip = str(payload.get("new_tip", "always")).lower()
    if new_tip not in _ot2._OT2_NEW_TIP:
        # Refused rather than passed through: `_ot2_normalize_step` silently
        # replaces an unknown spelling with the plan default, so the `steps`
        # handed back would claim a tip policy the robot will not run. The
        # substitution is in the SAFE direction ("always"), but a plan that
        # does not say what it does is the thing this API refuses to emit.
        return ({"error": f"unknown 'new_tip' {new_tip!r} — expected one of "
                          f"{', '.join(_ot2._OT2_NEW_TIP)}"}, 400)
    volume = _ot2_opt_float(payload, "volume", None)
    if isinstance(volume, str):
        return ({"error": volume}, 400)
    if volume is None or volume <= 0:
        return ({"error": "missing or non-positive 'volume' (µL per pick)"},
                400)
    # Two spellings of "which wells" — taking one silently would cherry-pick
    # from a plate the caller did not name.
    wells_in = payload.get("wells")
    coll_in = payload.get("collection")
    has_wells = isinstance(wells_in, list) and bool(wells_in)
    has_coll = isinstance(coll_in, str) and bool(coll_in.strip())
    if has_wells and has_coll:
        return ({"error": "pass EITHER 'wells' or 'collection' — they both "
                          "choose the source wells, and preferring one "
                          "silently would pick from somewhere you did not "
                          "ask for"}, 422)
    picks: "list[dict]" = []
    collection_name = ""
    overflow = 0
    if has_coll:
        coll = _normalize_collection_name(coll_in)
        if coll is None:
            return ({"error": "invalid 'collection'"}, 400)
        col = next((c for c in _iter_collections_readonly()
                    if isinstance(c, dict) and c.get("name") == coll), None)
        if col is None:
            return ({"error": f"no collection named {coll!r}"}, 404)
        collection_name = coll
        labware = str(payload.get("labware", "") or "")
        if not labware:
            return ({"error": "missing 'labware' — the source plate's "
                              "geometry is what maps a plasmid to a well"},
                    400)
        src_wells = _ot2._ot2_entry_wells({"labware": labware})
        if not src_wells:
            return ({"error": f"unknown labware {labware!r} — no known "
                              f"geometry"}, 400)
        plated = [p for p in (col.get("plasmids") or []) if isinstance(p, dict)]
        rows = [{"well": w, "name": str(p.get("name") or ""),
                 "id": str(p.get("id") or "")}
                for w, p in zip(src_wells, plated)]
        # `zip` truncates at the plate's capacity, so a collection bigger
        # than its plate simply has no well for the remainder.
        overflow = max(0, len(plated) - len(src_wells))
        want_raw = payload.get("pick")
        if want_raw is None:
            picks = rows
        else:
            if not isinstance(want_raw, list):
                return ({"error": "'pick' must be a list of plasmid names "
                                  "or ids"}, 400)
            want = [str(w).strip() for w in want_raw if str(w).strip()]
            if not want:
                return ({"error": "'pick' is empty — omit it to take the "
                                  "whole plate"}, 400)
            by_key: "dict[str, dict]" = {}
            for r in rows:
                for key in (r["name"], r["id"], r["well"]):
                    if key:
                        by_key.setdefault(key.upper(), r)
            missing = [w for w in want if w.upper() not in by_key]
            if missing:
                return ({"error":
                          f"not on this plate: {', '.join(missing[:8])}"
                          f"{' …' if len(missing) > 8 else ''}. The "
                          f"collection holds {len(plated)} plasmid(s) in "
                          f"{len(src_wells)} well(s) — check the names "
                          f"against `ot2-plate-map`.",
                          "missing": missing,
                          "collection": coll}, 404)
            # Caller order, de-duplicated: asking for the same plasmid twice
            # would otherwise pipette its well into two destinations.
            seen: "set[str]" = set()
            for w in want:
                r = by_key[w.upper()]
                if r["well"] not in seen:
                    seen.add(r["well"])
                    picks.append(r)
    elif has_wells:
        for w in wells_in:
            name = str(w).strip().upper()
            if not name:
                continue
            if _ot2._ot2_parse_well(name) is None:
                return ({"error": f"bad well {w!r} — expected a name like "
                                  f"'A1'"}, 400)
            picks.append({"well": name, "name": "", "id": ""})
        if not picks:
            return ({"error": "'wells' held no usable well names"}, 400)
    else:
        return ({"error": "missing 'wells' or 'collection' — say which "
                          "source wells to pick"}, 400)
    dst_wells_in = payload.get("dst_wells")
    explicit_wells = isinstance(dst_wells_in, list) and bool(dst_wells_in)
    if explicit_wells:
        dst_wells = [str(w).strip().upper() for w in dst_wells_in
                     if str(w).strip()]
        for w in dst_wells:
            if _ot2._ot2_parse_well(w) is None:
                return ({"error": f"bad destination well {w!r}"}, 400)
        # The source side de-duplicates because asking for one plasmid twice
        # is an unambiguous intent. A repeated DESTINATION is not: it pools
        # two different plasmids into one well, and the destination plate IS
        # the identity map this endpoint exists to produce. Dropping the
        # second silently would lose a pick; running it silently would make
        # the map wrong. So it is named and refused.
        dupes = sorted({w for w in dst_wells if dst_wells.count(w) > 1})
        if dupes:
            return ({"error":
                      f"duplicate destination well(s) "
                      f"{', '.join(dupes[:8])}"
                      f"{' …' if len(dupes) > 8 else ''} — each would receive "
                      f"more than one pick, pooling different plasmids into "
                      f"one well and making the destination map wrong. Give "
                      f"one destination well per pick.",
                      "duplicates": dupes}, 422)
    else:
        dst_wells = _ot2._ot2_entry_wells(
            {"labware": str(payload.get("dst_labware", "") or "")})
    if not dst_wells:
        return ({"error": "no destination wells — give 'dst_wells' or a "
                          "'dst_labware' with known geometry"}, 400)
    # Same rule, same words as `ot2-normalize`: one plate for both ends with
    # the destinations left to default fills from A1, over samples this run
    # still has to read.
    if src == dst and not explicit_wells:
        return ({"error": f"'src' and 'dst' are the same labware ({src!r}) "
                          f"and no 'dst_wells' were given — the destinations "
                          f"would fill from A1, over the samples the "
                          f"cherry-pick still has to read. Name the "
                          f"destination wells, or use a second plate."}, 400)
    if len(picks) > len(dst_wells) and not _payload_bool(
            payload, "allow_partial", False):
        return ({"error":
                  f"{len(picks)} pick(s) but only {len(dst_wells)} "
                  f"destination well(s) — {len(picks) - len(dst_wells)} would "
                  f"not be placed. The step builder drops them silently, so "
                  f"this is refused rather than half-run: give more "
                  f"destination wells, pick fewer, or pass "
                  f"{{\"allow_partial\": true}} to take the first "
                  f"{len(dst_wells)} and see the rest in `unplaced`.",
                  "n_picks": len(picks),
                  "n_dst_wells": len(dst_wells)}, 422)
    steps = _ot2._ot2_cherrypick_steps(
        picks, src_id=src, dst_id=dst, dst_wells=dst_wells, volume=volume,
        new_tip=new_tip)
    # On one plate no destination may be a well this run also reads.
    if src == dst:
        clash = _ot2_same_plate_clash(
            steps, dst, [f"{src}:{p['well']}" for p in picks])
        if clash:
            return ({"error": f"{', '.join(clash[:6])}"
                              f"{' …' if len(clash) > 6 else ''} on {dst!r} "
                              f"would be both read and written — a "
                              f"destination must never be a picked well. "
                              f"Choose other destination wells, or use a "
                              f"second plate."}, 400)
    placed = picks[:len(steps)]
    return {"ok": True,
            "steps": steps,
            "n": len(steps),
            "src": src, "dst": dst,
            "collection": collection_name,
            "volume": volume,
            "picks": [{"well": p["well"], "to": s.get("to", ""),
                       "name": p["name"], "id": p["id"]}
                      for p, s in zip(placed, steps)],
            # The builder takes destinations in order and stops when it runs
            # out; the overflow is reported rather than dropped.
            "unplaced": [{"well": p["well"], "name": p["name"], "id": p["id"]}
                         for p in picks[len(steps):]],
            # Plasmids past the SOURCE plate's capacity, the same figure and
            # the same name `ot2-plate-map` reports. Without it, picking "the
            # lot" off a 120-entry collection on a 96-well plate returned 96
            # picks and said nothing — while plate-map, which this endpoint's
            # docstring promises cannot disagree with it, reported 24.
            "overflow": overflow,
            "new_tip": new_tip,
            "ignored": _agent_ignored_keys(payload, (
                "src", "dst", "volume", "wells", "collection", "labware",
                "pick", "dst_wells", "dst_labware", "new_tip",
                "allow_partial"))}


@_agent_endpoint("ot2-calibration")
def _h_ot2_calibration(app, payload):
    """OT-2 calibration status — deck calibration + per-pipette offset calibration +
    tip-length calibrations. Body: ``{host}``. Returns the ``calibration`` block plus
    a ``ready`` verdict (deck OK AND every mounted pipette calibrated) and, when not
    ready, ``needs_calibration`` (the mounts to calibrate in the Opentrons App).
    A liquid run (``ot2-run``) is blocked until the pipette is calibrated; a
    ``ot2-position-check`` can still run to verify alignment first.
    """
    host = _agent_ot2_host(payload)
    if not host:
        return ({"error": "no OT-2 host (pass 'host' or set the 'ot2_host' setting)"}, 400)
    st = _ot2._ot2_state(host)
    if not st.get("reachable"):
        return ({"error": "robot unreachable", "faults": st.get("faults", [])}, 502)
    cal = st.get("calibration") or {}
    needs = sorted(m for m, ok in (cal.get("pipettes_calibrated") or {}).items() if not ok)
    # Strict: only an explicit "OK" deck status counts as ready. "IDENTITY" is the
    # identity transform = deck NEVER calibrated; None = unknown/unavailable — neither
    # is "ready", so a caller can't trust `ready` and run on an uncalibrated deck.
    deck_ok = cal.get("deck_status") == "OK" and not cal.get("marked_bad")
    return {"ok": True, "calibration": cal, "ready": bool(deck_ok and not needs),
            "deck_ok": bool(deck_ok), "needs_calibration": needs,
            "instruments": st.get("instruments", [])}


@_agent_endpoint("ot2-home", write=True)
def _h_ot2_home(app, payload):
    """Home the OT-2 gantry (all axes to their reference). Safe motion — no plunger,
    no labware descent. Body: ``{host}``. A ``write`` endpoint (bearer token; a dirty
    library blocks it unless ``{"force": true}``)."""
    host = _agent_ot2_host(payload)
    if not host:
        return ({"error": "no OT-2 host (pass 'host' or set the 'ot2_host' setting)"}, 400)
    try:
        busy = _ot2._ot2_active_run(host, strict=True)
    except _ot2.OT2Error as exc:     # fail closed: never home blind
        return ({"error": str(exc)}, 502)
    if busy:
        return ({"error": "a run is active — stop it before homing"}, 409)
    try:
        _ot2._ot2_home(host)
    except _ot2.OT2Error as exc:
        return ({"error": str(exc)}, 502)
    return {"ok": True, "homed": True}


@_agent_endpoint("ot2-lights", write=True)
def _h_ot2_lights(app, payload):
    """Toggle the OT-2 rail (status) lights — a zero-motion control, handy to
    blink / identify the robot, confirm you're talking to the right one, or turn the
    lights off when the bench is done for the night.

    Body: ``{host, "on": true|false}`` (``on`` defaults to true). A ``write``
    endpoint (bearer token; a dirty library blocks it unless ``{"force": true}``)."""
    host = _agent_ot2_host(payload)
    if not host:
        return ({"error": "no OT-2 host (pass 'host' or set the 'ot2_host' setting)"}, 400)
    on = payload.get("on", True)
    if isinstance(on, str):
        on = on.strip().lower() in ("1", "true", "yes", "on")
    try:
        res = _ot2._ot2_set_lights(host, bool(on))
    except _ot2.OT2Error as exc:
        return ({"error": str(exc)}, 502)
    state = res.get("on") if isinstance(res, dict) else None
    return {"ok": True, "on": bool(state) if state is not None else bool(on)}


@_agent_endpoint("ot2-disengage", write=True)
def _h_ot2_disengage(app, payload):
    """De-energise the OT-2 gantry motors so the carriage can be moved by hand and no
    motor holds torque — a zero-descent power-down (homes nothing; no plunger, no
    labware descent). Refused while a run is active (disengaging mid-run would drop
    the moving gantry).

    Body: ``{host, "axes"?: ["x","y","z","a","b","c"]}`` (defaults to all six axes).
    A ``write`` endpoint (bearer token; a dirty library blocks it unless
    ``{"force": true}``)."""
    host = _agent_ot2_host(payload)
    if not host:
        return ({"error": "no OT-2 host (pass 'host' or set the 'ot2_host' setting)"}, 400)
    try:
        busy = _ot2._ot2_active_run(host, strict=True)
    except _ot2.OT2Error as exc:     # fail closed: never disengage blind
        return ({"error": str(exc)}, 502)
    if busy:
        return ({"error": "a run is active — stop it before disengaging the motors"}, 409)
    # Validate axes against the six-axis set (drop unknowns, cap the list); an empty
    # or absent list means the engine default (all six).
    raw = payload.get("axes")
    axes = None
    if isinstance(raw, list) and raw:
        valid = set(_ot2._OT2_ALL_AXES)
        axes = [a for a in (str(x).strip().lower() for x in raw[:6]) if a in valid] or None
    try:
        _ot2._ot2_disengage(host, axes=axes)
    except _ot2.OT2Error as exc:
        return ({"error": str(exc)}, 502)
    return {"ok": True, "disengaged": axes or list(_ot2._OT2_ALL_AXES)}


@_agent_endpoint("ot2-position-check", write=True)
def _h_ot2_position_check(app, payload):
    """Run a MOTION-ONLY position check — the gantry tours the deck (moves to the top
    of each loaded labware's wells) so you can verify alignment + labware offsets.
    GATED like a run: needs ``{"confirm": true}`` and the robot's analysis to pass,
    but NO aspirate/dispense/tip pick-up is ever emitted — the plunger is never
    actuated and the pipette never descends into a well, so it is safe on occupied
    slots. The pipette need NOT be calibrated (that is what you're checking); deck
    calibration + reachability are still required. Any plan labware ``offset`` is
    applied so you can see whether it lands the pipette dead centre.

    Body: ``{host, plan|<plan fields>, wells?: ["A1", ...], confirm?, wait?}``.
    Without ``confirm`` you get a dry, analysis-only result and NO motion.
    """
    host = _agent_ot2_host(payload)
    if not host:
        return ({"error": "no OT-2 host (pass 'host' or set the 'ot2_host' setting)"}, 400)
    plan = _agent_ot2_plan(payload)
    if not isinstance(plan, dict):
        return ({"error": "missing plan (send plan fields or a 'plan' object)"}, 400)
    p = _ot2._ot2_normalize_plan(plan)
    if not any(lw.get("slot") is not None for lw in p["labware"].values()) and \
       not any(t.get("slot") is not None for t in p["tips"]):
        return ({"error": "position check needs at least one labware / tip rack with a "
                          "slot on the deck"}, 400)
    wells = payload.get("wells")
    if isinstance(wells, list) and wells:
        wells = [str(w) for w in wells[:_ot2._OT2_MAX_POSCHECK_WELLS]]
    else:
        wells = None
    try:
        res = _ot2._ot2_run_position_check(
            host, plan, wells=wells, confirm=_payload_bool(payload, "confirm", False),
            poll=_payload_bool(payload, "wait", True),
            stop_on_fault=_payload_bool(payload, "stop_on_fault", True))
    except _ot2.OT2Error as exc:
        return ({"error": str(exc)}, 502)
    # The same outcome rule as `ot2-run`: a position check that crashed,
    # failed or was stopped answered `ok: true` (audit 2026-09-22).
    return _agent_ot2_run_envelope(res)


# ── OT-2 protocol library + custom-labware library endpoints ────────────────────
# Two single-file collection stores (collections embed items): protocols carry a
# "plan" (a compile-able multi-step design), custom labware carry a "definition"
# (Opentrons labware JSON). Same CRUD shape, so a small generic layer drives both.

def _cstore_items(load_fn, item_key: str) -> "list[dict]":
    out: "list[dict]" = []
    for c in load_fn():
        cn = c.get("name", "")
        for it in c.get(item_key, []) or []:
            out.append({"name": it.get("name"), "collection": cn})
    return out


def _cstore_find(load_fn, item_key: str, name):
    key = str(name or "").strip().casefold()
    for c in load_fn():
        for it in c.get(item_key, []) or []:
            if str(it.get("name", "")).strip().casefold() == key:
                return c.get("name", ""), it
    return None, None


def _cstore_collections(load_fn, item_key: str) -> "list[dict]":
    return [{"name": c.get("name", ""), "count": len(c.get(item_key, []) or [])}
            for c in load_fn()]


_OT2_MAX_STORE_BYTES = 512 * 1024   # per-item cap for the protocol / custom-labware stores


def _cstore_too_big(obj) -> bool:
    """True if `obj` serialises past the per-item store cap (defence-in-depth on
    top of the 1 MiB HTTP body cap — bounds a single pathological plan/def)."""
    import json
    try:
        return len(json.dumps(obj, default=str).encode("utf-8", "replace")) > _OT2_MAX_STORE_BYTES
    except (TypeError, ValueError):
        return False


def _cstore_save_item(load_fn, save_fn, item_key, coll, item, label):
    with _state._cache_lock:
        colls = load_fn()
        target = next((c for c in colls
                       if (c.get("name") or "").strip().casefold() == coll.casefold()), None)
        if target is None:
            target = {"name": coll, item_key: []}
            colls.append(target)
        target.setdefault(item_key, [])
        target[item_key] = [x for x in target[item_key] if x.get("name") != item.get("name")]
        target[item_key].append(item)
        return _agent_save_or_500(lambda: save_fn(colls), label)


def _cstore_delete_item(load_fn, save_fn, item_key, name, label, collection=None):
    # Delete ONE item — the first case-insensitive name match, optionally scoped to
    # a collection. Was: strip the name from EVERY collection, which silently nuked
    # same-named items elsewhere and used case-sensitive matching (find was not).
    # (Audit 2026-07-04, findings #2 + #5.)
    key = str(name or "").strip().casefold()
    coll_key = str(collection).strip().casefold() if collection else None
    with _state._cache_lock:
        colls = load_fn()
        for c in colls:
            if coll_key is not None and (c.get("name") or "").strip().casefold() != coll_key:
                continue
            items = c.get(item_key, []) or []
            for i, x in enumerate(items):
                if str(x.get("name", "")).strip().casefold() == key:
                    c[item_key] = items[:i] + items[i + 1:]
                    return _agent_save_or_500(lambda: save_fn(colls), label)
        return ({"error": f"{name!r} not found"}, 404)


def _cstore_create_collection(load_fn, save_fn, item_key, name, label):
    with _state._cache_lock:
        colls = load_fn()
        if any((c.get("name") or "").strip().casefold() == name.casefold() for c in colls):
            return ({"error": f"collection {name!r} already exists"}, 409)
        colls.append({"name": name, item_key: []})
        return _agent_save_or_500(lambda: save_fn(colls), label)


def _cstore_delete_collection(load_fn, save_fn, item_key, name, label):
    with _state._cache_lock:
        colls = load_fn()
        kept = [c for c in colls if (c.get("name") or "").strip().casefold() != name.casefold()]
        if len(kept) == len(colls):
            return ({"error": f"collection {name!r} not found"}, 404)
        return _agent_save_or_500(lambda: save_fn(kept), label)


@_agent_endpoint("list-protocols")
def _h_list_protocols(app, payload):
    """Every saved OT-2 protocol as ``[{name, collection}]``. Load a plan with
    ``get-protocol``; save one with ``save-protocol``."""
    return {"ok": True, "protocols": _cstore_items(_load_protocol_collections, "protocols")}


@_agent_endpoint("get-protocol")
def _h_get_protocol(app, payload):
    """The saved ``plan`` for a protocol. Body: ``{name}``. The plan is compile-able
    by ``ot2-compile`` / ``ot2-run``."""
    coll, it = _cstore_find(_load_protocol_collections, "protocols", payload.get("name"))
    if it is None:
        return ({"error": "protocol not found (pass 'name')"}, 404)
    return {"ok": True, "name": it.get("name"), "collection": coll, "plan": it.get("plan")}


@_agent_endpoint("save-protocol", write=True)
def _h_save_protocol(app, payload):
    """Save (or overwrite) a protocol. Body: ``{name, plan, collection?}``. ``plan`` is
    a compile-able plan (see ``ot2-compile``) — it is validated before saving. A new
    ``collection`` is created on demand (default ``Default``)."""
    name = _normalize_collection_name(payload.get("name"))
    if name is None:
        return ({"error": "missing or invalid 'name'"}, 400)
    plan = payload.get("plan")
    if not isinstance(plan, dict):
        return ({"error": "'plan' must be a compile-able plan object"}, 400)
    report = _ot2._ot2_validate_plan(plan)
    if report["errors"]:
        return ({"error": "invalid plan", "errors": report["errors"]}, 400)
    if _cstore_too_big(plan):
        return ({"error": f"plan too large (> {_OT2_MAX_STORE_BYTES // 1024} KB serialized)"}, 413)
    coll = _normalize_collection_name(payload.get("collection")) or "Default"
    err = _cstore_save_item(_load_protocol_collections, _save_protocol_collections, "protocols",
                            coll, {"name": name, "plan": plan}, "protocol_collections")
    return err if err else {"ok": True, "name": name, "collection": coll}


@_agent_endpoint("delete-protocol", write=True)
def _h_delete_protocol(app, payload):
    """Delete a saved protocol — the FIRST match for ``name`` (case-insensitive),
    optionally scoped to ``collection``. Body: ``{name, collection?}``."""
    name = payload.get("name")
    if not isinstance(name, str) or not name.strip():
        return ({"error": "missing 'name'"}, 400)
    err = _cstore_delete_item(_load_protocol_collections, _save_protocol_collections, "protocols",
                              name, "protocol_collections", payload.get("collection"))
    return err if err else {"ok": True, "deleted": name}


@_agent_endpoint("list-protocol-collections")
def _h_list_protocol_collections(app, payload):
    """Named protocol collections as ``[{name, count}]``."""
    return {"ok": True,
            "protocol_collections": _cstore_collections(_load_protocol_collections, "protocols")}


@_agent_endpoint("create-protocol-collection", write=True)
def _h_create_protocol_collection(app, payload):
    """Create an empty named protocol collection. Body: ``{name}``."""
    name = _normalize_collection_name(payload.get("name"))
    if name is None:
        return ({"error": "missing or invalid 'name'"}, 400)
    err = _cstore_create_collection(_load_protocol_collections, _save_protocol_collections,
                                    "protocols", name, "protocol_collections")
    return err if err else {"ok": True, "name": name}


@_agent_endpoint("delete-protocol-collection", write=True)
def _h_delete_protocol_collection(app, payload):
    """Delete a protocol collection AND every protocol in it. Body: ``{name}``."""
    name = payload.get("name")
    if not isinstance(name, str) or not name.strip():
        return ({"error": "missing 'name'"}, 400)
    err = _cstore_delete_collection(_load_protocol_collections, _save_protocol_collections,
                                    "protocols", name, "protocol_collections")
    return err if err else {"ok": True, "deleted": name}


@_agent_endpoint("list-custom-labware")
def _h_list_custom_labware(app, payload):
    """Every custom labware definition as ``[{name, collection}]``."""
    return {"ok": True, "custom_labware": _cstore_items(_load_custom_labware, "labware")}


@_agent_endpoint("get-custom-labware")
def _h_get_custom_labware(app, payload):
    """The Opentrons ``definition`` for a custom labware. Body: ``{name}``. Reference it
    from a plan's labware entry as ``{"labware": name, "slot": N, "definition": <def>}``."""
    coll, it = _cstore_find(_load_custom_labware, "labware", payload.get("name"))
    if it is None:
        return ({"error": "custom labware not found (pass 'name')"}, 404)
    return {"ok": True, "name": it.get("name"), "collection": coll,
            "definition": it.get("definition")}


@_agent_endpoint("save-custom-labware", write=True)
def _h_save_custom_labware(app, payload):
    """Save (or overwrite) a custom labware. Body: ``{name, definition, collection?}`` —
    ``definition`` is an Opentrons labware-definition object with a ``wells`` map."""
    name = _normalize_collection_name(payload.get("name"))
    if name is None:
        return ({"error": "missing or invalid 'name'"}, 400)
    definition = payload.get("definition")
    if not isinstance(definition, dict) or not isinstance(definition.get("wells"), dict):
        return ({"error": "'definition' must be an Opentrons labware object with a 'wells' map"}, 400)
    if _cstore_too_big(definition):
        return ({"error": f"definition too large (> {_OT2_MAX_STORE_BYTES // 1024} KB)"}, 413)
    coll = _normalize_collection_name(payload.get("collection")) or "Default"
    err = _cstore_save_item(_load_custom_labware, _save_custom_labware, "labware", coll,
                            {"name": name, "definition": definition}, "custom_labware")
    return err if err else {"ok": True, "name": name, "collection": coll}


@_agent_endpoint("delete-custom-labware", write=True)
def _h_delete_custom_labware(app, payload):
    """Delete a custom labware — the FIRST match for ``name`` (case-insensitive),
    optionally scoped to ``collection``. Body: ``{name, collection?}``."""
    name = payload.get("name")
    if not isinstance(name, str) or not name.strip():
        return ({"error": "missing 'name'"}, 400)
    err = _cstore_delete_item(_load_custom_labware, _save_custom_labware, "labware", name,
                              "custom_labware", payload.get("collection"))
    return err if err else {"ok": True, "deleted": name}


@_agent_endpoint("list-labware-collections")
def _h_list_labware_collections(app, payload):
    """Named custom-labware collections as ``[{name, count}]``."""
    return {"ok": True,
            "labware_collections": _cstore_collections(_load_custom_labware, "labware")}


@_agent_endpoint("create-labware-collection", write=True)
def _h_create_labware_collection(app, payload):
    """Create an empty named custom-labware collection. Body: ``{name}``."""
    name = _normalize_collection_name(payload.get("name"))
    if name is None:
        return ({"error": "missing or invalid 'name'"}, 400)
    err = _cstore_create_collection(_load_custom_labware, _save_custom_labware, "labware", name,
                                    "custom_labware")
    return err if err else {"ok": True, "name": name}


@_agent_endpoint("delete-labware-collection", write=True)
def _h_delete_labware_collection(app, payload):
    """Delete a custom-labware collection AND every labware in it. Body: ``{name}``."""
    name = payload.get("name")
    if not isinstance(name, str) or not name.strip():
        return ({"error": "missing 'name'"}, 400)
    err = _cstore_delete_collection(_load_custom_labware, _save_custom_labware, "labware", name,
                                    "custom_labware")
    return err if err else {"ok": True, "deleted": name}
