"""
test_parity_scan — the UI↔agent parity map may not drift.

[INV-253]. The 2026-10-16 sweep ([INV-222]) mapped every `action_*`, every
`Binding` and every mutating button against the endpoint registry BY HAND,
found 12 gaps and built 9 of them. Nothing then pinned the result: 26 more
endpoints landed over the next ten weeks and the only parity test in the tree
(`test_parity_endpoints.py`) tests the endpoints that sweep BUILT, not the
mapping itself. So a new UI command with no door, or a new engine function no
endpoint can reach, was invisible again by 2026-12-28 — and a hand sweep is
not repeatable at 310 endpoints.

This is `[INV-240]`'s lesson pointed at parity: **a scanner that silently
stops matching is indistinguishable from a clean tree**, so every half here
asserts a FLOOR on what it found and FAILS when it cannot read something,
rather than scoring it clean. And it is the side-door programme's own rule —
*the test to write for any fail-open guard is the one that pins the list of
things it does not cover, by name, so a new gap is a decision rather than an
accident.*

Two halves, both two-way:

  * **A — UI commands.** Every `action_*` on `PlasmidApp` is either mapped to
    the endpoint(s) that do the same job, or named in `_ACTION_NO_DOOR` with a
    reason. Neither is optional: an unclassified action fails.
  * **B — capability functions.** Every module-level function in a capability
    sibling is either reachable from some endpoint handler (by an AST call
    walk) or named in `_NO_DOOR` with a reason. This is the guard that would
    have caught `[INV-234]` — `splicecraft_cassette` shipped packaged,
    registered and tested while reachable from no endpoint at all.

**The reachability walk is deliberately approximate, and the `_NO_DOOR`
reasons are where that pays off.** It resolves calls by NAME, so it cannot
see through a `_state._x_hook` indirection, it cannot see a function
referenced only from a module-level table, and it cannot tell that a handler
re-implements a helper instead of calling it. All three read as
"unreachable". Writing down WHY is the point: `_ot2_instruments` reads as a
missing endpoint and is in fact already covered by `ot2-status`, whose
`_ot2_state` fetches `/instruments` inline — so the obvious next move, a new
`ot2-instruments` endpoint, would have been a duplicate. (On 2026-12-28 it was
one step from being built; one line here is what stops the next person.)

`REASON_GAP` entries are the live backlog: a capability with no door that
nobody has decided about yet. They are allowed to exist — the test asserts
they are CLASSIFIED, not that the list is empty. `test_report_the_backlog`
prints them with `-s`. It is empty as of 2026-12-29; two of the last six
entries were closed by DELETING the gap rather than building a door, because
checking first showed the reason was wrong (see `_history_consistency_summary`
and `_snapshot_data_files` below). A wrong reason in this table is worse than
no entry: it is what sends the next person to build a duplicate.
"""
from __future__ import annotations

import ast
import collections
import functools
from pathlib import Path

import pytest

import splicecraft as sc

_ROOT = Path(__file__).resolve().parent.parent

# ---------------------------------------------------------------- reason tags

REASON_COVERED = "covered"      # a reachable endpoint does this job another way
REASON_UI = "ui-only"           # the GUI is the only caller, by design
REASON_TOOLING = "tooling"      # build / train / calibration time, not runtime
REASON_POLICY = "policy"        # deliberately human-only, refusal written down
REASON_ASSESSED = "assessed"    # on the don't-re-pitch list, measured and left
REASON_INTERNAL = "internal"    # helper / primitive, no standalone capability
REASON_UNUSED = "unused"        # no caller anywhere — not a door problem
REASON_GAP = "gap"              # a real gap — the backlog, not yet decided

_REASONS = {REASON_COVERED, REASON_UI, REASON_TOOLING, REASON_POLICY,
            REASON_ASSESSED, REASON_INTERNAL, REASON_UNUSED, REASON_GAP}

# The capability layers. The hub is deliberately NOT here: it is the
# application floor (startup, CLI, update, terminal probing, the God-class
# panels), not a capability layer, and its ~172 door-less module-level
# functions are overwhelmingly plumbing. Excluded as a DECISION, asserted in
# `test_hub_exclusion_is_deliberate` so it cannot quietly become an omission.
# The hub is still parsed as a call-graph SOURCE, so a hub handler calling a
# sibling function still counts as a door.
_CAPABILITY_MODULES = (
    "splicecraft_agent", "splicecraft_babs", "splicecraft_backup",
    "splicecraft_biology", "splicecraft_cassette", "splicecraft_cloning",
    "splicecraft_codon", "splicecraft_crispr", "splicecraft_dataaccess",
    "splicecraft_experiments", "splicecraft_fileio", "splicecraft_gels",
    "splicecraft_history", "splicecraft_insdc", "splicecraft_kozak",
    "splicecraft_ledger", "splicecraft_mapimage", "splicecraft_net",
    "splicecraft_opentrons", "splicecraft_persistence", "splicecraft_presets",
    "splicecraft_primer", "splicecraft_record", "splicecraft_regulatory",
    "splicecraft_regulettuce", "splicecraft_search", "splicecraft_seqanalysis",
    "splicecraft_splice", "splicecraft_util",
)

# Parsed for the call graph but never audited: the hub, the CLI sidecar,
# generated model data, seed data, shared mutable state, pure UI primitives.
_GRAPH_ONLY_MODULES = (
    "splicecraft", "splicecraft_cli", "splicecraft_demo_plasmids",
    "splicecraft_errors", "splicecraft_kozak_model", "splicecraft_modals",
    "splicecraft_render", "splicecraft_splice_model", "splicecraft_state",
    "splicecraft_widgets",
)


# ------------------------------------------------------------------ the walk

@functools.lru_cache(maxsize=1)
def _scan():
    """Parse every sibling once.

    Returns ``(defs, calls, endpoints, modfuncs)``:
      * ``defs``      name -> {(module, qualname)}
      * ``calls``     (module, qualname) -> {referenced names}
      * ``endpoints`` endpoint name -> (module, qualname)
      * ``modfuncs``  module -> {module-level function name: lineno}
    """
    defs = collections.defaultdict(set)
    calls = collections.defaultdict(set)
    endpoints: "dict[str, tuple[str, str]]" = {}
    modfuncs = collections.defaultdict(dict)

    class Collector(ast.NodeVisitor):
        def __init__(self, mod):
            self.mod = mod
            self.stack: "list[str]" = []

        def visit_ClassDef(self, node):
            self.stack.append(node.name)
            self.generic_visit(node)
            self.stack.pop()

        def _func(self, node):
            qual = ".".join(self.stack + [node.name])
            key = (self.mod, qual)
            defs[node.name].add(key)
            if not self.stack:
                modfuncs[self.mod][node.name] = node.lineno
            for dec in node.decorator_list:
                fn = dec.func if isinstance(dec, ast.Call) else dec
                nm = (fn.attr if isinstance(fn, ast.Attribute)
                      else getattr(fn, "id", None))
                if (nm == "_agent_endpoint" and isinstance(dec, ast.Call)
                        and dec.args and isinstance(dec.args[0], ast.Constant)):
                    endpoints[dec.args[0].value] = key
            # Every referenced NAME is a call edge. Over-wide on purpose: a
            # wider edge set can only UNDER-report a gap, and an under-reported
            # gap is a false pass nobody would notice, while a false
            # "unreachable" lands in `_NO_DOOR` with a reason beside it.
            for sub in ast.walk(node):
                if isinstance(sub, ast.Call):
                    f = sub.func
                    calls[key].add(f.attr if isinstance(f, ast.Attribute)
                                   else getattr(f, "id", None))
                elif isinstance(sub, ast.Attribute):
                    calls[key].add(sub.attr)
                elif isinstance(sub, ast.Name):
                    calls[key].add(sub.id)
            self.stack.append(node.name)
            self.generic_visit(node)
            self.stack.pop()

        visit_FunctionDef = _func
        visit_AsyncFunctionDef = _func

    for mod in _CAPABILITY_MODULES + _GRAPH_ONLY_MODULES:
        path = _ROOT / f"{mod}.py"
        # Fail CLOSED: a module we cannot read is not a module with no gaps.
        assert path.exists(), f"{mod}.py is gone — update the module lists"
        Collector(mod).visit(ast.parse(path.read_text(encoding="utf-8")))

    return dict(defs), dict(calls), endpoints, dict(modfuncs)


@functools.lru_cache(maxsize=1)
def _endpoint_reachable() -> "frozenset[tuple[str, str]]":
    """Every function reachable from any endpoint handler."""
    defs, calls, endpoints, _ = _scan()
    seen = set(endpoints.values())
    frontier = list(seen)
    while frontier:
        cur = frontier.pop()
        for name in calls.get(cur, ()):
            for target in defs.get(name, ()):
                if target not in seen:
                    seen.add(target)
                    frontier.append(target)
    return frozenset(seen)


@functools.lru_cache(maxsize=1)
def _doorless() -> "tuple[str, ...]":
    """`module.func` for every module-level capability function that no
    endpoint handler can reach."""
    _, _, _, modfuncs = _scan()
    reach = _endpoint_reachable()
    return tuple(sorted(
        f"{mod}.{fn}"
        for mod in _CAPABILITY_MODULES
        for fn in modfuncs.get(mod, {})
        if (mod, fn) not in reach))


@functools.lru_cache(maxsize=1)
def _app_actions() -> "tuple[str, ...]":
    """`action_*` names on `PlasmidApp`, read from the SOURCE — we want what is
    written in the class body, not what a Textual mixin resolves at runtime."""
    tree = ast.parse((_ROOT / "splicecraft.py").read_text(encoding="utf-8"))
    for node in ast.walk(tree):
        if isinstance(node, ast.ClassDef) and node.name == "PlasmidApp":
            return tuple(sorted(
                b.name[len("action_"):] for b in node.body
                if isinstance(b, (ast.FunctionDef, ast.AsyncFunctionDef))
                and b.name.startswith("action_")))
    raise AssertionError("PlasmidApp not found in splicecraft.py — "
                         "the scanner cannot read what it must audit")


def _registry() -> "set[str]":
    return set(sc._state._AGENT_HANDLERS)


# ======================================================================= A
# Every `action_*` on PlasmidApp -> the endpoint(s) that do the same job.
# A tuple, because one UI command often spans several endpoints (the screen
# openers especially: the action opens a screen, the agent calls its verbs).
_ACTION_ENDPOINTS: "dict[str, tuple[str, ...]]" = {
    "add_feature": ("add-feature",),
    "add_to_library": ("add-current-to-library",),
    "annotate_from_presets": ("annotate-from-presets",),
    "capture_to_features": ("capture-features",),
    "capture_ui_snapshot": ("capture-snapshot",),
    "clear_alignments": ("delete-alignment", "list-alignments"),
    "clone_region": ("traditional-clone", "simulate-traditional-cloning"),
    "delete_feature": ("delete-feature",),
    "diff_plasmid": ("diff-plasmid",),
    "edit_residue": ("edit-residue", "plan-residue-edit"),
    "edit_seq": ("replace-sequence",),
    "export_collection": ("bulk-export-collection",),
    "export_commercialsaas": ("export-commercialsaas",),
    "export_fasta": ("export-fasta",),
    "export_genbank": ("export-genbank",),
    "export_gff": ("export-gff",),
    "export_map_image": ("export-map-image",),
    "export_selection": ("export-region",),
    "fetch": ("fetch",),
    "find_annotation": ("find-feature",),
    "find_orfs": ("find-orfs",),
    "find_plasmid": ("search-library",),
    "find_sequence": ("find-sequence",),
    "flip_sequence": ("reverse-complement",),
    "migrate_data": ("export-migrate-archive",),
    "new_plasmid": ("new-plasmid",),
    "open_align_picker": ("multi-align", "store-alignment"),
    "open_alignment_manager": ("list-alignments", "update-alignment"),
    "open_autolab": ("ot2-status", "ot2-compile", "ot2-run"),
    "open_blast": ("blast", "hmmscan"),
    "open_codon_tables": ("list-codon-tables", "add-codon-table"),
    "open_collections": ("list-collections", "create-collection"),
    "open_constructor": ("assemble-into-entry-vector", "golden-gate-assemble"),
    "open_crispr": ("design-guides", "score-guide"),
    "open_entry_vectors": ("list-entry-vectors", "set-entry-vector"),
    "open_enzyme_collections": ("list-enzyme-collections",),
    "open_experiments": ("list-experiments", "create-experiment"),
    "open_file": ("load-file",),
    "open_grammars": ("list-grammars", "create-grammar"),
    "open_mutagenize": ("design-mutagenesis",),
    "open_parts_bin": ("list-parts", "create-part"),
    "open_primer_design": ("design-primers",),
    "open_regulettuce": ("scan-cis-elements", "scan-tata-boxes"),
    "open_sequencing": ("list-plasmidsaurus-items", "align-plasmidsaurus-zip"),
    "open_settings": ("get-settings", "set-setting"),
    "open_simulator": ("simulate-pcr", "pcr-program"),
    "open_synthesis": ("design-synthesis-fragment", "lint-synthesis"),
    "quit": ("shutdown",),
    "redo": ("redo",),
    "reset_origin": ("set-origin",),
    "restore_from_backup": ("restore-backup", "list-backups"),
    "save": ("save",),
    "set_min_primer_binding": ("set-setting",),
    "set_origin_here": ("set-origin",),
    "show_history": ("get-history",),
    "toggle_ascii_map": ("set-setting",),
    "toggle_check_updates": ("set-setting",),
    "toggle_click_debug": ("set-setting",),
    "toggle_connectors": ("set-setting",),
    "toggle_constructor_filter": ("set-setting",),
    "toggle_feature_tooltips": ("set-setting",),
    "toggle_restr": ("set-setting",),
    "toggle_restr_min4": ("set-setting",),
    "toggle_restr_min6": ("set-setting",),
    "toggle_restr_unique": ("set-setting",),
    "transfer_annotations": ("transfer-annotations",),
    "undo": ("undo",),
}

# Every `action_*` with NO endpoint, and why.
_ACTION_NO_DOOR: "dict[str, tuple[str, str]]" = {
    "copy_selection": (REASON_UI, "clipboard"),
    "copy_selection_bottom": (REASON_UI, "clipboard (bottom strand)"),
    "end_of_row": (REASON_UI, "cursor movement"),
    "find_next": (REASON_UI, "search-result navigation; the search itself is "
                             "`find-sequence` / `find-feature`"),
    "find_prev": (REASON_UI, "search-result navigation"),
    "focus_panel_all": (REASON_UI, "panel focus"),
    "focus_panel_library": (REASON_UI, "panel focus"),
    "focus_panel_map": (REASON_UI, "panel focus"),
    "focus_panel_seq": (REASON_UI, "panel focus"),
    "focus_panel_sidebar": (REASON_UI, "panel focus"),
    "master_delete": (
        REASON_POLICY,
        "human-only forever — pinned by "
        "`test_master_delete.py::test_no_agent_endpoint_exposes_wipe` and "
        "`test_parity_endpoints.py::test_master_delete_has_no_endpoint`"),
    "open_babs": (
        REASON_ASSESSED,
        "the in-app assistant tab; an agent calling this API is already an "
        "LLM. `babs-status` reports the engine. See the 2026-10-16 sweep's "
        "don't-re-pitch list"),
    "open_named_menu": (REASON_UI, "menu bar"),
    "select_all": (REASON_UI, "selection"),
    "send_selection_to_pipeline": (REASON_UI,
                                   "inter-panel plumbing, not a capability"),
    "show_help": (REASON_UI, "help text"),
    "show_whats_new": (REASON_UI, "changelog modal"),
    "toggle_map_view": (
        REASON_UI,
        "circular/linear VIEW toggle; `status` reports `view`, and the "
        "`linear_layout` setting is withheld from the agent allowlist"),
}


# ======================================================================= B
# Every door-less module-level capability function, and why it has no door.
_NO_DOOR: "dict[str, tuple[str, str]]" = {
    # --- agent: referenced from a module-level table the walk cannot see ----
    # The walk records names referenced inside FUNCTION BODIES. These eleven
    # are values in the `_AGENT_SETTINGS_ALLOWLIST` dict at module level, so
    # they are fully live — this is the walk's blind spot, not a gap.
    **{f"splicecraft_agent._settings_validator_{s}": (
        REASON_INTERNAL,
        "a value in the module-level `_AGENT_SETTINGS_ALLOWLIST` table; the "
        "walk reads function bodies only")
       for s in ("bool", "choice", "collection_name", "custom_enzymes_csv",
                 "enzyme_name_list", "float_range", "grammar_id", "int_range",
                 "min_len_4_or_6", "text", "text_list")},

    # --- babs ---------------------------------------------------------------
    "splicecraft_babs._iter_ndjson": (REASON_INTERNAL, "NDJSON stream reader"),
    "splicecraft_babs._open_stream": (REASON_INTERNAL, "HTTP stream opener"),
    "splicecraft_babs._to_int": (REASON_INTERNAL, "coercion helper"),
    "splicecraft_babs.ping": (REASON_INTERNAL, "Ollama reachability probe"),
    "splicecraft_babs.build_messages": (REASON_UI, "BabsScreen chat protocol"),
    "splicecraft_babs.chat_stream": (REASON_UI, "BabsScreen chat protocol"),
    "splicecraft_babs.clamp_prompt": (REASON_UI, "BabsScreen chat protocol"),
    "splicecraft_babs.parse_command": (REASON_UI, "BabsScreen slash commands"),
    "splicecraft_babs.strip_think": (REASON_UI, "BabsScreen transcript render"),
    "splicecraft_babs.trim_history": (REASON_UI, "BabsScreen context budget"),
    "splicecraft_babs.toggle_value": (REASON_UI, "BabsScreen settings toggle"),
    "splicecraft_babs.context_length_from_show": (
        REASON_UI, "BabsScreen model-info read"),
    **{f"splicecraft_babs.{fn}": (
        REASON_ASSESSED,
        "BABS local-model management — assessed 2026-10-16 and deliberately "
        "left: an agent calling this API is already an LLM, so managing "
        "another model is low value. Don't re-pitch")
       for fn in ("list_installed", "model_is_installed", "pull_stream",
                  "delete_model", "hf_search_gguf")},

    # --- backup -------------------------------------------------------------
    **{f"splicecraft_backup._master_delete_{fn}": (
        REASON_POLICY,
        "Master Delete target enumeration — the wipe is human-only forever")
       for fn in ("file_targets", "dir_targets", "sibling_targets",
                  "extra_root_files", "residual_paths", "log_files")},
    "splicecraft_backup._import_migrate_archive": (
        REASON_POLICY,
        "migrate-archive IMPORT is deliberately human-only (the export half "
        "is `export-migrate-archive`); a trusted-settings strip runs on it"),
    "splicecraft_backup._format_pre_update_snapshot_table": (
        REASON_INTERNAL, "CLI table rendering for `splicecraft update`"),
    "splicecraft_backup._read_backup_entries": (
        REASON_INTERNAL, "restore-path plumbing under `restore-backup`"),
    "splicecraft_backup._snapshot_data_files": (
        REASON_ASSESSED,
        "a door onto this was MEASURED and refused ([INV-256]). It writes one "
        "copy per file per CALENDAR DAY and skips a file whose copy for today "
        "exists; every launch takes it, so a mid-session call returns [] and "
        "leaves the pre-batch bytes uncovered — an endpoint would answer `ok` "
        "for a safety net that does not cover what the agent just did. "
        "`snapshot-data` wraps `_create_pre_update_snapshot` instead, which "
        "is fresh on every call and restorable through the existing "
        "`restore-pre-update-snapshot`. Reading this tier back IS reachable: "
        "`list-backups` lists it and `restore-backup` restores from it"),
    # `_prune_old_snapshots` + `_run_data_dir_housekeeping` were REASON_GAP
    # here until `reclaim-disk` landed ([INV-256]).

    # --- biology ------------------------------------------------------------
    "splicecraft_biology._iupac_class_for": (
        REASON_INTERNAL, "IUPAC classification primitive"),
    # `_rna_eval_structure` + `_rna_pairtable` were REASON_GAP/INTERNAL here
    # until `eval-rna-structure` landed ([INV-254]).

    # --- cassette -----------------------------------------------------------
    # `_cassette_to_record` was REASON_GAP here until `save-cassette` landed
    # ([INV-254]) — the other half of [INV-234], now closed.

    # --- cloning ------------------------------------------------------------
    "splicecraft_cloning._design_operon_soe_primers": (
        REASON_ASSESSED,
        "native operon domestication (the SOE cure) — assessed 2026-10-16: "
        "one UI worker drives a FOUR-artifact atomic commit, too big to bolt "
        "on; deserves its own pass. Don't re-pitch"),
    "splicecraft_cloning._assemble_scrub_amplicons_real": (
        REASON_UI, "the SynthesisScreen worker behind the same SOE flow"),
    "splicecraft_cloning._build_pupd2_backbone_stub": (
        REASON_INTERNAL, "pUPD2 stub used by the GB simulation path"),
    "splicecraft_cloning._acceptor_label_keyword_re": (
        REASON_INTERNAL, "label-matching regex builder"),
    "splicecraft_cloning._grammar_position_overhangs": (
        REASON_INTERNAL, "grammar overhang lookup primitive"),

    # --- codon --------------------------------------------------------------
    "splicecraft_codon._render_codon_chart": (
        REASON_UI, "the codon-usage chart widget"),
    # `_parse_codon_tsv` was REASON_GAP here ("low value, `raw` is the
    # workaround") until `add-codon-table`'s `source: "tsv"` landed. The
    # excuse was wrong: `raw` takes integer counts and the usual export is
    # frequency-per-thousand, so the workaround required the caller to make
    # the whole-file scale decision that this parser documents as having
    # once inverted a host's codon preference ([INV-256]).

    # --- crispr -------------------------------------------------------------
    "splicecraft_crispr._cas_variant_names": (
        REASON_COVERED, "`list-cas-variants` returns the full variant dicts"),

    # --- dataaccess ---------------------------------------------------------
    "splicecraft_dataaccess._save_settings": (
        REASON_INTERNAL, "settings writer under the flush path"),
    "splicecraft_dataaccess._model_collection_name_taken": (
        REASON_ASSESSED, "BABS model collections — see the BABS entries above"),
    "splicecraft_dataaccess._find_model_collection": (
        REASON_INTERNAL,
        "a resolver value in the module-level `_AGENT_SETTINGS_REFERENTS` "
        "table, so it IS live — the same function-bodies-only blind spot as "
        "the `_settings_validator_*` entries above"),
    # The six protocol/labware pointer accessors were REASON_GAP here until
    # `get`/`set-active-protocol-collection` and the labware pair landed
    # ([INV-254]).

    # --- fileio -------------------------------------------------------------
    "splicecraft_fileio._commercialsaas_iter_location_parts": (
        REASON_INTERNAL, "`.dna` location-packet walker"),
    "splicecraft_fileio._entry_predates_dna_reader_revision": (
        REASON_INTERNAL, "migration predicate"),
    "splicecraft_fileio._delete_dna_original": (
        REASON_INTERNAL, "blob-store GC, fired by housekeeping"),
    "splicecraft_fileio._summarize_perbase_tsv": (
        REASON_UI, "per-base quality summary for SequencingScreen"),
    "splicecraft_fileio._parse_plasmidsaurus_zip": (
        REASON_UI,
        "whole-run zip read for SequencingScreen; the agent route is "
        "`list-plasmidsaurus-members` + `align-plasmidsaurus-zip`, which take "
        "a local `path` and one `member`"),
    "splicecraft_fileio._parse_plasmidsaurus_summary": (
        REASON_UI, "run-level summary for SequencingScreen"),

    # --- history (the whole HistoryViewer presentation cluster) -------------
    **{f"splicecraft_history.{fn}": (REASON_UI, "HistoryViewer presentation")
       for fn in ("_history_size_label", "_history_tree_label",
                  "_history_reference_label", "_history_name_key",
                  "_history_former_name", "_history_populate_tree",
                  "_history_protocol_step_cells", "_history_protocol_renderable",
                  "_history_detail_lines")},
    "splicecraft_history._history_consistency_summary": (
        REASON_UI,
        "the viewer header's one-line Rich-markup count of the warnings. The "
        "GAP reason this replaced was WRONG and was checked before anything "
        "was built ([INV-256]): `get-history` already returns `warnings` from "
        "`_history_node_warnings(root, seq, enzymes=…)`, the SAME call with "
        "the same arguments that both viewers make, so the agent has the list "
        "this function reduces to a count"),

    # --- insdc (public surface of SpliceCraft's own GenBank reader) ---------
    **{f"splicecraft_insdc.{fn}": (
        REASON_INTERNAL, "INSDC reader internals")
       for fn in ("_definition", "_keywords", "_split_keywords", "_ref_attr",
                  "_ref_id", "_set_ann")},
    "splicecraft_insdc.parse_location": (
        REASON_INTERNAL,
        "exported reader primitive (`__all__`) — a location parser, not a "
        "user-facing capability"),
    "splicecraft_insdc.genbank_record_count": (
        REASON_INTERNAL,
        "exported counting primitive; `bulk-import-folder` reports what it "
        "imported"),
    # `repair_note` was REASON_GAP here until `load-file` and `fetch` began
    # returning it ([INV-254]). It read as reachable-from-nowhere while the
    # File > Open toast called it all along, because that call site aliases
    # the import — the scanner's name-based graph cannot see through an alias.

    # --- kozak / splice: generation-time, shipped as vendored model data ----
    **{f"splicecraft_kozak.{fn}": (
        REASON_TOOLING,
        "model training / loading — regenerated via "
        "`scripts/calibrate_kozak.py`, never at runtime")
       for fn in ("_kozak_train", "_kozak_count_matrix", "_kozak_load_model")},
    **{f"splicecraft_splice.{fn}": (
        REASON_TOOLING, "model training / loading, not a runtime path")
       for fn in ("_splice_train", "_splice_count_matrix",
                  "_splice_load_model")},
    **{f"splicecraft_splice.{fn}": (
        REASON_COVERED,
        "model introspection; `splice-model` reports the summary via "
        "`_splice_model_summary`")
       for fn in ("_splice_consensus", "_splice_position_bits")},

    # --- opentrons ----------------------------------------------------------
    "splicecraft_opentrons._ot2_health": (
        REASON_COVERED,
        "`ot2-status` fetches `/health` inline via `_ot2_state`; this "
        "standalone call is the AutolabScreen's connect probe"),
    "splicecraft_opentrons._ot2_instruments": (
        REASON_UNUSED,
        "NO caller anywhere — `_ot2_state` (behind `ot2-status`) fetches "
        "`/instruments` inline, so the pipette read IS exposed and this "
        "parallel implementation is dead. Do NOT build an `ot2-instruments` "
        "endpoint on it"),
    "splicecraft_opentrons._ot2_monitor": (
        REASON_UNUSED,
        "NO caller anywhere — `ot2-run` monitors robot state inline "
        "throughout a run; this standalone loop was superseded"),
    "splicecraft_opentrons._ot2_build_labware_def": (
        REASON_COVERED,
        "AutolabScreen's custom-labware builder; `save-custom-labware` is the "
        "agent route"),
    "splicecraft_opentrons._ot2_custom_load_name": (
        REASON_INTERNAL, "load-name slug for a custom labware definition"),
    # `_ot2_cherrypick_steps` was REASON_GAP here until `ot2-cherrypick`
    # landed ([INV-256]). The excuse — "an agent can build the transfer list
    # itself" — held only if it also re-derives the row-major plasmid→well
    # mapping `ot2-plate-map` uses, and the builder drops a pick past the
    # destination capacity SILENTLY, which is what the endpoint refuses.
    "splicecraft_opentrons._ot2_usb_serial_hint": (
        REASON_UI, "USB-connection hint text for the discover modal"),
    "splicecraft_opentrons._ot2_host_is_link_local": (
        REASON_INTERNAL, "USB/link-local address predicate"),
    # `_ot2_discover` / `_ot2_sweep_candidates` / `_ot2_probe_robot` /
    # `_ot2_mdns_responders` / `_ot2_build_mdns_query` / `_ot2_render_deck`
    # were REASON_GAP here until `ot2-discover` + `ot2-deck-map` landed
    # ([INV-253]); `test_no_stale_no_door_entries` is what made removing them
    # mandatory rather than optional.

    # --- persistence --------------------------------------------------------
    "splicecraft_persistence._backup_filename_pattern": (
        REASON_INTERNAL, "backup filename glob"),
    # `_compress_old_backups` ("backup rotation, fired by the save engine")
    # left this list when `reclaim-disk` landed: housekeeping calls it, so it
    # is now reachable ([INV-256]).

    # --- primer -------------------------------------------------------------
    "splicecraft_primer._design_cloning_primers": (
        REASON_COVERED,
        "`design-primers` mode `cloning` wraps `_design_cloning_primers_raw`; "
        "this wrapper resolves enzyme NAMES to sites for the UI first"),
    "splicecraft_primer._mut_parse": (
        REASON_INTERNAL, "mutation-spec parser under `design-mutagenesis`"),
    "splicecraft_primer._mut_extract_cds": (
        REASON_INTERNAL, "CDS extraction for the Mutagenize modal"),
    "splicecraft_primer._mut_aa_to_codons": (
        REASON_INTERNAL, "amino-acid → codon map"),
    "splicecraft_primer._mut_thermo_cache_clear": (
        REASON_INTERNAL, "cache bust"),
    "splicecraft_primer._as_complement": (
        REASON_INTERNAL, "complement helper"),

    # --- regulatory / regulettuce / seqanalysis -----------------------------
    "splicecraft_regulatory._score_promoter": (
        REASON_INTERNAL,
        "standalone σ70 scorer for a given −35/spacer/−10; `scan-promoters` "
        "shares the composite core, not this entry point"),
    "splicecraft_seqanalysis._label_keyword_re": (
        REASON_INTERNAL, "label-matching regex builder"),

    # --- search (HMM-DB remote version check, BlastModal only) --------------
    **{f"splicecraft_search.{fn}": (
        REASON_UI,
        "HMM-DB update check behind the Blast / HMM catalog modals; the agent "
        "route is `list-hmm-databases` / `download-hmm-database`")
       for fn in ("_fetch_hmm_db_remote_version", "_hmm_db_should_check_remote",
                  "_record_hmm_db_remote_version")},
    "splicecraft_search._parse_pfam_version_text": (
        REASON_INTERNAL, "Pfam version-string parser"),
    "splicecraft_search._program_query_kind": (
        REASON_INTERNAL,
        "BLAST program/query pairing; the endpoint route is the "
        "`_detect_query_program` hook"),

    # --- util ---------------------------------------------------------------
    "splicecraft_util._is_seq_zip_path": (
        REASON_UI, "file-picker extension predicate"),
    # The five `_citation_*` helpers were REASON_GAP here until the `cite`
    # endpoint closed the CLI↔agent asymmetry ([INV-254]).
}


# =================================================================== tests A

def test_every_ui_action_is_classified():
    """Every `action_*` on PlasmidApp has a door or a written reason."""
    actions = set(_app_actions())
    classified = set(_ACTION_ENDPOINTS) | set(_ACTION_NO_DOOR)
    missing = sorted(actions - classified)
    assert not missing, (
        f"{len(missing)} PlasmidApp action(s) are neither mapped to an "
        f"endpoint nor named in `_ACTION_NO_DOOR`. Each is a DECISION: give "
        f"it a door, or say why it has none.\n  " + "\n  ".join(missing))


def test_no_stale_action_classifications():
    """Two-way: an action that was renamed or removed must not linger here."""
    actions = set(_app_actions())
    stale = sorted((set(_ACTION_ENDPOINTS) | set(_ACTION_NO_DOOR)) - actions)
    assert not stale, (
        "classified action(s) that no longer exist on PlasmidApp:\n  "
        + "\n  ".join(stale))


def test_no_action_is_classified_twice():
    both = sorted(set(_ACTION_ENDPOINTS) & set(_ACTION_NO_DOOR))
    assert not both, f"action(s) both mapped and excused: {both}"


def test_mapped_endpoints_all_exist():
    """A door named here must be a door that exists — this is the half that
    rots silently when an endpoint is renamed."""
    live = _registry()
    bad = sorted({ep for eps in _ACTION_ENDPOINTS.values() for ep in eps}
                 - live)
    assert not bad, (
        "`_ACTION_ENDPOINTS` names endpoint(s) that are not in the live "
        f"registry: {bad}")


# =================================================================== tests B

def test_every_doorless_capability_is_classified():
    """The `[INV-234]` guard: a capability function no endpoint can reach is
    either explained or a gap nobody noticed."""
    missing = sorted(set(_doorless()) - set(_NO_DOOR))
    assert not missing, (
        f"{len(missing)} capability function(s) are reachable from NO "
        f"endpoint and unlisted. Give each a door, or add it to `_NO_DOOR` "
        f"with a reason (see the tags at the top of this file).\n  "
        + "\n  ".join(missing))


def test_no_stale_no_door_entries():
    """Two-way: an entry that gained a door, or vanished, must be removed —
    otherwise the list slowly becomes fiction."""
    stale = sorted(set(_NO_DOOR) - set(_doorless()))
    assert not stale, (
        "`_NO_DOOR` lists function(s) that are now reachable from an endpoint "
        "(or no longer exist). Remove them — a stale excuse hides the next "
        f"real gap:\n  " + "\n  ".join(stale))


@pytest.mark.parametrize("table_name", ["_ACTION_NO_DOOR", "_NO_DOOR"])
def test_reasons_are_tagged_and_explained(table_name):
    table = {"_ACTION_NO_DOOR": _ACTION_NO_DOOR, "_NO_DOOR": _NO_DOOR}[table_name]
    for key, value in table.items():
        assert isinstance(value, tuple) and len(value) == 2, (
            f"{table_name}[{key!r}] must be (reason_tag, explanation)")
        tag, why = value
        assert tag in _REASONS, f"{table_name}[{key!r}]: unknown tag {tag!r}"
        assert why.strip(), f"{table_name}[{key!r}]: empty explanation"
        # A length floor on EVERY tag only buys padding: "clipboard" is the
        # complete and correct reason for `copy_selection`. It is the
        # load-bearing tags that need prose — the ones asserting something
        # checkable about the rest of the tree, where a wrong or vague line
        # is what lets a duplicate get built or a policy get re-litigated.
        if tag in (REASON_COVERED, REASON_UNUSED, REASON_GAP,
                   REASON_ASSESSED, REASON_POLICY):
            assert len(why) >= 40, (
                f"{table_name}[{key!r}] is tagged {tag!r}, which claims "
                f"something about the rest of the tree — say WHAT, and where "
                f"the capability lives instead: {why!r}")


# ============================================================ fail-closed

def test_the_scanner_actually_found_things():
    """`[INV-240]`: a scanner that silently stops matching looks exactly like
    a clean tree. Floors, so it cannot."""
    defs, calls, endpoints, modfuncs = _scan()
    assert len(_app_actions()) >= 80, (
        f"only {len(_app_actions())} PlasmidApp actions found — the AST walk "
        f"has stopped matching")
    assert len(endpoints) >= 300, (
        f"only {len(endpoints)} endpoints found by the AST walk")
    scanned = sum(len(modfuncs.get(m, {})) for m in _CAPABILITY_MODULES)
    assert scanned >= 1200, (
        f"only {scanned} capability functions scanned across "
        f"{len(_CAPABILITY_MODULES)} modules")
    for mod in _CAPABILITY_MODULES:
        assert modfuncs.get(mod), (
            f"{mod} contributed no module-level functions — it is either "
            f"empty or the walk is broken")


def test_ast_endpoints_match_the_live_registry():
    """If the walk cannot see an endpoint, half B's reachability is computed
    from an incomplete root set and under-reports gaps."""
    _, _, endpoints, _ = _scan()
    live = _registry()
    assert set(endpoints) == live, (
        f"AST-visible endpoints != live registry.\n"
        f"  only in AST : {sorted(set(endpoints) - live)}\n"
        f"  only in live: {sorted(live - set(endpoints))}")


def test_hub_exclusion_is_deliberate():
    """The hub is excluded from half B by DECISION. Assert it is still parsed
    as a graph source and still has door-less functions, so the exclusion
    stays a decision rather than quietly becoming an omission."""
    _, _, _, modfuncs = _scan()
    assert "splicecraft" in _GRAPH_ONLY_MODULES
    assert "splicecraft" not in _CAPABILITY_MODULES
    hub = modfuncs.get("splicecraft") or {}
    assert len(hub) >= 500, (
        f"only {len(hub)} hub module-level functions parsed — the hub must "
        f"still feed the call graph or sibling functions it reaches will "
        f"read as door-less")
    reach = _endpoint_reachable()
    doorless_hub = [f for f in hub if ("splicecraft", f) not in reach]
    assert doorless_hub, (
        "the hub now has NO door-less module-level functions — if that is "
        "real, promote it into `_CAPABILITY_MODULES` and audit it")


def test_report_the_backlog(capsys):
    """Not a guard — the readout. `pytest -s -k report_the_backlog` prints
    every capability with no door that nobody has decided about.

    The backlog is EMPTY as of 2026-12-29: the 29 entries the scanner found
    on 2026-12-28 were worked down to zero, the last four built as
    `snapshot-data` / `reclaim-disk` / `add-codon-table source=tsv` /
    `ot2-cherrypick` ([INV-256]). Empty is a state, not an error — it means
    every door-less capability now carries a decision, not that the scanner
    stopped looking. The floors in `test_the_scanner_actually_found_things`
    are what hold THAT line; this one just prints.
    """
    gaps = {k: v for k, v in
            list(_ACTION_NO_DOOR.items()) + list(_NO_DOOR.items())
            if v[0] == REASON_GAP}
    with capsys.disabled():
        if gaps:
            print(f"\n  parity backlog — {len(gaps)} unbuilt capability(ies):")
            for key in sorted(gaps):
                print(f"    {key}\n        {gaps[key][1]}")
        else:
            print(f"\n  parity backlog — EMPTY. "
                  f"{len(_ACTION_NO_DOOR) + len(_NO_DOOR)} door-less "
                  f"capability(ies), every one with a recorded decision.")
