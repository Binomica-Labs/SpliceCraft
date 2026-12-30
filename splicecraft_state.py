"""Shared mutable process state for SpliceCraft (layer 0).

Module-level flags that the monolith kept as bare globals and mutated at runtime
(`global _ASCII_MODE; _ASCII_MODE = ...`) move here, one source of truth, so the
hub, every sibling module, and the test suite all read and write the *same*
storage.

ACCESS RULE (this is a footgun if ignored):

    import splicecraft_state as state
    if state._ASCII_MODE: ...          # GOOD - reads the live value
    state._ASCII_MODE = True           # GOOD - writes the live value

    from splicecraft_state import _ASCII_MODE   # BAD - binds a STALE COPY;
                                                # later writes here are invisible
                                                # to it, and monkeypatching the
                                                # module attr won't reach it.

`tests/test_state_module.py` enforces that no module keeps such a stale shadow.
Tests monkeypatch these via the module object (`monkeypatch.setattr(sc._state,
"_ASCII_MODE", ...)`), which every reader then sees.

This module imports nothing from the rest of the package and is safe to import
from any layer.
"""
from __future__ import annotations

import threading
from collections import OrderedDict as _OrderedDict
from pathlib import Path
from typing import Any as _Any, Callable as _Callable

# ── Render tier ──────────────────────────────────────────────────────────────
# Set by `_select_render_tier()` / `_set_ascii_mode()` in splicecraft.py; read
# by the map + helix renderers (fresh every frame) and folded into the
# PlasmidMap draw-cache key so the live Settings toggle busts the cache.
#
# `_ASCII_MODE`: emit the 7-bit-ASCII density-ramp fallback instead of Unicode
# braille/glyphs (a terminal that can't emit UTF-8). Forced on by
# SPLICECRAFT_ASCII=1.
_ASCII_MODE: bool = False

# `_ASCII_FORCED`: True when ASCII was FORCED by capability (the
# SPLICECRAFT_ASCII env var, or a terminal that genuinely can't emit UTF-8)
# rather than CHOSEN via the toggle. Gates whether a saved `ascii_map`
# preference may restore braille at launch: it may not when braille literally
# can't render (mojibake), but it may when the only problem was a font missing
# the glyphs (UTF-8 fine, dots show as boxes).
_ASCII_FORCED: bool = False

# ── Terminal capability ──────────────────────────────────────────────────────
# `_WIN_UTF8_CONSOLE`: set True when `_windows_enable_utf8_console()` switched the
# Windows console output code page to UTF-8 (chcp 65001). Surfaced in the
# `startup.terminal_capabilities` event for diagnostics.
_WIN_UTF8_CONSOLE: bool = False

# `_ESCAPE_ASPECT`: the terminal's measured character-cell pixel ratio, set once
# at startup by main() (before Textual owns stdin) from a CSI 16t/14t self-report.
# Preferred over TIOCGWINSZ because many terminals answer the query yet leave the
# ioctl pixel fields at zero. None until measured (caller keeps the 2:1 default).
_ESCAPE_ASPECT: "float | None" = None


# ── Library capability (feature availability) ─────────────────────────────────
# `_PYHMMER_AVAILABLE`: True when the optional `pyhmmer` package imported cleanly.
# The hub computes it once at import (`_state._PYHMMER_AVAILABLE = _probe_pyhmmer()`);
# both the in-process BLAST/HMMER search (hub) and the HMM-DB downloader+hmmpress
# (splicecraft_search) read it. Migrated to _state (demand-driven) so the search
# sibling can gate hmmpress on it without importing the hub. Tests exercising the
# no-pyhmmer path patch `_state._PYHMMER_AVAILABLE`.
_PYHMMER_AVAILABLE: bool = False


# ── Caches, generation counters, background-write coordination (Phase A1) ──
# Migrated out of the hub; accessed `_state.<name>`. Not conftest-patched.
_BLAST_CACHE_GENERATION: int = 0
_DANGLING_ACTIVE_COLLECTION_NAME: "str | None" = None
# One-shot startup notice: "N plasmids/primers that belonged to no collection
# were kept in <collection>" — set by the hub's orphan rescue, shown by
# `PlasmidApp.on_mount` (same hand-off as the dangling-collection name).
_RECOVERED_ORPHANS_NOTICE: "list[str]" = []
# Set when startup found the library/active-collection mirror marked
# dirty and therefore REFUSED to overwrite the library from the
# collection. Read + cleared once by `PlasmidApp.on_mount`.
_MIRROR_DIRTY_RECOVERY_NAME: "str | None" = None
# Same, for the primer / parts-bin / notebook mirrors (audit 2026-09-22):
# the kinds whose startup restore was refused because the live file is newer.
_MIRROR_DIRTY_RECOVERY_KINDS: "set[str]" = set()
_SPELLCHECK_ENGINE: "_Any | None" = None
_WHATS_NEW_CACHE: "tuple[str, float, str] | None" = None  # (path, mtime, body_md)
_collection_sync_pending: "tuple[str, list[dict], int] | None" = None
# The deferred mirror the background worker has POPPED off `_pending` but not
# yet written. It exists because `_land_pending_collection_sync` — the barrier
# `_collections_transaction` / `_migrate_import_transaction` use to satisfy
# [INV-224] #3/#4 — only ever looked at `_pending`, while the worker pops that
# slot and only THEN blocks on `_cache_lock`. In that window the barrier
# answered "nothing in flight", the transaction renamed/deleted/imported over
# it, and the mirror was dropped afterwards along with the `.mirror-dirty`
# marker that was the newer library file's only protection — losing a library
# change, or landing this machine's old library inside a freshly imported
# collection (audit 2026-11-09). The barrier now takes a popped mirror OVER
# rather than waiting for it, which cannot deadlock: the worker is blocked on
# the very lock the barrier's caller holds.
_collection_sync_inflight: "tuple[str, list[dict], int] | None" = None
_collection_sync_thread: "threading.Thread | None" = None
# Per mirror kind: the sequence number of the latest live-file write whose
# container mirror was deferred (`_mark_mirror_pending`). A deferred mirror
# clears the marker only when it carries the CURRENT number, so a mirror that
# lands after a newer write was raised cannot declare the files in agreement.
_mirror_pending_seq: "dict[str, int]" = {}
_feature_library_index_cache: "tuple[int, dict[tuple[str, str], str]] | None" = None
_features_generation: int = 0
_primer_usage_cache: "dict[str, int] | None" = None
_primer_usage_cache_gen: int = 0
_settings_flush_pending: "dict | None" = None
_settings_flush_running: bool = False

# Agent-API endpoint registry (Phase D) — `{name: (handler_fn, write_bool)}`,
# populated at import by the `_agent_endpoint` decorator. Migrated to _state so
# the splicecraft_agent sibling's handlers AND the hub's stay-behind handlers
# register into the SAME dict; the hub keeps a same-object alias
# (`_AGENT_HANDLERS = _state._AGENT_HANDLERS`) since it is mutated in place and
# NEVER reassigned (the `_cache_lock` pattern), so the server dispatch, the
# `sc._AGENT_HANDLERS` tests, and the getsource guards all resolve unchanged.
_AGENT_HANDLERS: "dict[str, tuple]" = {}

# Live running-app singleton (a hub-side `_LiveAppRef` holder). Migrated to
# _state so the splicecraft_agent sibling's save-failure notifier
# (`_agent_save_or_500`) reaches the running app without importing the hub. The
# hub keeps a same-object alias (`_LIVE_APP_REF = _state._LIVE_APP_REF`); the
# holder is created once + mutated via .set()/.acquire()/.release(), never
# reassigned (the `_AGENT_HANDLERS` / `_cache_lock` pattern).
_LIVE_APP_REF: "_Any" = None

# ── HMM-DB download coordination (sweep #28) ──
# Cross-modal-instance "is this DB already downloading?" guard + its lock.
# Migrated to _state (demand-driven) so the HMM-DB downloader (splicecraft_search)
# and the agent download handler's 409-check share the SAME set/lock object
# (mutated in place; the hub keeps NO alias — readers use `_state.<name>`).
_HMM_DB_DOWNLOAD_INFLIGHT: "set[str]" = set()
_HMM_DB_DOWNLOAD_INFLIGHT_LOCK = threading.Lock()


# ── Persisted-data caches (Phase A2a) ──────────────────────────────
# Migrated from the hub; conftest._patch + the Master-Delete reset target
# them here automatically. Accessed `_state.<name>`.
_codon_tables_cache: "list | None" = None
_collections_cache: "list | None" = None
_custom_enzymes_cache: "list | None" = None
_custom_labware_cache: "list | None" = None   # OT-2 custom labware definitions
_entry_vectors_cache: "list | None" = None
_enzyme_collections_cache: "list | None" = None
_experiment_projects_cache: "list | None" = None
_experiments_cache: "list | None" = None
_model_collections_cache: "list | None" = None   # BABS model picker (INV-139)
_feature_colors_cache: "dict[str, str] | None" = None
_features_cache: "list | None" = None
_gels_cache: "list | None" = None
_grammars_cache: "list | None" = None
_hmm_db_catalog_cache: "list | None" = None
_library_cache: "list | None" = None
_parts_bin_cache: "list | None" = None
_parts_bin_collections_cache: "list | None" = None
_primer_collections_cache: "list | None" = None
_primers_cache: "list | None" = None
_protein_collections_cache: "list | None" = None
_protein_motifs_cache: "list | None" = None
_protocol_collections_cache: "list | None" = None   # OT-2 saved protocol designs
_settings_cache: "dict | None" = None


# ── One-shot backfill / name-trim flags (Phase A2b) ──
_collections_backfill_done: bool = False
_collections_origin_history_backfill_done: bool = False
_entry_vectors_name_trim_done: bool = False
_id_name_backfill_done: bool = False
_origin_history_backfill_done: bool = False
_parts_bin_collections_backfill_done: bool = False
_parts_bin_sequence_backfill_done: bool = False
_primer_collections_backfill_done: bool = False
_primers_name_trim_done: bool = False


# ── The save-authorization chokepoint flag (Phase A2c) ──
# Flipped by `_authorize_writes` / `_authorize_writes_for_sandbox`; checked
# by `_refuse_unauthorized_write` / `_refuse_unauthorized_delete` (gating
# every _save_*). The single guard protecting real user data from an
# unsandboxed import. Writer + checks both go through _state → always in sync.
_SAVES_AUTHORIZED: bool = False
_SAVES_AUTHORIZED_REASON: str = ""


# ── Read-only agent attach (`splicecraft --agent --read-only`) ────
# Set by `main()` when the process was launched read-only so it can attach
# to a data dir another SpliceCraft (typically the GUI) already holds the
# lock on. Checked by `_agent_invoke`, which refuses every handler
# registered `write=True` with a 409 naming the lock holder.
#
# This is the FRIENDLY gate — it answers with an actionable error instead of
# a traceback. The gate that actually protects the data is the absence of
# `_authorize_writes`: a read-only process never flips `_SAVES_AUTHORIZED`,
# so `_refuse_unauthorized_write` raises on any `_save_*` that somehow got
# past the 409 (a handler mis-registered `write=False`, or a read endpoint
# that mutates as a side effect). Two independent layers, deliberately —
# a read-only mode that relies on one flag being correct everywhere is a
# mode that writes the day one endpoint is registered wrong.
_AGENT_READ_ONLY: bool = False
# PID of the process holding the data-dir lock when we attached read-only
# (0 when the lock was free / unreadable). Reported in the 409 so the caller
# knows WHICH process to quit to get write access back.
_AGENT_READ_ONLY_HOLDER_PID: int = 0


# ── Data directory (Phase B-prep) ──────────────────────────────────
# The resolved user-data dir. COMPUTED by the hub at import time
# (`_state._DATA_DIR = _user_data_dir()`); placeholder here so readers + the
# conftest sandbox patch resolve it. Everything path-related hangs off this.
_DATA_DIR: Path = None  # type: ignore[assignment]
# Set at import by the hub's `_user_data_dir` when `$XDG_DATA_HOME` is not an
# absolute path (platformdirs >= 4.11 ignores it; older releases resolved it
# against the working directory) AND a SpliceCraft data dir still sits at that
# old location. Read + cleared once by `PlasmidApp.on_mount`, which shows it as
# a warning — the same hand-off `_DANGLING_ACTIVE_COLLECTION_NAME` uses.
_DATA_DIR_NOTICE: "str | None" = None
# `_DNA_ORIGINALS_DIR` — the .dna CommercialSaaS-roundtrip sidecar dir (a
# `_DATA_DIR`-derived sub-dir). Migrated here (Phase D, the fileio-extraction
# prerequisite) so the fileio sibling can reach it without an upward hub import;
# the hub sets the real `_DATA_DIR/dna_originals` at import. Enumerated BY NAME in
# the hub's `_USER_DATA_DIR_ATTRS` + resolved via `_resolve_state_or_hub` (checks
# _state first), so master-delete / snapshot / housekeeping still cover it.
_DNA_ORIGINALS_DIR: Path = None  # type: ignore[assignment]

# ── Per-file data paths (Phase B-prep) — the hub sets the real `_DATA_DIR/...`
# values at import; declared here (typed Path) so every `_state._X_FILE` reader
# type-checks and pyright knows the attribute. Placeholder None until the hub runs.
_AGENT_TOKEN_FILE: Path = None  # type: ignore[assignment]
_CODON_TABLES_FILE: Path = None  # type: ignore[assignment]
_COLLECTIONS_FILE: Path = None  # type: ignore[assignment]
_CRASH_RECOVERY_DIR: Path = None  # type: ignore[assignment]
_CUSTOM_ENZYMES_FILE: Path = None  # type: ignore[assignment]
_CUSTOM_LABWARE_FILE: Path = None  # type: ignore[assignment]  # OT-2 custom labware defs
_DATA_VERSION_FILE: Path = None  # type: ignore[assignment]
_ENTRY_VECTORS_FILE: Path = None  # type: ignore[assignment]
_ENZYME_COLLECTIONS_FILE: Path = None  # type: ignore[assignment]
_EXPERIMENT_PROJECTS_FILE: Path = None  # type: ignore[assignment]
_EXPERIMENTS_DIR: Path = None  # type: ignore[assignment]
_EXPERIMENTS_FILE: Path = None  # type: ignore[assignment]
_FEATURE_COLORS_FILE: Path = None  # type: ignore[assignment]
_FEATURES_FILE: Path = None  # type: ignore[assignment]
_GELS_FILE: Path = None  # type: ignore[assignment]
_GRAMMARS_FILE: Path = None  # type: ignore[assignment]
_HMM_DATABASES_DIR: Path = None  # type: ignore[assignment]
_HMM_DB_CATALOG_FILE: Path = None  # type: ignore[assignment]
_LIBRARY_FILE: Path = None  # type: ignore[assignment]
_MODEL_COLLECTIONS_FILE: Path = None  # type: ignore[assignment]  # BABS model picker (INV-139)
_PARTS_BIN_COLLECTIONS_FILE: Path = None  # type: ignore[assignment]
_PARTS_BIN_FILE: Path = None  # type: ignore[assignment]
_PLASMID_BLOB_DIR: Path = None  # type: ignore[assignment]
# Append-only provenance ledger dir ([INV-250]); set beside the blob dir.
_PROVENANCE_DIR: Path = None  # type: ignore[assignment]
_PLUGINS_DIR: Path = None  # type: ignore[assignment]
_PRIMER_COLLECTIONS_FILE: Path = None  # type: ignore[assignment]
_PRIMERS_FILE: Path = None  # type: ignore[assignment]
_PROTEIN_COLLECTIONS_FILE: Path = None  # type: ignore[assignment]
_PROTEIN_MOTIFS_FILE: Path = None  # type: ignore[assignment]
_PROTOCOL_COLLECTIONS_FILE: Path = None  # type: ignore[assignment]  # OT-2 saved protocols
_SETTINGS_FILE: Path = None  # type: ignore[assignment]
_UI_SNAPSHOTS_DIR: Path = None  # type: ignore[assignment]
_sc_version: str = ""  # set by the hub from __version__ (splicecraft_record stamp)
_sc_released: str = ""  # set by the hub from _RELEASE_DATE (the `cite` endpoint)


# ── Persistence-engine config (Phase B-main) ───────────────────────
# Tunables for the domain-agnostic save/load engine (`_safe_save_json`,
# `_prune_backups`, `_safe_load_json`, …, extracted to
# splicecraft_persistence). They live here — not in the engine sibling —
# because the test suite monkeypatches them (`monkeypatch.setattr(_state,
# "_BACKUP_RETENTION_COUNT", 3)`) to exercise pruning/oversize paths without
# fabricating gigabyte files, and a single shared copy keeps the engine's
# reads and the test's writes in sync (a by-value re-export would desync).

# Schema-envelope version stamped into every data file ({"_schema_version":
# N, "entries": [...]}). Legacy bare-list files (pre-0.3.1) load + get rewrapped
# as an envelope on next save.
_CURRENT_SCHEMA_VERSION: int = 1

# Per-path observed schema versions. When `_safe_load_json` reads a file
# written by a NEWER SpliceCraft (schema_version > current), it stashes the
# observed version here keyed by absolute path string so the next
# `_safe_save_json` for that path preserves it rather than demoting the stamp
# (which would make a future migrator double-migrate already-current fields).
# MUTABLE + shared between load + save → must be one copy here.
_OBSERVED_SCHEMA_VERSIONS: "dict[str, int]" = {}

# Multi-generation backup retention. Each `_safe_save_json` keeps the prior
# file as `<file>.bak` (latest) + `<file>.bak.YYYYMMDD-HHMMSS` (rotating); the
# newest `_BACKUP_RETENTION_COUNT` timestamped generations survive.
_BACKUP_RETENTION_COUNT: int = 10
# Aggregate byte ceiling across ALL timestamped backups of ONE base file.
# After count-pruning, `_prune_backups` drops oldest backups until the total
# falls under this cap — but never below `_BACKUP_MIN_KEEP` newest generations
# (a large single file must keep some rollback points).
_BACKUP_TOTAL_SIZE_CAP_BYTES: int = 1024 * 1024 * 1024   # 1 GB per base file
_BACKUP_MIN_KEEP: int = 2   # never byte-prune below this many newest backups

# Lost-entries spillover (the shrink-guard + raw-bytes recovery copies) lives
# in a sibling `lost_entries/` dir, two-stage-pruned like the backups.
_LOST_ENTRIES_DIR_NAME: str = "lost_entries"
_LOST_ENTRIES_RETENTION_COUNT: int = 5
_LOST_ENTRIES_TOTAL_SIZE_CAP_BYTES: int = 500 * 1024 * 1024   # 500 MB

# Read-back validation threshold. After writing a save's temp file,
# `_safe_save_json` re-reads it before the atomic swap; files at/under this
# size get a full `json.loads` + entry-count check, larger files a cheap tail
# check so the hot path doesn't eat a multi-second re-parse + RAM spike.
# Kept at 8 MB (was 32 MB): the real `collections.json` sat at ~27 MB — just
# UNDER the old cutoff — so it ate a full ~55 ms `json.loads` on EVERY save,
# while a larger file got the cheap path. The tail check already catches the
# dominant failure mode (truncation: non-empty + valid JSON close) over an
# already-fsynced tempfile, so structural mid-file corruption — implausible
# after fsync — is the only thing the full reparse adds. 8 MB keeps the full
# parse for the small files that are 99% of saves and skips it for the few big
# ones where the cost actually bites.
_SAVE_READBACK_FULL_PARSE_MAX_BYTES: int = 8 * 1024 * 1024   # 8 MB

# Data-dir JSON load cap (the user's OWN library/collections, distinct from the
# foreign-file ingest cap). 1 GB so accidental cap-trips are rare; the
# `_safe_save_json` OVERSIZE GUARD handles the remaining edge case so a trip
# can't nuke data.
_SAFE_LOAD_JSON_MAX_BYTES: int = 1024 * 1024 * 1024   # 1 GB

# Every data-file recovery this process performed, appended by
# `_safe_load_json` the moment it restores from a backup: ``[(label, message)]``.
#
# A recovery is reported to the user by the startup check, which calls
# `_safe_load_json` again per file — and by then the file has been rewritten from
# the backup, so the second call sees a VALID file and returns no warning. Any
# load that happened earlier in launch (a panel composing, a cache warm) there-
# fore swallowed the notice entirely, and the user was never told their library
# had been corrupt and restored (audit 2026-09-22). Recording it at the point of
# recovery makes the report independent of call order.
_DATA_RECOVERIES: "list[tuple[str, str]]" = []

# Daily pre-update snapshot subdir (under the data dir). The engine's
# `_safe_load_json` reads this name to skip the snapshots tree when scanning
# for backups; hub snapshot code owns the retention/size tunables.
_SNAPSHOT_DIR_NAME: str = "snapshots"

# Blob-store dehydration hooks (Phase B-main). The persistence engine's single
# write chokepoint (`_safe_save_json`) replaces inline `gb_text` with a
# content-addressed `gb_ref` for the library + collections files. The transform
# lives in the hub-side blob subsystem; the hub registers it here at import
# (`_state._dehydrate_entries_hook = _dehydrate_entries`) so the engine can call
# it WITHOUT importing the hub — keeping the engine sibling's deps to stdlib +
# _state + logger. None only during the import window (no save runs then); a
# registration regression is caught loudly by test_blob_store, not silently.
_dehydrate_entries_hook: "_Callable[[list], list] | None" = None
_dehydrate_collections_hook: "_Callable[[list], list] | None" = None
# Called by `_safe_save_json` with ``(path, entries)`` — the caller's own
# (hydrated) entries — after every save that leaves `path` holding them
# (written, or found already identical on disk). The hub uses it to know what
# the library file holds, so the exit path can tell a library-cache change
# whose disk write never ran (a worker cancelled by the exit) from one that
# landed. Must not raise; None during the import window.
_json_saved_hook: "_Callable[[_Any, list], None] | None" = None
# Data files that EXIST but could not be read when loaded this session
# (`_safe_load_json` refused them without touching disk). `_safe_save_json`
# refuses to overwrite them until a later load reads them: the in-memory
# state is empty for that file, and saving it would replace the user's data
# the moment the file became readable again.
_UNREADABLE_AT_LOAD: "set[str]" = set()
# The library entries last read from or written to `plasmid_library.json`
# (hub bookkeeping for the exit flush above). None until the first load.
_library_disk_snapshot: "list | None" = None


# ── The data-layer save lock (Phase D) ─────────────────────────────────────
# Every `_save_*` JSON helper grabs this around its disk-write + cache-
# reassignment pair. The disk write alone is atomic (POSIX rename) and the
# Python assignment alone is atomic (GIL), but the PAIR is not — without the
# lock two concurrent saves could land their `os.replace`s in order A→B while
# their cache reassignments land B→A, leaving a `_*_cache` pointing at older
# state than disk. RLock (not Lock) because save chains nest re-entrantly
# (`_save_library` → `_sync_active_collection_plasmids` → `_save_collections`).
# Lives here (the canonical home) so the dataaccess sibling's accessors reach it
# as `_state._cache_lock`; the hub keeps a same-object alias `_cache_lock` so its
# 129 `with _cache_lock:` sites + the inspect.getsource assertions stay valid.
_cache_lock = threading.RLock()

# Serialises the process-global `socket.setdefaulttimeout` window used by the
# NCBI Entrez fetchers (`fetch_genbank` / `fetch_protein` in splicecraft_fileio).
# `setdefaulttimeout` is process-wide, so two concurrent fetches on the threaded
# agent server could interleave the set/restore and leave one socket created
# with NO timeout → a pinned worker thread. NCBI fetches are slow + rate-limited,
# so serialising them costs nothing real.
_NCBI_FETCH_LOCK = threading.Lock()


# ── Post-save side-effect hooks (Phase D) ──────────────────────────────────
# Some `_save_X` accessors trigger DOMAIN side-effects beyond the disk write +
# cache reseat — e.g. saving custom enzymes rebuilds the restriction
# `_SCAN_CATALOG` + busts the enzyme caches so the new enzyme shows up in
# scans. Those effects stay hub-side (they reach the scanner + hub caches); the
# hub registers them here at import, and the now-in-sibling accessor fires the
# hook after its write. None until registered; an accessor that finds None (the
# import window) just skips the side-effect — no save runs before registration,
# and test_enzyme_collections guards the registration so a regression is loud.
_after_custom_enzyme_save_hook: "_Callable[[], None] | None" = None
# Hub `_h_set_active_collection` (the one guarded collection switch), reached
# by agent `set-setting active_collection` so that key can't move the pointer
# without the live library (audit 2026-09-22).
_set_active_collection_endpoint_hook: "_Any" = None
# Saving entry vectors busts the EV digest + acceptor-TU caches (a reconfigured
# vector set changes which overhangs/stuffers match) — hub-side, via this hook.
_after_entry_vectors_save_hook: "_Callable[[], None] | None" = None
# Saving cloning grammars busts the assembly-fragment + EV-role-detect caches (a
# grammar enzyme change shifts fragment overhangs / role detection) — hub-side.
_after_custom_grammars_save_hook: "_Callable[[], None] | None" = None
# Restore-from-backup of a MIRROR file (plasmid_library/primers/parts_bin) must
# be written THROUGH into the owning active collection or it silently reverts on
# the next launch. The hub registers the reconcile here; agents reach it via this
# hook (guarded getattr, so the import window is a safe no-op).
_reconcile_mirror_after_restore_hook: "_Callable[[object], None] | None" = None
# ...and BEFORE a restore of settings.json (which moves every mirror's active
# pointer at once), the live files are pushed into their current containers.
# Raises RuntimeError when that fails; the caller refuses the restore.
_prepare_mirrors_for_restore_hook: "_Callable[[object], None] | None" = None
# Keep primers.json entries that no primer collection holds (in "Recovered
# primers") before something rewrites primers.json. Hub-registered.
_rescue_orphan_primers_hook: "_Callable[[str], int] | None" = None
# The ONE step every primer-collection switch runs first (hub
# `_prepare_primer_switch`): push a failed mirror's work into the outgoing
# collection and keep primers no collection holds. Hub-registered.
_prepare_primer_switch_hook: "_Callable[..., None] | None" = None
# The OT-2 address the USER saved in AUTOLAB (the `ot2_host` setting, which no
# agent endpoint can write). The OT-2 client accepts that one address even when
# it is public — a lab LAN can hand out public addresses — while an address an
# agent supplies must be on this machine's own network. Hub-registered.
_ot2_trusted_host_hook: "_Callable[[], str] | None" = None

# ── Restriction-scanner runtime state (Phase D — the scanner + digest engine
# move to splicecraft_biology; their caches + catalog access live here so the L0
# sibling reaches them without an upward import to the hub). The two LRU caches
# are mutated in-place (.get / .move_to_end / .popitem / [k]= / .clear) and NEVER
# reassigned, so the hub keeps live aliases AND the custom-enzyme bust
# (`_resolve_state_or_hub` → `.clear()`) finds them here. `_SCAN_CATALOG` itself
# IS reassigned by the hub's `_rebuild_scan_catalog` (test_sweep25 H4 pins the
# atomic `globals()["_SCAN_CATALOG"]` form), so it stays the hub global and the
# sibling reads it fresh through `_scan_catalog_hook`.
_RESTR_SCAN_CACHE: "_OrderedDict[tuple, list]" = _OrderedDict()
# Bumped 4 → 16. This is the HOTTER of the two caches (it backs the restriction
# overlay, re-consulted on every `r`-toggle / record switch) yet was capped
# SMALLER than `_ENZYME_CUTS_CACHE`. Its key folds in the filter flags
# (unique_only / circular / allowed-set), so ONE record viewed under a couple of
# filter states plus a second open plasmid blew all 4 slots and forced a cold
# O(N·n) rescan on every bounce between them. Each entry is a small list of
# resite/recut dicts (NOT a copy of the sequence — contrast the `_rc` 4-cap,
# where each entry IS a multi-Mb string), so 16 slots cost a few hundred KB even
# for a heavily-cut megabase plasmid.
_RESTR_SCAN_CACHE_MAX: int = 16
_ENZYME_CUTS_CACHE: "_OrderedDict[tuple, list[dict]]" = _OrderedDict()
_ENZYME_CUTS_CACHE_MAX: int = 16
# Part-classification caches for the seq-analysis sibling. Canonical home is
# `_state`; the hub keeps live aliases (`_VECTOR_MATCH_CACHE = _state._VECTOR_MATCH_CACHE`)
# so `_after_entry_vectors_save`'s `globals().get(...).clear()` bust still finds + clears
# the SAME dict the sibling reads. Mutated in place only (never reassigned), so the alias
# never desyncs. (FIFO-bounded by the sibling's `_*_CACHE_MAX`.)
_VECTOR_MATCH_CACHE: "dict[tuple, str | None]" = {}
_ACCEPTOR_TU_PAIRS_CACHE: "dict[tuple[str, str], list[tuple[str, str, str, str]]]" = {}
# A single dedicated RLock guarding the mutate-in-place RMW on the four ephemeral
# compute caches above (+ biology's module-local `_PATTERN_CACHE`). Distinct from
# `_cache_lock` (which serialises the PERSISTENT JSON caches vs. disk): these are
# pure in-process memoisation, but the agent server (`ThreadingMixIn`) now calls
# the biology/seqanalysis scanners directly on its request threads — concurrent
# with the UI scan worker — so the lock-free `.get` / `.move_to_end` / `.popitem`
# / `[k]=` sequence could raise `KeyError` when one thread evicts a key another is
# mid-touch on. Held ONLY around the dict ops, never across the compute (the
# classifier compute re-enters the enzyme scanners), so there is no
# lock-across-call deadlock. RLock to match `_cache_lock` / `_GB_PARSE_CACHE_LOCK`.
_COMPUTE_CACHE_LOCK = threading.RLock()
# Getters the hub registers at import so the sibling scanner reaches hub-side
# data: the fresh `_SCAN_CATALOG`, and the combined `_all_enzymes()` view
# (built-in + custom — reads dataaccess, so the function itself stays hub-side).
# Typed non-optional (the scanner calls them on every scan, unguarded) with a
# fail-loud default rather than None: registration happens during hub import,
# before any scan/digest runs, so this default is never hit at runtime — but if
# it ever were, raising beats silently scanning an empty catalog (silent-biology
# hazard).
def _scanner_hook_unregistered():
    raise RuntimeError(
        "restriction-scanner _state hook called before the hub registered it")


_scan_catalog_hook: "_Callable[[], list]" = _scanner_hook_unregistered
_all_enzymes_hook: "_Callable[[], dict]" = _scanner_hook_unregistered
# Commercial-synonym table (`_ENZYME_ALIASES`, dataaccess L1) — alias name →
# the catalog name that IS that enzyme. Read by the L0 name resolver so
# "Eco31I" finds BsaI's sites instead of answering `count: 0` ([INV-187]).
_enzyme_aliases_hook: "_Callable[[], dict]" = _scanner_hook_unregistered
# Resolver returning a CDS translation (single-letter AA string). The hub-side
# `_translate_cds` selects its genetic-code table via `_codon_table_for` (in
# splicecraft_codon, L2) AND has callers spread across the hub (ORF finder, CDS
# display), so it stays hub-side; the QuikChange-scrub engine in splicecraft_primer
# reaches it here. FAILS LOUD if unregistered — a silently-empty translation would
# let a NON-synonymous "cure" slip past the scrub's protein-preservation guard
# (silent-biology hazard). Registered during hub import, before any scrub runs.
def _translate_cds_unregistered(*args, **kwargs) -> str:
    raise RuntimeError(
        "translate-CDS _state hook called before the hub registered it")


_translate_cds_hook: "_Callable[..., str]" = _translate_cds_unregistered
# Resolver returning the active primer-collection NAME (stored in settings, read
# hub-side via `_get_setting`). The sibling's `_sync_active_primer_collection_primers`
# mirror needs it but must not pull the settings layer in, so the hub registers
# its `_get_active_primer_collection_name` here. None → mirror is a no-op.
_active_primer_collection_name_hook: "_Callable[[], object] | None" = None

# ── Library + collections hooks (Phase D — the 160 MB collections.json path) ──
# The thin `_load_library`/`_save_library`/`_load_collections`/`_save_collections`
# accessors move to splicecraft_dataaccess, but the DANGEROUS logic stays
# hub-side and is reached through these hooks: the `_ensure_*` migration (its
# backfills pull GenBank parse/serialise — not movable), the async active-
# collection mirror (`_sync_active_collection_plasmids` + its `_collection_sync_*`
# worker subsystem), and the post-save cache-busts (primer-usage / k-mer). The
# hub registers each at import. The sibling `_load_*` fire the ensure hook then
# return `_typed_clone(_state._X_cache)`; the sibling `_save_*` write + reseat +
# fire the mirror (in-lock) + after-save (post-lock) hooks.
_ensure_library_hook: "_Callable[[], None] | None" = None
_ensure_collections_hook: "_Callable[[], None] | None" = None
_sync_active_collection_plasmids_hook: "_Callable[..., None] | None" = None
_after_library_save_hook: "_Callable[[], None] | None" = None
_after_collections_save_hook: "_Callable[[], None] | None" = None
# parts_bin / parts_bin_collections — identical shape to library/collections
# (`_ensure_*` migration + sequence backfill, the active-parts-bin mirror
# `_sync_active_parts_bin_parts` (synchronous — bins are small), and the
# assembly-fragment-cache bust) all STAY hub-side; reached via these hooks.
_ensure_parts_bin_hook: "_Callable[[], None] | None" = None
_ensure_parts_bin_collections_hook: "_Callable[[], None] | None" = None
_sync_active_parts_bin_parts_hook: "_Callable[..., None] | None" = None
_after_parts_bin_save_hook: "_Callable[[], None] | None" = None
_after_parts_bin_collections_save_hook: "_Callable[[], None] | None" = None
# experiments — `_load_experiments` applies the legacy tag-format migration per
# body via this hook (the migrator stays hub-side; it's shared with the editor
# body-readers). `_save_experiments` mirrors into the active experiment project
# via the synchronous `_sync_active_project_experiments` (hub-side, inside the
# lock — sweep #9: RLock re-entry, no experiments.json/projects.json drift).
_migrate_experiment_body_hook: "_Callable[[str], str] | None" = None
_sync_active_project_experiments_hook: "_Callable[..., None] | None" = None
# settings — `_load_settings` type-validates via `_validate_settings` (+ its
# schema / safe-identifier web) and `_set_setting` schedules the coalesced
# background disk flush (`_settings_flush_worker` daemon thread). Both stay
# hub-side (hot path + a write subsystem + UI-failure notify), reached via these.
_validate_settings_hook: "_Callable[[dict], tuple[dict, list[str]]] | None" = None
_settings_schedule_flush_hook: "_Callable[[dict], None] | None" = None
# loader — the fileio `.dna` loader stamps the source file's date onto a dateless
# construction-history root via `_stamp_history_root_date` (hub-side: it serialises
# through `_serialize_commercialsaas_history`, which lives in cloning L3 — above
# fileio L2, so it can't move down). Best-effort + cosmetic: the safe default just
# returns the history XML unchanged, so an unregistered hook degrades gracefully
# (no crash, no data loss) rather than failing loud. The hub registers the real fn
# at import, before any load.
def _stamp_history_root_date_passthrough(hist_xml, date_str):
    return hist_xml
_stamp_history_root_date_hook: "_Callable[..., object]" = _stamp_history_root_date_passthrough
# network egress guard — the fileio NCBI fetchers (fetch_genbank/fetch_protein) call
# the hub-side `_demo_block_network` SSRF/egress gate (it reads `_DEMO_MODE` + has 5
# other hub callers, so it STAYS hub-side) through this hook. SECURITY: the default
# FAILS CLOSED — if somehow unregistered it raises, so no outbound fetch can run
# unguarded. The hub registers the real guard at import, before any fetch.
def _demo_block_network_unregistered(label: str = "Network access") -> None:
    raise RuntimeError(
        "demo-mode network guard hook is not registered — refusing network "
        "egress (fail-closed). The hub registers _demo_block_network at import."
    )
_demo_block_network_hook: "_Callable[..., None]" = _demo_block_network_unregistered
# user-data backup/restore engine (splicecraft_backup, L1) — the snapshot /
# pre-update / migrate-archive / master-delete-enumeration cluster moves to the
# sibling but reaches two hub-pinned bits through these hooks:
#  * `_resolve_data_attr_hook` = the hub's `_resolve_state_or_hub`. Resolves a
#    user-data path/dir/cache BY NAME (the `_USER_DATA_*_ATTRS` registries are
#    lists of names). It must run in the HUB namespace for its `globals().get`
#    fallback to cover any name not yet migrated to _state; a sibling copy would
#    resolve against the sibling's globals and silently miss such a name. FAILS
#    LOUD if unregistered — a None during Master Delete / snapshot enumeration
#    would silently drop a dir from the wipe/backup set (data-loss class).
#  * `_gc_orphan_blobs_hook` = the hub's `_gc_orphan_blobs`. Data-dir
#    housekeeping reclaims disk from superseded plasmid-sequence blobs, but the
#    blob store stays hub-side, so housekeeping fires GC here. Best-effort
#    (housekeeping swallows errors); None just skips GC (disk not reclaimed,
#    never data loss).
def _resolve_data_attr_unregistered(name: str):
    raise RuntimeError(
        "user-data attr resolver hook called before the hub registered it")
_resolve_data_attr_hook: "_Callable[[str], object]" = _resolve_data_attr_unregistered
_gc_orphan_blobs_hook: "_Callable[[], int] | None" = None
# Deferred-agent-handler hooks (Phase D) — the data-only agent handlers in
# splicecraft_agent reach these deep-coupled hub-side fns (in-process BLAST/HMM
# (pyhmmer), the alignment engine, PCR sim, the settings-flush + master-delete +
# assembly-fragment caches, the experiment blob dir, the entry-vector binder)
# through these hooks instead of importing the hub. The fns STAY hub-side (their
# own deep deps + hub callers); the hub registers each at import. Typed
# NON-optional with a fail-loud default (the hooks are always live before any
# endpoint runs) so pyright sees them as callable rather than `... | None`.
def _deferred_agent_hook_unregistered(*args, **kwargs):
    raise RuntimeError(
        "a deferred-agent-handler hook was called before the hub registered it")
_settings_flush_sync_hook: "_Callable[..., _Any]" = _deferred_agent_hook_unregistered
_pick_best_rotation_hook: "_Callable[..., _Any]" = _deferred_agent_hook_unregistered
_multi_read_summary_hook: "_Callable[..., _Any]" = _deferred_agent_hook_unregistered
_trace_verification_summary_hook: "_Callable[..., _Any]" = _deferred_agent_hook_unregistered
# `analyse-read-heterogeneity` needs the per-variant walk and the per-variant
# Phred lookup that `_multi_read_summary` uses internally, because it reports
# an ALLELE FRACTION per position and a fraction is only meaningful next to the
# basecall quality backing it. Both stay hub-side beside
# `_extract_variants_from_alignment` (their other callers are hub-side) and
# travel to the agent sibling through hooks, like the rest of the read engine.
_alignment_variants_in_axis_hook: "_Callable[..., _Any]" = _deferred_agent_hook_unregistered
_variant_phred_hook: "_Callable[..., _Any]" = _deferred_agent_hook_unregistered
# `verify-against-reads` needs the inverted spans in target coordinates to ask
# "is anything wrong BESIDES the orientation" — the question the `inverted`
# verdict rests on. Reached through a hook rather than re-parsed, because two
# readings of `inverted_segments` are two readings that can disagree.
_inverted_spans_hook: "_Callable[..., _Any]" = _deferred_agent_hook_unregistered
_reset_master_delete_cache_hook: "_Callable[..., _Any]" = _deferred_agent_hook_unregistered
_bulk_export_collection_hook: "_Callable[..., _Any]" = _deferred_agent_hook_unregistered
_blast_search_hook: "_Callable[..., _Any]" = _deferred_agent_hook_unregistered
_blast_get_db_hook: "_Callable[..., _Any]" = _deferred_agent_hook_unregistered
_detect_query_program_hook: "_Callable[..., _Any]" = _deferred_agent_hook_unregistered
_hmmscan_run_hook: "_Callable[..., _Any]" = _deferred_agent_hook_unregistered
_clear_assembly_fragment_cache_hook: "_Callable[..., _Any]" = _deferred_agent_hook_unregistered
_simulate_pcr_hook: "_Callable[..., _Any]" = _deferred_agent_hook_unregistered
_delete_experiment_attach_dir_hook: "_Callable[..., _Any]" = _deferred_agent_hook_unregistered
_auto_bind_entry_vectors_from_entries_hook: "_Callable[..., _Any]" = _deferred_agent_hook_unregistered
