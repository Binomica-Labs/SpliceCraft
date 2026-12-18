#!/usr/bin/env python3
"""Bulk-import CommercialSaaS .dna (or GenBank .gb/.gbk) files into a SpliceCraft
collection.

Usage:
    python3 scripts/bulk_import.py --dir /path/to/folder
    python3 scripts/bulk_import.py --dir tests --collection "FFE Trial"
    python3 scripts/bulk_import.py --dir ~/plasmids --recursive
    SPLICECRAFT_DATA_DIR=/tmp/sc-trial python3 scripts/bulk_import.py --dir tests

Each file is imported independently — a single corrupt file doesn't abort the
batch. The new collection is written to collections.json (which auto-backs-up
via _safe_save_json); the active collection and plasmid_library.json are NOT
touched, so a botched import is reversible by deleting the new collection
from the LibraryPanel. Importing a `.dna` file also stores its original bytes
for a lossless `.dna` export, and adds any primers it carries to the primer
library, exactly as the app's own folder import does.

This script is one of SpliceCraft's SANCTIONED WRITERS (CLAUDE.md, "data-dir
safety"): it writes to the same data folder the app uses —
$SPLICECRAFT_DATA_DIR, else $XDG_DATA_HOME/splicecraft, else
~/.local/share/splicecraft — so it does what the app does first. It takes the
data-folder lock, and refuses to run while SpliceCraft (or its agent) is open,
because two writers would each overwrite the other's saves. Only then does it
authorise writes, for this process alone.

By design: refuses to overwrite an existing collection of the same name.
Exit status: 0 all imported · 1 nothing imported, or some files failed
(the rest were imported) · 2 refused (bad folder or name, name taken, or the
data folder is in use).
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

# Make `splicecraft` importable when running from anywhere.
_REPO = Path(__file__).resolve().parent.parent
if str(_REPO) not in sys.path:
    sys.path.insert(0, str(_REPO))

import splicecraft as sc


def main(argv: "list[str] | None" = None) -> int:
    p = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    p.add_argument("--dir", "-d", required=True, type=Path,
                   help="Folder to scan for .dna / .gb / .gbk files")
    p.add_argument("--collection", "-c", default=None,
                   help="Target collection name (default: folder basename)")
    p.add_argument("--recursive", "-r", action="store_true",
                   help="Also import files in subfolders (hidden folders are "
                        "skipped; symlinked folders are never followed)")
    args = p.parse_args(argv)

    folder: Path = args.dir.expanduser().resolve()
    if not folder.is_dir():
        print(f"error: {folder} is not a directory", file=sys.stderr)
        return 2

    # The same normaliser the app and the agent API use (control characters
    # stripped, trimmed, length-capped): a sanctioned writer must write what
    # the app would, and a folder name comes off the filesystem.
    coll_name = sc._normalize_collection_name(args.collection or folder.name)
    if coll_name is None:
        print("error: that collection name is empty once cleaned; pass "
              "--collection NAME", file=sys.stderr)
        return 2

    # Lock FIRST, exactly as `main()` does: while we hold it no other
    # SpliceCraft can start against this data folder, and if one is running
    # we must not write under it.
    try:
        lock_fd, _ = sc._acquire_data_dir_lock()
    except sc.DataDirLockError as exc:
        print(f"error: {exc}", file=sys.stderr)
        print("Close SpliceCraft and run this again, or import from inside "
              "it: Collections → + → pick the folder (tick Include "
              "subfolders for a nested archive).", file=sys.stderr)
        return 2
    except OSError as exc:
        print(f"error: could not take the data-folder lock ({exc}); refusing "
              f"to write without it.", file=sys.stderr)
        return 2
    try:
        # Authorised only now, and only in this process: the L2 chokepoint
        # stays armed for every other importer of splicecraft.
        sc._authorize_writes(reason="scripts/bulk_import.py")
        return _import(folder, coll_name, args.recursive)
    finally:
        sc._release_data_dir_lock(lock_fd)


def _import(folder: Path, coll_name: str, recursive: bool) -> int:
    # Checked under the lock, so nothing can create the name before we save.
    if sc._collection_name_taken(coll_name):
        print(f"error: collection '{coll_name}' already exists. "
              f"Pick a different --collection name or delete the existing one.",
              file=sys.stderr)
        return 2

    print(f"Scanning {folder}")
    print(f"Target data dir: {sc._state._DATA_DIR}")
    print(f"Target collection: '{coll_name}'\n")

    entries, failures = sc._bulk_import_folder(folder, recursive=recursive)

    # Folder-level notices (a skipped subfolder, the entry cap) are not
    # failed files: they must not print as FAIL, inflate the file total,
    # or flip the exit code. See issue #31.
    bad_files, folder_notes = sc._bulk_import_split_failures(folder, failures)

    # Names come off the filesystem, so they are scrubbed before they reach
    # this terminal, the same as the app's toasts and the agent's JSON.
    clean = sc._bulk_import_clean_text
    for entry in entries:
        print(f"  ok   {clean(entry['source'][5:])}  "
              f"({entry['size']:,} bp, {entry['n_feats']} feats)")
    for path, reason in bad_files:
        print(f"  FAIL {clean(sc._bulk_import_rel(path, folder))}: "
              f"{clean(reason)}")
    for _, reason in folder_notes:
        print(f"  NOTE {reason}")

    if not entries:
        print("\nNothing imported, so no collection was created.",
              file=sys.stderr)
        return 1

    colls = sc._load_collections()
    colls.append({
        "name":        coll_name,
        "description": (f"Bulk imported from {folder}"
                        + (" and its subfolders" if recursive else "")),
        "plasmids":    entries,
        "saved":       sc._date.today().isoformat(),
    })
    sc._save_collections(colls)

    total = len(entries) + len(bad_files)
    print(f"\n{'='*60}")
    print(f"Imported  {len(entries)} / {total} file(s)")
    if bad_files:
        print(f"Failed    {len(bad_files)} (see log for tracebacks)")
    for _, reason in folder_notes:
        print(f"Note      {reason}")
    print(f"Written to collection '{coll_name}' in "
          f"{sc._state._COLLECTIONS_FILE}")
    return 0 if not bad_files else 1


if __name__ == "__main__":
    sys.exit(main())
