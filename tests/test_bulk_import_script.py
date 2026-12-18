"""`scripts/bulk_import.py` is a SANCTIONED WRITER (2026-12-17, the user's
decision; CLAUDE.md "data-dir safety", `[INV-243]`).

Until then it could not save at all: it never authorised writes, so the L2
chokepoint refused its `_save_collections` (every run ended in a
RuntimeError and created nothing) and refused each `.dna` sidecar on the way,
which printed the same file as both `ok` and `FAIL`. Its last line also read
`sc._COLLECTIONS_FILE`, a name that moved to `_state`, so a run that DID save
would have crashed after saving.

It now earns the authorisation the way `main()` does: it takes the
data-folder lock first (refusing while any SpliceCraft holds it, since two
writers overwrite each other's saves) and authorises only after that, for its
own process.

EVERY run below is a subprocess whose data folder, XDG dir, HOME and log are
all under the test's tmp_path, with inherited `SPLICECRAFT_*` overrides
stripped. The script writes whatever data folder it resolves, so the sandbox
is the safety property of this file; a successful run also checks the target
the script printed.
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

import splicecraft as sc

_REPO = Path(__file__).resolve().parent.parent
_SCRIPT = _REPO / "scripts" / "bulk_import.py"

_MIN_GB = (
    "LOCUS       OK      10 bp ds-DNA  circular SYN 01-JAN-2026\n"
    "FEATURES             Location/Qualifiers\n"
    "ORIGIN\n"
    "        1 acgtacgtac\n"
    "//\n"
)


def _sandbox(tmp_path: Path) -> "tuple[dict, Path]":
    data = tmp_path / "data"
    env = {k: v for k, v in os.environ.items()
           if not k.startswith("SPLICECRAFT_")}
    env.update({
        "SPLICECRAFT_DATA_DIR": str(data),
        "XDG_DATA_HOME": str(tmp_path / "xdg"),
        "HOME": str(tmp_path / "home"),
        "SPLICECRAFT_LOG": str(tmp_path / "splicecraft.log"),
    })
    return env, data


def _run(tmp_path: Path, *args: str) -> "tuple[subprocess.CompletedProcess, Path]":
    env, data = _sandbox(tmp_path)
    proc = subprocess.run(
        [sys.executable, str(_SCRIPT), *args],
        env=env, capture_output=True, text=True, timeout=180,
    )
    if "Target data dir:" in proc.stdout:
        # The safety property: never anything but the sandbox.
        assert f"Target data dir: {data}" in proc.stdout, proc.stdout
    return proc, data


def _collections(data: Path) -> "list[dict]":
    f = data / "collections.json"
    if not f.exists():
        return []
    raw = json.loads(f.read_text())
    return raw["entries"] if isinstance(raw, dict) else raw


def _folder(tmp_path: Path, files: "dict[str, str]") -> Path:
    root = tmp_path / "import"
    for rel, text in files.items():
        f = root / rel
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(text)
    return root


def test_it_imports_into_a_new_collection(tmp_path):
    folder = _folder(tmp_path, {"a.gb": _MIN_GB, "b.gb": _MIN_GB})
    proc, data = _run(tmp_path, "--dir", str(folder), "--collection", "Lab")
    assert proc.returncode == 0, proc.stderr
    (coll,) = [c for c in _collections(data) if c["name"] == "Lab"]
    assert len(coll["plasmids"]) == 2
    assert "Written to collection 'Lab'" in proc.stdout


def test_it_imports_dna_originals_without_counting_them_as_failures(tmp_path):
    """The sidecar write used to be refused mid-import, which printed the
    same `.dna` as both `ok` and `FAIL`."""
    src = sorted(Path(__file__).parent.glob("*.dna"))[0]
    folder = tmp_path / "import"
    folder.mkdir()
    shutil.copy(src, folder / src.name)
    proc, data = _run(tmp_path, "--dir", str(folder), "--collection", "Dna")
    assert proc.returncode == 0, proc.stderr
    assert "FAIL" not in proc.stdout, proc.stdout
    assert any((data / "dna_originals").iterdir())


def test_recursive_is_opt_in(tmp_path):
    folder = _folder(tmp_path, {"sub/a.gb": _MIN_GB,
                                "sub/deeper/b.gb": _MIN_GB})
    proc, data = _run(tmp_path, "--dir", str(folder), "--collection", "Flat")
    assert proc.returncode == 1
    assert "no collection was created" in proc.stderr
    assert "Include subfolders" in proc.stdout       # the notice names it
    assert not [c for c in _collections(data) if c["name"] == "Flat"]
    proc, data = _run(tmp_path, "--dir", str(folder), "--collection", "Deep",
                      "--recursive")
    assert proc.returncode == 0, proc.stderr
    (coll,) = [c for c in _collections(data) if c["name"] == "Deep"]
    assert len(coll["plasmids"]) == 2


def test_some_files_failing_still_saves_the_rest_and_says_so(tmp_path):
    folder = _folder(tmp_path, {"good.gb": _MIN_GB, "bad.gb": "not a record"})
    proc, data = _run(tmp_path, "--dir", str(folder), "--collection", "Mixed")
    assert proc.returncode == 1
    assert "FAIL bad.gb" in proc.stdout
    (coll,) = [c for c in _collections(data) if c["name"] == "Mixed"]
    assert len(coll["plasmids"]) == 1


def test_it_refuses_an_existing_name_and_leaves_it_alone(tmp_path):
    folder = _folder(tmp_path, {"a.gb": _MIN_GB})
    first, data = _run(tmp_path, "--dir", str(folder), "--collection", "Once")
    assert first.returncode == 0, first.stderr
    ids_before = [e["id"] for c in _collections(data) if c["name"] == "Once"
                  for e in c["plasmids"]]
    again, _ = _run(tmp_path, "--dir", str(folder), "--collection", "Once")
    assert again.returncode == 2
    assert "already exists" in again.stderr
    # Still ONE "Once", holding exactly what the first run imported, under
    # the SAME ids: the refused run's load used to re-key `a.gb` from its
    # LOCUS "OK" to "a" ([INV-244]). Not byte-equal on purpose: the first
    # load in a process also runs the additive origin-history backfill,
    # which stamps a history root on an entry that has none.
    onces = [c for c in _collections(data) if c["name"] == "Once"]
    assert len(onces) == 1
    assert [e["id"] for e in onces[0]["plasmids"]] == ids_before == ["a"]


def test_it_refuses_while_splicecraft_holds_the_data_folder(
        tmp_path, monkeypatch):
    """The reason it may write at all: like `main()`, it will not write
    under a running SpliceCraft, whose next save would undo it."""
    _, data = _sandbox(tmp_path)
    monkeypatch.delenv("SPLICECRAFT_SKIP_LOCK", raising=False)
    fd, _ = sc._acquire_data_dir_lock(data_dir=data)
    assert fd is not None
    try:
        folder = _folder(tmp_path, {"a.gb": _MIN_GB})
        proc, _ = _run(tmp_path, "--dir", str(folder), "--collection", "Busy")
        assert proc.returncode == 2, (proc.stdout, proc.stderr)
        assert "Close SpliceCraft" in proc.stderr
        assert "Target data dir" not in proc.stdout     # stopped before work
        assert not [c for c in _collections(data) if c["name"] == "Busy"]
    finally:
        sc._release_data_dir_lock(fd)


def test_a_name_that_is_empty_once_cleaned_is_refused(tmp_path):
    folder = _folder(tmp_path, {"a.gb": _MIN_GB})
    proc, data = _run(tmp_path, "--dir", str(folder), "--collection", "\t \t")
    assert proc.returncode == 2
    assert _collections(data) == []


def test_the_gate_stays_shut_for_every_other_importer(tmp_path):
    """Sanctioning the script authorises ITS process only: importing
    splicecraft and saving, with no authorisation, is still refused."""
    env, data = _sandbox(tmp_path)
    proc = subprocess.run(
        [sys.executable, "-c",
         "import sys; sys.path.insert(0, sys.argv[1]); import splicecraft as sc; "
         "sc._save_collections([{'name': 'X', 'plasmids': []}])",
         str(_REPO)],
        env=env, capture_output=True, text=True, timeout=180,
    )
    assert proc.returncode != 0
    assert "not authorised in this process" in proc.stderr
    assert _collections(data) == []
