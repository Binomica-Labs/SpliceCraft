"""release.py's confidential-name gate must read every file the release ships.

The release commit is a `git add -A`, so a brand-new, untracked file ships
with it. The curated `.private-names` gate listed files with a bare
`git ls-files` — tracked files only — so it never read a new one: a release
adding six new modules and test files scanned none of them (2026-10-13). And
`.split()` on that listing broke a file name with a space in it into pieces
that were then skipped as "not a file".
"""
from __future__ import annotations

import importlib.util
import subprocess
from pathlib import Path

import pytest

_ROOT = Path(__file__).resolve().parent.parent


@pytest.fixture
def release_mod():
    spec = importlib.util.spec_from_file_location(
        "release_under_test", _ROOT / "release.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _git(cwd: Path, *args: str) -> None:
    subprocess.run(["git", "-c", "user.email=t@example.invalid",
                    "-c", "user.name=t", *args],
                   cwd=cwd, check=True, capture_output=True)


@pytest.fixture
def repo(tmp_path, monkeypatch, release_mod) -> Path:
    root = tmp_path / "repo"
    root.mkdir()
    _git(root, "init", "-q")
    (root / ".gitignore").write_text(".private-names\nscratch/\n")
    (root / ".private-names").write_text("# comment lines are skipped\n"
                                         "democlientname\n")
    (root / "tracked.py").write_text("x = 1\n")
    _git(root, "add", ".gitignore", "tracked.py")
    _git(root, "commit", "-q", "-m", "init")
    monkeypatch.setattr(release_mod, "REPO_ROOT", root)
    monkeypatch.setattr(release_mod, "_PRIVATE_NAMES_FILE",
                        root / ".private-names")
    monkeypatch.delenv("SPLICECRAFT_SKIP_PRIVATE_CHECK", raising=False)
    return root


def test_a_new_untracked_file_is_read(release_mod, repo, capsys):
    (repo / "new_module.py").write_text("NAME = 'DemoClientName'\n")
    with pytest.raises(SystemExit):
        release_mod._check_private_tokens()
    assert "new_module.py:1" in capsys.readouterr().err


def test_a_file_name_with_a_space_is_read(release_mod, repo, capsys):
    (repo / "a note.md").write_text("about democlientname\n")
    with pytest.raises(SystemExit):
        release_mod._check_private_tokens()
    assert "a note.md:1" in capsys.readouterr().err


def test_ignored_files_are_not_read(release_mod, repo, capsys):
    (repo / "scratch").mkdir()
    (repo / "scratch" / "notes.txt").write_text("democlientname\n")
    release_mod._check_private_tokens()                 # no SystemExit
    assert "Clean" in capsys.readouterr().out


# ══════════════════════════════════════════════════════════════════════════
# The tool preflight must run BEFORE the version bump
# ══════════════════════════════════════════════════════════════════════════

class TestRequiredToolPreflight:
    """`release.py` invokes `ruff` / `pyright` / `git` / `gh` by BARE NAME
    and runs pytest/build/twine as `sys.executable -m <mod>`. Before
    2026-11-27 the first of those was reached only AFTER
    `_bump_version_in_file` had rewritten the version in five tracked
    files, so running `./release.py` outside an activated venv died with
    a bare `FileNotFoundError: 'ruff'` and left the tree stamped for a
    version that never shipped.

    A missing tool is an ENVIRONMENT problem and is now detected up
    front. A ruff/pyright/pytest *finding* is a real problem and still
    stops the release after the bump — that ordering is deliberate and
    these tests don't touch it.
    """

    def test_missing_executable_aborts(self, release_mod, monkeypatch,
                                        capsys):
        monkeypatch.setattr(release_mod.shutil, "which",
                            lambda exe: None if exe == "ruff" else "/usr/bin/" + exe)
        with pytest.raises(SystemExit):
            release_mod._check_required_tools()
        err = capsys.readouterr().err
        assert "`ruff` is not on PATH" in err
        # The message has to point at the actual cause, or the next person
        # re-derives it from a traceback.
        assert "venv" in err
        assert "Nothing has been changed yet" in err

    def test_missing_module_aborts(self, release_mod, monkeypatch, capsys):
        monkeypatch.setattr(release_mod.shutil, "which",
                            lambda exe: "/usr/bin/" + exe)
        import importlib.util as ilu
        real = ilu.find_spec

        def fake(name, *a, **k):
            if name == "twine":
                return None
            return real(name, *a, **k)
        monkeypatch.setattr(ilu, "find_spec", fake)
        with pytest.raises(SystemExit):
            release_mod._check_required_tools()
        assert "`twine` is not importable" in capsys.readouterr().err

    def test_all_present_passes(self, release_mod, monkeypatch, capsys):
        monkeypatch.setattr(release_mod.shutil, "which",
                            lambda exe: "/usr/bin/" + exe)
        release_mod._check_required_tools()             # no SystemExit
        assert "required tool(s) present" in capsys.readouterr().out

    def test_skip_pyright_does_not_require_pyright(self, release_mod,
                                                    monkeypatch, capsys):
        """A deliberate `SPLICECRAFT_SKIP_PYRIGHT=1` release must not be
        blocked on the one tool it has been told not to run."""
        monkeypatch.setenv("SPLICECRAFT_SKIP_PYRIGHT", "1")
        monkeypatch.setattr(
            release_mod.shutil, "which",
            lambda exe: None if exe == "pyright" else "/usr/bin/" + exe)
        release_mod._check_required_tools()             # no SystemExit
        assert "required tool(s) present" in capsys.readouterr().out

    def test_preflight_runs_before_the_bump_in_main(self):
        """Source-order guard: the whole point is the ordering, and a
        future edit could reintroduce the bug by moving the call."""
        src = (_ROOT / "release.py").read_text(encoding="utf-8")
        body = src[src.index("def main("):]
        preflight = body.index("_check_required_tools()")
        bump = body.index("_bump_version_in_file(")
        assert preflight < bump, (
            "_check_required_tools() must be called before the first "
            "_bump_version_in_file() in main() — otherwise a missing tool "
            "again leaves the tree stamped for an unreleased version."
        )
