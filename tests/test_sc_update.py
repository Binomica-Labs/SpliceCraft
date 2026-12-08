"""scripts/sc-update is the web-demo staleguard, deployed to the droplet as
/usr/local/bin/sc-update and run as ROOT (root's cron, plus
`ssh root@<droplet> sc-update` from `release.py::_refresh_web_demo`). Every
redirection in it is therefore a root write.

Two were unsafe ([INV-237]):

  * the upgrade log was redirected OUT HERE, as root, into another account's
    home — so `~demo/upgrade.log` being a symlink made root append wherever
    it pointed. The redirect now happens inside the `su` shell, as `demo`.
  * version.txt was truncated in place with `>`, which both followed a
    symlink and let a reader catch the file empty (the landing-page chip
    would then claim the demo is running nothing). It is now written to a
    sibling and renamed, and a symlinked target is refused.

These tests RUN the script rather than grepping it: the logic is the real
file, with only its two absolute paths redirected into a tmpdir and the two
privileged commands (`su`, `systemctl`) stubbed. The remaining half of the
fix is a DROPLET REDEPLOY — this repo holds the canonical copy, so a green
test here does not mean the live droplet has it.
"""
from __future__ import annotations

import os
import subprocess
from pathlib import Path

_ROOT = Path(__file__).resolve().parent.parent
_SCRIPT = _ROOT / "scripts" / "sc-update"
_VERSION = "9.9.9"


def _harness(tmp_path):
    www = tmp_path / "www"
    home = tmp_path / "home-demo"
    bin_dir = tmp_path / "bin"
    for d in (www, home, bin_dir):
        d.mkdir()

    src = _SCRIPT.read_text()
    assert "/var/www/splicecraft" in src, "the www path moved; update this test"
    script = tmp_path / "sc-update"
    script.write_text(src.replace("/var/www/splicecraft", str(www)))
    script.chmod(0o755)

    # `su - demo -c '<cmd>'` → record <cmd>, then run it as US with HOME
    # pointed at the fake demo home, so a redirect inside <cmd> is really
    # exercised. `pipx list` is answered directly.
    (bin_dir / "su").write_text(
        "#!/bin/bash\n"
        'cmd="${@: -1}"\n'
        # One log line per call: the real payload spans two source lines.
        'printf "%s\\n" "${cmd//$\'\\n\'/ }" >> '
        f'"{tmp_path}/su-calls.log"\n'
        'case "$cmd" in\n'
        f'  *"pipx list"*) printf "splicecraft {_VERSION}\\n" ;;\n'
        f'  *) HOME="{home}" bash -c "$cmd" ;;\n'
        "esac\n")
    (bin_dir / "systemctl").write_text(
        f'#!/bin/bash\nprintf "%s\\n" "$*" >> "{tmp_path}/systemctl.log"\n')
    # Records its own invocation, so a test can tell "pipx ran" from "the
    # script merely built a command line containing the word pipx".
    (bin_dir / "pipx").write_text(
        "#!/bin/bash\n"
        f'printf "%s\\n" "$*" >> "{tmp_path}/pipx-calls.log"\n'
        "echo upgraded\n")
    for name in ("su", "systemctl", "pipx"):
        (bin_dir / name).chmod(0o755)
    return script, www, home, bin_dir


def _run(script, bin_dir):
    env = dict(os.environ, PATH=f"{bin_dir}:{os.environ['PATH']}")
    return subprocess.run([str(script)], env=env, capture_output=True,
                          text=True, timeout=60)


class TestVersionPublishing:

    def test_it_publishes_the_version_and_leaves_no_temp_file(self, tmp_path):
        script, www, _home, bin_dir = _harness(tmp_path)
        res = _run(script, bin_dir)
        assert res.returncode == 0, res.stderr
        assert (www / "version.txt").read_text() == f"{_VERSION}\n"
        assert (www / "version.txt").stat().st_mode & 0o044, "not world-readable"
        leftovers = [p.name for p in www.iterdir() if p.name != "version.txt"]
        assert leftovers == [], f"temp file left behind: {leftovers}"

    def test_it_replaces_rather_than_truncates(self, tmp_path):
        """The new value must arrive by rename, so a concurrent reader never
        sees an empty chip. Checked by inode: a truncate-in-place keeps it."""
        script, www, _home, bin_dir = _harness(tmp_path)
        dst = www / "version.txt"
        dst.write_text("0.0.1\n")
        before = dst.stat().st_ino
        assert _run(script, bin_dir).returncode == 0
        assert dst.read_text() == f"{_VERSION}\n"
        assert dst.stat().st_ino != before, "written in place, not renamed"

    def test_it_refuses_to_write_through_a_symlink(self, tmp_path):
        script, www, _home, bin_dir = _harness(tmp_path)
        sentinel = tmp_path / "elsewhere.conf"
        sentinel.write_text("do not touch\n")
        (www / "version.txt").symlink_to(sentinel)

        res = _run(script, bin_dir)

        assert res.returncode != 0
        assert "symlink" in res.stderr.lower(), res.stderr
        assert sentinel.read_text() == "do not touch\n", "root wrote through it"

    def test_an_unreadable_version_leaves_the_file_alone(self, tmp_path):
        """Pre-existing contract: a blank version.txt would make the chip
        claim the demo is running nothing."""
        script, www, _home, bin_dir = _harness(tmp_path)
        (bin_dir / "su").write_text(
            "#!/bin/bash\n"
            'cmd="${@: -1}"\n'
            'case "$cmd" in *"pipx list"*) exit 1 ;; *) exit 0 ;; esac\n')
        (bin_dir / "su").chmod(0o755)
        (www / "version.txt").write_text("1.2.3\n")
        assert _run(script, bin_dir).returncode == 0
        assert (www / "version.txt").read_text() == "1.2.3\n"


class TestTheLogIsWrittenByTheAccountThatOwnsIt:

    def test_the_redirect_happens_inside_the_su_shell(self, tmp_path):
        script, _www, home, bin_dir = _harness(tmp_path)
        assert _run(script, bin_dir).returncode == 0
        upgrade = next(
            line for line in
            (tmp_path / "su-calls.log").read_text().splitlines()
            if "pipx upgrade" in line)
        assert "upgrade.log" in upgrade, (
            "the log redirect is not inside the su payload, so root is doing "
            "the write")
        assert (home / "upgrade.log").exists()

    def test_an_unwritable_log_does_not_skip_the_upgrade(self, tmp_path):
        """The log is a convenience; the upgrade is the job.

        Moving the write inside the `su` also subjected it to demo's
        permissions, and bash does not run a command whose redirection
        fails. A droplet carried over from the old script has a ROOT-owned
        upgrade.log in demo's home, so `>>` skipped pipx on every run and
        still exited 0 — seen live on the droplet 2026-12-07, one minute
        after the hardened script was first deployed.
        """
        script, _www, home, bin_dir = _harness(tmp_path)
        log = home / "upgrade.log"
        log.write_text("left behind by the old root-side redirect\n")
        log.chmod(0o444)          # as demo sees a root-owned 0644 log
        try:
            res = _run(script, bin_dir)
        finally:
            log.chmod(0o644)      # so tmp_path cleanup can unlink it

        ran = tmp_path / "pipx-calls.log"
        assert ran.exists() and "upgrade" in ran.read_text(), (
            "the unwritable log stopped the upgrade from running at all; "
            f"stderr was: {res.stderr}")
        # It must SAY so rather than failing silently — that is the whole
        # difference between this and the bug.
        assert "upgrade.log" in res.stderr, res.stderr

    def test_root_never_redirects_into_a_home_directory(self):
        """Structural half: whatever the stubs do, the real file must not
        contain a root-side redirect into someone's home."""
        for line in _SCRIPT.read_text().splitlines():
            bare = line.split("#", 1)[0]
            if ">>" in bare or (">" in bare and "2>&1" not in bare):
                assert "/home/" not in bare, f"root-side write to a home: {line}"
