"""
test_babs_engine — the Babs ENGINE checkout: its environment, its vintage, its pulse.

The BABS tab shells a SEPARATE repo (``~/babs``). A 2026-12-20 field report found
three ways the two had drifted apart, and each is a section here:

1. **Environment.** babs keeps a machine's model choice in ``babs.local.env``,
   which ``venv/bin/activate`` sources and the nightly systemd unit loads.
   SpliceCraft ran ``venv/bin/python`` directly with a bare ``os.environ``, so
   every job it launched ran on bb_config's built-in defaults instead: a 404 on
   a box whose chosen chat model is not the default, a silently different model
   and Ollama host on one where the default happens to be installed.
2. **Vintage.** A checkout that predates what this SpliceCraft shells read as
   "Babs corpus tools not found. Clone ..." in one tab and "ready" in the other,
   and ``splicecraft babs-setup`` declared it ready.
3. **Pulse.** The nightly corpus update could be switched off for two months
   with nothing in SpliceCraft saying so.

The env file is PARSED, never sourced, so the parser is checked against the one
authority on what a sourced file means: a real ``bash``, on seeded random input.
"""
from __future__ import annotations

import ast
import json
import os
import pathlib
import random
import re
import shutil
import signal
import subprocess
import sys
from datetime import datetime, timedelta, timezone

import pytest

import splicecraft as sc
import splicecraft_babs as B

_TERM = (170, 50)
# The real Ollama pre-flight, kept before any fixture stands in for it (None on the
# code as it was before the pre-flight existed).
_REAL_PREFLIGHT = getattr(sc, "_babs_setup_ollama_listening", None)
# Spelled out here rather than read from the module under test, so the regression
# tests below can be run against the code as it was BEFORE the fix and fail there
# for the reason they exist (see `test_the_names_this_file_spells_out`).
_ENV_FILE = "babs.local.env"
_TIMER = "babs-update.timer"
_BASH = shutil.which("bash")
_GIT = shutil.which("git")
needs_bash = pytest.mark.skipif(_BASH is None, reason="no bash on this system")
needs_git = pytest.mark.skipif(_GIT is None or _BASH is None, reason="needs git + bash")


# ── fake checkouts ─────────────────────────────────────────────────────────────
# A script is "capable" when its argparse declares the flag SpliceCraft passes it.
_FULL = {
    "bb_config.py": "CHAT_MODEL = 'x'\n",
    "bb_snowball.py": 'ap.add_argument("--search", nargs="+", metavar="QUERY")\n',
    "bb_ingest.py": 'ap.add_argument("--search", metavar="TOPIC", default=None)\n',
    "bb_index.py": "",
    "bb_learn.py": "",
    "rag_bot.py": 'ap.add_argument("--retrieve", type=str, default=None)\n',
    "bb_memory.py": "",
    "bb_websearch.py": "ap.add_argument('--ingest-url', type=str)\n",
}
# The checkout from the field report: old enough to have the Paper scraper's
# marker and nothing the Learn tab, recall or memory need.
_STALE = {
    "bb_config.py": "",
    "bb_snowball.py": 'ap.add_argument("--search", nargs="+")\n',
    "bb_ingest.py": 'ap.add_argument("--once", action="store_true")\n',
    "bb_index.py": "",
    "rag_bot.py": 'ap.add_argument("--ask", type=str)\n',
}
_STALE_LACKS = ["bb_ingest.py --search", "bb_learn.py", "rag_bot.py --retrieve",
                "bb_memory.py", "bb_websearch.py"]

_BRIDGE_ENV = (
    "# Babs per-machine model config. Gitignored. Safe to edit.\n"
    'OLLAMA_HOST="http://127.0.0.1:11435"\n'
    'BABS_CHAT_MODEL="hf.co/example/Big-Model-GGUF:Q4_K_M"\n'
    'BABS_EMBED_MODEL="mxbai-embed-large"\n'
    "export OLLAMA_HOST BABS_CHAT_MODEL BABS_EMBED_MODEL\n")


def _checkout(root: pathlib.Path, files=None, *, branch="main", env=None) -> pathlib.Path:
    root.mkdir(parents=True, exist_ok=True)
    for name, body in (_FULL if files is None else files).items():
        (root / name).write_text(body, encoding="utf-8")
    if branch is not None:
        (root / ".git").mkdir(exist_ok=True)
        (root / ".git" / "HEAD").write_text(f"ref: refs/heads/{branch}\n", encoding="utf-8")
    if env is not None:
        (root / _ENV_FILE).write_text(env, encoding="utf-8")
    return root


def _only(monkeypatch, *homes, user_home=None):
    """Make `homes` (at most two) the ONLY places a babs checkout is looked for —
    no test here may read the developer's real ~/babs. Done through the real
    lookup order ($SPLICECRAFT_BABS_HOME, $BABS_HOME, then ~/babs under a HOME
    that holds none), not by replacing the lookup, so the resolution itself is
    under test and the same setup works on the pre-fix code."""
    assert 1 <= len(homes) <= 2
    if user_home is None:
        user_home = pathlib.Path(homes[0]).parent / "no-babs-here"
        user_home.mkdir(parents=True, exist_ok=True)
    monkeypatch.setenv("HOME", str(user_home))
    for var, home in zip(("SPLICECRAFT_BABS_HOME", "BABS_HOME"), list(homes) + [None]):
        if home is None:
            monkeypatch.delenv(var, raising=False)
        else:
            monkeypatch.setenv(var, str(home))


# ══════════════════════════════════════════════════════════════════════════════
# 1. The env file
# ══════════════════════════════════════════════════════════════════════════════
def test_the_names_this_file_spells_out():
    assert (B.ENGINE_ENV_FILE, B.ENGINE_TIMER) == (_ENV_FILE, _TIMER)


class TestParseEnvFile:
    def test_the_layout_bootstrap_writes_now(self):
        got = B.parse_env_file(_BRIDGE_ENV)
        assert got["vars"] == {"OLLAMA_HOST": "http://127.0.0.1:11435",
                               "BABS_CHAT_MODEL": "hf.co/example/Big-Model-GGUF:Q4_K_M",
                               "BABS_EMBED_MODEL": "mxbai-embed-large"}
        assert got["problems"] == [] and got["complete"] is True

    def test_the_layout_bootstrap_wrote_before(self):
        """Pre-October checkouts wrote `export KEY="v"` lines — still on disk on any box
        bootstrapped back then."""
        got = B.parse_env_file('export BABS_CHAT_MODEL="dolphin3:latest"\n'
                               'export BABS_EMBED_MODEL="nomic-embed-text"\n')
        assert got["vars"] == {"BABS_CHAT_MODEL": "dolphin3:latest",
                               "BABS_EMBED_MODEL": "nomic-embed-text"}
        assert got["problems"] == []
        # `raw` drops the `export` so a carried-over line stays systemd-readable.
        assert got["raw"]["BABS_CHAT_MODEL"] == ['BABS_CHAT_MODEL="dolphin3:latest"']

    @pytest.mark.parametrize("line, value", [
        ("K=plain", "plain"),
        ("K=qwen2.5:7b", "qwen2.5:7b"),
        ("K=http://127.0.0.1:11435/v1", "http://127.0.0.1:11435/v1"),
        ("K=", ""),
        ('K=""', ""),
        ("K=''", ""),
        ("K='single $HOME `x` \\n stays'", "single $HOME `x` \\n stays"),
        ('K="two words"', "two words"),
        ('K="esc \\" \\\\ \\$ \\` done"', 'esc " \\ $ ` done'),
        ('K="other \\q kept"', "other \\q kept"),
        ('K="a # not a comment"', "a # not a comment"),
        ("K=v   # trailing comment", "v"),
        ('K="v"   # trailing comment', "v"),
        ("   K=indented", "indented"),
        ("export K=v", "v"),
        ("export   K='v w'", "v w"),
        ("K=a=b==c", "a=b==c"),
        ("K=v\r", "v"),
    ])
    def test_values_read_as_a_shell_reads_them(self, line, value):
        got = B.parse_env_file(line + "\n")
        assert got["vars"] == {"K": value}, got
        assert got["problems"] == []

    @pytest.mark.parametrize("line", [
        'K="$HOME/models"', "K=$OTHER", "K=$(hostname)", "K=`hostname`", 'K="`x`"',
        "K=~/models", "K=a*b", 'K=a"b"', "K='a'b", 'K="v"#glued', "K=a\\ b",
        "K+=more", "K=(a b)",
    ])
    def test_what_needs_a_shell_is_reported_never_guessed(self, line):
        """`$(hostname)` handed to Ollama as a model name is worse than no value."""
        got = B.parse_env_file(line + "\n")
        assert "K" not in got["vars"], got
        assert got["problems"], "a line that was not applied must say so"

    def test_a_value_for_one_command_only_is_not_a_setting(self):
        got = B.parse_env_file("A=1\nK=v some-command --flag\nB=2\n")
        assert got["vars"] == {"A": "1", "B": "2"}
        assert "more on its line than one plain value" in got["problems"][0]

    @pytest.mark.parametrize("line", [
        'A="1" B="new"', "A=1 B=new", 'A="1"\tB+=more', "A=1 B=new some-command"])
    def test_a_second_assignment_on_a_line_retires_that_keys_older_value(self, line):
        """`A="1" B="new"` sets BOTH in a shell. The line is not applied (it is not
        one plain value), so B's EARLIER value must not go on standing in for it —
        the same rule as for the line's first key."""
        got = B.parse_env_file(f"B=old\nC=keep\n{line}\n")
        assert got["vars"] == {"C": "keep"}, got
        assert got["problems"] and got["complete"] is True

    def test_a_line_that_reads_another_file_says_so(self):
        """Whatever the other file sets is invisible from here; "not a KEY=value
        line" does not answer "why does the job not have my API key"."""
        got = B.parse_env_file("A=1\nsource ~/.keys.env\n. ./more.env\nB=2\n")
        assert got["vars"] == {"A": "1", "B": "2"} and got["complete"] is True
        assert len(got["problems"]) == 2
        assert all("not followed" in note for note in got["problems"])

    @pytest.mark.parametrize("line, expect", [
        ('export A="1" B=2', {"A": "1", "B": "2"}),
        ("export A='x y' B=\"z\"   # both", {"A": "x y", "B": "z"}),
        ("export A=1 B", {"A": "1"}),                 # B is only marked for export
        ("export B A=1", {"A": "1"}),
        ("export A=1 A=2", {"A": "2"}),
    ])
    def test_one_export_line_can_hold_several_settings(self, line, expect):
        """`export OLLAMA_HOST=... CORE_API_KEY=...` is an ordinary way to write this
        file. It used to be reported as "not applied" — both settings dropped."""
        got = B.parse_env_file(line + "\n")
        assert got["vars"] == expect and got["problems"] == [] and got["plain"] is True
        # Each setting is kept as a line that stands alone, so one can be carried
        # over without the other.
        got = B.parse_env_file('export A="1" B=2\n')
        assert got["raw"] == {"A": ['A="1"'], "B": ["B=2"]}
        assert got["lines"] == [("A", 'A="1"'), ("B", "B=2")]

    @pytest.mark.parametrize("line", [
        "export A=1 B=$A", 'export A=1 B="x"y', "export A=1 B+=2", "export A=1 2B",
        "A=1 B=2",        # no `export`: a shell sets both, systemd sets A to "1 B=2"
    ])
    def test_a_line_only_half_readable_is_not_half_applied(self, line):
        got = B.parse_env_file(line + "\n")
        assert got["vars"] == {} and got["problems"] and got["plain"] is False

    def test_plain_means_vars_and_raw_say_everything_the_file_says(self):
        assert B.parse_env_file(_BRIDGE_ENV)["plain"] is True
        assert B.parse_env_file("# only a comment\n\nset -a\nA=1\nexport A\n")["plain"] is True
        for text in ("A=1\nunset A\n", "A=$X\n", 'A="open\n', "A=1\nsource x\n",
                     "if true; then\n A=1\nfi\n"):
            assert B.parse_env_file(text)["plain"] is False, text

    def test_a_key_set_again_below_where_reading_stopped_is_not_applied(self):
        """`A=1`, then an `if` that sets A again: in a shell A ends up at a value
        this cannot state, so the earlier one must not stand in for it — the rule
        for an unreadable line, applied to the lines that were never reached."""
        got = B.parse_env_file('A="default"\nB=2\nif [ -n "$GPU" ]; then\n  A="big"\nfi\n')
        assert got["vars"] == {"B": "2"} and "A" not in got["raw"]
        assert any("(A)" in note and "set again" in note for note in got["problems"])
        for below in ("unset A", "read A", "A+=x", ': "${A:=x}"', "for A in 1 2; do :; done",
                      "printf -v A %s x"):
            got = B.parse_env_file(f"A=1\nB=2\n{{ :; }}\n{below}\n")
            assert got["vars"] == {"B": "2"}, below
        # A bare mention changes nothing: the closing `export` names every setting.
        got = B.parse_env_file('A=1\nB=2\nif true; then :; fi\nexport A B\necho "$A"\n')
        assert got["vars"] == {"A": "1", "B": "2"} and sorted(got["raw"]) == ["A", "B"]

    def test_what_cannot_be_carried_over_is_left_out_of_raw(self):
        """Each of these, copied into another file, would change what that file
        means: an `unset` key would be set again, and a line shared with another
        assignment would set THAT key back as well."""
        got = B.parse_env_file("A=1\nB=2\nunset A\n")
        assert got["raw"] == {"B": ["B=2"]} and got["lines"] == [("B", "B=2")]
        got = B.parse_env_file("A=1\nunset A\nA=3\n")
        assert got["raw"] == {"A": ["A=3"]} and got["vars"] == {"A": "3"}
        got = B.parse_env_file('B=old\nC=keep\nA="1" B="new"\n')
        assert got["raw"] == {"C": ["C=keep"]}

    def test_lines_keep_the_order_of_the_file(self):
        """`B="$A/x"` means what it means only in its place among the others."""
        got = B.parse_env_file('A=1\nB="$A/x"\nA=2\nC="$A/y"\n')
        assert got["lines"] == [("A", "A=1"), ("B", 'B="$A/x"'), ("A", "A=2"), ("C", 'C="$A/y"')]
        assert got["raw"]["A"] == ["A=1", "A=2"]

    def test_raw_holds_only_lines_that_stand_alone(self):
        """`raw` is what `babs-setup` copies into the rewritten file. The first line
        of a multi-line value, copied alone, leaves a quote open there — and the
        closing `export` under it becomes part of that value."""
        got = B.parse_env_file('A=1\nNOTE=x\nNOTE="first\nsecond"\n')
        assert got["raw"] == {"A": ["A=1"]} and got["complete"] is False
        got = B.parse_env_file("A=1\nK=earlier\nK=v; other-command\n")
        assert got["raw"] == {"A": ["A=1"]} and got["complete"] is False
        # A line that needs a shell but IS whole can be carried over as written.
        got = B.parse_env_file("K=$(printf x; printf y)\n")
        assert got["raw"] == {"K": ["K=$(printf x; printf y)"]} and got["complete"] is True

    def test_last_assignment_wins(self):
        assert B.parse_env_file("K=1\nK=2\nK='3'\n")["vars"] == {"K": "3"}

    def test_a_later_unreadable_assignment_removes_the_earlier_value(self):
        """The shell ends up with the LATER one; standing in the earlier value for
        it would run the job on a model the file no longer names."""
        got = B.parse_env_file('K=old\nK="$NEW"\n')
        assert "K" not in got["vars"] and got["problems"]

    def test_unset_and_append(self):
        assert B.parse_env_file("A=1\nB=2\nunset A\n")["vars"] == {"B": "2"}
        got = B.parse_env_file("A=1\nA+=2\n")
        assert "A" not in got["vars"] and got["problems"]

    def test_names_only_export_and_allexport_are_silent(self):
        got = B.parse_env_file("set -a\nA=1\nexport A B C   # the shell needs this\n"
                               "set +o allexport\n")
        assert got["vars"] == {"A": "1"} and got["problems"] == [] and got["complete"]

    def test_an_open_quote_stops_the_read_and_keeps_what_came_before(self):
        """Lines under an unclosed quote belong to the VALUE. Reading `C=3` out of
        the middle of a string would invent a setting."""
        got = B.parse_env_file('A=1\nB="two\nC=3"\nD=4\n')
        assert got["vars"] == {"A": "1"}
        assert got["complete"] is False and "nothing after it was read" in got["problems"][0]

    @pytest.mark.parametrize("line", [
        "if [ -f x ]; then", "for f in a b; do", "{ A=2; }", "( A=2 )", "f() { :; }",
        "cat <<EOF", "A=2; B=3", "true && A=2", "K=v \\", "exit 0", "return",
    ])
    def test_shell_control_flow_stops_the_read(self, line):
        """After it, a later `KEY=value` may run conditionally, twice or never."""
        got = B.parse_env_file(f"FIRST=1\n{line}\nLATER=2\n")
        assert got["vars"] == {"FIRST": "1"}, got
        assert got["complete"] is False

    def test_a_stray_command_is_skipped_not_fatal(self):
        got = B.parse_env_file("A=1\nB = 2\nsome-command arg\nC=3\n")
        assert got["vars"] == {"A": "1", "C": "3"} and got["complete"] is True
        assert len(got["problems"]) == 2

    def test_problems_never_carry_a_value(self):
        """This file is where API keys go, and the notes are shown on screen, logged
        and returned by `babs-status`."""
        secret = "sk-live-7f3a9c2e1b"
        text = (f'CORE_API_KEY="{secret}$SUFFIX"\n'
                f"BABS_BRAVE_KEY={secret} extra-word\n"
                f"TOKEN+={secret}\n"
                f'OPEN="{secret}\n')
        got = B.parse_env_file(text)
        assert got["vars"] == {}
        assert len(got["problems"]) == 4
        assert secret not in json.dumps(got["problems"])
        for name in ("CORE_API_KEY", "BABS_BRAVE_KEY", "TOKEN", "OPEN"):
            assert name in json.dumps(got["problems"])     # ... but it does say which key

    def test_no_note_template_carries_the_line(self):
        """One file that draws every note the parser can write. A mutation run showed
        the test above covered only half of them: a template changed to quote the
        raw line passed the suite."""
        secret = "sk-live-7f3a9c2e1b"
        cases = [
            f"\ufeffK={secret}\n",                              # byte-order mark
            f"UID={secret}\n",                                  # reserved name
            f"K={secret}$X\n",                                  # needs a shell
            f"K={secret} more\n",                               # more on its line
            f'A=1\ndeclare -x A="{secret}"\n',                  # stop word
            f"A=1\nB=2\necho {secret}; A={secret}\n",           # shell code + set again
            f'A=1\nexport "A={secret}"\n',                      # changed by an ignored line
            f"source {secret}.env\n",                           # reads another file
            f"{secret}\n",                                      # not a KEY=value line
            f'K="{secret}\n',                                   # open value
            f"K={secret};x\n",                                  # assignment that is shell code
            f"K={secret}>out\n",
        ]
        seen = set()
        for text in cases:
            notes = B.parse_env_file(text)["problems"]
            assert notes, text
            assert secret not in json.dumps(notes), (text, notes)
            seen.update(re.sub(r"line \d+( \([A-Za-z_, 0-9]+\))?: ", "", n) for n in notes)
        assert len(seen) >= 9, f"not every kind of note was drawn: {sorted(seen)}"

    def test_the_log_line_names_keys_not_values(self, tmp_path, caplog):
        """engine_env logs once per file state; the log is in the diagnostic bundle."""
        import logging
        secret = "sk-live-7f3a9c2e1b"
        _checkout(tmp_path, env=f'BABS_CHAT_MODEL="{secret}-model"\nCORE_API_KEY="{secret}$X"\n')
        with caplog.at_level(logging.DEBUG):
            env = B.engine_env(tmp_path, {})
        assert env["BABS_CHAT_MODEL"] == f"{secret}-model"
        assert secret not in caplog.text and "CORE_API_KEY" in caplog.text

    def test_an_open_value_retires_the_keys_earlier_one(self):
        got = B.parse_env_file('K=old\nK="it starts\nand ends"\n')
        assert "K" not in got["vars"] and "K" not in got["raw"]

    @pytest.mark.parametrize("stopper", [
        "K=<your-key-here>", "> out", ">>>>>>> theirs", "]]", "models[0",
        "builtin return", "command return 0", "eval return", "set -e", "set -u",
        "declare -i FIRST", "typeset -r FIRST", "readonly FIRST", "local X=1",
    ])
    def test_where_bash_gives_up_on_the_file_so_does_the_read(self, stopper):
        """`KEY=<your-key-here>` — a template placeholder left in — is a syntax error
        to bash, which abandons the rest of a sourced file. Reading on accepted
        settings no shell ever applied. The others change what a later plain
        assignment DOES (`readonly`, `declare -i`, `set -e`) or run arbitrary code."""
        got = B.parse_env_file(f"FIRST=1\n{stopper}\nLATER=2\n")
        assert "LATER" not in got["vars"] and got["complete"] is False, got

    @pytest.mark.parametrize("line", [
        "unset -v K", 'unset "K"', "unset K 1x", 'declare -x K="new"', "typeset -x K=new",
        'export "K=new"', "export -n K=new", "printf -v K new", "K[0]=new", ': "${K:=new}"',
    ])
    def test_a_line_that_is_not_applied_can_still_retire_a_setting(self, line):
        """Each of these changes K in a shell. "Not a KEY=value line - ignored" was
        the whole reaction, and K's earlier value went on being handed to jobs."""
        got = B.parse_env_file(f"K=old\nOTHER=kept\n{line}\n")
        assert "K" not in got["vars"], got
        assert got["vars"].get("OTHER", "kept") == "kept" and got["problems"]

    @pytest.mark.parametrize("name", ["UID", "EUID", "PPID", "GROUPS", "RANDOM", "SECONDS"])
    def test_a_name_the_shell_owns_is_not_a_setting(self, name):
        got = B.parse_env_file(f"{name}=5\nA=1\n")
        assert got["vars"] == {"A": "1"} and name in got["problems"][0]

    @pytest.mark.parametrize("odd", ["\u00a0", "\x0b", "\x0c", "\x85", "\u2028", "\u3000"])
    def test_only_space_and_tab_are_blanks(self, odd):
        """Python's bare .strip() also eats these. To bash a line that STARTS with one
        is "command not found" and to systemd an invalid key, so accepting it made
        SpliceCraft the only reader of that line — an embedder nothing else used."""
        got = B.parse_env_file(f'E="first"\n{odd}E="second"\n')
        # Never "second". (The first value is given up too: a line that names E and
        # cannot be read might be changing it, and that is not guessed at.)
        assert got["vars"].get("E") in (None, "first") and got["problems"], got
        assert B.parse_env_file(f"K=v{odd}\n")["vars"] == {}
        assert B.parse_env_file(f'K="v" {odd}# c\n')["vars"] == {}

    def test_bytes_bash_rewrites_are_refused_like_nul(self):
        for ch in ("\x01", "\x7f"):
            got = B.parse_env_file(f'A="x{ch}y"\nB=ok\n')
            assert got["vars"] == {"B": "ok"} and got["problems"], repr(ch)

    def test_a_long_run_of_blanks_is_read_in_linear_time(self):
        """One line of 64K spaces took over three seconds — on a file re-read at every
        launch and every tab repaint."""
        import time
        for text in ("x" + " " * 60_000 + "y\n", "unset" + " " * 60_000 + "\n",
                     "K=v" + " " * 60_000 + "z\n", "export " + " " * 60_000 + "K\n"):
            t0 = time.perf_counter()
            B.parse_env_file(text)
            assert time.perf_counter() - t0 < 1.0, text[:12]

    def test_a_nul_in_a_value_is_not_passed_on(self):
        """subprocess raises ValueError on an embedded NUL — one bad line must not
        make every babs launch fail."""
        got = B.parse_env_file('A="x\x00y"\nB=ok\n')
        assert got["vars"] == {"B": "ok"} and got["problems"]

    def test_garbage_never_raises(self):
        rng = random.Random(20261220)
        alphabet = "aK_=\"'\\$`;&|(){}<># \t\n\r\x00~!*?[]+-"
        for _ in range(400):
            text = "".join(rng.choice(alphabet) for _ in range(rng.randrange(0, 60)))
            got = B.parse_env_file(text)
            assert set(got) == {"vars", "raw", "lines", "unset", "problems", "complete", "plain"}
            assert all(isinstance(v, str) and "\x00" not in v for v in got["vars"].values())
        assert B.parse_env_file("")["vars"] == {}
        assert B.parse_env_file(None)["vars"] == {}          # type: ignore[arg-type]


# The authority on what a sourced file means is the shell. Each fuzz file is
# sourced in a fresh subshell that can reach NO external command (PATH points at
# nothing), has no HOME to tilde-expand into and an empty working directory; the
# value alphabet has no redirection and only letters that spell no builtin.
_KEYS = ("QA", "QB", "QC")
# The record marker uses characters no fuzz value can contain, so a value can
# never be mistaken for the start of the next record.
# The report goes out on fd 3, opened BEFORE the file is sourced: a shell that dies
# inside the sourced file (`${X:?}`, an assignment to a readonly name) runs its EXIT
# trap with the `>/dev/null` of the `.` still in force, and a report written to
# stdout went there — those files read as "nothing set" when bash had set plenty.
_DRIVER = r'''
for f in "$1"/*.env; do
  (
    exec 3>&1
    trap 'printf "%s\0" "<REC>${f##*/}" "${QA+set}" "${QA-}" "${QB+set}" "${QB-}" "${QC+set}" "${QC-}" >&3' EXIT
    . "$f" >/dev/null 2>&1
  ) </dev/null
done
'''


def _bash_reads(tmp_path: pathlib.Path, files: "dict[str, str]") -> "dict[str, dict]":
    '''What a real bash ends up with after sourcing each file: {name: {KEY: value}}.

    A file bash cannot even parse (an unclosed `KEY=(`) kills its subshell before
    it reports; that file reads as "nothing set", which is what happened. The
    share of such files is bounded so a broken driver cannot pass by reporting
    nothing at all.'''
    fdir, cwd = tmp_path / "files", tmp_path / "cwd"
    fdir.mkdir()
    cwd.mkdir()
    for name, text in files.items():
        (fdir / f"{name}.env").write_bytes(text.encode("utf-8"))
    driver = tmp_path / "driver.sh"
    driver.write_text(_DRIVER, encoding="utf-8")
    assert _BASH is not None
    out = subprocess.run(
        [_BASH, "--noprofile", "--norc", str(driver), str(fdir)], cwd=str(cwd),
        env={"PATH": "/nonexistent-sc-test", "HOME": "/nonexistent-sc-test"},
        stdin=subprocess.DEVNULL, capture_output=True, timeout=120).stdout
    parts = out.split(b"\0")[:-1]
    got: "dict[str, dict]" = {name: {} for name in files}
    starts = [i for i, part in enumerate(parts) if part.startswith(b"<REC>")]
    assert len(starts) >= 0.97 * len(files), (len(starts), len(files))
    for a, b in zip(starts, starts[1:] + [len(parts)]):
        assert b - a == 7, parts[a:b]
        name = parts[a].decode()[5:-4]
        assert name in got, name
        got[name] = {key: parts[a + 2 + 2 * j].decode("utf-8", "replace")
                     for j, key in enumerate(_KEYS) if parts[a + 1 + 2 * j] == b"set"}
    return got


@needs_bash
class TestEnvParserAgainstBash:
    _LETTERS = "aZ7_"
    # `<` `>` (a placeholder like `<your-key>` is a syntax error to bash) and the
    # characters Python's bare .strip() treats as blanks while bash does not: a
    # no-break space, vertical tab, form feed, U+2028.
    _SPECIAL = " \t#=:/.-@%+,^\"'\\$`;&|()*?[]{}!~<>\u00a0\x0b\x0c\u2028"

    def _any_value(self, rng) -> str:
        pool = self._LETTERS * 4 + self._SPECIAL
        return "".join(rng.choice(pool) for _ in range(rng.randrange(0, 9)))

    def test_every_accepted_single_line_matches_bash(self, tmp_path):
        """ACCEPTED means EQUAL: whatever the parser hands on is exactly what bash
        sets. And nothing bash would set is dropped without a note."""
        rng = random.Random(0xBAB5)
        files = {}
        for i in range(700):
            key = rng.choice(_KEYS)
            v = self._any_value(rng)
            form = rng.choice([f"{key}={v}", f'{key}="{v}"', f"{key}='{v}'"])
            lead = rng.choice(["", "", "  ", "\t", "export ", "export  ", "\u00a0", "\x0c "])
            tail = rng.choice(["", "", " ", "   # c", "#c", " x", "\t", " # it's", " \\",
                               "\u00a0", " \u00a0# c", "\x0b"])
            files[f"s{i:04d}"] = lead + form + tail + "\n"
        bash = _bash_reads(tmp_path, files)
        accepted = 0
        for name, text in files.items():
            got = B.parse_env_file(text)
            for key, value in got["vars"].items():
                accepted += 1
                assert bash[name].get(key) == value, (text, got, bash[name])
            for key in bash[name]:
                if key not in got["vars"]:
                    assert got["problems"], f"silently dropped {key} from {text!r}"
        assert accepted > 150, f"the fuzz barely exercised the accept path ({accepted})"

    def test_whole_files_of_plain_settings_match_bash(self, tmp_path):
        """Last-wins, unset, comments, both export layouts and unreadable
        assignments interleaved — the file-level behaviour."""
        rng = random.Random(0x5EB)
        bare = "aZ7_@%+=:,./^-"
        dq = bare + " #';&|()*?!~{}"
        sq = dq.replace("'", "") + '"$`\\'      # no way to put a ' inside '...'

        def line() -> str:
            key = rng.choice(_KEYS)
            kind = rng.randrange(9)
            if kind == 0:
                return "# " + "".join(rng.choice(sq) for _ in range(rng.randrange(8)))
            if kind == 1:
                return rng.choice(["", "set -a", "export QA QB QC", f"unset {key}",
                                   "export QA   # names only"])
            if kind == 2:                                    # needs a shell: reported
                return rng.choice([f'{key}="${rng.choice(_KEYS)}"',
                                   f"{key}=${rng.choice(_KEYS)}", f"{key}+=a"])
            lead = rng.choice(["", "", "export ", "  "])
            tail = rng.choice(["", "", "  ", " # c"])
            n = rng.randrange(0, 8)
            if kind in (3, 4):
                body = "".join(rng.choice(bare) for _ in range(n))
            elif kind in (5, 6):
                esc = ['\\"', "\\\\", "\\$", "\\`", "\\a"]
                body = '"' + "".join(rng.choice(list(dq) + esc) for _ in range(n)) + '"'
            else:
                body = "'" + "".join(rng.choice(sq) for _ in range(n)) + "'"
            return f"{lead}{key}={body}{tail}"

        files = {f"m{i:03d}": "\n".join(line() for _ in range(rng.randrange(1, 9))) + "\n"
                 for i in range(250)}
        bash = _bash_reads(tmp_path, files)
        checked = 0
        for name, text in files.items():
            got = B.parse_env_file(text)
            assert got["complete"], (text, got["problems"])
            for key in _KEYS:
                if key in got["vars"]:
                    checked += 1
                    assert bash[name].get(key) == got["vars"][key], (text, got, bash[name])
                elif key in bash[name]:
                    assert any(f"({key})" in p for p in got["problems"]), (text, got)
        assert checked > 200

    def test_files_with_shell_code_never_yield_a_value_bash_does_not_have(self, tmp_path):
        """The plain-file fuzz above asserts every file is read to the end, so it
        could never catch the worst case: reading STOPS at a line the parser cannot
        follow, and a key read above it is set again below — by an `if`, a `declare`,
        an `unset -v`, a `${K:=x}`. bash ends up with the later value; the earlier
        one must not be handed on. Here files are mostly such lines, and the only
        claim is the safe half: ACCEPTED means EQUAL."""
        rng = random.Random(0xC0DE)
        lits = ["a", "b7", "Z_", "a.b", ""]

        def line() -> "list[str]":
            k, k2 = rng.choice(_KEYS), rng.choice(_KEYS)
            v = rng.choice(lits)
            kind = rng.randrange(20)
            if kind < 6:
                return [rng.choice(["", "export "]) + f'{k}="{v}"']
            return {
                6: [f"{k}={v};{k2}=x"], 7: ["if true; then", f'  {k}="{v}"', "fi"],
                8: [f'{k}="{v}', f'{k2}=in-the-value"'], 9: [f"{k}=<{v or 'x'}>"],
                10: [f'declare -x {k}="{v}"'], 11: [f"readonly {k}={v}"],
                12: [f"unset -v {k}"], 13: [f'export "{k}={v}"'],
                14: [f': "${{{k}:=n}}"'], 15: [f"printf -v {k} %s n"], 16: [f"eval {k}=n"],
                17: ["\u00a0" + f'{k}="{v}"'], 18: [f"{k}[0]={v}"],
                19: [f"unset {k}", f"{k2}+=z"],
            }[kind]

        files = {}
        for i in range(700):
            rows = []
            for _ in range(rng.randrange(2, 8)):
                rows += line()
            files[f"c{i:03d}"] = "\n".join(rows) + "\n"
        bash = _bash_reads(tmp_path, files)
        checked = stopped = 0
        for name, text in files.items():
            got = B.parse_env_file(text)
            stopped += not got["complete"]
            for key, value in got["vars"].items():
                checked += 1
                assert bash[name].get(key) == value, (text, got["vars"], bash[name])
        assert checked > 150 and stopped > 100, (checked, stopped)

    def test_the_broken_file_cases(self, tmp_path):
        """A file the shell itself trips on has no single right reading, so the
        claim is only the safe half: never a value bash does not have."""
        files = {
            "multiline": 'QA=1\nQB="two\nQC=3"\n',
            "open_at_eof": 'QA=1\nQB="two\n',
            "control": "QA=1\nif true; then\nQB=2\nfi\nQC=3\n",
            "ini_style": "QA=1\nQB = 2\nQC=3\n",
            "chained": "QA=1\nQB=a;zz\nQC=3\n",
            "tilde_glued": 'QA=~\nQB="v"#c\nQC="a!b"\n',
        }
        bash = _bash_reads(tmp_path, files)
        for name, text in files.items():
            for key, value in B.parse_env_file(text)["vars"].items():
                assert bash[name].get(key) == value, (name, key)
        assert B.parse_env_file(files["multiline"])["vars"] == {"QA": "1"}
        assert bash["multiline"]["QB"] == "two\nQC=3" and "QC" not in bash["multiline"]
        assert B.parse_env_file(files["tilde_glued"])["vars"] == {"QC": "a!b"}


class TestReadEngineEnv:
    def test_absent_is_not_a_problem(self, tmp_path):
        got = B.read_engine_env(tmp_path)
        assert got["present"] is False and got["vars"] == {} and got["problems"] == []
        assert B.read_engine_env(None)["present"] is False

    def test_reads_the_checkouts_file(self, tmp_path):
        _checkout(tmp_path, env=_BRIDGE_ENV)
        got = B.read_engine_env(tmp_path)
        assert got["present"] and got["vars"]["BABS_CHAT_MODEL"] == "hf.co/example/Big-Model-GGUF:Q4_K_M"
        assert got["text"] == _BRIDGE_ENV

    def test_a_bom_and_crlf_from_a_windows_editor(self, tmp_path):
        """CRLF line endings are line endings. A byte-order mark is different: it
        glues itself to the first word, so a shell calls line 1 "command not found"
        and systemd an invalid key — NEITHER reads it. Stripping it here made
        SpliceCraft the only reader that applied that line."""
        (tmp_path / _ENV_FILE).write_bytes(
            b'\xef\xbb\xbfBABS_CHAT_MODEL="m1"\r\nBABS_EMBED_MODEL=e1\r\n')
        got = B.read_engine_env(tmp_path)
        assert got["vars"] == {"BABS_EMBED_MODEL": "e1"}
        assert "byte-order mark" in got["problems"][0] and got["plain"] is False
        # On a comment line it costs nothing, and nothing is said.
        (tmp_path / _ENV_FILE).write_bytes(b'\xef\xbb\xbf# made in Notepad\r\nA=1\r\n')
        got = B.read_engine_env(tmp_path)
        assert got["vars"] == {"A": "1"} and got["problems"] == []

    def test_oversized_and_non_utf8_yield_nothing_and_say_why(self, tmp_path):
        p = tmp_path / _ENV_FILE
        p.write_bytes(b"A=1\n" + b"#" * (B._ENGINE_ENV_MAX_BYTES + 10))
        got = B.read_engine_env(tmp_path)
        assert got["vars"] == {} and "larger than" in got["problems"][0] and not got["complete"]
        p.write_bytes(b"A=1\nB=\xff\xfe\n")
        got = B.read_engine_env(tmp_path)
        assert got["vars"] == {} and "UTF-8" in got["problems"][0]

    def test_a_directory_or_fifo_in_its_place_is_never_opened(self, tmp_path):
        (tmp_path / "d").mkdir()
        (tmp_path / "d" / _ENV_FILE).mkdir()
        assert B.read_engine_env(tmp_path / "d")["present"] is False
        if hasattr(os, "mkfifo"):
            import threading
            (tmp_path / "f").mkdir()
            os.mkfifo(tmp_path / "f" / _ENV_FILE)      # open() would block forever
            # In a thread, so a regression FAILS here instead of hanging the run (a
            # mutant that opened the FIFO sat for eight minutes before anyone looked).
            box = {}
            worker = threading.Thread(
                target=lambda: box.update(B.read_engine_env(tmp_path / "f")), daemon=True)
            worker.start()
            worker.join(10)
            if worker.is_alive():
                fd = os.open(tmp_path / "f" / _ENV_FILE, os.O_WRONLY | os.O_NONBLOCK)
                os.close(fd)                           # let the stuck reader go
                pytest.fail("read_engine_env opened a FIFO and blocked on it")
            assert box["present"] is False


class TestEngineEnv:
    def test_the_file_wins_over_the_ambient_environment(self, tmp_path):
        """Exactly what `venv/bin/activate` and systemd's EnvironmentFile do — the
        point is that all three execution contexts agree."""
        _checkout(tmp_path, env=_BRIDGE_ENV)
        base = {"BABS_CHAT_MODEL": "stale-shell-export", "PATH": "/usr/bin", "KEEP": "1"}
        env = B.engine_env(tmp_path, base)
        assert env["BABS_CHAT_MODEL"] == "hf.co/example/Big-Model-GGUF:Q4_K_M"
        assert env["OLLAMA_HOST"] == "http://127.0.0.1:11435"
        assert env["PATH"] == "/usr/bin" and env["KEEP"] == "1"
        assert base["BABS_CHAT_MODEL"] == "stale-shell-export", "the caller's dict was mutated"

    def test_no_file_means_the_environment_unchanged(self, tmp_path):
        base = {"BABS_CHAT_MODEL": "from-shell"}
        assert B.engine_env(tmp_path, base) == base
        assert B.engine_env(None, base) == base
        assert B.engine_env(tmp_path, base) is not base

    def test_defaults_to_this_process(self, tmp_path, monkeypatch):
        monkeypatch.setenv("SC_ENGINE_ENV_PROBE", "here")
        _checkout(tmp_path, env='SC_ENGINE_ENV_PROBE="from-file"\n')
        assert B.engine_env(tmp_path)["SC_ENGINE_ENV_PROBE"] == "from-file"
        assert os.environ["SC_ENGINE_ENV_PROBE"] == "here", "os.environ itself was changed"

    def test_every_value_is_something_subprocess_accepts(self, tmp_path):
        _checkout(tmp_path, env='A="x\x00y"\nB=ok\nC="$(boom)"\n')
        env = B.engine_env(tmp_path, {})
        assert env == {"B": "ok"}
        subprocess.run([sys.executable, "-c", "pass"], env={**os.environ, **env}, check=True)

    def test_unapplied_lines_are_logged_once_per_file_state(self, tmp_path, monkeypatch):
        """Recall builds this environment on every chat turn."""
        _checkout(tmp_path, env='A="$(boom)"\n')
        seen = []
        monkeypatch.setattr(B._log, "warning", lambda *a, **k: seen.append(a))
        B._ENV_PROBLEMS_LOGGED.clear()
        for _ in range(5):
            B.engine_env(tmp_path, {})
        assert len(seen) == 1
        (tmp_path / _ENV_FILE).write_text('A="$(boom)"\nB="$(bang)"\n', encoding="utf-8")
        B.engine_env(tmp_path, {})
        assert len(seen) == 2, "an edited file must be re-reported"


class TestWhatTheFileDoesNotDecide:
    def test_unset_in_the_file_removes_an_inherited_value(self, tmp_path):
        """A shell sourcing the file ends up WITHOUT the variable, whatever it
        started with; the job has to as well."""
        _checkout(tmp_path, env='BABS_CHAT_MODEL="m"\nunset OLLAMA_HOST\n')
        env = B.engine_env(tmp_path, {"OLLAMA_HOST": "http://stale:1", "PATH": "/bin"})
        assert "OLLAMA_HOST" not in env and env["BABS_CHAT_MODEL"] == "m" and env["PATH"] == "/bin"
        cfg = B.engine_config(tmp_path, {"OLLAMA_HOST": "http://stale:1"})
        assert cfg["ollama_host"] == B.DEFAULT_OLLAMA_HOST
        assert cfg["sources"]["ollama_host"] == "default"
        # ... unless the file sets it again afterwards.
        _checkout(tmp_path, env='unset OLLAMA_HOST\nOLLAMA_HOST="http://new:2"\n')
        assert B.engine_env(tmp_path, {"OLLAMA_HOST": "http://stale:1"})["OLLAMA_HOST"] == "http://new:2"

    def test_the_pack_is_never_taken_from_the_file(self, tmp_path):
        """Which pack a job works on is SpliceCraft's per-launch decision, and recall
        searches those same packs. A `BABS_PACK=` pinned in the file for the engine's
        own shell sent a merged session's chunks to be embedded in the wrong pack and
        scraped papers to a corpus recall never reads."""
        _checkout(tmp_path, env=_BRIDGE_ENV + 'BABS_PACK="pinned_for_the_shell"\n')
        assert "BABS_PACK" not in B.engine_env(tmp_path, {})
        # An ambient one is left exactly as it always was ...
        assert B.engine_env(tmp_path, {"BABS_PACK": "ambient"})["BABS_PACK"] == "ambient"
        # ... even when the file says `unset`.
        _checkout(tmp_path, env="unset BABS_PACK\n")
        assert B.engine_env(tmp_path, {"BABS_PACK": "ambient"})["BABS_PACK"] == "ambient"

    def test_launches_that_assume_the_default_pack_get_it(self, engine, monkeypatch):
        (engine / _ENV_FILE).write_text(_BRIDGE_ENV + 'BABS_PACK="pinned_for_the_shell"\n',
                                        encoding="utf-8")
        for launch in (lambda: sc._learn_reindex_main(engine),
                       lambda: sc._babs_ingest_url("https://example.org/page"),
                       lambda: sc._babs_remember("a fact")):
            spawns = _Spawns(monkeypatch, stdout='{"ok": false, "reason": "x"}')
            launch()
            assert "BABS_PACK" not in spawns.env, spawns.calls[0][0]
            _assert_engine_env(spawns.env)


class TestEngineConfig:
    def test_says_where_each_value_came_from(self, tmp_path):
        _checkout(tmp_path, env='BABS_CHAT_MODEL="dolphin3:latest"\n')
        cfg = B.engine_config(tmp_path, {"BABS_EMBED_MODEL": "from-shell"})
        assert cfg["chat_model"] == "dolphin3:latest"
        assert cfg["embed_model"] == "from-shell"
        assert cfg["ollama_host"] == B.DEFAULT_OLLAMA_HOST
        assert cfg["sources"] == {"chat_model": "babs.local.env",
                                  "embed_model": "environment", "ollama_host": "default"}
        assert cfg["env_file"] is True

    def test_defaults_mirror_bb_config(self, tmp_path):
        cfg = B.engine_config(tmp_path, {})
        assert (cfg["chat_model"], cfg["embed_model"]) == ("qwen2.5:7b", "nomic-embed-text")
        assert cfg["env_file"] is False and set(cfg["sources"].values()) == {"default"}

    def test_an_empty_model_setting_is_not_reported_as_the_default(self, tmp_path, monkeypatch):
        """bb_config reads `os.getenv(key, default)`: an empty value comes back as
        "", not the default, so the job runs a model named "" and fails. Showing
        the default would describe a run that is not going to happen."""
        _checkout(tmp_path, env='BABS_CHAT_MODEL=\nBABS_EMBED_MODEL="  "\nOLLAMA_HOST=\n')
        cfg = B.engine_config(tmp_path, {})
        assert cfg["chat_model"] == "" and cfg["embed_model"] == ""
        assert cfg["empty"] == ["BABS_CHAT_MODEL", "BABS_EMBED_MODEL"]
        # The Ollama client itself falls back for an empty host, so that one is fine.
        assert cfg["ollama_host"] == B.DEFAULT_OLLAMA_HOST
        assert B.engine_env(tmp_path, {})["BABS_CHAT_MODEL"] == "", "the job does get the empty value"
        note = _plain(sc._babs_engine_note_markup(sc._babs_engine_status(tmp_path)))
        assert "BABS_CHAT_MODEL is set but empty" in note and "chat (none)" in note
        # The re-embed dialog and the job label name what the job will GET — it said
        # `nomic-embed-text` for a job that was handed a model called "".
        monkeypatch.delenv("BABS_EMBED_MODEL", raising=False)
        shown = sc.BabsScreen._babs_embed_model(tmp_path)
        assert "none" in shown and "BABS_EMBED_MODEL is set but empty" in shown
        assert B.engine_config(tmp_path / "nope", {})["empty"] == []

    def test_host_credentials_are_never_shown(self, tmp_path):
        _checkout(tmp_path, env='OLLAMA_HOST="https://seb:hunter2@gpu.example.org:11434"\n')
        cfg = B.engine_config(tmp_path, {})
        assert "hunter2" not in json.dumps(cfg) and "gpu.example.org" in cfg["ollama_host"]

    @pytest.mark.parametrize("host", [
        "https://seb:hunter2/x@gpu.example.org:11434", "https://seb:hunter2?x@gpu.example.org",
        "https://seb:hunter2#x@gpu.example.org", "seb:hunter2/x@gpu.example.org:11434",
        "seb:hunter2@gpu.example.org/v1?next=http://a", "//seb:hunter2@gpu.example.org",
        "https://gpu.example.org/?token=hunter2", "seb:hunter2@gpu.example.org",
    ])
    def test_a_password_is_never_shown_whatever_is_in_it(self, tmp_path, host):
        """A password is not obliged to be URL-encoded, and one holding `/`, `?` or
        `#` ends the authority early for a real URL parser — the redactor returned
        `https://user:pa/ss@host` unchanged, to the tab, the log and babs-status."""
        _checkout(tmp_path, env=f'OLLAMA_HOST="{host}"\n')
        shown = B.engine_config(tmp_path, {})["ollama_host"]
        assert "hunter2" not in shown and "seb" not in shown, shown
        assert "gpu.example.org" in shown

    def test_notes_are_capped(self, tmp_path):
        _checkout(tmp_path, env="".join(f"junk{i} word\n" for i in range(400)))
        notes = B.engine_config(tmp_path, {})["problems"]
        assert len(notes) == 21 and "380 more" in notes[-1]

    def test_odd_callers_do_not_raise(self, tmp_path):
        home = _checkout(tmp_path)
        assert B.engine_missing(home, {"search_oa": False}) != []
        assert B.engine_config(None, {"OLLAMA_HOST": 11434})["ollama_host"] == "11434"
        (home / "knowledge_base").mkdir()
        _health(home, update_status="ok", last_update_finish=_stamp(hours=2))
        assert B.engine_update_state(home, now=datetime.min, config_home=str(tmp_path / "c"))

    def test_a_key_in_the_host_url_is_never_shown(self, tmp_path):
        """`?api_key=...` is a credential too, and it has no `@` to give it away."""
        _checkout(tmp_path, env='OLLAMA_HOST="https://gpu.example.org/v1?api_key=sk-live-zzz#frag"\n')
        cfg = B.engine_config(tmp_path, {})
        assert "sk-live-zzz" not in json.dumps(cfg) and "gpu.example.org/v1" in cfg["ollama_host"]

    def test_only_three_values_are_surfaced(self, tmp_path):
        """The file's other keys are where API keys live."""
        _checkout(tmp_path, env='CORE_API_KEY="sk-live-zzz"\nBABS_CHAT_MODEL=m\n')
        assert "sk-live-zzz" not in json.dumps(B.engine_config(tmp_path, {}))

    def test_a_value_is_made_safe_to_put_on_screen(self, tmp_path):
        """These three are printed by `babs-setup` and painted into the tab from a
        hand-edited file: an escape sequence in one must not reach the terminal. It
        becomes a visible `?` (not nothing), so a name that fails because of a stray
        character shows why — and the JOB still gets exactly what the file says."""
        _checkout(tmp_path, env='BABS_CHAT_MODEL="evil\x1b[31mred\ttab"\n'
                                'OLLAMA_HOST="http://h:1\x07"\n')
        cfg = B.engine_config(tmp_path, {})
        assert cfg["chat_model"] == "evil?[31mred?tab" and cfg["ollama_host"] == "http://h:1?"
        assert B.engine_env(tmp_path, {})["BABS_CHAT_MODEL"] == "evil\x1b[31mred\ttab"

    def test_embed_model_readout_follows_the_checkout(self, tmp_path, monkeypatch):
        """The re-embed dialog named `nomic-embed-text` on a box whose checkout
        embeds with something else."""
        monkeypatch.delenv("BABS_EMBED_MODEL", raising=False)
        _checkout(tmp_path, env=_BRIDGE_ENV)
        assert sc.BabsScreen._babs_embed_model(tmp_path) == "mxbai-embed-large"
        assert sc.BabsScreen._babs_embed_model() == "nomic-embed-text"


# ══════════════════════════════════════════════════════════════════════════════
# 2. Every launch gets the engine's environment
# ══════════════════════════════════════════════════════════════════════════════
class _Proc:
    pid = 4242
    returncode = 0

    def communicate(self, timeout=None):
        return ('{"passages": []}', "")

    def poll(self):
        return 0

    def kill(self):
        pass


class _Spawns:
    """Records every subprocess the code under test starts, and starts none."""
    def __init__(self, monkeypatch, stdout=""):
        self.calls: "list[tuple[list, dict]]" = []
        self._stdout = stdout
        monkeypatch.setattr(subprocess, "Popen", self._popen)
        monkeypatch.setattr(subprocess, "run", self._run)

    def _popen(self, argv, **kw):
        self.calls.append((list(argv), kw))
        return _Proc()

    def _run(self, argv, **kw):
        self.calls.append((list(argv), kw))
        return subprocess.CompletedProcess(argv, 0, stdout=self._stdout, stderr="")

    @property
    def env(self) -> dict:
        assert len(self.calls) == 1, [c[0] for c in self.calls]
        env = self.calls[0][1].get("env")
        assert env is not None, "launched with no env= at all (inherits the bare process env)"
        return env


@pytest.fixture(scope="module")
def hub_ast():
    """The hub, parsed ONCE for the two drift guards: `(tree, lines)`."""
    src = pathlib.Path(sc.__file__).read_text(encoding="utf-8")
    return ast.parse(src), src.splitlines(keepends=True)


def _segment(lines: "list[str]", node) -> str:
    return "".join(lines[node.lineno - 1:node.end_lineno])


@pytest.fixture
def outside(tmp_path_factory) -> pathlib.Path:
    """A directory that is NOT under the data dir. The test sandbox makes
    `tmp_path` the data dir itself, and a babs checkout inside the data dir is
    refused by design (`_babs_home_allowed`) — which is exactly right, and
    exactly why hub-level tests need somewhere else to put one."""
    return tmp_path_factory.mktemp("elsewhere")


@pytest.fixture
def engine(outside, monkeypatch):
    """A current checkout whose babs.local.env disagrees with the process
    environment on all three values, resolved as THE babs home."""
    home = _checkout(outside / "babs", env=_BRIDGE_ENV)
    monkeypatch.setenv("BABS_CHAT_MODEL", "stale-shell-export")
    monkeypatch.delenv("OLLAMA_HOST", raising=False)
    monkeypatch.delenv("BABS_PACK", raising=False)
    _only(monkeypatch, home)
    return home


# Every way a process gets started. `system` / `popen` take no environment at all.
_LAUNCH_ATTRS = {"Popen", "run", "call", "check_call", "check_output", "getoutput",
                 "getstatusoutput", "create_subprocess_exec", "create_subprocess_shell",
                 "system", "popen", "spawnv", "spawnve", "execv", "execve"}


def _is_engine_env_call(node) -> bool:
    return (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
            and node.func.attr == "engine_env")


def _bare_babs_launches(tree, lines) -> "tuple[list[str], int]":
    """`(offenders, launches_seen)` over every function that shells a babs script.

    A launch is fine only when its `env=` IS `engine_env(...)`, or is a local name
    whose EVERY assignment in that function is `engine_env(...)` — so `env = ...
    engine_env(home); env["BABS_PACK"] = pack` passes and `env = os.environ.copy()`
    does not, however far below it the launch is."""
    offenders, seen = [], 0
    for node in ast.walk(tree):
        if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            continue
        body = _segment(lines, node)
        # ANY mention of an engine script, not only a quoted argv element: a launch
        # built as `py + " bb_index.py"` names it just as well.
        shells_babs = re.search(r"\b(bb_[a-z_]+|rag_bot)\.py\b", body)
        if not shells_babs or node.name == "_babs_scrape_chain":
            continue
        assigned: "dict[str, list]" = {}
        for sub in ast.walk(node):
            if isinstance(sub, ast.Assign):
                for target in sub.targets:
                    if isinstance(target, ast.Name):
                        assigned.setdefault(target.id, []).append(sub.value)
        for call in ast.walk(node):
            if not (isinstance(call, ast.Call) and isinstance(call.func, ast.Attribute)
                    and call.func.attr in _LAUNCH_ATTRS
                    and isinstance(call.func.value, ast.Name)):
                continue
            seen += 1
            env = next((k.value for k in call.keywords if k.arg == "env"), None)
            good = _is_engine_env_call(env) or (
                isinstance(env, ast.Name) and bool(assigned.get(env.id))
                and all(_is_engine_env_call(value) for value in assigned[env.id]))
            if not good:
                offenders.append(f"{node.name}:{call.lineno}")
    return offenders, seen


def _assert_engine_env(env: dict):
    assert env.get("BABS_CHAT_MODEL") == "hf.co/example/Big-Model-GGUF:Q4_K_M", env.get("BABS_CHAT_MODEL")
    assert env.get("OLLAMA_HOST") == "http://127.0.0.1:11435"
    assert env.get("BABS_EMBED_MODEL") == "mxbai-embed-large"
    assert "PATH" in env, "the process environment was dropped rather than overlaid"


class TestEveryLaunchGetsTheEngineEnv:
    def test_learning_session(self, engine, monkeypatch):
        """bb_learn calls the CHAT model for its anchor — on a box without the
        default model this was a 404 before the first paper."""
        spawns = _Spawns(monkeypatch)
        info = sc._launch_learning_session("particle bombardment of callus", 5, 10)
        _assert_engine_env(spawns.env)
        chain = spawns.calls[0][0][2]
        assert "bb_learn.py learn" in chain and f"BABS_PACK={info['slug']}" in chain

    def test_library_pack_index_keeps_our_pack_on_top(self, engine, monkeypatch):
        (engine / _ENV_FILE).write_text(_BRIDGE_ENV + 'BABS_PACK="from_file"\n',
                                                encoding="utf-8")
        spawns = _Spawns(monkeypatch)
        assert sc._index_library_pack(engine) == 4242
        _assert_engine_env(spawns.env)
        assert spawns.env["BABS_PACK"] == sc._LIBRARY_PACK

    def test_reindex_after_a_merge(self, engine, monkeypatch):
        spawns = _Spawns(monkeypatch)
        assert sc._learn_reindex_main(engine) == 4242
        _assert_engine_env(spawns.env)

    def test_page_ingest(self, engine, monkeypatch):
        spawns = _Spawns(monkeypatch, stdout='{"ok": false, "reason": "no licence"}')
        sc._babs_ingest_url("https://example.org/page")
        _assert_engine_env(spawns.env)

    @pytest.mark.parametrize("pack", ["", "learn_topic"])
    def test_recall_embeds_with_the_engines_model(self, engine, monkeypatch, pack):
        """A query embedded with a different model than built the index returns
        neighbours in the wrong space: plausible, cited, wrong."""
        (engine / _ENV_FILE).write_text(_BRIDGE_ENV + 'BABS_PACK="from_file"\n',
                                                encoding="utf-8")
        spawns = _Spawns(monkeypatch)
        sc._recall_one_pack(engine, "how deep to bombard", pack, 4, False)
        _assert_engine_env(spawns.env)
        # The pack SpliceCraft asked for wins over the file, set or cleared.
        assert spawns.env.get("BABS_PACK") == (pack or None)

    def test_memory_calls(self, engine, monkeypatch):
        for call in (lambda: sc._babs_remember("a fact"), sc._babs_memory_list,
                     lambda: sc._babs_memory_forget("some-slug")):
            spawns = _Spawns(monkeypatch, stdout="slug\n")
            call()
            _assert_engine_env(spawns.env)

    async def test_paper_search_and_reembed_from_the_real_screen(self, engine, monkeypatch):
        monkeypatch.setattr(B, "list_installed", lambda **k: [])
        monkeypatch.setattr(B, "show", lambda *a, **k: {})        # no live call to an Ollama
        app = sc.PlasmidApp()
        async with app.run_test(size=_TERM) as pilot:
            await pilot.pause()
            await pilot.pause()
            app.action_open_babs()
            await pilot.pause()
            await pilot.pause()
            scr = app.screen
            assert isinstance(scr, sc.BabsScreen)
            spawns = _Spawns(monkeypatch)
            scr._launch_scrape("gene gun; rm -rf ~")
            _assert_engine_env(spawns.env)
            chain = spawns.calls[0][0][2]
            assert "bb_ingest.py --search" in chain and "'gene gun; rm -rf ~'" in chain
            spawns = _Spawns(monkeypatch)
            scr._launch_reembed()
            _assert_engine_env(spawns.env)
            assert spawns.calls[0][0][1:] == ["bb_index.py", "--reset"]
            # ... and the job is labelled with the embedder it will really use.
            assert "mxbai-embed-large" in scr._jobs[0]["label"]

    def test_no_bare_environment_left_in_the_babs_paths(self, hub_ast):
        """Drift guard: a NEW babs launch written with `os.environ.copy()` (or with
        no env at all) would quietly bring the bug back for that one job."""
        tree, lines = hub_ast
        offenders, seen = _bare_babs_launches(tree, lines)
        assert seen >= 10, f"the scan found only {seen} babs launches — it is not looking"
        assert not offenders, f"babs launched without the engine env: {offenders}"

    @pytest.mark.parametrize("launch", [
        # the original defect, in the shape two of its eleven sites had
        'env = os.environ.copy()\n    env["BABS_PACK"] = "x"\n'
        '    subprocess.Popen([py, "bb_index.py"], env=env)',
        'subprocess.run([py, "bb_memory.py", "list"])',
        'subprocess.run([py, "bb_memory.py", "list"], env=None)',
        'subprocess.run([py, "bb_memory.py", "list"], env=os.environ)',
        'subprocess.Popen([py, "bb_index.py"], env=_some_helper())',
        'subprocess.check_output([py, "rag_bot.py", "--retrieve", q])',
        'sp.check_call([py, "bb_index.py"], env=dict(os.environ))',
        'await asyncio.create_subprocess_exec(py, "bb_index.py")',
        'os.system(py + " bb_index.py")',
        'env = _babs.engine_env(home)\n    env = os.environ.copy()\n'
        '    subprocess.Popen([py, "bb_index.py"], env=env)',
    ])
    def test_the_guard_itself_cannot_be_walked_around(self, launch):
        """A guard is only worth its green tick if it catches the thing. Each of
        these is a way to launch a babs script without the engine environment —
        including the exact shape of the bug as first written, `env = os.environ
        .copy(); ...; env=env`, which an earlier version of this guard let pass."""
        prefix = "async def" if "await" in launch else "def"
        src = f"{prefix} _launch(py, home, q):\n    {launch}\n"
        offenders, seen = _bare_babs_launches(ast.parse(src), src.splitlines(keepends=True))
        assert seen == 1 and offenders, f"not caught:\n{src}"

    @pytest.mark.parametrize("launch", [
        'subprocess.Popen([py, "bb_index.py"], env=_babs.engine_env(home))',
        'env = _babs.engine_env(home)\n    env["BABS_PACK"] = "x"\n'
        '    subprocess.Popen([py, "bb_index.py"], env=env)',
        'env = _babs.engine_env(home)\n    env.pop("BABS_PACK", None)\n'
        '    subprocess.run([py, "rag_bot.py", "--retrieve", q], env=env)',
    ])
    def test_the_guard_accepts_what_is_right(self, launch):
        src = f"def _launch(py, home, q):\n    {launch}\n"
        offenders, seen = _bare_babs_launches(ast.parse(src), src.splitlines(keepends=True))
        assert seen == 1 and not offenders, offenders


# ══════════════════════════════════════════════════════════════════════════════
# 3. Out of date is not "not found"
# ══════════════════════════════════════════════════════════════════════════════
class TestCapabilities:
    def test_a_current_checkout_lacks_nothing(self, tmp_path):
        home = _checkout(tmp_path)
        assert B.engine_missing(home) == []
        assert all(B.engine_capabilities(home).values())
        assert B.is_engine_checkout(home)

    def test_the_stale_checkout_from_the_report(self, tmp_path):
        """A script that EXISTS but predates its flag is named with the flag: it
        is the one that dies on argparse half-way through a job."""
        home = _checkout(tmp_path, _STALE)
        assert B.is_engine_checkout(home)
        assert B.engine_missing(home) == _STALE_LACKS
        caps = B.engine_capabilities(home)
        assert caps["search"] and caps["index"]
        assert not (caps["search_oa"] or caps["learn"] or caps["recall"] or caps["memory"])

    def test_a_flag_is_found_however_it_is_declared(self, tmp_path):
        """Leaning towards "capable": a current script called incapable gets a
        working step skipped and `babs-setup` refusing a good checkout."""
        for i, body in enumerate(['ap.add_argument("-s", "--search")', "ARGS = ['--search']",
                                  'flag = f"--search={topic}"', "# usage: bb_ingest.py --search X"]):
            home = _checkout(tmp_path / f"y{i}", {**_FULL, "bb_ingest.py": body})
            assert B.engine_capabilities(home)["search_oa"] is True, body
        for i, body in enumerate(['ap.add_argument("--search-all")', 'x = "---search"',
                                  'ap.add_argument("--research")', ""]):
            home = _checkout(tmp_path / f"n{i}", {**_FULL, "bb_ingest.py": body})
            assert B.engine_capabilities(home)["search_oa"] is False, body

    def test_not_a_checkout(self, tmp_path):
        assert B.is_engine_checkout(tmp_path) is False
        assert B.is_engine_checkout(tmp_path / "nope") is False
        assert len(B.engine_missing(tmp_path)) == len(B.ENGINE_REQUIREMENTS)

    @pytest.mark.parametrize("head", [
        "ref: refs/heads/a b\n", "ref: refs/heads/x\x1b[31m\n", "ref: refs/heads/\n",
        "ref: refs/heads/" + "n" * 300 + "\n"])
    def test_a_head_that_git_would_not_accept_is_not_a_branch(self, tmp_path, head):
        """The name is printed in advice the user is told to paste (`git checkout
        ...`) — whitespace or a control character in it is not a branch to name."""
        home = _checkout(tmp_path)
        (home / ".git" / "HEAD").write_text(head, encoding="utf-8")
        assert B.engine_branch(home) is None

    def test_a_reftable_placeholder_is_not_a_branch(self, tmp_path):
        """git writes `ref: refs/heads/.invalid` into HEAD for a checkout that keeps
        its refs in a reftable. Read as a branch name, it sent a user on main to
        "switch to main"."""
        home = _checkout(tmp_path, branch=".invalid")
        assert B.engine_branch(home) is None

    def test_branch_is_read_without_git(self, tmp_path):
        assert B.engine_branch(_checkout(tmp_path / "a")) == "main"
        assert B.engine_branch(_checkout(tmp_path / "b", branch="feat/x-y")) == "feat/x-y"
        assert B.engine_branch(_checkout(tmp_path / "c", branch=None)) is None
        detached = _checkout(tmp_path / "d")
        (detached / ".git" / "HEAD").write_text("9f2c1ab" * 5 + "\n", encoding="utf-8")
        assert B.engine_branch(detached) is None
        worktree = _checkout(tmp_path / "e", branch=None)
        (worktree / ".git").write_text("gitdir: /elsewhere\n", encoding="utf-8")
        assert B.engine_branch(worktree) is None

    def test_the_requirement_table_covers_every_script_the_hub_shells(self, hub_ast):
        """Drift guard between the two halves: a babs script the hub starts running
        without a row here is one the stale-checkout check cannot see."""
        tree, _lines = hub_ast
        docstrings = set()
        for node in ast.walk(tree):
            if isinstance(node, (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef,
                                 ast.ClassDef)) and node.body:
                first = node.body[0]
                if isinstance(first, ast.Expr) and isinstance(first.value, ast.Constant):
                    docstrings.add(id(first.value))
        shelled = set()
        for node in ast.walk(tree):
            if (isinstance(node, ast.Constant) and isinstance(node.value, str)
                    and id(node) not in docstrings):
                shelled |= set(re.findall(r"\b((?:bb_[a-z_]+|rag_bot)\.py)\b", node.value))
        required = {script for _k, script, _f, _w in B.ENGINE_REQUIREMENTS}
        assert shelled, "the scan found no babs scripts at all — it is not looking"
        assert shelled <= required, f"shelled but not required: {sorted(shelled - required)}"
        assert required <= shelled, f"required but never shelled: {sorted(required - shelled)}"


class TestDiagnosis:
    def test_missing(self, outside, monkeypatch):
        _only(monkeypatch, outside / "nowhere" / "babs")
        assert sc._babs_engine_diagnosis()["state"] == "missing"
        reason = sc._babs_unavailable_reason()
        assert "not found" in reason and "babs-setup" in reason

    def test_outdated_names_what_is_missing_and_how_to_update(self, outside, monkeypatch):
        home = _checkout(outside / "babs", _STALE)
        _only(monkeypatch, home)
        assert sc._learn_resolve_babs_home() is None      # which used to read as "not found"
        diag = sc._babs_engine_diagnosis()
        assert diag["state"] == "outdated" and diag["missing"] == _STALE_LACKS
        reason = sc._babs_unavailable_reason()
        assert "out of date" in reason and "not found" not in reason
        assert "bb_learn.py" in reason and "babs-setup --update" in reason
        assert str(home) in reason

    def test_a_side_branch_gets_different_advice(self, outside, monkeypatch):
        """`git pull` on a feature branch changes nothing, and nothing here will
        switch branches for the user."""
        home = _checkout(outside / "babs", _STALE, branch="feat/side-work")
        _only(monkeypatch, home)
        reason = sc._babs_unavailable_reason()
        assert "feat/side-work" in reason and "git checkout main" in reason
        assert "--update" not in reason

    def test_a_path_with_spaces_is_quoted_in_the_command(self, outside, monkeypatch):
        home = _checkout(outside / "my babs", _STALE)
        _only(monkeypatch, home)
        assert f"'{home}'" in sc._babs_unavailable_reason()

    def test_scrub_hides_the_home_directory(self, outside, monkeypatch):
        fake_home = outside / "home" / "someuser"
        home = _checkout(fake_home / "babs", _STALE)
        _only(monkeypatch, home, user_home=fake_home)
        scrubbed = sc._babs_unavailable_reason(scrub=True)
        assert str(fake_home) not in scrubbed and "~/babs" in scrubbed

    def test_the_advice_names_the_checkout_it_is_about(self, outside, monkeypatch):
        """`splicecraft babs-setup --update` with no `--dir` acts on wherever the
        PASTING shell points — for a checkout found through the babs_home setting, or
        by an agent whose shell lacks the variable, that is ~/babs: it cloned a second
        engine there, called it ready, and left the stale one stale."""
        home = _checkout(outside / "elsewhere" / "babs", _STALE)
        _only(monkeypatch, home)
        assert f"splicecraft babs-setup --update --dir {home}" in sc._babs_unavailable_reason()
        (home / ".git" / "HEAD").write_text("ref: refs/heads/feat/x\n", encoding="utf-8")
        assert f"`splicecraft babs-setup --dir {home}`" in sc._babs_unavailable_reason()

    @needs_bash
    def test_a_scrubbed_command_still_runs(self, outside, monkeypatch):
        """Scrubbing the finished sentence turned `cd '/home/u/my babs'` into
        `cd '~/my babs'` — a quoted tilde does not expand, so the command an agent
        was told to relay failed. The path is scrubbed BEFORE it is quoted now, and
        checked the only way that counts: a shell runs it."""
        fake_home = outside / "home" / "someuser"
        home = _checkout(fake_home / "my babs", _STALE)
        _only(monkeypatch, home, user_home=fake_home)
        text = sc._babs_unavailable_reason(scrub=True)
        assert str(fake_home) not in text and "~/my babs" in text
        where = re.search(r"--dir (.+?)` \(or", text).group(1)
        out = subprocess.run([_BASH, "--noprofile", "--norc", "-c", f"cd {where} && pwd"],
                             capture_output=True, text=True, env={"HOME": str(fake_home),
                                                                  "PATH": "/usr/bin:/bin"})
        assert out.returncode == 0 and out.stdout.strip() == str(home), out.stderr

    def test_scrub_never_renames_a_directory_outside_the_users_home(self, outside, monkeypatch):
        """The log scrubber's catch-all rewrote /home/<another account>/babs to
        ~/babs — a DIFFERENT directory, in text documented as the exact command."""
        monkeypatch.setenv("HOME", str(outside / "home" / "someuser"))
        shared = "/home/labshare/babs"
        shown, quoted = sc._babs_path_forms(shared, scrub=True)
        assert (shown, quoted) == (shared, shared)
        text = sc._babs_outdated_text({"home": shared, "missing": ["bb_learn.py"],
                                       "branch": "main"}, scrub=True)
        assert shared in text and "~/babs" not in text

    def test_the_real_candidate_list_honours_the_override_then_home(self, outside, monkeypatch):
        fake_home = outside / "home"
        _checkout(fake_home / "babs", _STALE)
        override = _checkout(outside / "elsewhere")
        monkeypatch.setenv("HOME", str(fake_home))
        monkeypatch.delenv("BABS_HOME", raising=False)
        monkeypatch.setenv("SPLICECRAFT_BABS_HOME", str(override))
        assert sc._babs_engine_diagnosis() == {
            "state": "ok", "home": override, "missing": [], "branch": "main"}
        monkeypatch.delenv("SPLICECRAFT_BABS_HOME")
        assert sc._babs_engine_diagnosis()["home"] == fake_home / "babs"
        assert sc._babs_engine_diagnosis()["state"] == "outdated"

    @pytest.mark.parametrize("junk", [5, ["a"], {"x": 1}, None, True, "   "])
    def test_a_babs_home_setting_that_is_not_a_path_is_ignored(self, outside, monkeypatch,
                                                              junk):
        """The setting comes from a file a person can edit. A number there raised
        TypeError out of every resolver, i.e. out of the BABS tab."""
        user = outside / "user"
        home = _checkout(user / "babs")
        monkeypatch.setenv("HOME", str(user))
        for var in ("SPLICECRAFT_BABS_HOME", "BABS_HOME"):
            monkeypatch.delenv(var, raising=False)
        real = sc._get_setting
        monkeypatch.setattr(sc, "_get_setting", lambda key, default=None: (
            junk if key == "babs_home" else real(key, default)))
        assert sc._learn_resolve_babs_home() == home
        assert sc._babs_engine_status()["state"] == "ok"

    def test_a_home_that_cannot_be_expanded_is_skipped(self, outside, monkeypatch):
        """`~no-such-user/babs` makes expanduser() raise RuntimeError — which the
        resolvers did not catch, so one mistyped override took the tab down
        instead of falling through to the next place to look."""
        home = _checkout(outside / "babs")
        nobody = outside / "nobody"
        nobody.mkdir()
        _only(monkeypatch, "~no-such-user-zzz/babs", home, user_home=nobody)
        assert sc._learn_resolve_babs_home() == home
        assert sc._babs_engine_diagnosis()["state"] == "ok"
        assert sc._babs_engine_status()["home"] == str(home)

    def test_a_checkout_inside_the_data_dir_is_still_refused(self, outside, monkeypatch):
        """The one place a migrate archive can put files (audit 2026-10-23) — the
        new diagnosis must not become a way around `_babs_home_allowed`."""
        inside = _checkout(pathlib.Path(sc._state._DATA_DIR) / "plugins" / "babs")
        _only(monkeypatch, inside, user_home=outside)
        assert sc._babs_engine_diagnosis()["state"] == "missing"
        assert sc._learn_resolve_babs_home() is None

    def test_both_tabs_resolve_the_same_checkout_when_one_is_current(self, outside, monkeypatch):
        """They keyed on different files, so an old checkout listed first sent the
        Paper scraper's papers to a corpus that recall never reads."""
        stale = _checkout(outside / "old", _STALE)
        current = _checkout(outside / "new")
        _only(monkeypatch, stale, current)
        assert sc._learn_resolve_babs_home() == current
        assert sc.BabsScreen._resolve_babs_home(None) == current     # type: ignore[arg-type]
        _only(monkeypatch, stale)
        assert sc.BabsScreen._resolve_babs_home(None) == stale       # type: ignore[arg-type]


class TestScrapeChain:
    def test_all_three_steps_on_a_current_checkout(self):
        chain = sc._babs_scrape_chain("/b/venv/bin/python", "rose callus", {"search_oa": True})
        assert chain == ("/b/venv/bin/python bb_snowball.py --search 'rose callus' ; "
                         "/b/venv/bin/python bb_ingest.py --search 'rose callus' ; "
                         "/b/venv/bin/python bb_index.py")

    def test_a_stale_checkout_skips_the_step_and_says_so_in_the_log(self):
        """It used to die on "unrecognized arguments: --search" in a log nobody was
        reading, having looked like it searched every source."""
        chain = sc._babs_scrape_chain("py", "biolistics", {"search_oa": False})
        assert "bb_ingest.py --search biolistics" not in chain
        assert "bb_snowball.py --search biolistics" in chain and chain.endswith("py bb_index.py")
        assert "echo " in chain and "babs-setup --update" in chain

    @needs_bash
    def test_the_skip_line_survives_a_real_shell(self, tmp_path):
        """The note has backticks and parentheses in it; quoted wrong, bash would
        RUN them."""
        chain = sc._babs_scrape_chain("true", "x", {"search_oa": False})
        assert _BASH is not None
        r = subprocess.run([_BASH, "-c", chain], capture_output=True, text=True, cwd=tmp_path,
                           env={"PATH": "/usr/bin:/bin"}, timeout=30)
        assert r.returncode == 0 and r.stderr == ""
        assert "skipped the OpenAlex / CORE / CGSpace / DOAJ search" in r.stdout
        assert "`bb_ingest.py --search`" in r.stdout

    @needs_bash
    def test_a_hostile_topic_cannot_break_out(self, tmp_path):
        topic = "x'; touch PWNED; echo '$(touch PWNED2)`touch PWNED3`"
        chain = sc._babs_scrape_chain("echo", topic, {"search_oa": True})
        assert _BASH is not None
        subprocess.run([_BASH, "-c", chain], capture_output=True, cwd=tmp_path,
                       env={"PATH": "/usr/bin:/bin"}, timeout=30)
        assert list(tmp_path.iterdir()) == []


def _plain(markup: str) -> str:
    from rich.text import Text
    return Text.from_markup(markup).plain


class TestNotes:
    def test_a_missing_checkout(self):
        text = _plain(sc._babs_engine_note_markup({"state": "missing", "home": None}))
        assert "not found" in text and "splicecraft babs-setup" in text

    def test_an_outdated_checkout_is_not_reported_as_missing(self, outside, monkeypatch):
        home = _checkout(outside / "babs", _STALE, branch="feat/x")
        _only(monkeypatch, home)
        text = _plain(sc._babs_engine_note_markup(sc._babs_engine_status(), update=False))
        assert f"Babs home: {home}" in text
        assert "This checkout is on branch 'feat/x' and lacks what this SpliceCraft runs" in text
        assert "not found" not in text and "Clone" not in text
        assert "bb_learn.py" in text and "git checkout main" in text
        # The path is on the line above; the SENTENCE under it must not repeat it. It
        # is in the two commands, though — a `babs-setup` without `--dir` acts on
        # whatever the pasting shell's environment points at, not on this checkout.
        assert text.count(str(home)) == 3, text   # "Babs home:", `cd …`, `--dir …`
        assert f"splicecraft babs-setup --dir {home}" in text
        (home / ".git" / "HEAD").write_text("ref: refs/heads/main\n", encoding="utf-8")
        text = _plain(sc._babs_engine_note_markup(sc._babs_engine_status(), update=False))
        assert "This checkout is out of date" in text and "babs-setup --update" in text

    def test_says_what_jobs_will_run_on(self, tmp_path, monkeypatch):
        home = _checkout(tmp_path / "babs", env=_BRIDGE_ENV)
        for k in ("BABS_CHAT_MODEL", "BABS_EMBED_MODEL", "OLLAMA_HOST"):
            monkeypatch.delenv(k, raising=False)
        text = _plain(sc._babs_engine_note_markup(sc._babs_engine_status(home)))
        assert ("Jobs run on: chat hf.co/example/Big-Model-GGUF:Q4_K_M · embed mxbai-embed-large · "
                "Ollama http://127.0.0.1:11435 (babs.local.env)") in text

    def test_a_checkout_that_was_never_bootstrapped_says_so(self, tmp_path):
        """With no venv a job starts with SpliceCraft's own Python and dies on the
        first babs import — in a log."""
        home = _checkout(tmp_path / "babs")
        assert "no venv yet" in _plain(sc._babs_engine_note_markup(sc._babs_engine_status(home)))
        (home / "venv" / "bin").mkdir(parents=True)
        (home / "venv" / "bin" / "python").write_text("")
        assert "no venv" not in _plain(sc._babs_engine_note_markup(sc._babs_engine_status(home)))

    def test_unapplied_env_lines_are_shown(self, tmp_path):
        home = _checkout(tmp_path / "babs", env='BABS_CHAT_MODEL="$(pick-a-model)"\n')
        text = _plain(sc._babs_engine_note_markup(sc._babs_engine_status(home)))
        assert "1 line of babs.local.env not applied" in text and "BABS_CHAT_MODEL" in text
        assert "pick-a-model" not in text

    def test_markup_in_a_branch_or_model_name_is_inert(self, tmp_path):
        home = _checkout(tmp_path / "babs", _STALE, branch="[red]x[/red]",
                         env="BABS_CHAT_MODEL='[b]bold[/b]'\n")
        text = _plain(sc._babs_engine_note_markup(sc._babs_engine_status(home)))
        assert "[red]x[/red]" in text and "[b]bold[/b]" in text

    def test_a_file_that_cannot_be_read_at_all_is_not_one_line_not_applied(self, tmp_path):
        """Not text, unreadable, too large: then NOTHING in it is in effect."""
        home = _checkout(tmp_path / "babs")
        (home / _ENV_FILE).write_bytes(b'BABS_CHAT_MODEL="caf\xe9"\n')
        text = _plain(sc._babs_engine_note_markup(sc._babs_engine_status(home)))
        assert "babs.local.env is not valid UTF-8" in text
        assert "None of its settings are in effect" in text
        assert "line of babs.local.env" not in text and "lines of babs.local.env" not in text

    async def test_the_tabs_show_it(self, outside, monkeypatch):
        """Through the real screen: a stale checkout disables Learn with the reason,
        keeps the Paper scraper usable and says what a search will NOT cover."""
        from textual.widgets import Button, Static
        home = _checkout(outside / "babs", _STALE, branch="feat/side-work",
                         env='export BABS_CHAT_MODEL="dolphin3:latest"\n')
        _only(monkeypatch, home)
        monkeypatch.setattr(B, "list_installed", lambda **k: [])
        monkeypatch.setattr(B, "show", lambda *a, **k: {})        # no live call to an Ollama
        app = sc.PlasmidApp()
        async with app.run_test(size=_TERM) as pilot:
            await pilot.pause()
            await pilot.pause()
            app.action_open_babs()
            await pilot.pause()
            await pilot.pause()
            scr = app.screen
            learn = str(scr.query_one("#babs-learn-note", Static).render())
            scrape = str(scr.query_one("#babs-scrape-note", Static).render())
            assert "lacks what this SpliceCraft runs" in learn and "feat/side-work" in learn
            assert "not found" not in learn and "Clone" not in learn
            assert scr.query_one("#babs-learn-go", Button).disabled is True
            assert "Europe PMC only" in scrape and "dolphin3:latest" in scrape
            assert scr.query_one("#babs-scrape-go", Button).disabled is False
            spawns = _Spawns(monkeypatch)
            scr._launch_scrape("biolistics")
            chain = spawns.calls[0][0][2]
            assert "bb_ingest.py --search biolistics" not in chain
            assert "bb_snowball.py --search biolistics" in chain and "skipped" in chain
            assert spawns.env["BABS_CHAT_MODEL"] == "dolphin3:latest"

    async def test_a_checkout_that_cannot_search_at_all_launches_nothing(self, outside,
                                                                         monkeypatch):
        """bb_snowball.py existed for a while before it grew `--search`. Against that
        vintage every step of the chain dies on argparse, in a log nobody reads."""
        from textual.widgets import Button, Static
        home = _checkout(outside / "babs",
                         dict(_STALE, **{"bb_snowball.py": "# the citation crawl only\n"}))
        _only(monkeypatch, home)
        monkeypatch.setattr(B, "list_installed", lambda **k: [])
        monkeypatch.setattr(B, "show", lambda *a, **k: {})        # no live call to an Ollama
        app = sc.PlasmidApp()
        async with app.run_test(size=_TERM) as pilot:
            await pilot.pause()
            await pilot.pause()
            app.action_open_babs()
            await pilot.pause()
            await pilot.pause()
            scr = app.screen
            assert scr.query_one("#babs-scrape-go", Button).disabled is True
            scrape = str(scr.query_one("#babs-scrape-note", Static).render())
            assert "can't be run from here" in scrape and "Europe PMC only" not in scrape
            spawns = _Spawns(monkeypatch)
            scr._launch_scrape("biolistics")       # Enter in the box still gets here
            assert spawns.calls == [], "started a chain whose every step fails"


# ══════════════════════════════════════════════════════════════════════════════
# 4. Is the corpus still growing?
# ══════════════════════════════════════════════════════════════════════════════
_NOW = datetime(2026, 12, 20, 12, 0, tzinfo=timezone.utc)


def _health(home: pathlib.Path, **fields):
    kb = home / "knowledge_base"
    kb.mkdir(parents=True, exist_ok=True)
    (kb / "health.json").write_text(json.dumps(fields), encoding="utf-8")


def _stamp(**ago) -> str:
    return (_NOW - timedelta(**ago)).strftime("%Y-%m-%dT%H:%M:%SZ")


def _timer(cfg: pathlib.Path, *, installed=True, enabled=True) -> str:
    unit = cfg / "systemd" / "user"
    unit.mkdir(parents=True, exist_ok=True)
    if installed:
        (unit / _TIMER).write_text("[Timer]\n", encoding="utf-8")
    if enabled:
        (unit / "timers.target.wants").mkdir(exist_ok=True)
        os.symlink(unit / _TIMER, unit / "timers.target.wants" / _TIMER)
    return str(cfg)


class TestUpdateState:
    def test_a_healthy_corpus(self, tmp_path):
        _health(tmp_path, update_status="ok", last_update_finish=_stamp(hours=9),
                last_update_start=_stamp(hours=9, minutes=12), crawl_accepted=8)
        st = B.engine_update_state(tmp_path, now=_NOW, config_home=str(tmp_path / "cfg"))
        assert st["status"] == "ok" and st["stale"] is False and st["accepted"] == 8
        assert st["age_days"] == pytest.approx(0.38, abs=0.01)

    def test_the_sixty_one_day_stall(self, tmp_path):
        _health(tmp_path, update_status="ok", last_update_finish=_stamp(days=61))
        st = B.engine_update_state(tmp_path, now=_NOW, config_home=str(tmp_path / "cfg"))
        assert st["stale"] is True and int(st["age_days"]) == 61

    def test_the_threshold_is_babs_own(self, tmp_path):
        _health(tmp_path, update_status="ok", last_update_finish=_stamp(days=2, minutes=-5))
        assert B.engine_update_state(tmp_path, now=_NOW)["stale"] is False
        _health(tmp_path, update_status="ok", last_update_finish=_stamp(days=2, minutes=5))
        assert B.engine_update_state(tmp_path, now=_NOW)["stale"] is True

    def test_a_naive_clock_does_not_raise(self, tmp_path):
        _health(tmp_path, update_status="ok", last_update_finish=_stamp(hours=1))
        st = B.engine_update_state(tmp_path, now=datetime(2026, 12, 20, 12, 0))
        assert st["status"] == "ok" and isinstance(st["age_days"], float)

    def test_never_updated_is_not_stale(self, tmp_path):
        """A corpus that has not started is not one that has stopped."""
        st = B.engine_update_state(tmp_path, now=_NOW)
        assert st["status"] is None and st["last_finish"] is None and st["stale"] is False

    def test_failed_and_hung(self, tmp_path):
        _health(tmp_path, update_status="failed", last_update_fail=_stamp(hours=3),
                last_update_finish=_stamp(days=1))
        assert B.engine_update_state(tmp_path, now=_NOW)["status"] == "failed"
        _health(tmp_path, update_status="running", last_update_start=_stamp(minutes=20))
        assert B.engine_update_state(tmp_path, now=_NOW)["hung"] is False
        _health(tmp_path, update_status="running", last_update_start=_stamp(hours=4))
        assert B.engine_update_state(tmp_path, now=_NOW)["hung"] is True

    @pytest.mark.parametrize("blob", [
        "", "not json", "[]", "null", '"text"', '{"update_status": 7, "crawl_accepted": "many",'
        ' "last_update_finish": "yesterday", "last_update_start": {}}',
        '{"crawl_accepted": true, "update_status": "weird"}',
    ])
    def test_a_garbled_health_file_never_raises(self, tmp_path, blob):
        (tmp_path / "knowledge_base").mkdir()
        (tmp_path / "knowledge_base" / "health.json").write_text(blob, encoding="utf-8")
        st = B.engine_update_state(tmp_path, now=_NOW)
        assert st["status"] is None and st["accepted"] is None and st["stale"] is False

    @pytest.mark.skipif(not sys.platform.startswith("linux"), reason="systemd user units")
    def test_a_health_file_nested_absurdly_deep_never_raises(self, tmp_path):
        """json raises RecursionError (not ValueError) on thousands of nested
        brackets, and the tab repaints this line on every switch."""
        home = _checkout(tmp_path)
        (home / "knowledge_base").mkdir()
        (home / "knowledge_base" / "health.json").write_text(
            "[" * 200_000 + "]" * 200_000, encoding="utf-8")
        got = B.engine_update_state(home, now=_NOW, config_home=str(tmp_path / "cfg"))
        assert got["status"] is None and got["last_finish"] is None

    def test_timer_state_is_read_from_the_unit_files(self, tmp_path):
        assert B.engine_timer_state(str(tmp_path / "none")) == "not-installed"
        assert B.engine_timer_state(_timer(tmp_path / "on")) == "enabled"
        assert B.engine_timer_state(_timer(tmp_path / "off", enabled=False)) == "disabled"

    def test_timer_state_is_unknown_without_systemd(self, tmp_path, monkeypatch):
        monkeypatch.setattr(B.sys, "platform", "darwin")
        assert B.engine_timer_state(str(tmp_path)) == "unknown"

    def test_status_reads_files_only(self, tmp_path, monkeypatch):
        """It repaints on every tab switch: no fork, no socket."""
        home = _checkout(tmp_path / "babs", env=_BRIDGE_ENV)
        _health(home, update_status="ok", last_update_finish=_stamp(hours=1))

        def boom(*a, **k):
            raise AssertionError("the status read started a process")
        monkeypatch.setattr(subprocess, "Popen", boom)
        monkeypatch.setattr(subprocess, "run", boom)
        monkeypatch.setattr(subprocess, "call", boom)
        status = sc._babs_engine_status(home)
        assert status["state"] == "ok" and status["update"]["status"] == "ok"
        sc._babs_engine_note_markup(status)


class TestUpdateLine:
    @pytest.fixture(autouse=True)
    def _utc_wall_clock(self):
        """These tests assert on a LOCAL date, so pin the zone: a developer in
        Honolulu or Auckland would otherwise see the day before or after. Restored
        by hand and re-read, because putting the variable back does not by itself
        move the C library's idea of the zone."""
        import time as _t
        if not hasattr(_t, "tzset"):
            yield
            return
        original = os.environ.get("TZ")
        os.environ["TZ"] = "UTC"
        _t.tzset()
        try:
            yield
        finally:
            if original is None:
                os.environ.pop("TZ", None)
            else:
                os.environ["TZ"] = original
            _t.tzset()

    @staticmethod
    def _line(**update) -> str:
        base = {"status": "ok", "last_start": None, "last_finish": None, "last_fail": None,
                "accepted": None, "age_days": None, "stale": False, "hung": False,
                "timer": "enabled"}
        base.update(update)
        return _plain(sc._babs_update_markup(base))

    def test_healthy(self):
        line = self._line(last_finish="2026-12-20T12:00:21+00:00", accepted=8, age_days=0.4)
        assert line.startswith("Corpus update: last ran DEC 20 2026 ")
        assert "kept 8 new papers" in line and "nightly timer on" in line
        assert "kept 1 new paper " in self._line(
            last_finish="2026-12-20T12:00:21+00:00", accepted=1) + " "

    def test_times_are_shown_in_the_local_zone(self):
        import time as _t
        if not hasattr(_t, "tzset"):
            pytest.skip("no tzset on this platform")
        # Restored BY HAND, then tzset() again: monkeypatch would put the variable
        # back at teardown but nothing would re-read it, leaving every later test
        # in this worker on New York time whenever TZ had been set to start with.
        original = os.environ.get("TZ")
        os.environ["TZ"] = "America/New_York"
        _t.tzset()
        try:
            assert "DEC 20 2026 03:33" in self._line(last_finish="2026-12-20T08:33:21+00:00")
        finally:
            if original is None:
                os.environ.pop("TZ", None)
            else:
                os.environ["TZ"] = original
            _t.tzset()

    def test_stalled_with_the_timer_off_names_the_fix(self):
        line = self._line(last_finish="2026-10-20T12:00:00+00:00", age_days=61.2,
                          stale=True, timer="disabled")
        assert "No corpus update in 61 days" in line and "OCT 20 2026" in line
        assert "systemctl --user enable --now babs-update.timer" in line

    def test_stalled_for_other_reasons(self):
        for timer, expect in (("not-installed", "splicecraft babs-setup"),
                              ("enabled", "update.log"), ("unknown", "README")):
            line = self._line(last_finish="2026-12-01T07:40:00+00:00", age_days=19.0,
                              stale=True, timer=timer)
            assert "No corpus update in 19 days" in line and expect in line, (timer, line)
        assert "in 1 day " in self._line(last_finish="2026-12-18T07:40:00+00:00",
                                        age_days=1.9, stale=True) + " "

    def test_a_schedule_that_cannot_be_seen_is_not_called_absent(self):
        """Off Linux the answer is "unknown": a cron or launchd job is invisible from
        here, and "nothing schedules it" would be a guess stated as a fact."""
        line = self._line(last_finish="2026-12-01T07:40:00+00:00", age_days=19.0,
                          stale=True, timer="unknown")
        assert "can't see what schedules it" in line and "Nothing schedules" not in line

    def test_failed_running_hung_never(self):
        assert "FAILED" in self._line(status="failed", last_fail="2026-12-20T08:00:00+00:00")
        assert "running now" in self._line(status="running",
                                           last_start="2026-12-20T08:00:00+00:00")
        assert "hung" in self._line(status="running", hung=True,
                                    last_start="2026-12-20T02:00:00+00:00")
        assert "first run is due" in self._line(status=None)
        never = self._line(status=None, timer="disabled")
        assert "never been updated" in never and "systemctl --user enable" in never

    def test_a_fresh_corpus_with_the_timer_off_still_warns(self):
        assert "nightly timer is OFF" in self._line(
            last_finish="2026-12-20T08:33:21+00:00", timer="disabled")


class TestStatusEndpoint:
    @staticmethod
    def _call():
        out = sc._state._AGENT_HANDLERS["babs-status"][0](None, {})
        assert isinstance(out, dict), "babs-status must answer 200 in every state"
        json.dumps(out)
        return out

    def test_registered_read_only(self):
        assert sc._state._AGENT_HANDLERS["babs-status"][1] is False

    def test_ingest_url_does_not_leak_the_home_directory(self, outside, monkeypatch):
        """Its error relays the engine's reason, which now names the checkout."""
        fake_home = outside / "home" / "someuser"
        home = _checkout(fake_home / "babs", _STALE)
        _only(monkeypatch, home, user_home=fake_home)
        monkeypatch.setattr(sc, "_get_setting",
                            lambda k, d=None: True if k == "allow_online_lookups" else d)
        out, status = sc._state._AGENT_HANDLERS["ingest-url"][0](
            None, {"url": "https://example.org/page"})
        assert status == 400 and "out of date" in out["error"]
        assert str(fake_home) not in out["error"] and "~/babs" in out["error"]

    def test_missing(self, outside, monkeypatch):
        _only(monkeypatch, outside / "nowhere" / "babs")
        out = self._call()
        assert out["state"] == "missing" and out["home"] is None and "babs-setup" in out["hint"]
        assert out["ready"] is False
        # The same keys as every other state, so a client need not special-case it.
        assert out["capabilities"] == {key: False for key, *_ in B.ENGINE_REQUIREMENTS}
        assert out["config"] is None and out["update"] is None

    def test_every_state_has_the_same_keys(self, outside, monkeypatch):
        _only(monkeypatch, outside / "nowhere" / "babs")
        missing = set(self._call())
        home = _checkout(outside / "babs", _STALE)
        _only(monkeypatch, home)
        outdated = set(self._call())
        _checkout(home)
        ok = set(self._call())
        assert missing == outdated and ok == outdated - {"hint"}

    def test_outdated(self, outside, monkeypatch):
        fake_home = outside / "home" / "someuser"
        home = _checkout(fake_home / "babs", _STALE, branch="feat/x")
        _only(monkeypatch, home, user_home=fake_home)
        out = self._call()
        assert out["state"] == "outdated" and out["missing"] == _STALE_LACKS
        assert out["branch"] == "feat/x" and out["default_branch"] == "main"
        assert out["home"] == "~/babs" and str(fake_home) not in json.dumps(out)
        assert out["capabilities"]["search"] is True and out["capabilities"]["learn"] is False
        assert out["ready"] is False

    def test_ok(self, engine):
        _health(engine, update_status="ok", last_update_finish=_stamp(hours=2), crawl_accepted=3)
        out = self._call()
        assert out["state"] == "ok" and out["missing"] == [] and "hint" not in out
        assert out["venv"] is False and out["ready"] is False, "never bootstrapped"
        (engine / "venv" / "bin").mkdir(parents=True)
        (engine / "venv" / "bin" / "python").write_text("")
        out = self._call()
        assert out["venv"] is True and out["ready"] is True
        assert out["config"]["chat_model"] == "hf.co/example/Big-Model-GGUF:Q4_K_M"
        assert out["config"]["sources"]["chat_model"] == "babs.local.env"
        assert out["update"]["status"] == "ok" and out["update"]["accepted"] == 3

    # Real history: bb_learn.py and bb_memory.py arrived together; `rag_bot.py
    # --retrieve` and `bb_websearch.py --ingest-url` arrived eight weeks later.
    _BETWEEN = dict(_FULL, **{"rag_bot.py": 'ap.add_argument("--ask", type=str)\n',
                              "bb_websearch.py": "ap.add_argument('--query')\n"})

    def test_a_checkout_from_between_two_engine_releases(self, outside, monkeypatch):
        """It has bb_learn.py, so the resolver takes it — and recall then failed INSIDE
        the engine with a generic "recall failed" while babs-status, asked about the
        same checkout, said exactly what it lacked. Each endpoint is gated on what IT
        needs: recall and page-ingest are refused with the reason, memory still works."""
        home = _checkout(outside / "babs", self._BETWEEN)
        _only(monkeypatch, home)
        monkeypatch.setattr(sc, "_get_setting",
                            lambda k, d=None: True if k == "allow_online_lookups" else d)
        status = self._call()
        assert status["state"] == "outdated"
        assert status["missing"] == ["rag_bot.py --retrieve", "bb_websearch.py --ingest-url"]
        spawns = _Spawns(monkeypatch, stdout="")
        for name, body in (("recall-knowledge", {"query": "q"}),
                           ("recall-knowledge", {"query": "q", "packs": ["learn_nope"]}),
                           ("ingest-url", {"url": "https://example.org/page"})):
            out, code = sc._state._AGENT_HANDLERS[name][0](None, body)
            assert code == 400 and "out of date" in out["error"], (name, out)
            assert "babs-status" in out["error"] and "unknown pack" not in out["error"]
        assert spawns.calls == [], "started an engine script that cannot do what was asked"
        # In-app paths say why too, instead of launching.
        assert "out of date" in sc._babs_recall("q")["errors"][0]
        assert "out of date" in sc._babs_ingest_url("https://example.org/page")["reason"]
        assert spawns.calls == []
        # What the checkout CAN do is not withheld.
        out = sc._state._AGENT_HANDLERS["memory-list"][0](None, {})
        assert isinstance(out, dict) and out["count"] == 0 and len(spawns.calls) == 1

    def test_learn_start_without_a_venv_says_so(self, engine, monkeypatch):
        """`ready: false` was advisory only: the launch answered a bare "ok" for a
        session started with SpliceCraft's own Python."""
        monkeypatch.setattr(sc, "_get_setting",
                            lambda k, d=None: True if k == "allow_online_lookups" else d)
        _Spawns(monkeypatch)
        out = sc._state._AGENT_HANDLERS["learn-start"][0](None, {"topic": "biolistics"})
        assert out["ok"] is True and "no venv" in out["warning"]
        (engine / "venv" / "bin").mkdir(parents=True)
        (engine / "venv" / "bin" / "python").write_text("")
        out = sc._state._AGENT_HANDLERS["learn-start"][0](None, {"topic": "gene gun"})
        assert out["ok"] is True and "warning" not in out

    def test_a_stale_checkout_listed_first_is_named_not_silently_skipped(self, outside,
                                                                         monkeypatch):
        """$SPLICECRAFT_BABS_HOME names A, A is out of date, ~/babs is current: the
        app used ~/babs and never mentioned A — the user's own setting looked ignored,
        and `babs-setup` (which targets A) then disagreed with the tab."""
        fake_home = outside / "home" / "someuser"
        stale = _checkout(fake_home / "old" / "babs", _STALE)
        current = _checkout(fake_home / "babs")
        _only(monkeypatch, stale, user_home=fake_home)
        out = self._call()
        assert out["state"] == "ok" and out["home"] == "~/babs"
        assert out["passed_over"] == {"home": "~/old/babs", "missing": _STALE_LACKS}
        note = _plain(sc._babs_engine_note_markup(sc._babs_engine_status()))
        assert f"Not using {stale}" in note and "listed first" in note and str(current) in note
        # Nothing is passed over when the first one listed is the one in use.
        _only(monkeypatch, current, user_home=fake_home)
        assert self._call()["passed_over"] is None

    def test_the_hint_is_a_command_for_this_checkout(self, outside, monkeypatch):
        fake_home = outside / "home" / "someuser"
        home = _checkout(fake_home / "work" / "babs", _STALE)
        _only(monkeypatch, home, user_home=fake_home)
        out = self._call()
        assert out["home"] == "~/work/babs"
        assert "splicecraft babs-setup --update --dir ~/work/babs" in out["hint"]
        assert str(fake_home) not in json.dumps(out)

    @pytest.mark.parametrize("name, body", [
        ("learn-list", {}), ("learn-status", {"slug": "learn_x"}),
        ("learn-results", {"slug": "learn_x"}), ("memory-list", {}),
        ("memory-forget", {"slug": "s"}), ("remember-fact", {"fact": "f"}),
        ("recall-knowledge", {"query": "q"}), ("index-library", {}),
    ])
    def test_the_other_endpoints_say_which_it_is(self, outside, monkeypatch, name, body):
        home = _checkout(outside / "babs", _STALE)
        _only(monkeypatch, home)
        out, status = sc._state._AGENT_HANDLERS[name][0](None, body)
        assert status == 400
        assert "out of date" in out["error"] and "babs-status" in out["error"]
        _only(monkeypatch, outside / "nowhere" / "babs")
        out, status = sc._state._AGENT_HANDLERS[name][0](None, body)
        assert status == 400 and "not found" in out["error"]


# ══════════════════════════════════════════════════════════════════════════════
# 5. `splicecraft babs-setup`
# ══════════════════════════════════════════════════════════════════════════════
# A stand-in bootstrap.sh that treats babs.local.env exactly as the real one
# does: the model comes from the ENVIRONMENT (else a default) and the file is
# rewritten from scratch with only those lines.
_FAKE_BOOTSTRAP = r'''#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
CHAT_MODEL="${BABS_CHAT_MODEL:-qwen2.5:7b}"
EMBED_MODEL="${BABS_EMBED_MODEL:-nomic-embed-text}"
printf '%s\n' "${OLLAMA_HOST:-unset}" > bootstrap-saw-host.txt
mkdir -p venv/bin && : > venv/bin/python
{
  echo "# Babs per-machine model config — written by bootstrap.sh."
  echo "BABS_CHAT_MODEL=\"$CHAT_MODEL\""
  echo "BABS_EMBED_MODEL=\"$EMBED_MODEL\""
  echo "export BABS_CHAT_MODEL BABS_EMBED_MODEL"
} > babs.local.env
exit "${FAKE_BOOTSTRAP_EXIT:-0}"
'''


def _setup(args, capsys):
    rc = sc._run_babs_setup_subcommand(list(args))
    cap = capsys.readouterr()
    return rc, cap.out, cap.err


def _sourced(home: pathlib.Path) -> "dict[str, str]":
    """What a real shell exports after sourcing the checkout's env file."""
    assert _BASH is not None
    out = subprocess.run(
        [_BASH, "--noprofile", "--norc", "-c",
         '. ./babs.local.env && env -0'], cwd=home, capture_output=True, timeout=30,
        env={"PATH": "/usr/bin:/bin"})
    assert out.returncode == 0, out.stderr
    return dict(item.split("=", 1) for item in out.stdout.decode().split("\0") if "=" in item)


@needs_git
class TestBabsSetup:
    @pytest.fixture(autouse=True)
    def _clean_env(self, monkeypatch, outside):
        """Every checkout here lives under `outside`, which is also made $HOME — so
        `outside / "babs"` IS ~/babs, the place the BABS tab looks. Two reasons: the
        usual tmp_path is the sandboxed data dir, where SpliceCraft rightly refuses to
        use an engine (so setup there can never end in "Babs ready"); and no test may
        see the developer's own ~/babs or systemd units."""
        for k in ("BABS_CHAT_MODEL", "BABS_EMBED_MODEL", "OLLAMA_HOST", "BABS_HOME",
                  "SPLICECRAFT_BABS_HOME", "FAKE_BOOTSTRAP_EXIT", "BABS_ANSWER_NUM_CTX",
                  "BABS_AGENT_NUM_CTX", "BABS_PACK", "XDG_CONFIG_HOME"):
            monkeypatch.delenv(k, raising=False)
        monkeypatch.setenv("HOME", str(outside))
        # Nor the machine's git configuration: merge.autoStash, core.autocrlf,
        # protocol.file.allow or a reftable default each changed what these tests saw.
        monkeypatch.setenv("GIT_CONFIG_NOSYSTEM", "1")
        monkeypatch.setenv("GIT_CONFIG_GLOBAL", os.devnull)
        # Nor reach for the network: the Ollama pre-flight has its own tests below, and
        # everywhere else it would make a result depend on what happens to be listening
        # on this machine.
        # (raising=False: on the code as it was before the pre-flight existed there is
        # nothing to stand in for, and the tests must still fail THERE for their own
        # reasons, not for this fixture's.)
        monkeypatch.setattr(sc, "_babs_setup_ollama_listening", lambda host: None,
                            raising=False)

    def test_a_stale_checkout_is_reported_not_bootstrapped(self, outside, capsys):
        """It used to run a bootstrap as old as the checkout and print "Babs ready"
        while the Learn tab said the repo was not found."""
        home = _checkout(outside / "babs", _STALE)
        (home / "bootstrap.sh").write_text("#!/bin/sh\ntouch RAN\n", encoding="utf-8")
        rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 1 and "Babs ready" not in out
        assert "out of date" in err and "bb_learn.py" in err and "babs-setup --update" in err
        assert not (home / "RAN").exists()

    def test_update_never_switches_a_side_branch(self, outside, capsys, monkeypatch):
        home = _checkout(outside / "babs", _STALE, branch="feat/side-work")
        ran = []
        real_call = subprocess.call
        monkeypatch.setattr(subprocess, "call",
                            lambda argv, **kw: ran.append(list(argv)) or real_call(argv, **kw))
        rc, out, err = _setup(["--dir", str(home), "--update"], capsys)
        assert rc == 1 and ran == [], f"git was run against a side branch: {ran}"
        assert "feat/side-work" in err and "git checkout main" in err
        assert (home / ".git" / "HEAD").read_text().strip().endswith("feat/side-work")

    def test_update_fast_forwards_a_real_checkout(self, outside, capsys):
        """End to end against real git: an upstream that gained the scripts, a
        clone that predates them, and `--update` bringing it current."""
        upstream = outside / "upstream"
        git = ["git", "-c", "user.name=t", "-c", "user.email=t@example.org",
               "-c", "init.defaultBranch=main", "-c", "commit.gpgsign=false"]
        _checkout(upstream, _STALE, branch=None)
        subprocess.run(git + ["init", "-q", "-b", "main"], cwd=upstream, check=True)
        subprocess.run(git + ["add", "-A"], cwd=upstream, check=True)
        subprocess.run(git + ["commit", "-q", "-m", "old"], cwd=upstream, check=True)
        home = outside / "babs"
        subprocess.run(git + ["clone", "-q", str(upstream), str(home)], check=True)
        assert B.engine_missing(home) == _STALE_LACKS
        _checkout(upstream, _FULL, branch=None)
        subprocess.run(git + ["add", "-A"], cwd=upstream, check=True)
        subprocess.run(git + ["commit", "-q", "-m", "new"], cwd=upstream, check=True)

        rc, out, err = _setup(["--dir", str(home), "--no-bootstrap"], capsys)
        assert rc == 1 and "out of date" in err, "without --update the code is left alone"
        assert B.engine_missing(home) == _STALE_LACKS

        rc, out, err = _setup(["--dir", str(home), "--update", "--no-bootstrap"], capsys)
        assert rc == 0, err
        assert B.engine_missing(home) == []
        # Current, but nobody has bootstrapped it: "ready" would be a lie.
        assert "Babs ready" not in out and "no venv yet" in out

    def test_an_up_to_date_checkout_that_still_lacks_scripts_is_not_told_to_update(
            self, outside, capsys):
        """`--update` succeeded and something is STILL missing: the checkout is as new
        as its remote, so SpliceCraft is the older side. "Run babs-setup --update"
        would send the user round in a circle."""
        upstream = outside / "upstream"
        git = ["git", "-c", "user.name=t", "-c", "user.email=t@example.org",
               "-c", "commit.gpgsign=false"]
        _checkout(upstream, _STALE, branch=None)
        subprocess.run(git + ["init", "-q", "-b", "main"], cwd=upstream, check=True)
        subprocess.run(git + ["add", "-A"], cwd=upstream, check=True)
        subprocess.run(git + ["commit", "-q", "-m", "x"], cwd=upstream, check=True)
        home = outside / "babs"
        subprocess.run(git + ["clone", "-q", str(upstream), str(home)], check=True)
        rc, out, err = _setup(["--dir", str(home), "--update", "--no-bootstrap"], capsys)
        assert rc == 1 and "splicecraft update" in err
        assert "babs-setup --update" not in err and "out of date" not in err

    def test_update_refuses_to_clobber_local_edits(self, outside, capsys):
        upstream = outside / "upstream"
        git = ["git", "-c", "user.name=t", "-c", "user.email=t@example.org",
               "-c", "commit.gpgsign=false"]
        _checkout(upstream, _STALE, branch=None)
        subprocess.run(git + ["init", "-q", "-b", "main"], cwd=upstream, check=True)
        subprocess.run(git + ["add", "-A"], cwd=upstream, check=True)
        subprocess.run(git + ["commit", "-q", "-m", "old"], cwd=upstream, check=True)
        home = outside / "babs"
        subprocess.run(git + ["clone", "-q", str(upstream), str(home)], check=True)
        (home / "bb_ingest.py").write_text("# my work in progress\n", encoding="utf-8")
        _checkout(upstream, _FULL, branch=None)
        subprocess.run(git + ["add", "-A"], cwd=upstream, check=True)
        subprocess.run(git + ["commit", "-q", "-m", "new"], cwd=upstream, check=True)
        rc, out, err = _setup(["--dir", str(home), "--update", "--no-bootstrap"], capsys)
        assert rc == 1 and "Nothing was changed" in err
        assert (home / "bb_ingest.py").read_text() == "# my work in progress\n"

    def test_update_never_autostashes_even_when_git_is_told_to(self, outside, capsys):
        """`--update` promises never to stash. With merge.autoStash in the user's git
        config a plain `git pull --ff-only` stashes local edits, fast-forwards,
        re-applies the stash — and exits 0 with conflict markers in the engine's
        scripts, which babs-setup then called "Babs ready"."""
        upstream = outside / "upstream"
        git = ["git", "-c", "user.name=t", "-c", "user.email=t@example.org",
               "-c", "commit.gpgsign=false"]
        _checkout(upstream, _STALE, branch=None)
        subprocess.run(git + ["init", "-q", "-b", "main"], cwd=upstream, check=True)
        subprocess.run(git + ["add", "-A"], cwd=upstream, check=True)
        subprocess.run(git + ["commit", "-q", "-m", "old"], cwd=upstream, check=True)
        home = outside / "babs"
        subprocess.run(git + ["clone", "-q", str(upstream), str(home)], check=True)
        for key in ("merge.autoStash", "rebase.autoStash"):
            subprocess.run(["git", "-C", str(home), "config", key, "true"], check=True)
        (home / "bb_ingest.py").write_text("# my work in progress\n", encoding="utf-8")
        _checkout(upstream, _FULL, branch=None)
        subprocess.run(git + ["add", "-A"], cwd=upstream, check=True)
        subprocess.run(git + ["commit", "-q", "-m", "new"], cwd=upstream, check=True)
        rc, out, err = _setup(["--dir", str(home), "--update", "--no-bootstrap"], capsys)
        assert rc == 1 and "Nothing was changed" in err and "Babs ready" not in out
        assert (home / "bb_ingest.py").read_text() == "# my work in progress\n"
        stashes = subprocess.run(["git", "-C", str(home), "stash", "list"],
                                 capture_output=True, text=True).stdout
        assert stashes == "", f"git stashed the user's edits:\n{stashes}"

    def test_update_works_on_a_checkout_that_keeps_its_refs_in_a_reftable(self, outside,
                                                                          capsys):
        """There the HEAD FILE holds a placeholder (`refs/heads/.invalid`) and only git
        knows the branch. Read from the file, a checkout on main was refused as being
        "on branch '.invalid'" and told to switch to main."""
        upstream = outside / "upstream"
        git = ["git", "-c", "user.name=t", "-c", "user.email=t@example.org",
               "-c", "commit.gpgsign=false"]
        _checkout(upstream, _STALE, branch=None)
        subprocess.run(git + ["init", "-q", "-b", "main"], cwd=upstream, check=True)
        subprocess.run(git + ["add", "-A"], cwd=upstream, check=True)
        subprocess.run(git + ["commit", "-q", "-m", "old"], cwd=upstream, check=True)
        home = outside / "babs"
        cloned = subprocess.run(git + ["clone", "-q", "--ref-format=reftable", str(upstream),
                                       str(home)], capture_output=True)
        if cloned.returncode != 0:
            pytest.skip("this git has no reftable support")
        assert B.engine_branch(home) is None        # the file cannot say
        _checkout(upstream, _FULL, branch=None)
        subprocess.run(git + ["add", "-A"], cwd=upstream, check=True)
        subprocess.run(git + ["commit", "-q", "-m", "new"], cwd=upstream, check=True)
        rc, out, err = _setup(["--dir", str(home), "--update", "--no-bootstrap"], capsys)
        assert rc == 0, err
        assert B.engine_missing(home) == []

    def test_an_update_that_did_not_happen_stops_the_run(self, outside, capsys):
        """Asked to update, could not (here: not a git checkout at all). Going on to
        minutes of bootstrap and a closing "Babs ready" buried that, and exit 0 told a
        script it had worked."""
        home = _checkout(outside / "babs", branch=None)
        (home / "bootstrap.sh").write_text("#!/bin/sh\ntouch RAN\n", encoding="utf-8")
        rc, out, err = _setup(["--dir", str(home), "--update"], capsys)
        assert rc == 1 and not (home / "RAN").exists() and "Babs ready" not in out

    def test_a_relative_dir_is_made_absolute(self, outside, capsys, monkeypatch):
        """The bootstrap runs with the checkout as its working directory, so
        `--dir babs` went looking for babs/babs/bootstrap.sh."""
        home = _checkout(outside / "babs")
        (home / "bootstrap.sh").write_text(_FAKE_BOOTSTRAP, encoding="utf-8")
        monkeypatch.chdir(outside)
        rc, out, err = _setup(["--dir", "babs"], capsys)
        assert rc == 0, err
        assert (home / "venv" / "bin" / "python").is_file() and "Babs ready" in out

    def test_no_bootstrap_script_and_no_venv_is_not_success(self, outside, capsys):
        home = _checkout(outside / "babs")
        rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 1 and "no venv yet" in out and "Babs ready" not in out

    # ── the write-ahead copy ─────────────────────────────────────────────────
    _PEEKING_BOOTSTRAP = _FAKE_BOOTSTRAP.replace(
        'exit "${FAKE_BOOTSTRAP_EXIT:-0}"',
        'ls knowledge_base > seen-during-bootstrap.txt 2>/dev/null || true\n'
        'exit "${FAKE_BOOTSTRAP_EXIT:-0}"')

    def test_the_old_file_is_on_disk_before_bootstrap_touches_it(self, outside, capsys):
        """The copy used to live only in this process's memory, so anything that
        ended the process between the rewrite and the put-back — a kill, an OOM,
        the power — took the dropped lines with it. It is thrown away only once
        everything the old file said is provably in the new one."""
        home = _checkout(outside / "babs", env=_BRIDGE_ENV)
        (home / "bootstrap.sh").write_text(self._PEEKING_BOOTSTRAP, encoding="utf-8")
        rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 0, err
        during = (home / "seen-during-bootstrap.txt").read_text().split()
        assert len(during) == 1 and during[0].startswith("babs.local.env.before-setup-")
        # `.bak`: babs' own push_corpus.sh ships knowledge_base/ to other machines and
        # skips *.bak — under any other name the keys in it would have travelled.
        assert during[0].endswith(".pending.bak")
        assert list((home / "knowledge_base").iterdir()) == [], "a certain restore keeps no copy"

    def test_a_file_bootstrap_can_reproduce_needs_no_copy(self, outside, capsys):
        home = _checkout(outside / "babs", env='BABS_CHAT_MODEL="m"\nBABS_EMBED_MODEL="e"\n'
                                              "export BABS_CHAT_MODEL BABS_EMBED_MODEL\n")
        (home / "bootstrap.sh").write_text(self._PEEKING_BOOTSTRAP, encoding="utf-8")
        rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 0 and (home / "seen-during-bootstrap.txt").read_text() == ""

    def test_no_safety_copy_no_bootstrap(self, outside, capsys):
        """If the old file cannot be put somewhere safe first, the bootstrap that
        would rewrite it does not run."""
        home = _checkout(outside / "babs", env=_BRIDGE_ENV)
        (home / "knowledge_base").write_text("not a directory", encoding="utf-8")
        (home / "bootstrap.sh").write_text("#!/bin/sh\ntouch RAN\n", encoding="utf-8")
        rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 1 and "safety copy" in err and not (home / "RAN").exists()
        assert (home / _ENV_FILE).read_text() == _BRIDGE_ENV

    def test_an_unreadable_file_is_not_handed_to_bootstrap(self, outside, capsys):
        """It printed "copy it somewhere first" and started the bootstrap in the same
        breath."""
        home = _checkout(outside / "babs")
        (home / _ENV_FILE).write_bytes(b"X" * (sc._BABS_ENV_GUARD_MAX_BYTES + 1))
        (home / "bootstrap.sh").write_text("#!/bin/sh\ntouch RAN\n", encoding="utf-8")
        rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 1 and "unusually large" in err and not (home / "RAN").exists()

    def test_a_copy_left_by_a_run_that_was_cut_short_is_pointed_out(self, outside, capsys):
        home = _checkout(outside / "babs", env=_BRIDGE_ENV)
        (home / "bootstrap.sh").write_text(_FAKE_BOOTSTRAP, encoding="utf-8")
        (home / "knowledge_base").mkdir()
        left = home / "knowledge_base" / "babs.local.env.before-setup-20261201-101010.pending.bak"
        left.write_text("OLLAMA_HOST=from-the-run-that-died\n", encoding="utf-8")
        rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 0 and str(left) in err and "cut short" in err
        assert left.read_text() == "OLLAMA_HOST=from-the-run-that-died\n", "never deleted for the user"

    def test_an_identical_kept_copy_is_not_written_twice(self, outside, capsys):
        tricky = _BRIDGE_ENV + 'NOTE="first\nsecond"\n'
        home = _checkout(outside / "babs", env=tricky)
        (home / "bootstrap.sh").write_text(_FAKE_BOOTSTRAP, encoding="utf-8")
        for _ in range(2):
            (home / _ENV_FILE).write_text(tricky, encoding="utf-8")
            rc, out, err = _setup(["--dir", str(home)], capsys)
            assert rc == 0
        kept = list((home / "knowledge_base").iterdir())
        assert len(kept) == 1 and kept[0].read_text() == tricky and kept[0].name.endswith(".bak")
        assert ".pending." not in kept[0].name

    # ── what bootstrap is run with ───────────────────────────────────────────
    def test_the_files_own_host_wins_over_the_shells(self, outside, capsys, monkeypatch):
        """bootstrap.sh does not record OLLAMA_HOST, so an OLLAMA_HOST exported in
        the shell for some other tool is no instruction — and bootstrap's model checks
        must go to the server the jobs will use."""
        home = _checkout(outside / "babs", env=_BRIDGE_ENV)
        (home / "bootstrap.sh").write_text(_FAKE_BOOTSTRAP, encoding="utf-8")
        monkeypatch.setenv("OLLAMA_HOST", "http://127.0.0.1:11434")
        rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 0, err
        assert (home / "bootstrap-saw-host.txt").read_text().strip() == "http://127.0.0.1:11435"

    def test_a_shell_value_that_overrides_the_file_is_announced(self, outside, capsys,
                                                               monkeypatch):
        """`venv/bin/activate` sources the file, so a shell that ever activated babs'
        venv carries the file's OLD values as if they were typed on the command
        line. Edit the file by hand afterwards, run setup from that shell, and the
        edit is reverted. The two cases cannot be told apart, so it is said out
        loud — before the bootstrap output and again after it."""
        home = _checkout(outside / "babs", env=_BRIDGE_ENV)
        (home / "bootstrap.sh").write_text(_FAKE_BOOTSTRAP, encoding="utf-8")
        monkeypatch.setenv("BABS_CHAT_MODEL", "old-model:7b")
        monkeypatch.setenv("BABS_ANSWER_NUM_CTX", "8192")
        rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 0, err
        assert err.count("BABS_CHAT_MODEL") >= 2 and "from this shell's environment" in err
        assert "BABS_ANSWER_NUM_CTX" in err and "new shell" in err
        assert "BABS_EMBED_MODEL" not in err, "the embedder came from the file: nothing to say"
        # Agreeing with the file is not an override.
        (home / _ENV_FILE).write_text(_BRIDGE_ENV, encoding="utf-8")
        monkeypatch.delenv("BABS_ANSWER_NUM_CTX")
        monkeypatch.setenv("BABS_CHAT_MODEL", "hf.co/example/Big-Model-GGUF:Q4_K_M")
        rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 0 and "from this shell's environment" not in err

    def test_a_failed_bootstrap_says_which_values_came_from_the_file(self, outside, capsys,
                                                                    monkeypatch):
        """bootstrap's error names a VALUE ("context size '8k' must be ..."), not
        where it came from — and it now comes from the file."""
        home = _checkout(outside / "babs", env=_BRIDGE_ENV + 'BABS_ANSWER_NUM_CTX="8k"\n')
        (home / "bootstrap.sh").write_text(_FAKE_BOOTSTRAP, encoding="utf-8")
        monkeypatch.setenv("FAKE_BOOTSTRAP_EXIT", "1")
        rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 1 and "BABS_ANSWER_NUM_CTX" in err and "is where to fix it" in err
        assert "8k" not in err, "a value from the file was printed"

    # ── the Ollama pre-flight ────────────────────────────────────────────────
    def test_bootstrap_is_not_let_loose_on_an_address_nothing_serves(self, outside, capsys,
                                                                     monkeypatch):
        """Handed the file's OLLAMA_HOST and finding nothing there, bootstrap.sh runs
        `ollama serve` — which binds to $OLLAMA_HOST. With the file pointing at a
        bridge or proxy that happens to be down, that put a plain Ollama on the
        bridge's port, where the bridge could then not come back up."""
        import socket
        # The REAL pre-flight back, over the fixture's stand-in. Re-patched, never
        # `monkeypatch.undo()`: conftest sandboxes the data dir through this same
        # monkeypatch, and undoing it points the app at the user's real data again.
        monkeypatch.setattr(sc, "_babs_setup_ollama_listening", _REAL_PREFLIGHT)
        with socket.socket() as probe:     # a port that is free right now
            probe.bind(("127.0.0.1", 0))
            free = probe.getsockname()[1]
        env = _BRIDGE_ENV.replace("11435", str(free))
        home = _checkout(outside / "babs", env=env)
        (home / "bootstrap.sh").write_text("#!/bin/sh\ntouch RAN\n", encoding="utf-8")
        rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 1 and "nothing is listening" in err and not (home / "RAN").exists()
        assert (home / _ENV_FILE).read_text() == env
        with socket.socket() as server:    # ... and with something there, it goes ahead
            server.bind(("127.0.0.1", free))
            server.listen(1)
            (home / "bootstrap.sh").write_text(_FAKE_BOOTSTRAP, encoding="utf-8")
            rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 0, err

    @pytest.mark.parametrize("host", ["http://localhost:11434", "127.0.0.1:11434", "localhost",
                                      "http://[::1]:11434", "", "   "])
    def test_the_standard_local_address_is_bootstraps_to_start(self, host):
        assert _REAL_PREFLIGHT is not None and _REAL_PREFLIGHT(host) is None

    def test_a_rerun_keeps_the_model_and_every_other_setting(self, outside, capsys):
        """The real bootstrap.sh rewrites babs.local.env from scratch. A re-run on a
        configured box reset the chat model to qwen2.5:7b and deleted the
        OLLAMA_HOST line — so the next nightly update talked to the wrong server."""
        hand_edited = (
            "# Written by hand: the models live on a second box.\n"
            'OLLAMA_HOST="http://127.0.0.1:11435"\n'
            'BABS_CHAT_MODEL="hf.co/example/Big-Model-GGUF:Q4_K_M"\n'
            'BABS_EMBED_MODEL="nomic-embed-text"\n'
            "CORE_API_KEY='k3y with spaces & $dollars'\n"
            "export OLLAMA_HOST BABS_CHAT_MODEL BABS_EMBED_MODEL CORE_API_KEY\n")
        home = _checkout(outside / "babs", env=hand_edited)
        (home / "bootstrap.sh").write_text(_FAKE_BOOTSTRAP, encoding="utf-8")
        before = _sourced(home)

        rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 0, err
        after = _sourced(home)
        for key in ("OLLAMA_HOST", "BABS_CHAT_MODEL", "BABS_EMBED_MODEL", "CORE_API_KEY"):
            assert after[key] == before[key], key
        # bootstrap itself was told the existing host, so its Ollama checks hit the
        # right server too.
        assert (home / "bootstrap-saw-host.txt").read_text().strip() == "http://127.0.0.1:11435"
        assert "Kept your OLLAMA_HOST, CORE_API_KEY settings" in out
        assert "k3y with spaces" not in out + err, "a setting's VALUE was printed"
        assert "chat hf.co/example/Big-Model-GGUF:Q4_K_M" in out and "Babs ready" in out
        # systemd reads the same file: every line with '=' must still be KEY=value.
        text = (home / _ENV_FILE).read_text()
        for line in text.splitlines():
            if "=" in line and not line.lstrip().startswith("#"):
                assert re.match(r"[A-Za-z_][A-Za-z0-9_]*=", line), line
        # ... and doing it again changes nothing more.
        rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 0 and _sourced(home) == after
        assert (home / _ENV_FILE).read_text() == text

    def test_the_old_export_layout_keeps_its_model(self, outside, capsys):
        home = _checkout(outside / "babs", env='export BABS_CHAT_MODEL="dolphin3:latest"\n'
                                                'export BABS_EMBED_MODEL="nomic-embed-text"\n')
        (home / "bootstrap.sh").write_text(_FAKE_BOOTSTRAP, encoding="utf-8")
        rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 0, err
        assert _sourced(home)["BABS_CHAT_MODEL"] == "dolphin3:latest"
        assert "chat dolphin3:latest" in out

    def test_a_model_given_on_the_command_line_still_wins(self, outside, capsys, monkeypatch):
        """That is how bootstrap.sh is told to CHANGE model; the file only supplies
        defaults."""
        home = _checkout(outside / "babs", env=_BRIDGE_ENV)
        (home / "bootstrap.sh").write_text(_FAKE_BOOTSTRAP, encoding="utf-8")
        monkeypatch.setenv("BABS_CHAT_MODEL", "qwen2.5:14b")
        rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 0, err
        got = _sourced(home)
        assert got["BABS_CHAT_MODEL"] == "qwen2.5:14b"
        assert got["BABS_EMBED_MODEL"] == "mxbai-embed-large"      # untouched default
        assert got["OLLAMA_HOST"] == "http://127.0.0.1:11435"      # carried over

    def test_an_explicit_empty_value_drops_a_bootstrap_setting(self, outside, capsys,
                                                             monkeypatch):
        """`BABS_ANSWER_NUM_CTX= splicecraft babs-setup` is how a context override is
        removed; putting the old line back would make that impossible. A line
        bootstrap knows nothing about is different — an ambient export of the same
        name (people export OLLAMA_HOST for other tools) is no instruction to drop it."""
        home = _checkout(outside / "babs", env=_BRIDGE_ENV + 'BABS_ANSWER_NUM_CTX="8192"\n')
        (home / "bootstrap.sh").write_text(_FAKE_BOOTSTRAP, encoding="utf-8")
        monkeypatch.setenv("BABS_ANSWER_NUM_CTX", "")
        monkeypatch.setenv("OLLAMA_HOST", "http://127.0.0.1:11434")
        rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 0, err
        got = _sourced(home)
        assert "BABS_ANSWER_NUM_CTX" not in got
        assert got["OLLAMA_HOST"] == "http://127.0.0.1:11435", "the file's own host was lost"
        monkeypatch.delenv("BABS_ANSWER_NUM_CTX")
        (home / _ENV_FILE).write_text(_BRIDGE_ENV + 'BABS_ANSWER_NUM_CTX="8192"\n',
                                      encoding="utf-8")
        rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 0 and _sourced(home)["BABS_ANSWER_NUM_CTX"] == "8192"

    def test_settings_survive_a_bootstrap_that_fails_late(self, outside, capsys, monkeypatch):
        home = _checkout(outside / "babs", env=_BRIDGE_ENV)
        (home / "bootstrap.sh").write_text(_FAKE_BOOTSTRAP, encoding="utf-8")
        monkeypatch.setenv("FAKE_BOOTSTRAP_EXIT", "3")
        rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 3 and "Babs ready" not in out
        assert _sourced(home)["OLLAMA_HOST"] == "http://127.0.0.1:11435"

    def test_lines_that_cannot_be_carried_over_are_kept_whole(self, outside, capsys):
        """A multi-line value cannot be put back key by key. The previous file is
        saved beside the corpus (gitignored — this is where API keys live)."""
        tricky = ('BABS_CHAT_MODEL="m"\n'
                  'OLLAMA_HOST="http://127.0.0.1:11435"\n'
                  'NOTE="first line\nsecond line"\n'
                  "AFTER=1\n")
        home = _checkout(outside / "babs", env=tricky)
        (home / "bootstrap.sh").write_text(_FAKE_BOOTSTRAP, encoding="utf-8")
        rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 0
        saved = list((home / "knowledge_base").glob("babs.local.env.before-setup-*"))
        assert len(saved) == 1 and saved[0].read_text() == tricky
        assert str(saved[0]) in err
        assert not list(home.glob("babs.local.env.before-*")), "left where git would see it"
        # What stands alone is carried over. HALF of the multi-line value is not: its
        # first line, copied alone, left a quote open in the new file, which swallowed
        # the `export` under it and made every shell that sourced the file error.
        got = _sourced(home)                       # asserts the file sources cleanly
        assert got["OLLAMA_HOST"] == "http://127.0.0.1:11435" and "NOTE" not in got
        assert "first line" not in (home / _ENV_FILE).read_text()

    def test_a_file_that_is_not_text_is_kept_whole_too(self, outside, capsys, monkeypatch):
        """Nothing in it can be read, so nothing can be carried over key by key —
        which must not mean it is simply overwritten."""
        home = _checkout(outside / "babs")
        blob = b'BABS_CHAT_MODEL="m"\nNOTE="caf\xe9"\n'
        (home / _ENV_FILE).write_bytes(blob)
        (home / "bootstrap.sh").write_text(_FAKE_BOOTSTRAP, encoding="utf-8")
        # A model IS named in there, unreadably: bootstrap would record its own default
        # in its place. Refused before anything runs ...
        rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 1 and "BABS_CHAT_MODEL=<ollama tag>" in err and "Nothing was changed" in err
        assert "BABS_EMBED_MODEL=<" not in err, "a name the file never mentions is not at risk"
        assert (home / _ENV_FILE).read_bytes() == blob and not (home / "venv").exists()
        # ... and with the model named on the command line it goes ahead.
        monkeypatch.setenv("BABS_CHAT_MODEL", "m")
        rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 0
        saved = list((home / "knowledge_base").glob("babs.local.env.before-setup-*"))
        assert len(saved) == 1 and saved[0].read_bytes() == blob
        if os.name == "posix":
            assert (saved[0].stat().st_mode & 0o077) == 0, "the copy holds what may be API keys"

    def test_nothing_is_appended_to_a_new_file_that_cannot_be_read(self, outside, capsys):
        """Appending the old lines under a file we can't follow could silently
        override what bootstrap just wrote."""
        home = _checkout(outside / "babs", env=_BRIDGE_ENV)
        (home / "bootstrap.sh").write_text(
            "#!/usr/bin/env bash\nmkdir -p venv/bin && : > venv/bin/python\n"
            "printf 'BABS_CHAT_MODEL=\"new\"\\nif true; then\\nOLLAMA_HOST=x\\nfi\\n' "
            "> babs.local.env\n", encoding="utf-8")
        rc, out, err = _setup(["--dir", str(home)], capsys)
        text = (home / _ENV_FILE).read_text()
        assert "Carried over" not in text and "Kept your" not in out
        saved = list((home / "knowledge_base").glob("babs.local.env.before-setup-*"))
        assert len(saved) == 1 and saved[0].read_text() == _BRIDGE_ENV

    def test_a_model_line_that_needs_a_shell_is_refused_before_anything_runs(
            self, outside, capsys, monkeypatch):
        """bootstrap.sh takes its models from the environment and falls back to its own
        defaults. A line this tool cannot read used to mean exactly that: minutes of
        setup, then an EMBEDDING model recorded that no longer matched the index."""
        env = ('MY_EMBED=mxbai-embed-large\nBABS_CHAT_MODEL="m"\n'
               'BABS_EMBED_MODEL="$MY_EMBED"\n')
        home = _checkout(outside / "babs", env=env)
        (home / "bootstrap.sh").write_text(_FAKE_BOOTSTRAP, encoding="utf-8")
        rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 1 and "BABS_EMBED_MODEL=<ollama tag>" in err
        assert "BABS_CHAT_MODEL=<" not in err, "the readable one needs no naming"
        assert (home / _ENV_FILE).read_text() == env and not (home / "venv").exists()
        monkeypatch.setenv("BABS_EMBED_MODEL", "mxbai-embed-large")
        rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 0, err
        got = _sourced(home)
        assert (got["BABS_CHAT_MODEL"], got["BABS_EMBED_MODEL"]) == ("m", "mxbai-embed-large")
        assert got["MY_EMBED"] == "mxbai-embed-large"

    def test_an_interrupted_bootstrap_still_puts_the_settings_back(self, outside,
                                                                   monkeypatch):
        """bootstrap.sh rewrites the file at step 4 of 7 and then indexes the corpus,
        which takes minutes. Ctrl-C in that window left the file rewritten and the
        step that restores the dropped lines never run."""
        home = _checkout(outside / "babs", env=_BRIDGE_ENV)
        (home / "bootstrap.sh").write_text(_FAKE_BOOTSTRAP, encoding="utf-8")
        real_call = subprocess.call

        def call_then_ctrl_c(argv, **kw):
            real_call(argv, **kw)                  # the rewrite really happens ...
            raise KeyboardInterrupt                # ... and then the user gives up waiting

        monkeypatch.setattr(subprocess, "call", call_then_ctrl_c)
        with pytest.raises(KeyboardInterrupt):
            sc._run_babs_setup_subcommand(["--dir", str(home)])
        assert "Carried over" in (home / _ENV_FILE).read_text()
        assert _sourced(home)["OLLAMA_HOST"] == "http://127.0.0.1:11435"

    @pytest.mark.skipif(not hasattr(signal, "SIGHUP"), reason="POSIX signals")
    @pytest.mark.parametrize("sig", ["HUP", "TERM"])
    def test_a_hangup_or_kill_during_bootstrap_still_puts_the_settings_back(self, outside,
                                                                            sig):
        """A dropped SSH session sends SIGHUP, which ends a Python process where it
        stands — no `finally`. Through a real process and a real signal: the
        bootstrap rewrites the file, then signals the babs-setup that started it."""
        home = _checkout(outside / "babs", env=_BRIDGE_ENV)
        (home / "bootstrap.sh").write_text(_FAKE_BOOTSTRAP.replace(
            'exit "${FAKE_BOOTSTRAP_EXIT:-0}"', f"kill -{sig} $PPID\nexec sleep 20"),
            encoding="utf-8")
        (outside / "xdg").mkdir()
        (outside / "home").mkdir()
        env = {k: v for k, v in os.environ.items()
               if k not in ("BABS_CHAT_MODEL", "BABS_EMBED_MODEL", "OLLAMA_HOST", "BABS_HOME",
                            "SPLICECRAFT_BABS_HOME")}
        env.update(XDG_DATA_HOME=str(outside / "xdg"), HOME=str(outside / "home"),
                   SPLICECRAFT_SKIP_LOCK="1")
        code = ("import sys\nimport splicecraft as sc\n"
                "sys.exit(sc._run_babs_setup_subcommand(['--dir', sys.argv[1]]))\n")
        done = subprocess.run([sys.executable, "-c", code, str(home)], env=env,
                              cwd=os.path.dirname(os.path.abspath(sc.__file__)),
                              capture_output=True, text=True, timeout=300)
        assert done.returncode != 0, "the signal did not end the run"
        assert "Babs ready" not in done.stdout
        assert _sourced(home)["OLLAMA_HOST"] == "http://127.0.0.1:11435", done.stderr[-1500:]

    def test_a_closed_terminal_cannot_stop_the_restore(self, outside, monkeypatch):
        """`splicecraft babs-setup 2>&1 | head`, or a session that has gone away,
        makes print raise — and the notices are printed in the MIDDLE of putting the
        file back, so the restore after them never ran."""
        home = _checkout(outside / "babs", env=_BRIDGE_ENV + 'NOTE="first\nsecond"\n')
        (home / "bootstrap.sh").write_text(_FAKE_BOOTSTRAP, encoding="utf-8")
        before, refusal = sc._babs_setup_snapshot_env(home)
        assert refusal is None
        copy = sc._babs_setup_save_copy(home, before)
        subprocess.run([_BASH, str(home / "bootstrap.sh")], check=True, cwd=home,
                       env={"PATH": os.environ.get("PATH", "/usr/bin:/bin")})

        class Closed:
            def write(self, _text):
                raise BrokenPipeError(32, "Broken pipe")

            def flush(self):
                raise BrokenPipeError(32, "Broken pipe")

        with monkeypatch.context() as patch:
            patch.setattr(sys, "stderr", Closed())
            patch.setattr(sys, "stdout", Closed())
            kept = sc._babs_setup_keep_env(home, before, copy)
        assert kept == ["OLLAMA_HOST"]
        assert _sourced(home)["OLLAMA_HOST"] == "http://127.0.0.1:11435"
        assert list((home / "knowledge_base").glob("babs.local.env.before-setup-*"))

    @pytest.mark.skipif(os.name != "posix", reason="POSIX modes and symlinks")
    def test_a_symlinked_private_env_file_stays_both(self, outside, capsys):
        """Kept in a dotfiles repo and linked into the checkout, chmod 600 because it
        holds keys. The restore must not swap the link for a regular file, widen the
        mode, or leave a second copy of the keys under a name git does not ignore."""
        dot = outside / "dotfiles"
        dot.mkdir()
        real = dot / "babs.env"
        real.write_text(_BRIDGE_ENV + "CORE_API_KEY='k3y'\n", encoding="utf-8")
        real.chmod(0o600)
        home = _checkout(outside / "babs")
        (home / _ENV_FILE).symlink_to(real)
        (home / "bootstrap.sh").write_text(_FAKE_BOOTSTRAP, encoding="utf-8")
        rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 0, err
        assert (home / _ENV_FILE).is_symlink(), "the link became a stray regular file"
        assert (real.stat().st_mode & 0o777) == 0o600
        got = _sourced(home)
        assert got["OLLAMA_HOST"] == "http://127.0.0.1:11435" and got["CORE_API_KEY"] == "k3y"
        assert "Carried over" in real.read_text()
        strays = [p.name for d in (home, dot) for p in d.iterdir()
                  if p.name.startswith(("babs.local.env", "babs.env"))
                  and p.name not in (_ENV_FILE, "babs.env")]
        assert strays == [], f"a copy of the keys was left beside the file: {strays}"

    def test_an_empty_model_is_not_printed_as_a_blank(self, outside, capsys):
        home = _checkout(outside / "babs", env='BABS_CHAT_MODEL=""\nBABS_EMBED_MODEL="e"\n')
        rc, out, err = _setup(["--dir", str(home), "--no-bootstrap"], capsys)
        assert rc == 0 and "chat (none)" in out
        assert "BABS_CHAT_MODEL is set but empty" in err

    # What a real shell ends up with after sourcing a file: every free key that is
    # set, plus the status of the `.` itself. No external command can run.
    _READ = r'''
. "$1" 2>/dev/null; rc=$?
for k in K1 K2 K3 OLLAMA_HOST CORE_API_KEY; do
  if [ "${!k+set}" = set ]; then printf '%s=%s\0' "$k" "${!k}"; fi
done
printf 'RC=%s\0' "$rc"
'''

    @classmethod
    def _shell_reads(cls, path) -> "dict[str, str]":
        assert _BASH is not None
        out = subprocess.run([_BASH, "--noprofile", "--norc", "-c", cls._READ, "x", str(path)],
                             capture_output=True, env={"PATH": "/nonexistent"}, cwd="/",
                             timeout=30)
        return dict(item.split("=", 1)
                    for item in out.stdout.decode("utf-8", "replace").split("\0") if "=" in item)

    @staticmethod
    def _random_env_file(rng: random.Random) -> str:
        free = ["K1", "K2", "K3", "OLLAMA_HOST", "CORE_API_KEY"]
        lits = ["a", "b c", "http://h:1", "x#y", "v=1", "k3y", "", "two  spaces"]
        bare = ["a", "qwen2.5:7b", "http://h:1/v1", "a=b", ""]
        lines = []
        for _ in range(rng.randrange(1, 9)):
            k, k2 = rng.choice(free), rng.choice(free)
            lit, lit2 = rng.choice(lits), rng.choice(lits)
            kind = rng.choices(
                ["dq", "sq", "bare", "exp", "model", "ref", "refbare", "append", "multi",
                 "unset", "comment", "names", "two", "noop", "semi", "ifblock"],
                weights=[8, 4, 4, 3, 3, 2, 2, 1, 1, 2, 2, 2, 1, 1, 1, 2])[0]
            lines += {
                "dq": [f'{k}="{lit}"'], "sq": [f"{k}='{lit}'"],
                "bare": [f"{k}={rng.choice(bare)}"], "exp": [f'export {k}="{lit}"'],
                "model": [f'{rng.choice(["BABS_CHAT_MODEL", "BABS_EMBED_MODEL"])}="m:{lit2[:1] or "x"}"'],
                "ref": [f'{k}="${{{k2}}}-s"'], "refbare": [f"{k}=${k2}"],
                "append": [f'{k}+="{lit}"'], "multi": [f'{k}="{lit}\n{lit2}"'],
                "unset": [f"unset {k}"], "comment": [f"# note about {k}"],
                "names": [f"export {k} {k2}"], "two": [f'{k}="{lit}" {k2}="{lit2}"'],
                "noop": [f": {lit or 'x'}"], "semi": [f"{k}=a;{k2}=b"],
                "ifblock": ["if true; then", f'  {k}="{lit}"', "fi"],
            }[kind]
        return "\n".join(lines) + "\n"

    def test_the_restore_is_checked_against_a_real_shell(self, outside, capsys):
        """The restore puts lines from one shell file into another, so the only
        authority on whether it kept their meaning is a shell. Seeded random
        files — plain settings, references between settings, appends, `unset`,
        multi-line values, shell code — each run through the real babs-setup
        with a bootstrap that rewrites the file, then OLD and NEW are sourced
        and compared. (Written after a hand-made probe found the restore
        appending half of a multi-line value; the fuzz then found two more:
        an `unset` key set again, and a stale value kept for a key that an
        `if` further down sets again.)"""
        home = _checkout(outside / "babs")
        (home / "bootstrap.sh").write_text(_FAKE_BOOTSTRAP, encoding="utf-8")
        free = ("K1", "K2", "K3", "OLLAMA_HOST", "CORE_API_KEY")
        seen = {"certain": 0, "uncertain": 0, "carried": 0, "refused": 0}
        for seed in range(250):
            text = self._random_env_file(random.Random(seed))
            (home / _ENV_FILE).write_text(text, encoding="utf-8")
            (outside / "old.env").write_text(text, encoding="utf-8")
            shutil.rmtree(home / "knowledge_base", ignore_errors=True)
            info = B.parse_env_file(text)
            certain = info["complete"] and not info["problems"]
            rc = sc._run_babs_setup_subcommand(["--dir", str(home)])
            err = capsys.readouterr().err
            if rc != 0:
                # A model line that cannot be read: refused before anything ran.
                assert "<ollama tag>" in err, (seed, text, err)
                assert (home / _ENV_FILE).read_text(encoding="utf-8") == text, (
                    f"refused, yet the file changed (seed {seed})")
                seen["refused"] += 1
                continue
            new_text = (home / _ENV_FILE).read_text(encoding="utf-8")
            old, new = self._shell_reads(outside / "old.env"), self._shell_reads(home / _ENV_FILE)
            ctx = f"seed {seed}\nOLD:\n{text}NEW:\n{new_text}"
            assert new["RC"] == "0", f"the rewritten file no longer sources\n{ctx}"
            seen["certain" if certain else "uncertain"] += 1
            seen["carried"] += "Carried over" in new_text
            if not certain:
                assert list((home / "knowledge_base").glob("babs.local.env.before-setup-*")), (
                    f"lines that could not be read, and no whole copy kept\n{ctx}")
            if old["RC"] != "0":
                continue                   # the old file was itself broken: nothing to match
            for key in free:
                assert not (key in new and key not in old), f"{key} was brought back\n{ctx}"
                if certain:
                    assert new.get(key) == old.get(key), f"{key} changed\n{ctx}"
                mine = [line for k, line in info["lines"] if k == key]
                if key in new and mine and not any(c in line for line in mine for c in "$`+"):
                    assert new[key] == old.get(key), f"{key} carried over wrong\n{ctx}"
        assert seen["certain"] >= 40 and seen["uncertain"] >= 40 and seen["carried"] >= 100, seen
        assert seen["refused"] <= 40, f"the fuzz is mostly refusals, so it tests little: {seen}"

    def test_a_fresh_clone_that_lacks_scripts_blames_the_right_side(self, outside, capsys,
                                                                   monkeypatch):
        """A brand-new clone cannot be "out of date" — then it is SpliceCraft that
        is, and telling the user to update the checkout would loop them forever."""
        upstream = outside / "upstream"
        git = ["git", "-c", "user.name=t", "-c", "user.email=t@example.org",
               "-c", "commit.gpgsign=false"]
        _checkout(upstream, _STALE, branch=None)
        subprocess.run(git + ["init", "-q", "-b", "main"], cwd=upstream, check=True)
        subprocess.run(git + ["add", "-A"], cwd=upstream, check=True)
        subprocess.run(git + ["commit", "-q", "-m", "x"], cwd=upstream, check=True)
        (upstream / "bootstrap.sh").write_text(_FAKE_BOOTSTRAP, encoding="utf-8")
        subprocess.run(git + ["add", "-A"], cwd=upstream, check=True)
        subprocess.run(git + ["commit", "-q", "-m", "boot"], cwd=upstream, check=True)
        monkeypatch.setattr(sc, "_BABS_REPO_URL", str(upstream))
        home = outside / "fresh" / "babs"
        rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 1 and "splicecraft update" in err and "--update" not in err
        assert "Babs ready" not in out
        # ... but the engine WAS set up: what does work should not be withheld.
        assert (home / "venv" / "bin" / "python").is_file()

    def test_no_bootstrap_on_an_existing_checkout(self, outside, capsys):
        home = _checkout(outside / "babs", env=_BRIDGE_ENV)
        (home / "bootstrap.sh").write_text("#!/bin/sh\ntouch RAN\n", encoding="utf-8")
        rc, out, err = _setup(["--dir", str(home), "--no-bootstrap"], capsys)
        assert rc == 0 and not (home / "RAN").exists()
        assert "Left as is" in out and "Cloned" not in out and "Babs ready" not in out
        assert (home / _ENV_FILE).read_text() == _BRIDGE_ENV
        (home / "venv" / "bin").mkdir(parents=True)
        (home / "venv" / "bin" / "python").write_text("")
        rc, out, err = _setup(["--dir", str(home), "--no-bootstrap"], capsys)
        assert rc == 0 and "Babs ready" in out

    def test_a_fresh_clone_runs_end_to_end(self, outside, capsys, monkeypatch):
        upstream = outside / "upstream"
        git = ["git", "-c", "user.name=t", "-c", "user.email=t@example.org",
               "-c", "commit.gpgsign=false"]
        _checkout(upstream, _FULL, branch=None)
        (upstream / "bootstrap.sh").write_text(_FAKE_BOOTSTRAP, encoding="utf-8")
        subprocess.run(git + ["init", "-q", "-b", "main"], cwd=upstream, check=True)
        subprocess.run(git + ["add", "-A"], cwd=upstream, check=True)
        subprocess.run(git + ["commit", "-q", "-m", "x"], cwd=upstream, check=True)
        monkeypatch.setattr(sc, "_BABS_REPO_URL", str(upstream))
        home = outside / "fresh" / "babs"
        rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 0, err
        assert "Cloning" in out and "chat qwen2.5:7b" in out
        assert B.engine_missing(home) == []
        # Set up — but that is not where the BABS tab looks, and "ready, open
        # SpliceCraft" would be a promise about the tab.
        assert "Babs ready" not in out and "SpliceCraft will not use it" in out
        assert f"export SPLICECRAFT_BABS_HOME={home}" in out
        monkeypatch.setenv("SPLICECRAFT_BABS_HOME", str(home))
        rc, out, err = _setup(["--dir", str(home)], capsys)
        assert rc == 0 and "Babs ready" in out and "will not use it" not in out

    def test_a_location_that_cannot_be_expanded_is_an_error_not_a_traceback(self, capsys):
        rc, out, err = _setup(["--dir", "~no-such-user-zzz/babs"], capsys)
        assert rc == 1 and "can't work out where that is" in err

    def test_a_printed_command_survives_a_path_with_a_space(self, outside, capsys):
        home = _checkout(outside / "my babs")
        rc, out, err = _setup(["--dir", str(home), "--no-bootstrap"], capsys)
        assert rc == 0 and f"cd '{home}' && ./bootstrap.sh" in out

    def test_help_documents_update(self, capsys):
        rc, out, _err = _setup(["--help"], capsys)
        assert rc == 0 and "--update" in out and "--no-bootstrap" in out
