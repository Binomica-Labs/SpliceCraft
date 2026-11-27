# SpliceCraft release checklist

The bits `pytest -n auto` can't catch. Walk top-to-bottom before any
substantial release tag. Anything that fails here that wasn't already in
`tests/` should land as a regression guard in the same PR as the fix.

## Per-terminal smoke matrix

The 0.5.5.x churn (Ctrl+digit → Alt+digit → F1-F5) was caused by terminals
that intercept keystrokes before they reach the app. Every terminal in this
matrix should be exercised on a clean install of the published package
(`pipx install splicecraft==X.Y.Z`) — not the dev tree.

For each terminal, load pUC19 (`splicecraft L09137`) and verify:

| Action                              | Expected                                          |
|-------------------------------------|---------------------------------------------------|
| `?`                                 | HelpModal opens                                   |
| `F1` / `F2` / `F3` / `F4` / `F5`    | Cycles to single-panel layouts; `F5` restores      |
| `r`                                 | RE sites toggle on/off                             |
| `+` / `-` / `0` / `[` / `]`         | Linear-view zoom + pan (after `v` to switch view)  |
| `Alt+M`                             | Click-debug toast; modifiers reported correctly    |
| Shift+click on a feature            | Selection extends from anchor                      |
| Ctrl+click on a feature             | Same as Shift+click (synonym for terminals that intercept Shift) |
| `Alt+C` after selecting bases       | RC of selection lands in clipboard                 |
| `Ctrl+S` after a feature add        | Saves to original `.gb` (or `_source_path`)        |
| `Ctrl+Z` / `Ctrl+Y`                 | Undo / redo round-trip                             |
| Hover over a `primer_bind` feature  | Tooltip shows label + range; weak primers also show "⚠ Weak binding" |
| Settings → Min primer binding       | Cycles 15 → 18 → 20 → 10 → 12 → 15; weak ⚠ glyphs update on the seq panel without a record reload |

Terminals to cover (mark each row):

- [ ] macOS Terminal.app (Sonoma+)
- [ ] iTerm2 (latest stable)
- [ ] Windows Terminal (latest, Powerline glyphs enabled)
- [ ] GNOME Terminal (Ubuntu 24.04 LTS)
- [ ] Konsole (KDE Plasma 6)
- [ ] Alacritty (cross-platform; tab bar disabled — Ctrl+digit reaches the app)
- [ ] WSL2 default terminal (Windows host, glibc Ubuntu)

If any terminal fails on a Ctrl/Shift/Alt binding, capture the exact
keystroke that arrived via `Alt+M` click-debug and either rebind to a
non-conflicting key (precedent: 0.5.5.x → F1-F5) or document the
limitation in `?` Help.

### Per-release video archive (recommended)

Recording the matrix run on each terminal makes it trivial to diff
visual behaviour between releases — much faster than re-running the
matrix from scratch on a regression hunt.

Convention:

1. For each terminal: record the whole walkthrough as a short screen
   capture (`asciinema` for terminal-only, `obs` / `Cmd+Shift+5` /
   Windows `Win+G` for one with mouse interactions). Aim for ~90
   seconds; speed-run the matrix.
2. Save to a private archive directory not committed to the repo
   (e.g. `~/splicecraft-release-videos/<X.Y.Z>/<terminal>.mp4` or
   `.cast`). Naming: `<X.Y.Z>__<terminal>__<host-os>.<ext>`.
3. Keep at least the last 3 releases' archive. Bisect-on-regression:
   diff `<old>__iterm2__macos.mp4` against `<new>__iterm2__macos.mp4`
   side-by-side.
4. Note in the release's CHANGELOG entry whether the videos surfaced
   any new behaviour even if the matrix passed — a Ctrl/Shift/Alt
   interception that *worked* but now opens a different modifier
   path is a soft regression worth flagging.

The archive is private because some plasmids in the test workflow
are real lab molecules; the recording is purely a diff aid, not a
publishable artefact.

## Chromosome-scale eyeball

A 5 MB record is in `tests/test_smoke.py::TestLazyChunkRender` but only
under `pytest`. Verify the user-facing flow:

1. Download a bacterial chromosome (e.g. `splicecraft U00096.3` →
   E. coli K-12 MG1655, ~4.6 Mb). Confirm `LargeFileConfirmModal`
   appears and "No" focused by default.
2. Press Yes. First-render budget: < 5 s on a 2018-vintage laptop;
   linear viewport opens auto-fogged to ~50 kb window.
3. `+` / `-` zoom; `[` / `]` pan; `0` reset. No frozen frames.
4. Switch to circular (`v`); confirm the map renders without hanging
   (large records pay a one-time braille-canvas cost).
5. Switch to seq panel only (`F4`). Cursor moves should still feel
   instant (lazy chunk render kicks in).
6. Open the feature sidebar (`F3`); scroll. Sort by length, then by
   start position. No noticeable lag.
7. Add a primer at a random position via Primers menu; verify it
   appears + the seq panel paints the bound bar.
8. `Ctrl+S` and confirm a `.gb` round-trips without corruption (open
   the saved file in another tool — the popular commercial plasmid
   editor's free viewer is the canonical second pair of eyes).

## Pre-tag release-script dry run

```bash
git diff master..HEAD                              # eyeball the changelog delta
python3 -m pytest -n auto -q                       # one final pass on a clean checkout
pip install --user dist/splicecraft-X.Y.Z-*.whl    # install + run the published wheel
```

**Run it from the activated venv.** `release.py` invokes `ruff`,
`pyright`, `git` and `gh` by bare name and runs pytest / build / twine as
`sys.executable -m <mod>`, so `./release.py` picks up whatever `python3`
and `PATH` it inherits — not `.venv/`:

```bash
source .venv/bin/activate && ./release.py X.Y.Z
# or: PATH="$PWD/.venv/bin:$PATH" ./release.py X.Y.Z
```

A missing tool is now caught by `_check_required_tools()` before anything
is written (added 2026-11-27, after a run died on `FileNotFoundError:
'ruff'` *after* stamping the version into five tracked files). If it ever
aborts mid-flight anyway, nothing has been published — `git checkout --
pyproject.toml splicecraft.py CITATION.cff .zenodo.json
plugin/.claude-plugin/plugin.json` returns the tree to pre-release state.

**On a fresh clone, copy `.private-names` across first.** It is
gitignored (spelling the names in a tracked file would itself leak them),
so a second machine starts without it and the confidential-name gate
WARNS and continues instead of protecting you — a warning that is easy to
miss in a long release log, on a script whose next step pushes to a
PUBLIC repo. Worth deciding whether that should stay non-fatal.

**A false positive on a PUBLIC string goes in
`_PRIVATE_NAME_ALLOWED_SPANS`** (in `release.py`, tracked), not into a
narrowed `.private-names` pattern. A curated pattern is a `\b`-delimited
word and `\b` is satisfied by a hyphen, so it matches the first component
of a hyphenated public name — this is how thanking a bug reporter by
GitHub handle blocked v1.3.20. Narrowing the gitignored pattern fixes it
on one laptop only; an allowlist entry travels with the code. It is safe
to track by construction: anything confidential enough to need the gate
is too confidential to write in a public file, so a harmful entry is
self-defeating and shows up in the diff. Suppression is span-scoped — the
pattern still fires on its own, including elsewhere on the same line.
Same doctrine as `_LIBRARY_LEAK_STOPWORDS` for the uncurated gate:
**a documented, user-approved exception for a specific false positive is
the sanctioned fix; weakening or skipping the gate is not.**

`./release.py X.Y.Z` then runs the whole gate itself and aborts on any
failure **before** it tags or pushes: a tool preflight, a
confidential-name scan (`.private-names`), the version bump, **ruff**,
**pyright** (CI-matched), a dependency wheel-coverage gate
(`scripts/check_dep_wheels.py`), and the
full `pytest -n auto`. After the tag it auto-promotes the `CHANGELOG`
section (refusing an empty stub), publishes to PyPI via GitHub Actions
Trusted Publishing / OIDC (not a manual `twine upload`), cuts a GitHub
Release with the wheel + sdist, and refreshes the live web demo. The
manual matrix below is the *human* smoke pass, not the whole flow.

**Ignore the script's bioconda suggestion for now.** Every release prints
`(Bioconda PR step skipped — run ./release.py --bioconda-only …)`
unconditionally, which reads like an outstanding chore. It is not: the
five submissions of 2026-05-27 were closed by the maintainer
("switching to manual bioconda submissions; will re-open when ready to
ship"), `splicecraft` is not in `bioconda-recipes` upstream, and
`conda-recipe/meta.yaml` is still pinned at **0.9.34**. Running
`--bioconda-only` today would open a PR against a community repo for a
six-month-old version. Before it can be re-submitted the recipe needs a
real dependency review, not a version bump — `edlib` was dropped in
2026-09-30 ([INV-212]), and the required set has moved since 0.9.34.

## Documentation freeze

- [ ] `CHANGELOG.md` section for the release reads as a coherent
      "what's in this release" overview
- [ ] `README.md` screenshot is current (status field, weak-primer ⚠,
      Plasmidsaurus modal)
- [ ] `CLAUDE.md` line-count + persisted-settings list are up to date
      (drift fix landed 2026-05-05)
- [ ] PyPI long_description renders in Markdown (verified at
      `https://pypi.org/project/splicecraft/` after upload)

## Agent-API surface — sanity checks

The agent surface is now ~135 endpoints. Smoke a representative
slice on a real running server (not just pytest):

- `POST /list-plasmid-statuses` — vocabulary discovery
- `POST /set-plasmid-status` `{name, status}` — round-trip a workflow tag
- `POST /list-entry-vectors` — empty by default
- `POST /set-entry-vector` `{grammar_id, name, gb_text}` — set + verify via `get-entry-vector`
- `POST /update-primer` `{idx, label, primer_seq}` — reject on non-primer feature
- `POST /get-settings` — every allowlisted toggle present, no infrastructure caches
- `POST /set-setting` `{key: "min_primer_binding", value: 18}` — round-trips through
  `_get_setting`
