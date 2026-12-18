"""test_keybinding_terminal_safety — guard against terminal-hostile key
bindings ([PIT-14]).

Three byte-level traps make a binding silently never fire on terminals without
the Kitty keyboard protocol (VTE/Ptyxis, macOS Terminal, basic xterm):

  * `Ctrl+Shift+<letter>` ≡ `Ctrl+<letter>` — the Shift byte is dropped.
  * The control-code keys `Ctrl+I`≡Tab, `Ctrl+H`≡Backspace,
    `Ctrl+M`/`Ctrl+J`≡Enter — Textual delivers these as tab/backspace/enter.
  * `Ctrl+<punctuation>` names that no legacy byte produces. `Ctrl+/` arrives
    as 0x1F, which Textual reads as `ctrl+underscore`, so a `ctrl+slash`
    binding fires only from the Kitty protocol's CSI-u encoding (issue #6).

Either way the intended binding never matches and some other action runs
(e.g. Ctrl+Shift+A → Ctrl+A = Select-all; Ctrl+I → Tab = focus-next), or
nothing does.

Rule enforced: any action reachable via a hostile key must ALSO be reachable
via a terminal-safe key — the hostile key may only ever be a *bonus alias*.
"""
from __future__ import annotations

import re
import sys

import pytest
from textual.binding import Binding

import splicecraft as sc

# Keys that a normal terminal cannot deliver as-typed.
_HOSTILE = re.compile(r"^(ctrl\+shift\+[a-z]|ctrl\+[himj])$")


def _legacy_key_names() -> "frozenset[str]":
    """Every key name Textual's parser makes from a byte sequence that a
    terminal WITHOUT the Kitty keyboard protocol sends: its ANSI table.

    Kitty's CSI-u encoding is parsed by a separate route, so a `ctrl+` name
    missing from this set can only ever arrive from a Kitty-protocol
    terminal. Read from Textual itself rather than written down here, so a
    Textual upgrade that changes the mapping changes the guard with it."""
    from textual._ansi_sequences import ANSI_SEQUENCES_KEYS
    return frozenset(
        getattr(k, "value", k)
        for v in ANSI_SEQUENCES_KEYS.values() if isinstance(v, tuple)
        for k in v)


_LEGACY_KEYS = _legacy_key_names()


def _is_hostile(key: str) -> bool:
    """True for a key that a normal terminal cannot deliver as-typed: the
    two [PIT-14] traps above, plus any `ctrl+` key other than a plain letter
    that no legacy byte sequence produces (`ctrl+slash`, `ctrl+period`, …).

    `ctrl+<digit>` counts as hostile although Textual's table lists it: the
    only legacy source is mintty's keypad `ESC[1;5p…` form, while
    xterm-family terminals send Ctrl+7 as 0x1F (`ctrl+underscore`) and
    Ctrl+2 as NUL, so a `ctrl+7` binding alone is the same trap."""
    if _HOSTILE.match(key):
        return True
    if re.fullmatch(r"ctrl\+(shift\+)?[0-9]", key):
        return True
    return (key.startswith("ctrl+")
            and not re.fullmatch(r"ctrl\+[a-z]", key)
            and key not in _LEGACY_KEYS)


def _action_keys(cls) -> "dict[str, set[str]]":
    """action name -> set of every key bound to it in cls's OWN BINDINGS
    (expanding the comma form `"c,ctrl+shift+c"`)."""
    out: "dict[str, set[str]]" = {}
    for b in cls.__dict__.get("BINDINGS", []):
        if isinstance(b, Binding):
            keys, action = b.key, b.action
        elif isinstance(b, tuple):
            keys, action = b[0], b[1]
        else:  # bare "key" string form — irrelevant here
            continue
        for k in str(keys).split(","):
            out.setdefault(action, set()).add(k.strip())
    return out


def _own_binding_classes():
    """Every class DEFINED in splicecraft or one of its `splicecraft_*`
    siblings that declares its own BINDINGS. Until 2026-12-17 only the hub
    was swept, which left the 68 dialogs in `splicecraft_modals` unguarded.
    Every sibling on disk is imported first, so one loaded lazily (or not
    yet imported by anything) cannot drop out of the sweep unnoticed."""
    import importlib
    from pathlib import Path
    repo = Path(sc.__file__).resolve().parent
    for f in sorted(repo.glob("splicecraft_*.py")):
        importlib.import_module(f.stem)
    seen: "dict[str, type]" = {}
    for modname, mod in list(sys.modules.items()):
        if modname != "splicecraft" and not modname.startswith("splicecraft_"):
            continue
        for name in dir(mod):
            obj = getattr(mod, name, None)
            if (isinstance(obj, type)
                    and getattr(obj, "__module__", "").startswith("splicecraft")
                    and "BINDINGS" in obj.__dict__):
                seen[f"{obj.__module__}.{obj.__qualname__}"] = obj
    return [seen[k] for k in sorted(seen)]


def test_discovers_binding_classes():
    # Sanity: the sweep actually finds the app + its panels (not an empty set),
    # and reaches past the hub into the sibling modules.
    classes = _own_binding_classes()
    names = {c.__name__ for c in classes}
    assert {"PlasmidApp", "LibraryPanel", "EditSeqDialog"} <= names, names
    assert any(c.__module__ == "splicecraft_modals" for c in classes)


def test_the_guard_reads_the_keys_the_way_textual_does():
    """The third trap rests on what Textual's ANSI table says. If a Textual
    upgrade ever reads 0x1F as something else, or makes `ctrl+slash` from a
    legacy byte, this fails first and the guard's premise gets re-checked."""
    assert "ctrl+underscore" in _LEGACY_KEYS
    assert "ctrl+slash" not in _LEGACY_KEYS
    assert _is_hostile("ctrl+slash")
    assert not _is_hostile("ctrl+underscore")
    assert not _is_hostile("ctrl+f")
    assert _is_hostile("ctrl+shift+f")
    assert _is_hostile("ctrl+i")
    assert _is_hostile("ctrl+7")            # xterm sends 0x1F for it
    assert _is_hostile("ctrl+shift+minus")  # Kitty-only: needs a sibling
    assert not _is_hostile("ctrl+up")       # CSI-encoded: legacy terminals send it
    assert not _is_hostile("alt+shift+x")


@pytest.mark.parametrize("cls", _own_binding_classes(),
                         ids=lambda c: f"{c.__module__}.{c.__qualname__}")
def test_no_action_relies_solely_on_a_hostile_key(cls):
    for action, keys in _action_keys(cls).items():
        hostile = {k for k in keys if _is_hostile(k)}
        if not hostile:
            continue
        safe = keys - hostile
        assert safe, (
            f"{cls.__name__}: action {action!r} is reachable only via "
            f"{sorted(hostile)} — those keys never fire on non-Kitty terminals "
            f"(Ctrl+Shift+<letter> collapses to Ctrl+<letter>; Ctrl+I/H/M/J are "
            f"Tab/Backspace/Enter; Ctrl+/ arrives as ctrl+underscore). Add a "
            f"terminal-safe primary (plain letter, Alt+…, F-key, or the key "
            f"name the legacy byte produces). See [PIT-14]."
        )


def test_add_to_library_primary_is_alt_k():
    keys = _action_keys(sc.PlasmidApp).get("add_to_library", set())
    assert "alt+k" in keys, f"add_to_library lost its Alt+K primary: {keys}"


def test_clear_marks_primary_is_plain_c():
    for cls in (sc.LibraryPanel, sc._BabsModelTable):
        keys = _action_keys(cls).get("clear_marks", set())
        assert "c" in keys, f"{cls.__name__}.clear_marks lost plain 'c': {keys}"


def test_attach_image_primary_is_alt_i():
    keys = _action_keys(sc.ExperimentsScreen).get("attach_image", set())
    assert "alt+i" in keys, f"attach_image lost its Alt+I primary: {keys}"


def test_ctrl_a_is_still_select_all_not_shadowed():
    # Ctrl+A must remain Select-all (the collapse target Ctrl+Shift+A hijacked).
    assert "ctrl+a" in _action_keys(sc.PlasmidApp).get("select_all", set())


def test_help_modal_advertises_terminal_safe_keys():
    """The `?` help must show the keys that WORK, not the collapsed ones — the
    help drifting out of sync with the bindings is what this whole file guards.
    """
    h = sc._HELP_BODY_MD
    # Working primaries the fixes introduced must be present…
    for key in ("Alt+K", "Ctrl+Y", "F6", "`c`", "Alt+Shift+X", "Ctrl+_"):
        assert key in h, f"help modal no longer shows {key!r}"
    # …and the dead-on-most-terminals keys must not be advertised as primaries.
    # Ctrl+Shift+X arrives on a legacy terminal as plain Ctrl+X, which nothing
    # on the main screen is bound to; Alt+Shift+X is the export primary.
    for dead in ("Ctrl+Shift+A", "Ctrl+Shift+Z", "Ctrl+Shift+E",
                 "Ctrl+Shift+X"):
        assert dead not in h, (
            f"help modal advertises {dead!r}, which silently fails on most "
            f"terminals (see [PIT-14])"
        )


@pytest.mark.asyncio
async def test_alt_k_dispatches_add_to_library():
    """Live Pilot check: pressing Alt+K actually routes to add_to_library.
    (Also proves Textual parses the comma-form `alt+k,ctrl+shift+a` — a
    binding string that never matched "alt+k" would fail here.)"""
    import types

    app = sc.PlasmidApp()
    fired: "dict[str, bool]" = {}
    async with app.run_test(size=(140, 50)) as pilot:
        await pilot.pause()
        app.action_add_to_library = types.MethodType(
            lambda self: fired.__setitem__("k", True), app)
        await pilot.press("alt+k")
        await pilot.pause()
        assert fired.get("k") is True, "Alt+K did not dispatch add_to_library"
        app.exit()


@pytest.mark.asyncio
async def test_plain_c_clears_marks_only_when_table_focused():
    """Plain `c` must (a) fire clear_marks when the library table has focus,
    and (b) NOT hijack the letter when the search box has focus — else you
    couldn't type a 'c' into a plasmid-name search."""
    from textual.widgets import DataTable, Input

    app = sc.PlasmidApp()
    async with app.run_test(size=(140, 50)) as pilot:
        await pilot.pause()
        panel = app.query_one("#library", sc.LibraryPanel)

        # (a) table focused → `c` clears the marks
        table = panel.query_one("#lib-table", DataTable)
        panel._marked_ids.add("someid")
        app.set_focus(table)
        await pilot.pause()
        await pilot.press("c")
        await pilot.pause()
        assert not panel._marked_ids, "plain 'c' did not clear marks under table focus"

        # (b) search input focused → `c` types, marks survive
        search = panel.query_one("#lib-search", Input)
        search.value = ""
        panel._marked_ids.add("someid")
        app.set_focus(search)
        await pilot.pause()
        await pilot.press("c")
        await pilot.pause()
        assert search.value == "c", f"'c' did not reach the search box: {search.value!r}"
        assert panel._marked_ids == {"someid"}, "'c' cleared marks while typing in search"
        app.exit()


class TestHelpOverlayScopesItsOwnClaim:
    """Issue #32 (funnirudh) — the overlay opened by promising that "Every
    key shown works on every terminal" and then listed 26 `Alt+…` bindings
    that, on a stock macOS terminal, none of them do: Option composes
    characters (Option+L types the negation sign) instead of being sent as
    Meta. The one line the user reads told them their problem could not
    exist, and the in-app help never mentioned either escape hatch.
    """

    def test_the_overlay_no_longer_claims_every_key_works_everywhere(self):
        assert "works on every" not in sc._HELP_BODY_MD

    def test_the_overlay_points_a_dead_alt_key_at_its_own_answer(self):
        h = sc._HELP_BODY_MD
        assert "Alt+" in h and "does nothing" in h
        assert "ESCDELAY" in h, "the relaxation knob is not named"

    def test_the_esc_prefix_alias_is_documented_with_its_timing_bound(self):
        """The alias is real, but NOT unconditional.

        Textual holds a lone `Esc` for `ESCAPE_DELAY` and then reports it on
        its own, so `Esc` `X` typed by hand only reaches `Alt+X` if the
        second key lands inside that window. Issue #32 proposed stating the
        alias with no caveat, which would have swapped one overclaim for
        another — so the number is asserted here against Textual's own
        constant rather than written down and left to rot.
        """
        from textual import constants
        ms = round(constants.ESCAPE_DELAY * 1000)
        assert f"{ms} ms" in sc._HELP_BODY_MD, (
            f"help quotes a different window than Textual's "
            f"ESCAPE_DELAY ({ms} ms)")

    def test_the_click_debug_row_advertises_what_it_actually_diagnoses(self):
        """`Alt+M` reports the modifiers that ARRIVED, so it answers "is my
        Alt key reaching the app" as much as "did Shift+click survive" —
        and it is itself an Alt binding, so it has to name the Esc route."""
        h = sc._HELP_BODY_MD
        row = next(ln for ln in h.splitlines()
                   if ln.startswith("| `Alt+M`"))
        assert "arrived" in row.lower()
        assert "Alt" in row

    def test_the_macos_note_is_appended_only_on_darwin(self):
        """One constant, appended — not per-platform fragments interpolated
        through the body (issue #32's own implementation note, and the
        reason `_HELP_BODY_MD` is a single constant)."""
        mac = sc._help_body_for_platform("darwin")
        lin = sc._help_body_for_platform("linux")
        win = sc._help_body_for_platform("win32")
        assert lin == sc._HELP_BODY_MD
        assert win == sc._HELP_BODY_MD
        assert mac.startswith(sc._HELP_BODY_MD)
        assert len(mac) > len(lin)
        for cue in ("Option", "Terminal.app", "iTerm2", "Ghostty",
                    "macos-option-as-alt"):
            assert cue in mac, f"macOS note omits {cue}"
            assert cue not in lin, f"{cue} leaked onto non-macOS help"

    def test_the_macos_note_does_not_relabel_the_keystroke(self):
        """Explicit non-goal in the report: no parallel Mac column and no
        glyph relabelling. Cmd is never deliverable to a terminal program,
        and a bare Option glyph would imply the opposite of the point."""
        mac = sc._help_body_for_platform("darwin")
        for glyph in ("⌥", "⌘", "⇧"):   # Option, Cmd, Shift
            assert glyph not in mac, f"relabelled the keystroke with {glyph}"

    def test_the_help_body_carries_no_backslashes(self):
        """[INV-166]: the body is a NON-raw triple-quoted string, so a
        stray backslash is an invalid escape sequence and a SyntaxWarning
        on every import."""
        assert "\\" not in sc._HELP_BODY_MD
        assert "\\" not in sc._HELP_MACOS_ALT_MD


class TestFindFeatureReachesEveryTerminal:
    """Issue #6, second round (funnirudh, macOS Terminal.app): `Ctrl+/` did
    nothing, and nothing else opened Find feature either.

    The binding was `ctrl+slash`, a key name Textual produces ONLY from the
    Kitty keyboard protocol's CSI-u encoding (`ESC [ 47 ; 5 u`). A terminal
    without that protocol sends `Ctrl+/` as the byte 0x1F, which Textual
    reads as `ctrl+underscore`, so the binding never matched. macOS
    Terminal.app is reported to send nothing at all for `Ctrl+/` but the
    same 0x1F for `Ctrl+_` (untestable here: no Mac). There was no menu
    entry either, so on Terminal.app the feature could not be reached
    whichever is true. Pressing the key NAME through the pilot
    skips exactly the step that failed, from bytes to key name — so these
    tests start from the bytes.
    """

    @staticmethod
    def _keys_from(data: str) -> list:
        """What Textual's own parser makes of the bytes a terminal sends."""
        from textual import events
        from textual._xterm_parser import XTermParser
        return [ev for ev in XTermParser().feed(data)
                if isinstance(ev, events.Key)]

    @staticmethod
    def _app():
        app = sc.PlasmidApp()
        app._preload_record = None
        app._preload_demo_record = sc._make_demo_record()
        return app

    def test_the_byte_most_terminals_send_is_bound(self):
        (ev,) = self._keys_from("\x1f")
        assert ev.key == "ctrl+underscore"     # the premise, from Textual
        keys = _action_keys(sc.PlasmidApp).get("find_annotation", set())
        assert ev.key in keys, (
            f"0x1F — what xterm, VTE and Konsole send for Ctrl+/, and what "
            f"Terminal.app sends for Ctrl+_ — parses as {ev.key!r}, but "
            f"find_annotation is bound only to {sorted(keys)}")

    def test_the_kitty_encoding_still_works(self):
        (ev,) = self._keys_from("\x1b[47;5u")
        assert ev.key == "ctrl+slash"
        assert ev.key in _action_keys(sc.PlasmidApp).get(
            "find_annotation", set())

    def test_ctrl_underscore_works_on_a_kitty_terminal_too(self):
        """The help names Ctrl+_ as the alternative. A Kitty-protocol
        terminal reports it as what it physically is, Ctrl+Shift+-, so
        bound only as `ctrl+underscore` the alternative was dead exactly
        where Ctrl+/ already worked."""
        (ev,) = self._keys_from("\x1b[45;6u")
        assert ev.key == "ctrl+shift+minus"
        assert ev.key in _action_keys(sc.PlasmidApp).get(
            "find_annotation", set())

    @pytest.mark.asyncio
    @pytest.mark.parametrize("data", ["\x1f", "\x1b[47;5u", "\x1b[45;6u",
                                      "\x1b[27;5;47~"],
                             ids=["legacy-0x1f", "kitty-ctrl-slash",
                                  "kitty-ctrl-underscore",
                                  "xterm-modifyotherkeys"])
    async def test_the_bytes_open_find_feature(self, monkeypatch, data):
        """End to end from the bytes: parse them as the Linux driver does and
        hand each event to the driver's own `process_message`, so nothing
        between the terminal and the dialog is assumed."""
        monkeypatch.setattr(sc.PlasmidApp, "_skip_seed", True)
        app = self._app()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.25)
            assert app._current_record is not None, "demo plasmid not loaded"
            assert app.screen.id == "_default"
            driver = app._driver
            assert driver is not None
            for ev in self._keys_from(data):
                driver.process_message(ev)
            await pilot.pause()
            await pilot.pause(0.1)
            assert isinstance(app.screen, sc.FeatureSearchModal), (
                f"{data!r} left {type(app.screen).__name__} on screen")
            app.exit()

    @pytest.mark.asyncio
    async def test_the_file_menu_opens_find_feature(self, monkeypatch):
        """The route that needs no key at all, which Terminal.app users had
        no equivalent of."""
        monkeypatch.setattr(sc.PlasmidApp, "_skip_seed", True)
        app = self._app()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.25)
            app.open_menu("File", 0, 1)
            await pilot.pause()
            menu = app.screen
            assert isinstance(menu, sc.DropdownScreen)
            labels = [lbl for lbl, act in menu._items
                      if act == "find_annotation"]
            assert len(labels) == 1, "File menu has no Find feature entry"
            assert "Find feature" in labels[0]
            assert "…" not in labels[0] and "..." not in labels[0]
            menu.dismiss("find_annotation")
            await pilot.pause()
            await pilot.pause(0.1)
            assert isinstance(app.screen, sc.FeatureSearchModal), (
                type(app.screen).__name__)
            app.exit()

    @pytest.mark.asyncio
    async def test_the_command_palette_opens_find_feature(self, monkeypatch):
        """Ctrl+K is a plain Ctrl+letter, so every terminal delivers it: the
        keyboard route that does not depend on Ctrl+/ arriving at all."""
        monkeypatch.setattr(sc.PlasmidApp, "_skip_seed", True)
        app = self._app()
        async with app.run_test(size=(160, 48)) as pilot:
            await pilot.pause()
            await pilot.pause(0.25)
            cmds = [c for c in app.get_system_commands(app.screen)
                    if c.title == "Find feature"]
            assert len(cmds) == 1, "no Find feature in the Ctrl+K palette"
            cmds[0].callback()
            await pilot.pause()
            await pilot.pause(0.1)
            assert isinstance(app.screen, sc.FeatureSearchModal), (
                type(app.screen).__name__)
            app.exit()

    def test_the_help_row_names_both_keys_and_the_menu(self):
        row = next(ln for ln in sc._HELP_BODY_MD.splitlines()
                   if "Find a feature by name" in ln)
        assert "`Ctrl+/`" in row and "`Ctrl+_`" in row, row
        assert "File" in row, row

    def test_the_macos_note_says_what_terminal_app_does_with_ctrl_slash(self):
        mac = sc._HELP_MACOS_ALT_MD
        assert "Ctrl+/" in mac and "Ctrl+_" in mac, mac
        assert "Find feature" in mac, mac


class TestFocusedTextBoxKeepsItsEditingKeys:
    """Issue #36 (funnirudh) — `Delete` on a MacBook is backspace, so the
    documented annotation-delete gesture did nothing and read as a missing
    feature. Aliasing `backspace` onto the same action is the fix, and
    checking what it would collide with turned up [INV-245]: six App-level
    `priority=True` bindings were swallowing keystrokes aimed at the library
    search box, the one text input on the main screen.

    `priority=True` runs an App binding BEFORE the focused widget's own,
    which is what every map/panel shortcut wants. `Input` binds `home`,
    `end`, `delete`, `ctrl+a`, `ctrl+u` and `ctrl+c` for itself — comma-
    joined (`"home,ctrl+a"`, `"delete,ctrl+d"`), which is why a test
    comparing `binding.key` to a bare name never saw the clash. So typing a
    plasmid name could not jump to the start of the line, forward-delete a
    character, select the text or copy it, and `Delete` opened the *delete
    this plasmid* confirm instead.

    `_seq_jump_row_edge` had already written the intended rule down —
    "focus is on a widget that should keep its own Home/End semantics
    (DataTable, Input, the PlasmidMap)" — and enforced it one layer too
    late: the action no-opped, but the keystroke was already spent.
    """

    def _app(self, monkeypatch):
        monkeypatch.setattr(sc.PlasmidApp, "_skip_seed", True)
        monkeypatch.setattr(sc.PlasmidApp, "_skip_splash", True)
        return sc.PlasmidApp()

    # ── the mechanism ────────────────────────────────────────────────────

    def test_binding_key_names_expands_the_comma_form(self):
        """The bug's root: one Binding can carry several keys."""
        assert sc._binding_key_names("home,ctrl+a") == {"home", "ctrl+a"}
        assert sc._binding_key_names("delete") == {"delete"}
        assert sc._binding_key_names(None) == frozenset()
        assert sc._binding_key_names("") == frozenset()

    def test_the_search_box_is_seen_to_own_the_inherited_input_keymap(self):
        """`_SearchInput` declares no BINDINGS of its own — the editing keys
        come from `Input` up the MRO, and are read from Textual rather than
        written down here."""
        from splicecraft_widgets import _SearchInput
        owned = sc._widget_self_bound_keys(_SearchInput)
        for key in ("home", "end", "delete", "backspace", "ctrl+a",
                    "ctrl+u", "ctrl+c"):
            assert key in owned, f"{key} missing from {sorted(owned)}"

    def test_only_single_route_actions_step_aside(self):
        """An action reachable by a key no text box wants keeps its binding.
        `capture_ui_snapshot` is the case: `ctrl+u` collides, `alt+d` and
        `f9` do not, and it is a deliberate global besides (it carries an
        `on_key` fallback so a focused Input cannot swallow it)."""
        keys = sc._priority_binding_keys_for_action(
            sc.PlasmidApp, "capture_ui_snapshot")
        assert {"ctrl+u", "alt+d", "f9"} <= keys, sorted(keys)
        for action, want in (("delete_feature", {"delete"}),
                             ("reset_origin", {"home"}),
                             ("end_of_row", {"end"}),
                             ("select_all", {"ctrl+a"}),
                             ("copy_selection", {"ctrl+c"})):
            got = sc._priority_binding_keys_for_action(sc.PlasmidApp, action)
            assert got == want, f"{action}: {sorted(got)} != {sorted(want)}"

    def test_non_priority_bindings_are_not_mapped(self):
        """Only `priority=True` bindings can steal a keystroke from the
        focused widget, so only those are mapped. A non-priority binding is
        already checked second and must not be treated as a threat."""
        class _Fake:
            BINDINGS = [
                Binding("home", "prio_action", "", priority=True),
                Binding("end", "polite_action", "", priority=False),
            ]
        assert sc._priority_binding_keys_for_action(
            _Fake, "prio_action") == {"home"}
        assert sc._priority_binding_keys_for_action(
            _Fake, "polite_action") == frozenset()

    # ── the behaviour ────────────────────────────────────────────────────

    @pytest.mark.asyncio
    async def test_the_search_box_keeps_its_own_editing_keys(
            self, monkeypatch):
        """Type a plasmid name, then edit it. Each key must change the TEXT
        and fire no app action."""
        from textual.widgets import Input

        app = self._app(monkeypatch)
        fired: "list[str]" = []
        # from 'pUC19' with the cursor after 'pU':
        cases = {
            "delete":    ("pU19",  2),   # forward-delete the 'C'
            "home":      ("pUC19", 0),
            "end":       ("pUC19", 5),
            "ctrl+a":    ("pUC19", 0),   # Input binds "home,ctrl+a"
            "backspace": ("pC19",  1),   # must not delete an annotation
        }
        async with app.run_test(size=(140, 50)) as pilot:
            await pilot.pause()
            for name in ("delete_feature", "reset_origin", "end_of_row",
                         "select_all", "copy_selection"):
                monkeypatch.setattr(
                    app, f"action_{name}",
                    (lambda n: lambda *a, **k: fired.append(n))(name),
                    raising=False)
            search = app.query_one("#lib-search", Input)
            for key, (want_text, want_cursor) in cases.items():
                app.set_focus(search)
                await pilot.pause()
                search.value = "pUC19"
                search.cursor_position = 2
                await pilot.pause()
                fired.clear()
                await pilot.press(key)
                await pilot.pause()
                assert search.value == want_text, (
                    f"{key}: search box reads {search.value!r}, "
                    f"expected {want_text!r}")
                assert search.cursor_position == want_cursor, (
                    f"{key}: cursor at {search.cursor_position}, "
                    f"expected {want_cursor}")
                assert not fired, (
                    f"{key} fired {fired} while the search box had focus")
            app.exit()

    @pytest.mark.asyncio
    async def test_delete_in_the_search_box_does_not_offer_to_delete_a_plasmid(
            self, monkeypatch):
        """The sharpest edge of [INV-245]: `delete_feature` routes to the
        library when focus is in the library, so forward-delete while typing
        put a *delete this plasmid* confirm on screen."""
        from textual.widgets import Input

        app = self._app(monkeypatch)
        async with app.run_test(size=(140, 50)) as pilot:
            await pilot.pause()
            search = app.query_one("#lib-search", Input)
            app.set_focus(search)
            await pilot.pause()
            search.value = "pUC19"
            search.cursor_position = 2
            await pilot.pause()
            depth = len(app.screen_stack)
            await pilot.press("delete")
            await pilot.pause()
            assert len(app.screen_stack) == depth, (
                f"forward-delete opened {type(app.screen).__name__}")
            assert search.value == "pU19", search.value
            app.exit()

    @pytest.mark.asyncio
    async def test_a_deliberate_global_still_fires_from_the_search_box(
            self, monkeypatch):
        """The UI-snapshot capture is diagnostic and must work from
        anywhere — including mid-typing, which is where a user reporting a
        rendering bug actually presses it."""
        from textual.widgets import Input

        app = self._app(monkeypatch)
        fired: "list[str]" = []
        async with app.run_test(size=(140, 50)) as pilot:
            await pilot.pause()
            monkeypatch.setattr(
                app, "action_capture_ui_snapshot",
                lambda *a, **k: fired.append("snap"), raising=False)
            search = app.query_one("#lib-search", Input)
            for key in ("ctrl+u", "alt+d"):
                app.set_focus(search)
                await pilot.pause()
                fired.clear()
                await pilot.press(key)
                await pilot.pause()
                assert fired == ["snap"], f"{key} did not capture: {fired}"
            app.exit()

    @pytest.mark.asyncio
    async def test_the_map_still_gets_every_app_shortcut(self, monkeypatch):
        """The other half of the fix: yielding to a text box must not cost
        the map its shortcuts."""
        app = self._app(monkeypatch)
        fired: "list[str]" = []
        want = {"delete": "delete_feature", "home": "reset_origin",
                "end": "end_of_row", "ctrl+a": "select_all",
                "ctrl+u": "capture_ui_snapshot",
                "ctrl+c": "copy_selection"}
        async with app.run_test(size=(140, 50)) as pilot:
            await pilot.pause()
            for name in set(want.values()):
                monkeypatch.setattr(
                    app, f"action_{name}",
                    (lambda n: lambda *a, **k: fired.append(n))(name),
                    raising=False)
            pm = app.query_one("#plasmid-map", sc.PlasmidMap)
            for key, action in want.items():
                app.set_focus(pm)
                await pilot.pause()
                fired.clear()
                await pilot.press(key)
                await pilot.pause()
                assert fired == [action], (
                    f"{key} on the map fired {fired}, expected [{action!r}]")
            app.exit()


class TestMacDeleteKeyIsNotAliased:
    """Issue #36, the tempting wrong fix. Aliasing `backspace` onto
    `delete_feature` would make the key LABELLED *Delete* on a MacBook
    delete an annotation — and would also arm `Ctrl+H`, the advertised
    History alias, to do the same thing.

    Both send the SAME key name on every terminal without the Kitty
    keyboard protocol: the Mac Delete key is 0x7f and `Ctrl+H` is 0x08, and
    Textual names both `backspace` ([PIT-14]). Pressing a key *name*
    through the pilot cannot see this, so the proof starts from the bytes
    ([INV-241]). The documented answer is the macOS note in the `?` overlay
    plus the feature editor's Delete button, neither of which depends on
    which byte a keycap happens to send.
    """

    def test_ctrl_h_and_the_mac_delete_key_are_the_same_key_name(self):
        """The killing number behind the refusal."""
        from textual._xterm_parser import XTermParser

        def names(data: str) -> "list[str]":
            return [getattr(e, "key", "") for e in XTermParser().feed(data)]

        assert names("\x08") == ["backspace"], "Ctrl+H"
        assert names("\x7f") == ["backspace"], "Mac Delete keycap"
        assert names("\x1b[3~") == ["delete"], "Fn+Delete / full-size ⌦"

    def test_backspace_is_not_bound_to_a_record_changing_action(self):
        """Guard the refusal: no App binding may put `backspace` on an
        action that edits the loaded record."""
        destructive = {"delete_feature", "delete_selection_forward",
                       "delete_selection_backward", "edit_seq"}
        for binding in sc.PlasmidApp.BINDINGS:
            if "backspace" in sc._binding_key_names(
                    getattr(binding, "key", None)):
                assert binding.action not in destructive, (
                    f"backspace is bound to {binding.action!r}; on a legacy "
                    f"terminal Ctrl+H arrives as backspace, so the History "
                    f"alias would run it ([PIT-14])")

    def test_history_is_still_reachable_without_the_kitty_protocol(self):
        """The other side of the same coin — Ctrl+H is only ever a bonus."""
        keys = _action_keys(sc.PlasmidApp).get("show_history", set())
        assert "f6" in keys, sorted(keys)

    def test_the_shared_help_row_carries_the_mac_caveat(self):
        """Issue #36 asked for exactly this: the `Delete` row is where
        someone looking up the annotation gesture lands, and it has to be
        true on the platform they are reading it on. It names the editor
        button too, since that is what works when a keycap does not."""
        row = next(ln for ln in sc._HELP_BODY_MD.splitlines()
                   if ln.startswith("| `Delete` |"))
        assert "Fn`+`Delete" in row, row
        assert "backspace" in row, row
        assert "Delete** button" in row, row
        # The platform-gated section is appended, not interpolated — the
        # shared row must stand on its own on Linux and Windows.
        assert "see below" not in row.lower(), row

    def test_the_macos_section_explains_the_delete_keycap(self):
        mac = sc._HELP_MACOS_ALT_MD
        assert "Fn`+`Delete" in mac, mac
        assert "⌦" in mac, "the full-size Apple keyboard's own forward-delete"
        assert "Ctrl+H" in mac, "why backspace is not an alias"

    def test_the_macos_section_only_renders_on_darwin(self):
        """Issue #32's platform gate, reused. The one-line caveat DOES stay
        in the shared `Delete` row on every platform — #36 asked for it
        there, it is where someone looking the gesture up lands, and
        "on a Mac this is Fn+Delete" is harmless to read on Linux. What is
        gated is the section that explains it at length."""
        heading = "### macOS — `Delete` is `Fn`+`Delete`"
        assert heading in sc._help_body_for_platform("darwin")
        for plat in ("linux", "win32"):
            body = sc._help_body_for_platform(plat)
            assert heading not in body, plat
            assert "⌦" not in body, plat
            # …but the row itself is there, on every platform.
            assert "Fn`+`Delete" in body, plat
