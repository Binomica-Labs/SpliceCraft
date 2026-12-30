"""test_agent_settings_surface — [INV-249].

Agentic control and visibility over the settings surface:

  * every canonical setting is CLASSIFIED — agent-writable, or withheld with a
    reason. The drift guard is the point of this file: a new setting that
    nobody classifies fails the suite instead of silently becoming invisible.
  * a credential's VALUE never leaves the process; only its presence.
  * a withheld key is refused by name and reason (403), never as "unknown".
"""
from __future__ import annotations

import ast
from pathlib import Path

import pytest

import splicecraft as sc


def _schema_keys() -> set[str]:
    """Every key in the hub's canonical `_SETTINGS_SCHEMA`, read from SOURCE.

    Deliberately parsed rather than imported: the guard must describe what the
    tree DECLARES, so that a key added to the schema is caught even if nothing
    has read it at runtime yet."""
    src = Path(sc.__file__).read_text(encoding="utf-8")
    for node in ast.walk(ast.parse(src)):
        if (isinstance(node, ast.AnnAssign)
                and getattr(node.target, "id", "") == "_SETTINGS_SCHEMA"):
            return {k.value for k in node.value.keys}      # type: ignore[union-attr]
    raise AssertionError("_SETTINGS_SCHEMA not found — renamed?")


class TestEverySettingIsClassified:
    """The structural guarantee. Without this, 'full visibility' decays the
    moment somebody adds a key."""

    def test_no_setting_is_unclassified(self):
        schema = _schema_keys()
        classified = (set(sc._AGENT_SETTINGS_ALLOWLIST)
                      | set(sc._AGENT_SETTINGS_WITHHELD))
        missing = sorted(schema - classified)
        assert not missing, (
            f"{len(missing)} setting(s) are neither agent-writable nor "
            f"explicitly withheld: {missing}. Add each to "
            f"_AGENT_SETTINGS_ALLOWLIST (with a validator) or to "
            f"_AGENT_SETTINGS_WITHHELD (with a reason). An unclassified "
            f"setting is invisible to every agent. [INV-249]")

    def test_every_classified_key_is_declared_in_the_schema(self):
        """The reverse direction. A key the agent can write but the hub does
        not declare skips load-time type coercion — `_validate_settings`
        passes unknown keys through, so a corrupt value round-trips instead of
        falling back to its default, and nothing anywhere complains."""
        schema = _schema_keys()
        classified = (set(sc._AGENT_SETTINGS_ALLOWLIST)
                      | set(sc._AGENT_SETTINGS_WITHHELD))
        undeclared = sorted(classified - schema)
        assert not undeclared, (
            f"classified but absent from _SETTINGS_SCHEMA: {undeclared} — "
            f"these bypass load-time validation. [INV-249]")

    def test_nothing_is_both_writable_and_withheld(self):
        both = sorted(set(sc._AGENT_SETTINGS_ALLOWLIST)
                      & set(sc._AGENT_SETTINGS_WITHHELD))
        assert not both, f"contradictory classification: {both}"

    def test_every_trust_key_is_visibly_withheld(self):
        """`_MIGRATE_TRUST_SETTING_KEYS` is the set a RECEIVED migrate archive
        may not decide. The same reasoning makes them un-writable here, and
        `test_audit_2026_12_17.py` already forbids the overlap — this asserts
        the stronger property: each is CLASSIFIED, so an agent is told the key
        exists and why it cannot have it, rather than that it does not exist.

        The first draft of [INV-249] put four of them (`babs_tools_enabled`,
        `babs_autonomy`, `babs_system`, `ot2_autoconnect`) in the ALLOWLIST;
        the drift guard caught it."""
        import splicecraft_backup as sc_backup
        unclassified = sorted(set(sc_backup._MIGRATE_TRUST_SETTING_KEYS)
                              - set(sc._AGENT_SETTINGS_WITHHELD))
        assert not unclassified, (
            f"trust-protected but not visibly withheld: {unclassified}")

    def test_withheld_entries_name_a_known_reason(self):
        known = {"credential", "egress", "target", "capability",
                 "dedicated_endpoint", "internal"}
        for key, (reason, detail) in sc._AGENT_SETTINGS_WITHHELD.items():
            assert reason in known, f"{key}: unknown reason {reason!r}"
            assert detail, f"{key}: empty detail"

    def test_dedicated_endpoint_entries_name_a_real_endpoint(self):
        """A pointer to an endpoint that does not exist is worse than none."""
        handlers = set(sc._state._AGENT_HANDLERS)
        for key, (reason, detail) in sc._AGENT_SETTINGS_WITHHELD.items():
            if reason == "dedicated_endpoint":
                assert detail in handlers, (
                    f"{key} points at {detail!r}, which is not a registered "
                    f"endpoint")


class TestCredentialsNeverLeak:
    """The boundary that matters most."""

    _SECRETS = [k for k, (r, _d) in sc._AGENT_SETTINGS_WITHHELD.items()
                if r == "credential"]

    def test_there_are_credentials_to_protect(self):
        assert self._SECRETS, "no credential keys classified — test is vacuous"

    def test_no_credential_is_writable(self):
        for key in self._SECRETS:
            assert key not in sc._AGENT_SETTINGS_ALLOWLIST, key

    def test_get_settings_never_returns_a_credential_value(self, monkeypatch):
        canary = "SUPER-SECRET-CANARY-VALUE-7f3a"
        monkeypatch.setattr(
            sc._state, "_AGENT_HANDLERS", dict(sc._state._AGENT_HANDLERS),
            raising=False)
        monkeypatch.setattr(
            "splicecraft_agent._get_setting",
            lambda k, d=None: canary if k in self._SECRETS else d)
        body = sc._h_get_settings(None, {})
        assert canary not in repr(body), (
            "a credential value appeared in the get-settings response")
        for key in self._SECRETS:
            assert body["withheld"][key]["configured"] is True

    def test_configured_is_false_when_unset(self, monkeypatch):
        monkeypatch.setattr("splicecraft_agent._get_setting",
                            lambda k, d=None: "   " if k in self._SECRETS
                            else d)
        body = sc._h_get_settings(None, {})
        for key in self._SECRETS:
            assert body["withheld"][key]["configured"] is False, key

    def test_no_length_oracle(self, monkeypatch):
        """Presence only — not length, which is a brute-force hint."""
        monkeypatch.setattr("splicecraft_agent._get_setting",
                            lambda k, d=None: "x" * 97 if k in self._SECRETS
                            else d)
        body = sc._h_get_settings(None, {})
        for key in self._SECRETS:
            assert set(body["withheld"][key]) <= {
                "reason", "detail", "configured"}, body["withheld"][key]
            assert 97 not in body["withheld"][key].values()


class TestWithheldKeysAreRefusedWithAReason:

    @pytest.mark.parametrize("key,reason", [
        ("brave_search_api_key", "credential"),
        ("allow_online_search", "egress"),
        ("searxng_base_url", "egress"),
        ("ot2_host", "target"),
        ("active_parts_bin", "dedicated_endpoint"),
        ("last_seen_version", "internal"),
    ])
    def test_refused_403_by_name_and_reason(self, key, reason):
        body, status = sc._h_set_setting(None, {"key": key, "value": "x"})
        assert status == 403, (key, status)
        assert body["reason"] == reason
        assert key in body["error"]
        assert "unknown setting" not in body["error"].lower(), (
            "a withheld key must not be reported as unknown — that sends the "
            "caller looking for another door ([INV-240])")

    def test_a_genuinely_unknown_key_is_still_400(self):
        body, status = sc._h_set_setting(
            None, {"key": "no_such_setting_xyz", "value": 1})
        assert status == 400 and "unknown setting" in body["error"]

    def test_dedicated_endpoint_refusal_names_the_endpoint(self):
        body, _ = sc._h_set_setting(
            None, {"key": "active_parts_bin", "value": "x"})
        assert "set-active-parts-bin" in body["error"]


class TestNewlyExposedSettingsValidate:
    """The keys this change adds — each must type-check, not just exist."""

    @pytest.mark.parametrize("key", [
        "babs_model", "babs_agent_model", "babs_temp",
        "babs_agent_protocol", "babs_recall", "babs_show_think",
        "babs_model_collection", "babs_learn_slug",
        "experiments_custom_dict",
        "active_labware_collection", "active_protocol_collection",
    ])
    def test_key_is_writable(self, key):
        assert key in sc._AGENT_SETTINGS_ALLOWLIST

    def test_babs_home_is_not_writable(self):
        """It is a filesystem root the app SHELLS — [INV-246]."""
        assert "babs_home" not in sc._AGENT_SETTINGS_ALLOWLIST
        assert sc._AGENT_SETTINGS_WITHHELD["babs_home"][0] == "target"

    @pytest.mark.parametrize("key", ["babs_tools_enabled", "babs_autonomy",
                                     "babs_system", "ot2_autoconnect"])
    def test_capability_keys_are_not_writable(self, key):
        """These arm or steer an actor that ACTS. Same two-key rule as the
        egress gates; they are in `_MIGRATE_TRUST_SETTING_KEYS` for the same
        reason, and the first draft of this change got it wrong."""
        assert key not in sc._AGENT_SETTINGS_ALLOWLIST
        assert sc._AGENT_SETTINGS_WITHHELD[key][0] == "capability"

    @pytest.mark.parametrize("value", ["auto", "native", "json"])
    def test_protocol_accepts_its_vocabulary(self, value):
        v, _d = sc._AGENT_SETTINGS_ALLOWLIST["babs_agent_protocol"]
        cleaned, err = v(value)
        assert err is None and cleaned == value

    def test_protocol_rejects_a_neighbouring_word(self):
        v, _d = sc._AGENT_SETTINGS_ALLOWLIST["babs_agent_protocol"]
        cleaned, err = v("native-tools")
        assert cleaned is None and "native-tools" in err and "auto" in err

    def test_temp_rejects_bool_and_out_of_range(self):
        v, _d = sc._AGENT_SETTINGS_ALLOWLIST["babs_temp"]
        assert v(True)[0] is None, "bool must not pass as a float"
        assert v(99.0)[0] is None
        assert v(0.4) == (0.4, None)

    def test_temp_rejects_nan_and_inf(self):
        v, _d = sc._AGENT_SETTINGS_ALLOWLIST["babs_temp"]
        assert v(float("nan"))[0] is None
        assert v(float("inf"))[0] is None

    def test_text_rejects_control_characters(self):
        v, _d = sc._AGENT_SETTINGS_ALLOWLIST["babs_model"]
        assert v("llama\x07evil")[0] is None
        assert v("qwen2.5:7b") == ("qwen2.5:7b", None)

    def test_text_is_not_silently_rewritten(self):
        """A model tag / prompt must come back EXACTLY as sent or be refused —
        a sanitiser that quietly rewrites it points a job at a model the user
        never named."""
        v, _d = sc._AGENT_SETTINGS_ALLOWLIST["babs_model"]
        text = "registry.example/org/model:v1.2-q4_K_M"
        assert v(text) == (text, None)

    def test_custom_dict_rejects_non_strings(self):
        v, _d = sc._AGENT_SETTINGS_ALLOWLIST["experiments_custom_dict"]
        assert v(["ok", 3])[0] is None
        assert v(["plasmid", "operon"]) == (["plasmid", "operon"], None)


class TestGetSettingsReportsTheWholeSurface:

    def test_withheld_block_is_present_and_nonempty(self):
        body = sc._h_get_settings(None, {})
        assert body["withheld"], "no withheld keys reported"

    def test_writable_list_matches_the_allowlist(self):
        body = sc._h_get_settings(None, {})
        assert body["writable"] == sorted(sc._AGENT_SETTINGS_ALLOWLIST)

    def test_every_schema_key_is_visible_somewhere(self):
        """The user-facing promise: an agent can SEE every setting, even the
        ones it may not write."""
        body = sc._h_get_settings(None, {})
        seen = set(body["settings"]) | set(body["withheld"])
        missing = sorted(_schema_keys() - seen)
        assert not missing, f"invisible to agents: {missing}"


class TestPointerSettingsMustPointAtSomething:
    """[INV-254] — a setting whose VALUE names a local entity may not be aimed
    at one that does not exist.

    `set-setting`'s own refusal text for a withheld `dedicated_endpoint` key
    says that endpoint "does the referential checks this door cannot" — and
    that was true of exactly one key. `active_collection` routes through the
    guarded switch; `active_enzyme_collection` has a dedicated endpoint that
    refuses an unknown name while `set-setting` took one with a 200, and the
    protocol / labware / grammar / model-collection pointers had no check at
    any door.

    It is not inert. `_active_enzyme_allowed_set` reads a MISSING collection
    as `None`, and `None` means "scan the full master catalog" — the hazard
    that function's own docstring names, *"the widest possible answer,
    presented as theirs"*, closed in 2026-09-22 for unresolvable ENZYMES and
    left open for an unresolvable collection NAME.
    """

    @staticmethod
    def _set(key, value):
        import splicecraft_agent as ag
        return sc._state._AGENT_HANDLERS["set-setting"][0](
            None, {"key": key, "value": value})

    # --- the pinned scope ------------------------------------------------
    def test_settings_referents_are_complete(self):
        """Every allowlist key that NAMES something is either checked or
        excused by name. The failure this guards is the one it fixes:
        a rule applied to a fraction of its scope."""
        import splicecraft_agent as ag
        named = {k for k in ag._AGENT_SETTINGS_ALLOWLIST
                 if k.startswith("active_") or k.endswith("_collection")}
        classified = set(ag._AGENT_SETTINGS_REFERENTS) | set(
            ag._AGENT_SETTINGS_NO_REFERENT)
        missing = sorted(named - classified)
        assert not missing, (
            f"allowlist key(s) that name an entity with no referent check "
            f"and no written reason: {missing}")

    def test_no_key_is_both_checked_and_excused(self):
        import splicecraft_agent as ag
        both = sorted(set(ag._AGENT_SETTINGS_REFERENTS)
                      & set(ag._AGENT_SETTINGS_NO_REFERENT))
        assert not both, both

    def test_every_referent_key_is_writable(self):
        """A referent check on a withheld key would be dead code."""
        import splicecraft_agent as ag
        for key in ag._AGENT_SETTINGS_REFERENTS:
            assert key in ag._AGENT_SETTINGS_ALLOWLIST, key

    def test_excuses_are_explained(self):
        import splicecraft_agent as ag
        for key, why in ag._AGENT_SETTINGS_NO_REFERENT.items():
            assert len(why) >= 30, f"{key}: {why!r} says too little"

    # --- the refusal itself ----------------------------------------------
    @pytest.mark.parametrize("key", [
        "active_enzyme_collection", "active_protocol_collection",
        "active_labware_collection", "active_grammar",
        "babs_model_collection",
    ])
    def test_an_unknown_name_is_refused_with_404(self, key):
        out = self._set(key, "NoSuchThing-ZZZ")
        assert isinstance(out, tuple), (
            f"set-setting accepted a dangling {key} pointer")
        body, code = out
        assert code == 404
        assert "NoSuchThing-ZZZ" in body["error"]
        assert body["key"] == key

    @pytest.mark.parametrize("key", [
        "active_enzyme_collection", "active_protocol_collection",
        "active_labware_collection", "babs_model_collection",
    ])
    def test_the_pointer_can_still_be_cleared(self, key):
        """Empty means "none selected" and must stay allowed — the check is
        about aiming at nothing, not about being unset."""
        out = self._set(key, "")
        assert not isinstance(out, tuple), f"clearing {key} was refused: {out}"
        assert out["ok"] is True

    def test_a_real_collection_is_still_accepted(self):
        """The check must not refuse the valid case — driven through the real
        creator and the real resolver, not a patched stand-in, because a stub
        of `_find_protocol_collection` IS the mechanism under test."""
        H = sc._state._AGENT_HANDLERS
        made = H["create-protocol-collection"][0](None, {"name": "ParityBench"})
        assert not isinstance(made, tuple), made
        out = self._set("active_protocol_collection", "ParityBench")
        assert not isinstance(out, tuple), out
        assert out["value"] == "ParityBench"
        # and the dedicated endpoint agrees about what is now active
        got = H["get-active-protocol-collection"][0](None, {})
        assert got["name"] == "ParityBench"

    def test_the_default_grammar_resolves(self):
        """`active_grammar`'s own default must pass its own check, or a
        settings round-trip through the default value would 404."""
        import splicecraft_agent as ag
        _validator, default = ag._AGENT_SETTINGS_ALLOWLIST["active_grammar"]
        resolve, _noun = ag._AGENT_SETTINGS_REFERENTS["active_grammar"]
        assert resolve(default) is not None, (
            f"the default grammar {default!r} does not resolve")

    def test_defaults_of_every_referent_key_are_clearable_or_real(self):
        import splicecraft_agent as ag
        for key, (resolve, _noun) in ag._AGENT_SETTINGS_REFERENTS.items():
            _v, default = ag._AGENT_SETTINGS_ALLOWLIST[key]
            if default:
                assert resolve(default) is not None, (
                    f"{key}'s default {default!r} does not resolve")
