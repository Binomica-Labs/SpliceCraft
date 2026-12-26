# Rough spots an agent actually hits

A companion to `endpoints.md` and `workflows.md`: the traps that bit while
driving a **live session over the HTTP agent API**, plus the ones already
catalogued in `SKILL.md` that are worth repeating because they are the ones
that bite. Provenance tags:

- **[live]** — reproduced against a running `--agent` session: first on 1.3.27
  (2026-12-25), then re-verified endpoint by endpoint on 2026-12-26, which is
  what corrected the `part_circular` shape, the scope of the dry-run synonym
  rejection and the token-file failure mode below. A claim here is a claim
  somebody watched happen; if you find one that isn't, fix it.
- **[SKILL]** — already documented in `SKILL.md` / `endpoints.md`; listed here
  because it is a known failure shape, not because it is missing.

If you hit something that is not on this page, check `GET /tools?filter=<verb>`
first, then add it here.

---

## Connecting and the wire protocol

- **[live]** The token file (`$SPLICECRAFT_DATA_DIR/agent_token`) is **two
  lines, `port\ntoken`** — line 1 is the port, line 2 is the secret. Send only
  line 2 as `Authorization: Bearer …`. Sending line 1 by mistake 401s on every
  endpoint; sending the whole file doesn't even reach the server — a newline is
  illegal in an HTTP header value, so a stdlib client raises
  (`ValueError: Invalid header value`) before it connects. A read-only attach
  publishes `agent_token.readonly` instead and leaves the host's file alone, so
  a hand-rolled client that only looks for `agent_token` will find no session
  while one is in fact serving reads — another reason to prefer
  `splicecraft-cli`, which checks both.
- **[live]** Endpoints live at the **root**: `POST /digest`, not `/api/digest`.
  `/` and `/tools` are the unauthenticated self-describe; `/healthz` is the
  unauthenticated liveness probe.
- **[live]** Reads accept GET-with-query-string **or** POST-with-JSON-body.
  Nested objects (e.g. `{"outer": {"start": …}}` for `span-contains`) only parse
  as a POST JSON body — a query string cannot express them.
- **[live]** Writes are POST-only; `GET` on a write endpoint answers 405 with
  `Allow: POST`, so a pasted URL can't fire a mutation.
- **[SKILL]** Don't hardcode port 6701: if it is busy the daemon walks to the
  next free port (only an explicit `--agent-port` is never moved). Prefer
  `splicecraft-cli` — it discovers the session from the token file, sends the
  token itself, and exits 0 exactly when connected.
- **[live]** A daemon started with `&` from a script's shell dies when that
  shell exits. Start long-running sessions as a persistent process, then poll
  `splicecraft-cli status` until it answers.
- **[SKILL]** `/healthz` 200 while `status` 401s means some *other* process
  took the port the token file names — not a bad token.
- **[SKILL]** On a `--read-only` attach (a GUI session is open elsewhere) every
  write 409s and names the lock-holder PID; twelve read endpoints
  (`get-sequence`, `plasmid-overview`, `features`, `get-feature`,
  `find-feature`, `list-restriction-sites`, `find-orfs`, `simulate-gel`,
  `get-history`, `check-acceptor-vector`, `export-region`, `list-features`)
  accept `{"entry": name, "collection": …}` and answer about that library entry
  without touching the canvas. Check `status.read_only` / `lock_holder_pid`
  first instead of discovering the mode from a 409.

## Coordinates and reads

- **[live]** JSON coordinates are **0-based, end-exclusive, forward strand**;
  the `splicecraft-cli` human output is **1-based inclusive**. Don't mix the two
  in one calculation — take JSON, convert once at the end. Show humans
  `start+1..end`.
- **[SKILL]** `end < start` means the feature crosses the origin; never compute
  `end - start` for length — read `length` / `wraps`. Never hand-roll
  `a <= x < b` for containment on a circle — use `span-contains` (the linear form
  reports every base of an origin-spanning feature as outside it).
- **[SKILL]** `features` with nothing loaded returns
  `200 {"ok": true, "features": []}` — indistinguishable from a loaded plasmid
  with no annotations. Check `status.loaded` before believing an empty read.
- **[live]** `find-orfs` takes **`min_aa`** (amino acids); `min_length` / `min_bp`
  are rejected 400 so a unit mix-up can't silently return a default.
- **[SKILL]** An unknown enzyme name is a **400, never an empty site list** — a
  typo must not read as "no sites here".

## HTTP 200 that is not a success

Check the HTTP status **and** `ok` **and**, on simulate/assembly endpoints, the
nested `result`:

- **[live]** `simulate-golden-gate` / `simulate-gibson` answer HTTP 200 with
  `ok: false` and the chemistry failure in `result.errors` (e.g. "part 1
  released 0 fragment(s) when cut with BsaI").
- **[live]** BsaI is `GGTCTC(1/5)`: the top-strand cut is **1 nt after** the
  recognition site, so a 4-nt overhang needs a **1-bp spacer between site and
  overhang** (`GGTCTC` + `N` + `AATG` + insert + `GCTT` + `N` + `GAGACC`).
  Skipping the spacer shifts the overhang by one base and the circle won't
  close.
- **[SKILL]** `verify-against-reads` `identity_pct` is whole-alignment
  BLAST-style: a perfect 800 bp Sanger read of a 5 kb plasmid scores ~16%.
  Judge on `covered_identity_pct` / `uncovered_spans`. A depth-1 Plasmidsaurus
  consensus consenses a mixed population to wild type — use
  `analyse-read-heterogeneity` for "is this culture one thing?".
- **[SKILL]** `golden-gate-assemble` / `traditional-clone` with `ok: true` but no
  `carry_annotations: true` save a **feature-bare** product — check
  `carried` / `carry_warnings`. `transfer-annotations`' `count` must be read with
  `skipped` (default `min_len` 30 drops promoters, RBS, overhangs before the
  search).
- **[SKILL]** `design-guides`: `offtarget_searched_bp: 0` means **no off-target
  claim was made** — silence is not "clean". `plan-gateway`'s `ok: true` means
  "well-formed reaction", not "here is your plasmid": `product.bp` is absent
  and `frame.certified` is always `false`.
- **[live]** `export-region {kind: "protein"}` returns a `basis` block —
  `frame_1_forward` means no CDS annotation matched the span and frame 1 was
  **assumed**. Never infer the frame from the protein string.
- **[SKILL]** `bulk-import-folder` scans the top level only unless
  `recursive: true`; `n_imported: 0, n_failed: 0` can mean "everything one
  level down" — read `notices`. `simulate-pcr` binding is exact-match, not
  thermodynamic; `scan-promoters` / `rbs-strength` rank candidates, they do not
  predict rates.

## Dry-run keys differ per endpoint — the wrong key is a silent no-op

| Endpoint | Commit key | Dry-run by default? |
|---|---|---|
| `transfer-annotations`, `annotate-from-presets`, `recover-qualifiers-from-dna` | `{"apply": true}` | yes |
| `recover-history-from-dna` | `{"dry_run": false}` — **`apply` is ignored** | yes |
| `apply-gff3` | none — **writes on the first call** (no `applied` field) | no |

On the **first row only**, a truthy `commit` / `write` / `persist` is rejected
400 rather than silently previewing. Those three endpoints guard the synonyms
explicitly; **the other two do not** — `recover-history-from-dna` answers
`200` with `ignored: ["commit"]` and stays a dry run, which is exactly the
silent preview you were trying to avoid. Don't rely on a wrong key being
caught: look up the commit key per endpoint, then check the `applied` field
where one exists. Reporting a preview as a completed action is a real failure
mode, and so is the reverse for `apply-gff3`.

Unknown keys are **soft** by default across the API (echoed in `ignored`,
never 400) so that a caller written against a newer schema keeps working. The
exception is a routing/selection param — one that would change *where* or
*how* the operation applies (`collection`, `enzyme`, `orientation`,
`carry_annotations`, `part_circular`, …) — which fails loud on any endpoint
that doesn't implement it. **So: a 200 does not mean every key you sent was
understood. Read `ignored`.**

## Writes, state, and targeting

- **[SKILL]** Dirty canvas 409s `load-entry` / `fetch` / `new-plasmid` /
  `replace-sequence` until `save` or `discard-changes`; `add-feature(s)` is
  exempt (additive edits). `{"force": true}` **in the JSON body** discards
  unsaved edits — ask the human first; `?force=1` in a query string is silently
  ignored on writes.
- **[live]** A response's own vocabulary is not always accepted back as a
  request. `new-plasmid` answers `{"topology": "circular"|"linear"}` and takes
  `circular: true`; both spellings work from v1.3.28 on, and passing the two
  with different meanings is a 400 — but on an older build `topology` was a
  soft unknown, so `{"topology": "circular"}` quietly built a **linear**
  plasmid and said so only in `ignored` ([INV-247]). When you round-trip a
  response into the next call, check `ignored` and the field you meant to set.
- **[SKILL]** `rename-plasmid`, `set-plasmid-status`, `delete-from-library` and
  `diff-plasmid`'s lookup act on the **active collection only**, whatever name
  you pass — `set-active-collection` first, or use `search-library`. Silent
  wrong-target is the hazard.
- **[SKILL]** Batch loops: a from-scratch `.dna` carries no name packet, so
  every such record loads as id `Cloned` and the library dedups by id — each
  `add-current-to-library` silently **replaces** the previous entry. Pass a
  unique `{id}` (scrubbed to `[A-Za-z0-9_-]`, 32 chars) and a spaced `{name}`
  per build.
- **[SKILL]** Rate limit ~30 ops/s (burst 60), **writes cost double**; on 429
  back off by `retry_after`. Prefer the bulk endpoints (`add-features`,
  `copy-plasmids`, `move-plasmids`, `delete-primers`) — one locked save, one
  outcome. Retryable writes take `--idempotency-key`: same key + same body
  within 60 s replays the original response stamped `_idempotent_replay: true`;
  same key + different body → 409, nothing done.
- **[SKILL]** 503 + `retry_after` is the heavy-endpoint concurrency cap —
  nothing ran; don't fan heavy calls out in parallel (`find-orfs`,
  `list-restriction-sites`, `diff-plasmid`, `fold-rna`, `lint-synthesis`,
  `design-rbs` are all on that list).
- **[SKILL]** `delete-from-library` matches by **name** (one call can remove
  several); `restore-deleted-plasmid` undoes the most recent deletion but 409s
  if the active collection changed since. A deleted *collection* is not
  recoverable. There is deliberately no master-wipe endpoint — don't offer one.

## Safety and sandboxing

- **[SKILL]** Write through the API only — never hand-edit `collections.json` /
  `plasmid_library.json` / blobs. Validation, atomic replace and backup rotation
  live in the app.
- **[live]** Sandbox experiments with `SPLICECRAFT_DATA_DIR=/abs/path` (no
  whitespace) — it redirects **both** the app and the CLI from one value. Verify
  on the *filesystem* that the daemon created its own `collections.json` in the
  named dir (no endpoint reports the data dir). Never `SPLICECRAFT_SKIP_LOCK=1`
  (defeats the single-instance lock; concurrent instances can corrupt the
  library cache) and never `SPLICECRAFT_DEMO` (ignores your sandbox variable).
  Never `import splicecraft` in a scratch script against the real data dir.
- **[SKILL]** Egress is 403-gated behind **two independent settings the agent
  cannot self-enable** — name the right one in the refusal: `allow_online_search`
  gates `blast-online` / `hmmer-web`; `allow_online_lookups` gates
  `fpbase-search`, `uniprot-search`, `literature-search`, `genbank-search`,
  `wikipedia-search`, `web-search`, `patent-search`, `taxon-search`, `read-url`,
  `learn-start`, `ingest-url`, `recall-knowledge {web:true}`. `fetch` (NCBI by
  accession) and in-process `blast` never leave the machine and are ungated.
- **[SKILL]** `ot2-run` and `ot2-position-check` move a real Opentrons OT-2 —
  both need `{"confirm": true}` **and** a passing analysis. Canonical chain:
  `ot2-plate-map` / `ot2-normalize` → `ot2-compile` → `ot2-analyze` →
  `ot2-position-check` → `ot2-run`. Never pass `confirm` unless the human asked
  for the run.
- **[live]** `shutdown` / `restart` are headless-only (409 in a GUI `--agent`
  session). Shut down sessions *you* started with
  `splicecraft-cli call shutdown --json '{}'` so pending writes flush; leave
  the user's own session running. `restore-backup` overwrites user data (it
  takes a fresh backup first) — only on explicit request, naming which backup.

## Cloning and primers

- **[live]** `simulate-golden-gate`: parts may be given in any order (overhangs
  set the order) but each must release **exactly one fragment** — flank it with
  two inward-facing Type IIS sites. Parts are digested as **linear** unless you
  declare otherwise: a whole circular plasmid whose cassette spans bp 0 releases
  its **backbone** as the "part", with `ok: true`. Check `parts_released`, or
  declare the topology with **`part_circular: [bool, …]` — a list, one entry
  per part, in part order**. A bare `part_circular: true` is a 400; so is a
  list whose length doesn't match `parts`. A part declared circular that
  releases two fragments is refused naming both, rather than one being picked
  by size.
- **[live]** `part_circular` is read identically by `simulate-golden-gate` and
  `golden-gate-assemble` — the preview and the save cannot disagree about a
  part's topology ([INV-247]; before v1.3.28 the save silently dropped the key
  and built, `ok: true`, the design the preview had just refused as
  ambiguous). Any *other* endpoint refuses `part_circular` with a 400 rather
  than ignoring it.
- **[SKILL]** `simulate-traditional-cloning` returns **every** compatible
  product (vector fragment × insert fragment × orientation) and refuses to
  pick — choose by what the fragment carries (origin, resistance marker),
  never by size. Read `self_ligation` on the chosen product:
  `vector_self_closes` (expect background colonies), `double_insert`,
  `orientation_ambiguous`. A circular vector/insert must cut exactly twice;
  Type IIS enzymes are refused for the insert.
- **[SKILL]** `domesticate-part` / `assemble-into-entry-vector` **422 (fail
  loud)** rather than emit a stub construct — treat the 422 as information, don't
  route around it. For `lint-synthesis` on an acceptor *vector*, pass
  `acceptor_enzymes`, not `forbidden_enzymes`.
- **[live]** `amplify-feature` / `design-primers`: always surface
  `binds_as_designed` and `other_sites` — a primer that anneals somewhere else
  is a wrong experiment. A Tm is only comparable under the same conditions:
  pass `tm_profile: "benchling_compatible"` when the user quotes Benchling Tms
  (`list-tm-profiles` lists the conditions); never convert one tool's Tm to
  another's by hand.
- **[SKILL]** `check-primer-pair`: for a tailed primer pass its 3' annealing
  arm as `forward_binding` / `reverse_binding`, otherwise the tail is scored as
  mismatches. Report `pair.product.product_bp` (the band on the gel, tails
  included); `single_product: null` means the search was capped, not unique.
  `update-stored-primer` (library record: rename / status / cart flag) is a
  **different endpoint** from `update-primer` (a `primer_bind` feature on the
  canvas, takes `idx`).
