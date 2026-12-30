# Agent API

`splicecraft --agent` (alias `--agent-api`) exposes a localhost JSON
HTTP API with bearer-token auth, covering every GUI action external
AI agents need. The server binds `127.0.0.1` only and rejects any
request whose `Host` header isn't loopback (`127.0.0.1` / `localhost`
/ `::1`) — a DNS-rebinding defense, so a browser page can't reach the
API even to enumerate endpoints.

## Why it exists

Local AI coding agents (Claude Code, Cursor, aider, hand-rolled
scripts) work best when they can *do* things in the user's existing
environment, not just generate text. SpliceCraft's agent API lets an
agent drive the running GUI session through the side-door without
leaving its terminal.

## Quick start

```bash
splicecraft --agent                  # default port 6701
splicecraft --agent --agent-port 6800  # alternative port
splicecraft --headless               # agent API only, NO terminal UI (CI / no-pty)
splicecraft --agent --read-only      # attach ALONGSIDE a running GUI (reads only)
splicecraft --workbench-dir ./ui     # ALSO serve a browser UI from this origin
```

### Driving the API from a browser (`--workbench-dir`)

A browser cannot call this API from any other origin. There is no CORS
handling by default, and that is deliberate: the server binds loopback and
every endpoint wants a bearer token the page has no way to read.

`--workbench-dir PATH` serves a local single-page UI from **the API's own
origin**, which removes both problems at once — no preflight, and no token to
copy by hand. It implies `--agent`, and refuses at startup if `PATH` is
missing or is not a directory.

```bash
splicecraft --workbench-dir ./ui --headless
curl -s http://127.0.0.1:6701/            # index.html, token injected
curl -s http://127.0.0.1:6701/status -H "Authorization: Bearer $TOKEN"
```

- `GET /` serves `index.html`; any other asset-shaped path serves that file.
- The bearer token is injected into every served `.html` as one global:
  `window.SPLICECRAFT = {token, version, data_dir}`. `data_dir` is the data
  directory the session will read and write, home-scrubbed to `~/…` — so a
  page can say *which* library it is about to touch before its first API
  call. (It is the path, not the basename: the basename is the literal string
  `splicecraft` on every default install and every `XDG_DATA_HOME`
  relocation alike.)
- Content types come from a fixed allow-list: `.html .js .mjs .wasm .css
  .json .map .webmanifest .png .svg .ico .gif .jpg .jpeg .webp .woff2 .woff
  .ttf .pdb .cif .mmcif .bcif`. **Anything else is a 415** listing what *is*
  servable, never a guessed `application/octet-stream` — and never
  `mimetypes`, whose map depends on the machine's `/etc/mime.types`, so the
  same bundle would be served with different types on two laptops. The four
  structure formats are there so a page that draws molecular coordinates can
  serve them from its own bundle instead of staging each one inside a `.json`
  wrapper; all four are inert types, and every asset response carries
  `X-Content-Type-Options: nosniff` so the browser honours the map rather
  than sniffing a file into something executable.
- A path that resolves outside the directory, a non-regular file (a FIFO,
  socket or device), or a file over 32 MiB is a 404 with no detail — this
  route answers before the token check, so a specific message would be an
  unauthenticated filesystem oracle. The log line carries the reason for
  whoever is running the server, and an escape out of the bundle is logged as
  a WARNING, because that one usually means the bundle is mis-assembled
  rather than the request mistyped.
- **A symlink is followed; confinement is checked on the resolved target.**
  So a symlinked asset, or a path through a symlinked subdirectory, is served
  when the target is inside the bundle and refused when it is not:

  | spelling | result |
  |---|---|
  | symlinked file → inside the bundle | served |
  | symlinked file → outside | 404 |
  | path through a symlinked directory → inside | served |
  | path through a symlinked directory → outside | 404 |
  | `../../../etc/hostname` | refused before the filesystem |

  (Through v1.3.13 this was documented the other way round — "a symlinked
  asset is refused even when it points inside" — which was never what the
  code did. The security property was never the one in doubt: resolving
  first and confining the target is the stronger check, and it is what runs.)
  A symlink in the bundle whose target is *outside* draws a note at startup,
  naming the link and where it points, because every asset under it 404s and
  from the browser that is indistinguishable from a build that did not run.
- **A root that contains your data directory is refused at startup.** `.json`
  is servable and assets answer before the token check, so
  `--workbench-dir ~` would publish `library.json` to any local process that
  can reach the port. A home directory or a filesystem root is refused for the
  same reason. A *subdirectory* of the data dir is fine — confinement means it
  exposes only itself.
- **Endpoints always win.** A request is only treated as an asset if its last
  path component contains a dot, and never if the endpoint registry knows the
  name. So `/status` is still the endpoint and a mistyped `/stattus` still
  returns the endpoint list.

**What serving the token costs.** `GET /` has to answer before the page has a
token, so that one route is unauthenticated. A process running as *you* could
already read the token file; a process running as **another local user** can
reach loopback but cannot read a mode-600 file, so for that case this does
widen exposure. It is opt-in, it is logged at startup, and the `Host`
anti-rebinding check still applies. Do not pass this flag on a shared machine.

### A dev server instead (`--cors-origin`)

For hot-reloading development, `--cors-origin ORIGIN` allows browser calls
from exactly one origin:

```bash
splicecraft --cors-origin http://localhost:5173 --headless
```

It adds `OPTIONS` preflight support and `Access-Control-Allow-{Origin,Headers,
Methods}` for that origin and no other. **Never a wildcard** — `*` is refused
at startup, as is anything that is not a bare `scheme://host[:port]`. Without
this flag no `Access-Control-*` header is emitted anywhere and `OPTIONS`
returns 405.

The value is normalised at startup to the serialisation a browser actually
sends (RFC 6454): scheme and host lower-cased, a default port dropped. So
`--cors-origin HTTP://LocalHost:5173` and `http://localhost:80` work rather
than matching nothing — the comparison against the request's `Origin` is exact
equality, so an un-normalised value would look accepted and silently never
fire. `Vary: Origin` is sent on every response whenever the flag is set,
matched or not, so no cache can hand one origin's headers to another.

### Attaching while the GUI is open (`--read-only`)

The data dir is single-instance-locked for cache coherence, so an ordinary
`--agent` launch **refuses to start** while the GUI holds it. That used to mean
an agent could not look at the library at all during a session — and the way
round it was hand-parsing `collections.json` and `plasmid_blobs/*.gb`, which is
exactly what this API exists to prevent.

`--read-only` attaches without taking the lock. It serves every endpoint
`tools` reports as `write: false` and refuses every `write: true` one with
**409**, naming the PID that holds the lock so you know what to quit:

```json
{"error": "endpoint 'add-current-to-library' writes, and this SpliceCraft is
  attached --read-only while PID 4242 holds the data-dir lock. …",
 "read_only": true, "endpoint": "add-current-to-library", "holder_pid": 4242}
```

`status` reports the mode up front: `read_only` (a boolean) and
`lock_holder_pid` (the PID this session read out of the data-dir lockfile when
it attached, or `null`). Before v1.3.14 a served UI could only discover it by
attempting a write and catching the 409, so every write-shaped control was
either optimistic — click, fail, apologise — or disabled for everyone. The
PID is the same one the per-endpoint refusal names (it is recorded once at
attach and deliberately not re-read, so the two cannot disagree); it is
advisory, and `null` in an ordinary read-write session, which holds the lock
itself.

It implies `--headless` (a second TUI over one data dir is what the lock
prevents, and it would render caches that go stale the moment the GUI saves),
and it publishes its port + token to **`agent_token.readonly`**, not
`agent_token` — a guest must never repoint, or on quit delete, the host's
side-door. `splicecraft-cli` prefers the host token and falls back to the
guest, so `splicecraft-cli status` finds a read-only session with no flags;
set `SPLICECRAFT_READ_ONLY=1` to pin the guest when both exist. If the default
port is busy it walks the next few (a pinned `--agent-port` is never moved).

Refusing writes is the *legible* half of the guarantee. The half that actually
protects the data is that a read-only process never arms the save-authorisation
chokepoint at all, so any `_save_*` reaching it raises — and for the same
reason the launch-time collection / primer / parts-bin / project migrations are
skipped rather than attempted. The process holding the lock owns those mirrors;
the guest reads what the host wrote. Attaching leaves every data file
byte-identical.

`--headless` (alias `--agent-headless`, or env `SPLICECRAFT_HEADLESS=1`)
runs the JSON API under Textual's headless driver — no pty required, so
it backgrounds cleanly in CI / agent contexts (no `script -qfc` wrapper).
It implies `--agent`, prints a `SpliceCraft agent API ready on …` line to
stdout once the socket is accepting connections, and serves the same
endpoints as the UI launch. For readiness, poll the unauthenticated
`GET /healthz` (returns `{ok, status:"ready", version, headless}`)
instead of racing the token-file write + first real call.

A long-running daemon keeps serving the code it launched with, so after a
`splicecraft update` in another terminal it silently runs stale. `status`
surfaces this: it reports `installed_version` (what's on disk now) next to
the running `version`, plus a `stale` boolean (`installed_version` is `null`
when it can't be read, e.g. running from a source checkout). Every
authenticated response also carries a `_stale` warning when the running
version is behind, so you notice without polling `status` (the pre-auth
`/healthz` and `/tools` probes are served ahead of that stamp, so they stay
bare). A **headless** daemon can `POST /restart`
itself — it re-execs and the API returns on the same port (poll `/healthz`);
a GUI `--agent` session refuses (it would lose its live view — restart it
manually).

To stop a headless daemon, `POST /shutdown` rather than killing it. The app
quits through its normal teardown, so pending collection-sync and settings
writes are flushed, in-flight workers are drained, and the data-dir lock is
released; a `SIGKILL` skips all of that. The reply returns immediately and
the process exits about half a second later, so poll the returned `pid` (or
the port) to confirm — don't expect the socket to outlive the response. It
refuses with `409` when the canvas has unsaved edits (pass `{"force": true}`
to quit anyway), and, like `restart`, refuses on a GUI `--agent` session,
which has a keyboard and its own quit flow. Note that `--agent` already
auto-headlesses when it has no controlling TTY, so a daemon launched from
an agent context is eligible.

The server writes a token file at
`<DATA_DIR>/agent_token` containing the port + bearer token on the
first two lines. Hand the token to any client that needs to call the
API; the [CLI sidecar](cli.md) reads this file automatically.

```bash
# manual cURL
TOKEN=$(tail -1 ~/.local/share/splicecraft/agent_token)
PORT=$(head -1 ~/.local/share/splicecraft/agent_token)
curl -s -H "Authorization: Bearer $TOKEN" \
     -X POST -H "Content-Type: application/json" \
     -d '{"accession":"L09137"}' \
     http://127.0.0.1:$PORT/fetch
```

## Endpoint inventory

~324 endpoints across:

- **Records** — `new-plasmid` (create from a raw sequence, the Ctrl+N
  flow; pass `parts: [[start, end], …]` on a feature to author a SPLICED
  gene, written as a GenBank `join(...)` — its `end > n` wrap convention
  still works beside that), `set-origin` / `reverse-complement` (the whole
  record reframes behind Alt+Shift+O / Alt+Shift+R: every feature is
  re-framed per part so spliced exons and origin wraps survive, both are
  undoable with `undo`, both CLEAR stored alignments because every
  coordinate moved, and `set-origin` refuses a linear molecule `422` —
  rotating one would join two ends that are not joined), get / set
  sequence, add / update / delete
  features (with the full
  arrow type — forward ▶ / reverse ◀ / arrowless / double-stranded ◀▶ —
  plus colour and arbitrary GenBank qualifiers, matching the Insert/Edit
  Feature dialog. **Colour takes whatever `list-features` reports** — hex
  (`#1f77b4`) or the terminal-palette form a GUI-drawn feature stores
  (`color(160)`), normalised to hex on the way in, so a read-features /
  write-features loop round-trips instead of refusing its own reader's
  output; `add-features` inserts MANY at once under one lock + one
  dirty-check; `name` is accepted as a synonym of `label` on add-feature and
  update-feature), list features (`features`, alias `list-features`), find ORFs
  (length cutoff in AMINO ACIDS —
  `min_aa`; `min_length`/`min_bp` are rejected so a bp-vs-aa mix-up can't
  silently return a default-length result. Each ORF carries `start`, `end`,
  `strand`, `length_aa`, `aa_seq`, plus `nt_len` — the exact coding length in
  bases INCLUDING the stop codon when there is one — `has_stop`, and
  `exceeds_one_lap`. **Take length from
  `nt_len` / `length_aa`, never from `end - start`:** on a circular plasmid a
  frame can run a full lap or more without an in-frame stop, and no
  start/end pair on an n-bp circle can express that. Such an ORF sets
  `exceeds_one_lap: true` and has its span pinned to the near-full circle.
  A frame with NO in-frame stop anywhere on the molecule sets
  `has_stop: false`; for it every codon is a residue, so `nt_len` is
  `length_aa * 3` rather than `(length_aa + 1) * 3`),
  `undo` / `redo` the last edit,
  `discard-changes` (revert the canvas to its library-stored copy / clear a
  stuck-dirty flag so the next load / new-plasmid proceeds without `force`),
  transfer annotations, apply GFF3 features to the loaded record
  (`apply-gff3`).
- **Workflows (one call each)** — `plasmid-overview` (the loaded plasmid's
  name, length, topology, every feature, and every enzyme that cuts it exactly
  once with the feature(s) that cut lands in — or a LIBRARY ENTRY's, with
  `{entry}`, without loading it: see
  [Reading a library entry without loading it](#reading-a-library-entry-without-loading-it-entry));
  `find-feature` `{name, type?, max_seq?, entry?}` (a feature by NAME — forgiving of case, spacing, hyphens and Greek
  letters, best match first — with its coordinates both ways: 0-based
  end-exclusive `start`/`end` as every endpoint takes them, plus 1-based
  `start_1based`/`end_1based`; its own sequence 5'→3' on its strand, spliced
  parts joined; for a CDS the translation of the bases as they stand, with
  `translation_matches_annotation` when the file carries a /translation, and
  `protein` — the protein as the CDS's own annotation reads it. The two differ
  only at residue 1 of a CDS whose GTG / TTG start the file declares as Met
  (its `/translation` begins M and agrees with the bases over its N-terminus,
  or a `/transl_except` puts Met there): then `translation` keeps the codon
  table's letter, `protein` has M, and `initiator` says so —
  `{codon, codon_reads, declared_by: "translation" | "transl_except"}`; and
  `unique_cutters_inside` — every enzyme that cuts the whole plasmid once with
  that cut inside the feature, as `[{enzyme, cut_bp}]`);
  `amplify-feature` `{name | idx, type?, target_tm?}` (binding-only PCR primers
  that amplify one feature end to end — across the origin and on either
  strand — then locate each primer on the whole plasmid: `binds_as_designed`,
  `other_sites` ≥80% that could misprime, and `primer_at_feature_start`, which
  for a − strand feature is the REVERSE primer). `plasmid-overview`'s
  `unique_cutters` is grouped by the feature each cut falls in —
  `{label: [{enzyme, cut_bp}]}`, plus "(outside every feature)", with
  `unique_cutter_count` alongside — so "which enzymes cut once inside X" is
  a lookup. An ambiguous name is a 409
  listing candidates to pick by `idx`. All read-only; they exist so a client
  gets exact numbers without chaining endpoints and copying coordinates
  between them.
- **Files** — load (chromosome-scale safe via the path-based loader;
  supports `.gb` / `.gbk` / `.genbank` / `.dna` / `.embl` /
  FASTA / `.ab1` / single-record `.fastq` / `.gff3`),
  export GenBank / GFF3 / FASTA / EMBL / CommercialSaaS `.dna`
  (symlink-guarded), bulk import a folder (`bulk-import-folder` answers
  `422` / `ok: false` when every file failed, and then creates no collection,
  so a retry is not met with a 409; when only some failed it is `ok: true`
  with `partial: true`, the `failures` and a `warnings` line). **The scan is
  the TOP LEVEL of the folder only unless `recursive: true`** (on
  `bulk-import-folder` and `create-collection` alike; it must be a real
  boolean, else `400`). A recursive walk skips hidden and `__MACOSX` folders,
  never enters a symlinked folder (it names it in `notices`), stops at a
  500-folder budget and says so, as it does for a subfolder it could not
  read; `failures[].path` is relative to the chosen folder (`a/bad.gb`), and
  the response echoes `recursive`. The `422` carries the same split as a
  success: `n_failed` / `failures` count files, `notices` the rest. `n_failed` and
  `failures` count FILES; anything that is a property of the folder rather
  than of a file arrives in `notices` (a string list) and leaves `n_failed`
  at 0 and `partial` unset. Two notices exist: a subfolder that holds files
  the scan would have taken ("… were NOT imported … select each subfolder
  individually", issue #31 — it names the subfolders and counts the files,
  and stays silent when a subfolder holds nothing importable), and the
  `_BULK_IMPORT_MAX_FILES` entry cap. A folder whose records all sit one
  level down therefore answers `422` with the subfolder named, instead of
  the pre-1.3.20 "0 imported, 0 failures" silence. `create-collection`
  carries the same `notices` beside its own `n_failures`/`failures`, and,
  given a `folder` that yields nothing, now also answers `422` and creates
  no collection (it used to create an empty one, so the retry was a `409`);
  without a `folder` it still creates an empty collection. Also
  bulk export a
  collection — to any of those formats or a circular-map image
  (`png` / `svg`) — via `bulk-export-collection`, or export the
  LOADED plasmid's circular map alone (`png` / `svg`) via
  `export-map-image`, or extract an arbitrary REGION as text via
  `export-region` (issue #29): `{start, end, kind?}` where `kind` is `nt`
  (bases + a one-record `fasta`), `protein` (the translation **plus a
  `basis` block saying how the frame was chosen** — `cds_annotation` takes
  strand / `codon_start` / exons / `transl_table` from a feature whose span
  the region exactly matches, otherwise `frame_1_forward`, and
  `basis.trailing_partial_codon` counts bases dropped at the 3' end) or
  `genbank` (a LINEAR record with annotations clipped and rebased). It is
  read-only: it returns the text and writes no file. `end < start` means
  across the origin and is refused on a linear molecule. **Never infer the
  reading frame from a bare `protein` string — read `basis`.**
- **Gateway (recombinational) cloning** — `plan-gateway`
  (`{reaction: "BP"|"LR", molecules: [m1, m2]}`, each `m` either
  `{name, sequence, features}` or `{entry}`) validates the reaction and
  reports its STRUCTURE: inferred roles, the 1↔1/2↔2 pairing, the
  transferring cassette, the dropout, the backbone and the byproduct. It
  **does not emit product DNA** — `sequence_simulation.available` is
  `false`, `product.bp` is absent (only the exact
  `bp_excluding_junctions`), and `frame.certified` is always `false`,
  because the product att sites are hybrids this build cannot size and
  nothing is invented to fill the gap. att sites come from ANNOTATION; an
  unannotated vector is refused with instructions. Read-only.
- **Homology-directed cloning (In-Fusion)** — `design-infusion-primers`
  (`{vector, insert, start, end, homology_bp?, target_tm?}`) returns insert
  primers tailed with the LINEARIZED vector's own two ends, plus the
  `amplicon` it predicts and `product_len`. It does not choose where to open
  the vector — that is a design decision the call cannot see. The arms are
  named, because swapping them still assembles, with the insert BACKWARDS.
  `simulate-infusion` (`{vector, amplicon, homology_bp?}`) closes the
  circle; it delegates to the Gibson engine and declares it
  (`engine: "gibson"`), and a junction below `homology_bp` FAILS the
  assembly rather than producing a shorter product. Both read-only.
- **Library + collections** — list, search across collections,
  load an entry by name or id (`load-entry` resolves cross-collection:
  active collection first, then the others; pass `collection` to
  disambiguate), rename a plasmid's display name (`rename-plasmid` —
  fixes a name that got slugged to underscores), delete entries,
  copy-plasmid (copy an entry into another collection, name + features
  intact, in one call), move-plasmid (RELOCATE an entry between
  collections atomically — no copy-then-delete data-loss round-trip;
  handles the active collection on either side, re-staging the live
  library mirror), copy-plasmids / move-plasmids (the BULK form — a
  whole `{names:[…]}` list into one collection in a single locked save,
  the machine-friendly path that sidesteps the rate limiter; per-item
  results report copied/moved, not_found, ambiguous, and conflict, never
  silently renaming or dropping). A move is committed to the collections
  file first; if refreshing the live library mirror then fails, the move
  answers `ok: true` with a `warnings` entry saying so (the same holds for
  `move-part`) instead of reporting a failure for a move that happened.
  Create / rename / delete collections (deleting the ACTIVE one switches to
  the next and returns it as `active`), get / set the active collection,
  list / set plasmid statuses.
- **Parts** — list-parts, get-part, create-part / update-part (full
  parity with the Part editor — name / grammar / type / level / position /
  overhangs / sequence plus `backbone`, selection `marker`, and
  `fwd_primer` / `rev_primer` domestication primers, Tms derived; a part
  whose clone would re-create a Type IIS site at a junction comes back with
  `junction_sites` and a warning, since it would be cut in its own assembly),
  delete-part, move-part (reassign a part to another bin in one atomic
  call), classify-part (overhang-pair lookup against every grammar),
  check-acceptor-vector (see Cloning below — run it on an entry vector before
  trusting any Golden Gate step through it),
  make-l0-part-from-fragment (turn a saved synthetic FRAG into a
  Level-0 part *and the L0 plasmid it lives on*, by SIMULATING the
  clone into the grammar's entry vector — body `{fragment, part_type,
  [grammar], [name], [bin], [collection], [product_name],
  [save_plasmid]}`; the part goes to the bin and the circular plasmid
  is saved to the library as `<part> (L0)` with its lineage, via
  `domesticate-part` so there is one definition of an L0 clone
  (`save_plasmid: false` files only the part); the part's
  overhangs come from that grammar's position table, so a two-tier
  nested fragment files its CATEGORY pair rather than the entry pair a
  digest would report; 400 names the cause for an unwrapped fragment, a
  part type the grammar doesn't define — the error lists the ones it
  does — a part type whose overhangs aren't on the fragment, or a
  grammar with no entry vector assigned; 409 on a duplicate
  `(name, grammar)`. The filed `sequence` is the body BETWEEN the
  overhangs, exactly as `create-part` expects, so the part re-clones
  into the plasmid the call simulated; the reply carries `part_len`,
  `insert_len`, `plasmid_len`, `entry_vector`, `nested`, and
  `saved_name` / `saved_id` / `collection` for the plasmid — plus
  `plasmid_error` in the rare case the part filed but the plasmid
  didn't, which is reported rather than swallowed).
  `create-part` / `list-parts` / `delete-part` accept a `{bin}` to file
  into / read / prune just that named bin's own parts (a bin is a real
  partition, not only for writes). Parts-bin containers:
  list-parts-bins, create-parts-bin (the parts-side parallel to
  create-collection), set-active-parts-bin (switch the active named bin;
  mirrors the bin into the live parts file), rename-parts-bin,
  delete-parts-bin (the deleted bin's parts go with it; the last bin
  can't be removed; the active bin auto-promotes + re-mirrors).
- **Design** — gibson-assemble, simulate-gibson, traditional-clone /
  simulate-traditional-cloning (restriction digest + ligation: excise the
  insert, digest the vector, try every vector-fragment × insert-fragment ×
  orientation, and save the product. Each product carries a `self_ligation`
  report — whether the EMPTY vector re-closes (a single-enzyme cut, a blunt
  cut, or a compatible-cohesive pair such as SalI/XhoI, which both leave
  TCGA), how big it would be, and whether a diagnostic digest can even see
  it, plus double-insert / partial-assembly / orientation risks each with a
  severity and the fix; `clean: true` carries a note naming which ends
  disagree, so an empty risk list never reads as "not checked" — refuses to guess when more than one
  ligation is possible, pick with `vector_frag_idx` / `insert_frag_idx`. Pass
  `insert_circular:true` to cut a cassette OUT of a *plasmid* insert — e.g. an
  Ω multigene into a binary vector — so its two digest fragments are both
  offered instead of treating the insert as a linear PCR product. Pass
  `carry_annotations:true` to lift the `vector_name` / `insert_name` entries'
  own features onto the ligated product — split at the cuts and shifted to
  product coordinates — so the clone isn't feature-bare; a side whose passed
  sequence doesn't exactly match its named entry is reported in
  `carry_warnings` rather than mis-placed. Both names resolve **across every
  collection** (pin either with `vector_collection` / `insert_collection`;
  `409` on a genuine ambiguity), so a backbone and an insert filed apart
  need no staging copy. **Check the per-side `carried`
  `{vector, insert, any}`** — a skipped side otherwise reads as `ok: true`
  with half the annotations missing; `carry_strict:true` makes that skip a
  `422` instead. A restriction site the ligation REGENERATES (the normal
  outcome at a directional clone's junctions) comes back as one intact
  feature, not two `(disrupted)` halves, and each junction's sticky overhang
  is annotated at the bases that actually anneal. A SPLICED parent feature
  carries its exon structure: the returned feature dict adds
  `parts: [[start, end], …]` in reading order, and `start`/`end` stay the
  outer bounds, so a gene with introns is not annotated across them.
  **`parts` is absent when a feature is contiguous** — that is the contract,
  so treat its absence as "one block" rather than as missing data. An enzyme
  cutting INSIDE an intron annotates the two exons it separated rather than
  claiming the intron bases),
  golden-gate-assemble / simulate-golden-gate (Type IIS — BsaI /
  BsmBI / BbsI / SapI / Esp3I — overhang-directed N-part assembly: parts in
  any order, chained by their 4-nt overhangs into a circle, with a
  unique-overhang + no-residual-site fidelity check. Pass
  `carry_annotations:true` with each part / the vector given as
  `{sequence, name, collection?}` to get an ANNOTATED product: each named
  entry's own features are slotted onto its released fragment by the digest
  and shifted into product coordinates by the chaining ligation, so the
  feature map falls out of the same simulation that built the sequence.
  `simulate-golden-gate` accepts the same payload, so a preview shows the
  same map the save will store. Per-input `carried`
  `{vector, parts: [...], any}` plus `carry_warnings` say what landed;
  `carry_strict:true` turns a sequence mismatch into a `422`. Omit the flag
  and the product saves feature-bare as before. **The vector may be cut
  more than twice** — a destination plasmid with background enzyme sites is
  released as several pieces and all of them go back into the circle, which
  `n_vector_fragments` / `n_vector_fragments_used` / `vector_cut_bp` report.
  When nothing closes, the error names the vector's cut positions and every
  fragment's two overhangs (`CGCT→TTAC, …`) so you can see which end has no
  partner, instead of being pointed at parts that were fine; more than one
  possible circle is warned about rather than silently picked),
  lint-synthesis (an "is it safe to order + assemble?" pre-flight over a bare
  `sequence` or a library `id`/`name`: internal Type IIS sites, extreme
  overall + windowed GC, long homopolymer runs, tandem repeats, degenerate
  bases, and — with `expect_cds` — a full-length ORF check, rolled into a
  0-100 `score` + line-item `warnings`; read-only. That Type IIS rule is for
  a PART. For a VECTOR pass `acceptor_enzymes` instead: an acceptor is
  SUPPOSED to carry the assembly enzyme's sites — exactly two of them — so
  those enzymes are checked for a count of 2 rather than for absence, and
  their isoschizomers are excused with them. Pass a grammar's own enzymes as
  `forbidden_enzymes` and you get the opposite of what you meant: a working
  α1 acceptor scores 20/100), check-acceptor-vector ("is this plasmid a
  usable acceptor for this grammar?", read-only, `entry` supported — per
  enzyme: the site count, every fragment with its overhangs, which one is the
  `dropout` (identified by the ABSENCE of a backbone marker, never by size)
  and the pair an insert must present; plus the detected α/Ω `role` **with
  the reason when detection fails**, and for every SURPLUS fragment
  `collides_with` and `matches_slot` — the grammar position whose exact
  overhang pair it reproduces. That last field is the point: a four-site
  acceptor releases a fragment with the grammar's own CDS overhangs, which
  competes with a real part at both junctions of every assembly through that
  vector. Read the per-enzyme rows, not just `ok` — a vector can be a perfect
  Esp3I acceptor and a hazard under BsaI), design-mutagenesis,
  scrub-plasmid (clone-free restriction-site removal: silent / synonymous
  cures inside CDSes + minimal swaps elsewhere; scrubs the loaded record or
  an explicit `seq`+`features`, optional `codon_taxid` biases coding cures to
  a host's frequent codons, never mutates the canvas. `method` picks the
  route: `"quikchange"` (default — cured sequence + an improved-QuikChange
  primer pair per locus) or `"golden_braid"` (split into BsaI-tailed
  fragments that Golden-Gate back together; force-cures every BsaI site,
  returns per-fragment primers + native junction overhangs + a digest+ligate
  `verified` flag). Cures prefer the silent option that does NOT lengthen a
  homopolymer run — ranked above the codon-usage tie-break, because a run
  long enough to stall synthesis is a hard failure and a rarer synonymous
  codon is not; `max_homopolymer_run` comes back on every plan, with a
  warning when no alternative avoided lengthening one. Each QuikChange round
  reports `hairpin_dg` /
  `homodimer_dg` in **kcal/mol** (`dg_units` says so), taking the worse of
  the two primers so the number works as a gate; `null` means it could not be
  measured — never "no structure" — and the round carries a warning saying
  the pair is not secondary-structure checked), design-gb-part (Golden Braid / MoClo domestication
  primers; pass `check_entry_vector:true` — plus optional `entry_vector_role`
  for a Golden-Braid role — to validate at DESIGN time that the part's
  overhangs actually match the configured entry vector's acceptor, so a
  mismatch surfaces here instead of at the clone step; verdict rides under
  `result.entry_vector_check`. **Two-tier aware:** if the configured L0 entry
  vector exposes EXTERNAL acceptor overhangs that differ from the position's
  category overhangs — a UPD/pUPD vector, e.g. external `CTCG`/`TGAG` vs category
  `AATG`/`GCTT` — the category pair is auto-NESTED inside the external pair so
  the fragment enters on Esp3I (external) and later releases on BsaI (category);
  actual cut overhangs return as `result.entry_oh5`/`entry_oh3`),
  design-synthesis-fragment (the direct-synthesis counterpart: wrap a `sequence`
  in the SAME nested overhangs so the SYNTHESISED fragment — ordered as a gBlock,
  no PCR — clones into the UPD vector as an L0 part. Pass `{sequence, part_type?,
  oh5?, oh3?, grammar?}` — a grammar POSITION type OR a custom 4-nt overhang
  pair; auto-nests from the configured entry vector like design-gb-part. Returns
  `result.fragment` (+ `length`, category `oh5`/`oh3`, external
  `entry_oh5`/`entry_oh3`, `nested`, `entry_vector`, and `internal_sites`
  flagging any grammar-forbidden site in the insert that would self-cut)),
  domesticate-part
  (the real Synthesis-tab L0 clone: digest the grammar's CONFIGURED entry
  vector + the part's primed amplicon at the Type IIS enzyme, ligate the
  insert into the backbone, and save the circular L0 plasmid with its
  insert + entry-vector lineage — pass `{sequence, oh5, oh3, name,
  grammar?, type?, fwd_primer?, rev_primer?, collection?}` (saves to the
  active collection, or the non-active `collection` if given). **Fails
  loud** (422) when no
  compatible entry vector is configured rather than silently emitting a
  pUPD2-stub backbone, so an agent never files a wrong construct;
  `domesticate-parts` runs the same engine over a `{parts:[…]}` batch in
  ONE call — dirty-guard checked once, per-item results so one part that
  can't clone doesn't abort the rest. Each item gets the routing-key check a
  single call gets (an item naming a key the engine ignores is that item's
  `code: 400` + `unsupported`); a batch that built nothing answers `422`,
  one that built some `ok: true` with `partial: true` + `warnings`),
  assemble-into-entry-vector (the multi-source level-up clone: chain L0
  parts into an α/L1 TU, or TUs into an Ω/L2 module, by their fusion
  overhangs and ligate into the configured `role` acceptor at the level-up
  Type IIS enzyme — pass `{sources, grammar?, source_level?, role, name,
  collection?}` (active collection by default, or the named one).
  Also **fails loud** (422) on a missing acceptor or a chain that can't
  close; the L2→binary hop is a known engine gap), design-primers
  (Primer3 primer-pair design over a region: `detection` picks a
  diagnostic amplicon, `cloning` appends RE-site tails, `generic`
  returns binding-only primers — no tails / overhangs — and each of those
  three returns `qc`, the check-primer-pair thermodynamics of the designed
  pair (see below); and
  `allele_specific`, which is anchored on a single `variant_pos` rather than a
  region and pins the primer's **3'-terminal base** on the variant, because
  that pinning IS allele-specific PCR — the other modes slide to whatever
  window scores best, and the Golden-Gate SDM designers anchor the 5' end, so
  neither can express it. Sweeps 18-27 bp and both orientations around the
  fixed terminus; returns `specificity`, the 3'-seeded binding sites on the
  template and on any named `off_targets`, because "this primer is
  allele-specific" is a claim about where it does NOT bind. When the
  discriminating base is A or T it SAYS there can be no GC clamp instead of
  only scoring it down, and `destabilize` adds the conventional second
  mismatch three bases from the 3' end — opt-in, since it changes the oligo
  you order), check-primer
  (a SINGLE oligo vs a template: Tm, GC%, and every 3'-anchored binding
  site — both strands, wrap-aware on a circular template, the tail
  scored as mismatches — to confirm a designed primer binds exactly once
  before saving; `template` defaults to the LOADED plasmid with its own
  topology, and with no template and nothing loaded it still returns the
  Tm and GC% with `binds: null` and a `note`; `sequence` is the template
  when `primer` is given and the primer when it isn't — flagged
  `primer_from: "sequence"`, refused past 1000 characters. Both are read
  strictly: a FASTA header line, spacing, numbering and 5'/3' notation are
  fine, but text mixed into the bases — a label (`kanR-R: ACGT…`), a second
  FASTA record, a letter that is not a base — is a 400 rather than being
  read as bases. `U` IS a base here: a deoxyuridine primer is read as T for
  binding and Tm, and the reply carries `read_u_as_t` so the reinterpretation
  is never silent. A degenerate oligo gets a real nearest-neighbour `tm` —
  its WEAKEST variant, which is what sets the anneal — plus `tm_range`
  spanning the mix. Sites come back ranked, and `truncated` says whether
  `max_sites` cut the list short), check-primer-pair
  (a whole PCR pair against a template — by default the LOADED plasmid with
  its own topology; with neither, the thermodynamics still come back and a
  `note` says binding was not checked. Primers are the oligos as ordered,
  tails included (`forward_primer` / `reverse_primer`; aliases `fwd_primer` /
  `forward` / `fwd`, `rev_primer` / `reverse` / `rev`); name a tailed primer's
  3' ANNEALING arm with `forward_binding` / `reverse_binding` — a 3' suffix of
  the oligo, ≥ 10 nt — and the Tm, GC% and binding sites come from the arm
  while the hairpin and dimers use the whole oligo. Returns per primer `tm`,
  `gc_pct`, `tail`, `hairpin_dg`/`_tm`, `hairpin_3p` (does the hairpin hold the
  3' end), `homodimer_dg`/`_tm`, `homodimer_3p_dg`/`_tm` and the ranked
  `sites`; for the pair `tm_delta`, `heterodimer_dg`/`_tm`,
  `heterodimer_3p_dg`/`_tm` and every product in `amplicons`, each with
  `template_bp` AND `product_bp` (the tails added back — the band on the gel)
  and `primers` naming which primer primes each end: `forward+reverse` is the
  pair's product, `forward+forward` one primer priming both strands.
  `product` is the best two-primer product; `single_product` is true only when
  it is the ONLY one, null when a capped search (`truncated`,
  `amplicons_truncated`) could not settle it. ΔG is kcal/mol at 37 °C, a
  structure's `_tm` its melting temperature; `null` means NOT measured, never
  "no structure". `warnings` flags, in plain words, what Primer3's own design
  rules would: a hairpin holding a 3' end that is still folded at
  `anneal_ref_c` (5 °C under the lower arm's Tm), a dimer stable above
  `dimer_tm_limit` (47 °C), arm Tms more than 5 °C apart — plus a primer that
  doesn't bind, a second site ≥80 % identity, extra products. A dU base is
  read as T and reported with `read_u_as_t`), list-tm-profiles
  (every value `tm_profile` takes, with its conditions in lab units — see
  **Tm profiles** below), optimize-protein
  (codon-optimise an AA sequence to a chosen table — `table` is a taxid
  (integer or string) OR a table NAME, and one it cannot resolve is a `404`,
  never a quiet fall-back to the E. coli default; optional `stops`
  0–3 appends that many stop codons, and a trailing `*` run in the
  protein is honored as-is and overrides it; optional `transl_table`
  is an NCBI genetic-code id — default 1 = standard — so a host with a
  reassigned codon, e.g. 4 *Mycoplasma* or 6 ciliate, optimises and
  terminates against the code it actually reads; `mode` is `frequency`
  (default, matches the host's codon distribution) or `max_cai`
  (every position gets its best synonym); optional scrub passes —
  `hazard_hosts` (built-in plant/mammalian/bacterial expression
  hazards), `forbidden_motifs` (your own IUPAC patterns), `min_gc` /
  `max_gc` over a `gc_window`, and `avoid_repeats_with` (break shared
  runs against constructs you've already built) — each opt-in, with the
  response reporting `fixes`, `remaining_motifs`, `remaining_repeats`,
  and the achieved `gc_window_min` / `gc_window_max` so an unreachable
  target is visible, not implied met. The response also carries `gc3`
  (third-position "wobble" GC) and a `warnings` list: `max_cai` on an
  AT- or GC-biased host stacks that host's single top codon everywhere,
  collapsing GC3 — a silencing / mRNA-instability risk — while overall
  `gc` still looks healthy, so it warns; on such a host prefer `frequency`
  mode (matches the native GC3) or set `min_gc`).

  **The `hazard_hosts` motifs are a FLOOR, not a screen.** They are consensus
  STRINGS, and a string cannot rank a site: `GTRAG` does not match `GGTAAC`,
  which the trained plant PWM scores at 5.602 against its calibrated 3.766
  threshold — a donor 1.5x over the cutoff in a CDS that had just passed the
  scrub (field report 2026-11-08, `[INV-232]`). So naming the `"plant"` host
  also runs that model, and the response carries a `splice` block: `n_sites` /
  `sites` (every donor/acceptor at or above threshold, worst first, with its
  score) and `n_pairs` / `pairs` (a donor and an acceptor at plausible plant
  intron spacing — a PAIR is what actually excises sequence, and
  `in_frame_loss` marks the ones that delete whole codons without shifting the
  frame, so the product can still be antibody-positive while being wrong).
  `unit.genomic` states its convention: `start`/`end` are **0-based
  half-open** — exactly what `tx_start`/`tx_end` and `list-features` take —
  with `start_1based`/`end_1based` given beside them, because a bare
  `{start: 2070, end: 4384}` reads as 1-based inclusive and has cost a caller
  a base off their first exon.

  `check_splice: false` skips the scan; `check_splice: true` runs it for a
  non-plant host (the model is plant-trained — the wrong ruler for an animal
  cell). `scrub_splice_sites: true` REPAIRS what it finds by synonymous
  substitution; that one is opt-in on purpose, so the same request keeps
  returning the same DNA for a caller who has already ordered the gene. A site
  no synonym can fix stays in `splice.sites` with its score rather than
  vanishing — and asking to repair with `check_splice: false` is a 400, since
  a repair whose result is not measured is a claim rather than a result.

  **Read `splice.basis` before quoting `n_sites: 0`.** The model's cutoffs are
  anchored at a ~1% decoy FALSE-POSITIVE rate, **not** at a sensitivity
  target: they admit about **46% of real donors and 33% of real acceptors**.
  So a clean scan means "nothing clears a 1%-FPR bar", which is a much weaker
  statement than "nothing a spliceosome would use", and an empty result now
  carries a warning saying exactly that (field report 2026-11-08,
  `[INV-233]`; the module docstring claimed a 95%-sensitivity anchor until
  then, overstating the scan ~2x on donors and ~3x on acceptors). By the same
  arithmetic, the model missing a real intron's own 3' site is the measured
  behaviour of a 0.33-sensitivity test, not a bug.

  `splice_margin` (bits, default 0) lowers that bar, so a site sitting just
  under the cutoff — visible to the scan and, without it, unrepairable through
  this API — gets repaired too. Ask for one whenever a miss costs more than a
  needless synonymous swap, which for a gene you are about to order it usually
  does. The margin applies to the sites hunted, the "did the swap clear it"
  test, the "did the swap create a new one" guard AND the re-measurement, so
  `splice.sites` always describes the bar the repair ran at. A margin past the
  calibrated threshold is a `400` naming the bound (below 0.0 bits a window
  stops looking like a splice site at all), and `splice.basis` drops the
  recorded sensitivity whenever a cutoff was overridden, because that figure
  was measured at the calibrated bar and does not describe another one. Pass a
  margin with `scrub_splice_sites` left off to merely SEE what is sitting just
  under the bar.

  **`splice_external_sites` closes the fact that the repair is CDS-LOCAL.**
  It only ever sees the coding sequence, so on its own it cannot ask whether
  a weakened site still PAIRS with a partner outside the CDS — and on a real
  construct that left a cryptic acceptor under its own bar, still paired with
  the genuine upstream donor, with the whole 5' end of the CDS excisable.
  Pass the flanking sites as `[{kind, offset, score}]` — `offset` relative to
  the CDS START, negative upstream, all three exactly as `scan-splice-sites`
  reports them — and such a site becomes repairable **even when its own score
  is under the bar**, because a guard alone cannot fix a site nothing targets.
  A CDS that scans CLEAN is checked against the list too: skipping it there
  made the parameter inert on precisely the construct it exists for (an
  in-CDS acceptor at 2.642 against a 4.439 bar, combined 8.471 over the 8.205
  gate, able to excise the first 48 codons). The list is validated whichever
  way the request is shaped, and passing it without `scrub_splice_sites`
  earns a warning saying it had no effect.

  When a site still pairs with one of them and **no synonym can remove it**,
  `splice.n_sites_paired_outside_the_cds` and
  `splice.sites_paired_outside_the_cds` say so, each entry stamped
  `externally_paired` with the combined score, plus a warning — and the
  "scan found nothing" all-clear is withheld. Neither `splice.sites` nor
  `splice.pairs` can show such a survivor: the first scans at the reporting
  bar and the site is under it, the second needs BOTH ends inside the CDS.
  Both keys are present whenever you pass `splice_external_sites`, so a `0`
  is a measurement rather than a default.

  **A `three_prime` block comes back beside `splice`,** scanning the FINAL
  coding sequence for regions a plant would read as the END of the message.
  The two hazards fail identically — the transcript is truncated or spliced,
  the protein disappears, and the DNA sequences perfectly — and until v1.3.17
  only one of them was ever mentioned. The splice REPAIR now also refuses any
  synonymous swap that would add 3'-end-like sequence, so it can no longer
  clear a cryptic donor by opening a polyadenylation site instead (measured on
  a real construct: the repaired CDS had the better CAI and the worse
  construct). It usually finds a different synonym that satisfies both screens
  rather than giving up; when it cannot, the splice site stays in
  `splice.sites` with its score. A CDS shorter than the model's 160 nt window
  reports `skipped` with the reason, never a bare zero.

  Each entry in `splice.pairs` carries `both_above_threshold` and
  `sub_threshold_ends`: the pairing stage deliberately scans LOWER than the
  reporting stage, because a pair carries two independent pieces of evidence
  and requiring each end to clear a lone-site cutoff hid the shape that
  actually bites — a mediocre donor plus a strong acceptor. The pair is gated
  on the combined score instead.

  Three tables ship — E. coli K12, *Nicotiana tabacum* (4097) and *N.
  benthamiana* (4100) — and `add-codon-table` fetches any other host from
  Kazusa by taxid, builds one from an NCBI genome, imports a local CDS
  FASTA, or takes a pasted usage table verbatim with
  `{"source": "tsv", "text": "..."}`. Prefer `tsv` to `raw` for an exported
  table: `raw` takes integer counts and a frequency-per-thousand export has
  fractional ones, which leaves the caller choosing the count column and its
  scale — the one decision with a recorded way to put a synonymy family 1000x
  apart and invert the host's preference. The `tsv` parser decides it once for
  the whole file. Either source is refused with a `422` and a `missing_aas`
  list if the table cannot encode some amino acid at all: optimization raises
  only for a protein that CONTAINS the missing residue, so a stored partial
  table reads as fine until the first construct that needs it — and the error
  then names the amino acid, not the table. The test is coverage, not codon
  count: an export that omits zero-count rows is fine as long as every residue
  keeps one codon (a missing `ATA` is fine while `ATT`/`ATC` remain; a missing
  `ATG` is not, Met having only the one). `list-codon-tables` reports each table's `n_codons`, the total it was
  counted from, because that is what decides how far to trust it: the
  benthamiana table comes from 100 CDS / 43,763 codons against tobacco's 1,534
  CDS / 609,684 — plenty for per-codon frequencies, a thin sample of genes.
- **Cryptic splicing** — `splice-model` (the calibration behind every splice
  number this API reports: window geometry, provenance, per-kind AUC, and the
  `basis` giving each cutoff with the SENSITIVITY it buys — read it before
  quoting a clean scan — plus `pair_floor` / `pair_combined_threshold`, the
  relaxed bar the PAIRING stage uses) and `scan-splice-sites` (score a bare
  sequence: `{sequence, kind?, donor_threshold?, acceptor_threshold?, margin?,
  both_strands?, annotated_edges?, limit?}` → sites with
  `score` / `above_calibrated` / `window` and pairs with `intron_len` /
  `combined_score` / `in_frame_loss` / `both_above_threshold` /
  `sub_threshold_ends` / `annotated_ends`). `sequence` is DNA **as
  transcribed** — the sense strand of a message or a CDS, not a plasmid; a
  transcription unit on a loaded record goes through `predict-transcript`,
  which splices first and knows where the real intron boundaries are.
  `margin` is the keyword to reach for first, for the false-positive-anchoring
  reason above; `both_strands` defaults to false and should usually stay there,
  since an mRNA is single-stranded and only the sense strand is spliced.
  `annotated_edges` marks REAL intron boundaries so the real donor reaching
  past its own partner to a cryptic acceptor is not read as a fully cryptic
  hazard. Both read-only.
- **Simulate** — simulate-pcr (exact-match in-silico amplification,
  wrap-aware on circular templates) and simulate-gel (per-lane band
  positions + optional rendered ASCII gel image; ladder / plasmid /
  digest / PCR-amplicon sources). simulate-pcr's `template_seq` is always
  supplied in the body, so its `circular: true` default is an assumption
  every time: the reply now echoes `circular` so the answer says which
  molecule it simulated, and an amplicon marked `wraps` — a product that
  exists only on a circle, since on a linear template the polymerase runs
  off the end — earns a `warnings` entry when the topology was left to
  default. Pass `circular: false` for a PCR product, gBlock or genomic
  fragment.
- **Restriction sites** — `list-restriction-sites` scans the LOADED record,
  or a library entry with `{entry}`
  (singular `enzyme` accepted; omit it to scan the catalog, honouring your
  active enzyme collection — a preference about which enzymes you own, so it
  applies to an entry scan too). Each hit carries `start` / `end` / `strand`,
  both strand cuts (`cut_bp` / `bottom_cut_bp`), the recognition `site`, and
  `wraps`. Two rules keep a zero-site answer honest: **an unrecognised
  enzyme name is a `400`**, never `count: 0` (a typo used to read as "no
  sites here" instead of "I never looked"), and **isoschizomers resolve by
  the name you asked for** — the scan collapses enzymes that share a
  recognition site and cut (BsmBI / Esp3I / BsmBI-v2, BsaI / BspTNI, EcoRI /
  EcoRI-HF) onto one label so the map stays readable, so the endpoint
  re-expands it and reports `equivalent_enzymes` telling you which other
  spellings the answer already covers. **Commercial synonyms resolve too** —
  the same enzyme is sold under different names (Thermo's `Eco31I` is NEB's
  `BsaI`, `LguI` is `SapI`, `AarI` is `PaqCI`, `Asp718I` is `Acc65I`), and
  hits come back labelled with the name YOU asked for. **NEOschizomers stay
  apart**: XmaI (`C^CCGGG`) and SmaI (`CCC^GGG`) read the same six bases and
  leave different ends, so this endpoint reports both even though the plasmid
  map draws one bar for the pair — same for Acc65I/KpnI, ApaI/PspOMI,
  NheI/BmtI, KasI/NarI, AatII/ZraI, SacI/Eco53kI. Two further refusals exist for the same
  reason — both would otherwise return a confident `count: 0`: a `min_length`
  longer than the longest recognition site in the catalog (a units mix-up —
  `min_length` is in BASE PAIRS), and an `enzymes` list longer than 500 names
  (which also bounds the near-miss search behind the error message).
  Each hit also carries **`cuts`**: `false` marks a site sitting so close to
  an end of a LINEAR molecule that the enzyme's cut falls outside it. The
  recognition sequence is really there — and cuts as soon as the fragment is
  in a vector — it simply severs nothing in this molecule; such sites used to
  be dropped entirely, so a part with a BsaI site three bases from its end
  answered `count: 0` and a scrub called it clean. A `warnings` entry names
  them. When you rely on your **active enzyme collection** (the default),
  `warnings` also names any enzyme in it the catalog does not know; a
  collection whose names ALL fail now scans nothing and says so, rather than
  silently widening to the whole catalog.
- **Digest** — digest (cut a RAW sequence with named enzymes and report
  the cuts + resulting fragments with their **overhangs** — overhang-aware
  QC for a Golden-Braid / restriction junction without loading the
  sequence onto the canvas; with no `sequence` it digests the LOADED plasmid
  with its own topology and says so in `sequence_from`; `circular` defaults
  true for a raw sequence — **right for a plasmid, wrong for an amplicon**,
  and the difference used to be invisible. Left circular, a linear piece has
  its two end fragments FUSED into one origin-spanning fragment while the
  insert-bearing internal fragment stays byte-identical, so "the digest
  released my insert" passes either way and only the fragment count differs;
  worse, two ends that spell `GAATTC` only when joined report a cut the
  enzyme cannot make in a linear molecule. Both are now labelled: every
  fragment carries `start` / `end` / `wraps` (and
  `(sequence+sequence)[start : start+length]` is the fragment, so each piece
  is locatable without `include_fragment_seq`), every cut carries `wraps`,
  and at most one fragment can wrap. `wraps` is not the same as
  `end < start` — a single-cut full-lap fragment and a fragment ending
  exactly at the origin both reduce that way and only one is a join. When
  the topology was never declared AND the answer turns on it, `warnings`
  says so; a *declared* topology is never second-guessed. A singular
  `enzyme`
  is accepted, names are matched case-insensitively so `bsai` cuts,
  commercial synonyms resolve (Thermo's `Eco31I` is NEB's `BsaI`) with
  `resolved_enzymes` reporting what each one became, and names the catalog
  genuinely doesn't know are reported under `unknown_enzymes` rather than
  silently dropped — this endpoint reports rather than refuses, so a long
  list still returns the cuts it can make. Only a request in which NO name
  resolves is refused, `400` with `unknown_enzymes`: answering it would
  present the uncut molecule as the digest).
- **Transcripts** — `predict-transcript` reconstructs the MATURE mRNA of an
  annotated transcription unit on the loaded record and scores translation
  initiation on it. Pick the unit with `promoter` / `cds` / `terminator` (a
  feature index or a label) or let it take the longest CDS and the nearest
  promoter/terminator on the same strand; `tx_start` + `tx_end` bound it
  directly when nothing is annotated. Returns `pre_mrna` / `mature_mrna`, the
  `exons` and `introns` between them (with donor/acceptor and a `canonical`
  GT–AG flag), `five_utr` / `cds` / `three_utr`, the `kozak` context, and
  `uorfs` classified `upstream` / `in_frame_extension` /
  `out_of_frame_overlap`, each with a `rank` — 1 is the upstream ATG most
  likely to capture a scanning ribosome, by the calibrated plant initiation
  matrix (`initiation-model`). `rank` is `null` for an ATG sitting closer than
  the matrix's 12 nt window to the 5' end: a partial window sums fewer
  log-odds terms, so ordering it against a full one would compare numbers that
  do not mean the same thing, and the count is warned about rather than left
  to be inferred from a gap in the numbering. Inside `kozak`, `score` /
  `strength` remain the -3 purine / +4 G consensus RULE and `pwm` is the
  trained matrix's answer — prefer `pwm.percentile`, which reads "a stronger
  context than N% of real plant start codons". **The field to read is `removed_by_splicing`:**
  every upstream ATG that is in the DNA and is NOT in the message, with the
  intron that deletes it — the false positives a uATG screen run against the
  plasmid sequence reports as hazards. Introns come from ANNOTATION only
  (`intron` features, or the gaps between a spliced location's parts); nothing
  here predicts where a spliceosome would cut. `splice` carries a separate
  ADVISORY scan of the pre-mRNA with the calibrated plant PWM, marking sites
  that coincide with an annotated boundary so only genuinely cryptic ones are
  listed — and reporting `skipped` with a reason if the model is unavailable,
  never an empty list that would read as clean. It also reports `n_pairs` /
  `pairs` (a donor reaching an acceptor at intron spacing is what actually
  excises sequence; a lone site removes nothing) with `annotated_ends` per
  pair, so the real intron's own ends are distinguishable from a cryptic pair.
  **The line to read is `n_pairs_excising_cds`,** not the fully-cryptic count:
  a pair is classified by WHERE the excision lands, because a real donor
  reaching a cryptic acceptor that outscores its own partner is exon skipping,
  and an annotated end makes that MORE credible rather than less. (Gating the
  warning on "neither end annotated" hid the single strongest pair in a real
  construct — combined 10.964, in-frame, enough to splice the whole CDS out.)
  `n_pairs_fully_cryptic` remains its own headline. `splice.basis`
  carries the sensitivity behind the counts: these cutoffs are
  false-positive-anchored, so `n_cryptic: 0` is a weaker statement than clean
  and says so in `warnings`. `three_prime` is the matching
  advisory for the other end: regions of the message that read like a plant
  3' end, where the transcript could be cut and polyadenylated before the
  protein is finished. **Read `premature`, not `regions`** — a hit in the
  3'UTR is the terminator doing its job and is deliberately not warned about;
  only a region reaching the 5'UTR or the CDS can truncate the protein. It
  scans the MATURE message on one strand: plant introns are themselves AT- and
  U-rich, so scanning the pre-mRNA would flag every one of them, and an mRNA
  is read one way. A message under the 160 nt window reports `skipped` with
  the reason rather than an empty list. Turn it off with
  `check_three_prime: false`. `include_sequences: false`
  drops `pre_mrna` / `mature_mrna` / the UTR sequences and keeps the
  coordinates and verdicts, for a screening loop over a whole collection.

  **Three things it refuses to be quiet about** (field report 2026-11-08,
  `[INV-232]`). (1) An `intron` or `exon` feature annotated INSIDE the chosen
  promoter is warned about by name: a genomic promoter feature routinely spans
  the transcribed 5'UTR *and its intron*, and since the unit starts at the
  promoter's END (a promoter is bound, not transcribed) that intron sits
  upstream of the TSS — `introns: []`, `removed_by_splicing: []`, a 1-nt
  5'UTR, and the one answer this endpoint exists for silently invisible.
  Nothing here can know where the real TSS is, so the warning names
  `tx_start` as the way out. An intron that misses the unit for any other
  reason gets its own line. (2) `cds.stop_codons` counts the in-frame stops
  the annotation encloses, so a deliberate tandem terminator (`TGA TGA`,
  standard readthrough insurance) is visible instead of being reported as a
  shifted frame — the "the annotation is stale" warning now fires only for
  trailing bases that are NOT stops. (3) `unit.bounds_from` says whether the
  unit came from `annotation` or from `tx_start/tx_end`, and explicit bounds
  that override an annotated promoter or terminator say so in `warnings`:
  the response used to name the auto-picked features either way, reading as
  though they had defined the unit.
- **Regulatory elements** — `scan-promoters` finds sigma-70 (-35 / spacer /
  -10) promoters and `scan-terminators` finds intrinsic (Rho-independent)
  terminators, on `{sequence | id | name}`, wrap-aware, with FORWARD-strand
  coordinates for hits on either strand. A promoter hit carries both hexamers,
  the spacer, the predicted `tss` (`null` on a linear molecule when the start
  site would fall past its end — it never wraps to bp 0), a `score` and its
  `components`; **the score
  RANKS, it does not predict** — it is a composite of named parts with no
  trained model behind it, good for "does this insert carry a cryptic promoter
  and how does it compare with the others", not for a transcription rate. The
  default `min_score` is calibrated rather than picked: 0.75 yields about one
  chance hit per kb per strand, while real promoters from the built-in preset
  catalogue score 0.69-1.00. A terminator hit carries the stem/loop/U-tract
  geometry, a real Turner-2004 fold `dg`, and a coarse `efficiency` tier
  (`strong` / `moderate` / `weak`) — never a percentage. **One hairpin is ONE
  record:** overlapping stem/loop registers of the same structure are merged,
  because a scan that reports each register separately turns one terminator
  into twenty-odd. Rho-DEPENDENT termination is not modelled and is not
  guessed at. `min_stem` and `min_u_tract` are bounded by the scanner's own
  search limits: a floor above them could only ever return zero hits, and
  "0 terminators" reads as "this construct has none" rather than "that filter
  excluded every candidate", so it is refused with a 400.
- **Plant cis-regulatory elements (Regulettuce)** — `list-cis-elements` is the
  curated catalogue and `scan-cis-elements` finds its members on
  `{sequence | id | name}`, wrap-aware with FORWARD-strand coordinates for hits
  on either strand. **Read `informativeness` before reporting a hit, and
  always report `summary` beside `hits`.** Every catalogue row carries the
  fraction of 3,089 verified plant promoters that contain it (`promoter_rate`)
  against 12,000 composition-matched genomic windows (`null_rate`) and their
  `enrichment`; `ubiquitous` means the element is in 80%+ of random DNA —
  `GT1-motif` is in 94.8% of random 400 bp windows, so a promoter carrying one
  is not evidence of anything — and `depleted` means real promoters avoid it.
  Only `enriched` and `weak` belong in a finding. `summary` gives `observed`
  against `expected` on the queried sequence's own base composition, because a
  6 bp motif occurs by chance about every 2 kb per strand and a bare hit list
  reads as a discovery when it is arithmetic. A hit is a statement about the
  sequence, never a prediction that the factor binds. `strand` is `1`, `-1`,
  or **`0`** when the same bases read as the element either way (any
  palindromic consensus) — one duplex, one record.
- **Plant TATA boxes** — `scan-tata-boxes` needs `anchors`, a list of start
  sites (an integer bp, or `{position, strand, label}`), and **refuses to run
  without them with a 400.** That is deliberate: `TATAWA` occurs once per
  429 bp of real plant genomic DNA, so chance alone puts ~47 of them on a 10 kb
  plasmid read on both strands. Position is the entire signal — against 3,089
  verified plant transcription starts the hits peak in −40..−31, 3.17× over the
  null — and without an anchor there is nothing to measure an offset from.
  `offset` is in the anchor's frame (negative = upstream), so a reverse-strand
  anchor's upstream hits lie at HIGHER forward coordinates and still report a
  negative offset. There is no score: the measurement supports a positional
  claim, not a promoter strength. An anchor outside a **linear** molecule is a
  400: `% length` is the coordinate system of a circle and nothing else, and
  wrapping bp 99,999 of a 1,206 bp linear sequence to bp 640 would report an
  offset from a base the molecule has not got. On a circular one it still
  wraps, because there bp 0 and bp *length* are the same base.
- **Plant 3'-end risk** — `scan-3prime-risk` finds regions whose composition
  reads like a plant 3'-end / terminator region, answering *is there a stretch
  of this construct a plant would treat as the end of the message?* A cryptic
  3' end inside a transgene truncates the transcript while the DNA sequences
  perfectly. AUC 0.895 against coding sequence, 0.575 against plant genomic
  DNA — so the honest claim is "this does not look like CODING sequence", not
  "this does not look like plant DNA", and a hit inside a backbone means much
  less than one inside a CDS you are designing. **There is no cleavage-site
  field, and the response says so (`predicts_cleavage_site: false`).** A
  position-specific model trained on 600 real plant poly(A) sites located them
  BELOW chance (argmax within ±20 nt in 27.2% of held-out regions against
  29.1% expected at random), so do not report a predicted poly(A) position
  from this endpoint — report the region. Boundaries are quantised to `step`;
  pass `step=1` for base resolution. The scan caps on work:
  `(length / step) * window` must be ≤ 50,000,000.
- **What Regulettuce refuses** — `regulettuce-calibration` returns the
  reference sets and their sizes, the thresholds with their sensitivity and
  false-positive rates, and `not_modelled`: the three models that were built,
  measured and refused, each with the number that killed it (the poly(A)
  position above; a plant promoter caller at AUC 0.646 with 5.0% sensitivity
  at a usable background; the Y-patch at 1.05× enrichment). Call it before
  quoting any score from the three scans above. An annotator's refusals are as
  informative as its findings, and reporting a plant promoter strength from
  this subsystem would be reporting something it measured itself unable to do.
- **Transcription mapping** — `map-transcription` walks the circle from every
  promoter to every CDS and answers **what ELSE transcribes this gene**. Body
  `{id? | name?, include_predicted?=true, min_promoter_score?, max_distance?}`;
  needs an annotated record, so a bare sequence is refused rather than silently
  answered with no genes. Per gene: `reachable_from` — each promoter that
  reaches it, the `distance_bp` around the circle, the `terminators_between`,
  and a `readthrough` of `clear` / `attenuated` / `blocked`.
  `predict-transcript` cannot answer this: it reconstructs ONE unit and needs
  the promoter named. A plasmid is a circle, every promoter on it transcribes
  until something stops it, and checking terminators DOWNSTREAM of a cassette —
  the natural thing to do — cannot see a read-through, because the read-through
  arrives from behind. **`silent` and `silent_in_host` are different claims and
  the gap between them is the point:** `silent` means nothing is aimed at the
  gene at all, `silent_in_host` means nothing the HOST polymerase can read
  reaches it. A T7-only cassette is `silent_in_host` in a strain with no T7
  RNAP — unless something else on the circle reads through into it, which is
  exactly the case that looks like a mystery at the bench. Each promoter
  carries `host_recognised` plus the `host_basis` that decided it. A promoter
  or terminator annotated with no strand is read FORWARD, flagged
  `strand_unknown: true`, and named in `warnings` — it is never silently
  dropped, which would make an arrowless terminator block nothing.
- **Read heterogeneity** — `analyse-read-heterogeneity` reports per-base
  ALLELE FRACTIONS from raw reads: **is what I sequenced one thing?** Body
  `{reference | reference_id | reference_name, reads_path (a FASTQ) | reads,
  platform?="unknown", min_fraction?=0.01, min_phred?=20, noise_floor?,
  homopolymer_filter?, max_reads?}`.

  **Pass `platform`** — `ont` / `illumina` / `sanger`. It sets the noise floor
  (the fraction below which a call gets no vote in the verdict, distinct from
  `min_fraction`, which controls what is *reported*) and whether homopolymer
  indels are muted. Judged as `unknown`, a nanopore run is measured against a
  floor built for short reads; the response warns when the data carries the
  long-read signature (most calls being indels inside homopolymers) and names
  the share that led it to say so. `read-consensus` cannot
  answer this — it reads the alignments STORED on a plasmid, and a
  Plasmidsaurus consensus is one read, so depth is 1 everywhere and anything
  below the consensus is invisible. A population of escapers each carrying a
  different inactivating mutation, none dominant, consenses back to wild type
  and reads as a clean clonal culture. Returns `positions` (each `{pos, ref,
  alt, alt_reads, low_quality_reads, depth, fraction, observed_fraction,
  mean_phred, contradicted}`) and a `verdict` of `clonal` / `minor_variants` /
  `mixed` / `inconclusive` / `no_reads`. **The denominator is every read that
  COVERED the base**, including the ones that disagreed; observations whose
  backing basecall is below `min_phred` get no vote and are counted in
  `n_filtered_low_quality`, because at 1% every instrument's error floor looks
  like a sub-population — but the position is still REPORTED, with
  `muted_by: "low_quality"` and `observed_fraction` showing what the reads
  showed before the filter. Dropping it outright left those reads in `depth`
  with nothing to form a fraction from, so a true 50/50 mixture basecalled at
  Q15 came back `clonal` with an empty `positions` and no warning; a position
  whose ONLY support fell below the threshold shows a SUBSTANTIAL apparent
  mixture (at/above `mixed_fraction`) now makes the verdict `inconclusive`
  instead. A smaller apparent fraction in poor basecalls IS the instrument's
  error floor — that stays `clonal`, but with a warning naming what was set
  aside rather than in silence. `no_reads` covers nothing aligned AND nothing
  covered — `covered_bp: 0` is never `clonal`. **A no-call is not an allele:** an `N` in a read means
  the basecaller could not read that base, so those observations are excluded
  and counted in `n_no_call_observations` rather than reported as a
  sub-population — long reads carry N runs routinely, and counting them made a
  single ordinary read turn a clonal culture into `mixed`.
  The thresholds behind the verdict are echoed in
  `thresholds` — they are conventions, not a calibrated model. Reads are
  bounded by a `reads x reference length` work budget and by `max_reads`;
  whenever either trims the set — the DEFAULT `max_reads` included —
  `capped_by` names it and a warning says so, rather than quietly changing
  every fraction (`capped_by` is null when every read was used). From a FASTQ
  only the first `max_reads` reads are aligned, but `reads_available` counts
  every read in the file. A mode is judged on the calls AT OR ABOVE the noise
  floor, never on a bin that merely straddles it, and a reported
  `mode_fraction` is never below the floor.

  **The verdict keys off the SHAPE of the distribution, not a count.** A count
  rule ("5+ positions above 1%") calls every long-read dataset `mixed`:
  measured against a simulated clonal nanopore run it gave 1,347 positions,
  78% inside homopolymers, top fraction 0.30 — clearing both the count rule
  and the dominant-fraction rule on a single clone. A verdict that always says
  `mixed` is worth what one that always says `clean` is worth. So `mixed` now
  needs either one substantial sub-population (a position at/above
  `mixed_fraction`) or a MODE — a bin standing above the one below it, which
  is what a linked haplotype produces, because every read of an escaper
  carries all of that clone's differences at one shared fraction. Independent
  per-position error decays instead. `distribution` returns the bins,
  `monotonic_decay` and `mode_fraction` so the verdict can be checked rather
  than trusted, and each position carries `counted_in_verdict` plus `muted_by`
  (`homopolymer` / `noise_floor` / null) so "why did this not count" is
  answerable from the response alone.

  **Homopolymer indels are reported but do not vote** (on by default; every
  platform miscalls run length, long reads most of all). They stay in
  `positions` tagged `context: "homopolymer"` with `homopolymer_len`, are
  counted in `n_muted_homopolymer`, and a warning fires whenever muting
  removed anything — because a real frameshift escaper can live in a polyA
  tract, and that is the one case wanting `homopolymer_filter: false`. A
  SUBSTITUTION inside a homopolymer is not a run-length miscall and keeps its
  vote. Whenever the noise floor drops a call and the answer is not
  `mixed`, a warning names the highest fraction it excluded — the floor fails
  in the dangerous direction (a false `mixed` costs a re-screen; a false
  `clonal` lets an escaper through), so it is never silent. Boolean fields are
  validated rather than coerced: `bool("false")` is True, and a flag whose
  whole purpose is turning a filter OFF must not invert on a string.
- **CDS codon analysis** — `analyse-cds` is the READ half of
  `optimize-protein`, which until now only wrote. Body
  `{sequence | id + feature, taxid?, rare_w?, ramp_codons?}`; returns
  `n_codons`, `gc`, `gc3`, `cai`, `rare_pct`, `tandem_rare_runs`,
  `worst_window` and `ramp`. `cai` comes from the same function
  `optimize-protein` reports, against the same table, so the two are directly
  comparable. `tandem_rare_runs` matters separately from `rare_pct` because
  consecutive rare codons stall a ribosome far more than the same codons
  scattered, and `ramp` reports the 5' end on its own because a deliberately
  slow translational ramp there is normal — averaging it in flags healthy
  designs and hides unhealthy bodies. **A spliced CDS is joined from its
  exons** and a `/codon_start` of 2 or 3 is honoured, both reported in
  `warnings`: reading a spliced gene as one contiguous block runs through its
  introns, so every codon after the first is out of frame and every number is
  then confidently wrong. An origin-WRAPPING CDS is a two-part location too
  (sacred invariant #9) and is deliberately NOT read as spliced.
- **Enzymes** — `list-enzymes` reads the COMBINED catalog (built-in NEB ∪
  your custom enzymes; `list-custom-enzymes` returns only the latter) with
  no sequence involved: recognition site, `fwd_cut` / `rev_cut` offsets,
  REBASE-style `notation` (`G^TCGAC`, `GGTCTC(1/5)`), overhang length +
  kind, a `type_iis` flag, and `aliases`. Filter with `names` (exact,
  case-insensitive), `search` (substring over the name AND the recognition
  site, so `GGTCTC` finds BsaI and BspTNI), `type_iis_only` or
  `custom_only`. Exists so a script can check a digest's fragment
  arithmetic against the enzyme's real offsets instead of hardcoding a
  private table of them.
- **Coordinates** — `span-contains` answers "is this base / feature inside
  that region?" on a molecule where **either** span may cross the origin.
  Body `{outer, inner, length?}`; spans are half-open `[start, end)` — the
  convention `list-features` and `list-restriction-sites` report — and one
  with `end <= start` wraps. `inner` takes one span or a list, and the
  response shape is the same either way (`results[]` + `all_contained`), so
  callers never branch on it. **Use it instead of `a <= x < b`:** the linear
  form reports every base of an origin-spanning T-DNA, marker or operon as
  OUTSIDE it, failing constructs that are actually correct. `list-features`
  reports the same thing per feature via `wraps` and a wrap-aware `length`.
- **Alignment** — diff-plasmid (one target, circular rotation
  auto-detected), multi-align (batch: the loaded plasmid or a given
  sequence vs many targets at once — the Alt+A overlay; rotation-aware
  per target, circular auto-detected from each target's topology or
  forced with a `circular` flag, with `picked_rotation` reported per
  row), list-plasmidsaurus-members, align-plasmidsaurus-zip,
  verify-against-reads (the "I built X, I got reads back — do they match?"
  check: a bare or library-resolved `reference` vs a list of raw `reads`
  (Nanopore / Sanger / a consensus), each aligned rotation + RC-aware; returns
  per-read identity% + a `match`/`inverted`/`mismatch`/`inconclusive`
  `verdict` against `min_identity`. A read with no comparable base at all — a
  trace that came back all `N`, or one the aligner placed over no reference
  base — carries `no_data: true` and gets a warning naming it; when EVERY
  read is like that the verdict is `inconclusive`, never `mismatch`, because
  "your construct is wrong" from a read that says nothing costs a good clone
  (the same "no data is not a verdict" rule `analyse-read-heterogeneity`
  applies with `no_reads`). `inverted` is its own verdict because a construct built
  BACKWARDS is a different next step from one that simply failed: each read
  reports the spans matching the reference's reverse complement in
  `inversions` + `inverted_bp`, plus `identity_outside_inversions_pct` and
  `inversions_only` — the verdict is `inverted` only when the orientation is
  the ONLY thing wrong, since an inversion beside an unrelated 400 bp deletion
  read as merely inverted at 83% identity. `match` additionally requires that
  the `consensus` holds no difference the reads AGREE on and no indel more
  reads show than contradict: `min_identity` is a tolerance for substitution
  noise and cannot express "no indel" — two reads both carrying a 100 bp
  deletion in a 10 kb plasmid are 99% identity and used to verify as a match
  while the same response confirmed the deletion. `multi-align` rows and
  `diff-plasmid` carry the same `inverted_segments`).
- **History** — get-history returns the parsed `<HistoryTree>`
  lineage as nested JSON — the FULL per-node record, matching what the
  History tab shows: name / operation / length / topology / date /
  node_id / resurrectable, the input summaries and regenerated sites,
  the PCR `oligos`, the `primers` block (each with its binding sites:
  location, strand, annealed bases, Tm, and the unannealed 5′ flap),
  `hybridization_params`, run `parameters`, `end_modifications`,
  `sticky_ends`, `custom_map_label`, `feature_snapshot_count`, and
  `extra_attributes` / `other_children` for anything the parser doesn't
  model yet (so a field from a newer writer still reaches you). A
  `warnings` array lists claims the record makes that the plasmid's own
  sequence does not support — an absent regenerated enzyme site, a primer
  that moved or no longer binds, a length-preserving step that changed
  the length, deletion arithmetic that doesn't balance. Checked against
  the ROOT node only (an ancestor describes an earlier molecule, so
  checking it against today's sequence reports errors that aren't real).
  Read-only: nothing is ever rewritten to clear a warning.
  **recover-history-from-dna** restores lineage to plasmids whose saved
  `.dna` original documents more of their build than the library holds:
  it matches on EXACT sequence identity (so it works across a rename),
  adopts the source history only when it has strictly more nodes, and
  writes `history_xml` and nothing else. `dry_run` defaults to `true` —
  the first call reports what would change; pass
  `{"dry_run": false}` to apply. Optional `collection` / `name` narrow
  the scan itself: only `.dna` files whose sequence matches a plasmid in
  scope are indexed, so a run that stopped at the memory budget
  (`truncated: true`) is finished a collection at a time.
  **recover-qualifiers-from-dna** puts back the qualifier VALUES a `.dna`
  import used to drop: flags (`/pseudo`, `/ribosomal_slippage`,
  `/trans_splicing`, …), ranges (`/rpt_unit_range`, `/tag_peptide`),
  dates (`/collection_date`) and empty values, for plasmids imported
  before 1.3.9, from the `.dna` originals saved in the data dir. It
  matches on EXACT sequence, adds a value only to the feature of the same
  type at the same coordinates and only where that feature has none for
  the key, and proves each result (same sequence, topology, name and
  features; every existing value unchanged) before keeping it. Originals
  that would add different values are reported in `skipped`, never
  guessed between. A dry run by default: pass `{"apply": true}` (or
  `{"dry_run": false}`) to write, and check `applied`. Optional
  `collection` / `name` narrow it. It reads each matching original twice,
  so genome-scale originals take minutes.
  Agent assemblies (`gibson-assemble`,
  `traditional-clone`, `golden-gate-assemble`) attach real parent
  lineage — each input fragment / part / vector becomes a parent node, so
  the product reads as a genuine `insertFragment` assembly instead of a
  flat `createDocument` leaf. Name your inputs (a `{name}` on a gibson
  fragment / golden-gate part, or `vector_name` / `insert_name` on a
  traditional clone) and a parent that matches a saved library entry
  nests that entry's own sub-lineage.
- **Codon tables** — list, add (Kazusa fetch or raw dict), delete.
- **Search** — blast (in-process BLASTN / BLASTP against your
  collections; pass `collections` to scope the DB to a subset and stay
  under the build cap on a large library), hmmscan. **Online** (off by
  default): blast-online (remote NCBI BLAST vs `nt`/`nr`/…) and
  hmmer-web (remote hmmscan vs Pfam at EBI) SHIP the query sequence to
  an external server, so they are refused `403` unless the SpliceCraft
  user has armed Settings → "Allow agent online BLAST/HMMER". That
  setting is the HUMAN half of a two-key gate — it is deliberately NOT
  in the agent settings allowlist, so an autonomous agent can never flip
  it on itself; the in-process blast / hmmscan stay local and never
  consult it. Both block for minutes on the remote job (502 on a
  network / server error) and are concurrency-capped.
- **Online reference-database lookups** (off by default) — fpbase-search
  (FPbase fluorescent proteins: spectra, oligomerization, xrefs, sequence),
  uniprot-search (UniProtKB proteins: function, organism, keywords),
  literature-search (Europe PMC papers: title/authors/journal/DOI/abstract),
  genbank-search (NCBI `nucleotide`/`protein` term search → accessions you can
  `fetch`; returns `total_matches`), wikipedia-search (lead-section summaries),
  web-search (general web), patent-search, and read-url (open ONE page by URL
  and return its readable text — HTML stripped to text, no JavaScript run; the
  companion to web-search, so Babs can open a result and actually read it, and
  it refuses binary / PDF pages with a `502`). All read-only. The `*-search`
  endpoints send only a QUERY STRING to the public database — read-url sends
  only the URL you give it — never your sequence (distinct from the BLAST/HMMER
  egress above), but egress still requires the SpliceCraft user to
  arm Settings → "Allow Babs online database lookups" (`403` otherwise). That
  setting is the HUMAN half of the gate: deliberately NOT in the agent settings
  allowlist, so an agent can't self-arm. web-search picks a provider in this
  order, and the response's `provider` field always names the one that
  answered: **SearXNG** when `searxng_base_url` points at an instance you run
  (open-source, keyless, and the query never leaves your own infrastructure —
  note its JSON API is OFF by default, so add `json` to `search: formats:` in
  that instance's settings.yml or it answers 403); then **Brave** when a
  `brave_search_api_key` is set; then keyless **DuckDuckGo**, best-effort.
  patent-search uses PatentsView when a `patentsview_api_key` is set (else
  keyless Google Patents, best-effort). Both keys are secret — redacted in logs
  and unreadable via the agent settings surface. `searxng_base_url` is not a
  credential so it is not redacted, but like the keys it is egress
  configuration and is absent from the agent settings allowlist: an agent able
  to set it would have an SSRF primitive. Because a self-hosted instance is
  loopback or LAN by nature, that one path cannot assert a public host — so it
  refuses HTTP redirects outright instead, which is what stops a trusted local
  URL being bounced at the cloud-metadata endpoint. A keyless provider that is
  rate-limited returns `502` with a hint to add a key. Upstream/network failures
  → `502`. Every fetch routes through the SSRF-hardened opener with the
  fail-closed DEMO_MODE egress gate.

- **Background Learning** (`learn-start`, `learn-status`, `learn-results`,
  `learn-list`) — grow Babs' corpus about a TOPIC with a focused, drift-resistant
  crawl of open databases + open-licensed web pages. `learn-start {topic, max_docs?,
  max_minutes?}` is the only **write** (it launches a crawl): refused `403` unless
  the user has armed the same "Allow Babs online database lookups" setting, and
  write-flagged so the in-app Babs prompts before an autonomous agent starts one.
  It returns immediately with a `slug`; poll `learn-status {slug}` for live counters
  (kept / fetched / dropped / frontier / status / drift), read `learn-results {slug,
  limit?}` for the scored kept papers, and `learn-list` for all sessions on the box.
  Only topic query strings leave the machine — never your sequences. The crawl
  engine lives in the separate Babs repo (`bb_learn.py`); each topic is isolated in
  its own corpus + vector collection.
- **Is the engine there, current and still growing?** (`babs-status`) — every
  endpoint in the two groups around this one shells a SEPARATE repo, the Babs
  engine (usually `~/babs`), and from the outside three different conditions
  used to read the same: no checkout, a checkout too old for this SpliceCraft,
  and one that works but whose corpus stopped updating. `babs-status {}` is
  read-only and local (it reads files in the checkout; it starts nothing and
  sends nothing) and always answers `200`:

  ```json
  {"state": "outdated", "ready": false, "home": "~/babs",
   "branch": "feat/old-work", "default_branch": "main", "venv": true,
   "missing": ["bb_ingest.py --search", "bb_learn.py", "rag_bot.py --retrieve",
               "bb_memory.py", "bb_websearch.py"],
   "hint": "the Babs checkout at ~/babs is on branch 'feat/old-work' and lacks ... "
           "cd ~/babs && git checkout main && git pull ..., then "
           "`splicecraft babs-setup --dir ~/babs`",
   "passed_over": null,
   "capabilities": {"search": true, "search_oa": false, "index": true,
                    "learn": false, "recall": false, "memory": false,
                    "ingest_url": false},
   "config": {"env_file": true, "chat_model": "dolphin3:latest",
              "embed_model": "nomic-embed-text",
              "ollama_host": "http://127.0.0.1:11434",
              "sources": {"chat_model": "babs.local.env",
                          "embed_model": "babs.local.env",
                          "ollama_host": "default"},
              "empty": [], "problems": []},
   "update": {"status": "ok", "last_finish": "2026-10-20T07:41:12+00:00",
              "age_days": 61.2, "stale": true, "hung": false, "accepted": 4,
              "timer": "disabled", "last_start": "...", "last_fail": null}}
  ```

  `state` is `ok`, `outdated` or `missing`. With no checkout every Babs
  endpoint answers `400`; with an out-of-date one, each endpoint answers `400`
  only if it needs something in `missing` (a checkout can keep its memory
  while lacking recall) — and either way the error says which it is instead of
  "repo not found" for a directory that exists. Every state has the same keys:
  with no checkout, each capability is `false` and `config` / `update` are
  `null`. `passed_over` is `null`, or `{home, missing}` for an out-of-date
  checkout that is listed ahead of the one in use and was skipped for it.
  `missing` names a script that
  is absent (`bb_learn.py`) or one that predates the flag SpliceCraft passes it
  (`bb_ingest.py --search`); `hint` is the exact command for the user —
  different for a checkout parked on a side branch, where `git pull` changes
  nothing, and always naming the checkout (`--dir`), because the same command
  without it acts on wherever the shell it is pasted into points. `ready` adds
  the `venv` check: a checkout nobody bootstrapped starts its jobs with
  SpliceCraft's own Python and fails on the first import — `learn-start` still
  launches there, and says so in a `warning`.
  `config` is what a job launched NOW will run on. It is read from the
  checkout's `babs.local.env` — the file the engine's own shell and nightly
  timer use — and the file wins over this process's environment, so all three
  agree; `problems` lists any of its lines that could not be applied (line
  numbers and key names, never a value), and `empty` names a model variable
  set to nothing — the engine does not substitute its default for an empty
  value, so that job would fail. `update` is the nightly corpus
  self-update: `stale` means no successful run in over two days, and `timer`
  (`enabled` / `disabled` / `not-installed` / `unknown` off Linux) says whether
  anything is scheduled to fix that. Nothing here is a secret — only the two
  model names and the host are surfaced from the env file, with any
  `user:pass@` stripped — and the home directory is scrubbed to `~`.
- **Corpus, memory + reference** (`recall-knowledge`, `index-library`,
  `ingest-url`, `remember-fact`, `memory-list`, `memory-forget`,
  `reference-lookup`, `learn-merge`) — what Babs KNOWS, as opposed to what she can
  look up. `recall-knowledge {query, max_passages?}` retrieves scored passages
  (with sources) from the local corpus. `reference-lookup {query, registry?,
  max_hits?}` (or `{list_registries: true}`) reads Babs' CURATED registries —
  antibiotics/selection agents, promoters, terminators, UTRs, origins, Type IIS
  enzymes, assembly standards, markers, *E. coli*/*Agrobacterium* strains, binary
  and CRISPR vectors, base/prime editors, localization signals, chassis, media,
  growth regulators, bench recipes, troubleshooting — returning WHOLE structured
  records (working concentrations, cut notation, host ranges, genotypes) rather
  than retrieved prose. Prefer it over corpus recall for a named reagent, enzyme,
  strain or part: deterministic, instant, no embedding step. Both read-only and
  fully LOCAL — they send nothing anywhere.

  The **writes** all grow or prune what Babs believes, so each is write-flagged
  and the in-app Babs asks first. `index-library {}` indexes the user's OWN work
  (plasmids, primers, parts, lab notebook) into a **private** pack so recall can
  answer "which of my plasmids carries a KanR and a T7 promoter?" — it READS the
  SpliceCraft data dir and writes only into the Babs repo, rebuilding the pack
  each run so a renamed or deleted plasmid can't linger as a ghost. That pack is
  private by construction: every record flagged private, a `.no-egress` marker in
  its directory, excluded from the corpus-sync script, and never used to derive a
  web query. `ingest-url {url, title?}` is the only one with EGRESS — it persists
  ONE page into the corpus (SSRF-gated, redirects checked, open-licence pages
  only so the corpus stays redistributable) and is refused `403` unless the user
  armed Settings → "Allow Babs online database lookups". `remember-fact {fact,
  title?}` saves a durable fact; `memory-list` returns `[{slug, title}]` (check it
  before saving a duplicate, and to get slugs); `memory-forget {slug}` deletes one
  — forgetting changes what Babs believes in every future session, so it goes
  through the same approval as any other write. `learn-merge {slug}` folds a
  finished Background Learning session into the MAIN corpus.

- **RNA structure + RBS** — fold-rna (minimum-free-energy secondary
  structure: dot-bracket fold + ΔG in kcal/mol, pure-Python Turner-2004,
  no external dependency); cofold-rna (bound-state heterodimer ΔG of two
  strands, e.g. a 16S anti-SD : mRNA hybrid — the INTER-strand energy:
  binding requires at least one pair ACROSS the strands, and two strands
  that cannot pair at all report `+4.10`, the duplex-initiation cost alone,
  rather than one strand's own hairpin); rbs-strength (relative
  E. coli translation-initiation strength of a ribosome binding site —
  weighs SD:anti-SD match, 5'UTR occlusion, SD-to-start spacing, and the
  start codon; returns a RELATIVE ranking score, not an absolute rate);
  design-rbs (reverse-design a 5'UTR / Shine-Dalgarno + spacer to a
  target relative strength, with the achievable range + an on-target
  flag); assemble-operon (assemble a contiguous operon from a list of
  CDSs each with a target strength — context-aware RBS design + an
  element layout + per-gene achieved-vs-target report). DNA `T` read as
  `U`; ambiguous / over-length / bad input → 400.
- **assemble-expression-cassette** — the EUKARYOTIC (plant nuclear)
  counterpart to `assemble-operon`. Stacks promoter / 5'UTR / intron /
  signal peptide / CDS / C-tag / terminator in that fixed order and
  answers the four things a nuclear transcription unit gets wrong that
  an operon does not: **frame** across the signal-peptide→CDS→C-tag ORF
  (a part whose length is not a multiple of 3 frameshifts everything
  after it — silent in a plasmid map, fatal in planta), **motif
  hygiene** by synonymous rewrite of the coding block only, **Type IIS
  scar compatibility** across the part chain, and **internal repeats**.
  `layout` tiles the sequence with no gap or overlap, the same contract
  `assemble-operon` guarantees. Scrubbing requires a translation — pass
  `codon_table` plus either `protein` or a coding block of length % 3 ==
  0 — otherwise it is SKIPPED with a warning rather than rewriting
  against a guessed frame. A motif in a promoter or terminator is
  reported as a residual, never edited: those parts have no synonymous
  representation. Cryptic splice sites are SCORED against the trained
  plant PWMs, never regexed, and reported rather than auto-edited.
- **scan-repeats** — long internal DIRECT and INVERTED repeats in one
  molecule. Body: `{sequence | id | name, min_length?=100, exclude?,
  limit?}`; each hit `{kind, length, positions, seq_head}` where
  `length` is the MAXIMAL run and one repeat is one finding. Distinct
  from `lint-synthesis`' repeat screen, which covers only TANDEM repeats
  with a unit of ≤4 bases repeated ≥5 times (microsatellites — a
  synthesis-vendor concern): two copies of the same 250 bp terminator,
  or a head-to-head duplicated promoter, are invisible to it. A direct
  repeat recombines out the intervening DNA; an inverted one folds into
  the hairpin that seeds silencing — and a clonally-propagated host
  cannot segregate either away. `min_length` is floored at 20 because
  shorter k-mers recur by chance in any sequence, and capped at 200 kb
  of input. `exclude` drops a hit only when BOTH copies sit inside
  excluded spans.
- **HMM databases** — list / get / set-active / delete / add /
  download-hmm-database (the registry that backs hmmscan). `add`
  registers a custom `.hmm.gz` URL (mirrors the GUI "Add" form);
  `download` streams → decompresses → hmmpresses a catalog entry
  (builtin like `pfam-a` / `ncbifam`, or a custom one) into
  `<DATA_DIR>/hmm_databases/<id>/` exactly as a GUI download would, so
  `set-active` + `hmmscan` can then use it. `download` runs
  synchronously, so a large builtin (Pfam-A ~300 MB, NCBIfam ~600 MB)
  blocks the request for minutes; a 409 means a download for that id is
  already in flight. `delete` un-downloads the files but keeps the
  catalog entry so `download` can re-fetch it.
- **Plasmidsaurus** — list-plasmidsaurus-items (list your sequencing
  orders, most-recent first; `plasmidsaurus-items` is a back-compat
  alias) / download-plasmidsaurus (fetch a run's
  results zip by its 6-character item code over Plasmidsaurus's
  official OAuth2 REST API and import the run's `.gbk` assemblies into
  the library as new entries, tagged
  `source: plasmidsaurus:<code>:<sample>`, never overwriting existing
  entries). Credentials resolve env-first
  (`PLASMIDSAURUS_CLIENT_ID` / `_SECRET`) then the Settings values, and
  are deliberately NOT exposed through get-settings / set-setting.
  `download` runs synchronously and imports only `kind=results` (the
  archive that carries assemblies); no credentials → 400, a download /
  parse failure → 502, an archive with no samples → 422, and a 429 means
  the account's 10-requests-per-minute budget is spent.
  Each listed item is `{code, status, order_name, product_name,
  quantity, done_date, gross, has_results}`. **Choose a run by
  `has_results`, not by `status`** — roughly 40% of a real listing is
  shipping-label orders that are marked `status: "complete"` with a null
  `done_date` and sort to the top, but have no results zip (feeding one
  to `download-plasmidsaurus` 404s); `status` also takes `"canceled"`.
  `downloadable` counts the items that do have results. The server
  truncates the listing at 1000 items and offers no pagination, so a
  `truncated: true` response means older orders exist that the API
  cannot reach.
- **Custom enzymes + enzyme collections** — list / get / create /
  update / delete-custom-enzyme; list / get / create / update /
  delete-enzyme-collection; get / set-active-enzyme-collection.
- **Feature library** — list / get / create / update /
  delete-feature-library (reusable annotation snippets).
- **Feature presets** — `list-feature-presets` (the shipped, read-only
  catalogue of common plasmid elements; `{category}` / `{search}` filter
  it, `{include_sequence: true}` adds the bases, and the response also
  returns the `categories` list), `get-feature-preset` `{name}` for one
  full entry including its sequence and GenBank provenance, and
  `import-feature-preset` `{name}` or `{names:[…]}` to copy presets into
  the user's own feature library. An import replaces any entry with the
  same `(name, feature_type)` and reports how many it `replaced`; an
  unknown name makes the whole call a 404 and writes nothing, so a batch
  is never half-applied. Presets are NOT part of `list-feature-library`,
  which keeps returning only the user's own entries.
  `annotate-from-presets` matches the LOADED record against the feature
  library plus the catalogue, on both strands and across the origin, and is
  a dry run by default like `transfer-annotations` — pass `{"apply": true}`
  to append the features, `{"include_presets": false}` to scan only your own
  entries. It reports `already_annotated` for matches the record already
  carries under the same label over the same span, which are never offered
  again, so re-running is a no-op rather than a second copy of everything.
  Its `transfers` list is capped at `max_transfers` (default 500) so a
  tandem-repeat sequence cannot return thousands of rows; `total_found` and
  `truncated` report exactly what you are not being shown.
  **Applying a SUBSET** — `annotate-from-presets` and `transfer-annotations`
  both take `select`, a list of 0-based indices into the `transfers` that same
  call computes: the agent equivalent of ticking rows in the GUI preview
  (issue #35). Matching is by sequence, so a match can be correct and still
  not be how you annotate that region — dry-run, read `transfers`, then apply
  with the indices you want. `select` is strict: an empty list, a non-integer,
  a bool, a duplicate or an out-of-range index is a 400, never a quietly
  dropped pick, and the response then also carries `selected_from` (the count
  the narrowing ran against) so a list that moved between the preview and the
  apply shows up in the answer instead of in the record. Omit `select` to
  apply every match. `truncated` keeps describing the SCAN, not your
  selection. `import-feature-preset`
  takes `name` OR `names`, never both, and collapses repeats so `count` always
  equals the number of entries the library gained.
- **Primer collections** — list-primer-collections, create-primer-collection
  (the primer-side parallel to create-collection), rename-primer-collection,
  delete-primer-collection (the last collection can't be removed; the active
  one auto-promotes + re-mirrors), set-active-primer-collection,
  move-primer (reassign a primer to another collection in one atomic call),
  plus per-primer CRUD. `list-primers` / `get-primer` / `delete-primer` accept
  a `{collection}` to read or prune just that collection's own primers (a
  collection is a real partition, not only for writes). `delete-primers`
  prunes a whole `{names:[…]}` batch in ONE locked save (the machine-friendly
  path for a large cleanup that would otherwise trip the rate limiter),
  reporting `removed` / `not_found` / `ambiguous`; a batch that removed
  nothing answers `404` / `ok: false` with an `error` that counts both (`409`
  when every name was ambiguous), and one that removed some answers `ok: true`
  with `partial: true` and a `warnings` line for what it left. `copy-plasmids`
  / `move-plasmids` answer the same way.
- **Data safety** — snapshot-data, reclaim-disk, list-backups, restore-backup,
  list-pre-update-snapshots, restore-pre-update-snapshot. `snapshot-data`
  takes a complete, restorable copy of the user's data **right now** — the
  thing to call before a risky batch — and returns an `id` that
  `restore-pre-update-snapshot` accepts, so create → list → restore is one
  loop. It captures what is on disk, so an unsaved canvas edit is not in it;
  that is the point. **It is not the daily snapshot:** that tier writes at
  most one copy per file per calendar day, every launch takes it, and a
  mid-session call writes nothing at all — an endpoint onto it would report
  success for a safety net covering nothing you just did. Retention is shared
  with `splicecraft update`'s rollback copies (five, oldest pruned first), so
  the response always reports what the call `pruned`, by id and version, and a
  call that would take the LAST copy this door did not make answers `409`
  naming it — `{"force": true}` accepts the loss. `reclaim-disk` runs exactly
  what every launch runs (compress older backups, enforce the count/byte caps,
  bound the `lost_entries/` spillover, GC orphaned blobs) and prunes expired
  daily snapshots on the same retention, reporting `bytes_before` /
  `bytes_after` / `reclaimed`. It takes **no parameter**, because there is
  nothing an agent should be able to delete here that a relaunch would not.
  Restoring a
  settings backup whose active collection, primer library, parts bin or
  project no longer exists answers `409` with nothing changed; unsaved work
  is saved into its own collection before anything is restored, and the
  whole restore holds the data lock, so no save can land in the middle.
  Restoring the `settings` label keeps **this machine's** values for the keys
  that decide egress, credentials and where code runs — the `allow_online_*`
  gates, `searxng_base_url`, `hmm_db_allow_http`, the API keys and the
  BABS/robot keys — and names them in `kept_local_settings`. Those keys are
  outside the `set-setting` allowlist on purpose, and a whole-file restore
  used to be a way around that.
- **Provenance** — ledger-verify, ledger-tail (both read-only). An
  append-only, hash-chained record of what changed: each entry carries the
  SHA-256 of the one before it, so altering or removing any past entry
  invalidates every hash after it. `ledger-verify` recomputes the chain and
  answers `{chain_intact, n_entries, head, first_broken_seq, reason,
  malformed_tail}`.

  **It records order and integrity. It does not prove time.** Every `ts` is
  the host machine's own clock, which that machine's owner can set. Anchoring
  a timestamp to something outside the machine (RFC 3161, or committing the
  head hash to a public ledger) is deliberately not built — what it would and
  would not add, and the one-directional guarantee it carries, is written up
  in [Provenance: timestamps and external anchoring](provenance-anchoring.md).
  Report a result as "the chain is intact over N entries" and nothing
  stronger — a test holds a deny-list of overclaiming words and checks the
  responses against it.

  A torn final line (a crash mid-append) is reported as `malformed_tail` with
  the chain still intact; a malformed line earlier is a broken chain.
  Truncating the *tail* leaves a self-consistent chain — the only defence is a
  `head` recorded somewhere outside the machine.

  **There is deliberately no endpoint that appends an entry.** An actor that
  can author its own ledger entries can author its own alibi. Entries are
  written by the paths that mutate data: every successful agent write is
  recorded at the dispatcher, and Master Delete records its human
  authorization before wiping (returning that entry's hash, since the ledger
  is wiped along with everything else — the clean slate has no exceptions).
  See `[INV-250]`;
- **Settings** — get-settings, set-setting. **Visibility and control are
  separated.** `get-settings` returns three blocks: `settings` (every
  agent-writable key with its value + default), `writable` (their names), and
  `withheld` — every setting that exists and is *not* writable through this
  door, each with a machine-readable `reason` and a short `detail`:

  | `reason` | meaning | example keys |
  |---|---|---|
  | `credential` | a secret. Reported as `configured: true\|false` — **presence only, never the value, never its length** | `plasmidsaurus_client_secret`, `brave_search_api_key` |
  | `egress` | arms a network capability; human-only so an agent cannot both arm the gate and make the call | `allow_online_search`, `searxng_base_url` |
  | `target` | retargets where SpliceCraft connects or writes | `ot2_host`, `babs_home`, `hmm_db_path` |
  | `dedicated_endpoint` | writable, just not here — the entry's `endpoint` field names the one that owns it | `active_parts_bin`, `hmm_db_active_id` |
  | `internal` | session bookkeeping, not a preference | `last_seen_version` |

  `set-setting` refuses a withheld key with **403** plus `reason`, naming the
  key and (for `dedicated_endpoint`) the endpoint that does work. It no longer
  answers "unknown setting", which used to say a key did not exist when it
  did — and sent callers looking for another door, which is how a whole-file
  restore became one (see the Backups note above).

  **A setting whose value NAMES something must name something that exists.**
  `active_enzyme_collection`, `active_protocol_collection`,
  `active_labware_collection`, `active_grammar` and `babs_model_collection`
  are now resolved before the write and refused with **404** when nothing
  matches; an empty value still clears the pointer, because "none selected" is
  a legitimate state and aiming at nothing is not. This closes a door that the
  withheld-key message itself described: a `dedicated_endpoint` key is
  withheld because that endpoint "does the referential checks this door
  cannot", and `set-setting` applied that reasoning to exactly one key.
  `set-active-enzyme-collection` refused an unknown collection while
  `set-setting` took the same name with a `200`. It was not inert — a pointer
  at a missing enzyme collection reads as *no* collection, and no collection
  means **scan the full master catalog**, so a carefully narrowed collection
  silently became the widest possible answer, presented as the user's.

  Agent-writable coverage includes the full **BABS** configuration
  (`babs_model`, `babs_agent_model`, `babs_agent_protocol` `auto|native|json`,
  `babs_autonomy` `ask|auto|readonly|off`, `babs_system`, `babs_temp`,
  `babs_recall`, `babs_show_think`, `babs_tools_enabled`,
  `babs_model_collection`, `babs_learn_slug`), `ot2_autoconnect`, the labware
  and protocol collections, and `experiments_custom_dict`. `babs_home` is
  **not** writable — it is a filesystem root the app shells.

  Every key in the hub's `_SETTINGS_SCHEMA` is either writable or explicitly
  withheld; a test fails the build if one is neither, so a newly added setting
  cannot silently become invisible to agents;
  get-feature-colors / set-feature-color (the per-feature-type render
  colour overrides).
- **Experiments lab notebook** — list / get / create / update /
  delete experiment entries; move-experiment (relocate an entry to
  another project in one atomic call); attach-experiment-image (attach a
  server-side file + embed it in the entry body — images AND data
  attachments such as `.ab1` / `.csv` / `.pdf` / GenBank / FASTA; the
  embedded reference is `![name](name)` for an image and `[name](name)`
  for anything else, and the reply says which via `is_image`. The endpoint
  keeps its `-image` name for compatibility); list / create /
  rename / delete projects; set active project (full notebook-layer CRUD).
  `create-experiment` / `list-experiments` / `delete-experiment` accept a
  `{project}` to file into / read / prune just that named project's own
  entries (a project is a real partition, not only for writes; deleting
  from the active project by name is refused — switch away first so the
  live mirror stays consistent).
- **Notebook read side** (2026-09-17) — the counterpart to the
  create/update/delete endpoints above, since nothing could previously
  find an entry by its contents:
  - `search-experiments` — `{query?, tags?, project?, all_projects?, limit?}`.
    Query terms must ALL appear, in the title, tags or body (AND across
    terms, OR across fields), so `"gibson failed"` finds the Gibson entry
    that mentions failure rather than every entry that says "gibson".
    `tags` narrows to entries carrying ALL the named tags and works on its
    own (the "every Gibson entry" browse). Each hit carries `project`,
    `matched_in` and a `snippet` of body context but **not** `body_md` —
    fetch that with `get-experiment`. Passing neither query nor tags is a
    400, not a dump of the notebook.
  - `experiment-backlinks` — `{ref, kind?, project?, all_projects?}`, the
    reverse of the `@plasmid` / `!action` / `&gel` body tags. `ref` takes a
    **list** so a plasmid can be asked for by both its library entry id
    (what the `Plasmid ref` button writes) and its display name (what a
    hand-typed ref usually is). Case-insensitive, and refs are
    re-extracted from each body rather than read from the stored
    `attached_*` xref — a hand-edited `experiments.json` can carry a stale
    index, and "nothing references that" when something does is the
    failure this endpoint exists to prevent.
  - `get-plasmid-protocol` — `{id, collection?}` → the plasmid's recorded
    construction steps, structured **and** as `markdown` ready to paste
    into an entry. Same `_history_build_steps` the History viewer renders,
    so it is what was recorded, not a reconstruction; only names that
    resolve in the library become `@refs`, so the markdown never plants a
    dangling one. Steps the program never saw (transformation, miniprep,
    sequencing) are absent by construction. 404 with no history, 422 on
    malformed history.
  - `experiment-step-template` — `{actions, heading?}` → a heading-per-step
    skeleton carrying each `!action` tag, in catalog order. The forward
    half of the pair: what you are about to do, rather than what was
    recorded. Unknown action ids are accepted (the catalog is curated, not
    enforced) and reported in `unknown_actions`.
  - `list-experiment-actions` — the curated bench-action catalog behind the
    `!<id>` tags, as `[{group, id, description}]`.
  - `export-experiment` — `{id?, project?, format?}` → the document TEXT
    (`markdown` or `html`), not a file, so the caller picks the
    destination. Markdown keeps each body verbatim so an export pastes
    back into a new entry with working refs; HTML is a standalone page
    with the stylesheet inlined.
  - `duplicate-experiment` — `{id, title?}`, a write. Image attachments are
    **not** copied (they live in a per-entry directory keyed by entry id,
    so carrying the paths over would point the copy into the original's
    directory); `attachments_copied` is always false and says so. Works on
    the **active** project only and refuses a `project` key rather than
    duplicating whatever shares that id there — unlike
    `create-experiment` it both reads and writes, and doing that against
    a non-active project while the live mirror holds the active one is
    the desync `set-active-experiment-project` exists to avoid.
- **Gels** — list / get / create / update / delete saved gel
  snapshots (in addition to simulate-gel for one-shot runs).
- **Protein motifs** — list (built-ins + user overrides),
  set (copy-on-write override), delete user overrides.
- **Entry vectors** — list (carries each vector's `role`; a grammar can
  hold several — Alpha1 / Alpha2 / Omega1 / Omega2 + the L0 vector), get,
  set, plus auto-detect across the full library and clear-for-grammar.
- **Active pointers** — every `set-active-*` (collection, codon-table,
  primer-collection, parts-bin, experiment-project, enzyme-collection,
  hmm-database) has a matching `get-active-*` so a client can read the
  current selection before changing it.
- **Tm profiles** — `check-primer`, `check-primer-pair` and every
  `design-primers` mode take `tm_profile`: which reaction conditions each Tm
  in the response is computed under, echoed back as `tm_profile`.
  `primer3_default` (the default — 50 mM monovalent, 1.5 mM Mg2+, 0.6 mM dNTP,
  50 nM oligo) is what every SpliceCraft screen shows; `benchling_compatible`
  (50 mM Na+, no Mg2+ or dNTP, 250 nM oligo) is Benchling's default setting and
  reads the same oligo ~4-5 °C lower. Both are SantaLucia 1998 with the
  SantaLucia salt correction. Case, `-` and the short forms `benchling` /
  `default` are forgiven; an unknown name is a 400, never a quiet fall-back.
  A design aims its `target_tm` at the profile's scale — in `detection` mode
  the conditions go to Primer3 itself, so its reported Tm is the profile's.
  A profile moves the Tm ONLY: hairpins and dimers are always judged in PCR
  buffer, because every tube has Mg2+ in it. `list-tm-profiles` returns both
  with their conditions.
- **Utility** — check-primer-duplicates, capture-snapshot, cite.
  `cite` gives the APA reference, the BibTeX entry and the Zenodo concept
  DOI for the version that is actually running — `splicecraft --citation`
  was a CLI flag with no endpoint beside it, so an agent writing a methods
  section had to invent the citation.
- **capture-features** is the only way into the user's feature library
  besides `import-feature-preset`. `add-feature` / `add-features` annotate
  the LOADED RECORD and write nothing to the library, which is easy to
  confuse because the library is what `list-feature-library` lists. It
  takes `names` / `types` filters and captures from the loaded record, like
  every other feature write; each captured feature stores its own 5'→3' DNA, so
  a reverse-strand feature stores the revcomp and a spliced or
  origin-spanning gene is assembled in traversal order rather than
  cyclically rotated. Re-capturing replaces the entry with the same
  `(name, feature_type)`; a requested name that is not on the molecule is a
  404 and writes nothing.
- **fetch-protein** loads a protein record by accession. `fetch` is
  nucleotide-only, so a `genbank-search {db: "protein"}` hit had nowhere to
  go while `blast` and `hmmscan` both take protein queries. Egress-gated
  behind `allow_online_lookups` like the other NCBI lookups, and read-only:
  it returns the amino-acid sequence and loads nothing onto the canvas.
- **save-cassette** files an assembled cassette as a linear library entry —
  `assemble-expression-cassette` returned an analysis with no way to keep it.
  It takes that endpoint's own payload plus `{name, collection?, notes?,
  force?}` and **re-runs the assembler**: the caller does not supply the
  sequence, because a caller-built cassette is a caller-built verdict about
  frame and motif hygiene and this is the surface that files it permanently.
  Every layout element lands as a typed INSDC feature (`promoter`, `5'UTR`,
  `intron`, `sig_peptide`, `CDS`, `terminator`) plus one `CDS` spanning the
  whole ORF. It **refuses a frameshifted ORF with 422 unless `force: true`**,
  naming the element — with `scrub_motifs: false` the assembler returns
  `ok: true` on an out-of-frame construct, and filing that without a word is
  a broken protein in the library. `dry_run: true` is a 400 here.
- **`load-file` and `fetch` now return `repair_note`.** A GenBank file the
  reader had to repair says so to the agent, not only in the GUI's File > Open
  toast: a feature whose location could not be read and was left out, or one
  kept across the origin of a molecule the file calls linear. The record you
  got is then not the file on disk. `repair_note` is `null` on a clean read and
  never absent, so "no note" cannot be confused with "this endpoint does not
  say"; `repairs` carries the raw counts and includes harmless layout fixes, so
  a non-empty `repairs` beside a `null` note means nothing was lost.
- **eval-rna-structure** scores a secondary structure you already have
  under the same model `fold-rna` uses, so the two `dg` values are directly
  comparable. It evaluates what it is given — a non-MFE structure scores
  worse, which is the point — and is not a check that yours is the most
  stable one.
- **OT-2 / Opentrons** (liquid-handler control) — `ot2-discover` answers
  *where is the robot*, which every other `ot2-*` endpoint needs and none used
  to provide: because the `ot2_host` setting is withheld from the agent
  allowlist, an agent on an unconfigured machine could neither find the robot
  nor be told where it was. It merges mDNS responders, a bounded sweep of this
  machine's own `/24` (USB link-local included) and the persisted host, then
  confirms each candidate with a real `GET /health` carrying an Opentrons
  version signature, so a stray service on :31950 is never listed as a robot.
  Alongside the robots it returns `probed`, the number of addresses actually
  contacted — an empty list means "nothing answered on those addresses", never
  "this network has no OT-2". It deliberately takes **no** caller-supplied host
  list (discovery exempts the user's own persisted host from the LAN-address
  filter, so accepting one would be a probe an agent could aim off-LAN); to
  contact one specific robot pass `host` to `ot2-status`, which applies the
  full address gate. `ot2-deck-map` renders a plan's deck — slots 1-11 plus the
  fixed trash — as a text grid, offline and without a robot; it is not
  `ot2-plate-map`, which maps a plasmid collection onto one labware's wells.
  `ot2-compile` turns a
  plate-transfer plan (a pipette, labware on deck slots, and `from → to` well
  transfers with µL volumes) into an Opentrons Protocol API v2 `.py` text,
  validating it against a built-in deck catalog first (friendly labware aliases
  like `tiprack_300` / `eppi_24` / `plate_24` / `plate_96` / `reservoir_12`
  expand to canonical load names; volumes are range-checked against the
  pipette). For a **multi-step protocol designer**, pass an ordered `steps` list
  instead of `transfers` (it takes precedence): each step is a typed operation —
  `transfer` (with optional `mix_before` / `mix_after` / `blow_out` / `touch_tip`),
  `distribute` (one source → many wells), `consolidate` (many wells → one),
  `mix`, `delay`, `pause`, `comment` — compiled into one protocol; a control-only
  protocol (delay/pause/comment) needs no tips or labware. A plan that fails
  validation answers `422` / `ok: false` (with `valid: false` and its
  `errors`). Validation follows what the robot's own planner does: a tip rack
  from another pipette's family is an error, and so is a `distribute` /
  `consolidate` whose single trip will not fit the tip (the planner splits
  against the PIPETTE's maximum but loads against the TIP's, and silently
  ends the step at the first piece that does not fit); a multichannel step
  may start only in the rows its first channel reaches (row A on a 96-well
  plate, A–B on a 384); a custom definition with a well below the deck is
  refused. Wells
  are compiled the way the robot names them — `a1` and `A01` are written `A1`,
  a custom definition's own key is used verbatim — so a plan the validator
  passes is one the robot can load. `ot2-analyze` uploads a plan/protocol to the robot for its **built-in
  simulate** — server-side validation with NO motion, the pre-flight for a run.
  `ot2-status` returns a full state snapshot for **crash monitoring**:
  reachability + versions, pipette OK flags + volume specs, motor engagement,
  deck / instrument calibration health, module sensor readings, robot settings
  (variables), the status light, and — for the active run or a passed
  `run_id` — live run / command state, with a detected `faults` list + an `ok`
  verdict. `ot2-run` (a **write** endpoint) is GATED physical actuation: it moves
  the gantry only when the robot's own analysis passes AND the body carries
  `{"confirm": true}`, refuses on an already-faulted robot (pre-flight check), and
  monitors state throughout — halting and reporting the instant a fault is
  detected. Pass `{"wait": false}` to start a run and poll `ot2-status` with the
  returned `run_id` to watch it live. `ok` says whether the run did its job: a
  dry call (no `confirm`) whose analysis passed is `ok`, as is a run started
  with `wait: false`; a pre-flight refusal, a crash, or a run that ENDED
  `failed` or `stopped` is `422` / `ok: false` with an `error` naming why — so
  check `ok`, not just `ran`. (`422`, never a 5xx or 409: those are statuses a
  client may retry on its own, and a retried run moves the robot again. A run
  that started but could not be watched to its end — the play request
  failed, the monitor lost it, or it outran its timeout — is STOPPED and
  answers `422` with `crashed: true` the same way. `ot2-position-check`
  answers the same way.) The pre-run pipette check
  compares GENERATIONS: a
  protocol for a GEN2 pipette is refused with a GEN1 attached, while a GEN1
  protocol runs on the GEN2 pipette Opentrons back-maps it to. Host comes from
  the body's `host` or the persisted `ot2_host` setting, and must be on your
  own network: a private, link-local (USB) or CGNAT/Tailscale address, an
  address in one of this computer's own /24 networks (campus networks hand
  lab devices public addresses), or the address saved in AUTOLAB (`ot2_host`
  — only AUTOLAB writes it). Every name, `.local` included, is resolved,
  every address it returns must pass, and the request is sent to the address
  that was checked — never looked up a second time. A cloud-metadata address
  is refused however it is written (an IPv4-mapped `::ffff:` form included),
  as is a URL carrying credentials or a port outside 1–65535. (Compiler + client live in the app-free
  `splicecraft_opentrons` sibling.)
- **OT-2 run control** — `ot2-run-control` (a **write** endpoint) pauses, resumes,
  or stops a live run: `{"host": ..., "action": "pause"|"resume"|"stop",
  "run_id"?: ...}`. The active run is resolved automatically when `run_id` is
  omitted (so it also controls a run started from the Opentrons App). This is the
  manual counterpart to `ot2-run`'s automatic stop-on-fault.
- **OT-2 concentration normalisation** — `ot2-normalize` computes per-sample
  volumes to equalise DNA mass or hit a target concentration, no robot needed:
  `{"items": [{"name", "well", "concentration" (ng/µL)}, ...], "target_ng" | ("target_conc" + "final_volume"), "pipette"?}`.
  It respects the pipette's volume floor/ceiling (from `pipette`, or `min_vol` /
  `max_vol`), flags samples too dilute/concentrated to reach target (never dropping
  them), and — when a `src` + `dst` (+ `dst_wells` or `dst_labware`, optional
  `diluent_ref`) is given — also returns compile-ready `steps`. One labware may
  be both `src` and `dst` only when `dst_wells` is given and none of those
  wells is a sample or the diluent well (`400` otherwise — the defaults fill
  from A1, over samples still to be read).
- **OT-2 plate map** — `ot2-plate-map` maps a plasmid collection onto a labware's
  wells row-major (the "a plate IS a collection" link): `{"collection", "labware"}`
  → `{map: {well: {id, name}}, wells, n, overflow}`. Feed the result into
  `ot2-normalize` / `ot2-compile` to cherry-pick or replate a collection by
  identity.
- **OT-2 cherry-pick** — `ot2-cherrypick` builds the equal-volume cherry-pick /
  replate steps: pull named plasmids off a plated collection into a fresh
  plate. `{"src", "dst", "volume", "collection", "labware", "pick": [names or
  ids]}`, or bare `{"wells": [...]}` for coordinates; `{"dst_wells"}` or
  `{"dst_labware"}` names the destinations. It resolves names through the SAME
  row-major mapping `ot2-plate-map` reports, so the two doors cannot disagree
  about which well a plasmid is in — the reason this is not just a transfer
  list you could write yourself. A `pick` that names nothing on the plate is a
  `404` naming it, and more picks than destination wells is a `422` naming
  both counts (`allow_partial: true` turns that into a reported `unplaced`
  list) — the underlying step builder drops the overflow silently, so the door
  refuses rather than half-run. One labware for both ends follows
  `ot2-normalize`'s rule: allowed only with explicit `dst_wells`, none of
  which may be a well the run also reads. A repeated destination well is a
  `422` naming it: the source side de-duplicates a plasmid asked for twice,
  but a repeat on the destination side would pool two different plasmids into
  one well and make the destination map — the thing this endpoint produces —
  wrong. `overflow` reports plasmids past the source plate's capacity, the
  same figure `ot2-plate-map` gives. An unknown `new_tip` spelling is a `400`
  rather than a silent substitution: the normalizer would replace it with the
  plan default, leaving the returned `steps` naming a tip policy the robot
  will not run (`ot2-normalize` refuses it on the same grounds).
- **OT-2 calibration + safe motion** — `ot2-calibration` reports deck +
  per-pipette-offset + tip-length calibration with a `ready` verdict and a
  `needs_calibration` list (calibrate those in the Opentrons App). `ot2-home` (a
  **write** endpoint) homes the gantry — safe motion, no plunger. `ot2-position-check`
  (a **write** endpoint) runs a MOTION-ONLY tour: the gantry moves to the *top* of
  each loaded labware's wells so you can verify alignment / labware offsets, emitting
  no aspirate/dispense/tip pick-up (the plunger never actuates, the pipette never
  descends into a well). It is gated like a run (`{"confirm": true}` + a clean
  analysis) but does NOT require a calibrated pipette — that is what you're checking;
  deck calibration + reachability are still required. Body:
  `{host, plan|<plan fields>, wells?, confirm?, wait?}`. **Labware offsets:** add an
  `offset: {x, y, z}` (mm) to any plan labware entry and it is applied to the run's
  motion (`ot2-run` and `ot2-position-check` both honour it); a liquid `ot2-run` also
  now refuses to move an *uncalibrated* pipette, refuses when the **attached pipette
  does not match** what the protocol loads (`reason: "pipette-mismatch"`), and refuses
  when the robot's **door-safety switch is enabled and the door is open** (`reason:
  "door-open"`). During a monitored run the robot's rail lights come on as a
  "gantry moving" indicator and are restored afterwards, and a run that overruns the
  poll timeout is **stopped on the robot** rather than left moving.
- **OT-2 lights + motor disengage** (zero-/low-motion controls) — `ot2-lights` (a
  **write** endpoint) toggles the robot's rail (status) lights: `{host, "on":
  true|false}` (defaults on) — handy to blink/identify the robot or turn the lights
  off for the night. `ot2-disengage` (a **write** endpoint) de-energises the gantry
  motors so the carriage can be moved by hand (`{host, "axes"?: [...]}`, all six axes
  by default); it homes nothing and is refused while a run is active. `ot2-status`
  additionally surfaces the **door** state (`{"status", "required_closed"}`) alongside
  lights, motors, and modules.
- **OT-2 protocol + custom-labware libraries** — manage saved designs and custom
  labware headlessly, mirroring the AUTOLAB Deck/Labware tabs. Protocols:
  `list-protocols`, `get-protocol` (returns a compile-able `plan`), `save-protocol`
  (**write**; validates the plan first), `delete-protocol`, and the collection set
  `list-protocol-collections` / `create-protocol-collection` (**write**) /
  `delete-protocol-collection` (**write**). Custom labware: the identical
  `list/get/save/delete-custom-labware` + `list/create/delete-labware-collection`
  set, where `save-custom-labware` takes an Opentrons `definition` (a `wells` map).
  Both stores are single-file collections that embed their items — backed up,
  restorable, and swept by Master Delete like every other user-data store.

Call `/tools` for the live discovery endpoint. Each entry is
`{name, method, write, doc, doc_full}` — `doc_full` is the endpoint's
COMPLETE docstring, which documents the request body (required / optional
keys, aliases, enums, size caps), so a client forms a correct call in one
round-trip instead of N trial-and-error 400s. `/tools` is authoritative:
it lists every registered endpoint, including the ~49 app-coupled
handlers that live in `splicecraft.py` rather than `splicecraft_agent.py`
— don't rely on grepping a single file for `@_agent_endpoint`.

Every **authenticated** success response also carries a uniform **`ok: true`**
flag and a predictable **`data`** field. `ok: true` is one consistent success
signal across every endpoint (an explicit `ok` a handler already sets is never
overwritten). `data` saves you from knowing each endpoint's ad-hoc key (`seq` /
`library` / `sites` / `matches` / …): it's the result with the envelope/metadata
stripped, unwrapped to the bare value when there's a single content key (a
scalar or list lands directly under `data`). The original keys stay too, so
it's a superset — read whichever you prefer.

One caveat worth knowing: on the endpoints that MODEL a reaction —
`simulate-golden-gate`, `simulate-gibson` — `ok` reports whether the
**assembly** worked, not whether the request was served. A dry run that
can't close a circle answers HTTP 200 with `ok: false` and the reason in
`result.errors`. (These two used to stamp `ok: true` regardless, so the
natural `if r["ok"]:` accepted a design that cannot be built and callers
had to write `r.get("ok") or r.get("result", {}).get("ok")`.)

Two **unauthenticated** endpoints are served *ahead* of the envelope wrapper
and stay bare — neither carries `data` (nor the `_stale` warning): the
`/healthz` readiness probe (`{ok, status, version, headless}`) and the
`/tools` self-describe (`{endpoints: [...]}`, read it by name). Both answer
before a client has a token, so they short-circuit the authenticated response
pipeline; for `/tools`, mirroring its `doc_full` corpus under `data` would
also needlessly double the API's largest response. Don't blindly read
`resp["data"]` on these two — check by endpoint.

- **CRISPR** — `list-cas-variants` (SpCas9 / SaCas9 / LbCas12a — three
  distinct PAM geometries), `design-guides` (over the loaded plasmid or a
  supplied `sequence`; `region` aims at an exon, `variant` picks the nuclease),
  `score-guide`, `guide-offtargets`, `guide-cloning-oligos`. Guides come back in
  FORWARD-strand coordinates with an explicit strand and cut site, wrap-aware on
  a circular plasmid. **Two deliberate non-claims:** the triage reports NAMED
  properties (GC window, Pol III terminator, homopolymers,
  self-complementarity) and not a fabricated efficiency score; and off-target
  search covers only what you hand it, with `offtarget_searched_bp` in every
  response so silence can never read as "specific". There is no genome-wide
  prediction here.
- **Protein-level editing** — `plan-residue-edit` (what changing residue *n*
  would do, without doing it) and `edit-residue` (do it). The residue is
  resolved to its three plasmid base pairs through strand, `/codon_start`,
  introns and the origin — the mapping you would otherwise do by hand — and the
  codon is chosen from the active codon-usage table, with `alternatives` ranked
  so you can pick one that avoids a site you care about. `silent`,
  `creates_stop` and `removes_stop` are reported rather than refused.
  `initiator` is set when residue 1 is a start codon the CDS's annotation
  reads as Met (see `find-feature`): `wt_aa` is then `M`, and changing the
  codon to ATG is a silent edit.
- **Reads + verification** — `read-consensus` combines every read STORED on a
  plasmid: for each difference, how many reads that COVER that base show it and
  how many looked and disagreed (`confirmed` / `single_read` / `unconfirmed` /
  `clean`). `uncovered_spans` is part of the answer, because a plasmid can read
  "100% identity" over the half that was sequenced. `verify-against-reads` takes
  read SEQUENCES instead, and its optional `read_quality` (per-read Phred
  arrays) splits each read's differences into the ones it supports and the ones
  sitting in unreliable basecalls. Each read is judged on its COVERED identity —
  over the stretch of reference the read spans, where a deletion or insertion
  inside that stretch counts against it and an `N` is a no-call, neither match
  nor mismatch. A read that covers nothing (all `N`) is never a pass, and a
  read that does not span the whole plasmid is marked `partial` (with its
  `covered_bp` / `coverage_pct`): a pass then confirms that window only. A
  read with fewer than 20 aligned bases is `too_short` and never passes. The
  reference's topology is honoured throughout — a linear reference is never
  judged as a circle — and a local-mode read's clipped ends are not counted
  as deletions.
- **Ordering + the bench** — `export-primers` writes an order sheet
  (`generic` / `idt` / `plate` — row-major A1..A12 wells, rolling onto plate 2
  past 96 oligos), closing the gap where only the GUI could order oligos.
  `pcr-program` + `list-polymerases` give the thermocycler block for a product
  length and primer Tms; every number carries the rule that produced it, and
  with no Tm supplied the program says it is using a conventional default
  instead of presenting an invented number as derived.

## Security posture

- **Bearer-token auth on EVERY endpoint**, reads included — the token
  check fires before the handler lookup, so an unauthenticated probe for
  any path gets a uniform `401` rather than a `404` that would confirm
  which endpoints exist. (The two pre-envelope endpoints below,
  `health` and `tools`, are the documented exceptions: a client has to
  be able to self-describe before it holds a token.) This section used
  to say reads were unauthenticated; they have not been for some time,
  and a reader planning around that would have mis-set their own
  expectations about what a co-resident local process can read.
- **Localhost only** (`127.0.0.1`) — single-tenant by design. Do not
  expose on a LAN.
- **Inputs are length-, range-, and shape-validated at the boundary.**
  A request body must arrive with a `Content-Length`: one sent with a
  transfer coding (chunked, gzip…) answers `411`, as does an HTTP/1.0
  request that carries a body without one — it used to run as an empty
  request. With an idempotency key, a body too deeply nested to fingerprint
  is refused (`400`) rather than risking a replay of another request's
  answer.
- **Symlink refusal**: write paths go through
  `_check_agent_write_path` which walks the full ancestor chain via
  `resolve()` divergence + per-segment `is_symlink()`. Pre-fix this
  only checked the immediate parent — see the symlink ancestor-chain
  regression in [`docs/invariants.md`](invariants.md).
- **Read-dir traversal** uses `lstat` + `S_ISDIR` to refuse
  directory-symlink escapes.
- **Per-handler size caps** — `_h_load_file` 50 MB
  (`force=true` override), agent paths capped via
  `_safe_file_size_check`, manifest reads capped at
  `_PRE_UPDATE_MANIFEST_MAX_BYTES`.
- **Secrets stay out of the agent surface.** The Plasmidsaurus Client
  Secret is excluded from the settings allowlist (so get-settings can't
  read it back and set-setting can't change it) and is redacted to
  `<redacted>` in the change log + event stream. The Plasmidsaurus
  download endpoint streams over the same hardened, HTTPS-only,
  size-capped fetch path as the rest of the network layer and verifies
  a zip-archive magic header before writing to disk.

## Reading a library entry without loading it (`entry`)

These read endpoints take an optional **`entry`** — a library entry's display
name or id — meaning *answer about this entry, do not touch the canvas*.
`tests/test_entry_reads.py` asserts this list is the live set, so it cannot
drift the way it did between 2026-10-31 and 2026-12-27:

```
check-acceptor-vector    export-region            features
find-feature             find-orfs                find-sequence
get-feature              get-history              get-sequence
list-features            list-restriction-sites   plasmid-overview
predict-transcript       simulate-gel
```

```bash
curl -s -H "Authorization: Bearer $TOKEN" localhost:6701/plasmid-overview \
     -d '{"entry": "pUC19"}'
```

Without `entry` nothing changes: every one of them answers about the loaded
canvas exactly as before.

**Why it exists.** `load-entry` is a *write* — it reseats a canvas a running
GUI also owns — so a `--read-only` attachment could call `list-collections`,
`list-library` and `search-library` and then do nothing with any result.
Browsing a library you cannot open is close to useless. `entry` is a pure
read: no lock, no mirror write, no canvas mutation, so it answers under
`--read-only` exactly as it does in a normal session. (`load-entry` is
deliberately **not** reclassified: a read-only guest mutating a shared canvas
is a worse idea than this parameter.)

The rules, each because its absence would be a wrong answer rather than a
refusal:

- **Resolution is `load-entry`'s own** — the same function, so a key cannot
  mean one molecule to a load and another to a read. Active collection first,
  then the others; a unique cross-collection hit answers and names its
  `collection`; an ambiguous key is a `409` listing the holders; `collection`
  pins the search.
- **An unknown entry is a `404` naming it**, never an empty result — so "no
  sites" and "no such entry" stay distinguishable.
- **`collection` only qualifies `entry`.** On its own it is a `400`: it would
  otherwise be dropped in silence while the caller believed they had selected
  something.
- **An inert value names no entry and is not an error.** `null`, `""`, `[]`,
  `{}` and `false` leave the canvas as the target, on every endpoint —
  including the ones that refuse `entry`, so a typed client or an LLM tool
  layer that fills every field it knows about is not rejected for it. A value
  that *looks* like a selector and selects nothing — a whitespace string, a
  number — is a `400`, because that one is a mistake rather than an unset
  field.
- **Every entry-targeted response carries `entry` and `collection` back**, so
  the basis of the answer is in the answer.
- **An endpoint that does not implement `entry` refuses the key** (`400`,
  listing the ones that do). Read endpoints echo no `ignored` list, so a
  dropped `entry` would have answered about the canvas and read as an answer
  about the entry.
- **So does any other spelling of "which molecule"** (`[INV-251]`, 2026-12-27).
  `name`, `id`, `sequence` and `collection` on a read that does not implement
  them are a `400` naming the key, for the same reason and not only on writes.
  Until this landed the rule above was enforced for `entry` alone: a payload
  naming a 2500 bp library entry via `name` got a `200` describing the 1000 bp
  plasmid on the canvas. If you mean "answer about that molecule", pass
  `entry`; if the endpoint does not take `entry`, it cannot answer about
  anything but the canvas and will now say so instead of guessing.

  The refused spellings are `name`, `id`, `sequence`, `plasmid`,
  `plasmid_name`, `molecule`, `construct`, `record`, `dna`, `entry_name`,
  `entry_id`, `collection`, `source_collection`, `from_collection` and
  `to_collection` (`[INV-252]`, same day). Any of them is refused **only** by
  an endpoint that provably never reads it — `digest` takes a `sequence` and
  `update-feature` takes a `name` as its label, so neither is refused there.
  An inert value (`null`, `""`, `[]`, `{}`, `false`) names nothing and always
  passes, so a typed client may keep sending fields it is not using.

  `template`, `seq`, `label`, `accession` and `target` are deliberately **not**
  in that list: each is a current parameter with a data meaning rather than a
  routing one, and refusing those would refuse data, not a mis-routing.
- Where an endpoint already has a selector of its own, passing both is a
  `422`, not a silent precedence: `simulate-gel` with `entry` **and** a
  non-empty `template_seq`, `get-history` with `entry` **and** `name`/`id`.
  `simulate-gel`'s `template_circular` is the exception — with `entry` the
  topology is the entry's own whatever the flag says, because `false` is the
  unset value of a boolean for most typed clients; the response **echoes the
  `template_circular` it used** rather than refusing or staying silent.

Two notes on what the answers mean. `plasmid-overview`'s `unsaved` is `false`
for an entry by construction — the answer is about what is on disk, and
reporting the canvas's dirty flag beside an entry's features would be two
molecules in one response. And the `idx` on an entry's feature rows is the
index that feature *will* have once the entry is loaded; it is not a canvas
handle, which is why `update-feature` / `delete-feature` refuse `entry`
outright rather than accepting a row index resolved against another plasmid.

`simulate-gel` and `get-history` were already canvas-free — the former takes
its template from the caller, the latter always answered about a library entry
— so `entry` buys them convenience and one uniform rule, not new reach.

## Cross-collection lookups

`load-entry` resolves **across collections**: it checks the active
collection first, then the others. A unique cross-collection hit loads
(and the response names its `collection`); an ambiguous name returns
`409` listing the holders; pass `collection` to pin the search.
`search-library` is cross-collection too, and the `id` it returns is a
valid `load-entry` key.

The mutation endpoints `rename-plasmid`, `set-plasmid-status`,
`delete-from-library`, and the lookup in `diff-plasmid` operate on the
**active collection only** (via `_load_library()`). To target a plasmid
elsewhere, `set-active-collection` to its home first — `search-library`
shows which collection holds it.

`delete-from-library` is **undoable by the human**: every entry it removes
is pushed onto the running app's library-undo stack, so the user can press
`u` (or Ctrl+Z) in the library panel and take back what an agent deleted —
restored to its original slot, newest first, for the rest of that session.
It matches by NAME, so one call can remove several entries; they come back
in their original order. Nothing is recorded if the save fails. Managing
the library IS an agent's job; what stays unreachable over HTTP is the
whole-data **master wipe**, which has no endpoint by design (enforced by
`tests/test_master_delete.py::test_no_agent_endpoint_exposes_wipe`).

`transfer-annotations` resolves its `source_id` **across collections**
(like `load-entry`): the active collection first, then the others, by
display **name or id**. Pass `source_collection` to pin the search, and an
ambiguous key across collections returns `409`. So a backbone in a
non-active collection transfers onto the loaded record without a temp copy.
To apply (not preview) pass `apply: true` — or the legacy `dry_run: false`;
the default is a dry run.

**Read the `skipped` block.** The response carries
`skipped: {min_len, considered, below_min_len, shortest_skipped_len,
no_sequence_match}`, because the default `min_len` of 30 drops every
promoter, operator, RBS, fusion overhang and restriction site *before* the
search runs — so a small `count` usually means the threshold, not a
mismatch. Lowering `min_len` picks those up at the cost of short features
matching in many places. For "same backbone, one block swapped" prefer
`carry_annotations` on the assembly endpoint, which maps coordinates
instead of searching sequence. A palindromic feature (any restriction
site) is searched forward only — scanning both strands used to emit the
identical span twice with opposite arrows.

`list-library` lists the active-collection library by default; pass
`{collection}` to scope it to any one collection's plasmids without
switching the active collection (`404` if there's no such collection).

### Name integrity

`load-entry` stamps the entry's stored display name onto the loaded
record, so a later `save` / `add-current-to-library` round-trips the real
name (spaces preserved) instead of the underscored GenBank LOCUS. A
record pulled in with `fetch` (inspect-only, `saved:false`) is **not**
auto-filed on `save` — creating a new library entry requires an explicit
`{create:true}` so an inspection can't silently pollute the active
collection. Unknown body keys are echoed back under `ignored` rather than
silently dropped. A stricter guard applies to a closed set of **routing /
selection** params (`collection`, `source_collection`, `bin`, `parts_bin`,
`enzyme`, `enzymes`, `orientation`, `rename`, `carry_annotations`): passing
one to an endpoint that
doesn't accept it is a hard **400** (it would change *where/how* the op applies,
so a silent drop is the SC-D footgun) — while any *other* unknown key stays soft
for forward-compat. The check is central, on every WRITE endpoint: the
dispatcher derives the keys each handler actually reads from its own code
(following `payload` into the helpers it is passed to) and refuses a routing
key the handler would ignore with `400` and `unsupported: [...]` —
`delete-part {"parts_bin": "Archive"}` used to answer `200` and delete from
the ACTIVE bin. The analysis follows a key read inside a constant-tuple loop
and reads an f-string key as its shape — so `traditional-clone` is known to
take `vector_collection` / `insert_collection` and a bare `collection` is
refused, rather than the product quietly landing in the active collection. A
routing key sent EMPTY (`null`, `""`, `false`, `[]`, `{}`) is inert and never
refused — typed clients send optional fields that way. A handler whose reads
cannot be fully traced is left alone rather than guessed at.

`load-file` and `add-current-to-library` accept optional `{id, name}`
overrides to stamp the record's identity directly. This is the
deterministic fix for a **batch build loop**: a from-scratch `.dna`
carries no name packet, so without an override every such file loads as
id `Cloned` and a loop of `add-current` calls silently REPLACES each
prior entry (the library dedups by id) down to a single survivor. Pass a
unique `id` (scrubbed to `[A-Za-z0-9_-]`, 32-char cap) per build — and a
spaced `name` for the display name — and all N persist. The override is
applied to a copy, so the live canvas record is untouched.

## Concurrency

- Heavy ops (BLAST build, BLAST search, HMMscan, alignment) run in
  `@work(thread=True)` workers; the API returns immediately with a
  status the client can poll, OR blocks the request until the worker
  completes — endpoint-specific.
- A fixed set of CPU- or network-heavy endpoints (`blast`, `hmmscan`,
  `multi-align`, `optimize-protein`, `verify-against-reads`,
  `analyse-read-heterogeneity`, `fetch`, `blast-online`, `design-guides`,
  `scan-terminators`, `map-transcription`, … — `_AGENT_HEAVY_ENDPOINTS`) share
  a concurrency cap of half the CPU cores (at least 2). A call past the cap is
  answered at once with `503` and `retry_after: 2` rather than queued; nothing
  ran, so retrying it is safe.
- The agent server uses `_agent_save_or_500(save_fn, label)` for
  every `_save_*` call so an OSError / RuntimeError becomes a 500 +
  in-app notify, not a silent in-memory / disk desync.

## Discovery + introspection

```bash
splicecraft-cli tools             # list every endpoint + one-line doc
splicecraft-cli status            # current record snapshot
splicecraft-cli features          # features on the loaded record
splicecraft-cli call <endpoint> --json '{...}'   # call ANY endpoint
```

`call` is a generic passthrough that reuses the same token / host / port
plumbing as the named subcommands (method defaults to POST when `--json`
is given, else GET), so a client never has to hand-roll HTTP against the
private `_request`. An HTTP error surfaces as structured JSON (with
`http_code`) plus a non-zero exit, instead of a hard exit that would kill
a batch mid-run.

See the [CLI sidecar](cli.md) for the full convenience wrapper.
