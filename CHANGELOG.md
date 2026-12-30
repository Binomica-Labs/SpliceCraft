# SpliceCraft Changelog

> **Archive policy:** entries older than 12 months are rotated into
> `CHANGELOG-archive/YEAR.md` and linked from the bottom of this
> file. Until then, everything stays here for grep-ability. Current
> active window: **2026-03-23 → present** (nothing eligible for
> rotation yet — the project shipped its first release in March 2026).

> **Per-release format:** versions follow `MAJOR.MINOR.PATCH`, ISO
> dates (`YYYY-MM-DD`), and one-line headlines. The release script
> auto-prepends a stub from the commits since the last tag; the
> maintainer hand-fills the body before tagging. See
> `RELEASE_CHECKLIST.md` for the full release workflow.

---

## [1.3.32] — 2026-12-29

### New features

- **Fourteen new agent endpoints, and a machine-checked map of what still has
  no door.** Every command in the app is supposed to be reachable by an agent
  too. That parity was last checked by hand in October, and nothing pinned the
  result — twenty-six endpoints landed in the ten weeks after, so a new button
  with no matching endpoint, or an engine that no endpoint could reach, went
  back to being invisible. It is now checked automatically on every test run:
  every command is either mapped to the endpoints that do its job or written
  down as deliberately UI-only, with the reason. The check works in both
  directions, so an entry that gains a door has to be removed rather than left
  as fiction, and it fails rather than passing quietly when it cannot read
  something.

  The measurement was reassuring — the surface was already in good shape, and
  the gaps were concentrated rather than spread thin. The backlog it found is
  now empty, and two of the last items were closed by deleting the entry
  instead of building anything: checking first showed one capability was
  already better covered through another endpoint than it was in the app.

- **Take a full, restorable copy of your data whenever you want.**
  `snapshot-data` captures every data file and directory right now — the thing
  to call before a risky batch of changes — and hands back the id that restores
  it, so create, list and restore are one loop. Previously the only complete
  copies were the one taken at launch each day and the one taken before an
  update, neither of which helps mid-session. `reclaim-disk` goes the other
  way and reclaims the space the backup safety nets have built up, doing only
  what a relaunch would already do, and both report exactly what they removed.
- **Save an assembled expression cassette into your library.** The assembler
  would tell you whether a cassette's frame, motifs, scars and repeats were
  sound, and then there was no way to keep the construct. `save-cassette` files
  it with every element as a properly typed feature. It re-runs the assembler
  rather than trusting what it is handed, and refuses a frameshifted cassette
  unless you insist — a saved construct outlives the conversation that built
  it.
- **Pull a plasmid's annotations into your feature library.** `capture-features`
  takes the features off a record so you can re-annotate them onto other
  constructs; an agent could add features to the open plasmid but had no way to
  put one in the library.
- **Finding the robot, and seeing the deck without one.** `ot2-discover`
  answers *where is the OT-2*: it sweeps your own network, including the USB
  link, confirms each candidate with a real health check and reports how many
  addresses it contacted beside what it found — so an empty answer reads as
  "nothing replied on these addresses", never "you have no robot". Every other
  OT-2 call needs an address, so without this an agent on a fresh machine
  could neither find the robot nor be told where it was. `ot2-deck-map` draws a
  planned deck as a text grid offline, no robot attached.
- **Cherry-pick by plasmid name instead of by well.** `ot2-cherrypick` builds
  the steps to pull named plasmids off a plated collection into a fresh plate,
  resolving names through the same mapping the plate map reports — so the two
  cannot disagree about which well a plasmid is in.
- **Paste a codon-usage table in the format you exported it in.** A usage table
  can now be pasted as-is, counts per thousand and all, instead of being
  retyped as whole numbers.
- **Smaller additions.** `fetch-protein` loads a protein record by accession,
  which a protein search hit previously had no way to follow up on. `cite`
  hands back the APA reference, BibTeX entry and DOI for the version you are
  actually running. `eval-rna-structure` scores a structure you already have on
  the same scale the folder reports. The active protocol and labware
  collections can be read and set directly. And a GenBank file the reader had
  to repair now says so through the API as well as in the app, so an agent is
  told when the record it loaded is not quite the file on disk.

### Bug fixes

- **A mistyped collection name silently widened every restriction scan.**
  Setting the active enzyme collection through the general settings door
  checked the *shape* of the name and never that the collection existed, so a
  typo was accepted and stuck — while the dedicated endpoint for the same
  setting refused the very same name. It was not a harmless mismatch: a
  collection that cannot be found reads as *no* collection, and no collection
  means scan the full master catalog, so a carefully narrowed list quietly
  became the widest possible answer, still presented as yours. Settings that
  name something — your enzyme, protocol or labware collection, your grammar,
  the assistant's model collection — are now checked against what exists before
  being written, and refused when they would point at nothing. Clearing one is
  still fine; "none selected" is a real state.
- **A pasted codon table missing an amino acid was stored without comment.**
  The optimizer only raises on a missing residue when a protein actually
  contains it, so a partial table looked fine until the first construct that
  needed that residue — and the error then named the amino acid rather than the
  table it came from. Both paths that accept a pasted table, the Import tab and
  the agent endpoint, now turn it away where you paste it and name the
  residues. The test is coverage, not codon count: an export that omits
  zero-count rows is still fine, as long as every amino acid keeps at least one
  codon.

### Hardening

- **An on-demand snapshot could have deleted your update rollback.** Found
  while hardening the new endpoint, before it ever shipped: these copies share
  a retention pool with the copies taken before an update, five kept and the
  oldest pruned. The guard meant to protect the last copy the endpoint did not
  itself take predicted the pruning from a *different* list than the sweep
  deletes from, so it measured nothing at risk, reported success, and removed
  the previous release's rollback. Prediction and action now read the same
  list, both name what they would remove, and a call that would take the last
  such copy is refused unless you override it.
- **The cherry-pick endpoint emitted three things it did not say.** A repeated
  destination well pooled two different plasmids into one and reported success;
  a misspelled tip policy was quietly replaced with the plan's default, leaving
  the returned steps naming something the robot would not do; and a collection
  bigger than its plate was truncated without mention. All three are now
  refused or reported by name.
- **The assistant's endpoint catalogue stopped being truncated.** Adding
  endpoints pushed the full list past the size limit for a tool result, which
  is the old failure where it came back as a fraction of what exists. The
  catalogue now has its own budget, because completeness is the whole point of
  it, while every other result keeps the tighter one.
- A cassette saved to the library gets its name cleaned up for the GenBank
  record going in, rather than leaving an invalid accession line for another
  tool to choke on.

---

## [1.3.31] — 2026-12-28

### Documentation

- **New page explaining what the provenance ledger proves, and what an external
  timestamp would add to it.** The ledger records every agent write to a hash
  chain, and it has always said plainly that this proves *order and integrity*
  rather than *time* — every timestamp on it comes from your own machine's
  clock, which you can set to anything. What was missing was the next step:
  what it would take for a timestamp to mean something to somebody else, and
  what that would and would not buy you.

  The new page covers it, and leads with the part most descriptions of this get
  backwards. An external anchor proves a design existed **at or before** a given
  moment, and never that it was created **at** that moment. So it can support
  "this construct was in my records by the 14th" and can never support "I
  designed this on the 14th and not before". It also means that how often you
  anchor *is* your timestamp resolution — an anchor only covers what was already
  in the chain when it was taken.

  Both mechanisms are laid out with their real trade-offs: a timestamp authority
  (immediate and small, but you are trusting that authority, and verifying years
  later means you kept its certificate yourself) and the Bitcoin-backed option
  (no single trusted party, but hours of delay and a two-stage process in which
  a stamp reads as finished before it actually is). Also the free option that
  works right now — the chain head is already yours to read, and writing it down
  somewhere dated and off the machine is modest but genuine protection.

  Nothing about the ledger itself changed in this release. Anchoring is still
  not built; the page records what it would take and why it is on hold, so the
  reasoning is written down instead of being re-argued later. You will find it
  in the documentation under Data safety and backups.

## [1.3.30] — 2026-12-27

### Bug fixes

- **A read that was told which molecule to answer about could answer about a
  different one.** If you asked a question about a plasmid in your library by
  naming it — `{"name": "pMyConstruct"}` — and the endpoint did not actually
  support being pointed at a library entry, it did not say so. It answered
  about whatever was on the canvas instead, with a `200 OK` and nothing in the
  reply to say the name had been dropped. A search for a restriction site came
  back with the canvas plasmid's hits; a transcript prediction described the
  canvas plasmid's gene. The answer looked authoritative and was about the
  wrong DNA.

  Every such request is now refused with a `400` that names the key it cannot
  honour and explains that no answer was computed. The same already happened on
  anything that *writes*; it should always have applied to reads too, because a
  read gives you no "ignored fields" list to notice the problem from.

  Alongside `name`, `id` and `sequence`, the refusal now covers `plasmid`,
  `plasmid_name`, `molecule`, `construct`, `record`, `dna`, `entry_name`,
  `entry_id`, `from_collection` and `to_collection` — the other ways of
  spelling "this one, please". An endpoint that genuinely reads one of those
  is unaffected: `digest` still takes a `sequence` to digest, and
  `update-feature` still takes a `name` as the new label.

- **Six more endpoints had the same fault and were missed by the first fix,
  including two that write.** Digesting, checking a primer, checking a primer
  pair and finding open reading frames all still answered about the canvas when
  handed a molecule name; editing a feature and making an L0 part silently
  ignored which collection or bin you named. Finding open reading frames was
  the sharpest case: it *does* support being pointed at a library entry, so the
  documented spelling worked and the near-miss quietly did not. All six are
  fixed, and the protection is now proven to cover every endpoint that chooses
  which molecule it acts on, rather than only the ones that happened to be
  readable.

### New features

- **Two more reads can answer about a library entry without opening it.**
  Searching for a sequence and predicting a transcript now take an `entry`
  naming a plasmid in your library, like the reads that already did. Both are
  what you want when looking over a collection — *does this construct carry the
  motif*, *what does its message look like* — and until now the only way to ask
  was to load the plasmid onto the canvas, which a read-only session attached
  to a running SpliceCraft is not allowed to do.

### Hardening

- **A dependency update that would break installing on Intel Macs now fails
  the checks instead of passing them.** The same proposed version bump had
  arrived and looked fine three times, because the check that would have caught
  it only ran at release time, and the test matrix is Linux-only. It now runs on
  every pull request.

- Our own checks can run again on a machine with less memory, and the two
  publishing jobs no longer run — and fail — on a repository that must never
  publish.

- Three interface tests no longer assume how fast the machine running them is.

### Compatibility

- Requests that were previously accepted can now be refused with a `400`. This
  is deliberate and is the bug fix above: those requests were being answered
  about a molecule other than the one named. If a script of yours relied on
  passing a name to an endpoint that ignored it, it was not getting the answer
  it appeared to be getting. Pass `entry` where the endpoint supports it; where
  it does not, the endpoint can only speak about the loaded plasmid and now
  says so.

---

## [1.3.29] — 2026-12-26

### New features

- **A tamper-evident provenance ledger.** SpliceCraft now keeps an append-only
  record of what changed, in `provenance/ledger.jsonl` inside your data
  directory. Each entry carries the SHA-256 of the entry before it, so altering
  or removing anything written earlier invalidates every hash after it and
  shows up immediately. Every successful agent write is recorded, and Master
  Delete records its human authorization before it wipes. Two read-only agent
  endpoints, `ledger-verify` and `ledger-tail`, let a script check the chain and
  read recent history.

  **What it does and does not tell you.** It proves *order* and *integrity* —
  that entries were written in this sequence and none has been altered since.
  It does **not** prove *time*: every timestamp is your own machine's clock,
  which you can set to anything. Anchoring the chain to a source outside the
  machine, which is what would change that, is deliberately not built yet, and
  the app never claims more than it measured — a test checks the wording.

  Note that Master Delete still wipes the ledger along with everything else —
  a clean slate with exceptions would not be a clean slate, and people wipe for
  privacy. It hands you the final chain hash on the way out: those 64
  characters commit to the whole history before the wipe, so they are worth
  keeping somewhere else if the record matters to you.

- **Agents can see and set much more of your configuration.** The settings an
  agent can read and write went from 20 keys to 35, including the whole BABS
  assistant configuration — which model it runs, the chat protocol, temperature,
  recall and so on — plus the labware and protocol collections and the notebook
  spellcheck dictionary.

  Settings an agent may *not* write are now **visible instead of invisible**.
  `get-settings` lists them with a reason: a credential, a network gate, a
  retargeting setting, one owned by a dedicated endpoint, or internal
  bookkeeping. For credentials it reports only whether one is configured,
  never the value or its length. Asking to set one now explains why it is
  refused and, where applicable, names the endpoint that does work — instead of
  claiming the setting does not exist.

  Your API keys and the online-search gates stay human-only, as before. Four
  further keys joined them: arming the local model's tools, its write policy,
  its system prompt, and auto-connecting to the OT-2. Each of those lets one
  agent arm another and then let it act, which is the thing the gates exist to
  prevent.

### Bug fixes

- **Domestication ignored enzymes your grammar told it to avoid.** A cloning
  grammar lists the recognition sites that must not appear in a finished part,
  but the codon optimizer scrubbed a separate global list instead — so with a
  grammar declaring BsaI, Esp3I and BbsI, and an "avoid sites" list naming only
  the first two, parts came out clean for two of the three and carried live BbsI
  sites for the third. The app said nothing. Which answer you got depended on
  which screen you used. The optimizer still scrubs your configured list (that
  is your setting, and widening it silently would change DNA you may already
  have ordered), but it now tells you exactly which of the grammar's enzymes the
  list misses, and where those sites sit in the sequence it just built.
  Isoschizomers are compared by recognition sequence, so BsmBI counts as
  covering Esp3I rather than being reported as a gap.
- **A grammar did not necessarily scrub what it cuts with.** If a custom
  grammar's forbidden-site list left out its own enzyme — easy to do, since new
  grammars start with that list empty — the domesticator fell back to the
  Golden Braid defaults regardless of what the grammar actually cut with. A
  grammar built on BbsI scrubbed BsaI and Esp3I, reported a clean part, and left
  every BbsI site in place, to be cut during the very reaction the part was
  designed for. A grammar's own enzymes are now always scrubbed, and an enzyme
  name that is not in the catalog is reported rather than skipped in silence.
- **Three settings skipped validation when loaded.** The OT-2 host and
  auto-connect settings and the BABS learn slug were read and written but never
  declared, so a corrupted value round-tripped instead of falling back to its
  default.

### Hardening

- **A torn ledger write no longer destroys the entry after it.** If an append
  was cut short — a crash, a full disk — the incomplete line had no newline at
  its end, so the *next* entry was appended onto the fragment and the two
  became one unreadable line. The entry being written was lost silently. A torn
  fragment is now terminated before anything new is written, so an interrupted
  append costs the entry it interrupted and nothing else.
- **One crash no longer makes the ledger report tampering forever.** A torn
  line was treated as evidence of alteration as soon as any further entry was
  written past it, so a single unclean shutdown left the chain permanently
  reading as broken. Verification now rests on the hash linkage between
  well-formed entries — which is what actually detects an altered or deleted
  record — and unreadable lines are reported alongside it instead of being
  mistaken for forgery.
- **The ledger no longer re-reads its whole history on every write.** Finding
  the last entry read the entire file, so appending grew more expensive the
  longer the record got, on the exact path that lengthens it.
- **Concurrent writes can no longer fork the chain.** Two agent calls arriving
  together could read the same last entry and both chain onto it. The result
  would then be reported as corruption — the tool calling ordinary use
  tampering.
- **A forbidden-site report no longer misses sites in lowercase sequence.**
  The scan is case-sensitive, so a lowercase CDS came back clean when it was
  not.
- Ledger entries with data that cannot be stored are now refused by name,
  rather than failing deep inside with an unhelpful error.

## [1.3.28] — 2026-12-26

### Bug fixes

- **Golden Gate: declaring a part circular worked in the preview and was
  ignored by the save.** A part can be handed to a Golden Gate reaction as a
  linear fragment or as a whole circular plasmid, and the two release different
  pieces — there is no way to tell them apart from the bases alone, so you
  declare which it is. `simulate-golden-gate` read that declaration;
  `golden-gate-assemble`, given the very same request, threw it away and
  digested every part as linear. It didn't warn, and it didn't refuse. So a
  design the preview correctly **refused as ambiguous** — "BsaI releases TWO
  fragments from this part, which one is the part?" — was built and saved to
  your library by the next call, reported as a success. For a circular part
  whose cassette spans the origin, the piece that ends up in the product can be
  the plasmid's **backbone** instead of the part you meant. Both halves now read
  the declaration through the same code, so the preview and the save can no
  longer disagree about what you handed them, and any other endpoint given the
  same setting now says it doesn't take it instead of quietly dropping it.
- **A setting the Golden Gate preview had honoured was reported back as
  ignored.** The preview acted on the per-part topology and then listed it among
  the keys it had disregarded — the reply contradicting what it had just done.
- **"New plasmid" quietly built a linear molecule when you asked for a circular
  one.** The agent API answers with `topology: "circular"` or `"linear"`, but it
  only accepted the setting spelled `circular: true`. Anyone who took a reply and
  sent it back as the next request — the obvious thing to do — got a **linear**
  plasmid with no error. Both spellings are now accepted, and asking for two
  different topologies at once is refused rather than silently resolved.

### Documentation

- **New agent-skill reference `references/rough-spots.md`** — the traps an
  agent actually hits while driving the HTTP agent API: the two-line
  `port\ntoken` token file, endpoints at the root path (not `/api/…`), reads
  taking POST JSON for nested bodies, HTTP-200-with-`ok:false` assemblies, the
  BsaI 1-bp overhang spacer, per-endpoint dry-run keys (`apply` vs `dry_run`),
  dirty-canvas and active-collection targeting, idempotency keys, the sandbox
  recipe, and the two egress gates. Every claim on the page was re-checked
  against a live session before it shipped, which is how the Golden Gate bug
  above was found. It also spells out a rule the API never stated plainly:
  unknown request keys are **soft** by default and come back listed in
  `ignored`, so a `200` is not proof that everything you sent was understood.
  Linked from the skill's Reference material section.

---

## [1.3.27] — 2026-12-20

### Bug fixes

- **Babs' background jobs ignored the model you chose for her.** The Babs
  engine keeps each machine's model choice in a settings file,
  `babs.local.env`, which its own shell and its nightly update both read.
  SpliceCraft started her scripts without it, so every paper search, Learn
  session, corpus recall and re-index it launched ran on the engine's built-in
  defaults instead. On a machine whose chosen chat model isn't the default, a
  Learn session died with "model not found" before fetching a single paper;
  where the default happened to be installed it ran — on a different model, and
  against a different Ollama server, than the one you had picked, without
  saying so. Jobs started from SpliceCraft now run on the same model, embedder
  and server as everything else on that machine.
- **An out-of-date Babs checkout was reported as "not found".** If `~/babs`
  was there but older than this SpliceCraft, the Learn tab said *Babs corpus
  tools not found. Clone … to ~/babs* — advice to clone over the directory
  that holds your corpus — while the Paper scraper tab, on the same checkout,
  looked ready, started, and failed part-way through on an option the older
  engine doesn't have, in a log. Both tabs, the chat notes and the agent API now
  say *out of date*, list what is missing and give the exact command to fix it;
  a checkout sitting on a side branch gets the different advice it needs. The
  Paper scraper still runs on an older checkout, says it can only reach Europe
  PMC until it is updated, and writes the skipped step into the job log.
- **`splicecraft babs-setup` called a stale checkout "ready".** It skipped the
  clone, ran the equally old bootstrap and printed *Babs ready* while the Learn
  tab still said the engine was missing. It now checks first and tells you how
  to update; *ready* is printed only when the BABS tab will actually work.
- **Re-running `splicecraft babs-setup` reset Babs' model and deleted your
  other settings.** The engine's bootstrap rewrites `babs.local.env` from
  scratch. On a machine that was already set up, that put the chat model back
  to the default — downloading several gigabytes to do it — and dropped
  everything else in the file: a custom Ollama server address, an API key. The
  next nightly update then talked to the wrong server. A re-run now keeps the
  model you had and puts every other setting back exactly as you wrote it;
  anything that can't be carried over line by line (a value spanning several
  lines, shell code) is saved whole beside the corpus and its path printed. To
  change model, pass it as before:
  `BABS_CHAT_MODEL=<tag> splicecraft babs-setup`.
- **The two Babs tabs could be working on different checkouts.** With an old
  checkout listed ahead of a current one, papers found by the Paper scraper
  went into a corpus that corpus recall never read.
- **The "re-embed your corpus?" prompt could name the wrong embedding model**
  — the default one, on a machine whose Babs engine was set to use another.

### New features

- **The BABS tab shows the engine's pulse.** The Paper scraper tab now says
  which chat model, embedding model and Ollama server Babs' jobs will run on,
  when the corpus last updated and how many papers that run kept. If the corpus
  has stopped growing — the nightly update switched off, never installed,
  failing, or hung — it says which, and what to type. A corpus could previously
  stop updating for months and look exactly like one that was current.
- **`splicecraft babs-setup --update`** fast-forwards an existing checkout
  before bootstrapping it. It never switches branch, stashes or discards your
  edits; when it can't update cleanly it prints what to run instead. Without
  the flag, an existing checkout's code is left exactly as it is.
- **`babs-status`** (agent API): one read-only call reporting whether the Babs
  engine is installed, current and ready, what it lacks if it isn't, which
  models its jobs run on, and whether its corpus is still updating. The other
  Babs endpoints now say *which* problem they hit instead of "repo not found".

### Hardening

- Babs' settings file is read, never executed. A line that needs a shell to
  work out (`$VAR`, `$(...)`) is listed in the tab instead of being guessed at,
  and every value SpliceCraft does take from the file was checked against what
  a real shell sets from the same file.
- Notes about that file name the line and the setting, never the value — it is
  where API keys go.
- A Babs checkout that was cloned but never bootstrapped now says so in the
  tab, in `babs-status` and in the reply of a Learn session started over the
  agent API, instead of failing on its first import without a word.
- `splicecraft babs-setup` puts your settings back even when it is cut short —
  Ctrl-C, a closed terminal, a dropped SSH session — after the bootstrap has
  already rewritten the file.
- If the existing settings file names a model in a way SpliceCraft can't read
  (through a shell variable, say), `babs-setup` stops before the bootstrap and
  asks you to name it, rather than letting the bootstrap record its own
  default. For the embedding model that default would no longer match your
  corpus index.
- A settings file that is a symlink stays one and keeps its permissions, and no
  temporary copy of it is written next to it.
- A Babs checkout too old to search at all no longer starts a paper search
  that could only fail; the tab says so and the button is disabled.
- A mistyped Babs location (`~nosuchuser/babs`, or a setting that isn't a
  path) is skipped instead of taking the BABS tab down.
- Before the bootstrap runs, `babs-setup` now puts a copy of your settings
  file on disk (inside the checkout's `knowledge_base/`, readable only by
  you) and removes it once every setting is confirmed carried over — so a run
  that is killed or loses power half-way cannot take your settings with it.
- If your settings file points Babs at an Ollama address where nothing is
  listening (a bridge or proxy that is down), `babs-setup` stops instead of
  letting the bootstrap start a second Ollama on that address.
- `babs-setup --update` cannot stash or rebase your work, whatever your git
  configuration says; and if the update fails, setup stops there rather than
  carrying on to "ready".
- The update command the tab and the agent API suggest always names the
  checkout it is about, so pasting it into another shell cannot act on a
  different one.
- `babs-setup` tells you when a value from your shell replaces one in the
  settings file (a shell with Babs' venv activated still carries the file's
  older values), and when the checkout it set up is not the one SpliceCraft
  will actually use.
- Each Babs feature now asks only for what it needs: a checkout from between
  two engine releases keeps its memory, while corpus recall and page ingest
  say exactly what is missing instead of failing inside the engine.
- `export A=1 B=2` on one line of the settings file is read as the two
  settings it is. A `BABS_PACK` line there is deliberately not applied to
  jobs SpliceCraft starts, so recall always reads what a search just added.
- If an out-of-date checkout is listed ahead of the one in use, the tab and
  `babs-status` name it instead of skipping it silently.

## [1.3.26] — 2026-12-18

### Bug fixes

- **Typing in the library search box could offer to delete a plasmid.**
  Pressing forward-`Delete` while typing a plasmid name didn't delete a
  character — it opened the *delete this plasmid* confirmation. Five more keys
  were taken the same way: `Home` and `End` moved the plasmid map instead of
  the text cursor, `Ctrl+A` selected the whole sequence instead of the search
  text, `Ctrl+C` copied the DNA instead of what you had typed, and `Ctrl+U`
  didn't clear the line. The search box now keeps its own editing keys, and
  every one of those shortcuts still works everywhere else. (`Ctrl+U` and `F9`
  still take a UI snapshot from anywhere, on purpose.)

### New features

- **The feature editor has a Delete button.** Press `Enter` on a feature and
  there's now a **Delete** next to Cancel: the annotation goes, the DNA is
  untouched, and `Ctrl+Z` puts it back — the same thing the `Delete` key does,
  but reachable without one. Two people in a row concluded SpliceCraft
  couldn't remove annotations at all, and both went looking in this dialog
  first.

### Documentation

- **`Delete` is `Fn`+`Delete` on a Mac, and the help now says so.** The key
  labelled *Delete* on a MacBook is backspace, which the app reads as a
  different key — so the documented way to remove an annotation did nothing,
  silently, with no button or menu to fall back on. The `?` overlay, the
  README, `docs/features.md` and `docs/keybindings.md` all name the right key,
  and the overlay's macOS section explains it. Full-size Apple keyboards have
  a separate forward-delete that works on its own. Thanks to **@funnirudh**
  for working out the cause and writing it up (issue #36), and to
  **@ukleiner** for issue #35, which was the same wall from the other side.

## [1.3.25] — 2026-12-18

### Bug fixes

- **A plasmid imported from a folder could change its internal id the next time
  SpliceCraft started.** A GenBank file whose record name differed from the
  file name got one id at import and a different one at the next launch, so
  anything that referred to it in between (a construction's history, for
  example) lost the link. The same applied to files imported from a
  multi-record GenBank or FASTA file whose names differ only in punctuation.
  Each plasmid now gets the id it keeps.
- **The bulk-import script (`scripts/bulk_import.py`) couldn't save anything.**
  SpliceCraft's protection against stray writes refused it, so every run ended
  in an error and created no collection. It is now one of the programs allowed
  to write your library, and it earns that the way the app does: it takes the
  data-folder lock first, so it refuses to run while SpliceCraft is open
  instead of writing under it. Its new `--recursive` option imports subfolders
  too, and it no longer crashed after a successful save.

---

## [1.3.24] — 2026-12-18

A cosmetic and agent-side-door audit: what the app *shows* you, and what an
assistant driving it is allowed to do on its own.

### Bug fixes

- **Find feature (`Ctrl+/`) did nothing in most terminals, and on a Mac there
  was no other way to open it** (issue #6). Most terminals send `Ctrl+/` as the
  same signal as `Ctrl+_`, which the app wasn't listening for, so the shortcut
  only worked in terminals that support the Kitty keyboard protocol. Both keys
  now work. If `Ctrl+/` still does nothing in yours (macOS Terminal.app is
  reported not to send it at all), press **`Ctrl+_`** (Ctrl, Shift and the
  minus key on a US layout), use the new **File ▸ Find feature in this
  plasmid**, or press **`Ctrl+K`** and type "feature". The `?` help says so
  when you're on macOS.
- **`Ctrl+K` and typing "ORF" opened the wrong tool** (the plasmid comparison),
  although the `?` help said that was how to reach Find ORFs. The command
  palette now lists **Find ORFs** and **Find feature**.
- **Importing a folder could overwrite the saved original of a `.dna` plasmid
  already in your library** when a file in the folder had the same name, even
  if that import was then cancelled or refused because the name was taken.
  Exporting the existing plasmid back to `.dna` then had to rebuild the file
  from scratch. Each import now keeps its own copy.
- **Creating a collection from a folder that imported nothing left an empty
  collection behind** (issue #31). Trying again under the same name was then
  refused because the name was taken. Now nothing is created, the message says
  so, and you can fix the folder and try again. An assistant creating a
  collection from such a folder gets the same answer instead of an empty
  collection.
- **The `?` help showed a key for exporting a selection that most terminals
  never deliver.** It listed `Ctrl+Shift+X`, which most terminals send as plain
  `Ctrl+X`: nothing happens, or, if a text box has focus, its text is cut. It
  now shows **`Alt+Shift+X`**, the key that works (or File ▸ Export
  selection).
- **An assistant could switch your online-search settings back on by restoring
  a backup.** The settings that decide whether anything leaves your machine —
  "Allow agent online BLAST/HMMER", "Allow Babs online database lookups", the
  SearXNG address and your saved API keys — are deliberately yours alone to
  change. But restoring the settings file from a backup rolled *all* of them
  back to whatever they were in that backup, which let an assistant re-arm a
  switch you had turned off. Restoring settings now keeps your current values
  for those and tells you which ones it kept; everything else restores as
  before. The same keys are also kept when you import a data archive someone
  sent you, which was missing the SearXNG address and your API keys.

- **"please don't save them" was read as "yes, save them".** After Babs offered
  to save something, any reply beginning with a polite word — including an
  outright refusal — was treated as agreeing to her offer. Fixed: "please" on
  its own is no longer agreement, and a reply that says no is read as no.

- **Searches and online BLAST ran without asking, even in hands-off mode.**
  Babs already asks before opening a web address she made up herself. The same
  reasoning never reached the lookups that actually send data out — including
  online BLAST, which ships your sequence. She now asks before any of them once
  the turn has read something from outside (a fetched page, a search result, a
  recalled paper), and stays quiet when it hasn't.

- **The approval dialog cut off long requests without saying so.** Anything past
  1,500 characters simply wasn't shown, so a long "remember this" note was
  approved on its first third. It now says how much more there is.

- **Export selection opened as an unframed wall of text** instead of a dialog.

- **Two Sequencing buttons had no visible label** on terminals around 36 rows
  tall — "Fetch by item code" and "View verification report" rendered as a bare
  line.

- **Plasmid names with a colour word in brackets could vanish.** A collection
  called `Lab stock [green]` displayed as `Lab stock `, so two different
  collections looked identical in the "move to" picker. Fixed there and in the
  backup list; other tables still do this and are being worked through.

- **The underscored GenBank name was showing instead of your own.** Every "Loaded
  …" and "Saved …" message, and the alignment messages, used the file's internal
  name rather than what you called the plasmid.

- **Hints that didn't fit their box were cut mid-word.** "from bp" showed as
  "from b", the feature-library filter never mentioned that it searches aliases,
  and the robot address example cut to `opentrons.l` — which looks like a real
  address and isn't.

- **"1 features"**, and an ISO date in the restore-from-backup list.

- **`SPLICECRAFT_AGENT_API=off` switched the agent API on**, and
  `SPLICECRAFT_READ_ONLY=on` left writes enabled. Both now understand the usual
  yes/no spellings and say so when a value isn't one.

- **`POST /tools` ignored its own filter** and returned the whole catalogue —
  the form the command-line client uses.

- **Exporting a region could report a base the plasmid doesn't have.** Asking
  for a region starting at the very end of a circular plasmid labelled it
  "301..5" on a 300-base plasmid and claimed it crossed the origin when it
  didn't.

- **Auto-detecting entry vectors crashed on a malformed grammar list**, and
  answered "done, nothing found" for a grammar id that doesn't exist.

### New features

- **Import a folder and everything inside it** (issue #31). The New Collection
  dialog has an **Include subfolders** box, off by default. Tick it and the
  import also takes the plasmid files in every folder inside the one you
  picked, recording which subfolder each came from. Hidden folders (like
  `.git`) and macOS `__MACOSX` folders are skipped. A symlinked folder is
  never followed but is named, so a linked folder of plasmids doesn't look
  empty. It also tells you if a subfolder couldn't be read or the scan stopped
  at its 500-folder limit. Assistants can ask for the same thing
  (`recursive: true`).

### Hardening

- Checking a folder's subfolders for plasmids now stops where it says it
  stops. A folder holding thousands of small subfolders used to be listed in
  full, and the summary could count files the import would never reach.
- File and folder names from an imported folder are cleaned before they
  appear in a message, so a hostile name can no longer send terminal escape
  codes or reverse the text. Long reasons are shortened.
- An assistant whose folder import brought in nothing was told the folder's
  own name was a file that had failed. It now gets the folder-level
  explanation as a notice, and only real files count as failed.
- Twenty-one buttons in the dialogs had no hover tooltip, and the check that is
  supposed to catch that had stopped looking at the file they live in. It now
  reads every module and fails if it stops finding buttons at all.

- When serving the browser UI, the warning that the page carries your access
  token now appears in the terminal, not only in the log file.

---

## [1.3.23] — 2026-12-07

A fix to the web demo's auto-updater, caught by watching the previous fix run.

### Bug fixes

- **The hosted demo at [splicecraft.bio](https://splicecraft.bio) could have
  quietly stopped updating itself.** The staleguard that keeps the demo in
  step with PyPI writes a log into the demo account's home directory. 1.3.21
  moved that write out of the root shell and into the demo account's own, so
  the script can no longer be talked into writing somewhere it shouldn't —
  but on a server carried over from the older script, that log file still
  belonged to `root`, and the demo account could not append to it. A shell
  does not run a command whose output redirection fails, so the upgrade step
  was skipped outright while the script still reported success and still
  refreshed the version shown on the site.

  The log is reached through a pipe now: an unwritable log gets named on the
  error stream, and the upgrade runs anyway. Logging can no longer veto the
  job it exists to record. The live demo was repaired by hand within the hour
  and is serving the current release; this change is what stops the same
  thing happening on a rebuilt server.

  Also documented: how to redeploy that script from a machine without the
  server's SSH key, which is how this one was found.

---

## [1.3.22] — 2026-12-07

An open web-search backend, and a note on how it got chosen.

### New features

- **Self-hosted SearXNG as the web-search provider** (issue #33). `web-search`
  now prefers a [SearXNG](https://docs.searxng.org/) instance you run
  yourself: open-source, no API key, and your query never leaves a box you
  control. Set *Settings ▸ SearXNG URL* (`localhost:8080` is enough — a
  host, `host:port` or a full URL all work, and a pasted `/search` suffix is
  tolerated).

  Provider order is **SearXNG → Brave → DuckDuckGo**, and the answer's
  `provider` field always names the one that served it, so you never have to
  guess. If you have both a SearXNG URL and a Brave key, SearXNG wins and
  the Settings screen says so when you save.

  Two things worth knowing, because they are the ones that bite:

  - **SearXNG's JSON API is off by default.** A disabled format answers
    `403`, so add `json` to `search: formats:` in that instance's
    `settings.yml`. If it happens, the error says exactly this rather than
    returning no results.
  - **A malformed URL falls through instead of breaking search.** A typo
    does not disable the Brave key you also configured — though the Settings
    screen refuses to *save* an unusable URL in the first place, so a typo
    cannot sit there looking stored while quietly doing nothing.

  **Why this came from a vendor proposal and shipped as something else.** The
  Monid team asked whether they could add their commercial API as an optional
  backend, and they had read the code correctly: `web-search` already was one
  provider in front of a narrow title/url/snippet contract. The seam was
  real — so it got filled with the open option instead of the billed one.
  Nothing about this needs an account.

### Hardening

- A self-hosted instance lives on loopback or a LAN address, which is exactly
  what SpliceCraft's hardened network opener refuses — so this one path
  cannot assert a public host. Two things replace that guard, both tested:
  the URL setting is **human-only** (absent from the agent settings
  allowlist, so an agent cannot aim it at a cloud-metadata endpoint and read
  the reply out of the results), and **HTTP redirects are refused outright**,
  since a search engine never legitimately redirects a query and following
  one is how a trusted local URL becomes a fetch of somewhere else.

- **A self-audit of the above, before it shipped**, which found five things
  in the new code:

  - **A wrong-shaped response crashed instead of refusing.** An instance
    answering `results` as an object rather than a list, or a URL pointing at
    something that is not a SearXNG at all, raised an internal error out of
    the endpoint. Both now say what arrived and suggest checking the URL —
    and a genuinely empty `results` is still just "no hits".
  - **`host:0` silently became `host:8080`.** Port 0 is falsy, so the default
    took over and searched a different target than the one named. Refused now,
    along with a URL over 2,048 characters.
  - **A URL with a username and password is refused rather than stripped.**
    This setting is stored and displayed in plain text — it is a URL, not a
    credential — so a pasted password would have ridden out in the Settings
    screen and any diagnostic bundle. Dropping it quietly was no better:
    basic auth would then fail with an unexplained 401. The refusal explains
    why and never echoes the password back.
  - **A result with no URL is dropped** rather than passed on as a hit with
    nothing to open.
  - **A bad URL now says which part is wrong** — the port, the scheme, the
    length, the credentials — instead of restating the expected format.

## [1.3.21] — 2026-12-07

Seven user reports closed — five feature requests and two bug reports. Two of the
requests turned out to be **already built and simply never closed** — which
is its own lesson, recorded below.

### New features

- **Export a selected region** (`Ctrl+Shift+X`, or File ▸ *Export
  selection*) — click an ORF or drag a selection and write out just that
  piece: nucleotide as FASTA, nucleotide as GenBank *with the annotations*
  clipped and rebased, or the protein translation as FASTA. Requested as
  issue #29.

  The translation says which frame it used, in the dialog *before* you pick
  it and in the agent response after. When the selection is exactly an
  annotated CDS it translates through that annotation — so a minus-strand
  or intron-containing CDS comes out right, rather than reading the top
  strand straight through an intron. Otherwise it reads frame 1 of the
  forward strand and tells you so. A selection that is not a multiple of
  three reports the trailing bases it dropped instead of quietly losing a
  residue. A region export is always **linear**, because a piece cut out of
  a plasmid is linear DNA.

- **In-Fusion / homology-directed cloning** — design the insert primers for
  an In-Fusion HD reaction (part of issue #18). Give it the already
  linearized vector and the insert template; the primers come back carrying
  the vector's own two ends as 15 bp homology arms, with the amplicon they
  predict so you can run it straight back through the assembly and watch
  the circle close rather than taking the design on trust.

  Each arm is named in the result, because a reversed pair still assembles
  perfectly — with the insert **backwards** — and nothing about the primers
  themselves looks wrong. The simulation reuses the Gibson engine instead of
  running a second copy of overlap detection, and says so.

- **Gateway reaction planner** — validate a BP or LR reaction before you set
  it up (the other half of issue #18). It infers which molecule plays which
  role from their annotated att sites, checks the **1 ↔ 1 / 2 ↔ 2 pairing**
  (a swapped pair is the classic Gateway failure and stays invisible until
  the clone comes back wrong), and reports the cassette that transfers, the
  dropout it replaces, the backbone that stays and the byproduct. If a
  molecule's two sites are annotated on opposite strands it warns that those
  recombine into an *inversion* rather than a transfer.

  **It does not produce product DNA, on purpose.** A product att site is a
  hybrid of the two substrate sites, and SpliceCraft only carries the attR1
  and attR2 sequences; the others were not available from any properly
  annotated public record, and every sequence shipped in this tool was
  extracted from one rather than typed from memory. Inventing the junction
  would look right on screen and be wrong at the bench. So the planner gives
  you the exact figures it can (including product size *excluding* the two
  junctions) and states plainly what it cannot size and why.

### Already shipped — issues now closed

- **Find an annotation** (`Ctrl+/`) searches features by name or type and
  jumps the cursor to the hit. It has worked since **v0.7.9.0**, two weeks
  after issue #6 was filed, but it was bound invisibly and documented only
  in the in-app `?` help — never in the user docs. That is a fair part of
  why it looked missing. It is now in `docs/features.md`.
- **argparse for the CLI** landed in **v0.8.7**, six days after issue #11
  was filed. `--help` is still hand-written rather than generated, which is
  a deliberate choice for a CLI whose positional is either an accession or a
  file path; everything else goes through argparse.

### Fixes found while auditing the above

- **An In-Fusion simulation with the homology set to 0 reported success for
  an assembly that shares no homology at all** — a 186 bp "circle" with
  zero-length junctions. The designer refused a homology that short; the
  simulator checked nothing. Both now refuse below 10 bp.
- **The Gibson pane accepted a 1 bp overlap.** Typing `1` into *Min overlap*
  would "assemble" four fragments that merely all end in A and start with A
  into a 124 bp product. The agent API has refused this since May; the
  window in the Gibson pane did not. Both now share one floor.
- **A Gateway plan could be reported for a molecule with no sequence** (a
  300 bp cassette out of an empty record), and **an export region past the
  end of the template silently became a different region**. Both refuse now.

### Release blockers fixed

These four were introduced by the work above and would each have
stopped the release:

- **The three new buttons in the Export-selection dialog had no tooltips**,
  and **Export selection was reachable only by `Ctrl+Shift+X`** — a
  combination that never fires on most terminals (it arrives as plain
  `Ctrl+X`, i.e. Cut). `Alt+Shift+X` is now the primary shortcut, with
  `Ctrl+Shift+X` kept as an alias where it does work.
- **Babs's endpoint catalogue outgrew the space it is given**, so the local
  model would have been shown a partial tool list — the exact failure that
  used to make it answer with endpoints that don't exist. The listing is
  more compact and complete again.
- A test had been un-sandboxing the data directory mid-run.

### Fixes from a second review pass

- **The Gateway planner warned about an inversion on every correctly built
  destination vector — and stayed silent on a broken one.** If you annotated
  a real pDEST using SpliceCraft's own `attR1` / `attR2` presets, the two
  sites land on opposite strands, and the planner called that an inversion
  risk. It is not: the 1 and 2 att sites cannot recombine with each other.
  Meanwhile a vector with both sites in true tandem — which *is* broken —
  passed with no warning at all. The warning is gone, the strands are still
  reported, and in its place the planner now checks the thing that can
  actually be checked: if the region between site 1 and site 2 contains the
  vector's own origin or resistance marker, the two sites are swapped, and
  it says so.
- **A Gateway plan on a vector whose stuffer crosses the origin swapped the
  cassette and the backbone.** On a 4 kb destination vector with the ccdB
  cassette running across base 1, the plan reported the 3,175 bp backbone as
  the piece being replaced and the 575 bp stuffer as the piece kept — the
  two halves of the answer exchanged, with no warning. The planner now
  follows the site *numbering* rather than coordinate order, and flags when
  a region crosses the origin.
- **A PCR product with its primers swapped planned as a normal clone.**
  `attB2 — insert — attB1` is a reversed amplicon; it now refuses by name
  instead of reporting a forward transfer.
- **A ccdB gene whose note mentioned "between attR1 and attR2" was read as
  an att site.** A note that names two different sites is a description, not
  a label, and is now ignored. Conversely, att sites recorded only in a
  note were invisible when you referred to a library entry by name while
  they worked fine when pasted in directly — the same plasmid gave two
  different answers. Both doors now read the same fields. MultiSite vectors
  (`att3`–`att5`) are refused by name instead of reported as unannotated.
- **`export-region` rejected the `entry` parameter its own documentation
  promised.** Asking for a region of a library entry by name returned an
  error saying the endpoint doesn't take `entry`. It does now.
- **Exporting a region that cut a gene in half kept the whole gene's
  protein.** The exported GenBank record carried the full-length
  `/translation` for a coding sequence the region had clipped, so another
  tool reading that file saw a protein the DNA in it does not encode. The
  stale translation and reading-frame offset are dropped and the clipping is
  stated in a note. Related: the protein export's "bases dropped at the 3'
  end" count always read 0 for an annotated gene, even when it wasn't.
- **A 250 bp homology arm could come back as "no overlap".** Gibson and
  In-Fusion overlap detection gave up on any homology arm longer than
  32 bases when the minimum overlap was set above that, and a genuinely
  shared 300 bp arm was truncated to 200 — which left the other 100 bases
  **duplicated** in the assembled product. Long arms are now measured at
  their real length.
- **A Gibson assembly with the minimum overlap set to 0 reported success
  for fragments sharing nothing.** Zero overlap is now never a pass.
- **An impossibly long In-Fusion homology arm produced an unorderable
  primer** instead of saying so, and a nonsensical melting temperature
  returned a server error rather than a bad-request error.
- **Feature labels containing square brackets could crash a dialog.** A
  colour value scrubbed for safety was replaced with one the text renderer
  cannot parse, so a label like `[red]` vanished and `/b` raised an error on
  the export dialog. Also, exporting a protein selection reported its length
  in `bp` rather than `aa`.

### Fixes to the fixes above

A second review pass over the changes listed above found four more:

- **A plasmid saved reverse-complemented planned the wrong piece.** Reading
  the cassette from the att-site numbering is right for a vector whose
  insert crosses base 1 and wrong for one saved on the other strand: an
  ordinary reverse-complemented entry clone came back with its *backbone*
  as the insert, plus a warning that the sites were swapped. The direction
  now follows the strand the sites are annotated on.
- **A note saying "not a MultiSite vector" made the planner refuse the
  vector.** Prose mentioning `attL3` was read as an `attL3` site. A
  feature's label now settles what it is, and its note is never second-
  guessed.
- **Two features at the same coordinates could swap annotations**, making
  one att site read as two and a valid plasmid be rejected.
- **A feature name containing square brackets still crashed the export
  dialog** — the earlier fix covered colours but not the dialog's own title
  line.

### Data-safety fixes

A third pass over the same review, covering the items held back for a closer
look. Three of these could destroy or expose your own data.

- **Primers designed by the domesticator could vanish on the next launch.**
  Saving them said *"Saved 20 primer(s) to 'Main'"* and wrote them to the
  working primer file — but never into the collection that owns it, and the
  collection is what the next launch restores from. So they were there for
  the rest of the session and gone after a restart: 20 of 22 primers
  destroyed in a reproducer. Cycling a primer's status with `Shift+S` had
  the same shape, with every status change reverting on restart. Both now
  save the same way everything else does.

  The guard meant to catch exactly this had itself stopped working. It still
  listed both of these as audited exceptions, but since the code was split
  into modules it had been matching **nothing at all**, so it passed no
  matter what was written. It now covers every module, and it fails if it
  ever stops finding the writes it exists to police.

- **Switching collections just after restoring a backup could delete
  plasmids.** If the restored collections file no longer held the collection
  you had active, the rescue that files orphaned plasmids under *Recovered
  plasmids* was skipped and the switch wrote straight over them — three
  plasmids existed nowhere afterwards. An empty working file is still left
  alone, so a cold start cannot push emptiness over a collection that holds
  plasmids.

- **A migrate archive could keep its own settings for BABS, the robot and
  network access.** Importing one deliberately keeps *your* values for
  those, but a single malformed entry in the archive's settings made that
  step fail outright — and because it runs after the archive's files are
  already in place, the archive's values then stayed in force. It no longer
  trips over malformed entries, and if it cannot finish for any other reason
  those settings are removed rather than left as the archive set them.

### Other fixes from the same review

- **A spliced gene crossing a Gibson product's start lost exons.** Exon
  positions were cut off at the sequence start instead of carried around it,
  so a two-exon gene came back claiming 25 of its 45 coding bases; where
  only one exon survived the cut, the intron was left annotated as coding. A
  spliced feature sitting entirely across the start was dropped altogether
  while an identical unspliced one survived. Exons now travel the same way
  the feature's own position does, and a feature that really is dropped says
  so in the response.

- **Two RNA strands that cannot pair reported a binding energy.** The
  heterodimer ΔG — `cofold-rna`, and the hybridisation term inside the RBS
  strength estimate — minimised over both strands joined together, so one
  strand's own hairpin could come back as binding: three pairs with no
  possible base pair between them answered −2.8, −3.0 and −8.0 kcal/mol.
  Binding now requires at least one pair *between* the strands, and strands
  that cannot touch report the duplex-initiation cost alone. All 40 frozen
  ViennaRNA reference cases are unchanged to the cent.

- **The `pTetL promoter` preset described the wrong regulation.** Its
  sequence is right, but the text claimed the Tn10 system — TetR-repressed,
  de-repressed by anhydrotetracycline — when the element carries no tet
  operator at all; it is tetracycline-inducible through a leader peptide
  instead. It also offered `pTet` as an alternative name, sending anyone
  searching for the TetR-controlled promoter to the wrong part. Both are
  fixed, and the description now points at the TetR parts the catalogue does
  have. The catalogue's drift guard covers alternative names now, since
  those decide what a search finds.

### Hardening

- The web-demo update script runs as root. It no longer appends to a log
  inside another account's home, and it publishes the demo's version by
  replacing the file instead of emptying and rewriting it in place, refusing
  outright if the target has been swapped for a link. **This needs a
  redeploy to the droplet to take effect** — the copy in this repo is the
  canonical one.

### Two more reports from ukleiner

- **An imported primer that faces backwards is no longer refused by *Add to
  map*.** Tick a primer from the library, press *Add to map*, and a reverse
  primer that anneals perfectly came back as *"does not bind this plasmid"* —
  while `Ctrl+F` found its sequence on the plasmid and the *Primer Check* tab
  listed the site at 100 % identity. Three places answering the same question
  three different ways. Reported as issue #34.

  A primer imported from a CSV has no orientation stored, which is correct:
  the same 20-mer is a forward primer on one plasmid and a reverse primer on
  the next, so which way it faces is a fact about the *pair*, not about the
  oligo. *Add to map* was reading "no orientation" as "forward", and the
  forward reading only ever looks for the primer's own 3′ end on the top
  strand. So roughly half of any imported collection was unmappable. Where an
  oligo lands is now worked out by trying both orientations against the
  plasmid and keeping whichever actually anneals — the longer exact anneal
  wins when both do, and a primer that anneals nowhere is still named and
  skipped rather than drawn somewhere wrong.

  The same assumption had a second, quieter half: the forward primers that
  *did* map were drawn **without an arrow**, because the orientation written
  onto the feature was the empty one that was stored. They now point the way
  they extend.

  If a primer still won't map, the refusal says to check the *Primer Check*
  tab — a tab on the same screen — which lists partial sites with their
  identity, so "it anneals at 85 %" and "it doesn't anneal" stop looking
  alike.

- **You can now pick which matched annotations to add, and the docs say how
  to remove one.** Requested as issue #35.

  The annotation preview — the one *File ▸ Annotate from library + presets*
  and *Transfer annotations from…* both show — offered exactly two answers:
  take every match, or take none. Matching is by sequence, so it will
  sometimes offer a call that is correct but not how you annotate that region.
  **Space** now ticks the row under the cursor and **Apply ticked** adds only
  those; *All* and *None* are there for the bulk cases. **Apply all** still
  means all whatever is ticked — the button that says *all* has to mean it —
  and with nothing ticked *Apply ticked* stays greyed out rather than quietly
  meaning "everything". Either way it is still one `Ctrl+Z` to take the whole
  batch back.

  Removing an annotation already worked and was simply written down nowhere:
  select the feature — click it on the map, or move the cursor onto its row in
  the **Features** sidebar — and press **Delete**. The annotation goes, the
  DNA stays, `Ctrl+Z` puts it back. With no feature selected, **Delete**
  opens the base-edit dialog instead, so you cannot delete DNA while aiming
  at a label. Both halves are now in the README.

  Agents get the same choice: `transfer-annotations` and
  `annotate-from-presets` take a `select` list of indices into the matches
  they just reported.

- **Found while checking the above: the annotation preview's *Cancel* button
  was off the right-hand edge of the screen** on a 100-column terminal — the
  narrowest the app supports. The dialog was a fixed 110 columns wide with a
  right-aligned button row. It now shrinks to fit.

### The shortcuts overlay stops promising more than it can deliver

Reported as issue #32, and the reporter was right about the headline: the `?`
overlay opened with *"Every key shown works on every terminal"* and then
listed 26 `Alt+…` bindings. On a Mac, none of those arrive until you
configure the terminal, because Option composes characters — Option+L types
`¬` — instead of being sent as Alt. The one line a stuck user reads told them
their problem could not exist, and nothing in the app offered a way out.

- The opening line now says what is actually true: the keymap is chosen to
  avoid terminal collisions, but whether a key **arrives** is up to the
  terminal — with a pointer to the new section at the bottom.
- **macOS gets a block of its own, shown only on macOS**, with the setting
  for Terminal.app, iTerm2 and Ghostty. It also records that Ghostty decides
  by *keyboard layout* when the option is unset, which is why a UK-layout Mac
  can behave differently from a US one on the same build. No Mac-specific
  keymap and no ⌥/⌘ relabelling: the keystroke is the same keystroke, and
  only delivery differs.
- **`Esc` then the key** is now documented as the no-configuration route —
  with its real limit attached. The reporter asked for it to be stated
  unconditionally; typed by hand it only reaches the binding if the second
  key lands inside the escape window, which is **100 ms**. Saying otherwise
  would have swapped one overclaim for another, so the window is named, and
  so is `ESCDELAY` for anyone who wants it relaxed
  (`ESCDELAY=400 splicecraft`). The test asserts the figure against the
  library's own constant, so it cannot drift.
- **`Alt+M` now advertises what it actually diagnoses.** It reports the
  modifier set that *arrived*, which answers "is my Alt key reaching the
  app" as much as "did Shift+click survive" — and since it is itself an
  `Alt+` binding, the row names the `Esc M` route for the user who cannot
  press it.

### A third audit pass over the Gateway planner

All three were reachable from `plan-gateway`'s inline form, which takes
features as raw JSON — so these are shapes a web form or a hand-written
payload really posts, and each one was answered confidently.

- **A destination vector could report a backbone bigger than itself.** An att
  site annotated at `9000..100` on a 4,000 bp vector was accepted, and its
  span measured as a negative number — which put the backbone at 7,875 bp and
  the product at 8,775 bp on a molecule 4,000 bp long, with `ok` set and no
  warning. Only the two coordinates that bound the cassette were being
  range-checked, so the other two were free. All four are checked now, and a
  site that genuinely crosses the origin still works.
- **A zero-length att site planned a cassette.** A real att site is 25–125 bp;
  `start == end` is a broken annotation, and the planner measured a confident
  cassette from its edge. Refused by name.
- **A minus strand written as text was read as forward.** `"-1"` — which is
  what a web form posts for a number — was compared against the number `-1`,
  failed, and fell through to "forward". A reverse-complement-stored entry
  clone therefore transferred its own **backbone**, and the marker check then
  warned that the user's *correct* annotation looked swapped. The same
  molecule gave two different answers depending on how its strand was
  spelled. It now goes through the same strand reader the rest of the app
  uses, which also means an arrowless att site is reported arrowless instead
  of being given an orientation it never claimed.

  This is issue #34's root cause — an unexpected strand spelling quietly
  coerced to forward — in a second subsystem, found by looking for the shape
  rather than the symptom.


## [1.3.20] — 2026-11-27

### Bug fixes

- **Bulk import from a folder silently ignored subfolders, so a folder whose
  plasmids all sat one level down looked empty.** You picked the folder, the
  collection was created with 0 plasmids and 0 failures, and nothing said why
  — there was no hint anywhere that folder import reads the top level only.
  Every other skip in that code path already explained itself (files too
  large, records with no bases, files it couldn't stat, the 5000-entry cap);
  subfolders were the one case dropped without a word. Import is still
  top-level only — that part was never the bug — but now, when a subfolder
  actually holds files the import would have taken, it says so, names the
  subfolders, counts the files and tells you to select each one individually.
  A subfolder holding nothing importable stays quiet, so an ordinary
  `.git` or `backup/` sitting beside your records doesn't raise a false alarm.
  A subfolder it couldn't read is reported as exactly that, rather than
  assumed empty. Reported as issue #31 by **@funnirudh** — with a
  self-contained repro on public data, a control case that isolated the
  fault to the subfolder level rather than the file, the exact line that
  dropped them, and a note that the docstring said "Walk" where the code
  scanned one level. Thank you; that is about as good as a bug report gets.
- **A symlinked plasmid file was refused without explanation.** Symlinks are
  deliberately not imported (a `.gb` pointing at a device file used to be read
  until the app ran out of memory), but the refusal was silent — so pointing a
  folder full of symlinks at the importer gave you 0 plasmids and no reason.
  It now tells you, and only for files that look importable, so a folder's
  ordinary symlinks stay quiet.
- **"Imported 5, failed 1: my-plasmids"** — a folder-level message could be
  counted and displayed as though a *file* by that name had failed to import.
  Folder-level notes are now kept apart from per-file failures everywhere they
  surface: the toast, both agent endpoints (`bulk-import-folder` and
  `create-collection` carry them in a new `notices` field and leave the
  failure count to real files), and `scripts/bulk_import.py`, which no longer
  reports a non-zero exit for one.

### Hardening

- Names echoed into an import message are scrubbed of control characters and
  length-capped. A folder name arrives from the filesystem — possibly from an
  archive someone else made — and these messages reach both a terminal toast
  and the agent API's JSON. A 255-character directory name produced a
  328-character message, and a name containing a raw escape sequence or a
  right-to-left override reached the terminal, where it could reorder the text
  so that "NOT imported" need not read as what it says.
- The subfolder check is bounded (500 directories) and never follows symlinks,
  so it cannot be walked out of the folder you picked, and it never opens or
  parses a file. When it runs out of budget it says the check was truncated
  instead of implying the rest was checked and clean.

### Dependencies

- Re-verified the `biopython < 1.87` cap against PyPI (declining the proposed
  bump to `< 1.89`): 1.87 and 1.88 still publish no macOS x86_64 wheel, where
  1.86 publishes seven, so lifting the cap would make a clean
  `pipx install splicecraft` compile Biopython from source on an Intel Mac.
  The measurement now sits beside the pin so the next bump is a one-command
  decision.

### Thanks

This release is one person's find, and a good moment to thank everyone
who has ever sent this project a bug rather than working around it.
A tool that silently does the wrong thing to your DNA is worse than one
that refuses, and every name here caught a case of exactly that.

- **@funnirudh** — issue #31, this release: the silent subfolder skip,
  reported with a repro anyone could run, a control case, the root cause
  and a patch. It also turned up a second defect it hadn't set out to
  find — the "N file(s) could not be read" phrasing that counted a
  folder-level note as an unreadable file. Both are fixed here.
- **@cory-mozza** — five reports (#9, #14, #15, #16, #17) covering wrong
  restriction-enzyme names and recognition sites, a reading frame broken
  by an intron, sequencing-run alignment failing, feature-name whitespace
  mangled on import, and an `F5` crash in construction history. Several
  of those were correctness bugs in the biology, which is the worst place
  for them and the hardest kind to notice from the outside.
- **@vojtace** — issue #22, adding a primer from the library to the map.
- **Joshua Lerman (Angstrom Innovation)** — the stray 5′/3′ overhangs on
  circular-plasmid alignments, found by eye in real data.

Filing a good bug report is unpaid work, and the ones above were detailed
enough to fix from. If you sent something that isn't in this release it
isn't forgotten: the open queue is export-selected-region (#29),
In-Fusion / Gateway cloning (#18), annotation search (#6) and finishing
the argparse conversion (#11).

## [1.3.19] — 2026-11-10

### Bug fixes

- **A plasmid you added could vanish if you renamed its collection a moment
  later.** The library file is written immediately and mirrored into its
  collection a beat afterwards, in the background. A rename, delete or data
  import was supposed to flush that pending mirror first — but it only looked
  for one still *waiting*, not one the background writer had already picked up
  and was holding. In that window the rename went ahead, the mirror was then
  discarded as an orphan, and the marker protecting the newer library file was
  cleared with it. The next launch rebuilt the library from the collection and
  the added plasmid was gone, with no warning and nothing in the recovery
  folder. Measured on the real add-then-rename flow. The same window let a
  *migrate-archive import* finish and then have this machine's old library
  written into the freshly imported collection of the same name.
- **A background mirror could overwrite a newer save after a data import or a
  restore.** The mirror is meant to write the current library, never the
  snapshot it captured when it was queued. That rule quietly inverted whenever
  the in-memory library had been cleared — which is exactly what an import, a
  restore-from-backup or a Master Delete does — and the stale snapshot won. A
  collection that had just been saved holding one plasmid came back holding a
  different, older one.
- **An interrupted data import could leave half of one generation and half of
  another, and report success.** The all-or-nothing restore staged and verified
  every file, then replaced them one at a time and *continued past a failure*,
  never flagging that it had aborted. The plasmid library and the collections
  file are two halves of one record, so a partial is not "most of the restore":
  the next launch resolves the mismatch by discarding the half that landed.
  Reproduced with the library replaced, the collections file failing, and the
  imported plasmids gone at the next start. Any failure now puts every file
  back and says `aborted`.
- **Golden Gate could assemble a part's backbone instead of the part, and call
  it a success.** Parts were always cut as if they were linear fragments. Hand
  it a whole circular part plasmid whose cassette happens to span the origin
  and the piece released between the two sites *is the backbone* — the part's
  own halves are thrown away. The result still said `ok`, still said "1 part",
  and its only warning was identical to the correct case; nothing but the
  product length gave it away. 5 of 9 rotations of one real-shaped L0 plasmid
  were wrong. The result now reports what each part actually released, with its
  overhang pair and the topology it was read as, and you can declare a part
  circular — in which case an ambiguous two-piece digest is refused by name
  rather than one piece being picked by size.
- **Cloning the same entry vector could be refused depending on how the file
  happened to be rotated.** With more than two sites in the vector — the shape
  the α/Ω acceptors in daily use actually have — the surviving backbone pieces
  were joined in the order the digest listed them rather than in the order they
  sit around the circle. 20 of 36 rotations of one four-site vector were turned
  away with "check that the fragment and vector share a grammar", a
  misdiagnosis of a vector that assembles perfectly well.
- **A reverse-orientation multi-insert clone reported an intact restriction
  site as a destroyed one.** The internal junction between two inserts was
  placed 4–8 bases off whenever an insert's two ends left different kinds of
  overhang, which is every directional insert. The overhang label named the
  wrong four bases, and — worse — the re-cuttable-or-scar verdict was decided
  from that shifted position. Every enzyme pair tested called a uniquely
  cuttable internal junction a scar, while the *forward* orientation of the
  same construct correctly called it re-cuttable. That is exactly the answer
  you use to plan a diagnostic digest.
- **A feature annotated as spanning the whole circle read as zero bases long,
  and was deleted outright when the plasmid was edited.** A location that
  travels right around the molecule and back to where it started cannot be
  described by a start/end pair, so the exon list is the only record of it —
  and that list was being thrown away precisely there. Such a feature showed
  as 0 bp on the map, rode onto every clone as an empty marker, and vanished
  on any edit that rebuilt the record. Affected whole-circle coding sequences
  and any spliced whole-circle feature of any type. Files on disk were never
  altered.
- **An unparseable volume in a robot normalisation was treated as "not
  supplied".** `{"final_volume": "50 uL"}` silently dropped the dilution step
  and returned per-sample volumes only, with no diluent and no warning — and a
  `true` passed as a target mass became 1 ng, slipping past the engine's own
  refusal to accept a flag as a number. These volumes drive a real pipetting
  run. Both are now refused, naming the key; a plain numeric string still
  works, and an explicit resolution of 0 is no longer swapped for the default.
- **`get-part` and `get-experiment` answered from the active bin or project and
  ignored the one you asked for.** Their `list-` siblings have always taken a
  `bin` / `project` selector; these two dropped it in silence. Since parts are
  keyed by name *per bin*, asking for a part in one bin returned a different
  part of the same name from another, at HTTP 200. Both now honour the
  selector, echo it back, and say which container they looked in when they find
  nothing.
- **A flag passed where a threshold belonged became a 1.0 cutoff instead of an
  error.** Twelve parameters across ten endpoints took `true`/`false` as a
  number. The sharpest was clone verification: `{"min_identity": true}` set a
  1 % identity bar, so reads from an unrelated plasmid came back as a match —
  from the endpoint whose entire job is "did my clone work". A promoter scan
  given `false` reported 6,000 promoters in 3 kb of random DNA, against 0 at
  the default. All twelve are refused now; real numbers and numeric strings are
  unaffected.
- **A hazard straddling the origin was reported ending past the end of the
  molecule.** The synthesis pre-flight scans across the origin correctly but
  gave a homopolymer or repeat that wraps an end coordinate outside the
  sequence, so anything slicing that span got half the hazard.
- **The merged name on a shared cut flipped depending on what had been looked
  at before.** Two enzymes cutting the same bond are reported as one combined
  label, built in whatever order the caller listed them — while the cache that
  answers the second lookup ignores that order. The label is now always sorted,
  so a digest describes itself the same way every time.
- **A disk-full backup rotation was reported as a permissions problem.** The
  save correctly refused and the previous file was never at risk, but the
  message told the user to fix a read error that had not happened.

- **The flanking-splice-site list did nothing on a coding sequence that
  scanned clean — which is the exact case it was written for.** The splice
  repair opened with a shortcut: nothing at the reporting bar, nothing to do.
  But a site that needs `splice_external_sites` to become repairable is
  *below* that bar by definition — that is why it needs a partner to be worth
  repairing at all. So a CDS reporting zero cryptic sites, with an acceptor
  inside it still pairing with the real upstream donor strongly enough to
  excise the start of the protein, came back untouched, with no fix and no
  warning, and the change had to be made by hand. Measured on a real plant
  construct: an in-CDS acceptor scoring 2.642 against a 4.439 bar, combined
  8.471 over the 8.205 pair gate, able to remove the first 48 codons. The
  repair now reaches it, and picks the same single synonymous base change a
  careful human did.
- **A flanking pair that no synonymous codon could break disappeared from the
  report.** Such a site scores below the reporting bar, so the site list could
  not show it, and pair detection needs both ends inside the coding sequence,
  so that could not either — leaving a response identical to a clean one,
  all-clear warning included. `optimize-protein` now reports
  `splice.n_sites_paired_outside_the_cds` and
  `splice.sites_paired_outside_the_cds` (each with the combined score)
  whenever you pass `splice_external_sites`, warns when one survives, and
  withholds the "scan found nothing" all-clear while a pair is still live.
  A `0` there is a measurement, not a default.
- **A list of flanking splice sites passed without asking for the repair was
  accepted, ignored, and never mentioned.** `splice_external_sites` only ever
  feeds the splice repair's acceptance test, but it was checked only when the
  repair happened to be switched on — so passing it with
  `scrub_splice_sites` off did nothing, said nothing, and accepted malformed
  entries without complaint. It is now validated whichever way the request is
  shaped, and supplying it without a repair earns a warning saying it had no
  effect and what to pass instead. The endpoint and the repair now share one
  validator, so the two cannot drift apart.
- **A splice margin asked for with the scan switched off also did nothing
  silently.** Checked straight after the above, because the two parameters
  have the same shape — an effect that lives behind another parameter.
  `splice_margin` turned out to be half right: a malformed value was always
  rejected, which is the half that matters, but a valid one passed with
  `check_splice: false` quietly had no effect. It now says so. It is *not*
  inert when the scan runs without a repair — it lowers the reporting bar
  then, which is a supported use and stays unremarked.


### New features

- **`scan-repeats`** — find long internal direct *and* inverted repeats in a
  construct. The existing pre-flight only looked for short tandem repeats
  (microsatellites, a synthesis-vendor concern); two copies of the same 250 bp
  terminator, or a promoter duplicated head-to-head, were invisible to every
  reachable check. A direct repeat recombines out the DNA between its copies
  and an inverted one folds into the hairpin that seeds silencing, so in a
  clonally-propagated host neither can be bred out. One repeat is one finding,
  reported at its real length.
- **`assemble-expression-cassette`** — the eukaryotic counterpart to the
  bacterial operon assembler, which was written and tested but had no way to
  reach it. Stacks promoter / 5'UTR / intron / signal peptide / CDS / C-tag /
  terminator and answers frame across the signal-peptide→CDS→tag reading frame,
  motif hygiene by synonymous rewrite of the coding block only, Type IIS scar
  compatibility, and internal repeats.
- **Three Settings toggles are now readable and writable from the API** —
  the ASCII plasmid map (the fallback for a terminal that cannot draw the
  braille map), button tooltips, and the sequence-panel height. A human could
  change all three and an agent could not even see them.
- **`simulate-golden-gate` takes `part_circular`** and reports
  `parts_released`, so what each part gave up is visible rather than inferred.

### Hardening

- **Pruning the data directory no longer works from an unauthorised process.**
  The write chokepoint has always refused a save from an ad-hoc script; the
  *deleters* were not covered, although the guard for them existed and its own
  notes described this exact risk. One call could compress and prune every
  file's backup rotation, prune the crash-recovery folder, quarantine stored
  sequences and permanently delete already-quarantined ones — the recovery
  chain that has saved real data before. All eight pruners are now gated.
- A legacy backup file saved with a byte-order mark is now readable. It was the
  one reader in the recovery chain that rejected one, so a perfectly good
  backup was skipped — and with the rotation pruned it would have been the last
  copy.
- **Clicking a sequencing results archive no longer freezes the app.** The
  whole run was parsed on the UI thread: a quarter of a second for a small run,
  and 14 seconds for a 26 MB one — five per cent of the size the reader
  accepts — with no repaint and no progress shown. It now parses in the
  background behind a status line, and a second click supersedes the first.
- **A cassette part supplied as an object with no sequence is now refused
  instead of quietly disappearing.** `{"name": "my 5UTR"}` — a typo'd key, or
  a lookup that came back empty — dropped that element from the assembly with
  no warning and a success code, so the cassette you got was not the one you
  described. Omitting a part, or passing null or an empty string, still means
  "leave it out", as documented.
- **Two settings that could only ever report "nothing found" are refused.** A
  repeat threshold of zero or less switched the repeat check off entirely and
  reported an empty list, which reads as "this construct is clean" rather than
  "not checked" — the same cassette reports two repeats at the default. And a
  minimum GC above the maximum is a band no sequence can satisfy.
- **The exclude list on both repeat scans is bounded.** Every hit is tested
  against every excluded span, so an unbounded list was a way to make a
  read-only request slow.
- **A long archive parse that outlives the screen no longer loses its
  result.** The new background parse resolved the app reference after the
  parse rather than at thread entry, so navigating away during a 14-second
  read raised inside the worker and dropped the finished run — the exact
  failure a 2026-05-28 sweep fixed for the primer-usage scan.
- **Data-directory housekeeping can no longer print a traceback over the
  interface.** It runs in a background thread whose body was unguarded; now
  that it refuses outright in an unauthorised process, a refusal is logged
  instead of drawn.

## [1.3.18] — 2026-11-08

A cryptic splice pair that would delete the coding sequence is no longer
reported as nothing when one of its ends is a real splice site.

### Bug fixes

- **A splice pair that would delete part of the CDS is no longer silent when
  one of its ends is a real annotated boundary.** Transcript prediction warned
  only about pairs where *neither* end was annotated, on the reasoning that an
  annotated end usually means the model missed the real partner. That reading
  was backwards for the dangerous case: a real splice donor reaching a cryptic
  acceptor that scores *better* than its own natural partner is exon skipping,
  and the fact that the donor is real makes it more likely, not less. On one
  construct the single strongest pair in the whole transcription unit — which
  would have spliced the entire coding sequence out — was reported as nothing
  at all. Pairs are now classified by whether the excision lands in the CDS,
  which is what actually matters.
- **An exon annotated inside the chosen promoter was described with the wrong
  consequence.** One message served both introns and exons: an intron left
  outside the transcript "is not spliced out", but an exon left outside it is
  simply *missing from the message* — the worse of the two outcomes, described
  as the milder one.

### New features

- **The splice repair can now be told about sites outside the coding
  sequence.** It only ever sees the CDS, so it could not tell whether a site
  it had weakened still pairs with a donor upstream — and on a real construct
  it left one just under its own bar, still paired with the real intron's
  donor, with the whole 5' end of the CDS removable. Pass the flanking sites
  and such a site becomes repairable even when its own score is below the
  reporting bar, which is what the leftover needed: nothing was looking at it.

### Hardening

- The flanking-site list the splice repair accepts now refuses `true` where a
  coordinate or score belongs (it would have become base 1 / 1.0 bits) and a
  fractional offset (silently truncated, shifting the pair by a base), and is
  length-checked.
- Transcription-unit coordinates now say which convention they use, and give
  the 1-based numbers alongside the 0-based ones. `{start: 2070, end: 4384}`
  reads as 1-based inclusive and is not, which had quietly cost a caller one
  base off their first exon.

---

## [1.3.17] — 2026-11-08

`splicecraft update` can now actually install a just-published release, and
the plant cryptic-splice repair no longer fixes one silent failure by causing
another.

### Bug fixes

- **Removing a cryptic splice site could add a cryptic transcript END
  instead.** SpliceCraft screens plant designs for two hazards that fail the
  same silent way — a cryptic splice site that cuts a chunk out of the
  message, and a stretch the plant reads as the end of the message and
  polyadenylates early. Either way the protein disappears and the DNA
  sequences perfectly. The two screens never consulted each other, so asking
  for a splice repair could hand back a CDS that had traded one for the other:
  on a real construct it cleared the last cryptic donor, opened a 280-base
  region that reads as a transcript end, and pushed the terminator's effective
  reach from 80 to 320 bases — with a slightly *better* codon-adaptation score,
  so nothing in the result looked wrong. The repair now checks both screens
  before accepting a codon change, and in practice picks a different
  synonymous codon that satisfies both rather than giving up. If no codon
  satisfies both, the splice site is reported with its score instead of being
  fixed at the transcript's expense.
- **`splicecraft update` could report "already at latest" for up to ten
  minutes after a new release, and never update.** PyPI tells pip its package
  index is good for ten minutes, so right after a release pip reuses a cached
  copy, concludes you are already current, and exits successfully. The version
  check then correctly reported that nothing had changed — so every layer was
  honest and the result was still a failed update. Retrying did not help,
  because the ten minutes run from the first attempt. Every pip-based install
  method now upgrades with the index cache disabled, which costs nothing (an
  upgrade downloads new versions either way). uv and pixi installs are
  unaffected; they use their own caches.
- **The advice printed after such a failure was wrong on all three counts.**
  It blamed PyPI for still publishing the release, told you to wait, and
  suggested `--force` — which on a pipx install re-resolves "latest" through
  the very cache that was stale, so it could not have helped. The message now
  asks PyPI whether the version is actually downloadable and says which of the
  two situations you are in: if it is there, your resolver used a stale index
  and waiting is pointless; if it is not there yet, the release is still
  publishing and waiting is exactly right. The suggested command is also built
  for your actual install method instead of assuming pipx.

### New features

- **Codon optimization now reports the plant transcript-end screen too.**
  Asking for a plant design returns a `three_prime` block alongside the
  cryptic-splice one, measured on the coding sequence actually being returned.
  The GC-window and diversify passes run before the splice repair and have no
  such guard, so reporting is what catches anything they introduce. A sequence
  shorter than the screen's 160-base window says so rather than reporting zero
  hits.

### Hardening

- The plant transcript-end screen now reports the sensitivity behind its
  count, like the cryptic-splice screen does, and says so in writing when it
  finds nothing — at its default cutoff it catches about 57% of real cases, so
  an empty result is not a guarantee. Its region list is capped while the
  count stays exact.

---

## [1.3.16] — 2026-11-08

The cryptic-splice screen was telling you it looked twice as hard as it does.

### Bug fixes

- **A clean splice scan no longer overstates itself.** The screen's
  documentation said its cutoffs were set so that anything above them was "as
  strong as 95% of genuine splice sites". They are not: they are set where the
  false-alarm rate hits 1%, which admits about 46% of real donors and 33% of
  real acceptors. A sequence carrying a usable splice site could therefore come
  back looking clean. Every result that reports a site count now reports that
  sensitivity beside it, and an empty scan says in writing that it means
  "nothing clears a 1%-false-positive bar" rather than "nothing a plant would
  splice". By the same arithmetic, the screen missing a real intron's own 3'
  site is expected behaviour, not a fault.
- **A cryptic intron made of one mediocre and one strong end is no longer
  invisible.** The pair check only considered donors and acceptors that each
  cleared the single-site bar on their own, so a middling donor reaching a
  strong acceptor — a real excision risk, and a common one — was never
  reported. Pairs are now found at a lower bar and judged on their combined
  strength, and each one says which of its ends was the weaker. Measured on
  real coding sequence this reports 0.19 rather than 0.06 pairs per kilobase;
  nothing that was reported before has stopped being reported.
- **Transcript prediction no longer contradicts itself on a bounded unit.**
  Giving `tx_start` to fix a promoter annotation that swallows the leader
  intron — exactly what the warning told you to do — returned an answer saying
  the intron *was* spliced alongside three warnings insisting it was not, each
  advising you to pass `tx_start`. The warning now only fires when the intron
  really does fall outside the unit, and when you set the bounds yourself it
  suggests widening them instead.
- **A real intron's own ends are now distinguishable from a cryptic pair.**
  Pair listings carried no indication of which ends sat on an annotated
  boundary, so a genuine splice donor reaching past its own partner to a
  cryptic acceptor looked exactly like a brand-new hazard. Transcript
  prediction now labels them, and warns only about pairs with neither end
  annotated.

### New features

- **Ask the splice screen to look harder.** `splice_margin` on
  `optimize-protein` lowers the repair bar by a number of bits, so a site
  sitting just under the cutoff gets fixed too instead of being merely
  reported. It applies to everything the repair does — what it hunts, what it
  accepts as a fix, and what it re-measures afterwards — so the result always
  describes the bar it actually used. Leave the repair switched off and the
  same keyword simply shows you what is lurking under the bar.
- **Two new endpoints for the splice model itself:** `splice-model` reports
  what it was trained on and how it was calibrated, and `scan-splice-sites`
  scores any transcribed sequence at a threshold you choose, pairing the hits
  and letting you mark the real intron boundaries so they are not counted as
  cryptic. Previously the model could only be reached as a side effect of
  codon-optimizing or predicting a transcript.

### Hardening

- **Scanning a long sequence for splice-site pairs is 16x faster.** The pair
  search compared every candidate donor against every candidate acceptor
  anywhere in the molecule, then threw away over 99% of them for being too far
  apart to be an intron. It now looks only inside the intron-length window. On
  a megabase that is 0.4 seconds instead of 6.6, with identical results.
- The scan now records each hit's standing against the calibrated bar directly,
  instead of leaving callers to compare a rounded score — a site at 3.76599
  printed as 3.766 and compared as clearing a 3.766 cutoff it actually failed.
- A splice margin past the point where a sequence stops resembling a splice
  site at all is refused, with the largest useful value named, at all three
  places that accept one — as is `true` in place of a number, which used to
  quietly mean "one bit", and a margin asked of a model that has no calibrated
  threshold to be relative to.
- A list of annotated intron boundaries is now length-checked, and a
  not-a-number threshold is refused rather than silently matching nothing and
  reporting no risk.
- The internal verifier harness's data-directory safety check referred to a
  path that moved during the module split, so it raised an error instead of
  checking anything. It also now tells probe authors to copy only the small
  data files and never the plasmid blob store, which is large enough to fill a
  RAM-backed temporary directory in a few runs.

## [1.3.15] — 2026-11-08

A plant-construct review found six places where SpliceCraft had the right
answer and said nothing, and one where it said something untrue.

### Bug fixes

- **A CDS ending in a double stop codon no longer reads as a broken
  annotation.** `TGA TGA` is standard readthrough insurance, and a transcript
  prediction over one came back warning "the first in-frame stop is at 1081,
  but the CDS annotation ends at 1087 — splicing may have shifted the frame,
  or the annotation is stale". Nothing was wrong. The in-frame stop run is now
  counted, reported as part of the CDS block, and only trailing bases that are
  *not* stops still raise that warning.
- **A promoter feature drawn over the transcribed leader no longer silently
  hides the intron inside it.** Plant promoters are routinely annotated across
  the 5'UTR and its intron. The transcript starts at the promoter's end — a
  promoter is bound, not transcribed — so that intron sat upstream of the
  transcript and the prediction answered "no introns, nothing removed by
  splicing, a 1-nucleotide 5'UTR", which is the one question it exists to
  answer. It now says so by name and tells you to bound the unit with
  `tx_start` if the promoter annotation covers transcribed sequence. Any other
  annotated intron that falls outside the unit gets a line too.
- **Bounding a transcript by hand no longer credits the features it
  overrode.** Passing explicit start/end coordinates kept naming the
  annotated promoter and terminator in the answer, reading as though they had
  defined the unit. The answer now says which of the two bounded it, and warns
  when annotation was overridden.
- **A vector's own assembly sites are no longer scored as contamination.**
  Running the synthesis pre-flight on an acceptor vector with its grammar's
  enzymes marked forbidden scored a perfectly good α1 vector 20/100 and a
  four-site one 0/100 — literally correct and backwards in intent, since an
  acceptor is *supposed* to carry those sites. Pass `acceptor_enzymes` and
  they are checked for a count of two instead, isoschizomers included (Esp3I
  and BsmBI are one site; excusing one and flagging the other described the
  same base two contradictory ways).

### New features

- **Cryptic-splice screening on a codon-optimised plant CDS.** Asking for the
  plant expression-hazard scrub bought two consensus motifs, and a consensus
  string cannot rank a site: `GTRAG` does not match `GGTAAC`, a splice donor
  the trained plant matrix scores at one and a half times its calibrated
  threshold. A real construct cleared the scrub carrying exactly that, 21 bases
  upstream of its stop codon and paired with a real acceptor downstream — a
  cryptic intron that would have deleted the stop. Naming a plant host now
  also runs the matrix: every cryptic donor and acceptor comes back with its
  score, and so does every donor/acceptor *pair* at plausible plant intron
  spacing, which is what actually removes sequence from the message. Pairs
  that delete a whole number of codons are flagged separately, because that
  product can still be antibody-positive while being wrong. The scan runs
  whether or not you ask; the repair is opt-in (`scrub_splice_sites`), so an
  already-ordered design keeps coming back the same. A site no synonymous
  codon can fix is reported with its score rather than quietly left behind.
- **"Is this actually an acceptor vector?", asked directly.** Two entry
  vectors in daily use turned out to carry four sites of the assembly enzyme
  instead of two, and one of the extra fragments comes out with the grammar's
  own CDS overhangs — so it competes with a real part at *both* junctions of
  every assembly through that vector. Nothing had ever said so, because
  nothing was asking: the digest refused, the domestication designer fell back
  to a one-tier layout, and auto-detect skipped the vector without a word. The
  new `check-acceptor-vector` reports, per enzyme, how many sites there are,
  which fragment is the stuffer (found by the absence of a backbone marker,
  never by size), the overhangs an insert must present, the α/Ω role it
  detects **and the reason when detection fails** — plus, for every surplus
  fragment, which of the grammar's part slots its overhang pair reproduces. It
  works on a library entry without loading it, so a whole collection can be
  screened. The Entry Vectors screen now marks any bound vector that fails the
  check with a ⚠, the count and the competing fragment.
- **Two Nicotiana codon tables ship.** Until now a plant-focused tool shipped
  one table, for E. coli. *N. tabacum* (taxid 4097) and *N. benthamiana*
  (4100) are now built in, fetched through SpliceCraft's own Kazusa importer
  with each species name checked against its taxid. Table listings also report
  how many codons each table was counted from, because that is what decides
  how far to trust it: the benthamiana table comes from 100 genes where the
  tobacco one comes from 1,534.

### Hardening

- Documented, in the three places that mislead, that a cloning grammar's
  `enzyme` field means different things in the two shipped grammars — the
  enzyme that *releases* a Level-0 part for MoClo, the enzyme that clones one
  *into* the entry vector for Golden Braid. The level-alternation helper is
  therefore a first guess, not an answer, and the fallback that tries the
  other enzyme is load-bearing rather than an optimisation: on canonical
  Golden Braid vectors it fires on every L0→α step. Measured on real α/Ω
  vectors and pinned by tests against the committed fixtures, so a future
  cleanup that trusts the alternation breaks a test instead of a library.
- A saved grammar reported as having its enzymes inverted turned out to be a
  byte-identical copy of the built-in it was duplicated from. No data was
  wrong; the inversion was in a code comment, corrected the wrong way by an
  earlier audit.
- The acceptor check answers in bounded space: a 60-site plasmid used to come
  back with every fragment listed twice over (16 KB of mostly unreadable
  detail), and a chromosome-scale record is now refused with its size rather
  than digested into thousands of pieces nobody can act on. The counts beside
  each truncated list stay exact, so a shortened answer never reads as a
  complete one. A repeated enzyme name answers once.
- Transcript warnings are bounded the same way. One line per out-of-unit
  intron is right for a plasmid and wrong for a chromosome record, where every
  gene's introns are "outside this unit"; past ten they are counted in one
  line instead of burying the rest of the answer.
- Asking to repair cryptic splice sites while turning the scan off is now a
  refusal rather than an edit nobody measured.
- The acceptor check uses the same backbone-marker test as the engines whose
  verdicts it explains, so the explanation cannot disagree with the thing it
  is explaining.
- A notebook-export timing guard no longer fails on a clean tree when the
  machine is busy. Its CPU-time budget was calibrated on an idle box (1 s
  measured, 2 s allowed) and the test suite always runs every core saturated,
  where the same work costs 2.1 s. The budget is now 5 s, which still catches
  the quadratic blow-up it exists for — that one took 45 s — by three orders
  of magnitude.

---

## [1.3.14] — 2026-11-01

The second round of browser-front-end work: you can now read your library
without taking over the canvas, and the page can tell you what it is about
to write to.

### New features

- **Read a library entry without loading it.** Ten read endpoints —
  `get-sequence`, `plasmid-overview`, `features` / `list-features`,
  `get-feature`, `find-feature`, `list-restriction-sites`, `find-orfs`,
  `simulate-gel`, `get-history` — now take an optional `entry` naming a
  library entry, and answer about that entry instead of the plasmid on the
  canvas. The canvas is left exactly as it was. This is what makes
  `--agent --read-only` useful alongside a running SpliceCraft: *loading* an
  entry is a write (it would reseat the canvas your GUI is looking at), but
  *reading* one is not, so a read-only session could list every entry in
  your library and open none of them. Pass `collection` alongside it to say which collection
  you mean. The answer names the entry and its collection back, so you can
  always tell what a result is about.
- **`status` says whether this session can write.** It now reports
  `read_only` and `lock_holder_pid` — the process holding the data directory.
  Before this, a page or a script could only find out by trying a write and
  reading the refusal, so every button that writes was either hopeful or
  switched off for everyone.
- **A bundle can serve molecular coordinates.** `.pdb`, `.cif`, `.mmcif` and
  `.bcif` are now servable from `--workbench-dir`, so a page that draws a
  structure can keep the coordinates beside its own files instead of wrapping
  each one in a `.json` to get it through.
- **The page is told which library it is talking to.**
  `window.SPLICECRAFT` now carries `data_dir` — the data directory, with your
  home folder shortened to `~` — so a page can name the library before its
  first call rather than after it.

### Bug fixes

- **A correction to what 1.3.13 said about shortcuts and symlinks.** That
  release claimed a symlinked file was refused even when it pointed inside
  the served folder. It was not, and it never had been: a symlink is
  followed, and what is checked is where it lands. So a symlink to something
  *inside* the folder is served — which is what you want from a folder
  assembled by a build tool — and a symlink pointing *out* of it is refused,
  as it always was. Nothing escaped and nothing changed; the documentation
  was describing a stricter rule than the one that ran, and it now describes
  the real one, with the four cases spelled out.
- **A folder symlinked into your bundle from somewhere else now explains
  itself.** Every file under it was refused — correctly — with a bare "not
  found" that was impossible to tell apart from a build that had not run.
  SpliceCraft now says so at startup, naming the link and where it points,
  and the server log records *which* of its checks refused a file instead of
  logging all four the same way.
- **Asking the wrong endpoint about a library entry is now refused.**
  An endpoint that does not understand `entry` would have quietly answered
  about the canvas instead, which reads as an answer about your entry. It
  returns an error naming the endpoints that do. Same for `collection` on its
  own, which selects nothing, and for passing two templates to `simulate-gel`
  or two names to `get-history`. A field sent as `null` (or `""`, or an empty
  list) names nothing and is simply ignored — clients that fill in every
  field they know about are not punished for it.
- **An unknown entry name is an error that names it**, not an empty result —
  so "nothing on that plasmid" and "no such plasmid" stay distinguishable.

### Hardening

- **`simulate-gel` now tells you which topology it ran.** The response carries
  `template_circular`, so a lane run from a library entry — whose own
  topology wins — cannot quietly give you a supercoiled band where you were
  expecting a linear one.
- **Reading a library entry no longer narrates itself into the log.** Opening
  a plasmid writes a line per origin-spanning and per spliced feature, which
  is right once, for a load, with someone watching. Reading an entry can
  happen on every click, and on a chromosome-sized entry that was hundreds of
  identical lines per read, into a log that rotates. One summary line now
  replaces them; loading a plasmid is unchanged.
- Served files now carry `X-Content-Type-Options: nosniff`. SpliceCraft has
  always served a bundle from a fixed list of file types; this is what makes
  the browser honour that list rather than guessing from the contents — and
  the page served from that address is the one holding your access token.
- Loading an entry and reading one in place now go through the same lookup,
  so a name that exists in two collections cannot mean one plasmid to a load
  and a different one to a read.

## [1.3.13] — 2026-10-31

You can now put a web page in front of SpliceCraft. The groundwork for a
browser front-end, and the sweep that went over it before it shipped.

### New features

- **Drive SpliceCraft from a browser — `--workbench-dir ./ui`.** Point it at a
  folder with an `index.html` and SpliceCraft serves that page from the agent
  API's own address. That one detail is what makes a web front-end possible at
  all: the page and the API share an origin, so the browser raises no
  cross-origin objection, and the page is handed its access token on the way
  out instead of you copying one in by hand. It arrives as
  `window.SPLICECRAFT = {token, version}`. Implies `--agent`.
- **`--cors-origin http://localhost:5173`** for the other way round: you are
  building the page with a hot-reloading dev server and want it to call a
  SpliceCraft you started separately. Allows exactly one address you name, and
  nothing else — a wildcard is refused at startup, on purpose.

### Security

- **A folder containing your data directory is now refused.** The page has to
  be served before the token is checked — a browser cannot attach a token to a
  `<script>` tag — so `--workbench-dir ~` would have handed your plasmid
  library to anything else running on the machine. SpliceCraft now refuses a
  folder that contains (or is) the data directory, and refuses a home
  directory or a drive root for the same reason. A folder *inside* the data
  directory is still fine; only what it would expose matters.
- **An empty `--workbench-dir` served the folder you launched from.** A blank
  value now switches the feature off instead.
- **Files are only served if they are real files.** A shortcut or symlink is
  refused even when it points at something inside the folder, and the size
  limit is now enforced against what is actually read, not against what the
  file measured a moment earlier.
- **Startup now warns about the things that would fail later.** A missing
  `index.html` already drew a note; a shortcut standing in for one now does
  too, because the server would have refused it and the only clue would have
  been a 404 in the browser.

### Bug fixes

- **The page could load without its access token, with nothing to say why.**
  Two ways. A page with no `<head>` of its own but a `<header>` somewhere in
  the body got its token after the app had already looked for it. And a page
  whose comments merely *mention* `<head>` — the sort of banner a bundler
  writes — had the token tucked inside the comment, where the browser ignores
  it entirely. In both cases the page appeared to load perfectly and then
  could not talk to SpliceCraft.
- **`--cors-origin` quietly did nothing if you typed the address differently
  from the browser.** `HTTP://LocalHost:5173` or `http://localhost:80` were
  accepted at startup and then matched no request, because a browser sends a
  normalised form. The address you give is now normalised the same way, so it
  matches. An IPv6 address keeps its brackets, and an address carrying only a
  password is refused rather than silently stripped.
- **A folder reached through a shortcut served nothing at all.** Every file in
  it came back as missing.
- **Browser requests for a favicon or a source map answered "unsupported".**
  Every browser asks for `/favicon.ico` whether you mention it or not, and
  devtools asks for source maps the moment you open a bundled file, so both
  put an error in the console of every page load. The servable list now covers
  the files a built page actually asks for — but it is still a list: an
  extension that is not on it is refused by name, with the supported ones in
  the message, rather than guessed at.

### Agent API & command line

- Endpoints always win over served files: `/status` is the endpoint, and a
  mistyped `/stattus` still answers with the list of endpoints rather than
  "no such file". A file is only looked for when the request looks like one.
- The endpoint counts in the internal documentation were years-stale in both
  directions (one said 109, another 202; it is 298). Corrected, and a test now
  fails if they drift again.

## [1.3.12] — 2026-10-31

A deep audit of the whole app — saving and loading, file formats, the
cloning and analysis engines, the agent API and the interface at genome
scale. Most of what it found was quiet: things that looked fine and weren't.

### New features

- **Regulettuce — plant cis-regulatory annotation.** A new tab (`Alt+Shift+L`)
  that reads the open plasmid the way a plant would, with three scans. It finds
  the curated plant regulatory elements — ABRE, G-box, DRE/CRT, W-box, GARE,
  the light, seed and circadian sets — and shows next to every hit how often
  that element turns up in DNA that isn't a promoter. That column is the point:
  other tools will tell you your promoter contains a GT1-motif, and this one
  tells you GT1-motif is in 94.8% of random 400 bp windows, so finding one
  means nothing. Every element is graded from "enriched" to "depleted" against
  3,089 verified plant transcription starts, and the status line says how many
  of your hits chance alone explains on your own sequence. TATA boxes are
  measured from your record's CDS starts rather than hunted loose, because
  `TATAWA` turns up once per 429 bp of real plant DNA — about 47 times on a
  10 kb plasmid — so only its position carries information; if there's no
  annotated start to measure from, it says so instead of showing you an empty
  table. And a 3'-end scan catches the failure that costs a month: a stretch of
  your construct that a plant treats as the end of the message, truncating the
  transcript while the DNA sequences perfectly. Any row, or everything shown,
  annotates onto the map in one step and comes back off with one `Ctrl+Z`.
- **`predict-transcript` (scripting) now checks the other end of the message too.**
  It already told you about cryptic splice sites, upstream ATGs and Kozak
  context; it now also flags stretches of the message that a plant would read
  as the *end* of it, where the transcript gets cut and polyadenylated before
  your protein is finished. A hit in the 3'UTR is ignored — that's the
  terminator doing its job — so only regions that would actually truncate the
  protein are reported. It reads the spliced message rather than the raw
  sequence, because plant introns are AT-rich enough to look like message ends
  themselves, which would have flagged every intron you have.
- **Regulettuce tells you what it can't do, with the numbers.** It will not
  predict a poly(A) site: a model trained on 600 real plant poly(A) sites
  located them *worse than chance*, so there is no arrow to draw and no field
  to hold one. There's no plant promoter-strength score — the best one managed
  to catch 5% of real promoters at a usable error rate — and no Y-patch scan,
  because the "plant-specific" pyrimidine patch measured 1.05× over background,
  which is no signal at all. Every one of those numbers, and the reference sets
  behind them, is available from the new `regulettuce-calibration` scripting
  endpoint, alongside `list-cis-elements`, `scan-cis-elements`,
  `scan-tata-boxes` and `scan-3prime-risk`.
- **Upstream ATGs are now ranked, not just listed.** When the scripting API
  reconstructs a transcript, every ATG a ribosome meets on the mature message
  is scored with a plant translation-initiation matrix trained for this
  release, and ranked: `rank: 1` is the one most likely to capture a ribosome
  and starve your real start codon. What this replaces is a two-point rule
  borrowed from 1987 mammalian work, which put 38% of real plant start codons
  and 13% of upstream ATGs in the same "strong" bucket and could not tell them
  apart — asked which of four upstream ATGs mattered most, it had no answer.
  The new matrix ranks a real plant start above a competing upstream ATG 77%
  of the time against the rule's 71%, measured on genes it was never trained
  on and in six of seven species held out one at a time, and it still
  separates them *inside* each of the rule's buckets. Scores now read as a
  percentile — "a stronger context than 62% of real plant start codons" —
  and a CDS whose own start context is poorer than 95% of real plant starts
  now says so in the warnings, because that one is fixable by changing the
  leader. The old rule is still reported beside the matrix, and an ATG too
  close to the 5' end to score says so instead of being given a number that
  means something else. Two new scripting endpoints:
  `score-initiation-context` scores a leader you are designing, and
  `initiation-model` returns everything the numbers are calibrated against —
  including the three things the model refuses to do, each with the
  measurement that settled it.

### Bug fixes — your data

- **Ctrl+S no longer rewrites the `.dna` or FASTA file you opened.** It wrote
  GenBank text into it, keeping the original name. Those files are now left
  exactly as they are; GenBank files you opened are still saved back.
- **Save & Quit keeps your edits.** The save was handed to a background step
  that quitting cancelled — and the crash-recovery copy had already been
  deleted, so the edit was gone (8 times in 10 in testing).
- **Renaming a plasmid with unsaved edits keeps it marked unsaved.** It used
  to read as saved, so moving to another plasmid asked nothing and the edit
  was lost.
- **A hard kill or power cut right after a save can no longer undo it at the
  next launch.** The library file and its collection are written one after
  the other; a crash between the two used to restore the older collection
  over the newer library, silently.
- **A queued background save can no longer overwrite newer work.** A product
  saved from the Constructor, PCR or Gibson tools, or a collection renamed or
  deleted while a library change was still being written, could be reverted
  by the older write — and lost at the next launch.
- **A parts-bin edit made while a rename is being written is kept.** The
  background writer saved the parts bin as it stood when the rename started,
  so a part added or renamed in between vanished from disk while still
  showing in the panel — invisible until the next launch.
- **Importing a folder of `.dna` files can no longer drop a primer** you
  saved from the primer panel while the import was finishing.
- **Importing a Migrate Data archive is all or nothing.** A full disk part-way
  through used to leave the imported collections pointing at sequences that
  were never copied, and the import replaced this machine's stored sequences
  outright. It now merges sequences in first, changes nothing unless every
  piece lands, and can't be overwritten by a save that was in flight.
- **A momentary read error is no longer treated as a corrupt library.** A
  network home folder or an antivirus lock that failed one read used to set
  your newest data aside and restore an older backup.
- **Crash-recovery copies older than 30 days are shown before they're
  deleted.** If you didn't reopen SpliceCraft within a month of a crash, the
  only copy of the unsaved edits was removed without a word.
- **The daily snapshot is taken before anything at launch writes**, so it
  holds the data as you left it rather than what the launch made of it.
- **A data file that is a symlink stops the launch with an explanation**
  instead of crashing every time.
- **Moving or copying the open plasmid while it has unsaved edits asks you to
  save first.** The copy that landed lacked the edits, and the next Ctrl+S
  filed a second, different copy back where it came from.
- **The same plasmid in two collections shows each collection's own copy**,
  and Ctrl+S saves into the collection it was pressed in — not into one you
  switched to a moment later.
- **Declining a name collision ("Keep original" / "Cancel") puts the previous
  plasmid back on the canvas.** The import stayed there, and Ctrl+S then added
  a second entry of the same name.
- **Exporting to `.dna` includes your unsaved edits**, like the GenBank export
  already did.
- **Saving from the "unsaved changes" prompt keeps where the plasmid came from
  and when it was added**, the same as Ctrl+S.
- **Undo history survives saving and switching away**, including after a
  rename.
- **A name too long to store is refused, not silently cut**, and the duplicate
  check looks at the name as it would actually be stored.
- **Ctrl+S on a GenBank file with a placeholder accession no longer invents
  one** and writes it into your file.
- **Stored sequences that a newer SpliceCraft still uses are never cleaned
  up**, and temporary files left by an interrupted save are now removed.
- **An error in a background task is reported instead of closing the app**
  (and losing unsaved work with it).

### Bug fixes — sequences and annotations

- **Spliced genes keep their exons through restriction cloning, a PCR insert,
  a digest cut inside an intron, and copying a region.** The exons were left
  at their old coordinates, so the product's CDS translated to nonsense.
- **Feature types of 16 or more characters survive the library.** A feature
  such as `origin_of_replication` was dropped on reload and its text glued
  into the feature before it — with no warning.
- **Qualifier text is kept as written:** a wrapped note containing a quote
  and a slash is no longer split into a nameless qualifier, a qualifier name
  with a space stays one name, and a tab inside a value stays a tab.
- **A feature written as a whole-molecule join reads as the whole molecule**,
  not as a zero-length mark that vanished from the map and from digests.
- **An unknown position (`?`) no longer shrinks a feature to one base**, and a
  record holding one can be saved again.
- **Set origin drops a feature whose coordinates don't fit the molecule and
  says so**, the way Flip already did, instead of leaving it on bases it
  never covered.
- **Inserting bases at the very start or end of a circular plasmid from a
  script no longer splits features that cross the origin** into two pieces
  with a fake intron.
- **Editing a feature's label keeps its partial-end marks (`<` / `>`).**
- **Translations read RNA and ambiguity codes.** A `U` on the forward strand
  read as `?` while the reverse strand translated it; `GGN`, `TRA` and similar
  codons that can only be one residue now translate to it.

### Bug fixes — analysis and design tools

- **The transcription map gives the same answer from either strand.** A
  terminator touching a gene or a promoter was counted on one strand and
  ignored on the other, so the same construct drawn the other way round could
  read as expressed or as blocked.
- **Predicted minus-strand promoters report the right leader length and box
  positions** (they were one base short, and the −35/−10 starts pointed five
  bases into the box's flank).
- **Transcript prediction accepts a linear record whose unit ends on its last
  base** instead of refusing it as "crossing the origin".
- **The ORF finder on small circles finds every ORF longer than one lap,
  whatever the origin** — at some rotations it reported none, at others two.
- **Mutagenesis primers and allele-specific primers can be added to the map.**
  Most of the app's own mutagenic primers were refused as "do not bind this
  plasmid".
- **"Amplify feature" finds its own primer inside a long repeat**, instead of
  warning that it wasn't found where it was designed, and the mispriming
  warning counts every other site.
- **A protocol built from a construction history can't plant references or
  links** from names inside the `.dna` file.
- **The synthesis linter points at the right bases.** In a sequence with any
  ambiguous bases every position was shifted, a 14×A run at bp 325 was
  reported at bp 298 as "17×A", and runs were fused across stripped `N`s into
  lengths the sequence never had. Runs, repeats and extreme-GC windows that
  straddle the origin of a circular sequence are reported too.
- **`homopolymer_max` now means the longest run allowed.** A run of exactly
  the limit was flagged, while the GC-window bounds beside it are inclusive —
  so with the default of 9, runs of 10 and longer are flagged.
- **Segment planning reports homology on both strands and across the
  origin.** A junction whose homology also occurs reverse-complemented
  elsewhere — where a segment would go in backwards — was reported as unique,
  as was a second copy spanning bp 0 of a circular target.
- **Segment planning says when it removed ambiguous bases** instead of
  quietly planning a different molecule from the one you passed.
- **An assembly whose part carries the assembly enzyme's own site says so**,
  with the position: that part is cut in the same one-pot reaction.
- **A custom 5' overhang ending in `ATG` warns when the body also starts with
  `ATG`** rather than quietly building two start codons, and an unnamed source
  in a multi-part assembly gets the same start-codon handling as a named one.
- **Regulettuce refuses a TATA anchor that isn't on the molecule.** Typing a
  bp past the end — or asking the scripting API for one — used to wrap it
  round and report TATA boxes measured from a base the sequence hasn't got
  (99,999 on a 5 kb plasmid became bp 4,999). It now says so and names the
  range that would work. Wrapping is still right on a circular molecule,
  where bp 0 and bp *length* are the same base.
- **"Annotate all shown" refuses a scan too dense to draw** instead of
  dropping 2,000 arrows on the map. A 6 bp element turns up by chance every
  2 kb per strand, so the whole catalogue on a 50 kb plasmid is thousands of
  chance hits; above 250 it points you at the "Informative only" filter
  rather than annotating a fraction and leaving you to think it was all of
  them.
- **A Regulettuce scan that fails says why** rather than leaving the dialog on
  "Scanning…" with the Scan button dead for the rest of the session.
- **Translation-initiation scores read lower-case and RNA sequences
  correctly.** A message in lower case — which is how GenBank files store
  sequence — came back "weak" from the consensus rule and "strong" from the
  trained matrix at the same time, and a message spelled with `U` was scored
  by the rule and refused by the matrix as "no ATG here".
- **An initiation score asked for a position the message doesn't have is
  refused.** A negative offset read its `+4` base from the far end of the
  sequence and reported a confident verdict for it.
- **An upstream ATG the initiation model can't score no longer blames the
  wrong cause.** The warning said all of them sat too close to the 5' end;
  an ambiguous base in the window does the same thing, and each ATG now
  carries its own reason.

### Bug fixes — files and imports

- **A damaged `.ab1` trace shows an error instead of closing the app.**
- **High-accuracy FASTQ reads (HiFi, duplex, consensus) keep their quality
  scores.** They were read as an old Illumina encoding, 31 points too low,
  which made the read checks discard real evidence.
- **GFF3:** an origin-crossing CDS keeps its reading frame through a round
  trip, a free-text note containing an escaped `=` stays a note, and spaces
  or line numbers in the `##FASTA` section are no longer read as bases.
- **A feature that wraps the whole circle keeps its sequence through a GFF3
  round trip.** On the minus strand it came back starting from bp 0 instead of
  where it actually starts, which reads out as a different sequence — the
  GenBank path already kept it.
- **A corrupt `.ab1` trace can no longer hang the app for hours.** A
  217-byte file whose header claimed four billion directory entries kept
  SpliceCraft busy for two to three hours and then returned an ordinary
  50-base read, so nothing downstream ever learned the file was bad.

### Bug fixes — checking reads against a plasmid

- **A sequencing read longer than about 7.4 kb can be checked at all.** Every
  partial read past that length was refused — against a documented 200 kb
  limit — so ordinary 8–10 kb nanopore reads were unverifiable. 16 perfect
  reads of 7.5–9.5 kb now come back clean in under a second each; one of them
  used to come back as a mismatch carrying 1,837 differences that were not
  there, and 7 were refused with the wrong reason ("shares no exact 16-bp
  stretch" about a plasmid they matched base for base). A 50 kb read on a
  60 kb plasmid takes about a second and a half.
- **A read that only partly covers the plasmid is checked across the origin
  in "local" mode too.** It was trimmed to one side of bp 0 and a real
  single-base change in the trimmed half was missed every time (40 out of 40
  in testing), on forward reads as much as reverse-complemented ones.
- **A mixed culture whose basecalls are all poor is no longer reported as
  clonal.** A true 50/50 mixture read at Q15 — ordinary for older nanopore
  runs — came back `clonal` with nothing listed and no warning, because the
  reads were dropped from the evidence but kept in the depth. Such a position
  is now reported, with the reason it was set aside, and the verdict says
  `inconclusive` rather than claiming one sequence.
- **"Matches" is never reported beside a confirmed difference.** Two reads
  both showing the same 100 bp deletion verified as a match, because a 100 bp
  deletion in a 10 kb plasmid is 99% identity — while the same answer listed
  the deletion as confirmed. An identity threshold cannot express "no indel".
- **"Inverted" now means only the orientation is wrong.** A read with an
  inversion *and* an unrelated 400 bp deletion was reported as merely
  inverted, at 83% identity.
- **A read that says nothing is no longer reported as a failed build.** A
  trace that came back as all no-calls was reported as a mismatch at 0%
  identity — "your construct is wrong" from a read carrying no information at
  all, which costs a good clone. Such a read is now marked as having no
  comparable base, with a warning saying so, and the answer is
  "inconclusive"; one usable read beside it still decides.
- **A corrupted alignment on disk no longer breaks the report.** A stored
  alignment whose saved result was not readable raised an error out of the
  verification report, the Alignment Manager's gap count and the sequencing
  overlay instead of simply contributing nothing, and a corrupted gap count
  could report one indel on a clean read.
- **A read hanging off the end of a linear sequence still matches.** 30 bases
  of adapter made a perfect read a mismatch, while the same response called
  the consensus clean.
- **Reads covering none of the plasmid are not "clonal".** Three all-`N`
  reads reported a clonal culture over nothing at all; thin coverage now says
  how thin.
- **The verification report, the alignment manager and the per-read verdict
  agree.** A perfect 800 bp Sanger read was listed as carrying 2 insertions
  or deletions and jumped the cursor to bp 0, and 20 unread bases were listed
  as 20 single-base changes, while the consensus called the same read clean.
- **One deletion across the origin is counted once**, not as the two halves
  the alignment splits it into ("2 real changes" for one 9 bp deletion).
- **A deletion next to other changes stays one deletion.** A 3 bp deletion
  with a single-base change 12 bases away was reported as two separate 1 bp
  deletions.
- **A trace's usable window matches the trim the editor shows.** One lucky
  good base kept 75 poor ones inside the "usable" span.
- **Aligning a Plasmidsaurus run no longer reports a rename that never
  happened** for any plasmid whose name contains a space, and the name it
  reports is the one you can look the plasmid up by.
- **Impossible quality values are refused with a clear message** instead of
  failing the whole request, and a read with a trailing newline is accepted
  beside a correctly sized quality array.

### Security

- **A shared Migrate Data archive can no longer install scripts that BABS
  would run**, or change this machine's network and tool permissions.
- **Feature labels can no longer send control sequences to your terminal**
  (a crafted file could write to the clipboard of many terminals).
- **A notebook entry can no longer pull an arbitrary local file into an
  export.**
- **A compressed codon-usage file can no longer exhaust memory** by expanding
  far beyond its size on disk.
- **The version check no longer runs Python files from the current folder**,
  and tokens hidden in URL paths or parameters are kept out of the log.

### Performance

- **Genome-sized records stay responsive.** The feature list draws only what
  is on screen (a 200,000-feature record froze for 37 s on load); edits keep
  the current rotation; rotating a chromosome moves the view instead of
  rebuilding it; memory no longer grows by over 100 MB per edit.
- **The restriction scan doesn't run while overlays are hidden**, stops when
  a newer one supersedes it, and the default one-cutters view decides each
  enzyme without visiting every site (2 Mb: 3.3 s → 16 ms).
- **Find feature (Ctrl+/) opens instantly on large records**; saving redraws
  only the saved row of a large library; looking up a plasmid no longer waits
  behind a save in progress.
- **Promoter and terminator prediction is 13× and 2.6× faster**, so the
  transcription map with predicted elements is practical on a genome; the
  ORF finder is twice as fast on circles.
- **Digests with thousands of cuts and features are fast again**, and a
  digest with the wrong number of cuts is refused immediately.
- **Map image export of large records** (10,000 features took 10–18 s) is now
  quick, and an out-of-range feature can no longer use up memory.
- **The splash screen no longer slows down a large file loading under it.**
- **Toggling the map view (`v`) writes nothing to disk**; the view is saved
  with your next save — and Ctrl+S no longer undoes it, and launch reopens the
  first plasmid in its stored view.

### Agent API & command line

- **Exports can no longer overwrite files inside the data directory**, which
  could destroy a stored sequence beyond recovery.
- **An edit that lost a race with another edit returns 409** instead of
  silently disappearing; reads are taken from one consistent snapshot.
- **Idempotency keys protect concurrent retries**, and an invalid key is
  refused rather than ignored.
- **BLAST with a long query no longer uses gigabytes of memory**; malformed
  numbers return 400 instead of 500; a read-only guest sees what the host
  writes; a stale "restart the daemon" banner no longer appears on editable
  installs; the CLI reports timeouts and dropped connections cleanly.

## [1.3.11] — 2026-10-16

### New features

- **Chromosome-scale plasmid maps.** Opening a record with hundreds of
  thousands of features used to take 41 seconds, and every rotation keypress
  took another 40. Above a few thousand features the map now draws a density
  view — a ring whose thickness shows how gene-dense each stretch is — and
  rotating a 200,000-feature chromosome takes 8 milliseconds. Zoom in and
  individual features come back. Plasmids are unaffected, and the threshold is
  a setting if you want it higher or lower.
- **Designing a chromosome you can actually order.** A megabase target can't
  be bought as one piece, so there's a new planner that cuts it into
  synthesis-sized segments with the right homology overlaps for your assembly
  method — Gibson, yeast homologous recombination, or Golden Gate — then
  checks the thing that actually ruins builds: that no two junctions look
  alike. Two matching junctions let segments swap places or go in backwards,
  which you'd only discover after sequencing, so that fails the plan rather
  than warning about it. It also nudges each cut to find a clean junction
  instead of just telling you the obvious one won't work, flags segments that
  will be hard to synthesise, and warns when a junction's homology turns up
  somewhere else in the target.
- **Sequencing reads can be stored from outside the app.** Aligning a read to
  a library plasmid and keeping it was previously GUI-only, which meant the
  read-consensus check had no way to get its own input from a script. You
  name the read and the plasmid; SpliceCraft does the alignment, so a
  caller can't invent one.
- **Agents can undo a deletion.** Deleting a plasmid from a script now has an
  undo, restoring each entry to the slot it came from — and a bulk delete
  comes back as one unit rather than partly. Erasing the whole data directory
  stays something only a human at the keyboard can do.

### Bug fixes

- A perfect short sequencing read no longer reports a terrible identity
  score. Identity measured across the whole plasmid counts the part the read
  never covered as mismatch, so a flawless 800 bp read of a 5 kb plasmid
  scored about 16%. Stored alignments now report identity over the region the
  read actually covers, alongside how much of the plasmid that was.

## [1.3.10] — 2026-10-16

### New features

- **Fourteen things the app could do that scripts and AI agents could not.**
  A sweep across every keyboard shortcut, menu item and button found
  capabilities with no equivalent in the agent API. Now reachable from
  outside the app: **set the origin** of a circular plasmid and
  **reverse-complement** a record (the Alt+Shift+O / Alt+Shift+R actions);
  **save a simulated PCR amplicon** to the library; **import primers from a
  CSV** (the exporter had been advertising this for a while without it
  existing); **rename a stored primer, move it through Designed → Ordered →
  Validated, and flag it for the order cart**, then export the cart;
  **look up an organism's NCBI taxid by name**, so a codon table can be
  requested by organism name rather than by its taxid number; **read a .ab1
  trace** with its per-base quality scores, which is what the read-checking
  endpoint wanted all along; and the whole **protein collections** store,
  which the Synthesis screen has had since it shipped.
- **Search the API instead of guessing at it.** `splicecraft-cli tools
  --filter primer` ranks endpoints by name and description and shows the best
  matches with a true match count, instead of making you read the entire
  ~150 KB catalogue or guess a name.
- The codon optimiser's "avoid these sites" list is now readable and settable
  from outside the app, so a script optimises against the same forbidden
  enzymes the app does instead of silently scrubbing nothing.

### Bug fixes

- **Genes with introns now survive cloning with their exons intact.** Cloning
  a plasmid that carries a spliced gene used to annotate the product straight
  through the gene's introns, so the intron read as coding DNA. On a two-exon
  test gene that turned a 16-residue protein into a 24-residue one with a stop
  codon in the middle — and it was the product's own CDS annotation saying so.
  Restriction cloning, Golden Gate / MoClo one-pot, Gibson and the construction
  simulator all carry the exon structure now, and the saved file gets a proper
  `join(...)` location. An enzyme that cuts inside an intron annotates the two
  exons it separates, rather than claiming the intron bases.
- **Importing a reverse-strand gene into your feature library stored the wrong
  DNA.** "Import from library plasmid" in the Add Feature dialog read a
  minus-strand gene's exons (or an origin-spanning feature's two halves) in the
  wrong order, so the sequence it saved was the right bases rearranged — a
  rotated gene. Anything you later annotated from that library entry inherited
  it. The same reading fed "search by feature" for BLAST/HMMER and the operon
  tool's protein import.
- **Gibson assembly no longer drops a feature without telling you.** A feature
  whose coordinates a linear fragment cannot express was discarded silently, so
  a saved assembly could come back missing an annotation with nothing in the
  result to explain it. It now names the feature in the warnings.
- **The protein tab no longer invents residue positions.** For a gene that
  crosses the plasmid's origin, the Synthesis protein editor could import an
  unrelated feature from elsewhere on the backbone as a protein motif, and put
  the gene's own N-terminal tag past the end of the protein. Motifs are now
  numbered from the spliced message, and anything intronic or outside the gene
  is left out.

- **The Claude Skill told agents some things that weren't true.** Two of them
  made an agent report a write as a preview or a preview as a write: applying
  a GFF3 file was described as needing a confirmation step when it writes
  immediately, and recovering history from a `.dna` file was described with
  the wrong key, so the documented call did nothing and said it had worked.
  Two endpoint names in it didn't exist, the allele-specific primer mode was
  missing, and the two separate "allow online lookups" settings were
  described as one — so a refusal told you to flip the wrong switch. All
  corrected, and a test now fails if the skill drifts from the code again.

### Hardening

- A malformed feature list handed to a digest — wrong shape, non-numeric
  coordinates, overlapping exons — is now ignored entry by entry instead of
  aborting the whole reaction with an unhelpful error.

## [1.3.9] — 2026-10-13

### New features

- **SpliceCraft reads GenBank files itself.** Every GenBank file you open,
  every plasmid in your library and every record fetched from NCBI is now read
  by SpliceCraft's own reader instead of Biopython's. Where Biopython already
  read a file correctly you get exactly the same plasmid. That was checked on
  313 NCBI records, Biopython's own test files and a 1,300-plasmid library.
  Files Biopython refused or misread now open:
  - a feature table indented with tabs, or shifted as a whole;
  - sequence lines without position numbers (Biopython quietly dropped the
    first ten bases of every line);
  - a LOCUS line with a field one column out of place, which was refused, or
    with too few fields, which lost the plasmid's topology;
  - a qualifier written without its `=` sign;
  - text that starts with a byte-order mark or uses old Mac line endings
    (when it reaches SpliceCraft as text, through the agent API).

### Bug fixes

- **A plasmid with a feature across the origin, in a file that calls it
  linear, can be saved and exported.** Some plasmid-repository exports mark a
  circular plasmid "linear" and still have a feature running across the
  origin. That feature came in with no position at all, and the next library
  save or export crashed. It is now kept as a feature across the origin, and
  File > Open tells you the file calls the molecule linear.
- **File > Open tells you when a feature had to be left out.** A feature whose
  position can't be read is left out of the plasmid. That used to be noted
  only in the log, and now a warning says how many were left out.
- **`.dna` imports keep flags, ranges and dates.** Importing a file from the
  popular commercial plasmid editor dropped every value Biopython's reader
  doesn't handle: flags such as `/pseudo`, `/ribosomal_slippage` and
  `/trans_splicing`, ranges such as `/rpt_unit_range`, and
  `/collection_date`. Some of those plasmids then failed to export to
  GenBank. These values now come through. For plasmids imported by an earlier
  version, the new agent call `recover-qualifiers-from-dna` restores them from
  the original `.dna` files SpliceCraft keeps. By default it only reports what
  it would change.
- **Damaged GenBank files no longer crash the import or put junk into the
  plasmid.**
  - A location nested thousands of levels deep crashed the reader; now only
    that feature is left out.
  - A file cut off before its sequence is refused with a message that says so.
    It used to blame a "CONTIG record" the file never had.
  - A duplicated first line no longer turns one plasmid into two.
  - A misspelled header keyword no longer spills into the field above it.
  - A stray character before a qualifier no longer hides that qualifier.
  - A character in the sequence that isn't a base is named in the error.
- **GenBank files from gene-synthesis vendors open.** A file that gives the
  plasmid a name with spaces in it on its first line was refused outright with
  "Did not recognise the LOCUS line layout". Twist's construct downloads do
  this (they name the plasmid "<gene> in <vector>"), and so do some other
  tools. These files now open under the file's name as before, with the full
  title kept as the description.
- **A GenBank file no longer loses all of its features when its feature
  table is spaced differently.** The same downloads put extra space before
  `Location/Qualifiers` in the line that starts the feature table, and the
  importer then read the whole table as header text. The plasmid opened with
  its sequence and no features at all, and nothing said so. The features now
  come through.
- **Feature types with a stray trailing underscore are restored on import.**
  `misc_feature_` now arrives as `misc_feature`, so it gets the right colour
  and exports as a valid GenBank feature key.
- **A file holding several plasmids or reads names each one for itself.**
  Opening a multi-record GenBank, FASTA or FASTQ file, or importing a folder
  that contains a multi-read FASTQ, used to put every entry in the library
  under the file's own name: ten plasmids all called "order". Each now gets
  its own name from the file. A repeated name gets a number, like "pX (2)".
- **Each plasmid in a multi-record file is read the way a single file is.**
  Opening several at once used to skip three things a single file gets. A
  circular plasmid whose first line puts "circular" in an unusual column could
  be saved as linear. A feature drawn without an arrow came back pointing
  forward. And a record that only refers to other entries, with no sequence of
  its own, could crash the import. Such a record is now skipped, with a note in
  the log.
- **BABS chat replies stream in as they are written.** BABS read Ollama's
  reply in 16 KB blocks and waited for each block to fill, so a short answer
  appeared all at once when it was finished and a long one arrived in jumps.
  Each part of a reply now shows up as soon as Ollama sends it, and model
  downloads report their progress as it happens for the same reason.
- **Stopping a BABS reply no longer reports an error.** Pressing Stop while a
  reply was streaming showed a red "chat error: 'NoneType' object has no
  attribute 'read'" instead of "…stopped". The reply now stops cleanly.

### Performance

- **Opening a GenBank file is about 2.4 times faster.** File > Open used to
  read every file twice: once to count its records, then again to open it.
  It now reads it once, with the faster reader.
- **Loading plasmids from the library is about 25% faster**, for the same
  reason.

## [1.3.8] — 2026-10-09

### Bug fixes

- **A digest of a linear piece of DNA no longer reads like a digest of a
  plasmid.** Digesting a raw sequence through the agent API assumes a circular
  molecule unless you say otherwise — right for a plasmid, wrong for a PCR
  product, gBlock, oligo or excised fragment. Left circular, a linear piece
  had its two end fragments quietly fused into one that no tube ever contains,
  and two ends that happen to spell a recognition site only where they meet
  were reported as a genuine cut the enzyme cannot make in a linear molecule.
  The fragment carrying your insert came back identical either way, so the
  check anyone actually writes — "the digest released my insert" — passed
  whichever topology was used, and only the number of fragments gave it away.
  A construct with a faulty end could be verified clean and ordered. Every
  fragment now reports where on the sequence it came from and whether it spans
  the join, every cut says whether it exists only on a circle, and when you
  didn't state a topology and the answer turns on it, the reply says so. The
  default is unchanged, and a topology you *do* state is never second-guessed.

- **In-silico PCR now says which molecule it amplified.** `simulate-pcr` never
  echoed back whether it had treated your template as circular, and a primer
  pair bracketing the two ends produced a product that can only form on a
  circle — on a linear template the polymerase runs off the end and there is
  no band — without anything saying so. The topology is now in the reply, and
  a product crossing the join is called out when you left the topology to
  default.

---

## [1.3.7] — 2026-10-01

### Bug fixes

- **Read verification no longer reports changes that aren't there.** On Linux
  and macOS with Python 3.13 or older, a read that simply starts or ends
  partway into the plasmid could be split into dozens of tiny gaps, so a
  perfect read came back as "real changes" with around 20 made-up deletions.
  The same fault made one insertion or deletion at the origin show up as many
  separate events in the multi-read heterogeneity check, and put the edges of
  an inverted insert a few bases off, or missed a second inversion entirely.
  SpliceCraft now uses its own built-in aligner on every computer, so every
  install gives the same answer. Aligning a long read on those systems is
  slower as a result (an 18 kb read takes about 2–3 seconds instead of a
  fraction of one), the same speed Python 3.14 users already had.
- **The same change in a read is reported the same way, wherever it sits.**
  An insertion or deletion with an SNP or a second indel a few bases away
  could come back as several smaller deletions with the SNP missing, and
  which answer you got depended on nothing but the surrounding bases. Read
  verification, the multi-read summary and the heterogeneity check now report
  the events that are actually there, the same way every time.
- **A read that simply starts late on a linear reference is no longer a
  "deletion".** Roughly one in three perfect reads missing their first bases
  was reported as a real change, because its first bases happened to match
  the reference's first bases. A read with a sequencing error right at its
  edge now reports just that one base, and extra bases a read carries past
  either end of a linear reference are treated the same at both ends (outside
  the reference) instead of being a change at the start only.
- **A partial read across the origin no longer reports the plasmid it never
  reached as a deletion** when it was matched by rotating the read itself.
- **A partial read that crosses the origin by a few bases is no longer
  called a deletion.** When two ways of placing such a read tied exactly, the
  one listed first won, and it could thread the crossing bases through a
  chance match with a short gap. The placement with fewer gaps now wins.
- **One fewer dependency.** The optional `edlib` aligner is no longer
  installed. An install that already has it simply ignores it.

### Performance

- **Faster launch.** The library's sequences are read and checked in
  parallel, each shared sequence once, and launch no longer rewrites files
  that haven't changed. On a 1,258-plasmid library the first plasmid is on
  screen about 10% sooner.
- **Saving the library is about 9 times faster.** Every save used to re-check
  every sequence in every collection; sequences already verified this session
  are no longer checked again (still checked for truncation each time).
- **Switching to a large plasmid is much faster.** The sequence panel now lays
  out only the rows near what you're looking at: a 180 kb plasmid paints about
  twice as fast and an 18.6 Mbp record in about a second instead of 10–20.
- **Read verification is faster.** Aligning a read is 15–30% faster with
  identical results, and a 20-read heterogeneity check runs about 3 times
  faster.

### Hardening

- If a background thread can't be started (a busy machine, or during exit),
  the library still loads, reading its sequences one at a time.

## [1.3.6] — 2026-09-30

### New features

- **Every primer design now comes with a pair check.** Under each Detection,
  Cloning, Golden Braid and Generic design in the Primer Design screen, a short
  verdict says whether the pair is clean or lists what to watch: a hairpin that
  holds a primer's 3′ end at the annealing temperature (so it can't prime), a
  self-dimer or primer-dimer Primer3 itself would reject, or Tms more than 5 °C
  apart — with the free energies underneath. A tailed cloning primer's Tm is
  taken from the part that anneals, while the dimer checks use the whole oligo,
  because the whole oligo is what's in the tube. The Primer Check tab shows the
  same verdict for the primers you paste the moment you press Scan, before the
  library scan finishes.
- **Check a whole primer pair in one call.** Agents get `check-primer-pair`:
  a forward and reverse primer (tails and all) against a template — the loaded
  plasmid by default — returns each primer's Tm and GC%, the Tm gap, hairpins,
  self-dimers, the primer-dimer between them, where each binds (flagging any
  second site it could prime from), and every product the pair makes,
  including one a single primer makes on its own by binding both strands. Name
  a tailed primer's 3′ annealing part and the product size includes the tails,
  so it matches the band on the gel. The design endpoint returns the same pair
  check with every design. Contributed by **Hazlam Shamin** (PR #28) — thank
  you — and extended here.
- **Match the Tm numbers Benchling shows.** The same primer reads about
  4–5 °C lower in Benchling than in SpliceCraft, because Benchling's default
  assumes no Mg2+ and five times the primer. Agents can now pass
  `tm_profile: "benchling_compatible"` to `check-primer`, `check-primer-pair`
  and every `design-primers` mode, and get Tms on Benchling's scale; a design
  aims its target Tm at that scale too. `list-tm-profiles` spells out the exact
  conditions behind each profile. Nothing changes unless you ask — SpliceCraft's
  own numbers are exactly what they were. Also contributed in PR #28.

### Bug fixes

- **Hairpin and dimer numbers could come back wrong when two things computed
  them at once.** The thermodynamics library underneath is not safe to use from
  two threads together, and SpliceCraft runs agent requests right alongside the
  app's own background work. Under load about one answer in five came back
  wrong — sometimes a real hairpin read as "no structure at all", which looks
  like the best possible result. Every thermodynamic calculation now goes
  through one thread-safe path.
- **Primer Check could put the wrong product first on a repetitive template.**
  With more than 50 candidate products it kept the first 50 it came across
  rather than the best 50, so a poor product could be shown as the best while a
  near-perfect one was dropped. It now ranks every candidate before trimming.
- **`check-primer` said a primer carried deoxyuridine when only its FASTA
  header had a "U" in it**, and didn't say so at all when no template was
  given. It now reads only the bases.

## [1.3.5] — 2026-09-29

### Bug fixes

- **The Claude plugin listing couldn't be read by Anthropic's directory.** The
  skill's frontmatter had a colon inside its description — "…or a `.gb`/`.gbk`/
  `.dna` file: annotating a sequence…" — and YAML reads a colon followed by a
  space as the start of a nested field, so the whole block failed to parse.
  The directory's scanner could not read the plugin's only component, could not
  establish what it runs or connects to, and held the listing for manual
  review. Reworded, with a test that parses every shipped skill's frontmatter
  strictly. Worth noting `claude plugin validate --strict` passes the broken
  version, so the local tool alone is not enough cover.

- **Loading a bacterial genome no longer freezes the terminal.** (Reported as
  issue #27 — thank you, and sorry it took a while.) A ~4.3 Mb chromosome with
  a few thousand genes locked the whole app for over a minute; on an 80-column
  terminal, closer to a minute and a half. It now loads in **under a second**.

  Two things were wrong. The sequence panel worked out its row layout by
  re-examining *every* feature for *every* display row, so the cost grew with
  genome size **times** gene count — fine for a plasmid, hopeless for a
  chromosome, and worse the narrower your terminal. That work is now indexed:
  about 78× faster on a real genome, producing byte-identical output.
  Separately, when the restriction-site scan finished it made the panel rebuild
  that entire layout a second time in order to draw an overlay containing
  nothing — on every single load. It no longer does.

  The "large plasmid" heads-up has also dropped from 5 Mb to 1 Mb, because a
  4.385 Mb genome sat just below the old threshold and so got no warning at all
  while the app was busy freezing.

- **The alignment tools were nearly impossible to find.** (Issue #24.)
  Comparing two plasmids and seeing per-base mismatches has been in SpliceCraft
  since v1.0 — `Alt+A` aligns library plasmids against whatever you have open,
  `Alt+L` opens the base-by-base view with mismatches in red and deletions as
  dashes. But none of those keys appeared in the keybindings doc, the command
  palette called the plasmid-vs-plasmid aligner "Align sequencing run", and the
  README described it only under Sequencing. So if your question was "how do I
  compare two plasmids", every signpost pointed at sequencing runs. The keys
  are now documented, the palette entry says what it does, `File ▸ Diff with
  another plasmid…` has a palette entry (it was mouse-only), and the README has
  a "Compare two sequences" section.

---

## [1.3.4] — 2026-09-28

### Bug fixes

- **A primer from another vector is no longer drawn on the wrong bases.**
  (Reported as issue #22 — thank you.) Adding a primer from the library to the
  map placed it at the coordinates it had on whatever molecule it was designed
  against. If it didn't anneal to the plasmid you had open — a primer carried
  over from a different vector, or a "generic" primer designed from a pasted
  sequence — it was drawn at a position it has no relationship to, and the map
  showed it as a *fully annealed* bar: no mismatch marks, no weak-binding
  flag, nothing to suggest the primer and the DNA under it had nothing to do
  with each other. Ordering from that is a wasted experiment.

  SpliceCraft now works out where each primer actually anneals on the plasmid
  in front of you and adds it there. One that doesn't bind is left off and
  named, so you are told rather than shown something untrue. Primers carrying
  deliberate mismatches are unaffected — a mutagenic primer, an
  allele-specific one, or a cloning primer with a restriction-site tail all
  still land correctly, because the position is read from the 3′ end that does
  anneal. Select several primers and only some bind, and the ones that bind
  are still added.

### Hardening

- **The release check that keeps installs wheel-only had a blind spot.** It
  asked whether *some* version in a dependency's allowed range has a wheel for
  every platform. But `pip` installs the *newest* allowed version, so raising
  a version cap past a release that dropped a platform's wheels still looked
  clean while a real install on that platform would silently compile from
  source. The check now tests the version a real install would actually
  resolve to. Caught live: a proposed biopython bump to `<1.89` reports as a
  failure for Intel macOS, which is correct — 1.87 and 1.88 ship no Intel-mac
  wheels. The check is no slower, because the more meaningful probe replaces
  the old one rather than adding to it.

## [1.3.3] — 2026-09-28

### New features

- **`splicecraft-cli call` can now make a write safe to re-send.** If a write
  succeeds but you never see the response — the connection drops, a script is
  killed — sending it again comes back "… already exists". That's an error for
  something that actually worked, and an unattended batch reads it as a failure
  and stops. Pass `--idempotency-key <key>` and the retry returns the *original*
  result instead, marked `_idempotent_replay`. Reusing a key with a different
  body is refused outright, so it can never hand you some other request's
  answer. The server has supported this since the agent API shipped; until now
  the only way to use it was to hand-write HTTP, which meant handling your own
  API token. Keys are letters, digits, hyphen and underscore, up to 128
  characters, checked before the request is sent.

### Hardening

- **The Claude Skill no longer tells Claude to read your API token off disk.**
  It routed a couple of examples through `<DATA_DIR>/agent_token`; now everything
  goes through `splicecraft-cli`, which finds the running session and
  authenticates itself. Nothing you do changes — it was already the recommended
  path — but an agent following the skill never touches the credential, which is
  also what Anthropic's plugin-directory policy asks for. The skill now carries
  an icon, and gained a note that `splicecraft-cli call` has no
  `--idempotency-key` flag, so after an ambiguous failure the advice is to list
  and look before re-sending rather than assume nothing happened.

---

## [1.3.2] — 2026-09-28

### Bug fixes

- **The Claude Skill moved to `plugin/skills/splicecraft/` so it can be listed in
  Anthropic's plugin directory.** Submitting it was refused with "a file is too
  large": the plugin sat at the repository root, which makes the *whole repo* the
  plugin folder, and `splicecraft.py` is ~5.7 MB against a 5 MiB per-file limit.
  The plugin now lives in its own subfolder — nothing about the skill's content
  changed, and `claude plugin marketplace add Binomica-Labs/SpliceCraft` still
  works unchanged, because the marketplace manifest stays at the repository root
  and points into it. If you install the package and copy the skill in by hand,
  the path is now `plugin/skills/splicecraft` (the README has the current
  commands). As a bonus the plugin now passes `claude plugin validate --strict`
  with no warnings at all.

---

## [1.3.1] — 2026-09-28

### New features

- **A Claude Skill now ships with SpliceCraft, installable as a plugin.** If you
  drive SpliceCraft from Claude Code, the guesswork is gone:

  ```
  claude plugin marketplace add Binomica-Labs/SpliceCraft
  claude plugin install splicecraft@splicecraft
  ```

  (or copy `skills/splicecraft` into `~/.claude/skills/` by hand). Claude then
  picks it up whenever a task involves plasmids, cloning, primers or a
  `.gb`/`.dna` file. It teaches the things an agent otherwise gets wrong —
  how to attach read-only to the session you already have open instead of asking
  you to quit, that loading a record and saving it are separate steps, the
  0-based forward-strand coordinate convention, which endpoints preview before
  they commit, and the results that look like success and aren't (a Golden Gate
  that can't close answers HTTP 200 with `ok: false`; a perfect 800 bp read of a
  5 kb plasmid scores 16% identity). It also tells Claude not to overstate what
  the tool measured — no invented efficiency scores, no off-target claim wider
  than what was actually searched. The skill is documentation only: nothing
  imports it, it adds no dependencies, and it changes nothing on its own —
  ~340 tokens of always-on context, the rest loaded only when it fires. See the
  README's "Claude Skill" section.

### Hardening

- **Corrected the Windows data-dir path in the docs.** `docs/install.md`,
  `docs/cli.md` and the header comment in `splicecraft.py` all said
  `%APPDATA%\splicecraft\`. SpliceCraft asks for the non-roaming directory, so
  it is actually `%LOCALAPPDATA%\splicecraft\` — anyone on Windows following the
  docs to find their library, their `agent_token`, or a backup was looking in
  the wrong folder.

---

## [1.3.0] — 2026-09-25

A big one, hence 1.3. The tail of the 2026-09-22 audit, worked to the end —
well over a hundred fixes. The previous release took everything that could
put wrong biology in front of you; this one finishes the list, and it
includes several ways a plasmid, or a whole collection, could be overwritten.
Those come first. Every fix was then attacked twice more against outside
references — the robot's own planner and pipette definitions, Biopython, a
second `.dna` reader, the terminal toolkit's own markup parser, brute
force — and what that turned up is folded in below.

### New features

- **A GTG or TTG start codon shows as Met when the file says it is one.**
  lacI — in pET, pGEX and pMAL vectors — starts GTG, and its protein starts
  M: an initiator tRNA reads a start codon as Met whatever it is. The
  amino-acid lane, the protein copied with Ctrl+C and the residue editor
  said V1 where the file, UniProt and the popular commercial plasmid editor
  say M. Residue 1 now reads M, marked in red as that editor marks it, when the CDS's own annotation says so:
  its `/translation` begins with M and matches the bases, or a
  `/transl_except` declares Met there. Without that, a CDS keeps its first
  codon's own amino acid, so a thrombin site annotated as a CDS still starts
  with L. The agent's `find-feature` adds `protein` (the file's reading) and
  `initiator` beside the unchanged `translation`.

### Bug fixes

- **Deleting a collection from the Collections dialog took one keypress** —
  no confirmation, and the plasmid open on the canvas was cleared even with
  unsaved edits. It now asks twice, as deleting one from the library panel
  does, and keeps unsaved work open.

- **Jumping from a primer to its plasmid in another collection could overwrite
  that collection.** The jump moved only the active-collection pointer, so the
  next save wrote the previous collection's plasmids over the new one's. It
  now switches collections the way everything else does.
- **Several ways of opening a plasmid replaced unsaved edits without asking.**
  A Find result, a primer's go-to, the jump after saving a clone, the Sanger
  loader, an alignment's plasmid and File → Open now ask first, as picking a
  library row always did. Keeping your edits when a fetched or imported
  plasmid arrives still saves it to the library — it just isn't opened.
- **A restore from backup could be undone, overwrite a collection, or shrink
  the library.** Restoring collections, primers, parts bins or notebook
  projects was written back over by the next ordinary save. Restoring
  settings — which name the active collection, primer library, parts bin and
  notebook project — left what was open in place, so the next save wrote it
  into whichever collection the restored settings named; work not yet saved
  into its collection is now saved first, too. A settings backup naming a
  collection, primer library, parts bin or project that no longer exists is
  refused, with nothing changed, instead of pointing the app at nothing.
  Restoring a "lost entries" backup replaced the whole file with just those
  entries instead of adding them back — for every kind of data it holds.
- **Plasmids saved while no collection was active were lost at the next
  launch.** They — and primers in the same situation — are now kept in a
  **Recovered plasmids** / **Recovered primers** collection, and you are told
  (at the next launch, or straight away if it happens while you work).
  Deleting the active collection, from the Collections dialog or through the
  agent, now switches to another one.
- **A plasmid moved between collections could be written back out of it** by
  the next save when the second half of the move failed — and was reported as
  failed when it had in fact been saved.
- **A backup could be deleted the moment it was written.** Backups were
  ordered by the time in their name, so two in one second, or a system clock
  that stepped back, filed the newest as the oldest and retention pruned it.
  Backups are numbered now.
- **An edit made at the instant you pressed Ctrl+S could be marked saved
  without being written.**
- **A damaged stored copy of a plasmid's sequence was kept** over the good
  copy being saved, and the plasmid then showed as unavailable.
- **A Sanger read of your plasmid was reported as a mismatch.**
  "Verify against reads" measured identity across the whole plasmid, so a
  read covering 800 bp of a 5 kb construct scored about 16 % — under the
  99 % default — and a perfect read came back as a failure. Identity is now
  measured over the stretch of plasmid the read spans — a deletion or
  insertion inside that stretch still counts against it — and a passing
  partial read says plainly that it confirms the sequenced window only, not
  the whole plasmid. A read too short to judge (under 20 aligned bases) says
  so instead of passing.
- **An N in a sequencing read counted differently on different screens** — as
  coverage, as agreement, or as a change. Two reads sharing an N "confirmed" a
  mutation, and a read of 300 N's verified at 100 %. An unreadable base is a
  no-call everywhere now, and no longer counts toward read depth — which had
  diluted a real 20 % minor variant into a "clonal" call.
- **A local-mode read alignment reported positions offset by where the read
  started aligning** — a SNP at bp 1,400 came back at bp 400, with the
  uncovered spans shifted to match.
- **An inversion across the origin was misreported** as a smaller flip, or
  differently depending on how the plasmid happened to be rotated, and was
  missed when only a short piece of it lay on one side of bp 0. A flip at
  the very start or end of a read is reported where it is, no longer
  reaching into plasmid the read never covered.
- **A deletion in a run of identical bases spanning the origin was reported
  as two different deletions**, and a read that started or ended inside the
  run lost it. It is one event, supported by every read that shows it.
- **Read heterogeneity counted a read that never reached a position as
  evidence there** — one read's unsequenced end could stand in as support
  for another read's deletion.
- **Editing, re-origining or flipping a plasmid changed its features.** A
  partial feature (`<1..>90`) became a complete one, a re-origin turned an
  `order()` location into a `join()`, the record's database links (DBLINK)
  were dropped, and a full-length `source` feature stopped short after an
  insertion.
- **A `.dna` file SpliceCraft wrote came back different.** Opening your own
  export lost the plasmid's name, every custom feature colour, any text
  between angle brackets (in a note or in the description), and which
  features have no arrow.
  A `.dna` from another editor keeps its arrowless features arrowless too, its
  custom map label as the plasmid's name, and a colour changed there over the
  one SpliceCraft originally wrote. Two features over the same bases no
  longer trade notes on the way in.
- **A construction history of same-length edits showed only the first one** —
  the viewer, and a protocol built from it, hid the rest of the lineage.
- **Construction history stopped loading after about 250 saves** — the
  lineage of the plasmids you have worked on most.
- **A guide whose target appears twice reported no off-targets.** The
  second, identical cut site was being dropped along with the guide's own,
  so the most dangerous case looked like the cleanest one. Off-target search
  also stopped scanning the reverse strand entirely once its result cap
  filled on the forward one, and ranked mismatches from the wrong end of
  every reverse-strand hit. An LbCas12a guide cutting across the origin also
  reported the wrong overhang.
- **Checking CRISPR off-targets froze the app** — for about a minute and a half
  on a 20 kb plasmid. The search runs in the background now.
- **Custom labware made in AUTOLAB had its wells below the deck.** The form
  asked for a well depth (40 mm for a tube rack) but never the labware's
  height, and assumed 15 mm — so every custom tube rack it produced described
  its wells 25 mm underneath the deck surface. The form now asks for the
  height (deck to the top of the labware — it can't be worked out from the
  wells), the confirmation shows where the well bottoms sit, and a saved
  labware whose wells would sit below the deck is refused before a run.
- **AUTOLAB's custom-labware form quietly used a default for a number it
  couldn't read** — a well spacing typed `38,5` or `38.5 mm` built labware
  with the default spacing. Every field is read strictly and a bad one is
  named.
- **A multichannel pipette was planned as if it had one channel.** A step
  sent to row B of a 96-well plate would have lowered the last tip past the
  plate's edge. Multichannel steps are checked well by well now — row A only
  on a 96-well plate, rows A and B on a 384-well plate.
- **Two custom labware named "Rack α" and "Rack β" were one labware type to
  the robot**, the second driven with the first one's well geometry.
- **A plan with a well written `a1` or `A01` passed every check, then the
  robot refused it.** Wells are written the way the robot names them now.
- **A distribute ran its source well dry before the last well.** The load
  budget left out the extra liquid a distribute draws on every trip (the
  pipette's minimum volume, blown out to the trash), and the plan's total
  counted a distribute's per-well volume only once.
- **A run that failed or was stopped showed as complete** — in green, over a
  full progress bar. It now says the run ended early, and why.
- **The pre-run pipette check ignored the pipette's generation.** A protocol
  for a GEN2 pipette passed with a GEN1 attached and failed once the run had
  started, while a GEN1 protocol was refused on the GEN2 pipette the robot
  runs it on.
- **AUTOLAB's cherry-pick and normalise accepted one plate as both source and
  destination**, so a step could overwrite a sample a later step still had to
  read.
- **A tip rack that doesn't suit the pipette is caught before the run.** Tips
  from another pipette's family (300 µL tips on a P20) can't be picked up
  and are refused. Smaller tips of the right family (a P300 on 200 µL filter
  tips) are a normal pairing and now say what they cost — and a distribute or
  consolidate whose single trip won't fit the smaller tip is refused, because
  the robot quietly ends such a step early and every well after that point
  gets nothing.
- **An exported plasmid could say "linear" for a plasmid drawn as a
  circle.** A file with no topology line is a circle everywhere in
  SpliceCraft; the exporter alone wrote `linear`, so every other tool read
  your plasmid as a fragment. One more place also still read a plasmid
  *named* like "pLinear2" as linear.
- **An enzyme collection that matched nothing could return every site.** The
  scan cache treated "this collection resolved to no usable enzyme" and "no
  filter at all" as the same request, so which answer you got depended on
  what had been scanned before.
- **A restriction site was missed where your sequence carries an N.**
  BstEII's site is `GGTNACC`; a sequence written `GGTNACC` did not match it,
  because the ambiguity code was only understood on the enzyme's side. An
  unknown base where the enzyme needs a specific one still does not match.
- **Sites near a Dam or Dcm methylation target are now flagged** on the site
  list, with the mechanism named. It reports only that a methylated base
  falls inside the site — whether that blocks a given enzyme is per-enzyme
  fact (BclI is blocked, BamHI and BglII are not, DpnI requires it), so the
  note points at your supplier's table rather than guessing.
- **On the map, a Type IIS site bound on the reverse strand put its cut tick a
  few bases from the cut the sequence panel shows.**
- **The transcription map reported every promoter start about 5 bp early**,
  and treated a gene with no arrow as forward — so a gene driven by a
  promoter on the other strand was reported as silent. A promoter or
  terminator with no arrow is read forward and the report says so, instead
  of driving or blocking nothing; and on a linear molecule a promoter at the
  very end no longer "drives" a gene at the start.
- **One terminator could be drawn as two**, depending on where the plasmid
  happened to be rotated.
- **A Golden Gate assembly was refused when a part was stored on the other
  strand.** Fragments are double-stranded; the overhangs make the assembly
  directional, not which strand the file was saved on.
- **A Gibson overlap made of Ns was accepted as real homology**, and a
  junction that matches far past the overlap you designed now says so — that
  extra match is collapsed out of the downstream fragment.
- **A digest could tag both halves of a vector as the backbone** when its
  resistance marker was annotated across the origin, then fall back to
  guessing by size.
- **Building a part into a stub backbone now warns when a junction re-creates
  a Type IIS site** — the part would be cut inside the very assembly it was
  built for.
- **A selenoprotein was flagged as having an internal stop.** A CDS that
  declares its recoded codon (`/transl_except`) is read the way it declares,
  including a codon split across the origin.
- **An `@plasmid` note written as the plasmid's name said "No plasmid".**
  Only the internal id was accepted. A tag followed by a semicolon
  ("…transformed @pUC19; plated…") was not a tag at all, one longer than 64
  characters was cut short and could open a different plasmid, and the Insert
  button could write a tag nothing recognised for a plasmid whose id starts
  with a digit — it uses the plasmid's name now, or says why it can't. A tag
  that matches no plasmid suggests the closest names rather than guessing,
  and one that matches plasmids in several collections asks which.
- **Notebook exports contained no images.** Attachments were written to disk
  and linked in the text, but never recorded on the entry, so the exporter
  had nothing to embed. Each attachment now appears once and works, including
  one saved under a Windows path; a data file written with image syntax is a
  download link. A link whose address holds parentheses — as many DOIs do —
  was cut at the first `)`; it is exported whole now.
- **A notebook entry whose tags were stored as plain text showed them letter by
  letter, or not at all** — and the next save kept the letters as tags, or
  dropped them. Plain-text tags are read as a comma-separated list now.
- **Notebook entries could sort out of order** around a daylight-saving change
  or after travelling across time zones, and a numbered list that continued
  after a paragraph restarted at 1 in an export.
- **Opening a saved gel from the Gel Library closed the app**, and a saved gel
  forgot the size of its PCR lanes — or its agarose percentage, when that
  was one the menu doesn't list.
- **A plasmid named with square brackets could close the app** from a
  dialog. Table cells were fixed last release; this covers every other
  place a name is shown. A notification no longer drops a bracketed word
  either, and a name ending in a backslash no longer breaks a dialog's text.
- **A carriage return inside a feature note made an exported file unreadable**
  while the export reported success. Every kind of line break — including one
  at the very end of a value — now splits it.
- **A plasmid's name absorbed text another tool had added to the file's
  COMMENT.**
- **A GenBank file with no sequence (CONTIG only) crashed the app at launch.**
  It is refused with a message now, as is a `.dna` feature with a missing or
  impossible range.
- **A protein file with annotated domains could not be exported at all.**
- **A `Master Delete` left the deleted library in memory**, one keypress
  from coming back.
- **Two plasmids whose names differ only by accent composition** could
  overwrite each other in a bulk export or a bulk map-image export.
- **A GenBank date is no longer written in your system language**, and a
  history date that never existed (FEB 30) is no longer shown as if it had.
- Mutagenesis now names every reason it could not design a primer, instead
  of reporting whichever was most common as if it were the only one — and no
  longer blames the sequence ends for a dead end in the middle of a gene.
- Recovering construction history from `.dna` files told you to narrow a large
  scan with a filter that did not narrow it; the filter now limits what is
  read, so a big set of files can be recovered collection by collection.
- An out-of-range `--agent-port` is a usage error rather than a crash after
  the window opens, and a corrupt `.dna` says so instead of showing a
  traceback.

### Hardening

- **An agent call that did nothing no longer answers `ok: true`.** It
  answers with an error status instead: 422 for `ot2-compile` of an invalid
  plan, for `ot2-run` or `ot2-position-check` of a run that failed, stopped,
  never started or could no longer be watched (never a status a client
  retries on its own — a retry would move the robot again — and a run
  SpliceCraft lost sight of is stopped first), and for a `domesticate-parts`
  or `bulk-import-folder` batch where no item worked (the import also no
  longer leaves an empty collection behind); 404 for a `delete-primers`,
  `copy-plasmids` or `move-plasmids` that found nothing, 409 when the names
  it was given were ambiguous; 500 for a `save` that failed (409 while a
  name-clash prompt holds it). A batch where only some items worked answers
  `ok: true` with `partial: true` and a warning for each item that didn't.
- **An agent write naming a target it does not support is refused** instead
  of acting on the active one. `delete-part` with a `parts_bin` deleted from
  the ACTIVE bin; `traditional-clone`, which takes `vector_collection` /
  `insert_collection`, saved into the active collection when sent a bare
  `collection`. Each item of a batch is checked the same way, and an empty
  or `null` value is not a target at all.
- **Flags sent as text read the right way round.** `apply: "false"` wrote the
  annotations it was asked only to preview, and `circular: "false"` analysed
  a linear molecule as a circle.
- **Read-heterogeneity reports every cap.** The default read limit is named
  when it trims the reads, a FASTQ larger than the sample says how many reads
  it holds, a custom noise floor no longer builds a `mixed` verdict out of
  calls below it, and a fraction exactly on a histogram bin's edge lands in
  that bin.
- **Read-only agent sessions no longer delete each other's token.** Every
  `--read-only` session publishes the same token file, so it holds the
  newest session's token — and the first session to quit deleted it while
  the other was still serving from it. A session now removes the file only
  while it still holds its own token, and a read-only session can shut
  itself down.
- **Babs's approval dialog could hide part of the call it asked you to
  approve.** Markup in a tool's arguments (a `[$background]` tag) was
  applied rather than shown, so text could be made invisible. Arguments are
  shown verbatim now, in the batch approval list too.
- **An idempotency key reused with a different request is refused** rather
  than replaying the first response — the one thing such a key exists to
  prevent. A retry that only writes a number differently (`60`, `60.0`,
  `6e1`) is still the same request.
- **Every agent endpoint is documented.** `docs/agent-endpoints.md` is
  generated from the code (267 endpoints; 144 were missing from the guide)
  and a test fails if a new one is added without it. The security notes no
  longer say reads are unauthenticated — they have not been for some time.
- **A robot address must be on your own network**: a private or link-local
  (USB) address, a Tailscale address, an address on this computer's own
  network (campus networks often hand lab devices public addresses), a name
  that resolves to one of those, or the address saved in AUTOLAB. A
  cloud-metadata address is refused however it is written, as is one
  carrying credentials, and a name is connected at the address that was
  checked rather than looked up a second time.
- A digest naming only unknown enzymes is refused instead of answering with
  the uncut molecule; an agent residue edit that races a plasmid load is
  refused instead of written over the newly loaded plasmid; a request body
  sent with a transfer coding (chunked, gzip…), or over HTTP/1.0 without a
  length, is refused instead of silently ignored; a qualifier name that GenBank cannot store is refused instead of
  renamed on export; and a batch that failed reports `ok: false`.
  `list-restriction-sites` takes its enzymes as a list or as a
  comma-separated string, and `ot2-normalize` accepts one plate as both
  source and destination when the destination wells you name hold no sample
  and no diluent.
- A `.dna` whose embedded feature, primer or notes block is over 32 MB is
  refused before anything parses it, and SpliceCraft won't write a `.dna` it
  couldn't read back — it asks you to export that plasmid as GenBank
  instead. An exported SVG map stays a readable file whatever characters its
  labels hold, and a pathological notebook entry no longer takes minutes to
  export. A notebook exported as HTML can no longer load from another site
  through a link that begins with an invisible control character, and a
  backtick inside a link's address no longer breaks the link.
- A read-only launch no longer writes to the data directory, a data file
  recovered from backup is reported even when something else loaded it first,
  and reading a setting no longer waits on a background save.
- `simulate-gel` no longer fails on an impossible PCR length (`1e400`) or
  draws a 1 bp band for `true`, and a toast with thousands of stray closing
  tags no longer takes seconds to draw.

## [1.2.71] — 2026-09-22

A deep re-audit that re-derived every verdict an earlier pass had called
settled. Roughly thirty fixes; the ones you are most likely to have hit come
first.

### Bug fixes

- **A reverse primer whose 3' end sits in a restriction site was reported as
  a bad forward primer.** Check Primer, `check-primer` and the primer-library
  scan seeded on the oligo's 3' end in a way that skipped the reverse-strand
  pass whenever that end reads the same both ways — the normal shape of a
  cloning primer with a site in its tail. A primer that anneals perfectly came
  back as a 56 %-identity hit 13 bp from where it really binds.
- **A restriction site near the end of a linear fragment reported as absent.**
  If the enzyme's cut fell past the end of the molecule the whole site was
  dropped, so a part carrying a BsaI site three bases from its end listed no
  sites at all — and a domestication scrub called it clean with the site still
  in it. The site is listed now, marked as cutting nothing *here*; it still
  cuts once the fragment goes into a vector.
- **A gel lane with a mistyped enzyme drew the uncut plasmid as if it were the
  digest.** `bsai`, `Eco31I` or `EcoR1` matched nothing and the lane showed one
  full-length band — indistinguishable from a real single cut. Names are matched
  properly now (case and trade synonyms included), an unknown one is refused,
  and an enzyme that genuinely doesn't cut leaves the circle running as
  supercoiled and nicked, not as a linear band.
- **BaeI and BsaXI only cut on one side of their site.** These enzymes cut on
  BOTH sides and excise a short piece; the digest made one cut per site, so
  every neighbouring fragment came out about 30 bp long and the excised piece
  vanished. Checked against Biopython on 600 random molecules.
- **Melting temperatures differed between screens.** The mutagenesis designers
  used different reaction conditions from everything else, so the same oligo
  read 2–3 °C hotter in Mutato than in Check Primer, and a PCR program built
  from a stored mutagenesis Tm annealed that much too hot. One set of
  conditions everywhere now. A primer with an N or other ambiguity code also
  gets a real nearest-neighbour temperature (its weakest variant) instead of a
  rule-of-thumb estimate that could be 12 °C out.
- **A plasmid whose file doesn't state its topology is a circle everywhere.**
  The map drew it as a circle while roughly fifteen other places treated it as
  linear — so the map showed a site across the origin that the same plasmid's
  site list answered "none" for, and the Constructor digested it as a linear
  molecule. Also fixed: a plasmid *named* something like "pLinear2" was read as
  linear, because the name was being searched for the word.
- **Ctrl+S dropped part of the library entry.** Saving from the canvas rebuilt
  the entry from scratch, losing its map view mode, any stored sequencing
  alignments, its kind tag and its original added date. The other save path had
  always kept them.
- **A named amplicon could silently fail to save.** A double-stranded feature
  made the save raise, and the error was swallowed — the user who named it
  found nothing in the library. Double-stranded and arrowless features now
  survive every rebuild (they were also being turned into forward arrows in
  reverse-orientation inserts), and a save that fails says so.
- **The synthesis editor quietly rewrote what it loaded.** A spliced feature was
  flattened into one span — turning an intron into coding sequence — and saved
  back over the original entry, which also lost its organism, comment and
  source. It refuses such an entry now and names the features; everything else
  it loads keeps its provenance through a re-save. A protein file containing X,
  B or Z residues is refused too, rather than dropping them and renumbering
  every residue after.
- **The codon optimizer could optimise for the wrong host.** Asking for a table
  by name, or by a plain (unquoted) taxid, fell through to the E. coli default
  instead of the host you asked for. It now resolves names and integers, and
  refuses a table it cannot find.
- **A plasmid name containing square brackets could hide text — or close the
  app.** About sixty tables show names read from files; a name like
  `[alpha] clone 3` lost its bracketed part, and one containing `[/b]` crashed
  the display. Names now render exactly as written.
- **A primer name that starts with `=`, `+`, `-` or `@` is no longer a formula.**
  Exported order CSVs quoted such names as text, and the importer strips the
  quoting back off, so a name like `-10 box fwd` survives a round trip.
- **The simulator said "no amplicons — check orientation" when a primer bound
  thousands of times.** It now says that is what happened.
- **A GFF3 file covering several sequences can no longer be applied to one
  plasmid.** Only the first sequence name was read, so every row — whichever
  contig it described — landed on the open plasmid.
- **An exported notebook could mangle a link inside an image caption**, and
  doubled the `&` in every web address. Both fixed, and a few more address
  spellings that a browser treats as external are now dropped.
- **Sequence edits made through the agent API now invalidate work already in
  flight**, so a restriction scan started before the edit can't repaint the old
  sites over the new bases.
- **`check-primer` accepts a dU-containing primer** (it reads U as T, and says
  so) instead of refusing it.
- **Transcription maps of linear molecules no longer wrap.** A gene ending on
  the last base appeared to be reached by promoters that point away from it.
- **Clicking a BaeI or BsaXI site highlighted most of the plasmid** instead of
  its own cut footprint.
- **The scrub's Save-primers and Draw-on-map buttons stay off until the design
  is verified**, matching the "NOT verified — do not order" line beside them,
  and the scrub refuses a linear record outright (it rebuilds a circle).
- **A mislabelled resistance marker.** One shipped feature preset named `aadA`
  is an APH(3')-IIIa kanamycin kinase — several public records label it that
  way — so annotating from it told you a kanamycin plasmid was
  spectinomycin-resistant. It is now `KanR (aph(3')-IIIa)`, and a separately
  curated `SmR/SpecR (aadA)` has been added.

### Hardening

- **The web demo refuses host-filesystem screens centrally.** Ten ways in were
  gated one at a time and as many were missed; every file browser, exporter and
  importer is now refused in one place, with a test that fails if a new one is
  added.
- **Network fetches**: an address whose host is percent-encoded is refused (it
  could be checked as one host and reached as another), and the blocked ranges
  now cover the special-purpose blocks that aren't "private" but aren't public
  either — including the one some clouds put their metadata service on.
- **Pre-signed download links are no longer written to the log** (and therefore
  no longer travel in a diagnostic bundle) with their signatures intact.
- **Construction history in a `.dna` file is parsed with entity expansion off.**
- **Generated OT-2 protocols** contain valid Python for every message, including
  ones with emoji or a non-text value.
- **Babs asks before opening a web address she wrote herself** — in every mode,
  including read-only. An address from your message, or from a search she just
  ran, opens without asking. Text she reads from your files and from her own
  knowledge corpus now counts as outside text, so a change made after reading
  one asks for your OK the same way a change after a web page does.

---

## [1.2.70] — 2026-09-22

### New features

- **Babs saves the primers she designs — when you ask.** "Design primers
  for CmR and save them as CmR-F and CmR-R" now puts both in your primer
  library, the first name on the primer at the gene's start whichever
  strand the gene is on. On the test bench she used to design them, stop,
  and say they were saved. Ask only for a design and nothing is filed: once
  she could save, the model started saving every pair it designed, so the
  save now runs only when your message asks for it.
- **Babs digests the open plasmid in one step.** "What fragments do I get
  with AatII and AccI?" returns the exact sizes; on the bench she added up
  cut positions herself and got them wrong.
- **Finding a feature also lists the enzymes that cut once inside it**, so
  "which enzymes cut once in AmpR?" is answered by the call that finds
  AmpR.
- **`digest` works on the open plasmid.** With no `sequence` it digests the
  loaded plasmid, with its own topology, instead of making the caller paste
  every base into the request — which, for a local model, meant minutes of
  typing and a chance to garble any of it.
- **`check-primer` takes the oligo as `sequence` too.** Asked for a
  primer's melting temperature, a local model sent it as `sequence` — which
  only ever meant the template — and the call failed for want of a primer.
  On its own, `sequence` is now the primer (the reply says so); alongside
  `primer` it is still the template.
- **Answers stream in the JSON reply mode too.** Models that use JSON
  replies (those without native tool calling) used to show nothing until
  the whole reply was written — on a CPU, a minute of spinner. The answer
  now appears as it's written, and the raw JSON never shows.
- **The Babs test bench has ten tasks**, adding a digest and
  design-then-save primers, and each task now starts from an empty primer
  library — the second model run used to find the first one's primers
  already saved and pass on them. On qwen2.5:7b the final build scores
  **10/10 with native tool calls and 10/10 with JSON replies**, about 15
  minutes each on a CPU-only laptop.

### Bug fixes

- **Babs says when a change you asked for never happened.** Ask for a
  change — save, add, rename, delete — and if none actually runs, the turn
  ends with "Nothing was changed this turn", whatever her answer claims. A
  small model will report a save it never attempted, and the existing
  warning only covered changes that were tried and failed. It is decided
  from what ran, not from her wording; a question ("how big is the
  insert?") doesn't set it off.
- **Babs no longer stops at "let's go ahead and check it".** A small model
  would sometimes end its turn by announcing the tool it was about to use —
  on the test bench, asked for a primer's melting temperature, it said it
  would run the primer check and stopped there. When a reply announces a
  named tool and ends, she is now asked once to actually make the call.
- **Babs's calls no longer fail on how a small model wraps them.** Asked
  a primer's Tm, the model put the primer beside the action's name instead
  of inside its arguments, so the call ran with nothing to check and had to
  be retried. Arguments are now picked up either way — for single calls and
  for multi-step batches alike.
- **`check-primer` no longer reads a label as bases.** It kept every letter
  that could be a base and dropped the rest, so "kanR-R: ACGT…" was checked
  as a primer starting KANRR — every letter of the label is also an IUPAC
  base code — with a melting temperature to match and no warning. A label, a second FASTA record or a letter that isn't a base is
  now refused with a message; a FASTA header, spacing, numbering and 5'/3'
  notation are still fine, and a FASTA template keeps its coordinates.
- **Babs's saves follow what you said, including "yes" and "don't".** A yes
  to her offer to save now saves (it used to be refused as a save nobody
  asked for), "design primers but don't save them" saves nothing, and she
  won't file a primer that the design check couldn't place where it was
  designed.
- **The "didn't go through" warning counts every failed change.** Two
  failed saves used to read as "1 change".
- **Without the Babs research engine installed, Babs no longer offers tools
  that can only fail.** Corpus recall, the curated reference tables and
  memory all run through the engine; where it's missing they used to sit in
  her tool list, and she'd call one and tell you to "clone the repository".
  They're now left out (with the instructions about them), which also makes
  every cold start faster. With the engine installed nothing changes.

---

## [1.2.69] — 2026-09-21

### New features

- **Babs works with any local model.** A model without native tool calling
  used to ignore its tools in Agent mode and just chat, so Babs never
  touched the app. She now asks Ollama what each model can do, and gives a
  model without tools a JSON reply format that Ollama enforces — so it can't
  invent a tool — while tool-capable models keep native tool calls.
  `/agentprotocol auto|native|json` pins either mode.
- **Three one-call plasmid tools, for Babs and the agent API.** *Plasmid
  overview* (every feature, and every enzyme that cuts the plasmid once with
  the feature each cut lands in), *find a feature by name* (exact
  coordinates, its sequence and — for a CDS — its protein; forgiving about
  case, spaces and Greek letters, so "lacZ alpha" finds "LacZ-α") and
  *amplify a feature* (PCR primers for a named feature, each checked to bind
  exactly where designed, across the origin and on either strand, and saying
  which primer carries the start codon of a reverse-strand gene). A small
  model used to chain several calls and copy coordinates between them — the
  step where it slipped. Endpoints: `plasmid-overview`, `find-feature`,
  `amplify-feature`.
- **A test bench for Babs.** `python scripts/babs_eval.py` runs eight
  everyday requests (find a gene, enzymes that cut once, a protein's first
  residues, primers, adding a feature, a primer's Tm, …) through the real
  agent against your local models and grades every answer, to compare
  models, protocols and prompt changes instead of guessing. It runs in a
  throwaway sandbox and can't touch your library or Babs's memory. Its
  first run on qwen2.5:7b scored 6/8 (native tool calls) and 5/8 (JSON);
  the fixes it drove — listed below — took both to **8/8 in about half the
  time**.
- **When Babs runs out of tool steps she says where she got to** — what she
  did, what she found and what's left — instead of stopping with "[reached
  the tool-call limit]".
- **Babs adds features the way you describe them.** "Add a feature at bases
  100 to 200" now lands on bases 100–200: a new add-feature tool takes
  positions as people say them and converts them itself (the model used to
  pass your numbers straight into a 0-based field and miss by one).
- **`check-primer` no longer needs a template.** It checks against the open
  plasmid by default, and with nothing open still gives the melting
  temperature and GC% — so "what's the Tm of this primer?" is one call, and
  Babs is told never to estimate a Tm herself (on the bench she once
  answered 80 °C for a 60 °C primer).
- **The plasmid overview groups the enzymes that cut once by the feature
  they cut in**, so "which enzymes cut once inside AmpR?" is a lookup
  instead of a filter over every cutter.

### Faster

- **Babs starts answering much sooner after you change the plasmid.** The
  open plasmid's description moved out of her instructions into the
  conversation, so the model reuses the prompt it has already read instead
  of re-reading all of it. Measured on a CPU-only laptop: **255 s → 14 s**
  before the first word after an edit.
- **The model stays loaded for 30 minutes between messages** (Ollama's
  default is 5), so a pause doesn't cost a multi-minute reload on machines
  without a GPU.

### Bug fixes

- **Babs could only see a fifth of what she can do.** Her list of SpliceCraft
  actions was cut off after the first 51 of 264 (alphabetically up to
  `delete-gel`), mid-line and with no sign anything was missing — which is
  why she once couldn't find the FPbase search. She now gets the complete
  list, plus a keyword search that also reads what each action does.
- **Long tool results no longer reach Babs cut in half.** A big result is
  shortened properly — lists keep their first items, long text is trimmed,
  and a note says what was left out and how to ask for the rest.
- **A tool call the model typed out as text now runs**, instead of ending
  the turn with raw JSON as Babs's answer.
- **Misspelled action names work or get a suggestion.** `get_sequence` runs
  `get-sequence`; a near miss gets "did you mean …".
- **Babs no longer gets stuck repeating the same call** until her step
  budget runs out.
- **Long tasks keep your original request.** When a turn outgrew the model's
  context window, Ollama silently dropped the start of the conversation —
  your question included. The oldest tool results are now set aside first.
- **Agent turns on a different model use that model's context window**
  (it was sized for your chat model), and Babs warns when a model's window
  is too small to run the agent at all.
- **Babs tells you when a change she tried didn't go through.** A small
  model will report success regardless — on the bench one said a feature
  had been "added and renamed" after the rename had failed. The turn now
  ends with a warning naming any change that failed and wasn't retried
  successfully.
- **`add-feature` and `update-feature` no longer ignore `name`.** A feature
  sent with `name` instead of `label` was saved without any name at all
  while the caller reported the name it asked for; `name` now works as a
  synonym.
- **Babs's instructions no longer contradict each other.** She was told
  "no document retrieval — answer from memory" even with tools and recalled
  papers in hand.
- **Running the test suite no longer overwrites your SpliceCraft log.** The
  tests wrote into your real log, and every run (including every release)
  pushed your actual history out of it.
- **A relative `XDG_DATA_HOME` no longer hides your library silently.** The
  updated platformdirs ignores a data path that isn't absolute (the XDG
  spec requires it), so a library kept under one — for example
  `~/.data` set in `/etc/environment`, where `~` is never expanded — would
  have looked empty. SpliceCraft now finds the old folder and tells you
  where it is, in the app and in the terminal. Nothing is moved.

### Hardening

- **Web content can't steer Babs into changing your data.** Anything she
  reads from the internet is handed to the model as data, never as
  instructions, and once a turn has read something online, changes to your
  data — including saving a memory — ask first even in hands-off (`auto`)
  mode. The prompt says why it's asking.
- **Dependencies refreshed**: primer3-py 2.3.1 (fixes out-of-bounds reads
  in primer melting-temperature calculations), pyhmmer 0.12.3 (fixes a
  crash), platformdirs 4.11, and current test and build tools. biopython
  stays on 1.86 because 1.87 and later ship no Intel-Mac wheel (the test
  suite passes on 1.88 too), and pyspellchecker stays on 0.8.0 for
  conda-forge.

---

## [1.2.68] — 2026-09-20

### Bug fixes

- **Heterogeneity no longer calls every nanopore run "mixed".** The verdict
  counted positions, and long-read data trips any count: measured against a
  simulated *single-clone* nanopore run it reported 1,347 differences, 78% of
  them inside homopolymers, and called the sample mixed. A verdict that always
  says "mixed" is worth exactly what one that always says "clean" is worth.
  Three changes fix it:
  - **Tell it the platform.** A new `platform` setting — nanopore, Illumina or
    Sanger — matches the noise floor to the instrument. Left unset, the reply
    now warns when the data carries the long-read signature and says what
    share of the calls led it to think so.
  - **Homopolymer indels are shown but don't vote.** Every sequencer miscalls
    the length of a run of identical bases. Those differences are still listed,
    tagged, and counted, but they no longer decide the verdict — with a warning
    whenever that happened, and a switch to turn it off if you're specifically
    hunting a frameshift inside a homopolymer tract. A *substitution* inside a
    run still counts; it isn't a run-length miscall.
  - **The verdict reads the shape of the data, not the number of differences.**
    A real sub-population is one clone, so its differences all sit at the same
    fraction and show up as a bump. Instrument noise spreads out and tails off.
    The reply now returns the distribution it judged, so you can check the call
    rather than take it on trust, and every difference says whether it counted
    and, if not, why.

  A genuinely mixed culture — a 30% escaper clone, or a 50/50 of two clones —
  still reads "mixed", which is the half that matters.

### Hardening

- **A difference dropped for being below the noise floor now says so.** That
  threshold fails in the direction that matters: wrongly calling a sample mixed
  costs you a re-screen, wrongly calling it clean lets an escaper through. A
  genuine 3% variant was being excluded silently when the platform wasn't
  declared; the reply now names the highest fraction it set aside and what to
  pass to keep it.
- **`homopolymer_filter: "false"` no longer means true.** Passing the word
  "false" as text — which shell-built JSON does constantly — silently switched
  the filter *on*, i.e. the exact opposite of the request, on the one setting
  that exists to stop a frameshift in a homopolymer being hidden. All the new
  true/false settings now accept the usual spellings and refuse anything
  ambiguous instead of guessing.
- The reported distribution can no longer contradict itself: it carries both
  the highest counted fraction and the highest observed one, and a peak is
  never reported as a fraction above 100%.

---

## [1.2.67] — 2026-09-19

### New features

- **Attach an agent while the app is open.** `splicecraft --agent --read-only`
  now connects to a data directory another SpliceCraft already has open,
  instead of refusing to start. Every read works — the library, collections,
  sequences, digests, simulations, alignments. Anything that would change data
  is refused with a clear message naming the process you'd need to quit. It
  publishes its connection details to a separate file, so it can't take over
  (or, on quit, delete) the main session's, and `splicecraft-cli` finds it with
  no extra flags. Attaching leaves every file on disk untouched, byte for byte.
  The old "another instance is already running" message now points at this.

- **Is this culture one thing?** Hand the API a FASTQ and it reports per-base
  allele fractions across all the reads — "this base is 10% T" — rather than
  the single answer a consensus gives. This is the difference between a clone
  that under-performs and a culture that has been taken over by escapers: a
  population carrying many different inactivating mutations, none of them
  dominant, averages back to wild type and reads as perfectly clean. Verdicts
  are `clonal`, `minor_variants` or `mixed`. Differences sitting in unreliable
  basecalls are excluded and counted separately, because at 1% every
  instrument's error floor looks like a sub-population.

- **What else transcribes this gene?** SpliceCraft now walks the whole circle
  from every promoter to every CDS and reports the ones that reach it, the
  terminators in between, and whether those actually stop anything. A plasmid
  has no ends, so checking the terminators *downstream* of a cassette — the
  natural thing to do — cannot see a read-through arriving from behind. It also
  separates "nothing is aimed at this gene" from "nothing the **host**
  polymerase can read reaches it", which is the difference between a cassette
  that is silent by design and one that is silent in the strain you actually
  transformed.

- **Promoter and terminator scanners.** A σ70 promoter scan (−35 / spacer /
  −10, with the predicted start site) and an intrinsic terminator scan (stem,
  loop, U-tract, folding energy), both wrap-aware and both reporting positions
  on the forward strand whichever strand the element is on. **One hairpin is
  one record** — overlapping registers of the same stem-loop are merged, so a
  single terminator can't be reported twenty times. The reporting thresholds
  were set by measuring: real promoters and terminators from the built-in
  preset catalogue on one side, random sequence on the other. The promoter
  score is for **ranking** candidates against each other, and says so; it is
  not a predicted transcription rate.

- **Codon analysis of an existing CDS.** The codon optimiser could only write;
  now it can read. Point it at a sequence or a saved plasmid's CDS and get GC,
  GC3, CAI, rare-codon load, runs of consecutive rare codons, the worst stretch
  in the gene, and the 5' end scored on its own (a slow start is normal, and
  averaging it in hides a genuinely slow body). The CAI comes from the same
  code the optimiser reports, so the two numbers are directly comparable.

- **Allele-specific primers.** `design-primers` gained an `allele_specific`
  mode that pins the primer's 3'-terminal base on a variant — which is what
  allele-specific PCR *is*. The existing modes slide to whatever window scores
  best and the site-directed designers anchor the other end, so neither could
  express it. It checks where else the primer's 3' end would anchor, including
  on other templates you name, and when the discriminating base is A or T it
  says there can be no GC clamp rather than just scoring the primer lower.

### Hardening

- **A basecaller's `N` is no longer counted as a mutation.** One ordinary read
  carrying a run of no-calls used to turn a clonal culture into "mixed" — it
  reported each unreadable base as a 10% sub-population. Long reads carry those
  runs routinely, so this affected almost any real dataset. They're now
  excluded and counted separately, and a genuine variant alongside them is
  still found.
- **Codon analysis now reads the real coding sequence.** A spliced CDS was read
  straight through its introns, so every codon after the first one was out of
  frame and the GC3, CAI and rare-codon figures were wrong for a gene you'd
  been told was measured. Exons are joined now, on either strand, and a
  `/codon_start` of 2 or 3 is honoured instead of silently shifting the frame.
  Both are stated in the results. A feature that merely crosses the origin is
  correctly *not* treated as spliced.
- **A terminator filter that can never match is refused rather than answered
  with "none found".** Asking for a stem longer than the scanner searches for
  returned zero terminators for every sequence, which reads as "this construct
  has none" instead of "that filter excluded everything".
- **Annotations pointing outside the molecule are flagged.** Transcription
  mapping wraps them onto the sequence to keep the circular arithmetic working;
  it now says it did, instead of quietly answering about a gene that isn't
  where you think it is.
- Read-heterogeneity runs are bounded by a reads × reference-length budget, so
  a large molecule with a deep read pile can't park a request for half an hour.
  When the budget applies, the response says so — a quietly shortened read set
  would change every fraction in the answer without explaining why.
- The promoter and terminator scans, the transcription map and the
  heterogeneity analysis are all rate-limited alongside the other heavy
  operations.

---

## [1.2.66] — 2026-09-17

### New features

- **CRISPR guide design.** A new **CRISPR** menu (`Alt+G`) scans the open
  plasmid for guide sites and ranks them. Pick SpCas9, SaCas9 or LbCas12a, and
  optionally a bp window to aim at one exon instead of the whole plasmid. Each
  guide shows its strand, predicted cut site and the things that actually matter
  — a `TTTT` that will stop Pol III mid-transcript, a GC window outside 40–70%,
  a homopolymer run, a spacer that folds back on itself. Pick one and **Cloning
  oligos** copies the annealed pair for a Type IIS guide vector (the 5' G is
  added only when the spacer doesn't already start with one, and it says which
  happened — that off-by-one is how the pair is usually got wrong). **Annotate on
  map** drops the protospacer onto the plasmid.
  Two things it deliberately won't do: there's no genome-wide off-target
  prediction, because that needs a genome index this program doesn't have —
  off-target search covers the plasmid in front of you and reports how many base
  pairs it looked at, so "none found" can't be mistaken for "specific". And
  there's no efficiency score, because a number that looked like a published
  on-target model and wasn't would be worse than flags you can check yourself.
- **Edit a residue and let the DNA follow** (`Alt+Shift+G`). Pick a CDS, a
  residue number and the new amino acid. The codon it resolves to is shown
  before anything changes — `CAT → TGG at 177, 178, 179` — because getting from
  "residue 143" to three base pairs runs through the strand, the reading-frame
  offset, any introns and the origin, and that's exactly where doing it by hand
  goes wrong. The codon comes from your active codon-usage table with the
  synonymous alternatives listed, so you can pick one that avoids a site you
  care about. Silent changes are labelled silent; introducing or removing a stop
  is called out. `Ctrl+Z` undoes it.
- **"Do the reads agree?"** — **Combine reads** in the Verification Report rolls
  up every read on a plasmid and asks, for each difference, how many reads that
  cover that base show it and how many looked and disagreed. Two reads agreeing
  is a mutation; one read showing it while another disagrees is almost always a
  miscall. It also reports what nobody read — a plasmid can score "100%
  identity" over the half that was sequenced, so the largest unread stretch is
  named outright.
- **Thermocycler programs.** After Run PCR in the Simulator, **Thermocycler
  program** turns the result into the block you type into the machine: annealing
  temperature from the primer Tms the simulation already measured, extension time
  from the product length at your polymerase's own rate (Q5, Phusion or Taq),
  and every number labelled with the rule behind it. With no Tm available it
  anneals at a conventional 55 °C and says so rather than presenting a guess as
  a calculation.
- **Oligo order sheets can be plates.** Alongside the generic and IDT-bulk
  layouts there's now a **plate** format — Plate / Well Position / Name /
  Sequence, filled row-major the way vendor templates expect, rolling onto a
  second plate past 96 oligos instead of quietly dropping the rest.

- **The lab notebook reads back.** It could hold everything and find nothing:
  the only way to locate an entry was to remember which one it was and scroll.
  Now a filter box above the entries list narrows the open project as you type
  — `#tag` filters by tag, and words compose with it, so `#gibson failed` is
  "Gibson-tagged entries that mention failure". It shows *3 of 41*, so a filter
  that hides everything reads as a filter rather than an empty notebook.
  `Ctrl+F` searches **every** project: the words must all appear, in the title,
  the tags or the body, and each hit shows which project it's in and the line
  that matched. Picking one opens it, switching project on the way if it lives
  somewhere else.
- **"What did I already write about this plasmid?"** Press `n` on any library
  row and you get the notebook entries that mention it. The notebook had been
  keeping that cross-reference up to date on every save since the projects
  refactor, and nothing had ever read it. It looks for the plasmid under both
  the id the **Plasmid ref** button writes and the name you'd type by hand,
  because finding half your notes is worse than finding none.
- **Protocol — stop retyping what the program already knows.** The new
  **Protocol** button pulls a plasmid's recorded build steps into the entry as
  a numbered list, from the same history the History viewer shows. It only
  writes steps that were actually recorded, and only tags an operation as
  `!golden-gate` or `!pcr` when that's unambiguous — a line claiming a ligation
  for what might have been a one-tube Golden Gate would be worse than one that
  just says what happened. Plasmid names become clickable `@refs` only when
  they really resolve in your library, so the inserted protocol never leaves a
  ref pointing at nothing. Transformation, miniprep and sequencing aren't in
  it: the program never saw them, and it says so rather than inventing them.
- **Steps** is the other half — for work not yet done. Pick the bench actions
  (space to toggle) and you get a heading per step carrying its tag, in the
  order a protocol actually reads: design, PCR, digest, ligate, transform.
  Headings and blank space only; it doesn't impose one lab's "Cells: / Plates:"
  form on your notes.
- **Copy** starts a new entry from one you already wrote. Attachments stay with
  the original — they live in that entry's own folder, so copying the
  references would have left two entries sharing images that either one could
  delete. The app tells you that happened instead of leaving you to find out.
- **Attachments are no longer images only.** A lab record accumulates more
  than gel photos: the `.ab1` the sequencing vendor sent, the plate-reader
  CSV, a supplier PDF. All of it now attaches to the entry — alongside
  GenBank, FASTA, FASTQ, `.dna`, spreadsheets and zips — with the same 10 MB
  per-file and 100 MB per-entry limits as before. Images still preview
  inline; everything else lists as a file, and inserting one into the body
  writes a plain link instead of an image tag (an image tag around a trace
  is a broken-image box in every viewer, including the export).
- **Export** (`Ctrl+E`) writes an entry, or a whole project, to a file.
  Markdown keeps your body exactly as you wrote it, so an exported entry pastes
  back into a new one with its `@`/`!`/`&` refs still working, and adds a
  header, a resolved reference list and the attachments around it. HTML is a
  standalone page — stylesheet inlined, images embedded, ready to print or
  send. If the images are too large to embed it links them locally **and says
  so**, rather than handing you a file that looks complete and arrives broken.

### Agent API

- **33 new endpoints, and every new feature above is reachable through the
  side-door.** CRISPR (`design-guides`, `score-guide`, `guide-offtargets`,
  `guide-cloning-oligos`, `list-cas-variants`), residue editing
  (`plan-residue-edit` previews without applying, `edit-residue` applies),
  read consensus (`read-consensus`), ordering (`export-primers` — the GUI could
  order oligos and the agent could not), and the bench (`pcr-program`,
  `list-polymerases`).
- **`verify-against-reads` accepts per-read quality.** Pass `read_quality`
  alongside `reads` and each read's differences are split into the ones it
  supports and the ones sitting in unreliable basecalls — the same check the
  Sanger tab does, now available without a GUI.
- **The notebook's read side, too.** `search-experiments` (words that must all
  appear, plus a tag filter, scoped to one project or across all of them),
  `experiment-backlinks` (which entries reference a plasmid, action or gel),
  `get-plasmid-protocol` (a plasmid's recorded build steps, structured and as
  paste-ready markdown), `experiment-step-template`,
  `list-experiment-actions`, `export-experiment` (returns the document text so
  you choose where it goes) and `duplicate-experiment`. Search results carry
  the matching line and which field hit, but not the body itself — fetch that
  with `get-experiment` when you want it.

- **Sanger traces: "is that mismatch real?"** Drop an `.ab1` on the Sequencing
  screen and the new **Check against canvas** button compares it against the
  plasmid you have open — and answers using the read's own per-base quality
  scores, not just the alignment. Both ends of every Sanger read are unreliable
  (the chemistry runs out), so a difference there is the instrument guessing
  rather than a change in your DNA. Instead of a flat "37 mismatches" you get
  *"2 real changes, 35 in unreliable basecalls"*, which is the number you'd
  actually act on. Previously a perfectly good clone could be graded
  ✗ divergent because of noise at the edge of a trace.
- **The Verification Report has a "Real" column.** Alongside the raw SNP and
  indel counts it now shows how many of them the read actually stands behind
  (`2 (+35 noise)`). A read that carried no quality scores — an older
  instrument, or a consensus FASTA — shows a dash rather than a verdict, because
  "unknown" and "zero" are different answers. A trace that failed outright says
  so instead of reporting a clean result over nothing.
- **Settings → Sequencing → Min basecall quality.** The threshold that divides
  a real difference from trace noise, defaulting to Phred 20 (one wrong base in
  a hundred — the standard Sanger cutoff). Set it to 0 to trust every base
  equally and see every mismatch as real. Also readable and settable through the
  agent API.

---

## [1.2.65] — 2026-09-17

### Bug fixes

- **A `.dna` file you opened could not be exported as GenBank.** Every
  SnapGene-style `.dna` file that had a coding sequence in it — so, in
  practice, all of them — failed "Export GenBank" with an opaque "did not
  survive the round-trip" and wrote no file. The export itself had always been
  correct; the safety check that compares the file against the record was
  comparing a number against the text form of the same number and calling it a
  difference. Opening a `.dna` and saving it as `.gb` now just works.
- **Protein records could not be exported as GenBank either.** Anything
  fetched as a protein, or any `.gp` file from NCBI, was refused by the same
  check — a protein file has no strand column at all, and the exporter was
  insisting on the one it uses for DNA. Protein export now works, and the
  `aa` units and layout match what NCBI publishes.
- **The DBSOURCE line in an exported protein record was written on one
  enormous line.** Real protein records list every cross-reference there;
  for haemoglobin that is over fifteen thousand characters, where NCBI wraps
  the same content across 252 lines. It now wraps the way NCBI does, and the
  content is unchanged.
- **A plasmid with no annotations exported a `.dna` file that other software
  could not open.** If the only feature was the whole-sequence `source` row —
  which is the case for a bare NCBI plasmid record like pUC19 — the file
  carried an empty feature table that made common third-party readers fail
  before they reached the sequence. The empty table is simply left out now,
  which is what a real featureless file does.
- **Exporting to GFF3 and importing it back lost the organism.** The organism,
  molecule type, strain and taxonomy cross-reference ride on the file's
  whole-sequence row on the way out, exactly as NCBI writes them, and the
  importer was discarding that row. They come back now. Applying a GFF3 as an
  overlay onto a plasmid you already have open is unchanged — it still does not
  add a whole-sequence feature.
- **Handing a protein FASTA to an import that wants DNA said the wrong thing.**
  The error read "Non-IUPAC characters in sequence: EFLPQ"; it now says it
  looks like a protein sequence and asks for the nucleotide one.

### Hardening

- Every format SpliceCraft writes was re-checked against software that did not
  come from this project: an independent GFF3 parser, an independent SnapGene
  `.dna` reader, and a newer Biopython than the one bundled. The `.dna` writer
  is now confirmed to place every feature at the same coordinates a third-party
  reader sees, including features that wrap the origin.
- Twenty-seven files written by other tools — NCBI nucleotide and protein
  records, European Nucleotide Archive files, a 4.6-million-base genome with
  9,285 features — were read in and compared against an independent parser.
  Sequence, topology, every feature coordinate and every qualifier match.

---

## [1.2.64] — 2026-09-17

### Bug fixes

- **Exported GenBank files no longer put a whole protein on one line.** Any
  plasmid with a coding sequence that carries a translation — which is almost
  everything you fetch from NCBI — was written out with the entire amino-acid
  string as a single unbroken line, up to seven thousand characters wide. It
  looked wrong in a text editor and would trip up stricter readers. Protein
  translations now wrap at 80 columns exactly the way NCBI wraps them, with no
  change to the sequence. This affected saved library entries too, so entries
  rewrite themselves the next time you save.
- **A plasmid whose name was longer than about 23 characters broke the LOCUS
  line.** The name and the length share one fixed-width field, so a long name
  pushed the topology, division and date out of position — a program reading
  those by column got nonsense, and some would refuse the file. Long names are
  now trimmed to what the line can hold, and the full name is still carried in
  the file (and restored on re-import) through the `SpliceCraft-name:` comment.
- **A feature note with a line break in it made "Export GenBank" fail.** Typing
  Enter inside a note — an ordinary multi-paragraph lab note — produced
  "did not survive the round-trip" and no file at all. It exports fine now, and
  when the check does fire it names the qualifier that changed instead of
  saying only that "something" did.
- **A feature with no strand set could not be exported at all.** The export
  refused the whole plasmid and told you to go and set a strand by hand, even
  though such a feature round-trips perfectly as arrowless.
- **A circular plasmid could be exported as linear.** Files written by ApE,
  older SnapGene versions, or edited by hand often put `circular` a column or
  two off where the strict layout expects it. SpliceCraft drew them circular
  but wrote them out linear. The topology is now read from the LOCUS line
  itself and survives the round trip.
- **Opening a `.gb` file gave a slightly different plasmid than loading the
  same record from your library.** Features drawn without an arrow came back
  pointing forwards, and a long primer sequence came back with a phantom gap in
  it. Both paths now agree.
- **EMBL export could produce a file nothing could open.** A feature note with
  a line break in it wrote a broken record, arrowless features silently flipped
  to forward, and the ID line shipped with two of its seven fields blank. EMBL
  export is now round-trip verified before the file is written, the same way
  GenBank export always has been.
- **GFF3 export was dropping annotation.** A feature with more than one extra
  qualifier — nearly every real coding sequence — repeated the `Note` tag,
  which the format forbids; readers keep one and discard the rest. It is now
  one properly escaped `Note` per feature, a comma inside a note no longer
  splits it into two notes on re-import, and a feature that crosses the origin
  keeps its two arcs the right way round (they used to come back swapped, which
  for a coding sequence means a different protein). Split coding sequences get
  the correct reading frame on each row, and the source feature's organism and
  molecule type are carried through instead of being dropped.
- **FASTA export could corrupt the sequence.** A plasmid name containing a line
  break ended the header early and pushed the rest of the name into the bases.
  Names are cleaned now, the sequence wraps at 60 columns like every other
  tool's FASTA, and the header uses the name you gave the plasmid rather than
  the underscored GenBank identifier.
- **Renaming a plasmid did not update the name stored inside its file.** An
  entry renamed after it was first saved kept the original name in its comment
  block, so exporting it — or re-importing that export — brought the old name
  back.
- **Primer order CSVs written on Windows had a blank row between every primer.**

### Hardening

- **Every text format is now checked against its published specification.**
  GenBank, EMBL, GFF3 and CSV output is validated against the NCBI and INSDC
  definitions, the ENA flat-file spec, GFF3 1.26 and RFC 4180 by checkers
  written from those documents rather than from the code that writes the files.
  Ten real NCBI records and 2,500 generated ones now export with no violations
  and are byte-identical when exported a second time.
- **Files are 7-bit ASCII on the way out.** A degree sign, a Greek letter or a
  registered-trademark symbol in a note — all of which arrive from imported
  `.dna` files — is transliterated when written to GenBank or EMBL, which those
  formats require and which also keeps the line width honest. Your library
  keeps exactly what you typed; only the exported file is converted.
- **Files open that used to fail.** A UTF-8 byte-order mark (what Windows
  editors add when they "save as UTF-8"), a Latin-1 encoded author name, and
  old Mac line endings now load instead of erroring. Anything the parser had to
  guess at is written to the log rather than passing silently — a file with
  tabs in its feature table used to import with a junk feature and no warning.
- **Line endings no longer depend on which machine wrote the file.** GenBank,
  EMBL, GFF3 and FASTA exports use LF everywhere, so the same plasmid exported
  on Windows and on Linux produces identical bytes.
- Feature keys and qualifier names are held to the length and character limits
  the format defines; an over-long key used to run into the location column and
  make the line unreadable.
- Exporting a record with an unknown feature boundary (`?` in a location) no
  longer crashes with an internal error.

---

## [1.2.63] — 2026-09-16

### New features

- **116 built-in feature presets, ready to annotate with.** The Feature
  Library has a new **Presets** button (or press `p`) opening a catalogue of
  the elements that turn up in nearly every plasmid: ten resistance markers,
  eight origins of replication, promoters for bacteria, mammalian cells,
  yeast and plants, terminators and polyA signals, reporters including EGFP,
  mCherry and firefly luciferase, the His / FLAG / HA / Myc / V5 / Strep
  tags, TEV and thrombin sites, 2A peptides, and loxP, FRT, attR and attB.
  Search by name, type, description or common alias — typing "ni-nta" finds
  the His tag — filter by category, tick as many as you like and copy them
  into your own library, where they become ordinary entries you can rename,
  recolour and edit. Nothing is written to your data directory until you
  choose to import, and your own entry always replaces a preset of the same
  name and type rather than sitting next to it.

  Every sequence came out of a public GenBank record rather than being typed
  from memory. Around 400 annotated vector records were indexed, and each
  preset keeps the variant that the largest number of independent
  submissions agree on byte-for-byte; the entry tells you the accession and
  how many records carry it. Coding entries were checked for a genuine
  reading frame. Three candidates were rejected or corrected during
  curation, including a tdTomato whose public annotation silently ran
  through a V5 tag, and an aadA gene that several records label "kanamycin
  resistance" when it actually confers streptomycin and spectinomycin
  resistance and no kanamycin resistance at all.

- **Presets are in the Synthesis composer too.** The DNA tab's feature panel
  now lists your own snippets and the preset catalogue side by side, with a
  `pre` marker on the shipped rows. **Insert** splices a preset's bases at
  the cursor and annotates them in one step, carrying the GenBank accession
  into the feature's note so a construct records where each element came
  from. **Edit** on a preset saves an editable copy into your library and
  leaves the catalogue alone.

- **Paste a vector, get a map.** `New plasmid`'s **Annotate from library**
  now also matches the preset catalogue, so an unknown sequence comes back
  with its marker, origin, promoters and polylinker already drawn, on both
  strands and across the origin. Matching is exact, so a vector carrying an
  allelic variant of an element will not match it — that is what **Annotate
  via BLAST** is for.

- **Annotate a plasmid you already have.** `File → Annotate from library +
  presets` matches the loaded plasmid against your snippets and the whole
  catalogue, on both strands and across the origin, and shows you every
  proposed feature before anything lands. One `Ctrl+Z` takes them all back.
  Elements the plasmid already carries under the same name and coordinates
  are not offered again, so re-running it changes nothing.

- **Four agent endpoints** — `list-feature-presets`, `get-feature-preset`,
  `import-feature-preset` and `annotate-from-presets`. An import that names
  an unknown preset is refused outright rather than half-applied, and
  annotating is a dry run unless you pass `apply`.

### Bug fixes

- **Annotating a circular sequence drew every feature twice.** The scan
  extends the sequence past its own end so a feature crossing the origin is
  found in one piece, but a match found entirely inside that extension was
  reported a second time, with an end coordinate one full turn too large.
  On a pUC19-sized plasmid that meant twelve annotations where seven were
  real. The extra copies are gone and genuine origin-spanning features are
  unaffected.

- **Two library entries with the same sequence stacked two bands on one
  element.** If you imported a feature and renamed it, or kept the same
  sequence under two names, both were drawn over the same stretch of DNA.
  A stretch is now claimed once, and your own entry wins over a preset.

- **One damaged row in your feature library no longer hides the rest.** If
  `features.json` had been hand-edited or recovered in a damaged state, a row
  whose name was not plain text could stop the Synthesis feature panel and the
  whole annotate-from-presets scan from working at all. The bad row now costs
  you that row; everything else still loads, and the row stays visible so you
  can repair it.

### Hardening

- **Annotating a sequence made of tandem repeats is capped and says so.** A
  construct built from hundreds of copies of one short element used to offer
  every match at once, which is more than anyone can review and more features
  than one undo should carry. You now see the first 500 with a clear note of
  how many were found.

- **Importing the same preset twice counts once.** Asking for a preset by two
  spellings reported two imports for one new entry.

- **Asking for both a single preset and a list is refused** rather than
  quietly honouring one of them.

---

## [1.2.62] — 2026-09-15

### Bug fixes

- **Predict Transcript still spliced out other genes' introns.** An `intron`
  feature annotated on the opposite strand belongs to a gene transcribed the
  other way and is not in your message, but it was removed from the transcript
  anyway — returning a shorter mature mRNA and a different protein while
  reporting success. This was listed as fixed in 1.2.61; the change did not
  actually make it into that release. It now does, and an intron skipped for
  this reason is named in the warnings.

  A 5'UTR intron is deliberately still spliced: it sits outside the coding
  sequence by definition, and the intronic upstream ATGs it removes are the
  reason this feature exists.

---

## [1.2.61] — 2026-09-15

A full adversarial audit of the whole codebase — twelve parallel read-only
reviews, every finding re-derived against an independent reference (Biopython,
a brute-force re-implementation, or hand arithmetic) before anything was
changed. 52 real defects fixed. No new features; this release is entirely
correctness and robustness.

### Bug fixes — your data

- **Long feature names were being quietly rewritten every time you saved.** A
  name of 51 characters or more with no spaces in it came back with a space
  jammed inside: `Construct_optimized_for_expression_v2_final_long_name`
  reloaded as `..._final_long_na me`. Because every plasmid is stored as
  GenBank text, this fired on ordinary saves and on every load, and it also
  made GenBank export refuse those plasmids outright.
- **A save that reached the library but not its collection was thrown away at
  the next launch.** The collection is the source of truth at startup, so a
  disk-full or permission error on the collection write left you with one
  error toast, the plasmid apparently saved, and the entry silently gone the
  next time you opened SpliceCraft. The two files are now tracked as
  disagreeing: the newer library file is kept, and a warning names the
  collection that is behind.
- **Master Delete never deleted a single log file.** Rotated logs carry your
  plasmid, project, gel and synthesis names, so a wipe that promises to leave
  nothing behind left those behind. They are removed now.
- **Backup retention was deleting your newest backups.** Once a file was saved
  more than nine times inside one second, the tenth, eleventh and twelfth
  rotations sorted as older than the second, so housekeeping kept the ten
  oldest and recovery restored a stale one.
- **A plasmid library file with a missing field crashed SpliceCraft at
  startup**, which put the whole library out of reach. Hand-repaired and
  third-party-written library files now load.
- **A file saved with a byte-order mark read as empty.**

### Bug fixes — biology

- **Open reading frames were being invented on circular plasmids.** Every
  frame began by assuming a stop codon sat just before position 1, so a gene
  crossing the origin was reported twice: once correctly, and once as a
  shorter phantom nested inside it. Which one you saw, and how long it looked,
  depended on where the origin happened to sit — so re-origining a plasmid
  changed its ORF list. A frame with no stop anywhere now reports its
  full-lap reading frame instead of reporting nothing at all.
- **A spliced gene on a linear record was translated with its exons in the
  wrong order.** The two-part location that means "wraps the origin" on a
  circle means "two exons" on a linear molecule, and it was read as a wrap
  either way, giving a cyclically rotated protein.
- **Predict Transcript spliced out other genes' introns**, including introns
  annotated on the opposite strand, producing a shorter message and a
  different protein while still reporting success.
- **Exporting to `.dna` and reading it back swapped the exons of every
  minus-strand spliced gene**, and did the same to features crossing the
  origin.
- **Reverse-orientation clones reported every rebuilt restriction site as
  destroyed.** Flipping the insert flips its annotations to the other strand,
  and the two halves of one rebuilt site could then never be matched back up.
- **A whole-molecule annotation vanished from a digest fragment** that crossed
  the origin, and from the sequence panel as soon as you rotated the view.
- **Editing over the end of a feature grafted the new bases onto it.**
  Replacing a stretch that started inside a feature and ran past its end left
  the feature claiming the inserted sequence as its own.
- **Inserting at position 1, or at the very end, reversed the halves of a
  feature that crosses the origin.** SpliceCraft's own display hid it; the
  damage showed up in GenBank export, in translation, and in every other tool.
- **Restriction sites at the very ends of a linear molecule were reported as
  cutting**, with the enzyme's overhang attached to the wrong end.
- **Deleting or renaming an annotation could hit a different one.** A feature
  SpliceCraft could not draw was skipped by the map but still counted by the
  delete and edit handlers, shifting every index after it.
- **A GenBank file containing a `?` in a feature location crashed the load.**

### Bug fixes — design tools

- **The codon-table importer inverted your host's codon preference.** A
  frequency-per-thousand table — the format the public codon-usage
  databases hand you —
  mixes values like `15.3` and `25.0` in one amino-acid family, and the two
  were scaled 1000 apart, making the commonest codon look like the rarest.
- **Codon adaptation index read too high**, because single-codon amino acids
  were counted, and a gene built entirely from codons your host never uses
  scored a perfect 1.0.
- **A restriction site at the very end of a designed gene was reported as
  impossible to remove** when a plain synonymous swap was available. A leftover
  Type IIS site at the C-terminus is exactly what kills a Golden Gate reaction.
- **The GC-window pass never converged.** It traded the same two codons back
  and forth until it ran out of budget: a 1500-codon gene took 1501 swaps and
  2.7 seconds and still came out of band. It now settles in 233 swaps and 0.13
  seconds.
- **The PCR simulator found nothing for a pair where only one primer carries a
  tail** — a tailed cloning primer against a stock sequencing primer, the
  commonest geometry there is — while Primer Check found the product. It also
  reported the full length for a product crossing the origin while carrying a
  sequence 20 bases short.
- **Gibson refused any homology arm longer than 200 bp** with "no overlap".
- **Restriction cloning refused every enzyme whose recognition site contains
  an ambiguous base** — SfiI, BstXI, DraIII, BglI — blaming your sequence.
- **A junction reported as re-cuttable when the site sat beside it**, not
  across it.
- **A mutation at codon 1 produced a design whose product is the wild type.**

### Bug fixes — everything else

- **The Babs chat tab crashed on ordinary answers.** Text containing a
  backslash before bold markup destroyed the formatting, and once such an
  answer was in the transcript the tab threw again every time you opened it.
- **A generated robot protocol could point two different labware at one deck
  slot** when their names differed only by a full-width character, which on
  hardware means aspirating from the wrong plate with no error anywhere.
  Protocols are now checked for validity before they can be uploaded.
- **Exported map images drew a direction arrow on features that have no
  direction**, and drew a minus-strand origin-crossing feature as a full
  circle.
- **A lab-notebook reference at the end of a sentence stored the full stop**,
  so `@pUC19.` linked to nothing.
- **An identity of 100% was shown for an alignment that had none to compute.**

### Hardening

- The agent API no longer answers an origin-wrap request on a linear record
  with bases that are not contiguous on that molecule; it no longer silently
  truncates a fractional coordinate or reads `true` as 1; a NUL byte and a
  negative content-length now produce a clear refusal instead of a server
  error or a request quietly running with default settings.
- `find-orfs` responses carry `has_stop`, so a caller can tell a stop-free
  reading frame from a normal one.
- The command-line client accepts `--strand 2`, which the API has always
  supported.
- A document prefixed with a byte-order mark can no longer skip the XML entity
  guard, and deeply nested JSON from a remote server is caught rather than
  escaping as a stack overflow.
- Loading a corrupt data file no longer repairs it on disk from a process that
  has not opted in to data-dir writes.
- Plasmid names are stripped of the same text-direction override characters
  feature labels already were.

---

## [1.2.60] — 2026-09-14

### New features

- **The Constructor now tells you when your vector can close without the
  insert.** Cut a backbone with one enzyme, with two blunt cutters, or with a
  pair that leaves the same sticky ends — SalI and XhoI both leave TCGA — and
  the empty backbone re-circularises on its own. It transforms more easily
  than your intended clone, and it is where most empty colonies come from.
  Simulate now says so in its own block, in red when it matters, and tells
  you to dephosphorylate the vector or pick enzymes with different overhangs.
  It also says whether a diagnostic digest would even spot an empty colony:
  cutting with SalI and XhoI leaves a joint neither enzyme recognises, so an
  empty vector stays stubbornly uncut, while a single-enzyme clone rebuilds
  its own site and linearises. The ligation diagram carries a matching
  "backbone re-closes without insert" badge before you even press Simulate.
- **It also names the other clones the same tube makes.** Two copies of the
  insert going in head-to-tail or head-to-head, a shorter chain of fragments
  closing without the rest, an insert flipping in place, two neighbours
  trading order — each is reported with what to do about it. Multi-fragment
  lanes are checked as every ordered subset, so the classic failure where the
  middle piece drops out and the outer two meet is caught by name.
- **When nothing can go wrong, it says that too.** A clean reaction gets a
  green "No self-ligation route" line naming which ends don't match, so an
  empty warning list never has to be read as "not checked".
- **A plasmid whose insert went in backwards is now recognised as exactly
  that.** Aligning a sequencing read against such a construct used to grade it
  "divergent" — the same verdict an unrelated plasmid gets — because comparing
  a flipped region forwards looks like random sequence. SpliceCraft now
  re-checks the poorly-matching stretches against the reverse complement, and
  when they match, marks them: a magenta band on the map, a new "inverted"
  grade in the Verification Report, the exact span and its identity in the
  alignment view, and a warning in the toast. Works from a 60 bp flip up to
  half the molecule, through a rotated origin, with mismatches inside the
  flipped region, and when the flipped piece changed length — including a
  flip that runs across the plasmid's origin, where the two halves land at
  opposite ends of the comparison. A palindrome, a homopolymer run, a noisy
  read and a plain deletion are all left alone.
- **A read that aligns as the reverse complement now says so.** That was
  already detected internally and never shown.
- **Bulk auto-align flags the backwards ones.** Screening a plate of
  candidate clones, the Note column now reads "800 bp inverted" for the ones
  that went in the wrong way round. In the identity and mismatch columns a
  flip looks like nothing but a bad read.

### Agent API

- `simulate-traditional-cloning` and `traditional-clone` return a
  `self_ligation` report per product: whether the empty vector closes, how big
  it would be, whether a diagnostic digest can see it, plus double-insert,
  partial-assembly and orientation risks with severities and advice.
- `verify-against-reads` gained a third verdict, `inverted`, for reads that
  fail only because part of the construct is backwards — a different next step
  from a build that simply failed. Each read carries `inversions` and
  `inverted_bp`; the summary carries `n_inverted`.
- `multi-align` rows and `diff-plasmid` results carry `inverted_segments`.

---

## [1.2.59] — 2026-09-13

### Bug fixes

- **A linear fragment wouldn't clone: "need exactly 2 fragments; got 3".**
  Putting a stored fragment into the Constructor's Traditional tab and
  cutting it with a pair of enzymes — SalI and XhoI, say — was refused
  outright, in the donor picker and again on Simulate. Cutting a linear
  piece of DNA at both ends gives three pieces, not two: your insert, plus
  the two little off-cut ends you'd throw away on a gel. SpliceCraft was
  counting the pieces and expecting the two that only a circular plasmid can
  give. It now does what you'd do at the bench and keeps the piece that was
  cut at both ends. The two cases that really are a problem now say what's
  wrong instead of quoting a number: cutting a linear fragment only once
  leaves nothing with two cut ends, and an enzyme whose site sits inside
  your insert would cut the insert in two. The same fix reaches the
  Golden Braid and MoClo tabs, where a linear part source had been quietly
  failing to resolve with no visible reason.
- **The donor picker offered a piece that can't be ligated.** For a linear
  source it now shows the one usable piece with its size, greys out the
  second slot and says how many off-cuts were discarded, and the lane's
  Frag column reads "—" because there's nothing to choose.
- **Choosing the smaller half as your backbone was silently ignored.**
  Picking fragment A in the backbone editor was thrown away on the way to
  Simulate and replaced with the automatic guess, which prefers the larger
  half. The override exists for exactly the case where the larger half is
  the wrong one, so the saved plasmid could differ from the one shown on
  screen.
- **A plasmid whose topology was written "Circular" was cloned as if it
  were a linear piece of DNA.** The Constructor compared the word exactly,
  where the rest of the app ignores capitalisation, so a plasmid spelled any
  way but all-lowercase had its origin-spanning half split into two
  unusable pieces. All five places that ask now read topology the same way.
  A record that doesn't say whether it's circular still asks you to sort it
  out rather than guessing — the map draws it as a circle, so quietly
  treating it as linear would contradict what you're looking at.

### Hardening

- The search box's debounce test no longer depends on wall-clock timing, so
  a busy machine can't fail a release over it.

---

## [1.2.58] — 2026-09-12

### Bug fixes

- **A cloning site the ligation puts back together was labelled
  "disrupted".** Cutting with EcoRI and KpnI and ligating rebuilds both
  sites — that's the whole point of a directional clone. But the cut falls
  inside the annotated site, so the vector contributed the `G` and the
  insert the `AATTC`, and the product's map showed two adjacent broken
  halves that together spell `GAATTC`, at a site the enzyme still cuts. An
  "is my cloning site intact" check read that as destroyed. A site the
  ligation regenerates is now one whole feature again. A feature the
  cloning genuinely broke is still marked disrupted — including the classic
  lacZ knockout, where the halves end up nowhere near each other.
- **The ligation overhang was labelled with the wrong four bases.** Each
  junction gets a small light-blue feature naming the sticky overhang that
  annealed there. It was measured as a fixed window either side of the join,
  which is only correct for an enzyme that cuts dead centre. EcoRI's `AATT`
  came out labelled `TGAA` and KpnI's `GTAC` came out `ACCG` — both two
  bases off, and both naming a sequence that isn't the overhang. The span
  now follows the enzyme's own geometry, so the label always names the
  bases it sits on. A blunt-cutting enzyme leaves no overhang and no longer
  gets a feature for one.
- **A junction cut by two interchangeable enzymes was reported as
  uncuttable.** When two enzymes cut the identical position — EcoRI and
  EcoRI-HF, or DpnII/Sau3AI/MboI — SpliceCraft records the single cut under
  both names. The junction check then couldn't find "EcoRI/EcoRI-HF" in its
  enzyme list and concluded that no parent enzyme could re-cut the joint, on
  a junction EcoRI cuts perfectly well.
- **Exporting GenBank failed on a feature with no arrow.** An arrowless or
  double-stranded feature was stored internally in a way GenBank cannot
  write back identically, so the export refused the file to avoid losing
  the arrow setting — while saving the same plasmid to the library worked
  fine. Saving and reloading was the accidental workaround. Both arrow
  types now store the form that round-trips, so the export just works.
  A double-stranded feature also used to come back forward-facing after a
  save and reload.
- **Ligation overhangs on a saved clone pointed forward.** The little
  overhang features are meant to be arrowless. On every saved
  restriction-cloning and Gibson product they were being written as
  forward-pointing instead.
- **The scripting API refused colours it had just handed out.** Reading a
  feature drawn in the app gave back a terminal palette colour such as
  `color(160)`, and writing that same value to another plasmid was rejected
  as invalid — so copying features between records worked for some and
  failed for others in the same pass. The writer now takes either form.
- **Transferring annotations duplicated every restriction site.** A
  palindromic feature reads the same on both strands, so the search found
  it twice and proposed the same span twice with opposite arrows.
- **Reverse-orientation clones put every carried annotation on the wrong
  bases.** Cutting with a single enzyme leaves both ends of the insert the
  same shape, and in that case the reverse-orientation product shifted
  every feature it carried by four bases. The labels kept their length, so
  nothing looked wrong. Mixed two-enzyme clones were unaffected, which is
  why this went unnoticed. Found by fuzzing the simulator against the
  actual bases under each annotation.
- **A feature broken by the cloning could still read as whole.** A site
  straddling the plasmid's start position whose other half left with the
  discarded fragment came through labelled as an intact site while covering
  only part of it. Anything measurably shorter than it was in the parent is
  now marked as disrupted.
- **Carrying annotations onto a clone turned arrowless features forward.**
  Arrowless and double-stranded parent features arrived on the product as
  plain forward arrows. Both now survive intact.

### New features

- **Golden Gate products can keep their parts' annotations.** A one-pot
  Type IIS assembly saved a correct sequence with no features at all, and
  there was no good way to add them afterwards. Name each part and the
  destination vector and the assembly now carries their own annotations
  onto the product, mapped through the same simulated digest and ligation
  that builds the sequence. The dry run shows the same map before you save.
- **Cloning can source annotations from any collection.** Carrying a
  vector's and insert's features onto a clone only looked in the active
  collection, so two parents filed apart meant creating a temporary
  collection, copying both in, cloning, moving the product out and deleting
  the staging collection. Both names are now found wherever they live, with
  `vector_collection` / `insert_collection` to disambiguate.
- **Annotation transfer says what it skipped.** The default 30 bp minimum
  match length silently drops promoters, operators, RBSs, overhangs and
  restriction sites before searching, so a low transfer count looked like a
  mismatch when it was the threshold. The response now reports how many
  features were considered, how many fell below the minimum, and how many
  simply weren't found.

### Hardening

- A clone that can only carry half its annotations still reports success,
  which is the right default — but the per-side outcome is now a top-level
  field instead of a note buried in a warnings list, and a new strict
  option turns a skipped side into an outright error.

---

## [1.2.57] — 2026-08-30

### Bug fixes

- **Enzymes sold under another name couldn't be found.** The same restriction
  enzyme is sold under different names by different suppliers — **Eco31I** is
  **BsaI**, **LguI** is **SapI**, **AarI** is **PaqCI**, **BveI** is
  **BspMI**, **TspMI** is **XmaI** — and asking for one SpliceCraft didn't
  list came back as an unrecognised name, on an enzyme it knows perfectly
  well. Thirty-nine of the names people actually order now resolve, and your
  sites come back labelled with the name you asked for. Where two enzymes
  read the same bases but cut in *different* places they stay separate, since
  they leave different ends: **Acc65I** (`G^GTACC`) has been added alongside
  KpnI as its own enzyme rather than treated as another word for it.
- **Two enzymes that cut the same site differently reported as one.** XmaI
  and SmaI both recognise `CCCGGG` but cut it in different places — one
  leaves a sticky end, the other is blunt. The plasmid map deliberately draws
  a single bar there so sites don't stack up, and the scripting API was
  reading its answer off that drawing, so asking about both returned only
  one. Now it reports both, with each enzyme's real cut position. Same for
  Acc65I/KpnI, ApaI/PspOMI, NheI/BmtI, KasI/NarI, AatII/ZraI and
  SacI/Eco53kI. The map is unchanged.
- **Golden Gate simulation blamed the parts for a problem with the vector.**
  If the destination plasmid carried a stray site for the assembly enzyme it
  got cut into more than two pieces, which is fine — a real one-pot reaction
  puts all of them back around the inserts — but the simulator assumed the
  backbone was a single piece and reported "the overhangs don't chain, check
  that adjacent parts share a 4 nt overhang". The parts were never the
  problem. Multi-piece backbones now assemble, and when a reaction genuinely
  can't close, the message shows its working: how many times the vector was
  cut and where, and every fragment's two ends, so the one with no partner is
  visible. If more than one arrangement could form, you're told rather than
  handed one of them — and if many fragments share an overhang, the search is
  cut off with an honest "unknown" rather than grinding through an
  astronomical number of orderings or claiming the design can't be built.
- **Primer hairpin and self-dimer energies were a thousand times too large.**
  They came back as `-738` and `-4993` where an oligo's real values are
  single digits — reported in calories where the whole field, and every rule
  of thumb you'd compare them against, uses kilocalories. They're now in
  kcal/mol, each result says so, and the figure quoted for a primer pair is
  the worse of the two rather than the better one. If the calculation can't
  run at all you get a blank and a warning instead of a zero, which used to
  read as a perfect score.
- **Site cures could stretch a run of identical bases.** Removing a
  restriction site sometimes has two equally silent single-base fixes, and
  the one SpliceCraft picked could butt onto an existing run — curing
  `GGAAAAA GAAGAC` produced `GGAAAAAAAAGAC`, eight A's in a row, where the
  other choice left the longest run at five. Long runs are hard to synthesise
  and hard to sequence, and when the site sits in a repeated element (a
  tandem 2×35S enhancer, say) the same bad choice lands once per copy. Cures
  now prefer the option that doesn't lengthen a run, ranked above the
  codon-usage preference. Every plan reports `max_homopolymer_run`, and if no
  silent alternative avoided lengthening one, it says so instead of leaving
  you to check.
- **A misspelt enzyme made `scrub-plasmid` report a clean plasmid.** Names it
  didn't recognise were quietly skipped, so a typo (or an enzyme entered in
  the wrong capitalisation, or under a supplier's name) scrubbed nothing and
  reported success with no sites removed — which reads as "already clean" on
  a plasmid that isn't. Unrecognised names are now a clear error, and
  `bsai` / `Eco31I` work like `BsaI`.
- **A feature crossing the start of the plasmid came out of a clone in two
  pieces.** Carrying annotations through a restriction clone splits every
  origin-crossing feature in half while the plasmid is cut open — necessary —
  but nothing put them back together afterwards. A T-DNA border or marker
  nowhere near the cloning site arrived as two adjacent features with the
  same name, which reads as a broken border. They're rejoined now, unless the
  cloning really did separate them.

---

## [1.2.56] — 2026-08-24

### Bug fixes

- **Asking for an enzyme by one of its other names found nothing.** Many
  restriction enzymes are sold under two or more names that cut identically —
  **Esp3I** is **BsmBI**, **BspTNI** is **BsaI**, **EcoRI-HF** is **EcoRI**.
  The plasmid map deliberately draws only one of them so three bars don't pile
  up on one site, and the scripting API was reading its answer off that same
  drawing. So "check this construct has no Esp3I site" came back **clean** —
  not because there was no site, but because nothing had looked for that
  spelling. A check that cannot fail is worse than no check, and this one
  passed on constructs that did carry the site. Asking by any listed name now
  returns that enzyme's real sites, and the answer names the other spellings it
  covered so you can see its scope.
- **A misspelt enzyme name returned "no sites" instead of an error.** `Esp3l`
  with a lowercase L, or any name the catalog doesn't know, quietly filtered
  every hit away and reported zero — which reads as "your sequence is clean".
  An unrecognised name is now a clear error that suggests what you probably
  meant, and an empty enzyme list is refused rather than silently scanning
  everything.
- **Features that cross the origin were easy to misread as outside a
  region.** Nothing in the feature listing said a feature wrapped bp 0, so the
  obvious "is it between the start and the end" test reported every base of an
  origin-spanning T-DNA, marker or operon as *outside* it — failing constructs
  that were perfectly correct. Feature listings now say plainly whether a
  feature wraps and how long it really is, and there's a new containment check
  that gets the wrap right for you.
- **A failed assembly dry run reported success.** Simulating a Golden Gate or
  Gibson reaction that couldn't close a circle answered `ok: true` at the top
  level while the details underneath said it had failed — so the natural "did
  it work?" check accepted a design that cannot be built. These now report the
  reaction's real verdict.
- **Asking Golden Gate assembly to keep annotations did nothing, silently.**
  The saved product carries no features, and the option that would have kept
  them isn't supported there — but passing it was accepted without comment, so
  a feature-bare construct came back looking like an annotated one. It is now
  a clear error explaining how to annotate the product instead.
- **Site counts could disagree with themselves.** A restriction site sitting
  across the origin is stored in two pieces, and the second, unlabelled piece
  was being counted as an extra site whenever no enzyme filter was applied —
  so the same plasmid reported a different number of sites depending on how
  you asked.

### New features

- **Predicted mature transcripts.** Point SpliceCraft at a transcription unit —
  promoter, coding sequence, terminator — and it reconstructs the message the
  cell actually translates: introns removed, exon boundaries reported with
  their donor and acceptor, and the 5'UTR, coding block and 3'UTR separated
  out. It scores the Kozak context at the start codon and lists every upstream
  open reading frame, saying which ones stop before the coding sequence, which
  extend it, and which overlap it out of frame.

  The reason it exists: when a construct carries a genomic intron in its
  leader, the biology depends on the spliced message while everything you can
  check on the plasmid map shows the unspliced one. Upstream start codons that
  splicing deletes look exactly like real hazards. So the result separates
  them — the ones a ribosome actually meets, and the ones the plasmid shows
  but the message doesn't, each named with the intron that removes it. Introns
  are read from your annotations, never guessed; a separate advisory scan
  flags cryptic splice sites that would compete with them, and says plainly
  when it couldn't run rather than reporting nothing found.
- **Traditional cloning picks the backbone for you when it can.** Cutting with
  two different enzymes leaves both vector fragments able to accept the insert,
  so the clone used to stop and ask which one was the backbone even when only
  one answer made sense. Name the vector and, if exactly one candidate carries
  an origin or a resistance gene, that one is used — and the response says so,
  naming the features that decided it. It still refuses when both halves look
  like backbone, when neither does, or when the vector isn't annotated, and it
  still never chooses by fragment size.
- **Enzyme lookup without a sequence.** A new catalogue query returns any
  enzyme's recognition site, both cut positions, the overhang it leaves,
  whether it cuts outside its recognition site, and its alternative names —
  written the way the literature writes them (`G^TCGAC`, `GGTCTC(1/5)`). Search
  by name or by recognition sequence. Scripts checking that fragment sizes add
  up no longer need to keep their own copy of the numbers.
- **Circular containment check.** Ask whether a base or a region sits inside
  another region on a circular molecule, with either or both crossing the
  origin. Takes one region or a whole batch and always answers in the same
  shape.
- **Restriction site results carry more.** Each hit now reports both strand
  cut positions, the recognition sequence, and whether it spans the origin.

### Hardening

- **A minimum site length no enzyme could match is now refused.** Asking for
  restriction sites with a minimum recognition length longer than any real
  enzyme's returned "no sites found" — which reads as a clean construct rather
  than as a filter that excluded every enzyme there is. It now says so, and
  points out that the length is in base pairs.
- **Asking whether nothing is inside a region no longer answers "yes".** The
  containment check given an empty list of things to test reported that all of
  them fitted. It now refuses. Coordinates outside the molecule are still
  wrapped around it — counting backwards from the origin is genuinely useful —
  but the result now says when that happened, so a units mistake can't come
  back looking like a confident answer.
- **Enzyme names are matched the same way everywhere.** A lowercase name
  worked when listing sites and quietly cut nothing when running a digest.
  Both now accept any capitalisation, and the digest still reports rather than
  refuses names it doesn't know.
- **Bad input can't stall a lookup.** A request carrying thousands of
  unrecognised enzyme names spent seconds computing spelling suggestions for
  every one of them and echoed them all back. Lists are now capped, long names
  are trimmed out of the error, and the count of unrecognised names is still
  reported in full.
- **A fuzzy or hand-edited feature location no longer breaks transcript
  prediction.** A feature whose position isn't a whole number used to abort the
  whole analysis with an internal error; those features are now skipped and the
  result says how many, so the rest of the unit still reads.

## [1.2.55] — 2026-08-18

### Bug fixes

- **An `EcoRI` label could make cloning pick the wrong piece of DNA.** To tell
  a vector backbone from the payload you actually want, SpliceCraft looks for
  origin and resistance annotations — and it was matching the word "ori"
  anywhere inside a label. "ori" is the tail of **EcoRI**. Any fragment
  carrying an EcoRI site annotation therefore looked like backbone, and when
  *both* halves of a digest look like backbone the choice falls back to
  guessing by size — so a Golden Gate assembly could quietly ligate the wrong
  half, and a part that should have been recognised came back as "no
  detectable grammar" instead. Every one of the plasmids that ships with the
  demo library carries an EcoRI annotation, so this was not a rare corner.
  Marker words are now matched at the start of a word only. Every real way of
  writing an origin still counts — `ori`, `Ori*`, `ColE1 ori`, `f1 ori`,
  `oriT`, `oriV`, `origin of replication` — while `EcoRI`, `Aequorea
  victoria`, `a priori`, "the original insert" and "reverse orientation" no
  longer do. Reported by a user driving SpliceCraft through the agent API.
- **Tet parts were mistaken for a resistance cassette.** The same
  match-anywhere rule read `tetR` inside **tetratricopeptide repeat**,
  **tetramerization domain**, **tetraspanin**, **Tetrahymena** and
  **tetraloop** — none of which have anything to do with tetracycline, and the
  first two are among the most commonly annotated protein domains there are.
  Tet is also the one resistance family whose repressor and operator are
  ordinary payload parts, so a Tet-On/Tet-Off construct's `tetO` operator,
  tet-responsive promoter, `tetR` binding site, or a primer named `TetR-F` all
  counted as backbone too. Tet now counts as a marker only as a whole word on
  a gene or CDS feature — which is what a real resistance gene looks like.
- **A reverse-strand gene crossing the origin exported a scrambled protein.**
  SpliceCraft always displayed it correctly, but the two halves of the feature
  were written to the GenBank file in the wrong order, so every other tool —
  Biopython, NCBI, and the commercial viewers — read back a protein whose
  sequence starts in the middle. Any feature that wraps the origin on the
  minus strand is now written head-first, the way the format expects.
- **Re-origin could swallow an intron.** Setting a new origin on a plasmid
  with a multi-exon gene collapsed that gene into one solid block spanning its
  introns. Every piece of a split feature is now moved individually, so a gene
  keeps its shape — and its protein — wherever you put the origin.
- **A part that does not start with ATG no longer loses three bases.** When a
  grammar's fusion overhang supplies the start codon and the region you picked
  does *not* open on ATG, the designed primers silently replaced your first
  three bases with it, while every on-screen simulation showed them still
  there. The primers now keep your sequence intact, and the Domesticator says
  up front that the part will encode an extra starting methionine.
- **A phantom duplicate PCR product could be listed ahead of the real one.**
  If a reverse primer bound with its 3' end exactly on the origin, the
  simulator listed a second, longer product that was really the same pair of
  sites read once around the circle — and because results sort longest-first,
  it appeared at the top, with start/end positions that didn't match its own
  sequence.
- **FASTA import could turn linear DNA into a circle.** Topology was guessed
  by looking for the words "circular" or "plasmid" anywhere in the
  description, with nothing weighing the words next to them. `>pUC19 plasmid,
  linearized`, `>linear plasmid pBSSB1`, `>plasmid backbone fragment (PCR
  product)`, `>PCR amplicon from plasmid template`, `>gBlock, non-circular`
  and `>cpGFP circularly permuted` all came in as circular molecules — which
  joins two ends that aren't joined and reports restriction sites across the
  join. An explicit statement of linearity now wins over the hint.
- **A plasmid named `pLinear2` filed itself as a fragment.** Topology for a
  stored entry was read by searching the top of its GenBank text for the word
  "linear" — which also covers the plasmid's own name and its description. So
  a circular plasmid whose name merely contained "linear" showed the wrong
  Kind in the library, reported the wrong topology to the agent API, and was
  described wrongly to the in-app assistant; a linear fragment whose
  description mentioned a "circular vector backbone" had the opposite
  problem. All three now read the topology field of the GenBank header, which
  is the one place that actually states it.

### Hardening

- **The cloning warning can't disagree with itself.** When SpliceCraft warns
  that a fragment carries backbone markers it also names them — but the
  naming step trimmed long labels *before* looking for a marker, so a marker
  sitting past the 80th character produced a warning with nothing listed. The
  check and the list it prints are now the same piece of code.
- **Malformed fragment data can't interrupt a cloning run.** Fragment
  information arriving from the agent API in an unexpected shape now reads as
  "no marker found" instead of raising out of the run.
- **Dates in the update-rollback list match the rest of the app.** `splicecraft
  update --list-backups` printed ISO timestamps; it now uses the same
  slash-free format as every other date on screen.

---

## [1.2.54] — 2026-08-15

### New features

- **The DOI is live.** `splicecraft --citation` now prints the real archive
  DOI instead of falling back to the repository URL, and GitHub's **Cite this
  repository** button carries it too. The DOI it prints always resolves to the
  newest release; each individual release also gets its own permanent DOI, so
  a methods section can pin the exact version that designed a construct.

---

## [1.2.53] — 2026-08-15

### New features

- **SpliceCraft is citable — every release now gets a DOI.** Releases are
  archived on Zenodo, so a paper, thesis, or grant report can point at the
  exact version that designed a construct instead of a bare GitHub link.
  Run `splicecraft --citation` for a ready-to-paste APA reference and BibTeX
  entry, both pinned to the version you're actually running — no guessing
  which release made the plasmid six months later. GitHub's **Cite this
  repository** button (top of the repo page) now works too, and exports the
  same citation in one click.

### Hardening

- The BibTeX entry from `splicecraft --citation` now protects the program
  name's capitalisation, so bibliography styles that title-case entries render
  **SpliceCraft** instead of "Splicecraft".
- Citation details are checked by the test suite before every release: the
  version and release date have to agree across every file that carries them,
  the archive record has to carry only fields the archive accepts, and a
  release that can't update all of them now stops before changing any of them
  rather than leaving two files disagreeing about which version you have.

---

## [1.2.52] — 2026-08-05

### New features

- **Flip a whole plasmid end-for-end — `Alt+Shift+R`.** Reverse-complements
  the sequence and re-frames every feature so it still sits on the same
  bases, now read from the other strand; forward and reverse arrows swap.
  Features you marked arrowless or double-stranded keep their marker, since
  neither has a direction to reverse. Undoable with `Ctrl+Z`.
- **Move the origin of a circular plasmid — `Alt+Shift+O`.** Re-cuts the
  circle so wherever your cursor sits becomes base 1. This works in the
  linear view, which is the point: the map's `[` and `]` only spin a circle
  on screen, and once it's drawn as a line there's nothing to spin. This is
  a real edit, so the new numbering sticks when you save or export. It
  refuses on a linear record — rotating one would join two ends that aren't
  joined — and it goes by the molecule's actual topology, not by which map
  view you happen to be in. Undoable.

  Both clear any alignment overlays you have showing, and won't save them
  against the plasmid, because every coordinate has moved underneath them.

---

## [1.2.51] — 2026-08-05

### Bug fixes

- **Opening a collection that contains a genome no longer freezes the app.**
  Switching to a collection automatically opened one of its plasmids — and if
  that plasmid was a chromosome, the sequence panel drew the whole thing before
  anything else could happen: about 24 seconds for a 4.8 Mb genome, minutes for
  an 18 Mb one, with no progress bar and no way to cancel. Anything over a
  megabase is now left closed, with a note telling you which plasmid it was and
  how big, so you open it when you actually mean to.
- **The plasmid a collection opens is now the one at the top of the list.** It
  used to open whichever entry happened to be first in the underlying file,
  which is not the order the list is sorted in — so the canvas showed one
  plasmid while a different one sat highlighted at the top.

---

## [1.2.50] — 2026-08-05

### Bug fixes

- **Imported `.dna` files could put every annotation name one feature out of
  place.** The DNA itself was always perfect — right sequence, right
  coordinates, right lengths — but on affected files each feature wore its
  *neighbour's* name. Homology arms were the worst case: search for the second
  arm's sequence and you'd land on a block labelled as the first. Two genes could
  swap names while every length check, digest and re-simulation still passed,
  because nothing about the molecule was wrong — only the labels.

  It happened when SpliceCraft matched the names stored in the file against
  the features it had parsed **by their position in the list** rather than by
  where they actually sit on the plasmid. A `.dna` made by importing a
  GenBank record carries an extra "source" row that SpliceCraft skipped on
  one side but not the other, and everything after it slid by one. The
  give-away symptom: the first real feature on the map labelled literally
  `source`. Files SpliceCraft wrote itself were never affected — only ones
  authored elsewhere.

  Names are now matched to features by coordinate, so each feature keeps its
  own. A feature the file has no name for keeps the name it was parsed with
  instead of borrowing a neighbour's.

  If you have already imported an affected file, the wrong names were saved
  with it — re-importing the original `.dna` now reads it correctly.

- **Saving a plasmid no longer loses its view mode or its saved alignments.**
  Whether a plasmid opens linear or circular, and any BLAST / Plasmidsaurus
  alignment results stored against it, are kept on the library entry rather
  than on the sequence — so re-saving after an edit quietly reset the map to
  circular and dropped the alignments. Both now survive a re-save, and toggling
  the view with `v` before saving still wins.

### Hardening

- **A `.dna` import now tells you when it couldn't place some of the file's
  own annotation names**, instead of silently guessing. Every import also
  records how many names it matched, so a future mismatch shows up in the log
  rather than as a quietly mislabelled map.
- Names are matched most-specific-first — exact segments plus type and
  direction, then coordinates alone — so two features that sit on top of each
  other (a gene and its CDS, a promoter and its reverse twin, two features that
  both wrap the origin) can no longer be handed each other's name.

---

## [1.2.49] — 2026-08-05

### Bug fixes

- **Text boxes went blank once you typed past the end of the field.** Every
  text box in the app is three rows tall — a border, one row for your text,
  and another border. A styling rule meant to give the app one consistent
  scrollbar look was also switching *on* the horizontal scrollbar that text
  boxes deliberately switch off, and that scrollbar took the one row your
  text lives on. The result: a solid blue bar where the value should be, with
  no way to read what was there or see what you were typing. It affected
  every text box in the app, and showed up the moment a value outgrew its
  box — so it bit hardest on exactly the long plasmid names you most need to
  read. The same rule was also stealing the footer's only row and adding a
  stray scrollbar under code blocks in Help and What's New.
- **The Rename plasmid dialog now fits a real plasmid name.** It was 60
  columns wide, which left 48 for the name — so the "Current name" line was
  sliced off mid-name with no ellipsis, and the box itself couldn't show a
  full-length name. The dialog is wider now, and the current name wraps onto
  a second line instead of being cut off.
- **Cloning could quietly build the wrong construct.** When a donor plasmid
  and its destination vector are cut with the same pair of enzymes, the
  donor's two halves come off the circle with their sticky ends in *opposite*
  order — so only one of them drops into the vector "forwards", and which one
  is pure chance. The results pane always led with "Forward orientation — no
  ligation", which reads as *this fragment is unusable*; switching to the
  half that did ligate forwards gave a perfectly valid plasmid carrying the
  donor's antibiotic-resistance cassette instead of the payload you wanted.
  Three changes: the results now **lead with the orientation that actually
  works** and name the button to press; picking a fragment that carries an
  origin or resistance marker now **warns that it's the donor's own backbone,
  not its payload**, and names the marker it found; and "only reverse
  ligates" is spelled out as a normal directional result rather than a
  failure.
- **`ermB` is now recognised as a selection marker.** The standard
  Gram-positive resistance gene — the selection on common shuttle vectors —
  was missing from the marker vocabulary, so a backbone carrying it looked
  marker-free and the insert/backbone choice fell back to guessing by
  fragment size. Marker names too short to match safely (`ermB`, `cat`,
  `bla`, `nptII`, …) are matched as whole words on gene features only, so a
  promoter or primer that merely *mentions* a marker no longer counts as one.
- **A fragment choice made by size now always says so.** The "I had to guess
  which half is the backbone" warning only appeared when *no* fragment
  carried a marker. When *every* fragment carried one — common, since a
  vector's small stuffer piece often includes a slice of the annotated
  origin — the choice fell back to size in complete silence.

### Hardening

- **A square bracket in a plasmid or feature name can't garble a cloning
  warning.** The Constructor's results box formats its text with markup, and
  a perfectly ordinary name like `TU [draft]` reads as an unfinished
  instruction — swallowing the rest of the message, or blanking the box
  outright. Names are now quoted before display, so they show as written.
- **An enormous feature label can't swamp the results box.** Imported
  GenBank files can carry very long labels; a name quoted in a warning is
  now trimmed to a readable length.
- **A long assembly lane can't bury its own result.** If several inserts in
  one run carry backbone markers, the warnings are summarised with a count
  instead of repeating a paragraph per row.

---

## [1.2.48] — 2026-08-05

### Hardening

- **A search box can no longer run a stale search after its window closes.**
  Every search bar in the app (library, plasmid picker, part picker, species
  picker) waits a moment after you stop typing before filtering. Closing the
  window cancelled that pending search — but closing it also clears the field,
  which quietly queued a *fresh* one that nothing cancelled, and it ran a
  fifth of a second later against a screen that no longer existed. Harmless in
  practice today, since the stale search only logged and gave up; it would not
  have stayed harmless. The field now stops filtering for good the moment its
  window starts closing.
- **Opening a plasmid's History is faster.** Each row in the lineage tree was
  rebuilding its step description from scratch; it now reads the record
  directly, cutting roughly 15% off the time to draw the tree — most
  noticeable on a deeply nested build.
- **A very long plasmid name can't push the lineage off-screen.** The "built
  as" line in the History header wasn't length-limited the way the tree rows
  are, so an unusually long name wrapped across the pane.
- **Recovering history from `.dna` files can't exhaust memory.** The scan was
  limited by how many files it read, not by how much it held — and a library
  of very large files could have grown without bound. It now stops at a
  memory budget, and **says so**: a scan that stopped early is reported as
  truncated, with a suggestion to narrow it by collection or name. Previously
  a truncated scan that recovered nothing would have looked identical to a
  complete scan that found nothing to recover.

## [1.2.47] — 2026-08-04

### New features

- **The History tab now shows everything your `.dna` files recorded.** Imported
  plasmids carry far more build detail than SpliceCraft was displaying: the
  conditions each step ran under (the polymerase used, for instance), where
  every primer actually annealed — position, strand, melting temperature, and
  the 5′ tail that did *not* anneal, which is the restriction site or overhang
  the cloning step engineered in — the 5′/3′ end chemistry of each fragment,
  its sticky ends, the annotation count each intermediate carried, and the
  source file's own label for a step. None of that was visible before. It was
  in your files the whole time.
- **Every kind of manipulation is now named in plain terms.** Steps like
  Golden Gate assembly, mutagenesis, set-origin, reverse-complement,
  circularize, linearize, methylation changes and imports used to appear as
  raw internal codes such as `goldenGateAssembly`; they now read as bench
  verbs, each with its own symbol in the lineage tree.
- **Steps say where on the molecule they acted.** A PCR shows the region it
  amplified, a deletion the bases it removed, an edit the length it changed —
  in both the lineage tree and the protocol view. The numbers were stored all
  along and shown nowhere.
- **A plasmid renamed after it was built now says what it was built as.** The
  History view labels the earlier name instead of silently opening on a name
  you may not recognise.
- **Recover lost build history from your own `.dna` files.** A new
  `recover-history-from-dna` command finds saved `.dna` originals that are
  *base-for-base identical* to a plasmid in your library and restores the
  richer history from them — including across a rename, since the match is on
  sequence, not name. It only ever adds detail: a source with less history
  than you already have is ignored, and nothing but the history is written.
  It reports what it would change before touching anything.
- **History now tells you when a record doesn't match the DNA.** SpliceCraft
  checks what each history claims against the actual plasmid — a restriction
  site the record says was regenerated but that isn't there, a primer that no
  longer binds where it was recorded (or at all), a step that should not have
  changed the length but did, a deletion whose arithmetic doesn't balance. If
  anything doesn't hold up it's flagged at the top of the History view and
  explained on the step itself. Nothing is corrected on your behalf: your
  sequences and your history records are never modified to make a warning go
  away, because a mismatch between them is the thing you need to see.
- **The history a script or agent reads now matches the app.** `get-history`
  previously returned six fields per step; it now returns the full record —
  dates, primers and their binding sites, run conditions, end chemistry and
  the rest.

### Bug fixes

- **Editing a plasmid's sequence no longer discards its imported history.**
  Past a size limit, an edit replaced the entire inherited lineage with a
  single "earlier history truncated" marker — every imported step, gone, on
  one base change. Large histories now shed only their redundant annotation
  snapshots, which carry no build information, so the steps themselves always
  survive. The limit that triggered this was set before histories were stored
  separately from the library file, and the largest real history sat at 89% of
  it.
- **A step marked as recoverable is no longer shown as if it weren't.** Files
  record this with more than one value, and only one of them was recognised.
- **An assembly can no longer inherit the wrong plasmid's history.** Inputs
  were matched to your library by name alone, so a name reused for a different
  molecule would graft that molecule's entire build record onto the new one.
  The match now has to agree on length; when it doesn't, the step records the
  input's name and size honestly rather than inventing a lineage for it.
- **Merged lineages no longer contain duplicate step identities.** Combining
  two imported histories renumbered nothing, so both could claim the same
  step numbers.

### Hardening

- **A malformed `.dna` can't stop History from opening.** A file recording an
  operation name containing certain punctuation would fail to draw the
  lineage tree and the protocol at all. Any value now renders as written, and
  if anything else in a file trips the checks, History still opens and shows
  you what it could read rather than refusing.
- **Opening History on a chromosome no longer stalls.** Checking a record
  against a multi-megabase sequence took most of a second before the view
  appeared; the sequence checks now stop short of that size and the
  length-based ones still run. A file padded with thousands of recorded
  binding sites is bounded too, so it can't hang the pane.
- **A garbled coordinate can no longer produce a confident wrong answer.** A
  negative position used to be read from the wrong end of the sequence, which
  could report a match — or a mismatch — that isn't real. Unreadable and
  out-of-range positions are now skipped rather than guessed at.

## [1.2.46] — 2026-07-28

### New features

- **A rejected Plasmidsaurus login now tells you what's wrong with it.** If
  the credentials come back rejected, SpliceCraft checks their shape and says
  so: an email address in the Client ID field is called out as your
  *website login* rather than your API credentials, and a value of the wrong
  length or with non-hex characters is named per field. Previously any bad
  value produced the same bare "rejected the API credentials (HTTP 401)",
  which is no help when the problem is the wrong *kind* of value rather than
  a wrong one. The check only ever explains a rejection — it never blocks a
  request, so a future change to Plasmidsaurus's key format can't lock you
  out. Credential values are never included in the message.

### Hardening

- **The credential check can't turn a clear error into a crash.** It runs
  while SpliceCraft is already reporting a rejection, so anything it choked
  on would have replaced a readable "HTTP 401" with a traceback — exactly
  when you most need the message. It now handles any value you can put in
  those fields without failing.
- **The explanation can't leak or garble anything.** It reports only lengths
  and whether a value is hex, never the value itself, so a credential
  containing line breaks or terminal escape codes can't corrupt the log file
  or your terminal.

---

## [1.2.45] — 2026-07-28

### Bug fixes

- **New Part from Syn Frag no longer breaks the reading frame of the part it
  builds.** The Level-0 plasmid it saves was annotated across the *whole*
  piece of DNA that came out of the digest — which, for the two-tier entry
  vectors (pUPD-style, with an outer overhang pair wrapping the inner one),
  starts four bases before the part itself. A CDS annotated that way begins
  five bases before its own ATG, so the map and sequence panel translated it
  out of frame: garbage protein and a red ⚠ premature-stop warning over a
  perfectly good gene. The DNA was always correct — only the annotation was
  in the wrong place — so the plasmid still assembles as designed. Promoters,
  terminators and other non-coding parts were affected too, just invisibly:
  their annotations ran a few bases long at each end. Parts now get annotated
  exactly on the sequence you designed, with a CDS starting on its start
  codon. **Plasmids you already saved keep the old annotation** — re-make them
  from their fragments to pick up the correct one.
- **A part cloned without domestication primers no longer loses its start
  codon.** The fallback path used when a part has no stored primers annotated
  its CDS from codon 2, leaving the ATG (which the `AATG` fusion overhang
  supplies) outside the feature. It stayed in frame, so nothing warned about
  it. Both cloning paths now place the annotation the same way.

### Hardening

- **A part whose sequence repeats is annotated correctly.** Finding the part
  inside the cloned plasmid used a plain text search, which locks onto the
  first copy — so a body containing an internal repeat of its own fusion site
  could still land four bases off. The position is now worked out from the
  ends of the fragment rather than searched for, which also keeps custom
  grammars with non-standard overhang widths working.
- **When a part can't be placed, the log now says so.** In the rare case
  SpliceCraft doesn't recognise the layout of a digested fragment it falls
  back to annotating the whole thing — previously in silence, which is how
  the frame bug above went unnoticed. It now writes a warning naming the part
  and its overhangs, so `~/.local/share/splicecraft/logs/splicecraft.log` is
  grep-able for it.

---

## [1.2.44] — 2026-07-27

### New features

- **Turn a synthetic fragment into an L0 part, from the Constructor.** Any
  modular tab now has **New Part from Syn Frag**: pick a fragment you saved
  from Synthesis → L0 Fragment, say which part type it should become, and
  SpliceCraft loads that grammar's entry vector and runs the actual cloning —
  cutting both with the grammar's enzyme, ligating the insert into the
  backbone and closing the plasmid — then files the result as a Level-0 part,
  ready to use in the palette.
- **You keep the plasmid, not just the part.** The circular L0 construct is
  saved to your library as *"<part> (L0)"* — named apart from the fragment it
  came from — with its History showing the insert and the entry vector it was
  built into, exactly like a domesticated part. It's the same construct the
  Domesticator would have made, so it opens, maps and assembles like any
  other plasmid.
- **It refuses rather than guessing.** Only the chosen grammar's own part
  types are offered, and a fragment whose ends don't match the type you
  picked is turned away — so a CDS fragment can't quietly be filed as a
  promoter and fail at the bench. An unwrapped fragment, a grammar with no
  entry vector, and a duplicate part name each say exactly what's wrong. So
  do the awkward ones: pointing it at a whole plasmid instead of a fragment,
  a fragment with nothing between its ends, and a custom grammar naming an
  enzyme that isn't in the catalog — which now blames the grammar rather
  than sending you off to rebuild a fragment that was fine.
- **Available to scripts and to Babs** as `make-l0-part-from-fragment`, which
  produces the identical part the button does.

---

## [1.2.43] — 2026-07-27

### Bug fixes

- **Undoing a large bulk delete could quietly bring back only some of it.**
  The undo history held 25 steps, so deleting more marked plasmids than that
  pushed the earliest ones out — and pressing **`u`** then restored what was
  left while reporting success, which is exactly the situation where you'd
  assume everything came back. Deleting two batches in a row could truncate
  the earlier one the same way. The history now holds 100 steps, a batch that
  doesn't fit is discarded rather than left half-restorable, and if a delete
  is too large to undo the confirmation says so outright instead of telling
  you to press `u`.
- **Two bulk deletes within the same second could be undone together.** They
  shared an identifier, so one press of `u` brought back both. Each delete now
  gets its own.

### Housekeeping

- Removed a stale "Unreleased" changelog section left over from the Phase 4
  era; its contents shipped long ago and it risked being mistaken for the next
  release's notes.

---

## [1.2.42] — 2026-07-27

### New features

- **Mark plasmids for deletion, and delete them together.** **Space** now
  cycles a library row through **Ⓜ (move) → Ⓒ (copy) → Ⓧ (delete) → none**,
  and pressing **Delete** removes everything marked Ⓧ in one go. Delete is
  last in the cycle on purpose — no single stray keypress can stage it.
- **One confirmation that answers the question that matters.** Deleting a
  marked set tells you how many plasmids are about to go and names them, and
  then how many **sequences** would be left in no other entry afterwards.
  That count is per sequence rather than per row, so two marked copies of the
  same construct report one sequence at risk, not two.
- **One press brings the whole batch back.** A bulk delete is a single undo
  step: press **`u`** and every plasmid returns to its original slot. If you
  switched collections in between, undo restores nothing and tells you which
  collection to switch back to — it will never bring back part of a batch and
  leave you thinking that was all of it.

---

## [1.2.41] — 2026-07-27

### New features

- **Pick a Plasmidsaurus run from a list instead of typing its code.** The
  Fetch button now shows your orders, newest first, with the name you gave
  each one — select a row and press Enter to download and import it. The code
  box is still there for an order someone shared with you, which won't appear
  in your own list. Orders with nothing to fetch (shipping labels, canceled
  orders) are hidden behind a checkbox rather than left to fail at download,
  and picking one tells you so instead of making the round trip. Your order
  list is held for two minutes so reopening the window is instant, and
  **Refresh** re-fetches on demand.
- **Library marks now say what they'll do.** Pressing **Space** on a plasmid
  cycles its mark through **Ⓜ (move) → Ⓒ (copy) → none**, so you can stage a
  mixed batch in one pass: **`m`** sends the Ⓜ rows to a collection you pick,
  **`y`** sends the Ⓒ rows, and committing one kind leaves the other still
  marked. With nothing marked, both keys still act on the row under the
  cursor, and `c` clears every mark as before. This matches how marking
  already worked in the primer library.

### Bug fixes

- **Downloading a Plasmidsaurus run no longer re-authenticates unnecessarily**,
  which matters because the API allows only ten requests a minute — and if the
  saved sign-in has expired by the time you pick a run, it quietly renews
  instead of failing.

---

## [1.2.40] — 2026-07-27

### Bug fixes

- **Your Plasmidsaurus order list was only ever showing the 100 most recent
  orders.** The listing looked complete, so there was nothing to tell you the
  rest existed — on a real account that hid 118 of 218 orders, 75 of them
  actual sequencing runs, and made a four-year history look like one year.
  SpliceCraft now asks for the full list (up to the 1000 the server will
  return) and says so explicitly if you have more orders than that.
- **"Item or results not found" no longer sends you hunting for a typo in a
  perfectly good order code.** Shipping-label orders, canceled orders and runs
  still in progress all appear in your order list but have nothing to
  download; the message now names those causes instead of implying the code
  was wrong.
- **Hitting the Plasmidsaurus request limit used to look like a credential
  problem.** The API allows 10 requests a minute, and going over reported an
  error telling you to check your Client ID — sending you to debug a key that
  was fine. It now tells you it's a rate limit and to wait about a minute.
- **A failed download no longer blames your account.** Download links are
  short-lived, and an expired one used to surface as a bare permission error;
  it now tells you to request the download again.
- **Small sequencing runs showed "0 / 0 MB" while downloading.** Progress now
  scales to the size of the transfer.

### New features

- **The Plasmidsaurus order list tells you which orders you can actually
  download**, and shows the order name you typed when you placed the order
  rather than only the product type and a date. Nearly half a typical listing
  is shipping labels, which are marked complete but have no results — those
  are now flagged rather than left to fail at download time.

---

## [1.2.39] — 2026-07-25

### New features

- **An agent's library deletes can be undone too.** Anything removed via the
  scripting API's `delete-from-library` now lands on the same undo stack as a
  delete you made yourself — press **`u`** (or **Ctrl+Z**) in the library panel
  and it comes back in its original slot. If one call removed several
  same-named entries, they all come back, in order. Managing the library is
  what an agent is for; the whole-data master wipe still has no endpoint at
  all, by design.

### Hardening

- Test and documentation fixtures now use generic placeholder names throughout,
  and the release process checks for stragglers automatically.

---

## [1.2.38] — 2026-07-25

### New features

- **Deleting a plasmid can now be undone.** Removing a library entry was
  permanent as far as the app was concerned — Ctrl+Z only ever applied to the
  sequence editor, so a mistaken delete meant digging a backup out by hand.
  Press **`u`** (or **Ctrl+Z**) with the library focused and the last plasmid
  you deleted comes back, in the position it came from, along with any parts-bin
  rows the delete removed. Up to 25 deletions are held for the session, restored
  newest-first, and the delete confirmation now tells you the shortcut. If you
  press Ctrl+Z with nothing left to undo in the editor, it now points at the
  restore instead of just saying "Nothing to undo".

  Ctrl+Z still belongs to the sequence editor whenever it has anything to undo,
  so this never steals an edit-undo out from under you — `u` restores
  regardless. Undo lasts for the session; after a restart, use the daily
  snapshot or a `.bak` file as before.

---

## [1.2.37] — 2026-07-25

Babs learns to *keep* what she reads — a permanent corpus, your own library
indexed into it, and a curated offline reference registry. Plus data-loss
protection prompted by a real incident: plasmids were deleted because the app
labelled them "COPY" when they were not copies.

### New features

- **Babs remembers what she reads.** Pages she opened during a turn used to
  vanish with it, so the same lookup was paid for forever. **`/ingest <url>`**
  now keeps a page in her corpus permanently — open-licence pages only, so the
  corpus stays redistributable — and it is searchable from the next turn on.
- **Answers are grounded automatically.** With **Corpus** on, relevant passages
  are folded into the turn inside a token budget scaled to your model's real
  context window, so grounding never crowds out the persona on a small model.
  **`/recall`** toggles it and **`/recall <query>`** searches the corpus directly
  and shows you the passages with their sources.
- **Index your own library into Babs.** Your plasmids, primers, parts and
  lab-notebook entries can be indexed into her corpus, so "which of my plasmids
  carries a KanR and a T7 promoter?" is answered from recall instead of walking
  the library one entry at a time. The pack is rebuilt from scratch each run, so
  a renamed or deleted plasmid never lingers as a ghost. **It is private by
  construction** — every record flagged private, a `.no-egress` marker in the
  directory, excluded from the corpus-sync script, and never used to derive a web
  query. Nothing leaves the machine.
- **A curated reference registry, offline.** Babs now checks real data for named
  reagents instead of recalling prose about them: antibiotics and selection
  agents, promoters, terminators, UTRs, origins, Type IIS enzymes, assembly
  standards, markers, *E. coli* and *Agrobacterium* strains, binary and CRISPR
  vectors, base/prime editors, gRNA promoters, localization signals, chassis,
  media, plant growth regulators, bench recipes and troubleshooting. Whole
  structured records — working concentrations, cut notation, host ranges,
  genotypes — instantly, with no embedding step and no network.
- **Start a topic crawl from the chat**, with **`/learn <topic>`**, and watch it
  in the Learn tab. When a session finishes you can **fold it into the main
  corpus** (behind a confirm) so what she learned becomes knowledge she always
  consults rather than a separate pack you have to remember to query.
- **`/forget <slug>`** removes a single persistent memory (`/memory` lists the
  slugs) — previously memory could only grow.
- **New agent endpoints** for all of it: `recall-knowledge`, `reference-lookup`,
  `memory-list` (read-only) and `index-library`, `ingest-url`, `remember-fact`,
  `memory-forget`, `learn-merge` (writes, so in-app Babs asks first). Only
  `ingest-url` reaches the network, and only with Settings → "Allow Babs online
  database lookups" armed.

### Bug fixes

- **Moved plasmids are no longer mislabelled "COPY" when they aren't copies.**
  Moving or copying plasmids into a collection that already used those names
  renamed the incoming ones to `<name> COPY` based on the **name alone** — even
  when the sequences were completely different. Three fragments moved this way
  were labelled COPY, read as redundant duplicates, and deleted; they were
  distinct constructs. The suffix is now decided by the actual sequence: `ALT`
  when the name collides but the content genuinely differs, `COPY` otherwise.
  Moving or copying plasmids that land as `ALT` also raises a warning saying
  so in as many words — "same name, DIFFERENT sequence, NOT duplicates" —
  instead of the old silent "renamed for name collision" note.

### New features

- **The delete confirmation now tells you whether you're about to lose a
  sequence.** Removing a plasmid shows either "An identical sequence is kept by
  N other entries" (in green — nothing is lost) or a red "This is the ONLY
  entry holding this sequence". The check compares actual sequence content
  across every collection, not names, so a plasmid that merely shares a name
  with another is never presented as a safe duplicate.

### Hardening

- **Very large libraries now get a daily snapshot too.** The automatic daily
  snapshot silently skipped any file over 50 MB, which meant the biggest and
  most valuable library was the one with no daily safety copy. Oversized files
  are now compressed into the snapshot instead of skipped, and the snapshot
  folder's overall size limit still applies. A related bug that would have
  deleted those compressed snapshots first — before much older ones — was fixed
  at the same time.

---

## [1.2.36] — 2026-07-24

A full from-scratch review of the codebase — biology re-checked against
independent reference implementations rather than against itself. Seven fixes,
most of them silent wrong answers rather than crashes.

### Bug fixes

- **Cloning products no longer carry mangled gene annotations.** When you cut a
  plasmid with two enzymes and a feature spanned the cut that the
  origin-crossing fragment starts at, that feature came back with its start and
  end swapped — and the swap survived into the cloned product, where it renders
  as an origin-spanning annotation. A 49 bp AmpR remnant was drawn as a 489 bp
  "AmpR". Any traditional restriction clone where a vector feature crosses the
  upstream cut site was affected.
- **Digest fragments that sit entirely inside a gene now keep the gene's
  annotation.** A feature was only ever attached to the fragment holding its
  start and the one holding its end, so anything in between came back bare — a
  230 bp gene cut into three 100 bp fragments annotated the two outer pieces and
  left the middle one blank. The excised stuffer between two cuts inside the
  same gene (cloning into a lacZα MCS) was the everyday case. Recovered pieces
  are flagged "(disrupted)" like the others.
- **Gel bands at the edge of a gel's resolution range are no longer drawn in the
  wrong order.** On a 1% gel, fragments below 500 bp were rendered *above* the
  500 bp band — so a 100 bp ladder ran 500, then 400/300/200/100 higher up the
  lane. The same inversion happened at the top of every gel's range.
- **Designing primers over a region containing N or an ambiguity code no longer
  fails.** Sequencing consensus with low-coverage `N`s, NCBI records with IUPAC
  codes, and anything typed with ambiguity in the Synthesis composer would abort
  primer design outright. Those regions now fall back to an approximate melting
  temperature instead, the way every other part of the app already did.
- **Protein translation no longer invents a stop codon.** A CDS annotated
  without its stop — the common case in GenBank, and every partial CDS — used to
  read back with a trailing `*` that isn't in the DNA. Copying a CDS as protein
  now shows exactly what the annotated bases encode, matching the amino-acid row
  drawn under the sequence.
- **Find ORFs no longer under-reports an ORF that circles the whole plasmid.** A
  reading frame with no stop for a full lap was listed with a start and end just
  a few bases apart, because no start/end pair on a circle can describe
  something longer than the circle. Those ORFs are now marked **full lap**, drawn
  as a near-complete circle, and report their true length.
- **A custom labware definition containing an infinite or not-a-number value is
  refused** instead of compiling into an OT-2 protocol that fails on the robot.

### Hardening

- Fragment annotations are now guaranteed to stay inside their fragment and
  never come back inverted, on any combination of cut count and topology.
- Gel migration is now verified monotonic in fragment size across every agarose
  percentage and DNA form — a smaller fragment can never render as running less
  far than a larger one.
- The ORF list reports an exact coding length alongside the coordinates, so
  nothing has to infer length from a start/end pair that may not be able to
  express it.
- The generated OT-2 protocol is verified to stay valid, un-injectable Python no
  matter what you name a plate, a run, or a pause message.
- The `?` help now covers Find ORFs and explains what a trailing `*` on a
  translated CDS does and doesn't mean.

## [1.2.35] — 2026-07-24

### Hardening

- **Reclaiming a stale data-dir lock now says so in the log.** When a launch
  takes over a `splicecraft.lock` left behind by a process that was killed (or
  exited without cleanup), it logs `Reclaimed stale data-dir lock from dead
  PID N` instead of silently overwriting the file. Purely observability — the
  reclaim itself already worked — so an inspector of the data directory sees
  the lingering lock file was handled, not orphaned.

### New features

- **The `optimize-protein` CLI subcommand now exposes the full optimizer.**
  It previously took only `--table`, so every new option was reachable only
  through the generic `call optimize-protein --json …` passthrough. It now has
  `--mode`, `--stops`, `--transl-table`, `--hazard-hosts`, `--forbidden-motifs`,
  `--min-gc`, `--max-gc`, `--gc-window`, `--avoid-repeats-with`, and
  `--max-repeat`. The DNA still prints to stdout (pipeable); any warnings and a
  one-line audit trail go to stderr.

- **Codon optimizer reports third-position GC and warns when it collapses.**
  The response now includes `gc3` (wobble-position GC) next to overall `gc`.
  `max_cai` against an AT- or GC-biased host stacks that host's single
  most-frequent codon everywhere, which can crater GC3 (a gene-silencing and
  mRNA-instability risk) while the overall GC still looks healthy — so when GC3
  is extreme the response carries a `warnings` entry that says so and points at
  `frequency` mode or a `min_gc` floor. For an AT-rich host like a plant,
  `frequency` mode (which matches the native GC3) is usually the safer choice
  than `max_cai`.

---

## [1.2.34] — 2026-07-24

### New features

- **Codon optimizer: choose your intent.** `optimize-protein` takes a new
  **mode** — the default `frequency` matches the host's codon-usage
  distribution (spending rare codons at their natural rate, as before), while
  `max_cai` gives every position its most-frequent synonym so CAI is
  maximised and a residue is never handed a worse codon than the best one. The
  response reports which mode ran and the resulting CAI.

- **Codon optimizer: clear host-hazard motifs in one call.** `optimize-protein`
  now accepts **hazard_hosts** (`plant`, `mammalian`, `bacterial`) to scrub
  built-in expression hazards — plant/mammalian polyA signals, cryptic splice
  donors, internal Shine-Dalgarno — plus **forbidden_motifs** for your own
  patterns (any IUPAC sequence; the reverse complement is cleared too). Both
  the forward and reverse strand are checked, and the response lists any motif
  it could not remove instead of implying the sequence is clean.

- **Codon optimizer: keep a local GC window in range.** Pass **min_gc** /
  **max_gc** (percent) and an optional **gc_window** (default 50 bases) and the
  optimizer pulls every window into that band with synonymous swaps — a global
  GC number can look healthy while a stretch is 15% or 85%, and it is the local
  window that stalls synthesis. The response reports the achieved window range
  so an unreachable target (a Lys/Ile-rich stretch tops out near 33% GC) is
  visible rather than silently missed. (The GC-window and repeat-diversification
  passes are limited to 1500 codons — a longer protein with those options set is
  refused with a clear message; plain optimization has no such limit.)

- **Codon optimizer: diversify against constructs you have already built.**
  Pass **avoid_repeats_with** a list of sequences and the optimizer breaks any
  perfect repeat of **max_repeat**+ bases (default 25) the new design shares
  with them. Same-protein variants optimized one at a time otherwise converge
  on identical codons and share hundreds of bases — a recombination hazard when
  they meet in one cell; this makes each new panel member unique.

- **Stop a headless agent daemon cleanly.** A headless `--agent` daemon now
  answers `POST /shutdown`, quitting through the normal teardown so pending
  saves flush and the data-dir lock is released — where a `kill -9` skipped all
  of that. Like `restart`, it refuses on an interactive session (which has its
  own quit flow) and on unsaved edits unless you pass `force`.

### Bug fixes

- **`splicecraft-cli call` no longer fails a body-less write with "requires
  POST".** A mutation with no `--json` (e.g. `add-current-to-library`) was sent
  as GET and rejected; the CLI now honours the method the server names and
  retries once, so it just works. Reads are unaffected, and an explicit
  `--method` is still respected.

- **The GenBank exporter says what to fix when a feature has no strand.** A
  feature built without a strand can't round-trip through GenBank, and the
  export used to fail with an unreadable dump of internal signature tuples. It
  now names the feature and tells you to set its strand — and when several
  features differ, it points at the one that actually changed instead of every
  feature after it.

---

## [1.2.33] — 2026-07-21

### Hardening

- **`splicecraft babs-setup` runs even on an older Textual.** Like `update` and
  `logs`, the Babs setup command is pure command-line (it clones and bootstraps
  the Babs engine), so it no longer stops at the Textual version check.

- **Imported Plasmidsaurus runs are committed more safely over the agent API.**
  A sequencing import via the agent now finishes writing its library update
  before returning, closing a small window where an ill-timed crash could drop
  a freshly-imported run on the next launch.

---

## [1.2.32] — 2026-07-21

### New features

- **`splicecraft update` now brings your dependencies up to date too.** An
  update previously upgraded only SpliceCraft itself and could leave an old
  textual / biopython / … behind if it still technically satisfied the
  requirements. It now also upgrades dependencies to the latest versions
  SpliceCraft supports. Pass `--keep-deps` to upgrade just SpliceCraft; version
  pins and rollbacks (`splicecraft update <version>`) are unaffected.

### Bug fixes

- **`splicecraft update` could be blocked by its own dependency check.** If your
  installed Textual was slightly too old, launching *any* SpliceCraft command —
  including `splicecraft update`, the command meant to fix exactly that — exited
  with the "needs Textual ≥ …" message before doing anything. `update`, `logs`,
  `--version` and `--help` now run regardless of the Textual version, so you can
  always self-update.

- **Switching a primer collection could overwrite it with the previous
  collection's primers.** When you switched the active primer collection (or
  saved a designed primer into a different collection), the live primer list
  wasn't re-pointed at the new collection first — so the next save could
  replace the target collection's primers with the ones from the collection
  you came from. Switching now correctly loads the target collection's own
  primers, in both the agent API and the primer-save dialogs.

- **The same switch-clobber affected parts bins and experiment projects.**
  Switching a parts bin or experiment project (or moving a part / entry into a
  non-active one) had the identical stale-live-list bug — and because those two,
  unlike the plasmid library, had no launch-time self-heal, a failed switch
  could clobber the target for good. Switching now reverts cleanly on a write
  error, and both are rebuilt from the active bin/project at startup so an
  interrupted switch can't leave them inconsistent.

---

## [1.2.31] — 2026-07-21

### Bug fixes

- **Moving a primer into or out of the active primer collection (agent API) now
  works and stays consistent.** Through the `move-primer` endpoint, reassigning a
  primer to or from the collection that's currently active was either refused or
  left the live primer list out of step with the collection's saved copy — and
  the reassignment then silently undid itself on the next primer edit. Moves now
  go through the canonical save path, so the library and the collection always
  agree.

### Hardening

- **A primer can't be lost if a `move-primer` is interrupted by a disk error.**
  The destination collection is now written before the primer is cleared from its
  source, so a failure mid-move duplicates the primer (easily undone) instead of
  dropping it. Primer moves are also recorded in the event log for traceability.

---

## [1.2.30] — 2026-07-20

### Bug fixes

- **"Add to library" no longer blocks re-saving a plasmid you opened from that
  collection.** The destination picker added in v1.2.29 treated the plasmid's
  own existing name as a duplicate and disabled Save, so you couldn't update a
  library plasmid in place with the add-to-library shortcut. It now recognises
  the plasmid you're re-saving and lets the update through, while still catching
  a genuine clash with a *different* plasmid's name.

### Hardening

- **Babs keeps its persona on a small context window.** With saved memory notes
  (from `/remember`) and a nearly-full context, a long message could push Babs's
  own instructions out of the window and flatten its personality mid-chat. The
  budget that trims your message now counts those memory notes too, so the
  persona stays put — completing the context-accuracy work started in v1.2.29.
- **Babs's chat transcript can't grow without bound.** A long Agent-mode session
  records every ⚙ tool step for the export/reopen transcript; that list is now
  capped the same way the on-screen history already was, so a marathon
  autonomous run can't slowly pin memory, and reopening the Babs tab after a
  huge session is snappy again.

---

## [1.2.29] — 2026-07-19

### New features

- **"Add to library" now asks which collection.** The canvas add-to-library
  shortcut prompts for the destination collection, defaulting to the active one
  so the fast path stays a quick Enter — but now you can file a plasmid straight
  into any collection without switching to it first, and rename it in the same
  step.
- **The Sequencing screen stays open per sample.** After aligning one
  Plasmidsaurus sample it no longer closes; it confirms the alignment and waits
  for you to pick the next sample (matching the bulk-align and Sanger flows), so
  you can work through a whole run without reopening and re-selecting the zip
  each time. Esc / Close still exits when you're done.
- **Babs chat export includes the tool steps.** Exporting an Agent-mode
  conversation now writes the `⚙` tool calls Babs actually ran into the
  transcript (and restores them when you reopen the Babs tab), instead of
  dropping them so an agentic session read as plain chat.

### Hardening

- The `optimize-protein` scripting endpoint now returns the **CAI and GC%** of
  the optimized sequence — the same report-only metrics the Synthesis and Mutato
  panels already display. Additive; it never affects the emitted sequence.
- Scripting-API responses now all carry a uniform **`ok: true`** success flag —
  the read endpoints that previously omitted it are consistent with the rest.
  Purely additive: every existing result key and field is unchanged.
- **Babs's ❤ context meter is now accurate.** It reserved only the base persona,
  so it over-reported how much context was left whenever a plasmid was open, you
  had saved memory notes, or Agent mode was on; it now reckons with the same full
  prompt the model actually receives.
- A long unbroken token (a URL, a spaceless sequence) in a Babs chat bubble now
  wraps instead of running off the edge.

---

## [1.2.28] — 2026-07-18

### Bug fixes

- **Golden-Braid / MoClo domestication now catches a Type IIS site that forms
  across a fusion junction.** When you domesticate a region whose body is clean
  but whose boundary meets the cloning overhang to spell a forbidden site — e.g.
  an insert ending `…GGTCT` next to a `CGCT` overhang, which together read as a
  BsaI `GGTCTC` — the designer used to report success and hand back primers that
  would silently self-cut during the domestication or Level-1 assembly digest.
  The whole cloned region is now scanned (both overhangs, plus the nested
  external overhangs for a two-tier UPD vector), and the design is refused with
  the offending site and guidance to shift the region a few bases. The
  direct-synthesis "L0 Fragment" path already did this; its PCR-domestication
  twin now matches.
- **Restoring your lab notebook (Experiments) from a backup no longer silently
  reverts.** Settings → Restore-from-backup reported success, but the entries
  reappeared as the pre-restore set the next time you opened the Experiments tab
  — the restore wasn't written through into the active project. It now is, so
  the recovery sticks. (Library, primer, and parts-bin restores already behaved
  correctly; the experiments mirror was the one left out.)
- **Dates in the experiment-projects picker, the gel library, and the primer
  library now read as `JUL 11 2026`** instead of `2026-07-11`, matching the rest
  of the app.

### Hardening

- **Driving primer design or Golden-Braid assembly from the scripting API and
  the on-screen workbench at the same time no longer risks an intermittent
  crash.** Several internal caches (entry-vector detection, assembled-fragment
  digests, and primer melting-temperature / secondary-structure results) were
  read and updated without a lock, so overlapping API and UI work could collide
  and raise an error. They're now guarded, and the fragment cache no longer grows
  without bound when many digests fail. A newly-added custom enzyme can likewise
  no longer be briefly missed by a catalog lookup racing the save.
- **A vector's backbone is identified by its origin / resistance markers rather
  than by fragment size** in a few more part-classification and
  compatibility-check paths, so an entry vector whose dropout cassette is larger
  than its backbone is handled correctly — and a counter-selection cassette
  labelled "…selection…" is no longer mistaken for the backbone.
- The `align-plasmidsaurus-zip` scripting endpoint now counts against the
  heavy-operation limit like the other alignment endpoints, so a burst of
  alignment requests can't saturate the server.
- The codon-table "Build from CDS file" tab no longer stretches its input rows
  to fill the pane, keeping the browse / build controls in view.
- Primer binding on an un-annotated circular plasmid is now found consistently
  (the primer-attach step uses the same linear-vs-circular rule as the map).

---

## [1.2.27] — 2026-07-16

### Bug fixes

- **Domestication into a UPD vector whose dropout is larger than its backbone
  no longer mis-orients the part.** The entry-vector overhang resolver used to
  pick the dropout cassette by size, which handed back the *backbone's*
  overhangs (swapped) whenever a vector's visible-marker / counter-selection
  dropout outgrew its backbone — producing a reversed, non-functional L0 part
  that still reported success. It now identifies the dropout the same way the
  clone step does: by the absence of an origin / resistance marker.
- **The "L0 Fragment" self-cut warning now catches forbidden sites that form
  across a fusion junction.** A Type IIS site straddling an overhang↔insert
  boundary (e.g. an `AATG` fusion overhang + a `GTCTC` insert start spelling a
  BsaI `GGTCTC`) was missed because only the bare insert was scanned; the whole
  cloned region is now checked, and the flagged position points at the built
  fragment so you can find it. Applies to both the Synthesis button and the
  `design-synthesis-fragment` agent endpoint.

### Hardening

- `design-synthesis-fragment` now rejects ambiguous (non-ACGT / `N`) custom
  overhangs and grammar positions with blank overhangs, instead of returning an
  un-cloneable fragment.
- Gibson **Design overlaps** no longer claims success when a fragment is too
  short to carry its homology arms — it flags the still-invalid assembly — and
  it tolerates a malformed feature coordinate without crashing.

---

## [1.2.26] — 2026-07-13

### Bug fixes

- **Golden-Braid domestication now makes fragments that actually clone into a
  UPD entry vector.** When you domesticate into a two-tier UPD / pUPD vector —
  one whose Esp3I (BsmBI) cut exposes *external* fusion overhangs (e.g.
  `CTCG`/`TGAG`) that differ from a part's category overhangs (e.g. `AATG`/`GCTT`
  for a CDS) — the fragment now carries the external overhangs on the outside
  with the category overhangs **nested inside**, so it enters the vector on
  Esp3I and later releases the part on BsaI. Previously the category overhangs
  were used directly as the cut overhangs, so the fragment didn't match the
  backbone and wouldn't ligate. The fix is automatic — the Domesticator, the
  `design-gb-part` agent endpoint, and `domesticate-part` all read the
  configured entry vector's own overhangs and nest to match. Standard one-tier
  MoClo pUPD2 designs are unchanged.

### New features

- **"L0 Fragment" button on the Synthesis tab.** Ordering the DNA synthetic
  instead of amplifying it? Wrap the composed sequence in the correct nested
  overhangs for direct synthesis: pick a grammar position (Promoter / CDS /
  Terminator …) or type a custom 4-nt overhang, and the fragment comes back
  annotated and ready to order as a gBlock, so a single Esp3I cut drops it into
  your UPD entry vector as a proper L0 part. It's two-tier aware, and any
  internal Type IIS site in your insert is flagged so you can scrub it (via
  **Optimize**) before ordering.
- **New `design-synthesis-fragment` agent endpoint** (also reachable from
  Babs) — the direct-synthesis counterpart to `design-gb-part`: give it a
  sequence plus a grammar position or custom overhangs and it returns the
  nested, synthesis-ready fragment along with its overhangs, the target entry
  vector, and any internal-site warnings.

### Hardening

- The nesting layer ignores malformed (non-4-nt) external overhangs and falls
  back to the classic one-tier fragment, and the entry-vector overhang resolver
  degrades safely to one-tier — never raising — on an unparseable, extra-cut, or
  unknown-enzyme vector.

---

## [1.2.25] — 2026-07-12

### Bug fixes

- **Gibson tab no longer collapses the assembly lane.** The "Linearize at" row
  added last release had no fixed height and stretched to fill the source box,
  pushing the assembly lane and action buttons off-screen. The source-plasmid
  picker is now a compact height as well, so the linearize control, Add
  Fragment, the assembly lane with your staged fragments, and the topology /
  min-overlap settings are all visible together instead of buried under an
  over-tall picker.

---

## [1.2.24] — 2026-07-11

### New features

- **Gibson: linearize a plasmid where you want, and auto-design the overlaps.**
  The Constructor's Gibson tab now lets you open a circular plasmid at any base
  ("Linearize at") when you add it as a fragment — so a vector backbone starts
  exactly where you're joining it, not always at base 0 — and features that
  straddle the cut split cleanly at the ends. A new **Design overlaps** button
  then appends the homology arms so every junction reaches the minimum overlap:
  each downstream fragment gets a 5' tail copied from its upstream neighbour's
  3' end (the standard Gibson primer tail), which collapses back in the product
  so the result is your fragments joined seamlessly in lane order. It's
  idempotent — safe to re-run after reordering fragments or changing the
  minimum overlap.

---

## [1.2.23] — 2026-07-11

### Bug fixes

- **Agent display-setting changes now show up live.** When an external agent
  (or Babs) flips a display toggle through the API — the restriction-site
  overlay, connector lines, or the restriction min-length / unique-only filter
  — the open map now updates immediately, instead of waiting for you to toggle
  the same checkbox by hand.

### Hardening

- **Constructor checks the assembly before asking you to name it.** In the
  Golden Braid / MoClo Constructor, "Save To Library" now runs the real
  digest-and-ligate simulation *first* — if the parts can't actually clone (an
  extra enzyme site in the entry vector, terminal overhangs that don't match the
  vector's dropout), you see the error immediately instead of after typing a
  name. A green "READY TO CLONE" badge only ever meant the overhangs line up;
  now the whole simulation has to pass before the name prompt opens, and it runs
  off the UI thread so a heavy library doesn't freeze the screen.

---

## [1.2.22] — 2026-07-11

### New features

- **Agent API: export one plasmid's map.** A new `export-map-image` endpoint
  renders the currently-loaded plasmid's circular map to a `.png` or `.svg`
  file, so an external agent (or the `--agent` API) can grab a single map
  without bulk-exporting a whole collection. Same atomic, symlink-guarded write
  as the other exporters.
- **Agent API: `list-plasmidsaurus-items`.** The Plasmidsaurus order-list
  endpoint now also answers to the conventional `list-` name (the old
  `plasmidsaurus-items` still works).

---

## [1.2.21] — 2026-07-11

### New features

- **Type-to-filter every Constructor picker.** Following the Traditional
  source list, the **Gibson** source-plasmid picker and the **Golden Braid /
  MoClo parts palettes** now have a filter box too — start typing to narrow a
  large library or parts bin to what you want. Each filter is applied
  identically to what's displayed and to what a click selects, so the picked
  plasmid / part is always exactly the one on the highlighted row.

---

## [1.2.20] — 2026-07-11

### New features

- **Type-to-filter the Constructor's plasmid picker.** The Traditional-cloning
  source list now has a filter box — start typing a name to narrow a big
  library down to the plasmid you want, instead of scrolling a small window.
  The filter is applied identically to what's shown and to what a click
  selects, so the picked fragment is always exactly the one on the highlighted
  row.

---

## [1.2.19] — 2026-07-11

### Bug fixes

- **Renaming an experiment no longer wipes its notes.** Opening the lab
  notebook from the menu and renaming an entry from the list (without opening
  it first) used to silently blank that entry's body text and tags on save.
  Rename now preserves the full entry — only the title changes. (Deleting or
  moving an entry also no longer leaves the removed entry's text lingering in
  the editor.)
- **Opening "Enzyme Settings" no longer flips the restriction overlay on.** On
  a fresh profile the "Show RE sites" / "Show connectors" checkboxes showed
  checked while the overlay was actually off, and simply opening the tab turned
  it on with a toast. The checkboxes now match the real state.
- **Mutato's "Avoid sites (N)" count now updates on both tabs.** Changing the
  forbidden-enzyme set from the Amino-acid-swap tab now also updates the count
  shown on the Scrub tab (they share one set), so the label can't mislead.
- **The Attachments list clears when you switch entries** instead of briefly
  showing the previous entry's files, and its "Inserted?" column refreshes when
  you open the Attachments tab.

### Improvements

- **Babs chat fits narrow terminals.** The Corpus / Agent session toggles moved
  off the message line to their own row, so the input and the Send / Stop
  buttons no longer get squeezed or clipped on a small window; and a long model
  name can no longer shove the "answering… · Esc to stop" indicator off-screen.
- **Babs Background-Learning is stickier.** The Learn tab remembers your last
  topic across an app restart, gained its own **Stop** button (no more hunting
  for the job in the Paper-scraper tab), and reflects a Settings online-lookups
  toggle without reopening. The job bars re-sync on every tab switch.
- **Staleguard sweep.** Closing the Collections manager now refreshes the
  library's collections view even without loading (a deleted collection's row
  no longer lingers), plus the refresh-on-change hardening above.

---

## [1.2.18] — 2026-07-11

### New features

- **Much cleaner exported plasmid maps.** The circular map-image export
  (File ▸ Export map image, and the bulk exports) lays feature and
  restriction-site labels out far better: each label sits beside its own
  feature and its leader line stays short and near-radial, labels are stacked
  in order down each side so their leaders no longer cross, the font
  auto-shrinks so no label ever runs off the canvas edge, and dense clusters
  fan out with room to breathe instead of piling into one column with long
  crossing lines. A very dense map thins its labels evenly (keeping the spread)
  rather than overlapping them.

### Improvements

- **The virtual gel now renders the moment you open the Gel tab** in the
  Simulator, instead of showing a blank panel until you click "Run gel" — the
  pre-loaded ladder / lanes are visible right away.
- **The DNA composer status line now shows live GC%.** After a codon-optimize
  (or any edit) the GC content is recomputed and shown in the Synthesis DNA
  tab, so the key metric no longer disappears with the optimize toast.
- **The operon designer now shows the RBS it designed** for each gene (and the
  spacer length) in the results, so you can read/copy the actual Shine-Dalgarno
  sequence without exporting to the DNA tab first.

---

## [1.2.17] — 2026-07-11

### New features

- **The lab notebook now previews your attached photos inline.** Open an
  experiment's **Attachments** tab and the highlighted image — a gel, a plate,
  a scanned page — now renders right there in a preview box (Unicode half-blocks,
  so it works in any terminal, no special graphics support needed). Non-image
  files show a short "no preview" note instead. Previously you could only ever
  see the filename.
- **The command palette actually opens now — press `Ctrl+K`.** Fuzzy-jump to any
  tool by name ("blast", "constructor", "codon", "babs", "align"…) without
  hunting the menu bar. It had been silently shadowed by the Primer-Design
  shortcut and never opened; it now lists every workbench (including AUTOLAB,
  BABS, History, and the sequencing-alignment actions).
- **Press `o` to open a file.** The empty-canvas hint told you to "press o" but
  only `Ctrl+O` worked — plain `o` now opens the file picker too, matching the
  hint.

### Bug fixes

- **The circular map no longer vanishes on a normal-height terminal.** On
  windows around 28–30 rows tall the flagship map was being replaced by a bare
  "Window too small" message; it now renders (a little smaller) down to much
  shorter windows, and when the window genuinely is too small it tells you to
  **press `F2` for a full-screen map** instead of just going blank. A split you
  saved on a big monitor can no longer squeeze the map off a smaller laptop
  screen.
- **Four dialogs that rendered as borderless, see-through text now have proper
  boxes.** The HMM-database manager, the custom-enzyme-list editor, the
  new-primer-collection prompt, and the HMM add/edit form all floated
  unreadably over the dimmed canvas — they're now centered, bordered dialogs
  with a title bar like every other modal.
- **The construction-history header shows your plasmid's real name** ("FFE 2
  ENTRY A1") instead of the underscored GenBank LOCUS ("FFE_2_ENTRY_A1").
- **Dates in the Parts Bin, primer-collection, and Experiments lists now read
  "JUL 11 2026"** instead of the ambiguous ISO "2026-07-11", matching the rest
  of the app.
- **The bottom shortcut bar no longer clips on an 80-column terminal.** It was
  showing twelve hints and cutting off the rightmost ones (including Help and
  Quit); it's trimmed to the core set, with the full list still in `?` Help.
- **History detail no longer prints "createDocument (createDocument)"** — the
  operation name is shown once.
- **Alt+H now opens the construction history from the keyboard** (it was a dead
  keystroke), and **AUTOLAB got a keyboard shortcut** (`Alt+U`).
- **Long plasmid names in the map centre get a "…" instead of a hard cut**, and
  the two online-lookup toggles in Settings no longer truncate mid-word.

### Hardening

- **Content that used to clip now scrolls.** Primer-design results, the operon
  design summary, the Babs write-approval lists, the sequencing verification
  report, and the Parts / Feature-library / Synthesis button rows now scroll
  when they overflow instead of hiding rows or buttons off-screen.
- **Narrower terminals are handled better** in the Primer-design workbench
  (its two-page layout now fits ~90-column windows and scrolls below that) and
  the Constructor's Golden-Braid validation box shows more at once.
- **`Ctrl+Shift+C` no longer collides** between "copy bottom strand" and "clear
  marks" on terminals that report the distinct key.
- **Dependencies refreshed** to the latest verified releases (textual 8.2.8,
  Pillow 12.3.0); biopython, edlib, and pyspellchecker stay deliberately pinned
  for wheel-availability and conda-forge reasons.

---

## [1.2.16] — 2026-07-10

### New features

- **Cleaner, more readable labels on exported plasmid maps.** The circular
  map-image export now draws a feature's name **right on its arc** — rotated to
  follow the curve — whenever the name fits, so the big obvious features read at
  a glance without a leader line. Names too long for their arc sit just outside
  the circle on short, non-crossing leaders, and every outer label's text now
  **auto-shrinks to stay inside the image** instead of ever running off the
  edge. A long plasmid name that won't fit inside the ring drops neatly **below
  the map** rather than crowding the centre, and very dense plasmids thin their
  outer labels down to what actually fits (the overflow is dropped, not piled
  into an unreadable smear). Applies everywhere maps are exported — single map,
  marked-plasmid batch, and whole-collection bulk — in both PNG and SVG.

---

## [1.2.15] — 2026-07-10

### Bug fixes

- **The in-app help (`?`) now shows only shortcuts that actually work on your
  terminal — and it's reorganised.** The reference had been advertising keys
  that silently don't fire on most terminals: redo as *Ctrl+Shift+Z* (now
  **Ctrl+Y**), the history viewer with a *Ctrl+H* alias (now **F6**), and Add to
  Library as *Ctrl+Shift+A* (now **Alt+K**). It's also regrouped by task from
  basic to advanced — Getting around → Files & library → Select & copy → Edit →
  Cloning & analysis → menus → diagnostics — and now documents the library
  mark / move / copy keys and the circular-map image export. The bundled
  keybinding and getting-started docs were brought in line to match.

---

## [1.2.14] — 2026-07-10

### New features

- **Export any plasmid's circular map as a publication-quality image.** File →
  *Export map image* renders the map you're
  looking at as a **PNG or SVG**: feature arrowheads with leader-line labels, a
  restriction-site tick ring, and the plasmid name + length in the centre — the
  same layout as the on-screen map, at any size from 300 up to 6000 px. Turn on
  a **transparent background** to drop the map straight onto a figure or slide,
  or toggle the labels and cut-site ring off for a cleaner picture. SVG comes
  out as true vector art (scales to any size, edits in Illustrator/Inkscape);
  PNG is rendered oversized and smoothly downscaled so the curves stay crisp.
- **Export a whole batch of maps at once.** Mark plasmids in the library and
  press **p** to save every one as its own map image in a folder you pick, or
  choose **PNG** / **SVG** in File → *Export collection (bulk)* to render an
  entire collection. Big plasmids are scanned for cut sites on a background
  thread, so the app stays responsive, and one plasmid failing never aborts the
  rest of the batch.

### Bug fixes

- **Several keyboard shortcuts now work on every terminal.** Many terminals
  (GNOME/Ptyxis, macOS Terminal, most non-kitty emulators) can't tell
  **Ctrl+Shift+<letter>** apart from plain **Ctrl+<letter>**, and they deliver
  **Ctrl+I** as Tab — so a handful of shortcuts silently did the wrong thing or
  nothing at all. Each now has a shortcut that works everywhere:
  - **Add to Library** was Ctrl+Shift+A, which those terminals turned into
    Ctrl+A = *Select all*. It's now **Alt+K** ("keep"). It's also right there in
    the **File** menu.
  - **Clear marks** in the library (and the Babs model list) was Ctrl+Shift+C,
    which collapsed onto Ctrl+C. Just press **c** now — the mark list clears.
  - **Attach image** in the Experiments notebook was Ctrl+I, which is the Tab
    key — so it just moved focus. It's now **Alt+I** (the toolbar button still
    works too).
  - Where a shortcut was already backed by a working key, nothing changes:
    bottom-strand copy stays on **Alt+C**, redo on **Ctrl+Y**, construction
    history on **F6**. The old combos still work as bonus aliases on terminals
    that support them.

---

## [1.2.13] — 2026-07-08

### New features

- **Zoom out in the Synthesis DNA tab to see the whole fragment.** Press **−**
  to zoom out (and **+** to zoom back in, **0** to reset) — just like the main
  app's linear view. Zoomed out, the editor shows a compact overview: every
  feature and restriction site as a labeled colored block along a position
  ruler, so you can take in a long fragment at a glance. Click any column to
  jump straight back to 1:1 editing at that base.

---

## [1.2.12] — 2026-07-08

### New features

- **Click a restriction-enzyme name in the Synthesis DNA tab to highlight its
  cut.** With cut sites revealed (press **R**), clicking an enzyme's name now
  highlights its recognition site plus — for Type IIS enzymes (BsaI, BsmBI,
  BbsI, …) — the spacer and the staggered overhang out to the actual cut,
  computed from the surrounding sequence, exactly like the main sequence viewer.
  Inserting a Type IIS site still inserts just the recognition sequence; the cut
  and spacer are shown relative to wherever it lands.
- **Synthesis DNA selection now matches the sequence viewer.** Ctrl+click extends
  a selection (a reliable stand-in for Shift+click, which some terminals eat),
  and Ctrl+←/→ slides the whole selection one base at a time — on top of the
  existing Shift+click, drag, and Shift+arrow selecting.

### Bug fixes

- **Saving a feature to the library from the Synthesis DNA tab now updates the
  list.** "Save to Library" in Add Feature persisted the feature but didn't
  refresh the right-hand feature list (or, previously, didn't save it at all);
  it now saves and the list updates immediately.

---

## [1.2.11] — 2026-07-08

### Bug fixes

- **Pasting one annotated sequence after another no longer merges their
  features.** In the Synthesis DNA and Protein tabs, pasting a second annotated
  region right after the first used to stretch the first feature so it ran
  underneath the newly pasted bases. Each pasted region now keeps its own
  feature cleanly. (Pasting *into* an existing feature still grows that feature,
  as before.)

---

## [1.2.10] — 2026-07-08

### New features

- **The workbench menu bar is now a true tab bar.** Switching from one full-screen
  workbench to another (Synthesis, Babs, Autolab, Simulator, Sequencing,
  Experiments, History, Features, Parts, Primers) via the menu bar now **closes
  the one you're leaving** instead of stacking screens on top of each other — so
  you can hop between tools freely without a growing pile of open screens. Each
  tab keeps its own work across the switch (your Synthesis fragment, your Babs
  chat, your Autolab plate). Dialogs (BLAST, Settings, Enzymes, Constructor,
  Mutato) still open as overlays on top of the current tab, as before. Babs and
  Autolab now behave exactly like the Synthesis workbench in this respect.

---

## [1.2.9] — 2026-07-08

### New features

- **The main menu bar now stays on the Synthesis workbench.** You can jump
  straight to another tool (Parts, Constructor, BLAST, …) from inside Synthesis
  without closing it first — click the menu and come right back; your work is
  still there. Clicking Synthesis again just returns to the open workbench
  rather than stacking a second one.

- **Leaving Synthesis no longer nags you to save.** Because your DNA / Protein /
  Operon work now persists across leaving and returning, closing the workbench
  (Esc or Close) just closes it — the old "save / abandon / cancel" prompt is
  gone. Use **Save** to write the fragment to your library (as a linear
  synthetic fragment); use **Clone Fragment** for the cloning workflow that also
  files a parts-bin entry.

---

## [1.2.8] — 2026-07-08

### Bug fixes

- **Fixed the Synthesis workbench appearing to hang when reopened.** In 1.2.7
  the workbench kept its session by reusing one screen; on some terminals the
  reopened screen came back blank/unlaid-out and looked frozen. It now opens a
  fresh screen each time (which always renders) while still restoring your DNA /
  Protein / Operon work, so persistence is kept without the freeze.

### Hardening

- **The app now auto-captures a diagnostic trace if it ever stalls.** If the UI
  stops responding for a few seconds, SpliceCraft writes every thread's stack to
  `logs/splicecraft.stacks.log` and notes it in the main log — so a "the app
  hung" report carries the evidence to pinpoint it, without you needing to run
  anything by hand.

---

## [1.2.7] — 2026-07-08

### New features

- **Deleting a highlighted feature in the Synthesis editor no longer nukes the
  DNA it labels.** Click a feature to highlight it and press Delete: the first
  press removes just the annotation and keeps the exact bases highlighted; a
  second Delete then removes those bases. Works on the DNA and Protein tabs.

- **Synthesis data survives leaving and returning.** The Synthesis workbench now
  keeps one session, so navigating to another menu and back preserves your DNA /
  Protein / Operon work (and the toolbar). The **Clear** button remains the
  explicit way to wipe the active sub-tab. (Switching between the DNA / Protein /
  Operon sub-tabs already preserved data.)

### Bug fixes

- **Opening a plasmid with a malformed feature colour no longer crashes the
  view.** A hand-edited or exported `.gb`/`.dna` whose feature colour was a
  3-digit short hex (`#8c8`) or otherwise invalid could crash the sequence panel
  when it painted. Short-hex colours are now expanded (`#8c8` → `#88cc88`) and
  anything unparseable falls back to a neutral colour, so the record always
  renders.

---

## [1.2.6] — 2026-07-08

### Bug fixes

- **Synthesis editor: clicking a feature after scrolling right now works.**
  Once you panned a long fragment to the right, clicking a feature's lane art
  stopped highlighting it (and cursor clicks landed at the wrong base) — the
  click math was double-counting the horizontal scroll. Fixed on both the DNA
  and Protein tabs; clicks are now position-perfect at any scroll offset.

- **No more phantom selections from clicking/dragging off the sequence.**
  Clicking or drag-selecting on a feature lane, the 5'/3' end markers' padding,
  or the blank space above/below the strand used to move the cursor or start a
  stray highlight. Now only the actual sequence row is a cursor/selection
  surface (feature lanes still highlight the whole feature on click); a drag
  started off the sequence does nothing.

### New features

- **Ctrl+C in the Synthesis tab copies the editor's own selection — byte-for-byte,
  with its features.** Previously Ctrl+C there fell through to the main-canvas
  copy and grabbed the wrong (or an empty) selection. Now it copies exactly the
  selected bases (DNA) or residues (Protein) and carries the selection's
  features/motifs, so pasting back into a SpliceCraft editor re-lays the
  annotations over the pasted sequence.

### New features

- **Synthesis composer: features you paste in are now editable, just like on
  the main sequence viewer.** On both the **DNA** and **Protein** tabs, click a
  feature's stripe to highlight the whole feature, and **double-click it** (or
  press **Enter** with the cursor inside it) to open the editor and change its
  label, type, color, strand, or notes. Previously a click only moved the
  cursor and pasted features could only be viewed, not touched.

- **Press `R` to reveal restriction cut sites in the Synthesis DNA editor.**
  The same overlay the main sequence viewer toggles now works while you compose
  a fragment — it respects your active enzyme collection and refreshes as you
  edit. Press `R` again to hide it. (On the Protein tab `R` still types
  arginine.)

- **Undo / redo in the Synthesis tab.** `Ctrl+Z` reverts typed bases, deletes,
  pastes, inserted sites, and feature edits; `Ctrl+Y` redoes them. Each tab
  (DNA / Protein) keeps its own history, and loading or starting a new fragment
  begins a fresh one so undo can't reach into a different document.

- **Insert Site now drops a real, labelled feature you can point either way.**
  Inserting a restriction site (Ctrl+R / the Insert Site button) stamps a
  hot-pink `protein_bind` feature named for the enzyme, with a direction arrow —
  so the site is visible and editable, not just bare bases. The Insert Site
  dialog has a new **Direction** picker: **Forward ▶** inserts the recognition
  sequence as shown; **Reverse ◀** inserts its reverse-complement (so a
  directional Type IIS enzyme like BsaI cuts the other way) and draws the arrow
  ◀. For a palindromic site the bases are identical either way and only the
  arrow flips.

### Bug fixes

- **Inserting a restriction site at the 3′ end of a DNA fragment no longer
  vanishes into the neighbouring feature.** When a feature ended exactly at the
  last base (e.g. a loaded CDS filling the whole fragment), an inserted site's
  bases were being absorbed into that feature's coloured stripe — so the site
  showed up when added at the 5′ end but seemed to do nothing at the 3′ end.
  Inserted sites now stay standalone at either end.

---

## [1.2.4] — 2026-07-08

### Bug fixes

- **Agent-API reference: corrected which endpoints skip the `data` envelope.**
  The reference (and the v1.2.3 note) called `/tools` the *sole* endpoint
  served ahead of the response envelope — but the unauthenticated `/healthz`
  readiness probe is envelope-free too. Both return bare bodies with **no
  `data` field** (and no `_stale` daemon-staleness warning); those fields
  appear only on **authenticated** responses. A client that trusted the docs
  and unconditionally read `data` on `/healthz` would have hit a missing
  field — the reference now names both endpoints and spells out the rule.

### Hardening

- **Wire-level regression guard for the response envelope.** Added an
  end-to-end test that drives the real socket and confirms `/tools` and
  `/healthz` stay bare while an authenticated endpoint carries `data`, so a
  future refactor can't silently push the ~150 KB `/tools` self-describe
  corpus (or the `/healthz` probe) through the envelope. The previous guard
  exercised only the handler in isolation — below the dispatcher layer that
  adds `data` — so it could not observe the served response.

---

## [1.2.3] — 2026-07-08

### New features

- **Agent API: `list-features` endpoint alias.** The loaded-record feature
  listing is now reachable as `list-features` as well as `features`, matching
  the `list-*` naming every other listing already uses (`list-parts`,
  `list-collections`, `list-primers`, …). Scripts and AI agents that follow the
  convention no longer hit a 404 guessing the name. Both names resolve to the
  same handler and appear in `/tools`.

### Housekeeping

- Clarified in the agent-API reference that the unauthenticated `/tools`
  discovery endpoint intentionally returns a bare `{endpoints: [...]}` (it is
  served ahead of the response envelope), the one documented exception to the
  universal `data` field — so no client special-cases it as a gap.

---

## [1.2.2] — 2026-07-07

### Performance

- **Snappier feature navigation on the circular map.** Tabbing through features
  (or clicking between them) on a plasmid with many annotations no longer
  redraws the whole map each time — it re-tints a cached base image and repaints
  only the selected feature. On a 300-feature construct that's roughly **6×
  faster** (now sub-millisecond), so navigation stays fluid on dense assemblies
  and large contigs. The map is pixel-identical to before.

### Bug fixes

- A (very rare) open reading frame spanning the *entire* plasmid now draws as a
  near-full-circle arc instead of collapsing to a zero-length mark on the map.

---

## [1.2.1] — 2026-07-07

Fresh whole-codebase audit sweep — data-safety, correctness, and UI polish.

### Bug fixes

- **Restore-from-backup now sticks.** Restoring your plasmid library, primers,
  or parts bin from a backup used to *appear* to succeed and then silently
  revert to the pre-restore state on the next launch (those files mirror your
  active collection, which the restore never updated). The restore is now
  written through into the owning collection, so your recovery is permanent.
- **No more spurious "restriction scan failed" errors.** When the app and the
  automation (agent) API ran restriction scans or part-classification at the
  same time, an internal cache could momentarily trip and surface a failed
  scan, a failed cloning step, or a 500 from the API. The shared scan caches
  are now properly serialized.
- **A double digest with two enzymes cutting the exact same position** no
  longer produces a wrong fragment set (and a wrong clone).
- **A corrupt custom-enzyme entry** with a blank recognition site no longer
  floods every plasmid with a phantom cut at every base — it's skipped.
- **Your last preference toggle before quitting** can no longer be dropped in a
  rare timing window on exit.
- **Codon tables and lab-notebook entries** edited from the API and the app at
  the same moment can no longer stomp on each other's save.
- **Sequencing-QC coverage summaries** no longer vanish entirely when a single
  row carries a non-finite value.

### New features

- **Codon optimizer targets alternate genetic codes.** Optimizing a protein for
  a host that reassigns codons (e.g. *Mycoplasma*, ciliates, mitochondrial
  codes) now handles those reassignments and picks a real stop codon for that
  host, instead of silently emitting a standard-code gene that would
  mistranslate. Available via the new `transl_table` option on the
  `optimize-protein` API.

### UI polish

- Modal panels now draw their background from the shared theme, so they stay
  consistent (and correct if you switch your terminal's theme).
- Fixed two picker dialogs whose titles were hard to read (light text on a
  light banner).
- Rounded dialog borders in the BABS and AUTOLAB screens now match the app's
  square-border style.
- "Save to Library" is spelled consistently everywhere; two dialogs had their
  Save/Cancel buttons put back in the standard order; the spell-check and a few
  other wide dialogs now fit an 80-column terminal.

### Hardening

- The NCBI fetch path can no longer hang a worker when several fetches run at
  once (a process-global timeout race), and is now concurrency-capped.
- Malformed `.ab1` traces and adversarial per-base TSV values fail gracefully.
- Closed a defense-in-depth gap where a crafted XML declaration could smuggle an
  entity-expansion payload past the parser; internal error responses no longer
  echo filesystem paths.

---

## [1.2.0] — 2026-07-07

### New features

- **Background Learning — teach Babs about a topic.** A new **Learn** tab in the
  BABS screen (and matching agent commands) grows Babs' knowledge about a
  *specific* subject on demand. Give it a topic and a paper budget; it runs a
  focused, **drift-resistant** crawl of open scientific databases — seeding from
  open-access search, scoring every candidate for how on-topic it is, and only
  following a paper's citations when that paper is *strongly* on-topic, so it
  digs deeper into your subject instead of wandering off into adjacent fields.
  Each topic gets its own isolated corpus, with a live status readout
  (kept / fetched / dropped / frontier) and a scored "kept papers" table; it also
  pulls in open-licensed web pages, not just journal articles. Only short topic
  search-strings ever leave your machine — never your sequences — and it stays
  behind the same human-armed "Allow Babs online database lookups" switch.
  Drivable over the agent API too (`learn-start` / `-status` / `-results` /
  `-list`).

- **Babs remembers across sessions.** Tell Babs a durable fact with
  **`/remember <fact>`** and it's loaded into every future conversation;
  **`/memory`** shows what she's holding. Memories are plain, hand-editable
  notes, kept separate from crawled documents — so you can read, edit, or prune
  them yourself.

### Hardening

- A learning session is budget-bounded and cancelable, and never holds a global
  lock for the length of the crawl — so it can't stall Babs' other background
  work or wedge on the first paper it keeps.
- A session that's killed or crashes reports as **stopped** rather than looking
  like it runs forever; launching the same topic twice is refused instead of
  racing itself; and a malformed page or resume file can't abort a whole crawl.
- Generated topic definitions are fully sanitised and every session file read is
  size-capped, so neither a crafted topic nor an oversized file can misbehave.
- The live status readout, the kept-papers list and the session list all shrug
  off a corrupt or half-written session file — a bad line is skipped, not fatal —
  and Babs' persistent memory still loads if a hand-edit leaves an odd byte in the
  notes file, so neither can interrupt a chat.

---

## [1.0.126] — 2026-07-06

### New features

- **Babs can do more, in one go.** In Agent mode she can now run a **batch of
  steps in a single turn** instead of one action per turn — so a multi-step job
  (look something up, make several edits, then check the result) finishes in one
  pass, and long autonomous tasks get more room to complete. In the default
  ask-mode a single approval lists every change so you okay the whole batch at
  once; physical robot moves still confirm one at a time, and the whole-workspace
  wipe stays off-limits to her.

- **Babs searches the web on her own — and faster.** When you ask Babs to look
  something up online in Agent mode, she now reliably calls her own search tools
  instead of telling you to run a command and feed it a URL yourself. Two changes
  make that dependable. First, **agent turns automatically run on a fast,
  tool-capable model** (qwen2.5:7b by default) even when you chat with a big,
  slower model — so a lookup that used to take minutes on a large local model
  finishes in a fraction of the time, while your chosen model keeps handling
  ordinary chat. Pin or disable it with the new **`/agentmodel <name>|chat|auto`**
  command.

- **Babs points you to Agent mode when you need it.** Ask a lookup-type question
  ("search for…", "look up … online", a URL) while Agent mode is **off** and Babs
  now reminds you (once) to switch it on so she can actually search — rather than
  answering from memory or improvising a manual workaround. If Agent mode is
  **on** but the model answered a lookup without searching, she flags that the
  model may not tool-call reliably and suggests one that does.

## [1.0.125] — 2026-07-06

### New features

- **Find your OT-2 on the network.** AUTOLAB's Deck tab has a new **Find Robots**
  button that scans your network (and USB) for Opentrons OT-2 robots and lists what
  it finds — name, address, how it was reached, model, and firmware — in a
  pick-and-connect window. Choose one and SpliceCraft fills in the host and connects.
  Tick **Auto-connect to first** to search and connect to the first robot found in a
  single click, skipping the list. No more hunting for the robot's IP address by hand.

- **The deck is drawn to scale.** The AUTOLAB deck diagram now draws each slot at the
  real robot slot's rectangular proportions instead of stretching bays into thin
  strips — the whole deck sizes to your terminal and stays centred, so it reads like a
  true top-down picture of the robot at any window size.

### Hardening

- **Robot discovery is bounded and safe.** A scan now only ever probes robots on your
  own local network, reads just a small amount from each host, and can't run forever
  if a host stalls — so a misbehaving or hostile device answering on the robot port
  can't slow the scan down or make SpliceCraft reach off-network. Your saved robot
  address is still contacted directly as before.
- **Clicking the empty margin beside the deck does nothing.** With the deck now
  centred, clicks in the blank space to either side are ignored instead of opening a
  labware picker for an edge slot.
- **Your robot connection sticks.** The **Auto-connect to first** toggle and the
  address of the robot you last connected to now survive closing and reopening AUTOLAB
  instead of resetting.

## [1.0.124] — 2026-07-06

### New features

- **Live OT-2 telemetry in AUTOLAB.** The Deck tab now shows the robot at a glance
  while it works: a **connection badge** (self-updates every few seconds), a live
  **status panel** (name / firmware, rail-light + door + motor state, the attached
  pipette and its volumes, deck calibration), a determinate run **progress bar with
  ETA**, and a prominent **fault banner** the instant something goes wrong. The run
  log no longer floods — it records state changes and faults, not a full snapshot
  every second.
- **The AUTOLAB deck looks like the robot.** The Deck tab now draws the OT-2 deck as
  a single top-down diagram — the 11 slots plus the fixed trash as one connected grid
  of boxes in the physical layout (10/11/12 across the top … 1/2/3 along the bottom),
  each bay colour-filled by what sits on it (tips, labware, the library-bound plate,
  empty, or trash) and labelled with its slot number and contents. The whole deck
  scales with your terminal, and you still click a bay to place or clear its labware.
- **Rail-light + motor controls.** New **Lights On / Lights Off** and **Disengage
  Motors** buttons on the AUTOLAB Deck tab (disengage frees the gantry to be moved by
  hand; it's refused while a run is active). The same controls are now reachable from
  the agent API and Babs as the `ot2-lights` and `ot2-disengage` endpoints — so an
  assistant can turn the robot's lights off for the night or release the motors.
- **The rail lights signal a live run.** When a run starts the robot's lights come on
  as a "the gantry is moving" indicator, then return to their previous state when it
  finishes.
- **Babs knows what's on screen.** The assistant is now told about the plasmid you
  currently have open (name, length, topology, features) with every message, so
  "domesticate this plasmid" or "what's in the construct" just work without it having
  to look it up first.

### Hardening

- **A run that overruns its time limit is now stopped.** Previously, if a run took
  longer than the 30-minute ceiling, SpliceCraft stopped watching but the robot kept
  moving. It now halts the run on the robot before reporting the timeout — and,
  likewise, if monitoring hits an unexpected error mid-run, the run is halted rather
  than left moving unwatched.
- **Sturdier against odd robot responses and untrusted files.** A malformed reply
  from the robot can no longer crash a status read or a run monitor, and a crafted
  feature label in an opened plasmid can't smuggle text into Babs's context — robot
  inputs are dict-guarded and bounded, and injected labels are sanitised.
- **A run won't start with the wrong pipette.** Before moving, SpliceCraft checks that
  the pipette the protocol needs is actually attached on the right mount — a mismatch
  is caught up front instead of failing mid-run at the first tip pick-up.
- **Door-open interlock.** If the robot's door-safety switch is enabled and the door
  is open, a run is refused with a clear message rather than stalling once it starts.
- **Babs always asks before the robot moves.** Physical-motion commands — run, home,
  position-check, disengage, and resuming a paused run — now prompt for confirmation
  even in hands-off "auto" autonomy, so the model can't actuate real hardware
  unattended. Zero-motion controls (lights) and run-halting controls (pause/stop)
  still follow the autonomy setting.

---

## [1.0.123] — 2026-07-04

### New features

- **AUTOLAB can move the gantry safely (new "Calibrate" tab).** A **Position check**
  tours the deck — the pipette moves *above* each loaded labware's wells so you can
  verify alignment — with NO aspirate, dispense, or tip pick-up: the plunger is never
  actuated and the pipette never descends into a well. Plus a **Home gantry** button
  and a **calibration status** readout (deck + per-pipette offset + tip-length). Also
  driveable headlessly via the `ot2-position-check`, `ot2-home`, and `ot2-calibration`
  agent endpoints.
- **Labware offsets.** Set a per-slot x/y/z correction (Calibrate tab) that is applied
  to every run's motion, so dispensing lands where it should — then run a position
  check to see whether the offset is right. Offsets travel with a saved protocol.
- **Runs are gated on pipette calibration.** A liquid run now refuses to start if a
  mounted pipette has no offset calibration, and points you to the Opentrons App to
  calibrate. A position check still runs uncalibrated — that's how you verify
  alignment before calibrating.

### Hardening

- **Labware offsets are capped at ±5 mm.** An out-of-range value (a fat-fingered or
  sign-flipped offset) is now rejected up front — both in the Calibrate tab and at
  run time — instead of silently driving the pipette below the well top. Offsets are
  fine corrections; a larger discrepancy means the labware needs re-seating.
- **A run fails safe when calibration can't be confirmed.** If the robot's pipette
  read hiccups, a liquid run now blocks ("calibration unknown — retry") rather than
  proceeding, and the calibration-status `ready` verdict is honest about a
  never-calibrated (identity) or unknown deck.
- Homing is refused while a run is in flight; the position-check validates its deck
  slots and bounds its move list; and a malformed host returns a clean error.

---

## [1.0.122] — 2026-07-04

### New features

- **AUTOLAB live run controls.** Pause, Resume, and Abort a running OT-2 protocol
  straight from the workbench — the manual counterpart to the automatic
  stop-on-fault. A live one-line readout shows the run status, the current step and
  well, how many commands have run, and elapsed time. Also available headlessly via
  the new `ot2-run-control` agent endpoint.
- **Plate ↔ library linking (new AUTOLAB "Library" tab).** Bind a deck plate or
  tube rack to a plasmid collection — its wells fill A1, A2, … with your plasmids,
  so transfers reference *plasmids*, not bare coordinates. Cherry-pick (or replate a
  whole collection) into a destination plate with one click. The agent API gains
  `ot2-plate-map` to compute the same well→plasmid map headlessly.
- **Concentration normalization.** Enter per-well concentrations and a target — a
  fixed DNA mass (ng) or a target concentration (ng/µL) — and AUTOLAB builds the
  sample (and diluent) transfers to hit it, honouring the pipette's volume floor and
  flagging any sample too dilute or too concentrated to reach target. Also available
  as the `ot2-normalize` agent endpoint.
- **Log a build to the lab notebook.** "Log to notebook" records an OT-2 plate build
  — which plasmid went to which well, at what volume, on which robot — as an
  Experiments entry, cross-linked to the library plasmids it touched.
- **Pre-flight resource summary.** Compiling a protocol (and `ot2-compile`) now
  reports how much liquid each source well must hold — so you know what to load and
  whether a well will run dry — plus a rough time estimate for the run.

### Hardening

- **Normalization won't silently ship an undiluted plate.** If you set a target
  concentration (or a fixed mass with a final volume) but leave the Diluent well
  blank, the tool now refuses and tells you to set one — previously it built a
  plate with only the concentrated sample while the preview claimed it hit target.
  The `ot2-normalize` agent endpoint returns the same warning.
- **Cherry-pick / normalize warn on overflow.** When there are more samples than
  destination wells, you now get a "N not placed" warning and an accurate count,
  instead of the extras being silently dropped.
- **A reloaded bound plate works immediately.** Loading a saved protocol whose plate
  was linked to a collection restores the link, so cherry-pick / normalize work
  without re-binding.
- **Fixed-mass over-fill warning.** Normalizing to a fixed mass with a final volume
  now warns when the stock is too dilute to fit that mass in the well.
- Input hardening across the new surface: a cap on normalization item counts,
  validation of min/max/resolution volumes, path-safe run ids for the run controls,
  and malformed well names (e.g. superscript digits) handled instead of crashing.

---

## [1.0.121] — 2026-07-03

### Hardening

- **OT-2 designer edge-case sweep.** A fresh audit of the new OT-2 protocol
  designer tightened a batch of edge cases:
  - Two deck slots can no longer share a nickname — the picker auto-suffixes and
    tells you — so a slot's labware can't be silently dropped from the compiled
    protocol.
  - `delete-protocol` / `delete-custom-labware` now delete a **single** item
    (optionally scoped to a `collection`) and match case-insensitively, instead of
    stripping every same-named item across all collections.
  - A malformed or hand-edited protocol (wrong types for `tips` / `labware` /
    `transfers`) loads with a clean message instead of crashing, and
    out-of-range or trash-slot labware in a loaded plan is dropped rather than
    reaching the robot.
  - Non-finite grid dimensions (inf/NaN) in the custom-labware designer are
    clamped instead of erroring, and the save-protocol / save-custom-labware
    endpoints enforce a per-item size cap.
  - Live robot status/analyze no longer cancel the UI's tracking of an in-flight
    physical run.

---

## [1.0.120] — 2026-07-03

### New features

- **OT-2 protocol designer with an interactive deck.** The AUTOLAB tab is now a
  three-panel workbench — **Deck**, **Designer**, and **Labware**. The Deck is a
  clickable slot grid: click a slot to choose its labware (or clear it) from a
  picker that can also jump you straight to the Labware tab to define something
  new. The **Designer** builds an ordered sequence of steps — transfer,
  distribute (one source → many wells), consolidate (many wells → one), mix,
  delay, pause, and comment — where a bare well like `A1` uses your src/dst and
  `nick:A1` targets any slot's labware by its nickname. Transfers can carry
  mix-before/after, blow-out, and touch-tip.
- **Custom labware designer.** The Labware tab keeps a library of your own
  labware and generates a valid Opentrons definition from a simple grid form
  (name, rows, columns, spacing, depth, volume) — a tube rack, well plate, or
  reservoir the OT-2 doesn't ship by default. Custom labware drops onto the deck
  and compiles into the protocol like any built-in. (Always analyze on the robot
  before running — the grid geometry is generic, not a calibration.)
- **Protocol library.** Save a whole design as a named protocol, load it back,
  and rename, move, or delete it — organised into named collections, just like
  plasmids, primers, and enzymes. Saved protocols and custom labware are backed
  up, restorable from Settings, and swept by Master Delete.
- **Scriptable protocol + labware libraries.** New agent-API endpoints manage
  both stores headlessly: `list-protocols` / `get-protocol` / `save-protocol`
  (validates the plan) / `delete-protocol` and the `*-protocol-collection` set,
  plus the matching `*-custom-labware` and `*-labware-collection` endpoints.
  `ot2-compile` still accepts either a simple `transfers` list or a multi-step
  `steps` sequence, and a plan's labware entry can now embed a custom
  `definition`, so older calls keep working unchanged.

---

## [1.0.119] — 2026-07-03

### New features

- **Drive an Opentrons OT-2 from SpliceCraft.** A new **AUTOLAB** toolbar item
  opens a plate-prep workbench: lay out a pipette and labware on deck slots,
  build a list of well-to-well transfers with volumes, and compile them into a
  ready-to-run Opentrons protocol. Analyze the plan on the robot itself (its
  built-in simulate — no motion), watch the robot's live state, and — once you
  tick **Arm** — run it on the bench. The same workflow is scriptable through
  four new agent-API endpoints (compile, analyze, status, run).
- **Live crash monitoring for OT-2 runs.** During a run SpliceCraft polls the
  robot's full state — pipette health, motor engagement, deck calibration,
  module sensors, and the current or failed command — and flags a fault the
  instant it appears, halting the run and reporting what failed and where. A
  physical run is gated behind a clean analysis, a healthy-robot pre-flight
  check, and an explicit confirmation, so the gantry never moves by accident.

### Bug fixes

- **Escape reliably backs you out.** Pressing Escape now unwinds every open
  dialog and sub-dialog back to the main screen, so you can no longer get stuck
  in one that didn't handle the key.

### Hardening

- The OT-2 transfer planner refuses nonsensical input before it can reach the
  robot: non-numeric, negative, non-finite (Infinity / NaN), or implausibly
  large volumes; more transfers than any real run; and oversized protocols —
  and deck labware with awkward names can no longer collide in the generated
  protocol.

---

## [1.0.118] — 2026-07-03

### New features

- **Synthesis-readiness check.** A new `lint-synthesis` scripting endpoint
  pre-flights a construct before you order or assemble it: it flags internal
  Golden Gate / MoClo enzyme sites, extreme or locally-skewed GC, long
  homopolymer runs, tandem repeats, and degenerate bases, and — on request —
  confirms a CDS still has one clean full-length reading frame, rolled into a
  0–100 readiness score with line-by-line warnings.
- **Verify a build against sequencing reads.** The new `verify-against-reads`
  endpoint takes a designed construct and a batch of reads (Nanopore, Sanger, or
  a Plasmidsaurus consensus), aligns each one rotation- and reverse-complement-
  aware, and reports per-read identity plus a plain match / mismatch verdict
  against your identity threshold.
- **IDT bulk-order primer export.** The primer-export dialog now offers an
  *IDT bulk* format (Name / Sequence / Scale / Purification) alongside the
  generic spreadsheet CSV, so a large oligo order uploads straight into IDT's
  bulk tool; per-primer scale/purification overrides are honoured.
- **Annotations carry through a restriction clone.** `traditional-clone` takes
  `carry_annotations` to lift the vector's and insert's own features onto the
  ligated product, so a cut-and-paste clone comes out annotated instead of bare.
- **Design-time entry-vector check.** `design-gb-part` takes `check_entry_vector`
  to confirm a domesticated part's overhangs actually drop into your configured
  entry vector — so a mismatch surfaces at design time, not at the bench.

### Bug fixes

- **Babs no longer silently ignores a toggle.** With both Corpus grounding and
  Agent mode on, Babs now tells you agent actions are paused for that answer
  (which comes from your corpus, with sources) instead of quietly skipping the
  agent tools.

### Hardening

- Scripting endpoints that route by collection / bin / enzyme now reject an
  unrecognised routing parameter with a clear error instead of quietly
  succeeding while doing something else — so an automation can't believe it
  moved or selected something it didn't.
- The synthesis-readiness check caps sequence length and enzyme-list size and
  can't error out on a malformed input.
- The data-safety machinery that decides which files get backed up, wiped, and
  isolated during tests now derives from one canonical table, guarded so it
  fails loudly the instant any of those lists drift apart — closing the class of
  bug that once let a test touch a real data file.

## [1.0.117] — 2026-07-02

### New features

- **Babs can now open a search result and read the page.** After a web search,
  Babs can follow a link and read the actual page text — not just the snippet —
  so she can summarise an article, pull details off a vendor or reference page,
  and cite what she found. Only public pages over http/https are fetched, binary
  files (PDFs, images) are declined, and page scripts are never run. Needs
  *Settings → "Allow Babs online database lookups"* armed, exactly like web
  search; only the URL is sent. Scriptable too, via the new `read-url` agent
  endpoint.

### Hardening

- Web page reads route through the same SSRF-hardened network path as every
  other online lookup — private, loopback and link-local addresses are refused
  (on the initial URL and every redirect hop), the response size is capped, and
  the returned text is length-bounded so a huge page can't flood the model.
- Gzip/deflate-compressed pages are decoded (some sites compress even when not
  asked to, which would otherwise come back as garbled text; decompression is
  size-bounded so a compression bomb can't blow memory), protocol-relative and
  scheme-less URLs are normalised, and each fetch is noted in the log (host
  only — never the query string) so a failed read is easy to diagnose from a
  bug report.

## [1.0.116] — 2026-07-02

### Bug fixes

- **Babs now actually searches online when you ask it to.** Even with online
  lookups armed, asking Babs to "look up *&lt;name&gt;* online" could still fail — a
  local model would hunt through the whole endpoint list, reach for online
  BLAST (which needs a full **sequence**, not a name), and give up with "I can't
  fetch by name." Babs now has a dedicated one-step online-search tool, so it
  goes straight to the right database by name: **FPbase** for fluorescent
  proteins, **GenBank** for sequence records, **UniProt** for proteins, plus
  Europe PMC, Wikipedia, web, and patents. Still gated by *Settings → "Allow
  Babs online database lookups"* — only your query string is sent, never your
  sequence.
- **Bug-report snapshots no longer expose your saved secrets.** The diagnostic
  UI snapshot (`Alt+D` / `Ctrl+U` / `F9`) listed your settings verbatim, so a
  saved Plasmidsaurus client secret — or an optional Brave Search / PatentsView
  API key — showed up in **plaintext** in a file meant to be emailed or pasted
  into a bug report. Those values are now redacted, matching how they're already
  hidden in the logs. If you shared a snapshot before this fix, rotate the
  exposed secret.

## [1.0.115] — 2026-07-01

### New features

- **Babs can look things up online.** In Agent mode, Babs can now search the
  web and public databases directly instead of relying only on what a local
  model happens to remember: **FPbase** (fluorescent-protein spectra &
  properties), **UniProt** (proteins), **Europe PMC** (papers), **NCBI /
  GenBank** (sequence records — hand the accession to a fetch to load it),
  **Wikipedia**, general **web search**, and **patents**.
  - **Off by default.** Turn it on with *Settings → "Allow Babs online database
    lookups"*. Only your **query string** is ever sent — your sequences never
    leave the machine (this is separate from the BLAST/HMMER online toggle,
    which stays off). An automated agent can't flip it on itself.
  - **Optional keys for robust web + patent search.** Add a free **Brave
    Search** key and/or a **PatentsView** key under *Settings → "Online lookup
    API keys"* to use the official APIs. Without keys, web/patent search fall
    back to keyless Google/DuckDuckGo, which are best-effort and get
    rate-limited. Keys are stored locally, redacted from logs, and never
    readable by an agent.

## [1.0.114] — 2026-07-01

Codebase-wide adversarial audit — correctness, edge-case, security, and performance fixes.

### Bug fixes

- **Enzymes that cut at overlapping/tandem sites are now counted correctly.** A recognition site that repeats with an overlap — NotI's `GCGGCCGC`, or a `CGCG` / `GCGC` run in a CpG-rich region — could be found only once. It could then be mislabeled a "unique cutter", and a digest could report too few fragments (and hand too few pieces to a cloning simulation). Every overlapping site is now found, both on the map/overlay and in the digest.
- **Names with superscript digits no longer crash the list.** A plasmid, collection, or file name containing a character like "10²" raised an error and blanked the whole library panel, picker, or file browser while sorting. Such names now sort safely.
- **Importing a codon table with an "X" column works.** A codon-usage table whose amino-acid column used `X` (any amino acid) was wrongly rejected as if `X` meant "stop". `X` and other ambiguity codes are now ignored, as intended.
- **Domestication flags an edge-case primer mutation.** When domesticating a coding part into a Golden Braid L0 position, a synonymous fix landing on the last codon of the forward primer's binding region is now correctly flagged as "order the mutated insert as a gBlock" — that single position was previously missed. The reported amplicon length for a start-codon-fusion part is now exact too (it read 3 bp long).
- **Redefining a custom enzyme refreshes classification.** After correcting a custom enzyme's cut position, part-level and entry-vector detection now recompute instead of showing a stale answer until an unrelated save happens to clear it.
- **Backup recovery is more resilient.** If a previous interrupted recovery left a data file missing but its backup intact, the next launch now restores from the backup instead of starting empty.
- **Babs survives a bad Ollama address.** A malformed `OLLAMA_HOST` / `SPLICECRAFT_OLLAMA_HOST` value now falls back to the local default instead of raising on every Babs command.

### Performance

- **Large libraries feel snappier.** Opening the cloning/assembly source pickers, saving, and cross-collection lookups no longer deep-copy the entire library or collections file just to read or check a single entry — a real win on multi-thousand-entry, 100 MB+ libraries.
- Parsing large embedded XML (SnapGene-style `.dna` history/feature blocks) now parses once instead of twice.

### Hardening

- **SSRF: IPv4-mapped and 6to4 addresses are blocked.** A remote-download or fetch URL resolving to an IPv4-mapped IPv6 form (e.g. a cloud-metadata endpoint) could slip past the private-address guard on some still-shipping Linux Python builds. The guard now classifies the embedded IPv4 itself, and the hardened fetcher only follows `http`/`https` (never `file://` / `ftp://`), on redirects too.
- **Malicious files can't exhaust memory.** A crafted `.dna` with an oversized feature/primer/notes block, or a FASTQ far over the read cap, is now bounded before it can blow up memory; a pathological per-base coverage file is bounded too.
- **Operon assembly (scripting API) is bounded.** The `assemble-operon` endpoint now caps the gene count and is concurrency-limited, so a giant request can't pin the CPU.
- **Display-spoofing characters are stripped from names.** Names carrying invisible bidirectional / right-to-left control characters (Trojan-Source-style) are now removed so they can't reorder how a name renders in the terminal or in exported files.
- **Data-safety and concurrency edge cases.** Hardened backup restore (unique staging so a concurrent or interrupted restore can't wipe a live folder; restores now serialize with saves), the active-collection mirror (the last change is no longer dropped in a rare shutdown race), and the single-instance lock (a rare relaunch race could otherwise allow two instances). The pre-update backup-directory override now refuses shared system folders.

## [1.0.113] — 2026-07-01

### Bug fixes

- **Saving no longer scrolls the library back to the top.** Pressing Ctrl+S kept the plasmid you just saved selected, but jumped the library list's scrollbar up to the first entry. It now stays exactly where it was, on your selection.
- **Comparing a plasmid to an origin-shifted variant now aligns correctly.** When you overlaid one plasmid on another (Alt+A multi-align) and the two shared a backbone but started at different origins — a construct versus a re-cut version of it, say — the shared region (origin of replication, selection marker, backbone) was drawn as one big "no alignment" gap, because the overlay laid the second plasmid down from base 1 without trying a rotation. It now rotates to find the real shared region, so the backbone lines up and only the genuinely different stretch (an inserted or deleted piece) reads as a gap. Single-target compares (diff-plasmid) already did this.
- **The full-screen alignment view labels the right features.** Its annotation lane could tag columns with the wrong feature — or none — whenever the alignment had been rotated to line the two plasmids up, so a feature sitting squarely inside a matched region looked unannotated. The lane now follows the rotation and labels every column against the correct position on the target.

### Hardening

- The batch alignment scripting endpoint (`multi-align`) is now rotation-aware to match the in-app overlay: it reports which rotation it chose for each target, accepts an explicit `circular` flag to force or skip the rotation search, and no longer lets one target that fails to align abort the whole batch. An empty query is now rejected up front with a clear message.

## [1.0.112] — 2026-06-30

### New features

- **Bulk move/copy plasmids (scripting API).** New `copy-plasmids` and `move-plasmids` endpoints relocate or duplicate a whole list of library entries into a collection in a single call, instead of one call per plasmid (which the rate limiter would throttle). Each item is reported back individually — copied/moved, not found, ambiguous, or already-present — so a batch never silently renames or drops anything.
- **Check a single primer (scripting API).** A new `check-primer` endpoint takes one oligo and a template and reports its melting temperature, GC%, and every place it anneals — both strands, wrapping across a circular origin — so an agent can confirm a designed primer binds exactly once before saving it. A 5′ tail is scored as mismatches, just like the in-app Primer Check.
- **Binding-only primer design (scripting API).** `design-primers` gained a `generic` mode that returns plain binding primers with no restriction tails or overhangs, alongside the existing diagnostic-amplicon (`detection`) and restriction-cloning (`cloning`) modes.
- **Optional online BLAST / HMMER for agents.** New `blast-online` (remote NCBI BLAST) and `hmmer-web` (remote Pfam hmmscan) scripting endpoints — **off by default**. Because they send your query sequence to an external server, they stay refused until you tick the new *Settings → "Allow agent online BLAST/HMMER"*. Only you can arm it from the GUI — an autonomous agent can't flip it on itself — and the in-process BLAST/HMMscan that never leave your machine are unaffected.

### Hardening

- The online-search endpoints are concurrency-capped (a burst can't pin every worker on a slow remote job), validate the NCBI database name (no path-like tokens), and enforce the egress gate on every single call.

## [1.0.111] — 2026-06-30

### New features

- **Babs can now drive SpliceCraft for you.** Turn on **Agent** mode in the BABS tab (or `/agent`) and the assistant can operate the app on your behalf — read the loaded plasmid, find a sequence motif, design primers, run a digest, clone, manage your library — using the same operations the scripting API exposes, all in-process. Everything she does shows up **live** in the app. By default she **asks before every change** with a one-tap approve/deny; `/autonomy auto` lets her work unattended and `/autonomy readonly` keeps her read-only. Whole-library wipes are never reachable.
- **The BABS tab is now persistent.** Switch to another part of SpliceCraft, or close BABS entirely, and your conversation, model choice and agent mode are still there when you come back — the transcript is restored. A model download you started keeps running while you work in another tab, and reopening BABS while it's open elsewhere brings it back to the front instead of doing nothing.
- **Find a sequence on the loaded plasmid (scripting API).** A new `find-sequence` endpoint locates a DNA subsequence or IUPAC motif on the current record — both strands, wrap-aware across the origin — returning every hit's position and strand.
- **Back up your whole workspace to one file (scripting API).** A new `export-migrate-archive` endpoint packages all your data into a single portable `.zip` — handy before a risky batch build, or to move to another machine. It only reads your data, never modifies it.
- **Richer `status` for assistants.** The scripting API's `status` now reports what you have selected, the cursor position, and the map view — so an assistant can act on "the highlighted region" instead of needing explicit coordinates.

### Hardening

- **The local assistant won't lose its persona on a long paste.** A very long message no longer pushes Babs' instructions out of the model's context window — the chat reserves room for your message and the reply, and sizes itself to the model's real context length, so the ❤ memory gauge is accurate even on large-context models.
- **Tighter network safety for a remote Ollama.** If you point Babs at a remote Ollama server, it now refuses to follow redirects (which a hostile or intercepted endpoint could use to reach your internal network). The default local setup is unaffected.
- **The scripting API resists overload and a few edge cases.** Concurrent heavy operations (BLAST / HMM / alignment) are capped so a burst can't peg the machine (excess calls get a clean "busy, retry shortly"); transient server errors and edit-conflicts are no longer wrongly cached for retries; and a couple of file-path checks were tightened. Chat exports now save to your Downloads folder (or home) rather than wherever the app happened to be launched from.

## [1.0.110] — 2026-06-30

### New features

- **Clone a cassette straight out of a plasmid (scripting API).** `traditional-clone` / `simulate-traditional-cloning` now accept `insert_circular: true` to cut an insert out of a *circular* plasmid — e.g. lifting a multigene cassette from a Golden-Braid Ω into a binary vector — instead of only treating the insert as a linear PCR product. Both fragments the digest releases are offered, and you choose the cassette with `insert_frag_idx` (the symmetric partner to `vector_frag_idx`); it still refuses to guess by size. Previously a plasmid insert silently grabbed the wrong fragment. Linear inserts are unchanged.

### Hardening

- Tightened the static type-checking gate to cover **every** module (it previously checked only the core file plus a few), and cleared the latent `None`-handling warnings that had accumulated in the un-checked ones — no behavior change, but a whole class of potential edge-case crashes can no longer slip in unnoticed.

## [1.0.109] — 2026-06-30

### New features

- **Batch operations for the scripting API.** New `--agent` endpoints do in one call what used to take a loop: `add-features` annotates a whole record's worth of features at once, `delete-primers` prunes many primers by name in a single save (no more rate-limit stalls on a big cleanup), and `domesticate-parts` builds a batch of Golden-Braid L0 parts — each reporting per-item results so one bad item doesn't sink the rest.
- **Recover an unsaved canvas from a script.** A new `discard-changes` endpoint reverts the loaded plasmid to its saved copy (or just clears the unsaved flag), so an automated workflow can unstick a canvas that's blocking the next load.

### Bug fixes

- **The scripting API reports the plasmid's real name again.** `status` was returning the internal underscored, truncated id (e.g. `Zephyr_Reporter_`) as the loaded record's name instead of its real display name (`Zephyr Reporter Construct`) — even right after loading it. It now reports the display name, matching the library and the name you load it by.
- **Saving a plasmid to the library no longer leaves it flagged "unsaved."** After adding the current plasmid to the library via the scripting API, the canvas stayed marked as having unsaved changes, so the very next load or new-plasmid was wrongly refused — and an automated build loop could silently skip plasmids. The save now clears the flag.
- **`find-orfs` no longer silently ignores a `min_length` parameter.** Its length cutoff is in amino acids (`min_aa`); passing `min_length` / `min_bp` (base pairs, as used elsewhere) now returns a clear error instead of quietly applying the default and looking authoritative.

## [1.0.108] — 2026-06-29

### New features

- **Ask your own research corpus, right inside BABS.** The Chat tab has a new **Corpus** toggle: turn it on (it lights up once you've grown a corpus) and BABS answers from *your* papers — retrieved and **cited** — instead of just the model's memory, streamed into the chat like a normal reply. Turn it off for a plain local-model chat. Paired with the Paper scraper, you can now grow a knowledge corpus **and query it** without ever leaving SpliceCraft.
- **The Paper scraper reaches far more open-access literature.** A topic search now grows your corpus from Europe PMC **plus OpenAlex, CORE, CGSpace and DOAJ** — all legitimately-open public APIs — so it finds papers (and full text) the old Europe-PMC-only search missed, while staying entirely on open-access rails.
- **One-command setup: `splicecraft babs-setup`.** Installs the Babs research engine for you — clones the repo and runs its bootstrap (virtualenv, dependencies, models) — so the Paper scraper and corpus-grounded chat work without any manual steps. Re-run any time to refresh.
- **BABS feels like part of the app.** It now carries SpliceCraft's toolbar (and header) across all three tabs, so the menus are always reachable, and an animated **"Babs is thinking…"** indicator turns while an answer is being generated — including the silent reasoning phase — so a long reply no longer looks frozen.

### Hardening

- **A first-run checklist when something's missing.** If Ollama isn't running, or no model is installed, the Chat tab now shows a numbered setup checklist (install Ollama → pull a model → `splicecraft babs-setup`) instead of a bare connection error.
- Harmonized the BABS tab styling — consistent borders, spacing, and status bar — to match the rest of the app, and opening a menu while BABS is up now reliably targets the visible screen's menu bar.

## [1.0.107] — 2026-06-29

### Bug fixes

- **The BABS tabs render correctly again.** Opening BABS and switching to the **Model** or **Paper scraper** tab showed an empty black screen, and the **Chat** transcript was squeezed down to a couple of rows — the collection picker, model list, and every button were there, but laid out with zero height, so nothing was visible. All three tabs now fill the screen properly and match the rest of the app's styling.

## [1.0.106] — 2026-06-29

### New features

- **Organize your local AI models into collections — just like plasmids.** The BABS **Model** tab is now a collection workbench: make, rename, and delete collections of models; **mark** rows (Space) to **move** them between collections or **uninstall** them in bulk; and **file a model into a collection before you've even downloaded it** — search HuggingFace, add the result, pull it later. Every model you already have is auto-filed into a default "My Models" collection so nothing is hidden, each row shows whether it's installed or not, and **Use** still picks the model BABS chats with. Deleting marked models runs a real uninstall behind a confirmation (it frees disk, and you'll re-download to use them again).
- **Model downloads now show speed and size, not just a percent.** When BABS pulls a model, the progress bar reads like `1.2 GB / 5.5 GB · 21% · 18.4 MB/s`, so you can see a multi-gigabyte download is genuinely moving — and roughly how long it has to go.

### Hardening

- Model collections are saved with the same safety net as your plasmid library (atomic writes + backup rotation) and are included in backups, restore-from-backup, and migrate. They survive Ollama being offline — your filed models still show, marked "not pulled" — and a missing or stale model degrades to a clear message instead of a crash. Model names and refs are length-capped and stripped of stray control characters, and uninstalling the model you're currently chatting with now warns you instead of failing silently on your next message.

## [1.0.105] — 2026-06-29

### New features

- **BABS — a chat assistant in the terminal, powered by your local Ollama.** A new **BABS** item at the end of the toolbar opens an in-app assistant: a direct conversation with a local [Ollama](https://ollama.com) model (no cloud, no API key — nothing leaves your machine), wearing the Babs chat experience. Answers stream in with markdown color/bold, model reasoning is hidden by default, a **❤ context gauge** shows how much chat memory is left before it trims, and slash commands drive it (`/help`, `/model`, `/system`, `/temp`, `/reset`, `/retry`). The transcript keeps a long, selectable, **copy-pasteable** history, and **Ctrl+E** exports the whole conversation to a markdown file. Three tabs: **Chat**; **Model** — browse your installed Ollama models, **search HuggingFace** for GGUF models, and **pull** the one you want on demand with a live progress bar; and **Paper scraper** — launch Babs' real background open-access paper search to grow her knowledge corpus, with a live **"ingest running" indicator** (self-correcting if a job dies) and a jobs view (shown when the Babs repo is present). Switching models warns you (default **No**) that a changed *embedding* model means the corpus must be re-ingested to match, and can kick off that re-embed for you. Needs Ollama running locally (`ollama serve`); point elsewhere with `$SPLICECRAFT_OLLAMA_HOST`.
- **The toolbar scrolls on a narrow window.** When the terminal is too narrow to fit every menu, the top toolbar now scrolls horizontally (mouse wheel / drag) so the items clipped off the right — including BABS — stay reachable.

## [1.0.104] — 2026-06-25

### Bug fixes

- **The agent daemon stays idle when idle — for real this time.** A `splicecraft --agent` daemon launched in the background (no terminal attached) ran the full interactive interface, whose keyboard-input loop spun a CPU core at 100% with nothing to read. The daemon now detects that it has no controlling terminal and runs fully headless (interface off, HTTP API on), so a plain background launch no longer pins a core — no terminal-emulator wrapper needed. An `--agent` session started in a real terminal still shows the live interface.

## [1.0.103] — 2026-06-25

### Bug fixes

- **The agent daemon no longer pins a CPU core.** Running `splicecraft --agent` could leave a core spinning at 100% indefinitely: after a version update — or when the primer library held duplicate entries — a startup dialog (the "What's New" notes, or the duplicate-primer cleanup prompt) was shown even in headless agent mode, where there's no keyboard to dismiss it, so it sat on screen and the redraw loop ran flat-out (and the What's New dialog re-armed on every restart). The daemon now suppresses those startup dialogs — recording the new version as already seen, and leaving duplicate primers untouched — so it stays idle when idle.

## [1.0.102] — 2026-06-25

### Bug fixes

- **Assembled coding sequences no longer gain an extra start codon.** When an L0 CDS part was assembled into a transcription unit or higher-level module (`assemble-into-entry-vector` / the Constructor's Save To Library), the Golden Braid / MoClo `AATG` fusion overhang and the CDS's own start codon were both kept — so every assembled CDS picked up a spurious extra N-terminal methionine (M‑M‑…), shifting the protein by one residue even though the L0 part itself was correct. The assembler now collapses that overlap, matching what part domestication already does, so an assembled CDS carries exactly the single start codon its part does.

## [1.0.101] — 2026-06-24

### New features

- **Transfer annotations from a plasmid in any collection.** The agent API's `transfer-annotations` now finds its source plasmid by name or id across every collection — with an optional `source_collection` to pin the search — so features from a backbone or vector that lives in a different collection copy straight onto your loaded construct, instead of having to first duplicate that source into the active collection.
- **File a domesticated or assembled construct into any collection.** `domesticate-part` and `assemble-into-entry-vector` now accept a `collection` destination and save the finished construct there, not only into the active collection.

### Bug fixes

- **A clear switch for applying annotation transfers.** `transfer-annotations` now accepts a plain `apply: true` to commit a transfer (the original `dry_run: false` still works too); a request that tries to apply through an unrecognised switch such as `commit` or `write` is now turned away with a pointer to `apply`, rather than quietly staying a preview and reporting that nothing was applied.

## [1.0.100] — 2026-06-24

### New features

- **Digest any sequence from the agent API.** A new `digest` endpoint cuts a sequence with the enzymes you name and reports every cut plus the resulting fragments and their overhangs — the overhang QC a Golden-Braid or restriction junction needs, on any sequence, without loading it onto the canvas. A singular `enzyme` works as well as a list, and names the catalog doesn't recognise are reported back rather than silently ignored.
- **Domesticate a part from the agent API.** `domesticate-part` runs the real Synthesis-tab L0 clone — digests the configured entry vector, ligates your part's insert into the backbone, and saves the finished L0 plasmid with its construction lineage (insert + entry vector). It refuses with a clear error when no compatible entry vector is configured, instead of silently filing a placeholder backbone an automation can't tell apart from a real clone.
- **Assemble parts into an entry vector from the agent API.** `assemble-into-entry-vector` chains L0 parts into an α/L1 Transcription Unit, or TUs into an Ω/L2 module, by their fusion overhangs and ligates the chain into the configured acceptor — the multi-source level-up clone the GUI Constructor's "Save To Library" performs. Like domesticate-part it fails loudly on a missing acceptor or a chain that can't close, never a stub.
- **Name a construct when importing or filing it.** `load-file` and `add-current-to-library` take optional `id` and `name`, so a script building many constructs in a loop can give each a unique identity instead of a batch quietly collapsing to a single survivor.

### Bug fixes

- **Agent-built assemblies show their real construction tree.** A Gibson, Golden-Gate, or traditional-cloning product made through the agent API now records each input fragment, part, and vector as a parent in its History — instead of appearing as a lone "created" document with no lineage.
- **Library and design reads honour their parameters.** Listing the library by collection now scopes to that collection instead of returning everything; transferring annotations accepts a plasmid's display name, not only its internal id; restriction-site and digest queries accept a single `enzyme`; and adding several features to a plasmid in a row no longer needs a "force" flag on every call after the first.

### Hardening

- **Rate-limit responses say how long to wait.** A throttled agent request now reports how many seconds to back off, so a batch operation can pace itself instead of hammering.
- **Every new construction endpoint files each build under a genuinely unique identifier** — two constructs with long, similar names no longer collide on the canonical key and overwrite each other — validates its inputs (sequence and overhang sizes are bounded), and reports an invalid collection or other routing parameter with a clear error rather than a confusing one.

## [1.0.99] — 2026-06-23

### Performance

- **Library saves no longer stutter on large libraries.** A plasmid's construction-history tree is now kept in the content-addressed blob store alongside its sequence, instead of stored inline in the collections file — which was 94% construction-history XML and shrank by roughly 80× as a result. Every add / rename / status-change / clone-save now writes a small fraction of the data, with a fraction of the backup I/O, so committing a change to a big library is effectively instant instead of a noticeable pause. Existing libraries migrate automatically the first time each is saved; older files still load unchanged, and a referenced history is never garbage-collected out from under a plasmid.
- **The plasmid map spins smoothly.** Holding `[` / `]` (or the scroll-wheel) to rotate the map used to rebuild the sequence panel and feature sidebar on every intermediate step, so fast rotation on a large plasmid stuttered. Those updates now coalesce to the settled position — the map spins freely and the panels catch up once, with no added lag for a single rotation.
- **Ctrl+F sequence search is far faster on large plasmids.** Finding a subsequence in a megabase-scale record dropped from about a second to a fraction of that (~17× faster) for an exact search, by scanning with a compiled pattern instead of base-by-base. Ambiguous (IUPAC) and mismatch-tolerant searches are unchanged.
- **Opening, diffing, and classifying large plasmids is quicker.** The parsed-record cache now returns a lightweight copy rather than a full deep copy (~7–9× faster on chromosome-scale records), so anything that re-reads a record — loading an entry, diffing, classifying a Golden Braid / MoClo part — is faster.
- **Primer and codon design loops are quicker.** Melting-temperature and secondary-structure values are cached within a design run (a single mutagenesis design makes ~1,500 of them), and the codon optimizer's forbidden-site scrub now re-checks only the window a codon swap can affect instead of rescanning the whole gene (~3–5× faster on long sequences). Results are identical — the codon change is pinned by an exhaustive equivalence test, since it is a zero-tolerance path.

## [1.0.98] — 2026-06-23

### Bug fixes

- **Assembled Transcription Units now show their individual parts, not one block.** Building a Golden Braid / MoClo TU from multi-feature L0 parts (a domesticated operon, or any part carrying several annotated genes) used to collapse each part into a single unnamed band on the finished plasmid. The TU now carries every part's real sub-features — promoter, RBS, CDS, terminator — each keeping its own name, position, **strand** (a reverse-strand gene stays reverse), and type, all the way into the saved plasmid. Single-element parts are unchanged.
- **Modules (MODs) inherit every sub-feature from the TUs they're built from.** Assembling TUs into a higher-level module now surfaces all of the underlying genes individually — recursively through the whole build — instead of one block per TU, and no longer stacks a redundant whole-part band on top of the real genes. Older modules whose parts weren't individually annotated still get them reconstructed as before.
- **Construction history is no longer lost on a plain Ctrl+S.** Saving a cloned, assembled, mutagenized, or imported `.dna` plasmid from the canvas used to silently drop its History — so the History tab read "no construction history" for plasmids that were genuinely built step by step. A canvas save now preserves the existing lineage and records an explicit "edited sequence" step whenever you actually change the DNA, so every manipulation shows up in the History tab.
- **Heavily domesticated parts keep their gene annotations.** A part whose sequence was extensively site-cured during domestication (many internal restriction sites repaired) could lose all of its feature annotations when filed away, so it later assembled into a TU as one fused block. Such parts now re-anchor their features reliably — the genes survive into the TU — without ever risking a mis-placed annotation (an ambiguous or indel-containing match is still declined rather than guessed). The same now holds for a heavily **codon-optimized** part, where the sequence is rewritten too far to re-anchor at all: its genes are carried using the optimizer's own known mapping, so the annotations survive — while an unrelated sequence, which has no such provenance, is still declined.

## [1.0.97] — 2026-06-23

### New features

- **Full parts-bin management from the agent API.** Parts bins are now first-class containers, the same as plasmid collections: `create-parts-bin` makes a new named bin, `rename-parts-bin` / `delete-parts-bin` manage it (the last bin can't be removed; deleting the active bin promotes another and re-syncs the live parts view), and `move-part` reassigns a part to another bin in one atomic call. `create-part`, `list-parts`, and `delete-part` now take a `{bin}` so you can file into, read, or prune a specific bin's own parts — a bin is a real partition, not just whichever one is active.
- **Move a plasmid between collections in one call.** A new `move-plasmid {name|id, to, from?}` relocates a plasmid to another collection atomically — no more copy-then-delete, which could lose the plasmid if the copy landed wrong before the delete removed the original. Unlike `copy-plasmid` it works with the active collection on either side, re-staging the live library view so it never drifts.
- **Experiment projects are full containers too.** `create-experiment`, `list-experiments`, and `delete-experiment` now accept a `{project}` to file into / read / prune a specific project's own entries (not only the active one); `move-experiment` relocates an entry to another project atomically; and `rename` / `delete` of a project round out the management set (the last project can't be removed; deleting from the active project by name is refused so the live notebook stays consistent).
- **Manage primer collections from the agent API.** `rename-primer-collection` and `delete-primer-collection` complete primer-collection management (the last collection can't be removed; deleting the active one promotes another and re-syncs the live primer list) — matching what plasmid collections already had.
- **Move parts and notebook entries between containers in the GUI too.** The Parts Bin and the Experiments notebook each gain a "Move" button, so you can relocate a part to another bin (count-aware, so one of two duplicates moves just one) or a notebook entry to another project without leaving the TUI — the screen side of the `move-part` / `move-experiment` endpoints, matching the MOVE button plasmids and primers already had. Built-in catalog parts can't be moved (they live in the grammar module, not your bin). The Parts Bin button row was re-spaced and slimmed so all of its buttons fit on screen with a clear gap between each (the rightmost button could clip on the old fixed-width buttons).

### Hardening

- **Every container type now exposes the same operations from the agent.** Plasmid collections, primer collections, parts bins, and experiment projects all support create / list / move-item / rename-container / delete-container / set-active — so anything you can reorganise in the GUI you can script, with no remaining gaps. Item moves are atomic (the item is never momentarily absent), deleting a non-existent container reports "not found" rather than a confusing "can't delete the last one", and every operation that touches an active container re-stages its live mirror so the on-disk view never drifts.

## [1.0.96] — 2026-06-23

### Bug fixes

- **Prune a primer collection.** `delete-primer` now accepts a `{collection}` to remove a primer from a named collection's own primers (it was default-only). Removing a primer that also lives elsewhere is safe — the other copy stays — so you can strip stale entries from a collection without losing the originals.

## [1.0.95] — 2026-06-23

### New features

- **Move a primer between collections in one call.** A new `move-primer {name|sequence, to, from?}` reassigns a primer to another collection without the old create-then-delete dance — which could lose the primer when the create hit a duplicate and the delete then removed the only copy. The move is atomic (the primer is never momentarily gone).

### Bug fixes

- **A primer collection is now a real partition for reads, not just writes.** `list-primers {collection: "X"}` returns only X's own primers (it used to ignore the filter and return the whole library), and `get-primer` resolves by `{name}` / `{id}` (optionally scoped to a `{collection}`), not only by exact sequence. So after filing primers into a named collection you can actually list and fetch just those.

## [1.0.94] — 2026-06-22

### New features

- **More of the workbench is now drivable from the agent API / CLI.** Eight new endpoints close gaps where a GUI ability had no agent counterpart:
  - `new-plasmid` — create a plasmid from a raw sequence (the Ctrl+N "New Plasmid" flow) and load it onto the canvas, optional features included.
  - `undo` / `redo` — revert or replay the last canvas edit (Ctrl+Z / Ctrl+Y).
  - `create-primer-collection` — make a named primer collection (the primer-side parallel to `create-collection`); switch to it with `set-active-primer-collection` and your `create-primer` calls land there.
  - `get-feature-colors` / `set-feature-color` — read or change the per-feature-type render colour.
  - `multi-align` — pairwise-align the loaded plasmid (or a given sequence) against many targets at once (the Alt+A multi-align overlay).
  - `attach-experiment-image` — attach an image file to a lab-notebook entry and embed it in the body.
  - `copy-plasmid` — copy a plasmid into another collection (name + features intact) in one call, instead of the load → switch-collection → add dance.
- **Add/edit a feature with its full styling from the agent API.** `add-feature` and `update-feature` now accept the **arrow type** (forward ▶ / reverse ◀ / arrowless / double-stranded ◀▶), a **colour**, and arbitrary **GenBank qualifiers** — not just the label, type, and span. Full parity with the Insert/Edit Feature dialog.
- **Set a part's vector + domestication primers from the agent API.** `create-part` / `update-part` now accept `backbone`, `marker`, `fwd_primer`, and `rev_primer` (with the Tms derived automatically), matching the Part editor's Edit mode.
- **Traditional restriction cloning from the agent API.** `simulate-traditional-cloning` digests a vector and insert with your chosen enzymes and ligates them (the restriction-cloning counterpart to `simulate-gibson`); `traditional-clone` runs it and saves the product to the library (counterpart to `gibson-assemble`). It's a real digest + ligation — both vector fragments and both insert orientations are tried, and when more than one product is possible the call refuses and lists the options rather than guessing by fragment size.
- **Golden Gate / MoClo (Type IIS) assembly from the agent API.** `simulate-golden-gate` digests your parts + destination vector with a Type IIS enzyme (BsaI by default — also BsmBI / BbsI / SapI / Esp3I) and chains the released fragments by their 4-nt overhangs into a circular product; `golden-gate-assemble` runs it and saves the product. Parts can be given in **any order** — the overhangs set the order — and it flags fidelity problems (a non-unique junction overhang, a residual enzyme site that would re-cut).

### Bug fixes

- **Hyphenated plasmid names keep their hyphens on import.** Loading a file like `PCR-DODA.gb` or `FRAG-Ds3.gb` — whose GenBank `LOCUS` line had collapsed the name to `PCR_DODA` — used to file it under the underscored name. The real hyphenated filename is now preserved as the display name (the `LOCUS` stays underscore-safe; only the human display name changes).
- **A plasmid's display name now survives an export → re-import.** The human name (spaces, hyphens, length the `LOCUS` line can't hold) is stamped into the GenBank `COMMENT`, so a construct you save and reload keeps its real name instead of coming back as the underscored, 16-char `LOCUS` — no more renaming after every round-trip.
- **Delete a primer by name.** `delete-primer` now accepts `{name}` (or `{id}`), not only an exact `{sequence}` match; an ambiguous name lists the candidates so you can pick one.

### Hardening

- **A stale `--agent` daemon is flagged loudly — and can restart itself.** After `splicecraft update`, a long-running daemon keeps serving the OLD code until restarted. `status` now reports `installed_version` alongside the running `version` plus a `stale` flag, AND every response carries a `_stale` warning when the running version is behind the installed one. A new `restart` endpoint re-execs a **headless** daemon (it comes back on the same port — poll `/healthz`) so it picks up the update without a manual kill/relaunch; in a GUI session it refuses (it would lose the live view).
- **A predictable `data` field on every response.** Endpoints bury their result under per-endpoint keys (`seq` / `library` / `sites` / `matches` / …). Every success response now also carries `data` = the result with the envelope/metadata stripped (a scalar or list lands directly under `data`), so a client can read one predictable path. Non-breaking — the original keys all stay.
- **`create-primer` no longer silently drops a `collection`.** Passing `{collection}` now files the primer into that named collection (or fails with 404 if it doesn't exist) instead of returning `ok:true` while quietly filing it into the default — an outcome-changing parameter is never ignored.
- **Consistent parameter names across endpoints.** The "DNA to act on" now accepts a common `sequence` alias on `design-primers` / `design-mutagenesis` / `design-rbs` / `rbs-strength` (alongside their existing keys), and `diff-plasmid` / `transfer-annotations` accept each other's `target_id` / `source_id` plus a plain `id` — so the natural guess works.

## [1.0.93] — 2026-06-22

### New features

- **Rename a library plasmid from the agent API / CLI.** A new `rename-plasmid` endpoint (and `splicecraft-cli call rename-plasmid`) changes a plasmid's display name in place — the fix for a name that got slugged to underscores. The GenBank LOCUS stays LOCUS-safe; only the human display name changes.

- **Headless agent mode.** `splicecraft --headless` (alias `--agent-headless`, or `SPLICECRAFT_HEADLESS=1`) runs the JSON API with **no terminal UI and no pty required**, so it backgrounds cleanly in CI / automation contexts. Poll the new unauthenticated `GET /healthz` for readiness, or wait for the `ready on …` line it prints to stdout.

- **Generic CLI passthrough.** `splicecraft-cli call <endpoint> --json '{...}'` calls **any** of the session's endpoints with the same auth/host/port plumbing — no more hand-rolling HTTP for the endpoints without a dedicated subcommand.

- **`/tools` now self-describes the full request schema.** Each endpoint entry carries `doc_full` — its complete documentation (required/optional keys, aliases, enums, caps) — so an agent forms a correct call in one round-trip instead of probing by trial and error.

- **Read endpoints accept a GET query string.** `GET /get-sequence?start=0&end=99` works alongside the POST-body form. Every `set-active-*` pointer now also has a matching `get-active-*` so a client can read the current selection before changing it.

### Bug fixes

- **Loading and re-saving a library plasmid no longer mangles its name.** Copying a plasmid named `My Construct A` between collections through the agent API used to silently save it as `My_Construct_A` (spaces destroyed, the real name lost). The display name is now preserved end-to-end through load → save.

- **Long file names are no longer truncated on import.** A file like `My_Long_Plasmid_v2.gb` was saved to the library as `My_Long_Plasmid_` (cut to the 16-character GenBank LOCUS). The full name is now kept.

- **Inspecting an NCBI record no longer pollutes your workspace.** Fetching a record just to look at it, then saving, used to silently create a mis-named entry in whatever collection was active. `fetch` is now explicitly inspect-only, and creating a new library entry on `save` requires an explicit confirmation.

- **`load-entry` finds plasmids in any collection.** It resolves across all collections (active first, then the rest), names the holding collection in its reply, and asks you to disambiguate only when a name is genuinely ambiguous. The id that `search-library` returns is now a valid `load-entry` key.

- **Adding a codon-usage table from raw counts is fixed.** A raw `{codon: count}` table added via the agent API was stored in the wrong shape, which could later crash the codon optimizer; it's now stored correctly and validated.

- **The entry-vector list no longer looks like it has duplicates.** `list-entry-vectors` now shows each vector's role (Alpha1 / Alpha2 / Omega1 / Omega2 / L0), so a grammar with several acceptors reads clearly instead of as a repeated row.

- **`list-backups` no longer requires an argument.** Called without a label it returns a per-file summary of recoverable backups.

- **A GenBank with no explicit topology now reports `linear`** instead of an empty value.

### Hardening

- **Unknown request fields are surfaced, not silently dropped.** Write endpoints echo any unrecognized body keys back under `ignored`, so a caller who passes (say) the wrong rename field sees that nothing happened instead of a misleading `ok: true`.

- **A CLI HTTP error no longer hard-kills a batch.** `_request` raises a catchable error instead of exiting the process on a 4xx/5xx; `call` surfaces the structured server error as JSON with a non-zero exit.

- **App-coupled agent handlers work under a direct `python splicecraft.py` launch.** Fixed a double-import that created two copies of each widget class, which made handlers like add-to-library and rename fail with a type error when the app was started as a script (the installed `splicecraft` command was unaffected).

## [1.0.92] — 2026-06-22

### Hardening

- **Agent-API error messages no longer leak filesystem paths.** When a simulation, alignment, gel, export, or other engine call fails, the error returned to the local agent API now has any home-directory path scrubbed (`/home/you/…` → `~`), matching how the rest of the API already behaved.

- **Every outbound fetch now shares the same SSRF-hardened network path.** The NCBI taxonomy lookup and the Kazusa codon-table fetch were the last two calls still using a plain fetch; they now go through the shared hardened opener — verified TLS, capped redirects, refusal of https→http downgrades, and rejection of internal/private network addresses — just like the BLAST, datasets, and HMM-database fetches.

### Under the hood

- **Documentation accuracy pass.** Brought the README, architecture notes, contributor guide, release checklist, and in-code module docs in line with the now-complete hub + layered-siblings layout — endpoint and module counts, the sacred-invariant numbering, and the network egress-coverage list. No behavior change.

## [1.0.91] — 2026-06-22

### Bug fixes

- **Multi-line feature notes no longer corrupt a plasmid.** A feature note typed across two or more lines (pressing Enter just once between them) used to write a GenBank file that SpliceCraft itself could then fail to re-open — the saved entry became unloadable. Notes now save safely (each line is kept as its own note line) and reload cleanly every time.

- **Restriction digests and gels now count fragments correctly when you pick equivalent enzymes.** Selecting two enzymes that cut at the exact same position — an isoschizomer pair such as EcoRI + EcoRI-HF, or DpnII / Sau3AI / MboI — used to report doubled, phantom fragments (and extra bands on the gel simulator). Coincident cuts are now collapsed to the single physical cut they really are, while still naming every enzyme that makes it.

- **"New Plasmid" keeps the spaces in the name you type.** Creating a plasmid called e.g. "my plasmid v1" now stores it under that exact name instead of silently rewriting it to "my_plasmid_v1".

- **The local agent API answers a malformed request cleanly.** A deeply-nested JSON request body now returns a clear 400 error instead of dropping the connection.

### Hardening

- **Backup, restore, and data-migration are covered by the same write-safety guard as every other save.** The pre-update snapshot restore, the cross-machine migrate-import, and the daily snapshot writer now go through the same protection that stops an ad-hoc script from ever writing to your real data directory.

- **The pre-update backup folder can't be aimed somewhere dangerous.** If you override its location, SpliceCraft now refuses a filesystem root, your home directory, or your data directory itself — places a later Master Delete could otherwise recursively wipe.

- **Opening a .dna file is hardened against a malformed notes block.** The one remaining spot that read a `.dna` file's embedded notes without the XML safety checks now uses the same hardened parser as the rest of the importer, closing an entity-expansion ("billion laughs") denial-of-service on a crafted file.

- **Downloading an HMM database refuses internal network addresses.** A custom database URL that resolves to a private, loopback, or link-local address (for example a cloud-metadata endpoint) is now rejected before any connection is made — on the initial request and across every redirect.

- **NCBI accession lookups are validated everywhere.** The accession is now sanitised inside the fetch itself, covering the command line and every in-app fetch button, not only the agent API.

## [1.0.90] — 2026-06-22

### New features

- **Fetch sequencing results straight from Plasmidsaurus.** A new **Fetch by item code from Plasmidsaurus API** button on the Sequencing screen pulls a finished run directly from your Plasmidsaurus account over their official REST API and imports its plasmid samples into your library — no more downloading a zip and dragging it in by hand. Enter your API credentials once under **Settings → Plasmidsaurus API**, or set the `PLASMIDSAURUS_CLIENT_ID` / `PLASMIDSAURUS_CLIENT_SECRET` environment variables (these take precedence and keep the secret off disk). Imported samples are added as new library entries, never overwriting anything you already have. The same fetch is scriptable through two new agent-API endpoints (`plasmidsaurus-items` to list your runs, `download-plasmidsaurus` to fetch + import one by code).

- **Build a codon-usage table from a local CDS file.** The Species picker (Settings → Codon Tables) gains a **Build from CDS file** tab: point it at a `cds_from_genomic.fna` (or `.fna.gz`) on disk and it builds a usage table entirely offline, with no NCBI round-trip — handy for an organism you've already sequenced or that isn't in NCBI. Pick highly-expressed-genes (ribosomal-protein) or whole-genome mode. Also reachable from the agent API via `add-codon-table` with `source: "file"`.

- **Your custom restriction enzymes now show up everywhere.** Enzymes you've defined yourself are now offered in every enzyme picker — the restriction-overlay list, the traditional-cloning enzyme chooser, and the Golden-Braid / MoClo domestication picker — and the cloning-grammar editor accepts them as valid catalog entries. Previously those pickers only listed the built-in NEB set.

### Hardening

- **Plasmidsaurus credentials are handled with care.** Your Client Secret is never written to the log or the diagnostic event stream (it shows as `<redacted>`), and it is deliberately kept out of the agent settings API, so a remote agent can neither read it back nor change it. Downloads go HTTPS-only through the same hardened, SSRF-resistant fetch path as the rest of SpliceCraft's networking, are size-capped, and are checked to actually be a zip archive before a single byte is written to disk.

## [1.0.89] — 2026-06-21

### Under the hood

- **The codebase modularization reaches its finish line — and this release lands its largest batch.** This completes the multi-release reorganization that began in v1.0.85, carving SpliceCraft out of one ~131,000-line file into roughly two dozen focused, separately-loadable modules. This batch moves out the heaviest remaining pieces: the whole **construction / cloning simulation** (Gibson assembly, traditional restriction cloning, fragment preparation, and the Golden-Braid / MoClo domestication designers); the complete **primer and site-directed-mutagenesis design core** (including the QuikChange "scrub" tools); **sequence analysis** (ORF finding plus Golden-Braid / MoClo part classification); the **online NCBI BLAST / EBI HMMER search** and the HMM-database downloader; the **user-data backup / restore / migrate engine** (the daily snapshots, the `splicecraft update` rollback safety net, cross-machine data export/import, and the Master Delete machinery); and the **entire data-only half of the agent API** — all 107 read / query / data endpoints now live in their own module, leaving only the genuinely screen-bound handlers in the main program. End to end, the single main file shrank by roughly **32,000 lines (≈131k → ≈99k)**.

- **Same program, byte for byte.** As with every step of this saga, this is a **maintainability and AI-assistability change only — nothing about how SpliceCraft behaves changes.** Every feature, keyboard shortcut, saved-file format, and the agent API stay identical, locked down by the public-surface snapshot test. Because this batch touched the data-safety machinery directly (backups, restore, Master Delete, the content-addressed sequence store), each move was re-verified in a throwaway sandbox: snapshot→restore and cross-machine export→import round-trips recover your data intact, Master Delete still finds every user-data location, and the write-guard that protects your saved library was confirmed untouched throughout.

## [1.0.88] — 2026-06-20

### Under the hood

- **More of the codebase moved into separately-loadable modules.** Continuing the v1.0.85–v1.0.87 reorganization: the codon optimizer (its frequency-matching reverse-translation, the codon-usage table fetchers, and the usage chart), the online NCBI record fetchers + taxonomy search, a new shared hardened-network layer, and the primer / site-directed-mutagenesis design tools — including the code that works out exactly where a primer anneals on the circular map and the primer-check binding finder — now each live in their own focused module that the main program imports; the single giant file shrank by roughly another 4,600 lines. As before, this is a **maintainability and AI-assistability change only: nothing about how SpliceCraft behaves changes.** Every feature, keyboard shortcut, saved-file format, and the agent API are byte-for-byte identical — locked down by the public-surface snapshot test — and the write-guard that protects your saved library is untouched throughout.

### Hardening

- **New real-plasmid regression test for primer binding.** Locked down the catastrophic-class "a primer must bind exactly where it anneals" guarantee with 142 automated cases on a real `.dna` plasmid — forward / reverse / origin-wrapping / multi-site primers, checked to stay correct as the plasmid origin is rotated to any position.

## [1.0.87] — 2026-06-20

### Under the hood

- **More of the codebase moved into separately-loadable modules.** Continuing the v1.0.85/v1.0.86 reorganization: the restriction-site scanner and enzyme digest, the agarose-gel simulator, the lab-notebook entry processing, and single-file sequence I/O (reading and writing FASTA / GenBank / GFF / AB1 / FASTQ) now each live in their own focused module that the main program imports — the single giant file shrank by roughly another 2,300 lines — and one behind-the-scenes data path was tidied up. As before, this is a **maintainability and AI-assistability change only: nothing about how SpliceCraft behaves changes.** Every feature, keyboard shortcut, saved-file format, and the agent API are byte-for-byte identical — locked down by the public-surface snapshot test — and the write-guard that protects your saved library is untouched throughout.

## [1.0.86] — 2026-06-19

### Under the hood

- **A lot more of the codebase moved into separately-loadable modules.** Continuing the v1.0.85 reorganization: how plasmids, collections, primers, settings and the rest are loaded and saved (the data-access layer), GenBank file reading/writing, the cloning/construction simulation, around 60 dialog windows, and the structured-logging helpers now each live in their own focused module that the main program imports — the single giant file shrank by roughly 14,000 lines. As before, this is a **maintainability and AI-assistability change only: nothing about how SpliceCraft behaves changes.** Every feature, keyboard shortcut, saved-file format, and the agent API are byte-for-byte identical — locked down by the public-surface snapshot test — and the write-guard that protects your saved library is untouched throughout.

## [1.0.85] — 2026-06-18

### Under the hood

- **Started modularizing the codebase.** Several focused layers — terminal rendering, logging, the `.dna`-history model, and small UI widgets — now live in their own separately-loadable modules that the main program imports, rather than all in one giant file. This is a maintainability and AI-assistability improvement only: **nothing about how SpliceCraft works changes.** Every feature, keyboard shortcut, saved-file format, and the agent API are byte-for-byte identical — locked down by a public-surface snapshot test so the move can't quietly alter behavior.

## [1.0.84] — 2026-06-17

### Bug fixes

- **Underscores no longer creep into names from two more places.** When a plasmid's name came from a GenBank file — where the LOCUS line turns spaces into underscores — opening the **PCR / gel simulator** would seed saved amplicon names with that underscored form (`MY_PLASMID PCR 500 bp` instead of `MY PLASMID PCR 500 bp`). Re-picking a plasmid as a **primer-design template** had the same issue in the default primer names. Both now use the plasmid's clean display name, like the rest of the app.

### Hardening

- **Codon optimizer: an extra guard against a malformed codon table.** The optimizer now always reads each codon's amino acid from the standard genetic code instead of trusting a label carried inside a usage table — so a hand-edited or corrupt table can never make it silently emit a codon for the wrong amino acid. Tables loaded the normal way were already safe; this closes the gap for unusual or hand-built inputs.
- **Clearer save-failure message in the entry-vector editor.** Binding or clearing an entry vector when the save can't be written (read-only disk, etc.) now shows a friendly "save failed" message instead of an abrupt error dialog — matching how every other save surface already behaves. A couple of internal save paths were also tightened to catch the full range of save refusals.
- **The translation-strength tool caps very long inputs**, in line with the other RNA-folding tools, so an extreme sequence can't run memory up.

### Docs

- **Honest Windows status.** The platform-support table now marks native Windows as **"unverified on hardware"**: the UTF-8 console fix that should make the braille map render is implemented and exercised in CI via mocks, but hasn't yet been confirmed on a real Windows machine.

---

## [1.0.83] — 2026-06-14

### New features

- **Save an online BLAST hit straight into a collection.** The Online BLAST / HMM tab now has an **Add to collection** button: highlight a nucleotide hit, click it, and SpliceCraft fetches that accession's full record from NCBI and saves it as a plasmid into whichever collection you pick (with a name prompt). It's enabled only for nucleotide hits (blastn / tblastn / tblastx) — a protein or Pfam hit has no DNA record to become a plasmid, so the button stays greyed out there.

---

## [1.0.82] — 2026-06-14

### Bug fixes

- **Windows: the plasmid map no longer renders as a garbled mess.** On Windows, the console's output code page defaults to a legacy page (even inside Windows Terminal on Windows 11), so the map's UTF-8 braille bytes were being mis-decoded into mojibake. SpliceCraft now switches the console to UTF-8 (`chcp 65001`) and turns on ANSI/VT processing at startup — automatically, before anything is drawn — and restores your console on exit. If braille still shows as **boxes**, that's a font without braille glyphs (the legacy console host): use Windows Terminal, or the new toggle below. (SpliceCraft never silently downgrades a capable terminal to ASCII — braille stays the default.)

### New features

- **'ASCII plasmid map' toggle (Settings → Display).** A live, persisted switch that draws the map with plain 7-bit-ASCII characters instead of braille dots — the instant fix if your terminal's font shows braille as boxes. No restart, no environment variable; flip it and the map repaints. (The `SPLICECRAFT_ASCII=1` env var still forces it from launch.)

### Hardening

- **Across-the-board input sterilization.** Plasmid names, primer names, custom-enzyme names, and imported names are now stripped of invisible control characters and terminal-escape codes before they're saved or shown — so a name from an odd source (or a crafted file/zip) can't smuggle hidden codes into the title bar, a table, or the diagnostic log.
- **Spell-check stays fast on pathological text.** A specially-crafted Experiments notebook body can no longer bog down the background spell-checker.
- **Safer file and archive imports.** Opening an oversized GenBank/.dna/GFF3 file is now capped (256 MB) so a single huge file can't exhaust memory; sequencing and migrate `.zip` archives are guarded against decompression bombs by the bytes actually written (not the archive's self-reported sizes); and archive entries with control-character names are refused.
- **Local agent API tightened.** The built-in agent HTTP server now rejects requests that don't originate from your own machine (a DNS-rebinding defense) and sterilizes more of the names it accepts.
- **Network fetches fail faster.** A stalled NCBI server can no longer keep a fetch hanging far longer than intended.

---

## [1.0.81] — 2026-06-14

### New features

- **Copy a primer's sequence with Ctrl+C.** In the Primers screen, highlight a primer in the library and press **Ctrl+C** to copy its sequence to the clipboard — a toast confirms the copy and how many bases it was.

### Improvements

- **Tidier Primer Check tab.** The scan options now sit under their own labels with roomier boxes, so the **Max amplicon** field is no longer cramped.

### Hardening

- **Ctrl+C primer copy is sanitized.** The copied sequence is filtered to valid DNA bases before it reaches the clipboard, so a malformed library entry can never push stray control characters onto your clipboard.

---

## [1.0.80] — 2026-06-14

### New features

- **Primer Check — find which plasmids your primers hit.** A new tab in the Primers screen (open with **Ctrl+P**, then pick **Primer Check**) runs in-silico PCR across your whole library — or just the active collection. Paste **one primer** to get a ranked list of every plasmid it anneals to, each with the **percent identity** of the match, the strand, and the position. Paste **two primers** to see the **amplicon length** each plasmid would yield and the **feature it amplifies**. Results are ranked by confidence (✓ / ⚠ / ~ / ✗); binding is judged on an exact match over the primer's 3′ end (the priming end), so a 5′ cloning tail that doesn't anneal shows up as lower identity instead of disappearing — and a pair where only one primer carries a tail is still found. Click any result to jump straight to that plasmid on the canvas with the binding site (or amplicon span) selected.

---

## [1.0.79] — 2026-06-14

### Hardening

- **Diagnostic logs stay clean on exotic locales.** A filename or path your OS can't fully decode — a lone surrogate from a non-UTF-8 locale — is now escaped on every diagnostic log record, so it can never drop a log line or surface a stray error.

---

## [1.0.78] — 2026-06-14

### Bug fixes

- **Round map on more terminals, automatically.** Drawing a true circle needs your terminal's character-cell shape. SpliceCraft already read it from the OS where available; now it also **asks the terminal directly** (a small escape-sequence query at startup), which succeeds on many terminals that don't expose it to the OS — so the map auto-rounds on more setups with zero configuration. For the few terminals that still can't report it (notably the browser-based web demo), pin the shape with the **`SPLICECRAFT_MAP_ASPECT`** environment variable: tap `.` / `,` until the circle looks round, read the *Aspect* value it shows, and `export SPLICECRAFT_MAP_ASPECT=<that value>`. Also fixed the `.` / `,` hint toast, which had *wider* and *taller* backwards.

---

## [1.0.77] — 2026-06-14

### Bug fixes

- **The circular map keeps itself round.** SpliceCraft now re-fits the circle to your terminal automatically — when you resize the window, drag the map/sequence divider, or switch to a fullscreen view — so it no longer drifts into an ellipse you had to straighten by hand with `,` / `.`. The manual keys still nudge it, and on terminals that don't report their cell size your chosen shape is left alone instead of being reset.

---

## [1.0.76] — 2026-06-13

### New features

- **Demo mode opens with a full Golden-Braid / MoClo library.** A demo session (`SPLICECRAFT_DEMO`) is now seeded with a real cloning workbench — the Golden-Braid L0 entry vectors (UPD + Alpha/Omega), a "Demo parts" bin of L0 parts (J23100 / J23114 promoters, FuGFP / eforCP / cscA / cscB coding sequences, the LambdaT0 terminator), two assembled transcription units (J23100-cscA-T0, J23114-cscB-T0), and the cscA / cscB + pCambia-GREEN plasmids — so the Constructor, Parts Bin, and Scrub tools all have worked examples to explore out of the box.

---

## [1.0.75] — 2026-06-13

### New features

- **Command palette (`Ctrl+P`).** Press `Ctrl+P` to fuzzy-search and jump straight to any major tool — type "scrub", "blast", "operon", "primers", "simulator" — without hunting the menu bar. A fast way to discover what SpliceCraft can do, alongside the `?` Help shortcut list.

---

## [1.0.74] — 2026-06-13

### Hardening

- **Web demo: the file-open / import / export lockdown now covers every entry point.** Beyond the top-level file-open and the four format exports, the web demo also blocks opening files from inside the Parts Bin and Entry-Vector pickers, the feature-library FASTA export, attaching images, and the Sequencing/Plasmidsaurus import — each with the same polite "install SpliceCraft for the full tool" message. (Dormant unless `SPLICECRAFT_DEMO=web`.)

---

## [1.0.73] — 2026-06-13

### New features

- **Demo mode now opens with worked examples.** A demo session is seeded with three example plasmids — a general one (map / sequence / features / restriction overlay / primers / Simulator / BLAST), a Golden-Braid-scrubbable plasmid (BsaI + Esp3I sites in a CDS — try **Mutato ▸ Scrub**), and a two-gene operon (try **Synthesis ▸ lift + domesticate**) — so each major tool has something to try out of the box. The demo banner now shows the version so you can see which build you're on.

---

## [1.0.72] — 2026-06-13

### New features

- **Sandboxed demo mode (groundwork for a browser demo).** Set `SPLICECRAFT_DEMO=local` (full features) or `SPLICECRAFT_DEMO=web` (a restrained public sandbox) to run SpliceCraft as a self-contained playground — the foundation for trying it in a browser via `textual serve`. A demo session always runs in a fresh, throwaway data dir (it never reads or writes your real library, and ignores `$SPLICECRAFT_DATA_DIR`), starts with an example plasmid loaded, and shows a banner. The **web** tier additionally disables anything an anonymous visitor shouldn't drive — opening files from disk, NCBI/online fetches, the agent API, self-update, and bulk data export/import/delete — with a polite "install SpliceCraft for the full tool" message, and caps sequence size so a huge paste can't bog down the host. **Dormant unless `SPLICECRAFT_DEMO` is set**, so normal installs are completely unaffected. (More polish — a worked example for every tool — is coming.)

---

## [1.0.71] — 2026-06-13

### Bug fixes

- **Your primer cart no longer drops marked primers on export.** Marking a primer `$` for the order cart writes the flag to your primer library, but the cart-CSV export was only gathering from collections (while the post-export reset cleared *both*) — so a marked primer that wasn't in a scanned collection got silently cleared without ever reaching the CSV. On top of that, the `$` toggle wrote the whole primer list back without a lock, so a background save (e.g. while scrub/operon primers were being saved) could clobber a just-set mark. Both are fixed: the export now gathers from the library too, and marking is a locked, per-primer write. (This is the "I tagged 15+ but only 14 were saved" report.)

### New features

- **Hover tooltips on every button.** Every button in SpliceCraft now shows a concise tooltip explaining what it does when you hover it — across all the workbenches, pickers, and dialogs. A new **Settings → "Show button tooltips"** toggle turns them all off (or back on) instantly if you'd rather not see them.

### Changes

- **The plasmid-library hover bubble is gone.** Hovering a library row no longer pops a full-name tooltip bubble (it was noisy); the row name is still readable in the map title + window header once a plasmid is loaded.

---

## [1.0.70] — 2026-06-13

### Bug fixes

- **Long library names no longer flash truncated after a save or edit.** A plasmid with a long name (e.g. `FFE 6 ENTRY pCambia2300-GREEN`) showed correctly in the list, but the moment you edited or saved it the active row re-rendered clipped to ~14 characters (`FFE 6 ENTRY pC`) — the saved name was always intact, the row just refreshed at the wrong width. The active-row refresh now uses the real column width, so the name stays full.
- **Switching between a cured plasmid and its near-identical source now works.** After making a cured plasmid (e.g. scrubbing `FFE 6` into `pNeoCambia-GREEN`), clicking back to the original in the library wouldn't switch the canvas — you had to load a third plasmid and come back. The cured plasmid had inherited the source's internal identifier, so the "this entry is already loaded" check mistook the two for the same molecule. The cured plasmid now carries its own identifier, so the canvas switches normally.

### New features

- **Scrub "Apply cure" now simulates the real assembly and shows it in History.** For a **Golden Braid** scrub, Apply cure no longer jumps straight to a finished plasmid — it builds each fragment's real PCR amplicon, saves them to your chosen collection as `PCR-<primer-pair name>` (e.g. `PCR-SCRUB-FFE6-1`, each with its two primers bound and its own amplify history), then genuinely **BsaI-digests and ligates** those amplicons back into the cured circle. The cured plasmid's **History tab** now reads as an actual assembly — an *assemble* step whose parents are those PCR amplicons, each showing the primers that made it. If the fragments don't reassemble into the cured sequence, the cure is **not** saved (you're told). **QuikChange** scrubs (which aren't a fragment assembly — they're mutagenic PCR + recircularization) get a faithful mutagenesis history instead, with the cure primers recorded and the original plasmid as the parent; no whole-plasmid "amplicons" are saved.

---

## [1.0.69] — 2026-06-13

### Bug fixes

- **Saving a plasmid whose name contains spaces no longer fails.** A plasmid whose name held spaces (e.g. `FFE 6 ENTRY pCambia2300-GREEN`) made *every* save — Ctrl+S **and** autosave — abort with an "Invalid whitespace … for LOCUS line" error, so edits couldn't be persisted at all. The internal GenBank LOCUS line (which forbids spaces) is now sanitized at save time, independently of the display name you see, so any name saves cleanly while the library keeps showing it spaced. (This is the "applying primers after a scrub broke the plasmid's name and the save" report.)

### New features

- **"Apply cure" now saves the cured plasmid for you.** Pressing **Apply cure** on the Scrub tab now asks you to name the cured plasmid and pick a collection, then saves it there with the cure primers bound where they anneal. The **original, uncured plasmid** also gets those primers drawn on it (each cure shown as a mismatch) so you can see exactly what they change and why. The cured name keeps your spaces — no underscores — and once saved it's loaded onto the canvas and highlighted in the library. Cancelling the name prompt leaves the canvas untouched.

### Hardening

- **The Save-primers dialog is centered and matches the other dialogs.** The dialog used after a scrub, a mutagenesis run, or a single-primer save had no frame and stretched the full width of the screen; it's now a tidy, centered, bordered box styled like every other naming dialog.

---

## [1.0.68] — 2026-06-13

### New features

- **Scrub primers are now a named family, drawn on both plasmids.** When you scrub a plasmid's restriction sites, name the **primer family** in the new box on the Scrub tab — the whole set becomes `SCRUB-{family}-#-F/R` (positional pair number, then `F`/`R`), with no underscores, across QuikChange *and* Golden Braid. "Save primers" stores them in the primer collection you choose **and** draws them onto the **original source plasmid** (bound where they anneal, each cure shown as a mismatch) so you can see what every primer changes; "Add to Map" draws them on the scrubbed plasmid as before. (Re-scrubbing the same plasmid won't pile up duplicate primers.)
- **Exporting your primer cart now resets it.** After a successful "Export cart → CSV", the `$` cart marks are cleared from every collection so your next order starts from an empty cart. If the reset can't be saved for any reason, you're told and the marks stay (the CSV is already written either way).
- **Search the primer library + a Clear-marks button.** A search bar above the primer list filters by name (fuzzy, like the plasmid library); the `$` / `★` / `M` marks are kept by primer identity, so filtering never moves a mark onto the wrong primer (and a no-match search is safe). The new **CLEAR** button wipes every mark at once — the `$` cart, the `★` select and the `M` move marks — across all collections.

### Bug fixes

- **No underscores in the scrub plasmid naming.** The Scrub / Mutagenize tools were taking the plasmid's underscored GenBank LOCUS as its name (e.g. `FFE_6_ENTRY_pCambia2300`); they now use the clean display name you gave it, so the primer family default and any name they show stay hyphenated/spaced.

---

## [1.0.67] — 2026-06-13

### Bug fixes

- **A domesticated operon's saved PCR fragment now has the correct 3′ end.** The fragment was appending the reverse primer's 5′ tail (the `GCGC` pad + Esp3I site + spacer) to the 3′ end **unreversed**, so it didn't actually end in the reverse-complement of the reverse primer and its Esp3I site pointed the wrong way. The fragment now ends in `RC(reverse primer)` — exactly what a tailed-primer PCR yields — so it cuts correctly in the assembly reaction. (This is the "3′ end shows a reversal of the reverse primer's 5′ end" report.)

### New features

- **Name the primer family when you save a domesticated operon.** The save dialog has a new "Primer Family Name" box; whatever you enter names the whole SOE primer set as `{family}-DOM-#-F/R` (the `-DOM-` domesticator tag, the positional pair number, and `F`/`R`) — consistently on the PCR fragment, the cloned plasmid, and the primer library.
- **The domestication primers are now drawn on the original source plasmid too.** Lift an operon from a library plasmid and domesticate it, and the SOE primers are written back onto that source plasmid — bound where they anneal, with each synonymous cure showing as a mismatch — so you can see on the source exactly what each primer changes and why. Re-domesticating the same operon doesn't pile up duplicates.
- **After saving, the new plasmid is brought front-and-centre.** Saving a domesticated operon now closes the workbench, loads the cloned plasmid onto the canvas, and scrolls the library to highlight it — so you land on the finished construct instead of hunting for it.

### Hardening

- The plasmid and PCR-fragment names you choose are kept verbatim (spaces / hyphens) on the loaded record and the library row — no underscored LOCUS names leaking into the display.
- The save dialog's fields are spaced cleanly: a minimum width so nothing clips, and one blank line between each label + box.

---

## [1.0.66] — 2026-06-13

### New features

- **Saving a domesticated operon now saves the whole job — and you name every piece.** Pressing **Clone into grammar** on the Operon workbench persists four things in one step: the **OPERON part** to the parts bin, the part **cloned into its entry vector** to a plasmid collection, and the **cured PCR amplicon** to the library. It prompts you to name the cloned plasmid and the PCR fragment (prefilled `PCR-…`) and to choose a collection for each. The SOE primers that built it are drawn **bound** to *both* the PCR fragment and the cloned plasmid — re-derived against each sequence, so each primer sits exactly where it anneals — and both the PCR fragment and the plasmid record how they were made in their **History** tab. Cancelling either name prompt cancels the whole save (nothing is half-written).

### Bug fixes

- **A cloned operon no longer carries a giant feature spanning the whole operon.** The clone used to show the individual genes *and* a single feature named after the plasmid laid across the entire operon on top of them. That redundant whole-operon band is now dropped once the individual genes land — you see just the genes. (A part with no internal features still gets its single span, so it's never an unlabelled blank.)
- **The Features list resizes itself and never shows stale columns.** The sidebar's columns now size to the current content every time they're drawn, so short names (luxC, luxD…) no longer leave the position column pushed off the edge — and renaming, deleting a feature, or reloading a plasmid no longer leaves a too-wide column behind.

---

## [1.0.65] — 2026-06-13

### Bug fixes

- **A lifted operon's genes now appear as distinct genes — not one fused block — for real this time.** The previous fixes made the individual genes *survive* the lift → domesticate → clone trip, but they still rendered as one indistinguishable block. The real culprit: feature labels were clipped to 28 characters *before being saved*, and a gene annotated the ENA way ("unnamed protein product; luxC", "…; luxD", …) is identical for its first 28 characters — so the distinguishing gene letter (the C, D, A, B, E, G) got chopped and all six genes ended up with the exact same label. Labels are now stored in full (the 28-character limit applies only to on-screen drawing), and a generic "unnamed protein product; luxC" is shown as just "luxC" — so the six lux genes appear as luxC, luxD, luxA, luxB, luxE, luxG on the map, in the sidebar, and on the cloned plasmid. (An operon you already cloned needs to be re-cloned from its source to pick up the distinct names — the old clone's labels were chopped on disk.)

---

## [1.0.64] — 2026-06-12

### Bug fixes

- **Primer Designer buttons no longer clip off the right edge.** When you opened the Primer Designer, the collection action buttons (New / Rename / Delete) and the Close button could run off the right side of the screen. Two things fixed it: the library panel has two button sets (primers-list vs collections-list) and both were being drawn at once on first open — now only the active set shows. And on a narrow terminal where the primer-list buttons still need more room than the panel has, the button row now scrolls horizontally instead of spilling off-screen, with **Close pinned to the right edge so it's always reachable**. On a normal-width terminal everything fits and nothing scrolls.

---

## [1.0.63] — 2026-06-12

### Bug fixes

- **Saving an operon part to a collection now keeps its genes — for real this time.** The previous fix carried the genes when cloning a part *directly*, but the **Save to Collection** button (and Copy Cloned) clone from the parts-bin table row, and that row was rebuilt from a fixed field list that quietly left `insert_feats` out — so the genes never reached the clone and the operon landed as one fused feature bar. The row now carries them, so every clone path produces the individual genes.
- **Cloned parts keep their real name instead of an underscored LOCUS.** A part saved as "pJE202 2472-8888 (domesticated) COPY 3" was landing in the library as `pJE202_2472_8888__domesticated__COPY_3`. The cloned record now stamps its human (spaced) display name, so the library and the map title show the name you gave it.
- **A domesticated operon's amplicon now saves to your active collection, not "Default".** It was being filed into "Default" via a lookup that never resolved, so the name-collision "COPY 2 / COPY 3 …" counter kept climbing off a hidden pile there — and deleting the clone + part from your real collection did nothing to stop it. The amplicon now lands in the active collection alongside the clone, so the COPY count reflects what you can actually see and delete. (Existing stray amplicons already in "Default" can be deleted from that collection.)
- **Every primer that built a domesticated operon now appears on the cloned plasmid.** Previously only the two outer flank primers landed on the clone; the internal SOE/mutagenic cure primers (the ones that introduce each domestication edit) were missing. All of them — flank pair plus every junction primer — now show as primer_bind features, each drawn at the site it anneals to (and any that doesn't bind the finished sequence is left off rather than placed at a guess).

---

## [1.0.62] — 2026-06-12

### Bug fixes

- **Domesticated operons now keep their individual genes through the clone.** When you lifted a multi-gene region (e.g. a lux operon), domesticated it, and cloned it as an L0 part, the genes collapsed into one block on the finished plasmid. The cause: domestication rewrites a few bases (the synonymous cures that ride on the primers), so the part's sequence no longer matched the source *verbatim* and the feature-carry step gave up entirely. It now anchors the genes by near-match — tolerating the cures — so luxC, luxD, … land on the clone at their real positions (and a part too divergent to place safely still carries nothing rather than guessing).
- **No more phantom gap in a primer's bases.** A long primer (longer than ~58 bp) that had been saved and reloaded showed a stray space spliced into its sequence on the map — shifting the bases after it one column off the template, even though the primer was a perfect match. The sequence was never actually wrong: saving to GenBank wraps a long primer across two lines, and the reader was rejoining them with a space. Long primers now reload clean, with their bases aligned exactly under the template they anneal to. Every place a primer is drawn, saved, edited, imported, or matched now passes through one sanitiser, so no workflow — clone, Gibson, traditional, operon, `.dna`/GenBank import, or the agent API — can ever paint that gap again.

---

## [1.0.61] — 2026-06-12

### Bug fixes

- **A lifted operon now keeps its genes in the cloned plasmid.** When you lifted a native operon and cloned it as an OPERON L0 part, the individual genes (luxC, luxD, …) showed up on the ordered PCR fragment but vanished from the final cloned plasmid — the clone collapsed them into a single operon-spanning block. The genes now carry all the way through to the clone, anchored to their real positions (and a clone with no source features to carry is left exactly as before — no invented annotations). Renaming a feature already marks the plasmid unsaved (asterisk in the title and library panel) so quitting prompts to Save or Abandon; remember to **Ctrl+S** to write a rename to disk.

---

## [1.0.60] — 2026-06-12

### New features

- **Alt+Shift+P is now a selection→cloning hub.** Highlight any stretch of DNA and choose where it goes: Traditional restriction cloning, Golden Braid / MoClo (or any custom grammar) domestication, or Gibson assembly — each opens pre-populated with your selection *and its features*. The old Alt+Shift+P went straight to Traditional cloning; that's now one of the buttons (unchanged behaviour).
- **Native Operon Domestication** — a new sub-tab in Synthesis ▸ Operon Design. Lift a *natural* operon from the canvas selection, a library plasmid, or an NCBI accession; cure the Type IIS sites your chosen grammar forbids — plus any extra enzymes you name in **Also cure** (e.g. EcoRI, KpnI) to scrub downstream cloning sites too; and clone it into that grammar with its features intact. Because you amplify the native DNA off a microbe (nothing is synthesized), **every cure is carried by a primer**: synonymous codon swaps inside each CDS (correct reading frame — reverse-strand and multi-CDS operons included, and a stop codon never becomes sense), plus a guided single-base fix you pick for any site outside a CDS. SpliceCraft designs the SOE-PCR primer set (a flanking cassette pair + one mutagenic pair per cure junction), refuses to proceed unless every cure is primer-encoded, and saves the cured operon as a CDS-equivalent **OPERON** L0 part — a new Golden Braid position (AATG carries the first gene's start codon, GCTT meets a terminator) so it clones between a promoter and a terminator like any CDS — plus a library copy of the construct and the primer set.
- **The previous Operon Design workbench is now “Synthetic Operon Construction.”** The forward-design flow (proteins → tuned RBS → assembled operon) is unchanged — just renamed to sit beside Native Operon Domestication.

### Hardening

- **Gibson assembly now carries your fragment's features through to the product.** A region sent to Gibson — via the new hub or the Synthesis “Clone Fragment” handoff — arrives with its annotations, the way the Traditional path already did. No more featureless insert.

---

## [1.0.59] — 2026-06-12

### Bug fixes

- **Pop-up dialogs are centered on screen again.** A styling cleanup in 1.0.58 left a number of dialogs — Settings, and others that close with Esc — pinned to the top-left corner instead of centered. They're all centered again, vertically and horizontally, and a new test now measures each dialog's on-screen position so this can't slip through again.
- **The gel simulator's lane editor is no longer cramped.** On a wide terminal the lane fields (name, source, detail) were squeezed into a third of the panel while the gel image took the rest — clipping the source dropdown. The lane editor and the gel image now share the width evenly.

### UI polish

- **The plasmid library panel matches the feature-list panel width.** The library panel used to grow to fit your longest plasmid name (up to ~50 columns); it's now a fixed width equal to the feature sidebar, so the two side panels are symmetric. A long name pans via the table's horizontal scrollbar and still shows in full on the highlighted row.
- **The primer library table is tidier.** A single very long Source or Name value used to stretch its whole column wide for every row. Those columns are now capped at a generous width — typical values still show in full; only rare long ones get an ellipsis, with the full value visible when you Load the primer.

---

## [1.0.58] — 2026-06-12

### Bug fixes

- **The catastrophic-overwrite safeguard can no longer be bypassed by a concurrent collection switch.** The guard that refuses a save which would wipe almost all of a data file kept its "this shrink is expected" flag process-wide, so a collection switch running on a background thread could briefly disarm the refusal for an *unrelated* destructive save happening at the same instant — exactly the accident the guard exists to catch. The flag is now confined to the operation that set it, so concurrent saves can't disarm each other's protection.
- **A corrupt codon-usage table can no longer make the optimizer mistranslate.** Loading `codon_tables.json` from disk now forces every codon to its standard-genetic-code amino acid (matching the table importer), so a hand-edited or damaged table can't feed a mislabelled codon into the codon optimizer.
- **A newly added master enzyme appears on the map immediately.** Adding an enzyme to the master catalog while a plasmid was loaded didn't repaint the restriction overlay until you left the screen and came back; its cut sites now show right away.
- **RNA `U` bases reverse-complement and translate correctly.** A sequence containing `U` (e.g. an imported RNA FASTA) previously kept `U` unchanged when reverse-complemented, which could mistranslate a minus-strand feature; `U` is now complemented to `A`.

### New features

- **Traditional cloning warns when a fragment pick was a guess.** If it has to choose a digest fragment as the backbone but neither fragment carries an origin / resistance marker to tell them apart, it now says so — so a large insert can't be silently mistaken for the backbone.
- **The Constructor warns about colliding Golden-Gate fusion sites.** If two non-adjacent junctions in a lane reuse the same 4-bp overhang (or a palindromic one) — which can scramble a one-pot assembly even when the lane otherwise looks valid — the validation panel now flags it.

### Performance

- **Adding a gene to the Operon Designer no longer freezes the screen.** Codon-optimizing the gene ran on the UI thread (a noticeable pause for a large protein). The gene row now appears instantly with an "optimizing…" note and fills in from the background, and "Assemble" waits for any gene still optimizing.

### UI polish

- **Modal titles are centered consistently across the app.** A large number of dialog title bars rendered their text against the left edge instead of centered — every modal title is now centered, button-row alignment was unified, and redundant styling rules were removed.

### Hardening

- **Clearer NCBI error message.** When NCBI returns an error page instead of a record (service down or rate-limited), the message now says so instead of a confusing "no records found".
- **Bulk folder import is capped** at a sane number of files, so a pathological folder can't tie up a background worker; import the rest in smaller batches.
- **Atomic-save directory-sync failures are now logged** for the diagnostic bundle instead of being dropped silently.

---

## [1.0.57] — 2026-06-11

### Bug fixes

- **Master Delete clears the library panel immediately.** After wiping all data, the left-hand library / collections panel kept showing the just-deleted entries until you next clicked it. It now empties the moment the wipe finishes.
- **Custom HMM databases can be restored from backup.** Settings → "Restore … from backup" was missing the HMM database registry, so a lost or corrupted list of your custom HMM databases couldn't be recovered through the app even though the on-disk backups existed. It's now restorable like every other data file.
- **The Experiments project header no longer goes stale.** Renaming or deleting the *active* project and then closing the projects picker with Esc / Close left the header — and the entry list — showing the old project. Both now refresh on return.
- **Fixed a styling clash between the "Find annotation" and "Forbidden sites" dialogs.** The two shared internal style ids, so one dialog could silently override the other's table height and title bar. Their styles are now independent.

### Performance

- **The Operon Designer's "Assemble" no longer freezes the screen.** Assembling a multi-gene operon ran its biophysical folding calculation on the UI thread — a 1–3 second freeze on larger operons. It now runs in the background with an "Assembling…" note.
- **The ORF Finder opens instantly on large plasmids.** It scanned all six reading frames the moment the dialog opened; that scan now runs in the background, so opening it on a 100 kb+ plasmid no longer stutters.
- **Transferring annotations from a large source plasmid no longer hitches the UI.** The sequence-match search now runs in the background.
- **The Domesticator's "Design Primers" runs in the background** — no UI stall on a large region, and a second click can't double-submit the design.
- **The traditional-cloning gel preview repaints once after you finish adjusting enzymes** instead of redrawing on every single toggle.

### UI polish

- **Consistent modal styling across the app.** Dialog frames are now uniformly solid (no more mismatched heavy / rounded borders), a handful of older title bars with faint, hard-to-read text were fixed, and button rows follow one convention everywhere — confirmation dialogs center their buttons, action and editor footers right-align them.
- **Every button keeps at least one character of breathing room.** Buttons that previously rendered flush against an adjacent button, a label, or a dialog edge now have a guaranteed gap on every side.

### Hardening

- **The backup-restore list can't silently drift out of sync with your data files again.** A new regression test guarantees every persisted user-data file is reachable from the in-app restore UI — closing the gap that had left HMM databases unrecoverable.

---

## [1.0.56] — 2026-06-11

### Bug fixes

- **A primer's unbound overhang sits on its own row, lifted clear of the bound region.** A cloning primer's 5′ flap (the enzyme tail / fusion overhang it adds) used to render flush on the *same* row as the bound bar, so the unbound bases read as if they annealed. The overhang now lifts onto its own row one step out from the bound bar — bound bases against the DNA, overhang lifted off (up for a forward primer, down for a reverse), the name on the far side — with no gap. This applies to every primer however it reached the map, because the bound / overhang split is recomputed on each render from the stored oligo.

---

## [1.0.55] — 2026-06-11

### Bug fixes

- **A cloned fragment keeps its features even when an internal site was repaired.** When the codon optimizer repaired an internal Type IIS site (e.g. an Esp3I site in a Golden Braid CDS), the domestication primers swapped a few bases near the fragment's ends — so the carried-over feature bars no longer matched the stored sequence and were silently dropped. The features are now re-anchored through those synonymous changes and drawn at exactly the right bases, while a genuinely ambiguous match (a repeated insert) is still left off rather than guessed.
- **The Part Edit dialog's Name field is readable.** The Name box was squeezed into the narrowest slice of the identity row — too cramped to see the part's name. Name now leads the row (and the dialog is a touch wider), so the full name shows.

---

## [1.0.54] — 2026-06-11

### Bug fixes

- **Clicking an enzyme name reliably highlights its cut site again.** On a cloned plasmid whose restriction site sits near the origin, the `(SalI)`-style name label and the region you click to highlight the recognition sequence had drifted apart — so clicking the name did nothing. The label and its clickable region now use one shared position, so clicking the name always lights up the cut site, wrap or no wrap.
- **A cut site that sits on the origin renders correctly after rotation.** Every Alt+Shift+P clone reforms its junction on the origin, so the restriction sites there straddle bp 0 and are drawn as two origin-split halves (a labeled half + the cut-arrow half). When you rotated the origin to bring the junction into the middle of the sequence panel, the cut arrow jumped to a row *above* its enzyme name instead of below it (toward the DNA), because the two halves were being stacked apart. They now pack on one row, so the name, cut arrow, and recognition read as a single clean site — for every enzyme.
- **Clicking a primer in the sequence panel selects the right feature after you rotate the origin.** Once the origin had been rotated, clicking a primer bar could select a different, smaller overlapping feature (e.g. a terminator) instead. The click now re-finds the primer you actually clicked.
- **The primer editor shows the sequence box.** The Name/Strand row was stretching to fill the dialog and shoving the sequence field off the bottom behind the buttons, so pressing **Edit** only revealed the Name box. The sequence is visible and editable again, and the dialog is tightened up (no empty void).
- **A cloning primer's name sits right against its bar, and its flap is flush.** A primer carrying a 5′ flap had a blank row between its name and its bar, and the flap floated off on its own row with a gap before it. The flap now shares the bound bar's row, so the name sits immediately above the bar (top strand) or below it (bottom strand) and the flap reads as one continuous primer with no space before it — flush in every orientation, flap length, origin-wrap, and mutagenic-bump case (covered by tests).
- **Long plasmid names are readable in the library list.** The narrow library panel clipped long names to ~half; it now grows to fit the longest name (capped so it can't swallow the map view), and the full name shows on the highlighted row's tooltip.
- **A fragment cloned from the Synthesis tab keeps its features.** Optimizing a protein to DNA and then **Clone Fragment** produced a FRAG with no annotations — the coding feature bar (and anything else on the fragment) was dropped on the way into cloning. The cloned fragment now carries its source features, redrawn at exactly the right bases on the primed amplicon.
- **The stop-codon count you choose is the one that's used.** In Synthesis ▸ protein, picking 3 stops but having the optimized DNA come out with only 1 — because the protein you loaded already ended in a single stop — is fixed: your selection wins.
- **Making a new primer collection drops you into it.** Creating a primer collection left you looking at the collections list with the *old* collection still marked active — so it felt like nothing happened. A new collection is now activated and opens its (empty) primer list, ready to fill.
- **Primer marks no longer leak across collections.** A primer flagged **M** (move) could survive a collection switch or delete and then point at the wrong primer in the next collection; the **M** marks are now cleared and re-indexed everywhere the ★ marks already were (switch, delete, refresh, surgical delete).
- **Saving primers tells you which collection they landed in.** Designing primers, importing a CSV, and saving domestication primers now name the destination collection in the confirmation — no more guessing where a save went.

### New features

- **Primer-library marks are now one Space-cycled tag.** Press **Space** on a primer to cycle its mark: none → ★ (select) → $ (cart) → M (move) → none. A primer carries one mark at a time. **CART** exports the $-marked primers, the new **MOVE** button sends the M-marked primers to another collection, and **Delete** / **Change Status** act on the ★-marked. The old `c` / `m` / `y` letter shortcuts are gone, so there's no accidental cross-talk while typing.
- **The Synthesis stop-codon selector tracks your protein and gains a "0 stops" choice.** Loading or pasting a protein auto-sets the **Stops** count to the number of trailing `*` it carries (0 if none); change the selector to override and that override wins on Optimize. Pick **0** to optimize a stop-free CDS (e.g. an internal fusion fragment).

### Hardening

- **A cloned fragment's feature bars never land on the wrong bases.** If the fragment's sequence repeats (a tandem motif, or a short insert that also appears upstream), its carried-over features are now left off rather than risk drawing a bar a repeat-unit out of place — annotations show only where they can be placed unambiguously.
- **A primer mark always acts on the primer you marked.** In the rare case where a duplicate-sequence primer was sitting in your library, carting a primer (Space-cycle to **$**) could briefly leave the row list out of step, so a follow-up delete / move / status might land on the wrong row. The list now re-syncs immediately after the cart write, so every mark and bulk action targets exactly the primer you picked.

---

## [1.0.53] — 2026-06-11

### Bug fixes

- **A cloning enzyme site that lands on the origin no longer renders as two sites.** After Alt+Shift+P cloning, the reformed junction often sits at the plasmid origin, so the cut site wraps bp 0. The sequence panel was drawing the wrapped half as an orphan empty `()` next to the real `(SalI)`, making one enzyme read as two. The wrapped half now shows only its recognition bar — the name + parens appear once — and a site sitting at the very end of a line nudges inward so its name reads in full instead of clipping to `(Sal`.

### New features

- **Cloning primers now show their name above the bar, like any other primer.** A primer with a 5′ flap (the enzyme tail that cloning primers carry) used to drop its name — the bar showed the bases but no label, unlike imported primers. Flapped and full-binding primers now render identically: **name on top, then the flap, then the bound bar**.
- **Press Enter on a primer to edit it — from the map, the sequence panel, or the Features list.** Enter on a `primer_bind` feature opens an editor showing its **name and full sequence**, with a new **Save to library** button: it checks for duplicates (pushing back if the exact oligo is already saved) and lets you pick **which primer collection** to save into — or create a new one on the spot, the same way you save a plasmid to a collection. (The map had no Enter-to-edit before; now all three feature surfaces behave the same.)

---

## [1.0.52] — 2026-06-10

### Bug fixes

- **A cloned plasmid keeps the name you typed — no more underscores.** After cloning via Alt+Shift+P and then editing the result on the canvas (e.g. deleting a feature), saving used to silently rewrite the plasmid's name — turning the spaces in `My Plasmid 7` into underscores (`My_Plasmid_7`) on the map title *and* the library list. The culprit: a feature delete / base edit rebuilt the record and dropped the typed display name, so the next save fell back to the GenBank LOCUS (which can't hold spaces). The typed name now rides through every edit and save, and a save can never overwrite a good library name with the underscore form.
- **Restriction-site labels in a tight cloning site no longer overprint each other.** When several enzyme sites (e.g. SalI, BamHI, XmaI) sit within a few bases — a typical MCS — their labels could collide into a garbled readout like `(Sal())(BamHI)`. Each label now reserves its full rendered width, so labels that would overlap stack on separate rows and every site reads cleanly.

---

## [1.0.51] — 2026-06-10

### Bug fixes

- **Traditional cloning no longer bakes the primer padding into your clone.** When you cut a PCR fragment with an enzyme to clone it into a plasmid (the Alt+Shift+P → Traditional cloning flow), the `GCGC` primer pad and the bit of the recognition site *outside* the cut used to get carried into the finished construct — extra bases that aren't biologically there (e.g. the `GCGC` ahead of a SalI site ending up inside the payload). The digest now does what the bench does: it **cuts and purifies away the off-cuts**, keeping only the middle fragment, so the clone contains *no* carried-over primer bases — just the recognition site reformed at each junction and your insert. Works whether you paste a real PCR product (with its primer tails) or the bare region you amplified, and it refuses cleanly if the enzyme's site sits *inside* your insert (which would cut the amplicon internally at the bench).
- **Cloning primers now render their unbound 5′ flap on the clone.** Because the pad no longer leaks into the product, each cloning primer's `GCGC` tail correctly shows as an **unbound 5′ flap** hanging off where the primer anneals, instead of looking fully bound — so the sequence panel shows the real bound/unbound split.
- **Deleting a feature now re-flows the feature stacking.** Removing a feature from a plasmid could leave its lane art behind — the deleted feature, or stale stacking from it, lingering on the circular map and the sequence panel until some unrelated redraw cleared it. Delete now always re-stacks cleanly: the deleted feature is gone and the survivors re-pack immediately, on both the map and the sequence panel.

---

## [1.0.50] — 2026-06-10

### Bug fixes

- **Cloning a region that crosses the origin now keeps the insert's features.** When you **Clone selected region** (Alt+Shift+P) on a stretch that wraps the plasmid origin — common once you've rotated the view, or for a transcription unit that straddles position 1 — the cloned plasmid used to arrive with the insert as one featureless block: its promoter / CDS / terminator annotations were silently dropped (while the vector's features came through fine), so the insert looked like a contiguous extension of whatever vector feature the cut landed in. The insert's own features now ride into the amplicon and the finished clone at the right positions, whether the selection is contiguous or origin-spanning — and a feature that itself wraps the origin is carried too.
- **Copying an origin-spanning selection now carries its features.** A top-strand copy of a highlight that crosses the origin now stashes the selection's features for a feature-rich paste into the Synthesis editor — previously only non-wrapping copies did.

### New features

- **"Clone selected region" now saves the PCR amplicon to your library.** The amplicon you name in the cut-site dialog is saved as a linear **amplicon** entry in your active collection — carrying the cloned region's features *and* both run primers — so the PCR product you named is actually there to find and reuse, with its own construction history. Previously naming it only labelled the saved primers and seeded the Constructor; the amplicon itself was never persisted.
- **Cloning primers now show where they bind.** The forward / reverse cloning primers appear as **primer-binding features** on both the saved amplicon and the finished cloned plasmid — bound region distinct from the 5′ enzyme-site tail — so the map and sequence panel show exactly where the primers that built the construct anneal (matching how the Domesticator already annotates its run primers).
- **"Clone selected region" now steers you to a working enzyme pair.** The cut-site dialog marks any enzyme whose site falls **inside your selection** (`✗ cuts inside selection`) or that's Type IIS, lists the usable ones first, and **pre-picks a viable directional pair** — so you no longer pick an enzyme, confirm, and only then get told it would cut your insert. You can also pick a **destination vector** right in the dialog: enzymes the vector can't be opened with are flagged `⚠ not in vector`, the suggestion is refined to a pair that cuts both your insert *and* that vector, and the vector is **pre-loaded into the Constructor as the backbone** — so the lane is complete and you just press Simulate. And if a digest still can't open the chosen vector, the error now **suggests a pair that would** instead of dead-ending.

---

## [1.0.49] — 2026-06-10

### New features

- **Manage primers across collections.** The Primer Designer's library now works like the plasmid library: **mark** primers (Space) and **Move** (`m`) or **Copy** (`y`) them to another collection, and **New / Rename / Delete** primer collections (destructive prompts default to **No**). Bulk-**delete** of marked primers (Delete) now tells you exactly how many will be removed — and removes them from every record (the working library *and* the collection), matching by the unique oligo so a shared name never over-deletes.
- **Order CSV export + import (full round-trip).** **Export** a whole collection — or your order **Cart** — to a paste-ready CSV (Name, Sequence, Length, Tm) for a synthesis company, and **Import** primers back from a CSV. Flag primers into the **Cart** with `c` (a `$` marks them on the row); the cart spans every collection, so you can assemble one order from many. Catastrophic-class safety: an export **refuses** any malformed oligo (naming it) rather than ship a wrong order, and an import **skips + reports** invalid / duplicate rows rather than apply a broken primer.

---

## [1.0.48] — 2026-06-10

### Bug fixes

- **Selection is now wrap-aware — highlights no longer freeze at the origin after you rotate the view.** On a circular plasmid, extending or moving a highlight used to clamp at the molecule's absolute origin, which — once you've rotated the view to put your region in one piece — sits in the *middle* of the screen, so the selection got stuck there. **Every** selection gesture now follows the on-screen layout and runs cleanly across the origin (wrapping as needed): **Shift+Arrow** (extend), **Ctrl+Arrow** (slide — a circular selection now slides all the way around), and **click-drag / Shift+click** all grab the visual range you mean. Linear molecules still clamp at the ends.

---

## [1.0.47] — 2026-06-10

### Bug fixes

- **You can now highlight and drag-select all the way to the end of the sequence.** Clicking (or dragging a selection) into the feature-lane strip just above or below the bases — the band near the very bottom of a plasmid's last line — used to do nothing when no feature sat under the pointer, so a selection couldn't be extended onto the final bases. Those clicks now land on the base in that column, exactly like clicking the sequence row itself, so a drag no longer dead-ends at the bottom.

### New features

- **Clone selected region has a keyboard shortcut and lets you name the amplicon.** Press **Alt+Shift+P** on a sequence highlight to jump straight into the "PCR-add cut sites → Traditional cloning" flow (still in the File menu too). The cut-site picker now has an **amplicon name** box, prefilled `PCR-<plasmid> <start>-<end>` (the same way Synthesis prefills `FRAG-…`), so you can name the PCR product before saving it.

- **Traditional cloning now shows the features your cut sites disrupt.** When a chosen cut site lands inside a feature — classically, dropping an insert into lacZα's MCS — the cloned product marks the two flanking remnants **"<name> (disrupted)"** with a note naming the cut enzyme, so a knocked-out lacZ (blue/white screening) reads at a glance instead of looking like an intact gene running through your insert. Every annotation spanning the region you PCR'd is carried into the clone and labelled the same way a Golden Braid assembly carries its parts.

---

## [1.0.46] — 2026-06-10

### Bug fixes

- **Primers on imported / legacy fragments no longer render shifted with a phantom extra base.** A primer drawn on a fragment whose sequence is one base shorter than the primer itself (a defect in some pre-1.0.45 builds) used to slide one column to the left — dropping its first base, showing a spurious "extra C" in the enzyme pad, and lighting up dozens of false mismatches. The primer now anchors at its true binding site and shows only the real difference(s). (Regenerate such a fragment from its part to clear the underlying 1-base shortfall entirely.)

- **Traditional cloning from a PCR / "Clone selected region" insert now carries the insert's own features into the cloned plasmid.** The insert used to ligate in as a featureless black box — the source region's annotations (promoters, CDSs, terminators) were silently dropped, so a cloned transcription unit arrived with its entire feature set missing. The vector's features were always fine; now the insert's come along too, at the right positions.

### New features

- **Saved files now record their origin.** Every GenBank SpliceCraft writes — library entries, exports, autosaves — carries a `Created by SpliceCraft v<version> on <date>` line in its COMMENT, so you can always tell which version and when a file was made. The stamp is written once (at creation) and preserved on every later re-save.

- **Enzyme cut-count badges.** When a restriction enzyme cuts more than once, its name now carries a superscript count — **EcoRI²**, **BsaI³** — on the circular map and in the sequence panel, so multi-cutters stand out at a glance. The count is live: edit out a site and watch it tick down (or vanish entirely once the enzyme cuts just once), so you can confirm you actually killed a cut site.

- **Construction history now timestamps every step.** Each entry in a plasmid's History tab — assemble, Gibson, edit, clone, import — now shows **when** it happened right beside **what** happened, in an unambiguous slash-free format (e.g. **JUN 9 2026 14:30**) so there's no MM/DD-vs-DD/MM confusion no matter where you are. Steps SpliceCraft performs from now on are stamped automatically; opening or importing a `.dna` carries that file's own creation date onto its top history entry. Older steps with no recorded date simply show none rather than a made-up one.

---

## [1.0.45] — 2026-06-10

### Bug fixes

- **Dragging the map/sequence divider to the top no longer over-extends the panel.** The split could be dragged far enough to squeeze the map / library / sidebar below their usable minimum, which over-extended the layout. Two things went wrong as a result: the sequence viewer scrolled against a too-tall panel (scrolling up "overflowed" and snapped back to the bottom), and a snapshot (F9 / Alt+D) captured during the glitch could fail to copy to the clipboard. The divider now stops at the point where the top region stays usable, which keeps both the scroll and the snapshot copy reliable.

### New features

- **Cleaner cloning annotations — overhang tags instead of "LIGATION SCAR" labels.** Assembling a plasmid (Constructor ▸ Traditional cloning) used to tag every junction with a "LIGATION SCAR" feature, which cluttered the map. The junction sequence is untouched — instead, each 4 bp ligation overhang is now marked with a subtle light-blue, arrowless feature. (The re-cuttable-junction notice still shows in the cloning result for diagnostics.)

- **One-click "Clone selected region".** Highlight any stretch of DNA in the sequence panel (drag across the bases — it doesn't have to be an annotated feature), then **File ▸ Clone selected region**: pick a restriction enzyme for each end, and SpliceCraft designs the PCR primers that add those cut sites, builds the amplicon, saves the primers, and drops the amplicon straight into the Constructor's Traditional cloning tab as a ready-to-digest donor with both enzymes already set. Add a destination vector and Simulate. (Bridges an arbitrary canvas selection → traditional cloning — previously a three-tool, copy-paste workflow.)

- **Copy is now feature-rich.** Copying a stretch of DNA (`Ctrl+C` on a sequence-panel selection) now remembers the features inside it, so when you paste that DNA into the Synthesis editor the features come along — annotated at the right positions, clipped to what you copied — instead of arriving as bare bases. A fully-contained CDS keeps its reading frame and a primer keeps its sequence; clipped features carry their basic annotation. (The clipboard still holds plain bases for pasting anywhere outside SpliceCraft; the feature carry applies to the top strand of a non-origin-spanning selection.)

### Hardening

- **Clone selected region** now refuses up front — with a clear message — instead of producing a dead clone: when you pick a Type IIS enzyme (BsaI/BsmBI/BbsI/SapI — the add-cut-sites model can't place those; use the Domesticator), when the chosen enzyme's site already occurs **inside** your selection (the amplicon would be cut internally), when the region is too short for non-overlapping primers, or if the loaded plasmid changes while the enzyme dialog is open.

---

## [1.0.44] — 2026-06-09

### Bug fixes

- **The sequence viewer no longer jumps to the wrong place after you rotate the origin.** Clicking a base (or arrowing) while the map was rotated scrolled the panel to a stale, un-rotated position — the highlighted base was correct but the view "dipped" away from it. Following the cursor is now rotation-aware, so the click lands where you're pointing.
- **Primers on plasmids assembled in the Constructor now show their sequence + flap instead of a plain bar.** When you built a plasmid via the Constructor's Traditional, Gibson, or Golden Braid / MoClo tabs, the primer_bind features carried in from your parts (e.g. a domestication primer) rendered like any other feature. They now keep their primer sequence through assembly, so they draw with the bound bases inline and the 5′ flap (enzyme tail / overhang) hanging off — and on a circular plasmid the flap wraps the origin as it should.

### New features

- **Any `primer_bind` feature now reads as a primer — inline bases, and a flap when known.** Whatever the origin (Constructor, Synthesis, an imported GenBank/`.dna` file, or a primer you add to the map), a `primer_bind` feature now shows its bound bases inline in the bar — drawn from the template when the full primer sequence isn't recorded — instead of a featureless block. When the full primer *is* known, its 5′ flap renders too.

---

## [1.0.43] — 2026-06-09

### Bug fixes

- **Aligning a sequencing read against a library plasmid no longer renames it with underscores.** When you aligned (Plasmidsaurus, "Diff with another plasmid", or multi-align) against a plasmid whose name has spaces — e.g. "My Plasmid 1" — the alignment label, and the plasmid loaded onto the canvas, fell back to the underscored GenBank LOCUS ("My_Plasmid_1"), which could then get saved as the library name. All three alignment paths now carry your typed display name through, so it stays exactly as you named it.

### New features

- **Migrate Data — move your entire SpliceCraft setup between machines as one portable file.** A new **File ▸ Migrate Data** option packages *everything* — your whole plasmid library, collections, parts bin, primers, features, grammars, codon tables, entry vectors, settings, lab notebook, and full construction history — into a single compressed `.zip`, and imports such a file into another install (a fresh one then picks up exactly where you left off). It's built to be bulletproof: the export writes atomically (you never get a half-written file), and the import backs up your current data automatically, verifies every file's checksum before replacing it, and refuses anything that isn't a genuine, same-or-older SpliceCraft archive — so a corrupt, foreign, or tampered file can never clobber your data. Large, re-downloadable HMM databases are left out by default (their catalog travels with you, so you re-download them on the new machine); tick a box to include them.

### Hardening

- The Migrate Data import is fully reversible — your previous data is snapshotted first, so you can undo with `splicecraft update --restore-pre-update latest`. The packaged file set is driven by the same internal registry the pre-update snapshot uses, so it automatically stays complete as SpliceCraft grows.

---

## [1.0.42] — 2026-06-09

### Bug fixes

- **Synthesis → Clone Fragment no longer saves a stray unprimed copy of your fragment, and the cloned L0 plasmid is the real thing.** Cloning a composed fragment used to (1) silently save the raw, unprimed coding sequence to your library before you'd done anything, and (2) — on a fresh install with no entry vector configured — save a "cloned plasmid" that was really just the bare insert with no cloning sites. The net effect looked like the same unprimed fragment saved three times under different names. Clone Fragment now goes straight to a method chooser (nothing saved, nothing on your canvas touched), and the saved plasmid is the part *actually cloned into the entry vector* — a full circular plasmid — alongside the orderable linear primed fragment, each carrying its domestication primers and full construction history.

### New features

- **Clone Fragment now asks how to clone, the moment you click it.** A chooser lists every cloning grammar (Golden Braid L0, MoClo, your custom grammars) plus **Gibson** and **Traditional (restriction / ligation)**. Modular grammars hand the fragment to the Parts Domesticator, prefilled; Gibson and Traditional open the Constructor on the matching tab with the fragment already pasted into the lane box. You name the fragment and the plasmid later, at the save step — not up front.
- **An entry-vector picker appears automatically when the grammar you chose has none bound.** Instead of silently producing a stub backbone, SpliceCraft asks you to pick an acceptor plasmid from your library and **validates** that it actually carries the grammar's dropout cassette (at least two of the grammar's enzyme sites) before binding it — so a fresh install can't quietly degrade the clone. The binding is remembered for next time.
- **Clear buttons on the Synthesis DNA and Protein tabs.** Every keyboard reset now has an on-tab mouse twin; both prompt to save first if you have unsaved edits.

### Hardening

- The Clone Fragment handoff carries your composed sequence through **byte-for-byte** — no missed bases, no truncated plasmids — never writes to your library until you explicitly save a deliverable, and never overwrites whatever plasmid you have open on the canvas.

---

## [1.0.41] — 2026-06-09

### Bug fixes

- **Domestication / cloning primers now reach the 60 °C target Tm on low-GC templates.** Designing primers for an AT-rich fragment — e.g. a CDS codon-optimized for a low-GC host like *E. faecium* — produced binding regions stuck around 50 °C instead of the intended ~60 °C, because the annealing region was hard-capped at 25 bp and a 25-mer simply can't get an AT-rich arm up to 60 °C. The binding region now grows as needed to hit the target, while the **whole oligo (binding + the Golden Braid/RE tail) is capped at 50 bp** so synthesis stays in the cheap/standard range. High-GC templates are unaffected (they still settle on the shortest arm nearest the target). Applies to every primer path: Golden Braid domestication, traditional/Gibson cloning, plain binding primers, and the Scrub re-circularization primers.

### Hardening

- **A clearer error when SpliceCraft is run against a too-old Textual.** Launching under a system Python that carries a distro-packaged Textual (e.g. Ubuntu's `python3-textual`, currently 2.1.2) used to fail with a cryptic "Invalid CSS property" deep in startup. SpliceCraft now checks the Textual version up front and, if it's below the required 8.2.7, prints exactly what's wrong and how to fix it (use a virtualenv or `pipx`).

---

## [1.0.40] — 2026-06-09

### Bug fixes

- **Copy-to-clipboard now works on far more terminals and on every OS.** SpliceCraft relied on the OSC 52 terminal escape to set your clipboard, but a number of terminals silently ignore it — notably GNOME Terminal and other VTE-based terminals on Linux/Wayland, oversized copies, and `tmux` without clipboard passthrough — so F9 diagnostics, sequence copies, and the like would say "copied" while your clipboard stayed empty. SpliceCraft now uses your operating system's real clipboard tool first (`wl-copy` / `xclip` / `xsel` on Linux, `pbcopy` on macOS, `clip` / PowerShell on Windows, `clip.exe` on WSL, `termux-clipboard-set` on Android), which actually sets the clipboard *and confirms it worked*; OSC 52 stays as the fallback for remote/SSH sessions. If copy still doesn't work, install the matching helper — e.g. `sudo apt install wl-clipboard` on a Wayland desktop, or `xclip` on X11.

---

## [1.0.39] — 2026-06-09

### Bug fixes

- **`splicecraft update` no longer claims success when it didn't actually update.** If you ran the updater in the first minute or two after a new release, it could print "Upgrade complete" while leaving you on the old version. The cause is a brief, unavoidable timing gap at PyPI right after a release: the page that tells SpliceCraft "a new version exists" can update a minute or two before the index that `pip`/`pipx` install *from* catches up — so the upgrade command runs, sees "already up to date", and exits cleanly without changing anything. The updater now **verifies the version actually changed** afterwards and, if it didn't, says so plainly ("still on X — PyPI may still be propagating; wait a minute and run `splicecraft update` again") and exits with an error instead of a false success. Pinned installs (`--pin`) are verified to land the exact version requested.

### Hardening

- **Spurious "Tests failed" emails after a clean release.** A couple of terminal-UI tests could intermittently fail on GitHub's slower shared CI runners (a tab hadn't finished switching when the test checked) even though they passed on every local release. The test now waits for the UI to fully settle, so CI stops sending false-alarm failure notices for releases that are actually fine.

---

## [1.0.38] — 2026-06-09

### Hardening

- **The update check can no longer be broken by SpliceCraft's own success.** The previous fix raised the size limit on PyPI's metadata so it wouldn't be hit again for thousands of releases — but a hard limit on an ever-growing file is always a deadline. Now, if a response is ever too large (or arrives garbled), the check recovers the version from the *start* of the response instead of giving up, so the "is there an update?" question keeps working no matter how big the metadata grows. The size limit stays as a pure safety guard against a hostile or misconfigured server.
- **A failed update check now tells you what actually went wrong.** Previously *every* failure — unreachable network, an over-large response, an unreadable one — printed the same "Could not reach PyPI", which sent people to debug a connection that was perfectly fine (this was the surface symptom of the v1.0.37 bug). `splicecraft update` now gives a distinct message for each cause and always says "PyPI itself is reachable" when that's true, and the logs/diagnostic bundle record the response size on every check plus the precise reason on any failure — so a recurrence is visible as a trend long before it's a problem.

---

## [1.0.37] — 2026-06-08

### Bug fixes

- **`splicecraft update` (and the in-app "update available" notice) no longer falsely report "Could not reach PyPI."** The check reads PyPI's package-metadata file, which grows with every release and had quietly outgrown an internal size limit — so the check gave up as if you were offline, even when PyPI was perfectly reachable. The limit now has years of headroom, and a genuinely oversized response is reported distinctly instead of looking like a connection error. (A manual `pipx upgrade splicecraft` was never affected.)
- **No more false "another instance is already running" lock-outs from look-alike paths.** SpliceCraft keeps one instance per data directory by checking whether the process that holds the lock is still alive. That check was too broad: it treated *any* process whose command line merely contained the text "splicecraft" as a running copy — including the interpreter under a `…/pipx/venvs/splicecraft/` path, a project folder named `SpliceCraft`, or an editor with `splicecraft.py` open. On a long-running machine where the saved process id had since been recycled to one of those, you could be locked out of your own library. The check now matches only the actual SpliceCraft command, so unrelated look-alikes no longer trip it.

---

## [1.0.36] — 2026-06-08

### New features

- **Golden Braid primers: set the annealing Tm.** The Golden Braid tab of the primer designer now has a **Tm** field (default 60 °C), like the Detection, Cloning, and Generic tabs. It targets the *binding* portion of each primer — the part that anneals to your template, excluding the enzyme/pad/overhang tail — and sizes the annealing arm to hit your chosen Tm. When a region can't reach the target within the usable length window, the closest achievable Tm is used and the result is flagged "(closest to N°C target)" so you can see it landed on a next-best.

### Bug fixes

- **The panel-focus keys no longer undo a manual sequence-panel resize.** If you drag the map/sequence split to your preferred height, then press F4 (sequence only) and F5 (all panels), the sequence panel now returns to the height you set instead of snapping back to the default.
- **Arrow keys work in a maximized sequence panel.** After F4 shows only the sequence panel, the arrow keys now move the base cursor even if you hadn't clicked a base first — previously they did nothing (or scrolled). The cursor wakes on the first visible base, then navigates from there.

---

## [1.0.35] — 2026-06-08

### Bug fixes

- **Saved PCR amplicons now keep their primers properly.** When you save an amplicon to your library from the Simulator, its forward and reverse primers are now recorded as real primer-binding features — so on reload they show their true binding position on the circular map and in the sequence panel (including any 5′ tail), and they're counted in the primer-usage index. Previously the primer sequence was tucked into a plain note the viewer ignored, so a reloaded amplicon showed only a bare bar and its primers went uncounted.
- **Roomier input boxes.** Several text fields were too narrow to read what you'd typed. The Primer Designer's annealing-Tm, primer-length and amplicon-size boxes, the Gibson Assembly minimum-overlap box, and the ORF Finder minimum-length box now show their values with room for the cursor.

---

## [1.0.34] — 2026-06-07

### Bug fixes

- **Modals fit small / low-resolution terminals.** Every dialog is capped to the viewport, so on a small window (e.g. a non-maximized terminal on a 1080p laptop) a wide or tall modal no longer renders partly off-screen with its buttons out of reach. The two-pane Enzyme Collections dialog reflows to fit, and the Gibson Assembly "Paste DNA" box is now tall enough to actually show a pasted sequence (it was clipped to about two rows).

### Improvements

- **RBS / operon design is ~2× faster.** The reverse RBS designer uses a coarse-to-fine search instead of an exhaustive scan, so per-gene tuning in the Operon Design tab returns in a couple of seconds instead of 5–7.
- **UI consistency pass.** One slim scrollbar theme everywhere; the selected radio button is clearly highlighted in every group; the assembly-lane controls across the Constructor (Golden Braid / MoClo), Gibson, and Operon Design tabs now use consistent, evenly-sized icon buttons (↑ ↓ ✕) with tooltips and proper spacing; and the Operon Design tab gained filled section headers + an even panel split, so it no longer jumps width when you switch between the Synthesis tabs.

---

## [1.0.33] — 2026-06-07

### New features

- **Fetch proteins from NCBI by accession.** The Operon Design tab's protein library gains a **Fetch** button — type an accession (e.g. `AAK98552` for luxC) and SpliceCraft pulls the protein straight from NCBI into your collection, the same way it fetches plasmids. Building an operon from published parts (like the luxCDABE + frp bioluminescence genes) is now a few keystrokes.

### Bug fixes

- **RNA folding now matches ViennaRNA exactly on large loops too.** An internal rounding step diverged by 0.01 kcal/mol on hairpin / internal / bulge loops larger than 30 nt (rare, and below the resolution of the original validation set). The folder now reproduces ViennaRNA to the cent at *every* loop size.

### Hardening

- **A full adversarial audit of the RNA / RBS / operon engine.** The structure evaluator now rejects chemically-impossible structures (non-canonical pairs, sub-3-nt hairpin loops) with a clear error instead of crashing or returning a nonsense energy. The `rbs-strength` / `assemble-operon` / `design-rbs` agent endpoints now always return valid JSON and reject infinite / not-a-number targets, over-long sequences, and boolean indices with a clean 400 rather than a 200-with-`Infinity` or a 500. Editing an operon (adding a gene, changing the promoter or terminator) now correctly invalidates the previous assembly, so an export can never ship a stale sequence. And the folding engine's shared model is built under a lock.

---

## [1.0.32] — 2026-06-07

### New features

- **Operon Design workbench.** A new "Operon Design" tab in the Synthesis screen for building tuned bacterial operons end-to-end. Keep a library of **protein collections** (add a protein by pasting its sequence, or grab a CDS from any plasmid in your library with **From feature**), drop proteins into an **assembly lane**, set a **target relative RBS strength** per gene, and **Assemble** — SpliceCraft codon-optimizes each CDS and reverse-designs each ribosome binding site *in its real context*, so the achieved strength tracks your target (a gene the surrounding sequence can't drive strongly is flagged honestly). The finished operon — promoter + RBS + CDS per gene + terminator — drops into the DNA tab **fully annotated**, ready to add cut sites or clone as a fragment. Also scriptable via the new `assemble-operon` agent endpoint. Pure-Python, built on SpliceCraft's own RBS engine — no external dependencies.

---

## [1.0.31] — 2026-06-06

### New features

- **Ribosome-binding-site strength prediction + design (E. coli), built in.** SpliceCraft can now estimate how strongly a ribosome binding site drives translation, and **reverse-design a 5′UTR** (Shine-Dalgarno + spacer) to hit a target strength — pure Python, no external library. It's a biophysical model on top of the new RNA folder/cofold: it weighs the SD : anti-SD match, the 5′UTR structure that hides the site, the spacing to the start codon, and the start codon itself. Strengths are **relative** — ideal for tuning one gene against another (the operon use case), not an absolute rate. Available through the agent API: `rbs-strength` (predict), `design-rbs` (reverse-design to a target), and `cofold-rna` (heterodimer ΔG, e.g. an anti-SD : mRNA hybrid). The foundation for the operon expression-tuning tools coming next.

---

## [1.0.30] — 2026-06-06

### New features

- **RNA secondary-structure folding, built in.** Give SpliceCraft an RNA (or DNA) sequence and it computes the most stable secondary structure — the dot-bracket fold and its free energy (ΔG in kcal/mol) — using the standard Turner-2004 nearest-neighbor thermodynamics. It's pure Python with **no external library to install** (no ViennaRNA), yet it reproduces ViennaRNA's energies exactly. Available now through the agent API (`fold-rna`), and it's the foundation for the operon / gene-expression-tuning tools coming next.

---

## [1.0.29] — 2026-06-06

### Hardening

- **Sequence alignment is now fast on *every* platform — no `edlib` needed.** SpliceCraft has a new built-in pure-Python aligner that replaces the old Biopython fallback wherever the optional `edlib` turbo has no prebuilt wheel (ARM64 Linux, Python 3.14+, native Windows, and any fresh install without it). A real ~18 kb Plasmidsaurus read at ~99% identity now aligns in **~0.7 s instead of ~8.6 s** (~12× faster), with identical results — so bulk sequencing QC is quick everywhere, not just where `edlib` happens to ship a wheel. `edlib` is still used automatically as a turbo where its wheel exists (x86-64 / macOS on Python 3.10–3.13) and is now purely optional: nothing slows to a crawl, and nothing breaks, if it's absent.

---

## [1.0.28] — 2026-06-05

### Bug fixes

- **Installs cleanly on the newest Python and fresh distros (e.g. Ubuntu 26.04 / Python 3.14).** `pipx install splicecraft` was failing while trying to compile `edlib`, which publishes no wheel for Python 3.14 — or for ARM64 Linux — and, unmaintained since 2022, never will. SpliceCraft now uses its built-in Biopython aligner on those targets, so the install needs no compiler or dev headers. (The fast `edlib` aligner is still used automatically on x86-64 / macOS with Python 3.10–3.13 — identical results, just faster.)
- **Installs cleanly on Intel Macs.** `biopython` is pinned to a release that still ships Intel-macOS wheels (its newest version dropped them), so Intel Macs no longer have to compile Biopython at install.

### Hardening

- **Releases are now gated on dependency wheel coverage.** A new pre-release check verifies that every required dependency installs from a prebuilt wheel on every supported platform **and Python version (now through 3.14)** — or is a documented compile-from-source case (primer design's `primer3-py` on ARM64, which needs a one-time `build-essential` / Xcode CLT) — so a dependency quietly dropping wheels for a new Python or platform can't ship an un-installable release again.

---

## [1.0.27] — 2026-06-05

### New features

- **Set up HMM databases from the agent API.** External agents and scripts can now register a custom HMMER `.hmm.gz` source and download + index any database — the built-in Pfam-A / NCBIfam, or a custom URL — completely headless. The files land exactly where the in-app catalog downloader puts them, so `hmmscan` can use them right away. Mirrors the HMM-database window's **Add** and **Download** buttons.
- **The Part Domesticator pre-fills the fragment name.** When you send a fragment from the Synthesis composer into the Domesticator, its name now comes along — no more re-typing the part name you just gave it.

### Bug fixes

- **Synthesis and Constructor primers keep their name.** A primer designed during domestication now shows the same name everywhere — its entry in the primer library, the `primer_bind` features on both the fragment and the cloned plasmid, and the construction history — instead of a generic "forward primer" / "reverse primer". One name, every view.

---

## [1.0.26] — 2026-06-05

### New features

- **See any codon table as the classic genetic-code chart.** The codon-table manager has a new **Chart** tab: pick any table from your library and SpliceCraft draws it as the textbook genetic-code grid — first base down the left, second base across the top, third base within each cell, synonymous codons bracketed and named (stops spelled out). Every codon is annotated with how often it's used *within its amino-acid family* (relative synonymous usage), and each amino-acid family's single most-used codon is highlighted in bold green for easy visual identification — family-wide, so a codon split across cells (Leu, Ser, Arg, and the three stop codons as one family) lights up exactly once. Tables you add on the **Fetch**, **Build from genome**, or **Import TSV** tabs show up in the Chart picker too.

### Bug fixes

- **Arrowless features stay arrowless after save/reload.** A feature you set to **None (arrowless ▒)** — e.g. the *Primer Padding* flanks on a cloned fragment — was quietly coming back as a forward **▶** arrow the next time you opened the plasmid. The GenBank format can't tell "arrowless" from "forward" on its own, so SpliceCraft now records the arrowless choice alongside the feature and restores it on load. Forward, reverse, double-stranded, and origin-spanning features are unaffected.

---

## [1.0.25] — 2026-06-04

### New features

- **The codon-table manager is one tabbed window now.** Browsing, **Fetch from Kazusa**, **Build from genome**, and **Import TSV** each get their own roomy tab instead of being crammed into a single pane with pop-up dialogs stacked on top. Add a table on any tab and you land back on the **Library** tab with the new table highlighted and ready to **Use Selected**. The manager opens from the Synthesis composer's **Manage** button, **Settings ▸ Codon Tables**, and the Mutato / Constructor codon pickers.

### Bug fixes

- **Synthesis opens the composer in one click again.** The brief two-item Synthesis dropdown added last release is gone — clicking **Synthesis** (or Alt+Y) jumps straight into the gene-fragment composer as before. Codon tables moved into the tabbed manager above (reachable from the composer's **Manage** button and **Settings ▸ Codon Tables**).
- **Codon-table TSV import hint reads correctly.** The "one row per codon: codon `[amino acid]` count" help was silently dropping the optional `[amino acid]` column from the line; it now shows in full.

---

## [1.0.24] — 2026-06-04

### New features

- **Build a codon-usage table straight from a genome.** The codon-table manager has a new **Build from genome** option: give it an NCBI assembly accession (`GCF_…`/`GCA_…`) or just a taxid, and SpliceCraft fetches that genome's coding sequences and builds a usage table for you — no command line, no scripts. Choose **Highly-expressed genes (ribosomal proteins)** — the recommended bias for strong heterologous expression — or **Whole genome**. The table joins your library and works everywhere codon optimization does (Synthesis, Mutato). The manager is now reachable straight from the menu bar under **Synthesis ▸ Codon tables** (the Synthesis menu is a short dropdown: *Synthesis workspace* / *Codon tables*), as well as the Synthesis screen's **Manage** button. Automation can build tables too, via the `add-codon-table` agent endpoint with `source: "genome"`.

### Hardening

- **The genome builder is defensive end to end.** The download is size-capped and retried once on a transient hiccup, redirects are bounded and kept on HTTPS, and the archive is opened with zip-bomb guards. A bad accession, a taxid with no reference genome, an assembly with no annotated genes, or an oversized (e.g. large eukaryotic) download each surface a clear, specific message instead of failing obscurely. Ribosomal-protein tables automatically backfill any amino acid the r-proteins happen to lack (some are cysteine- or tryptophan-poor), so every protein still optimizes cleanly.

---

## [1.0.23] — 2026-06-03

### Performance

- **Saving is far faster on large libraries, and your data folder shrinks a lot.** Plasmid sequences are now stored once in a shared, content-addressed store instead of being copied in full into every collection *and* into the active-library file. A plasmid that lived in several collections used to be written many times over; now it's stored a single time and referenced. In practice `collections.json` drops from hundreds of MB to a few MB, and an edit/add/delete/collection-switch no longer rewrites that whole file — so working in a big library is much snappier. It's automatic: each library/collection migrates the first time it's saved, and older files are read transparently in the meantime.

### Hardening

- **The new sequence store is built to be bulletproof.** Every stored sequence is content-addressed (named by its SHA-256), written atomically, and re-verified on both write and read — a corrupted or truncated sequence is caught loudly and never silently returned as wrong/empty. A save aborts rather than record a reference it couldn't safely persist. Superseded sequence files are reclaimed only by being **quarantined** (recoverable for 30 days), never hard-deleted, and that cleanup refuses to run if it can't fully account for what's still in use (including everything referenced by your backups). The store is included in the pre-update snapshot and Master Delete, so upgrade-rollback and full-wipe both stay complete and consistent.

---

## [1.0.22] — 2026-06-03

### Performance

- **Switching collections is faster and far lighter on disk.** Loading a different collection used to copy the *entire* outgoing collection into a recovery folder on every switch — a ~150 MB write each time on a big library, for data that was never actually at risk (it stays safe in your collections file). That redundant copy is gone, so switching is quicker and no longer piles up gigabytes of spillover.
- **Backups no longer balloon your data folder.** Older timestamped backups are now compressed (~4–5×) and the per-file backup history is size-capped; the recovery-spillover folder is bounded too. On a heavy library this reclaims **several GB the first time you launch** — automatically, in the background. Your most recent backup stays uncompressed so a restore is still instant.

### Bug fixes

- **Switching from a large collection to a much smaller one no longer fails.** The safety guard that refuses a sudden >90% shrink of a file (the one that protects you from an accidental wipe) was mistakenly firing on a *legitimate* collection switch and could block it. Collection / parts-bin / primer-set / project switches are now recognised as safe state transitions and go through cleanly.

### Hardening

- **More robust recovery from corrupted data files.** If a data file *and* its most recent backup are both unreadable (e.g. two bad saves in a row), SpliceCraft now walks back through the older timestamped backups — decompressing as needed — and restores from the newest one that's intact, instead of starting empty.
- **Every save is verified before it replaces your file.** A save is now read back and sanity-checked before the new version swaps in, so a truncated or corrupted write is caught and the previous good file is left untouched.

---

## [1.0.21] — 2026-06-03

### Performance

- **Marking plasmids is now instant on a big collection.** Toggling a plasmid's mark (Space) rebuilt the entire library table — a full re-sort + per-row repaint — just to flip one glyph; it now repaints only that row's marker cell (O(1)). The primer library got the same treatment last release; both libraries now mark without lag, scroll, or cursor jump.
- **Drag-selecting in the sequence panel is smoother on large plasmids.** A click-drag repainted the whole panel on every mouse-move pixel; since a terminal fires several moves per character cell, that was a lot of redundant redraws. It now repaints only when the selection crosses into a new base — identical selection, far fewer renders.

---

## [1.0.20] — 2026-06-03

### New features

- **Both cure routes now prove the result is seamless.** Scrub already verified Golden Braid by simulating the BsaI digest + ligation against the cured plasmid; the **QuikChange** route now gets the same guarantee — it simulates the primers against the original template and confirms they reconstitute the cured plasmid *exactly*. Either way the report shows **✓ Verified** when the only differences from the original are the removed cut site(s), so you know before ordering primers that the cure is byte-for-byte seamless.

### Bug fixes

- **Marking many primers no longer lags on a large library.** Toggling a primer's ★ mark rebuilt the entire library table every time; it now updates just that one row, so marking stays instant even with thousands of primers (and the scroll position + cursor never move).
- **Parts Bin cloning fails gracefully on an un-cloneable part.** "Copy cloned" and the library-mirror save now skip cleanly (with a notice) if a part can't be turned into a record, instead of risking a crash on an empty result.

### New features

- **Scrub can now cure sites by Golden Braid assembly, not just QuikChange.** The Scrub tab has a new **Re-circularize** choice: *QuikChange* (the existing one-plasmid, no-cloning route) or **Golden Braid** — it splits the plasmid at each cure into BsaI-tailed PCR fragments that a one-pot Golden Gate (BsaI) reaction ligates back together. The 4 nt junction overhangs are the plasmid's own native sequence, so reassembly is seamless: the only net change is the cured sites. Each fragment's primer pair, junction overhangs, and a digest-and-ligate **verification** ("re-assembles to the cured plasmid") are shown; **Apply cure** loads the assembled product, **Save primers** / **Add to Map** handle every fragment. Because BsaI is the assembly enzyme, *every* BsaI site is force-cured (an internal one would be cut mid-reaction) — and if a BsaI site can't be silently removed, Golden Braid is refused with a clear reason (use QuikChange instead). Also on the `scrub-plasmid` agent endpoint via `method: "golden_braid"`.
- **Save primers (Scrub) now lets you name each oligo and pick the collection.** Instead of auto-naming into the active primer collection, *Save primers* opens the same naming + collection chooser the primer designer uses — rename each oligo and route them into any collection (or a new one).
- **Space marks the highlighted item everywhere.** Marking a list item with the space bar — already how the plasmid and primer libraries work — now also marks rows in the feature-merge tables (Add Feature / Edit Feature), so the gesture is consistent across the app.

### Bug fixes

- **Undo after "Add to Map" no longer leaves the primers behind.** Drawing scrub or library primers onto the map then pressing Undo used to revert the canvas but leave the primers saved in the library entry — they "lingered" off-map and came back on reload. Adding primers to the map is now an in-memory edit (the plasmid shows as unsaved); Undo fully reverses it, and the library only changes when you Save.
- **Marking a primer in the Primers library no longer jumps the list.** Toggling a primer's ★ mark scrolled the row to the bottom of the viewport, making it jarring to mark several in a row. The scroll position (and cursor row) now stay put.

---

## [1.0.18] — 2026-06-03

### Bug fixes

- **Saving a plasmid no longer turns the spaces in its name into underscores.** Even after the v1.0.17 fix, pressing **Save** (Ctrl+S) still rewrote a plasmid's library name from *"FFE 6 ENTRY pCambia2300-GREEN"* to *"FFE_6_ENTRY_pCambia2300_GREEN"* — the Ctrl+S save had a *second*, separate place that wrote the space-stripped GenBank name instead of your typed one. Both save paths now keep the exact display name (spaces, `+`, hyphens and all); only the internal GenBank LOCUS id stays sanitised. If an entry already shows underscores, rename it once and the spaced name now sticks across saves.
- **`splicecraft update` on a source / editable checkout now points you at the right folder.** The "refusing to overwrite a developer install" message told you to `cd` into `…/splicecraft.py` — a file, not a directory — so the copy-pasted command failed. It now `cd`s into the repository directory before `git pull`, and the line reads "a developer install (editable)" cleanly.

---

## [1.0.17] — 2026-06-03

### New features

- **Add Scrub's QuikChange primers straight onto the map.** The Scrub tab has a new **Add to Map** button that draws the designed primer pair(s) onto the active plasmid as `primer_bind` features (each stamped with its 5'→3' sequence and drawn where it anneals) — alongside **Save primers** (to the primer library) and **Apply cure** (write the cured sequence to the plasmid). Undoable like any map edit.
- **Primer mismatches now "bump" off the binding row.** In the sequence panel, a primer base that doesn't match the template under it — e.g. a mutagenic / Scrub QuikChange cure — lifts onto the flap row at its own column (the primer reads **bound → flap → bound**), leaving an empty gap on the binding row beneath it, so an internal mismatch is obvious instead of hiding inline. Works for forward and reverse primers (a reverse primer is matched against the complement of the top strand).

### Bug fixes

- **Adding primers to the map no longer renames your plasmid.** Drawing primers onto the active plasmid — from the primer library's *add selected to map*, or Scrub's *Add to Map* — rebuilt the record in a way that dropped its typed display name, so the next **Save** fell back to the space-stripped GenBank LOCUS and turned *"FFE 6 ENTRY …"* into *"FFE_6_ENTRY_…"*. The record now keeps its exact name (and source file path) through a primer-add, so spaces survive.
- **The Mutato modal is now full-screen, scrolls its output, and lines up cleanly.** As a fixed-size centered box it could, on a short laptop screen, clip its title off the top and cram the Scrub tab's action buttons (Apply cure / Save primers / Add to Map / Close) against or under the bottom edge; a long primer report also had no scrollbar and was silently cut off, and a couple of rows were unevenly sized. The modal now fills the whole terminal, the primer report scrolls, and every Scrub row is evenly spaced with the action buttons always in view.

---

## [1.0.16] — 2026-06-02

### New features

- **Scrub a plasmid clean of restriction sites — no cloning, just PCR.** Mutato has a new **Scrub** tab that removes your chosen restriction-enzyme cut sites (default BsaI / Esp3I / BbsI — the Type IIS sites Golden Gate / MoClo can't tolerate) from the plasmid on the canvas using the smallest possible point changes: **silent** (synonymous) substitutions inside any coding sequence — checked against *every* overlapping reading frame, including genes on the opposite strand — and minimal base swaps elsewhere, never creating a new forbidden site in the process. Sites that can't be removed without changing a protein are **reported, not forced**. You get the cured circular plasmid (one click to **Apply to canvas**, fully undoable), an **improved-QuikChange primer pair per locus** (partial-overlap, Liu & Naismith — sliced from the cured sequence so each primer binds exactly where it's drawn), and a ready-to-run **protocol** (PCR → DpnI → transform — no ligase, no fragment assembly). Sites clustered together share one PCR; sites far apart are reported as separate rounds. Also available headless via the new **`scrub-plasmid`** agent endpoint.

---

## [1.0.15] — 2026-06-02

### New features

- **Save the synthesis fragment and the cloned plasmid separately — each with its own name and collection.** When you store a clone from the Domesticator, you can now name the **linear fragment** (the exact sequence you'd send for a DNA-synthesis order — the insert flanked by the designed domestication primers' enzyme sites + overhangs) independently of the **cloned plasmid**, and file each into whatever collection you like. The fragment name defaults to a `FRAG-…` form (editable/clearable), the fragment carries **both domestication primers drawn on it** and is tagged as a *fragment* in the library, and the parts-bin part still files into the bin you choose — so your synthesis orders, your finished clones, and your reusable L0 parts each land where you want them.

### Bug fixes

- **A plasmid built through Synthesis → Parts → clone now shows how it was built.** A clone domesticated from a synthesis fragment used to open its History as a bare "created in SpliceCraft" node with no parents; it now records the full assembly — the insert plus the entry vector it was cloned into — the same way a Constructor build does. (Plasmids cloned before this update get the richer history the next time they're re-saved.)

### Hardening

- **A library primer added to a *linear* fragment no longer draws — or saves — across the ends.** Adding a stored primer to a linear molecule could place it wrapping the (non-joined) ends and persist that wrong location to your library; primer placement is now topology-aware on this path too, matching the map. A primer's unbound 5′ tail on a linear fragment is likewise clipped at the end instead of reappearing at the opposite end.
- **The sequence editor refuses an edit that crosses the origin instead of corrupting the sequence.** Selecting a codon that straddles the origin from the protein lane and pressing `Ctrl+E` could silently duplicate a stretch of DNA; that case is now refused with a prompt to rotate the origin first, backed by a second guard at the moment the edit is applied.
- **Over-large construction history now shows an "(earlier history truncated)" marker** when it's collapsed, instead of silently flattening to a parentless leaf — so you can tell upstream lineage existed. The `Ctrl+F` search fails loudly rather than ever jumping to the wrong base on a mis-cleaned sequence, and the Verification Report's "open in canvas" jump won't land on the wrong plasmid if you navigate away mid-jump.
- **A `Ctrl+F` match that crosses the circular origin now highlights — and copies (`Ctrl+C`) / annotates (`Alt+Shift+F`) — the *whole* match**, not just the part before the origin. Walking a circular plasmid and tagging an origin-spanning repeat now captures the full region in one step.

---

## [1.0.14] — 2026-06-02

### New features

- **Cloned plasmids show how they were built.** Domesticate a fragment into an L0 part and the resulting cloned plasmid now carries the **domestication primers** that built it — each drawn with its **bound** region (where it anneals, including the fusion overhang) distinct from its **unbound** 5′ tail (the enzyme site + pad). You can see the construction at a glance, and regenerate the amplicon later for a synthesis order.
- **Store a cloned part in one step.** Saving from the Domesticator now uses a single dialog to name the **cloned plasmid**, pick the **collection** it lands in, and choose which **parts bin** the part files into — independently of the linear synthesis fragment (which keeps its own name + collection). Keep your linear orders and your finished clones in whatever collections you like.
- **The Parts Bin title bar now shows the active bin** (e.g. *Parts Bin — Acme Labs*), so you always know which bin you're working in.

### Bug fixes

- **"Save to Feature Library" works on a single feature again** — it used to error *"feature isn't in a group"* unless the feature belonged to a group; now a lone feature saves straight to the library.
- **No more underscores in cloned-plasmid names** — a plasmid cloned out of the Synthesis composer keeps its spaces-and-all display name instead of falling back to the underscored, truncated LOCUS form.
- **Capture-to-feature-library moved to `Alt+Shift+C`** (it was `Ctrl+Shift+F`, which terminals intercept — Windows Terminal's Find — and never deliver to the app). The in-app shortcut help and key reference are updated.

### Hardening

- **Primer binding is topology-aware** — a primer on a *linear* fragment no longer "binds" across the (non-joined) cut ends, so its bound/unbound split reflects real-world annealing, not just the circular case.
- **Tidier Synthesis buttons and cleaner labels** — consistent spacing, sizing, and labels on the Synthesis toolbar and protein tab, and stray dots / ellipses removed from button labels throughout the app.

---

## [1.0.13] — 2026-06-01

### New features

- **Find any DNA sequence with `Ctrl+F`.** Search the loaded plasmid for a subsequence — *fuzzy* (allow a chosen number of mismatches) and across *both strands* by default, with circular plasmids matched across the origin. It jumps to the first hit; `n` / `N` then step forward / back through the rest. Every match is highlighted **and** pre-selected, so **`Alt+Shift+F`** annotates it as a feature on the spot — purpose-built for walking a plasmid and tagging repeat regions by hand. *(Adding a feature from the current selection moves from Ctrl+F to **`Alt+Shift+F`** — still "F" for Feature — now that Ctrl+F is the universal find. `Ctrl+/` still searches your existing annotations by name.)*
- **Click a sequencing read on the map to jump to it.** Clicking anywhere on an alignment bar on the linear map now scrolls the sequence panel straight to that position — centered and highlighted — so a misaligned stretch, or the exact base you need to re-edit to match your reads, is a single click away. (The full per-base alignment view is still there in the **Alignment Manager**, `Alt+L` → Enter.)
- **A clearer `Ctrl+E` sequence editor.** The edit dialog now offers **Insert left**, **Insert right**, **Replace**, and **Delete**, and a single base under the cursor counts as a 1-bp region — so you can edit one base or a whole highlighted stretch the same way. A colour-coded live warning spells out exactly what's about to happen — *"You are about to **delete** **5 bp** at cursor"* — updating as you type, and the box is prefilled with the bases you're acting on. **After you submit, the modified bases are highlighted and the view scrolls to center them**, so you see exactly what changed. `Ctrl+E` defaults to **Replace** (selection) or **Insert** (cursor) — never Delete — while pressing **Delete** with no feature selected opens the same dialog set to Delete the base(s) at the cursor (a modal confirm, not an instant delete). Paste still works, with FASTA headers / whitespace / RNA `U`s auto-cleaned.

### Hardening

- The new sequence search is IUPAC-aware (an `N` or other ambiguity code matches anything it can represent), cleans and validates the query (whitespace, FASTA headers, and RNA `U`s are handled; a non-DNA character is flagged rather than silently mismatching), caps the result count on a degenerate query, and refuses to jump to a stale position if you edit the sequence mid-search.

---

## [1.0.12] — 2026-06-01

### New features

- **Construction history for everything you build — not just imports.** Every plasmid you make in SpliceCraft now records how it was made: Golden Braid / MoClo, traditional digest + ligation, Gibson, PCR amplicons, gene synthesis, or a plain "save as new". Editing a plasmid's sequence and re-saving adds an "edited" step. PCR steps record the **primers** they used (name + sequence) and the amplified region — so a plasmid you built from scratch shows the same History detail as one imported from a `.dna` file. Plasmids made before this update get their history filled in automatically the next time the app loads them.
- **The History "Protocol" reads like a bench recipe.** Each step now flows left → right — *ingredients → product* — with a one-line symbol legend, replacing the old backward arrow that wasn't intuitive. The operation (PCR / assemble / Gibson / edit) leads each line, and long steps wrap with a clean hanging indent so the step numbers stay readable.
- **Horizontal scrollbar on the linear map.** When you zoom a linear map in far enough that the sequence is wider than the panel, a scrollbar appears along the bottom — drag it, or click anywhere on it, to move along the sequence.
- **Make a new collection while moving plasmids.** The move/copy-marked-plasmids picker now has a **New collection** button, so you can create a destination on the spot instead of backing out to make one first.

### Bug fixes

- **The history protocol now lists every enzyme of a digest.** A two-enzyme cut (e.g. KpnI + XbaI) used to show only the first ("✂ KpnI"); it now shows them all ("✂ KpnI + XbaI").
- **PCR / "amplify" history steps no longer read "? ↔ ?".** Imported PCR steps kept their primers in a place SpliceCraft wasn't reading — the step detail now surfaces the **primers** and the amplified region. A node a `.dna` file marked with no operation now reads "(no operation recorded)" instead of a literal "invalid".

### Hardening

- **Construction history can't bloat your library over time.** Repeated edits to a plasmid no longer grow its stored history without bound — older steps collapse into a compact summary past a generous recent window.
- **The legacy-history backfill is strictly additive.** The one-time pass that fills in history for older plasmids only ever *adds* history; it never removes, reorders, or rewrites an entry, with an entry-count guard on top of the existing atomic-save + backup safety net.
- Refreshed several dependency version floors to their current releases.

---

## [1.0.11] — 2026-06-01

### New features

- **Alignment is dramatically faster.** Sequencing-read alignment now uses [edlib](https://github.com/Martinsos/edlib) — a bit-parallel aligner — for the heavy lifting. A single read that took ~15–45 seconds to align against an 18 kb plasmid now takes **well under a second**, so bulk-aligning a whole run drops from minutes to seconds. The identity, mismatch, and gap counts are unchanged for any read that aligns well (verified base-for-base on real reads), and on a platform without edlib it transparently falls back to the previous engine — so nothing can break.
- **The alignment overlay shows more nuance when zoomed all the way out.** Each on-screen cell of a read's overlay bar is now shaded by *how much* of the ~160 bp it covers actually binds: solid blue where it matches, gray where it's a gap, and a red shade on blue whose density grows with the mismatch fraction — a faint fleck for a single mismatch, a heavier shade for a partly-matching stretch, solid red where it doesn't bind. So a read that partially binds now reads as a blue/red/gray patchwork instead of an undifferentiated red block, and a lone SNP still shows red in its region — the same granularity you'd get one or two zoom levels in, now at full zoom-out.

### Bug fixes

- **Alignment pop-ups no longer round a near-perfect read up to "100%".** The toast shown after aligning a read, and the alignment detail panel, used to report e.g. "100.0% identity" for a read that's actually one base off — the same misleading rounding the Alignment Manager already had fixed. They now show the true figure (e.g. `99.99%`); a genuine perfect match still reads a clean `100%`.
- **The bulk-align window's k-mer column is now labelled "k-mer match"** so its score — which can read "100%" even for a read that isn't a perfect alignment — isn't mistaken for alignment quality. The Identity / Mism / Gaps columns are the quality read.
- **"Gaps" now means the same thing everywhere.** The Alignment Manager and the bulk-align window count gaps the way the Verification Report always has — as indel *events* (a 5-base deletion is **one** gap), instead of counting gapped *bases* in one view and indels in another. So the same read reads the same in all three.

### Hardening

- **A long bulk auto-align can be interrupted.** Re-pressing Bulk auto-align, or leaving the Sequencing screen, now stops the in-progress per-read alignments promptly instead of grinding through every remaining read — and a quick double-press can no longer stack two confirm windows.
- **Confirming a bulk alignment does less work.** When a read's quality was already computed (while you pressed Bulk auto-align), committing now reuses it without re-reading and re-parsing that read — only brand-new library entries are parsed.
- **The fast aligner self-checks every result.** Each alignment from the new engine is verified to reconstruct the input sequences exactly; if anything looks off — or the engine ever errors — that one alignment quietly falls back to the proven Biopython engine, so a wrong alignment can never reach your identity/mismatch/gap numbers.

---

## [1.0.10] — 2026-05-31

### New features

- **The bulk-align confirm window now shows the real alignment quality for each read.** Next to the k-mer match score — which only tells you *which* library plasmid a read belongs to — every row that's set to align now shows **Identity**, **Mism** (mismatched bases), and **Gaps**, computed by actually aligning each read against its matched plasmid. The alignment runs once, while you press **Bulk auto-align** (the progress bar counts through it), so the confirm window opens with every read's quality already filled in — and that same alignment is reused when you commit, so nothing is aligned twice. A read that's a single base off now reads `99.99% · 1 · 0` here *before* you commit — where the k-mer score alone rounded to "100%" for both perfect and near-perfect reads (a circular plasmid's k-mer score sits at ~99.8% even for a flawless read, so it can't tell a 1-base mismatch apart from perfect).

---

## [1.0.9] — 2026-05-31

### New features

- **The Alignment Manager now shows how many bases are off.** Each stored alignment row gained a **Mism** column (mismatched bases) and a **Gaps** column (gapped bases) next to its identity, so one glance tells you how clean a sequencing read is — a perfect match reads `0 / 0`, and a read that's a single base off reads `1 / 0` — without having to open the read to find out.

### Bug fixes

- **An alignment that isn't a perfect match no longer reads "100%".** A read with even one mismatched base in a large plasmid used to round up to "100.0%" in the Alignment Manager and Verification Report while its colour stayed green — the number said perfect, the colour said otherwise. Identity now shows the true figure when it isn't a genuine 100% (a single off-by-one base in an 18 kb plasmid reads `99.99%`, not `100%`), and a true perfect match shows a clean `100%` so the two are easy to tell apart at a glance.
- **A single mismatched base now shows up red on the map even when the whole plasmid is zoomed to fit.** With a long plasmid scaled down so that each character on screen covers many bases, a lone one-base mismatch in a sequencing read was being painted over by the matching bases around it and vanished. Any on-screen position that contains a mismatch is now drawn red (and a gap grey), so even a one-base difference is visible at the most zoomed-out view.

---

## [1.0.8] — 2026-05-30

### New features

- **Choose which collection to save a synthesis fragment into.** Saving (or Save As) from the Synthesis composer now offers the collection picker — the same one the cloning tools use — so a fragment or back-translated protein can land in any collection, not just the active one. Re-saving keeps editing it in place there (no stray duplicate in the active collection). **Save As** is now enabled only once a fragment has been saved at least once — before that it did exactly what **Save** does, so it just sat there as a confusing twin.
- **A "Kind" badge in the library.** Each plasmid row now carries a small coloured badge identifying it as a **plasmid** (`○`), **fragment** (`/`), **amplicon** (`≈`), or **protein** (`ρ`) — so a glance tells you what each entry is, beyond just its length. New saves are tagged at creation (PCR products → amplicon, the Protein tab → protein); existing entries are classified on the fly from their topology and origin, so nothing in your library is rewritten.
- **A clearer construction-history view.** The History viewer now opens with a **Protocol** summary — a numbered, plain-English recipe of how a plasmid was built (e.g. *"TU_GFP ⟵ pProm + pCDS_GFP + pTerm into pENTR_L1 ✂ Esp3I"*), one line per real assembly step — sitting above the lineage tree. The lineage tree itself is far quieter: it opens collapsed to the finished plasmid and its direct inputs (drill in as deep as you like), a backbone or part that fed several branches is now drawn **once** and then referenced (*"↳ … shown above"*) instead of repeated in every branch, and each row is trimmed to a name, a compact size, and a friendly step verb. A multi-part Golden Braid / MoClo build that used to dump dozens of repeated rows now reads at a glance.

### Bug fixes

- **Restriction sites that straddle the origin now highlight every recognition base.** Clicking the name of an enzyme whose recognition sequence wraps the circular origin (common for Type IIS sites like BsaI / Esp3I sitting at a cloning junction) only coloured the handful of bases before the origin — the rest of the recognition sequence past base 1 was left uncoloured or mis-coloured as spacer/overhang. The whole recognition site (and its cut overhang) is now highlighted correctly across the origin.
- **Primers now always render on the exact bases they bind.** A primer on the map is now positioned by matching its annealing region directly against the loaded sequence, so it sits base-for-base on its true binding site even if its stored position was stale or off — its letters line up with the DNA in the sequence panel, the forward primer reads 5'→3' on the top strand and the reverse 3'→5' on the bottom, and each primer's arrow points *inward* toward the region it primes. (A cloning primer drawn off its real site is a serious, misleading error; this guarantees the displayed binding matches reality.)
- **A primer's 5' flap behaves correctly across the origin and under rotation.** A primer whose binding crosses the circular origin drew its unbound 5' flap twice and split its bar across two rows (one primer looked like two); and rotating the map origin left the flap pinned to the start of the view while the primer moved. The flap is now drawn once, attached to the correct (5') side, and travels *with* the primer through any origin rotation, fully wrap-aware — forward and reverse.
- **Opening a single `.dna` file no longer loses its construction history on re-export.** Importing one CommercialSaaS `.dna` (rather than a whole folder) and saving it to the library kept the sequence but quietly dropped the embedded construction history — and, on export back to `.dna`, every CommercialSaaS-only detail (alignments, custom enzymes, …) along with it. Single-file opens now preserve the history on the library entry and keep a copy of the original bytes, so re-exporting round-trips the history *and* those extra details intact — the same way folder imports already did. Re-saving after an edit keeps the history too. (Files opened this way *before* this update never captured their history, so it isn't stored to recover — for those, the History view now nudges you to re-open the original `.dna` file once to restore the lineage.)

### Hardening

- **History viewer holds up on hostile or huge imported files.** Both history viewers now build their tree iteratively with depth + node caps, so a deeply-nested imported history can't stall the app, and every plasmid name / operation / enzyme label is escaped so a crafted name can't bend the display.

---

## [1.0.7] — 2026-05-30

### New features

- **Codon-optimize a protein straight into the DNA tab.** The Synthesis **Protein** tab gains an **Optimize → DNA** button: it codon-optimizes your protein — with a stop-count selector (1–3, plus a trailing `*` run is honored) and restriction-site scrubbing — and drops the resulting CDS into the **DNA** tab as a fresh, editable fragment, ready to tinker with and save. If the DNA tab already holds unsaved edits, it asks before replacing them.
- **Choose which restriction sites to avoid when optimizing.** A new **Avoid sites** picker — in both Mutato and the Synthesis Protein tab — lets you pick exactly which enzyme cut sites codon optimization should scrub out. The common cloning enzymes are one click away, and a search box reaches the full enzyme set, including your own custom enzymes. Your choice is remembered and shared between both tools. (Still defaults to BsaI.)
- **Cleaner codon-table pop-ups.** The NCBI species-search dialog now opens as a centered, framed pop-up (it previously filled the whole screen edge to edge), matching the rest of SpliceCraft's modals. The codon-usage table and the species-search results are now proper tables — columns (species · taxid · source) with alternating row shading — so long lists are far easier to scan.

### Bug fixes

- **No duplicated start codon when cloning a CDS part.** Cloning a Golden Braid / MoClo **CDS** part whose body begins with its own `ATG` was prepending the `AATG` fusion overhang in front of it, leaving a double start codon (`AATG·ATG…`) in the simulated cloned plasmid — even though the designed primers correctly bind at codon 2. The clone simulation now amplifies with the actual primers (and the parts-bin amplicon / cloned-plasmid previews and the saved `primed_seq` collapse the same overlap), so the cloned sequence has a single start codon with the CDS annotation still covering it. Grammar-agnostic — Golden Braid *and* MoClo.

### Hardening

- **Codon optimization scrubs degenerate cut sites correctly.** The site remover now recognizes enzymes with ambiguous recognition sequences (e.g. AvaII's `GGWCC`, BstXI's `CCANNNNNNTGG`) by matching them against real A/C/G/T — previously such a site could slip through unscrubbed, giving a false sense of safety. Across thousands of randomized proteins × enzyme combinations, every optimized-and-scrubbed sequence still translates back to exactly your protein, stays in frame with only A/C/G/T, and never introduces a *new* forbidden site; an enzyme whose recognition site can't be parsed is skipped instead of failing the whole optimization.

---

## [1.0.6] — 2026-05-30

### New features

- **Codon Tables are now reachable from Settings.** A new **Codon Tables** button (Settings → Advanced) opens the codon-usage table manager — browse, fetch from Kazusa, import your own (TSV), or delete — and *Use Selected* sets the launch-default table that the Synthesis Protein tab picks up the next time you open it.
- **Manage codon tables without leaving Synthesis.** A **Manage** button next to the Synthesis codon-table dropdown opens that same manager; anything you fetch, import, or delete appears in the dropdown immediately, and a table you *Use* becomes the active selection.
- **Append double or triple stop codons when optimizing.** Codon-optimizing a protein in Mutato gains a **stops** selector (1 / 2 / 3) for how many stop codons to append, and a trailing run of `*` in your pasted sequence (e.g. `MGK**`) is honored as-is. Two or three stops are frequency-matched to your organism's own stop-codon usage for robust termination, leading with the strongest terminator.

### Bug fixes

- **Codon-table species search works again.** Searching NCBI for a species or taxon in the codon-table picker (from Synthesis, Mutato, or the Domesticator) failed with an *"XML parser error"* on every query — NCBI's reply opens with a document-type header that the safe XML reader was refusing outright. The reader now accepts NCBI's external header (while still blocking the dangerous kind with internal entity definitions), so species search returns hits as expected.

### Hardening

- **Codon optimization is now covered by an exhaustive correctness sweep.** Thousands of randomized proteins confirm every optimized sequence translates back to exactly your input, contains only A/C/G/T, stays in frame, never introduces a premature internal stop codon, and is reproducible run to run.
- **Incomplete codon-table downloads are rejected cleanly.** A Kazusa fetch cut short by a dropped connection or interrupted Wi-Fi is now refused up front (a table must contain all 64 codons) instead of loading a partial table that could fail later mid-design. Every loaded table — builtin, Kazusa, or your own TSV — is guaranteed to map codons to amino acids by the standard genetic code, so an optimized sequence can never silently encode the wrong residue.

---

## [1.0.5] — 2026-05-29

### New features

- **Paste amino acids straight into the Synthesis Protein tab.** The DNA tab already accepted your terminal's paste (Ctrl+V / right-click / middle-click); the Protein tab now does too — pasted residues land at the cursor, and anything that isn't an amino acid is filtered out for you.
- **Open a protein sequence from a file in the Synthesis Protein tab.** A new **Open** button launches a file browser — expand any folder to any depth — that highlights FASTA and other amino-acid sequence files in pink. Pick one and its sequence drops into the editor: single-entry only, with the FASTA header line stripped automatically.

### Bug fixes

- **Synthesis side-panel buttons no longer run off the edge of the screen.** The four action buttons in the Protein-motif and DNA feature-library side panes were packed into a single row too wide for the narrow pane, pushing the last two off-screen where they couldn't be clicked. They now wrap to a tidy 2×2 grid that stays fully visible at any terminal width.

---

## [1.0.4] — 2026-05-29

### Bug fixes

- **Sequencing alignments no longer show stray 5′/3′ overhangs on circular plasmids.** When a read's origin sat a little off the reference's — which is the norm, since assemblers rarely pick the same start base — the aligner left the origin-spanning bases hanging off both ends as non-aligning tails. It now detects those end tails and rotates the circular molecule to fold them back in, so the read aligns cleanly end to end. Spotted by **Joshua Lerman (Angstrom Innovation)** — thanks for the sharp eye and the detailed report.

### Hardening

- **Re-running an alignment no longer stores a duplicate.** Aligning a read against a plasmid you've already aligned it to now refreshes the existing record in place instead of stacking a second identical copy — so benchmarking or re-checking keeps your library lean and the verification report uncluttered.

---

## [1.0.3] — 2026-05-29

### New features

- **SpliceCraft now runs on (almost) any terminal.** A terminal that isn't set to UTF-8 used to refuse to launch, because the braille plasmid map needs Unicode. SpliceCraft now first tries to switch the terminal to UTF-8 itself (a `LANG=C` shell often mislabels an otherwise-capable terminal), and only if that's genuinely impossible does it fall back to a 7-bit-ASCII plasmid map — backbone, features, DNA helix, and the search spinner all included — that draws on any ANSI terminal. Force the ASCII map any time with `SPLICECRAFT_ASCII=1`, handy if your terminal *claims* UTF-8 but its font can't draw braille (you'd otherwise see boxes instead of dots). This also makes Raspberry Pi / ARM Linux a first-class target — see the platform guide.
- **"What's New" highlights each item's summary in purple.** The leading one-line summary of every change is now tinted purple, so you can scan the gist of a release at a glance and read the detail only where you want it.

---

## [1.0.2] — 2026-05-29

### New features

- **SpliceCraft now installs on native Windows.** `pipx install splicecraft` used to fail outright on native Windows: the HMMER engine behind HMMscan (`pyhmmer`) has no Windows build, and it was a required dependency, so pip reported *"No matching distribution found"*. It's now required only on Linux, macOS, and WSL, and optional on Windows — so Windows users get the full app (editor, maps, primer design, and in-process BLASTN/BLASTP) installing and running natively. Linux, macOS, and WSL are unchanged and still include it.
- **HMMscan on Windows now explains itself instead of looking broken.** Local HMMscan needs that POSIX-only HMMER engine, so on Windows the HMMscan button now shows a notification — local HMMscan isn't available on Windows; run SpliceCraft under WSL2 — rather than a confusing error. Everything else on the BLAST tab works natively.

---

## [1.0.1] — 2026-05-29

### New features

- **Designed primers land marked and in view.** After you save a designed primer pair to the library, the new pair is automatically *marked* and the list jumps to it — so you can send them straight to the map (Add to map) without hunting for where they landed.

### Bug fixes

- **Reverse primers in the sequence panel now read off the bottom strand.** A primer bound to the bottom (reverse) strand was showing the *top*-strand bases in its inline bar — the same letters as the strand printed directly below it. It now shows the bottom-strand bases it actually pairs with; reading the bar right-to-left (toward the ◀) still spells the saved 5′→3′ primer. The in-designer primer preview got the same fix. Primer Library storage is unchanged — primers are still saved 5′→3′.
- **A primer's unbound 5′ tail now wraps correctly in the sequence panel.** When a primer's unbound tail (the 5′ flap that doesn't pair with the template) runs past the right edge of a sequence row, it now continues on the next row at the matching column offset instead of being clipped at the row boundary. It also wraps around the origin (bp 1) — e.g. when you rotate / re-origin the plasmid so the primer straddles it. Forward and reverse primers, and tails that cross both a row boundary *and* the origin, are all handled, and the tail no longer collides with features stacked on the same row.
- **Saving an edited plasmid no longer renames it.** Saving changes to a plasmid (the `*`-marked entry) used to replace the library name with the GenBank LOCUS id — turning spaces into underscores (`My Plasmid` → `My_Plasmid`) because an edited record loses its display name. The save now keeps the name the entry already had in the library. (Already-renamed entries can be set straight again from the library ✎ Rename button.)
- **The plasmid library keeps its selection after a save.** Saving no longer snaps the library list back to the top — the cursor stays on the plasmid you just saved.
- **Deleting a primer keeps the list exactly where it was.** The primer library now removes just the deleted row in place (instead of rebuilding the whole list), so the scrollbar holds its exact position and the cursor stays on a neighbouring primer — no more scrolling back down after removing a single primer.

---

## [1.0.0] — 2026-05-28

### SpliceCraft 1.0 — the beta grows up

After a long `0.x` beta of weekly-to-daily releases driven by real bench
use, **1.0 is the stability commitment**: semantic versioning, a
two-version support window, and frozen on-disk / agent-API / CLI
contracts (see [`V1_GATE.md`](V1_GATE.md)) — drop a `0.x` data directory
into a `1.x` install and it upgrades in place without losing an entry.

It also lands the deepest hardening pass the project has had: the data
layer, the molecular-biology engine, and the network/security surface
were each swept end to end (10 independent review passes), every finding
verified against the real code before it was touched. The full list:

#### New features

- **Add, edit, and delete protein motifs in the Synthesis editor.** The protein-motif library pane (Synthesis → Protein tab) gains **New…** and **Delete** buttons alongside Insert / Edit — build your own custom tags / linkers / signals and remove ones you don't use. Built-in motifs are protected: deleting your edit of a built-in restores the original.
- **Import a custom codon-usage table.** The codon-table picker (used by Synthesis and Mutagenize) gains an **Import TSV** button — paste a tab / space / comma-delimited table (codon, optional amino acid, count) and it's validated and added to your library. Header lines, blank lines, and `#` comments are ignored; `U` is accepted.
- **Group features from the editor.** The Edit Feature dialog gains **Group with…** (merge this feature into a shared group with others on the canvas) and **Ungroup** (drop the group from just this feature, or the whole group).
- **Find ORFs from the menu.** The ORF finder is now reachable via **File → Find ORFs in this sequence…** (previously only via the agent API).
- **More automation reach (agent API).** New endpoints to list and switch parts bins, and to list / inspect / switch / delete HMM databases.
- **"Transfer annotations from…" is back in the File menu.** Copy features from one plasmid onto another straight from the menu — the entry had gone missing.
- **A dash of whimsy: the "Mutagenize" menu is now "Mutato".** Same SOE-PCR site-directed mutagenesis designer, friendlier name.

#### Bug fixes

- **Mutagenesis no longer designs a primer that silently omits the mutation.** For a point mutation a moderate distance from a CDS end, the "fold the change into one outer primer" shortcut could produce a primer that didn't actually carry the change — amplifying wild-type. The shortcut is now only offered when the primer genuinely spans the mutation; otherwise it falls back to standard SOE.
- **The Verification report jumps to the right base for diff alignments.** For an `Alt+\` "diff with another plasmid" alignment, clicking a row now lands on the correct position in your plasmid (it previously used the other plasmid's coordinate frame).
- **A read can no longer show ✓ verified on a bad alignment.** A corrupted / over-100 % coverage value could let a divergent read read as verified; coverage is now clamped consistently.
- **Traditional-cloning products keep features that cross the origin.** A feature spanning the ligation join on a circular product is no longer dropped on save.
- **A corrupt custom-enzyme entry can't stop the app from starting.** A bad recognition site in `custom_enzymes.json` is skipped with a warning instead of crashing launch.
- **CDS features with a non-standard genetic code now translate correctly.** A CDS carrying a GenBank `/transl_table` (e.g. vertebrate mitochondrial, Mycoplasma / Spiroplasma, invertebrate mito) is translated with that NCBI code instead of the standard one — so the protein readout and the copied AA string are right, and a reassigned stop (e.g. `TGA`→Trp) no longer shows a false premature-stop ⚠ on the map.
- **Restriction maps on linear molecules no longer show phantom cut marks** for far-reaching enzymes (e.g. BaeI / BsaXI) matching near the 5′ end.
- **`--no-splash` users now see "What's New"** after an upgrade (and aren't re-prompted for it on the next normal launch).
- **"What's New" no longer drops the newest release** when `CHANGELOG.md` was saved with a byte-order mark (a common Windows-editor artifact).
- **A mistyped command-line flag now shows a clear error** (e.g. `splicecraft --bogus`) instead of being sent to NCBI as a search term.
- **SpliceCraft no longer crashes on launch when its data directory can't be created** (a misconfigured `$SPLICECRAFT_DATA_DIR` pointing at a file, or an unset `$HOME`); it falls back to a temporary directory for the session and tells you on stderr.

#### Hardening

- **Online BLAST / HMM-scan results can't smuggle terminal escapes.** Remote hit text from NCBI / EBI — and agent-supplied names across gels, experiments, grammars, parts, primers, and features — is stripped of control bytes before it reaches the screen.
- **The update check and HMM-database downloads refuse an HTTPS→HTTP downgrade** on redirect.
- **NCBI BLAST tolerates a transient server hiccup** while polling instead of aborting (and leaking the server-side job).
- **Concurrency-safe data writes.** Closed two remaining read-modify-write gaps (agent project-delete, agent folder-import) so simultaneous operations can't drop an entry, and extended the data-safety delete guard to two more cleanup paths.
- **Several dialogs open instantly on large libraries** (BLAST, alignment picker, move/copy, mutagenize, add-feature) — they no longer deep-copy the whole library / collections just to fill a list, and the bulk move/copy commit now runs off the UI thread.
- A settings-save failure now notifies you instead of silently leaving the on-disk copy stale.
- **Background-task failures are now surfaced.** If any background job (save, alignment, import, network) hits an unexpected error that its own handler didn't catch, you get a toast and a log entry instead of a silently frozen panel.
- **Stronger data-integrity guarantees when saving:**
  - A storage-flush (`fsync`) failure during a save is now reported instead of silently returning "saved" over a write a power-loss could lose.
  - If the previous library / collections file can't be read to back it up, the save is **refused** rather than overwriting un-backed-up data.
  - Rapid add / delete / rename of plasmids can no longer let a slower background write land stale state on disk (e.g. resurrecting a just-deleted entry) — the on-disk copy always reflects the latest state.
  - The automation API's `delete-from-library`, `set-plasmid-status`, and `add-current-to-library` calls are now fully serialized with the rest of the app, so a concurrent assembly / save can't drop an entry.
- **The diagnostic bundle no longer embeds your home-directory paths** in its machine-readable event summary (they were already redacted from the human-readable log copies).
- **Online BLAST / HMM results are fully sanitized.** The remaining Pfam clan / type / link fields — and the result-table cells from NCBI / EBI — can no longer smuggle terminal escapes or display markup into the UI.
- **Online BLAST / HMM searches refuse an HTTPS→HTTP downgrade** on redirect, matching the update-check and database-download paths.
- **The HMM-database version check is hardened against a "gzip bomb"** — a malicious version file can't balloon memory on the (24 h-gated) check.
- **Agent-supplied experiment notes / tags and gel notes are stripped of control bytes** before they're stored and rendered.
- **A corrupt custom-enzyme entry can no longer crash a cloning digest** — it's skipped with a warning (matching launch behavior).
- **Gibson assembly accepts fragments written in RNA notation** (`U` is treated as `T`, matching the rest of the app).
- **The update check ignores garbled version metadata** (non-ASCII-digit version strings) and redacts any credentials in a custom `$SPLICECRAFT_PYPI_URL` mirror from the logs.

#### Tests

- New coverage for the codon-TSV parser, the protein-motif editor, the new agent endpoints, and the mutagenesis / alignment / cloning / biology fixes. Plus regression tests for the save `fsync`-failure / unreadable-prior-file refusal and the authoritative-cache write. Full suite green.

---

## [0.9.40] — 2026-05-28

### Online BLAST / HMMscan, choose-your-collection saves, and a BLAST menu

#### New features

- **Search NCBI and Pfam without leaving SpliceCraft.** The BLAST window (`Ctrl+B`) gains an **Online** tab: paste DNA / RNA / protein — or load a whole plasmid or a single feature straight from your library — pick any program (blastn, blastp, blastx, tblastn, tblastx, or `hmmscan` against Pfam), and get hits in a scrollable table just like a web BLAST. Highlight a hit to see its full description, Pfam clan + InterPro link, or an NCBI lookup link. A live spinner + "checked N×" counter shows the search is really running (not frozen), and Cancel stops it.
- **Choose the collection when you save.** Saving an assembly (Golden Braid / MoClo, Gibson, or traditional cloning) or a PCR amplicon now lets you both **name it and pick which collection it lands in** — not just the active one. Gibson products are named by you instead of an automatic "gibson-N".
- **BLAST is now a toolbar menu.** The menu bar's **Edit** entry became **BLAST** — clicking it (or `Alt+B`) opens the same BLAST window as `Ctrl+B`. The former Edit actions stay on their keyboard shortcuts (Edit Sequence `^E`, Undo / Redo `^Z` / `^⇧Z`, Add Feature `^F`, Delete Feature `Delete`).
- **Clearer `?` help screen.** Reorganised so Navigation (panel / viewport keys) comes first, then editing, files, tools, the toolbar menus, and diagnostics — and stale entries were corrected.

#### Bug fixes

- **PCR amplicon names no longer get mangled with underscores.** Accepting the default name when saving an amplicon used to write something like `DEMO_PCR_1200bp_1-1200` into the library row; it now reads cleanly (e.g. `DEMO PCR 1200 bp (1-1200)`).

#### Hardening

- **The bug-report snapshot (`Alt+D`) is more complete** — it now captures the live mouse position and every open dialog, not just the frontmost one.
- **Parts Bin saves are race-safe.** Saving a part from an assembly, from the New Part dialog, or via Load Parts can no longer drop a row when another save runs at the same moment.

#### Tests

- New coverage for the online BLAST / HMMscan parsers + tab wiring, the universal name + collection save flow, and the BLAST menu entry. Full suite green; ruff + pyright clean.

---

## [0.9.39] — 2026-05-28

### Simulator workflow overhaul + app-wide double-click hardening

#### New features

- **The PCR Template is now a dropdown plasmid picker.** Pre-fix the Simulator's template was fixed to whatever was loaded when you opened it. Now the **Template** field is a dropdown of your library plasmids — it pre-selects the plasmid that was active when you opened the Simulator (or, if none was active, the first plasmid in your library). Picking a different plasmid loads it as the new PCR template and clears any stale amplicon results.
- **"Send to Gel lane" actually lands the amplicon on the gel now.** Pre-fix the button only switched to the Gel tab and showed a toast — the amplicon never reliably reached a lane. Now: the first send clears the demo gel lanes (leaving a clean ladder in lane 1), every send appends a new lane to the right carrying its **own** band size (so several amplicons run side-by-side), the screen switches to the Gel tab, and the gel re-renders so the band shows immediately. A gel you've already customised is only appended to — your lanes are never wiped.
- **"Save amplicon to library" now opens a naming dialog with a collection picker.** Name the linear amplicon and choose which collection to save it into (defaults to the active collection). Name / id collisions in the target are auto-suffixed so nothing is overwritten.
- **The Gel pane has a Name field.** A freshly-opened gel is auto-named **Demo Gel** until you add / edit a lane (or send an amplicon over from PCR), at which point it becomes your own gel — rename it in the Name field. The gel-save dialog pre-fills from this name.

#### Bug fixes

- **Gel lane source could be silently corrupted to `Select.NULL`** when a gel re-render fired immediately after a lane rebuild (a freshly-mounted dropdown transiently reports a blank value). The lane reader now ignores that transient and keeps the real source.

#### Hardening

- **App-wide: dialogs can no longer be dismissed twice by a double-click.** Real terminals can deliver two button events for one physical click; combined with Textual's un-guarded `dismiss()`, that could re-run a dialog's confirm action (e.g. a duplicate save) or pop an extra screen / crash with `ScreenStackError`. A shared one-shot-dismiss guard now makes every dialog's close idempotent — applied across **59** dialogs that previously lacked it (the rest were already guarded from earlier sweeps).
- **Simulator buttons hardened against double-fire + edge cases.** Close can't pop the screen twice; Save / Library can't stack two dialogs (which could double-save); Save refuses an empty-sequence amplicon and re-checks the active plasmid both before and after the dialog; Send-to-Gel refuses a zero-length / malformed amplicon and respects the lane cap.

#### Tests

- New coverage: PCR template picker (default selection, no-active-plasmid fallback, pick-changes-template), Send-to-Gel lane behaviour, gel name / demo state, the amplicon save modal + collection commit (collision-rename, missing-collection creation, active-mirror sync), and the app-wide one-shot-dismiss mixin (idempotent dismiss, no extra screen pop). Full suite green (4257 passed); ruff + pyright clean.

---

## [0.9.38] — 2026-05-27

### CDS frame-break warning fixes + code-quality sweep

#### Bug fixes

- **A CDS that ends in multiple stop codons is no longer mistaken for a broken reading frame.** Synthetic constructs routinely end with two or three stops back-to-back (e.g. `…TAA TAG TGA`) for clean ribosome termination. The frame-break `⚠` introduced in 0.9.30 counted every stop past the first as "premature" and flagged these intentional tails. Now a contiguous run of trailing stops collapses to one effective terminator before the check runs — only a stop *inside* the protein body trips the warning. A genuine mid-sequence frame shift (internal stop) still flags even when the CDS also has a trailing-stop tail.
- **The `⚠` frame-break glyph now sits to the left of the feature name with a space, instead of crowding the first letter.** Pre-fix the warning rendered as `⚠lacZ`; it now reads `⚠ lacZ` in both the sequence panel and the circular map so the name stays legible.

#### Hardening

- **Workspace pyright is back to 0 errors / 0 warnings.** The 0.9.30 one-shot-dismiss guard on the Edit Sequence dialog had quietly widened the `dismiss` return type in a way the type checker flagged; annotated as the intentional override it is.
- **Pyright configuration consolidated into `pyproject.toml`.** A leftover sibling `pyrightconfig.json` was silently overriding the `[tool.pyright]` section (split-brain config). Merged into one source of truth; behaviour is identical.
- **Test suite runs warning-free again.** Cleared a stray Biopython LOCUS-parse warning (hand-built fixture with off-spec column spacing) and a Python 3.12 `fork()` deprecation warning in the crash-recovery test.
- **Background save-failure notifications and the slow-worker watchdog no longer emit a spurious "coroutine was never awaited" warning** if they fire after the app has already closed. Both now check the app is still running before marshalling to the UI thread.
- **Removed two exception guards that could never trigger** (bounds-checked feature-selection sync) and narrowed three broad `except Exception` blocks to the specific error they actually catch. Part of a "would any test fail if this guard were removed?" audit pass.

#### Verification

- Sanity-checked every change across v0.9.28 → v0.9.37 against the code + test tree — no hallucinated functions, endpoints, or tests; all claimed symbols present. ruff clean, pyright clean, biology + alignment + smoke suites green.

---

## [0.9.37] — 2026-05-27

### Biology-correctness chain audit — fixes across 4 areas

A 4-area paranoid audit (restriction scanner, primer + PCR sim, domesticator + codon optimization, GB/MoClo/Gibson assembly) surfaced 6 HIGH + 19 MED + 15 LOW findings. This release lands every HIGH and the highest-impact MEDs. Empty `dist/` aside, no expected behavioral changes for users whose workflows weren't hitting the listed bugs — but several silent-corruption paths are now caught.

#### Bug fixes (correctness — highest-stakes)

- **Reverse-strand CDS in the Domesticator no longer designs the wrong protein.** The "Pick a feature from the plasmid" source path was silently dropping `f["strand"]`, so a `-1`-strand CDS got codon-optimized as if it were forward — the synthesized gBlock arrived encoding the RC of the intended ORF. Wrap-aware slice + RC now applied when strand = -1. Symmetric fix added to the `design-gb-part` agent endpoint (new optional `strand` parameter, default 1).
- **Off-frame CDS selections now refused before silent codon corruption.** `_design_gb_primers` translates the insert before codon repair; if the protein covers < 90% of the expected codons (off-by-1/2 selection, `codon_start != 1` partial CDS), the design now returns an `error` instead of substituting synonyms in the wrong reading frame and producing a part with random non-synonymous mutations.
- **`_codon_fix_sites` no longer silently skips C-terminal codons** for un-stop-terminated inserts. New `has_appended_stop` kwarg (default True for back-compat) — `_design_gb_primers` passes False so a forbidden site overlapping the last 1–2 codons is now actually fixed instead of triggering a misleading "no synonymous alternative" abort.

#### Bug fixes (PCR sim — failed-PCR class)

- **In-app designed cloning primers now simulate cleanly.** Pre-fix `_simulate_pcr` did pure exact-match — every primer with a 5' flap (restriction site + overhang on cloning primers from `_design_gb_primers`) silently produced "no amplicons" with no signal. Added a 3'-anchored partial-binding fallback (longest matching suffix of fwd, longest matching prefix of `rc(rev)`, both ≥ 15 bp). The amplicon dict now carries `partial_binding`, `fwd_binding_len`, `rev_binding_len`, and `fwd_binding_tm`/`rev_binding_tm` (binding-region-only Tm, biologically relevant for annealing).
- **IUPAC degenerate primers now raise** instead of silently returning `[]`. The GUI couldn't distinguish "primer was filtered" from "primer doesn't bind"; now surfaces a clear error.
- **RNA `U` → `T`** in PCR-sim input (matches the alignment-stack handling added in 0.9.35).
- **`max_amplicon` no longer silently capped at plasmid size** on small circular templates. Pre-fix `extend_by = min(max_amp, n)` meant a 20 kb max request on a 5 kb plasmid quietly capped at 5 kb. Now uses the full `max_amp` (still bounded by `_PCR_AMPLICON_HARD_CAP`).
- **Palindromic primer-pair tagged** in the result so the caller can warn. When `fwd == rc(rev)`, both `fwd_hits` and `rev_rc_hits` are identical lists and the double-loop produces N-choose-2 garbage cross-pairings. New `palindromic_pair: bool` field in each amplicon.

#### Bug fixes (restriction scanner — was already very clean, two new edges)

- **Linear-mode reverse-strand cuts past the 5' edge are dropped** instead of silently wrapping via `% n`. A non-palindromic Type IIS enzyme matching near the 5' end of a linear plasmid would compute a cut at `position - rev_cut`, which wrapped to a position near the 3' end of the molecule (where the enzyme cannot actually cleave).
- **`_iupac_pattern` rejects unknown characters** in custom enzyme sites instead of letting them into the compiled regex. Pre-fix a stray regex metacharacter (`*`, `(`, `?`) or an RNA `U` typo became part of the recognition pattern. User-supplied enzyme sites are now validated before compile.

#### Bug fixes (GB/MoClo/Gibson)

- **Stale docstring** in `_assembly_fragment_from_source` claimed "smaller of the two released fragments becomes the carried insert" — directly contradicted by the actual `_pick_insert_fragment` priority ladder (backbone-marker → expected-overhang → size fallback). Rewrote to match the code and added an explicit "NEVER reintroduce size-only here" warning.
- **Strategy-3 size-fallback now propagates to the caller** via a `_size_fallback_no_marker` flag on the returned fragment. Pre-fix the picker logged a warning when no fragment carried a backbone marker but the assembly worker silently used the smallest fragment — a multi-TU MOD that outgrew its alpha backbone (the DEMO 26 case) could clone the wrong half.
- **Gibson agent endpoint `min_overlap` floor raised to 10 bp** from 1 bp. Pre-fix `min_overlap=1` was accepted — a chain of fragments all sharing a single base at their ends would "assemble" into junk.

#### Hardening

- **Kazusa codon-table parser** now requires all 64 codons (was 60). A missing rare codon previously surfaced as an unpredictable `ValueError` only when the protein happened to contain that AA; now malformed tables are rejected upfront.

#### Tests

- Updated `test_non_acgt_primer` to expect the new raise-on-IUPAC behavior. 73/73 simulator tests, 193/193 DNA-sanity + circular-math tests pass.

#### Operational

- **Closed open bioconda PR #65823** (v0.9.34 first-submission). All future conda activity is manual via `./release.py --bioconda-only` only when explicitly requested.

---

## [0.9.36] — 2026-05-27

### Audit follow-ups (deferred items from 0.9.35)

The 0.9.35 four-area paranoid audit left a handful of deferred items. This release works through every one.

#### New features

- **Multi-record GenBank files auto-load as a collection.** Pre-fix a `.gb`/`.gbk`/`.genbank` file carrying more than one record was refused outright ("split the file or extract a single record first"). Now: a name picker pops up, you confirm a collection name, and every record imports as a library entry under that collection with features / qualifiers / annotations preserved. Record 1 loads on the canvas. Mirrors the existing multi-record FASTA workflow.

#### Hardening (defensive)

- **CommercialSaaS `.dna` cookie packet validated upfront.** Pre-fix a malformed file lacking the cookie still parsed past the iterator and downstream consumers happily extracted features from junk. Now refuses with a clear "not a valid .dna file" error.
- **GFF3 multi-record `##FASTA` block raises.** Pre-fix the second `>` header silently terminated parsing; only record 1's sequence survived with no warning. Now raises so the user knows the file isn't single-record.
- **HistoryTree sibling top-level `<Node>` elements preserved on round-trip.** Pre-fix only the first node survived parse → re-serialize; siblings were silently dropped.
- **Agent idempotency-cache eviction now O(1).** Pre-fix the LRU eviction did an O(N) `min()` scan over 1024 entries on every PUT under burst — stalled every other agent write while it ran. Now FIFO eviction via dict insertion order.

#### Release-flow change

- **All conda activity removed from the default release flow** (already in 0.9.35; mentioned again here for visibility). `./release.py X.Y.Z` no longer touches conda-recipe or opens a bioconda PR. The `--bioconda-only` flag stays for manual re-submission only when explicitly asked.

#### Empirical resolutions (audit findings tested, no code change needed)

- **Rotation-picker tiebreak**: ran a 200-pair synthetic sweep comparing the current `(n_matches, ungapped_identity_pct)` rank key against a `(score, n_matches)` alternative that includes gap penalties. **Current wins 88.5% vs 82.5% (Δ = −12).** Current ranker is empirically correct on the synthetic distribution; no change. Bench script lives at `scripts/rotation_ranker_bench.py` for future re-runs against real-world data.

---

## [0.9.35] — 2026-05-27

### Four-area paranoid audit + conda detachment

Four parallel deep audits (data persistence, sequence editing, concurrency, GenBank/CommercialSaaS I/O) surfaced 14 HIGH + 25 MED + 20 LOW findings on top of the alignment work already in this version. This release lands every HIGH plus the high-leverage MEDs.

#### Release-flow change

- **Conda recipe sync + bioconda PR step removed from the default release flow.** User feedback that too-frequent bioconda submissions were drawing reviewer complaints. `./release.py X.Y.Z` no longer touches `conda-recipe/meta.yaml` or opens a bioconda PR. The `--bioconda-only` flag is still available for explicit manual re-submission when needed.

#### Data integrity (HIGH)

- **Atomic-write `os.fsync` failures now propagate.** Pre-fix `os.fsync` `OSError` was silently swallowed — a disk returning EIO mid-flush meant the data was NOT on stable storage but `os.replace` proceeded anyway. Power loss after that = lost save with the UI already saying "saved". Now any fsync failure aborts the write.
- **`.bak` rotation order swapped.** Pre-fix the legacy `.bak` was written BEFORE the timestamped `.bak.<ts>` — on ENOSPC during the legacy write, the previous-good `.bak` was clobbered with a truncated file, and the timestamped backup that would have caught the condition came AFTER. Now: timestamped first, legacy second, both raise on failure.
- **`.bak` recovery preserves schema-version stamp.** If main is corrupt and we recover from `.bak`, the recovered envelope's `_schema_version` is now stashed into `_OBSERVED_SCHEMA_VERSIONS` so the next save preserves it. Pre-fix a `.bak` from a newer SpliceCraft would be silently demoted to `_CURRENT_SCHEMA_VERSION`.
- **`.bak` recovery preserves the corrupt main file aside** as `<file>.corrupt-<ts>` so a forensic look at what corrupted the original is still possible after restore.
- **Pre-update snapshot copy now under `_cache_lock`.** Pre-fix `shutil.copy2` ran without the lock and could capture a mid-rename inode → manifest sha256 locked in a half-old/half-new Frankenstein file.
- **Library id-name backfill captures a `_typed_clone` snapshot inside the lock** before saving — prevents a concurrent save from reseating the cache between snapshot capture and disk write.
- **Async collection-sync drain holds `_cache_lock` across its read-modify-write** — closes a window where a synchronous-path save could land between the worker's load and save.

#### Sequence editing (HIGH)

- **Wrap features with 3+ parts preserve origin anchor on bp-0 inserts.** Pre-fix `is_wrap_canonical` required exactly 2 parts; a legal multi-segment wrap location (e.g. `join(900..1000, 1..100, 200..300)` from a multi-exon CDS imported from GenBank) fell through to the generic per-part shift and broke the wrap anchor. Now any 2+ part canonical wrap is preserved.
- **`_shift_range` else branch no longer steals 5' bp from features.** Pre-fix when a replace edit started at or before a feature's start and extended partway into it, the feature's new start became the EDIT start — granting the feature `ins_len` of phantom 5' bp from the inserted payload that never belonged to it. Now the new start is just past the inserted payload.
- **In-place edits (`_apply_record(clear_undo=False)`) refresh the undo stash key.** Pre-fix the key still pointed at the OLD seq-hash after an in-place edit; switching away then back hydrated stale undo snapshots whose embedded record was captured at the earlier sequence state.
- **Feature qualifiers deepcopied in `_rebuild_record_with_edit`.** Pre-fix qualifier lists were aliased between the rebuild output and the source record, so a downstream mutation of the new feature's qualifiers also mutated the source. Safe today only because `_push_undo` always runs first; deepcopy is belt-and-braces.

#### GenBank / CommercialSaaS / NCBI I/O (HIGH)

- **Default topology changed from "circular" to "linear"** in `_normalize_for_genbank`. Pre-fix a record imported from GFF3 / FASTA without an explicit topology was silently relabelled circular on the first GenBank save — corrupting PCR sim and restriction wrap detection downstream.
- **CommercialSaaS `.dna` packet length overrun now raises** instead of silently stopping the iterator. Pre-fix a truncated file would silently load a partial packet list, then `_inject_commercialsaas_history` re-emit only the packets seen — irreversibly truncating the file on save.
- **GenBank export round-trip verify upgraded from feature-count-only to feature-signature.** Pre-fix `len(parsed.features) == len(src.features)` passed even when a wrap CompoundLocation flattened on write. Now compares `(type, str(location), sorted_qualifiers)` per feature so a flatten-on-write surfaces as a round-trip failure rather than silent corruption.
- **NCBI fetch verifies returned accession.** Pre-fix NCBI occasionally redirected an obsolete accession to a different record and we silently accepted it. Now fails loud with the actual vs requested accession.
- **CommercialSaaS DNA-packet builder validates sequence is ASCII upfront** instead of crashing mid-write on `.encode("ASCII")` strict. Pre-fix a stray unicode char produced an opaque `UnicodeEncodeError` after some packets were already serialised → user lost the save with no clear cause.
- **EMBL export now routes through `_normalize_for_genbank`.** Pre-fix it bypassed normalisation — records constructed without `molecule_type` (GFF3 import, programmatic) raised mid-write from Biopython's EMBL writer.
- **LOCUS truncation logs a warning** when the display name exceeds 16 chars so the user knows the on-disk LOCUS no longer matches.

#### Concurrency (MED)

- **`_LIVE_APP_REF` is now refcounted.** Pre-fix concurrent agent-API threads each ran a `if prev_live is None: set; finally clear if prev_live is None` pattern — request A could clear the ref while request B was still running, leaving B's save-failure notifications routing to a dead `None`. Now an `acquire/release` refcount pair makes the slot safe under concurrent agent traffic.

#### Defensive (MED)

- **XML parser caps nesting depth at 256 levels** so a 10k-deep `<Node>` chain in a `.dna` history-tree can't blow the Python stack in downstream consumers.

#### Verified clean (no fix needed)

The audits also covered a long list of areas where everything checks out — `_safe_save_json` chokepoint + authorization gate + sandbox rule; `os.replace` atomicity (POSIX + Windows); catastrophic-shrink token; pre-update snapshot SHA256 verify (before `os.replace`); `_cache_lock` RLock re-entry into `_save_library` chain; `_pairwise_align` thread-safety (fresh aligner per call); autosave timer cancellation across all three quit paths; sacred invariant #10 (undo deepcopy), #8 (`_feat_len` wrap-aware); all 53 `@work` workers re-checked for stale-load token discipline; agent endpoints don't call `_register_alignment` directly from worker threads (route through `call_from_thread`).

#### Tests

- **3 existing tests updated** to reflect intentional behavior changes: `test_fills_topology_linear_default` (renamed from `_circular_default`), `test_fills_missing_annotations_on_export` (topology=linear assertion), `test_truncated_payload_raises` (renamed from `_stops_cleanly`).

#### Deferred audit findings

A handful of MED items were assessed as too design-y for this batch and held for a follow-up release after real-data validation:

- Rotation tiebreak gap penalty (would shift winner for marginal cases)
- `_pick_best_rotation` early-stop vs RC interaction (same regression risk)
- Multi-record GenBank refusal vs picker prompt (UX choice)
- HistoryTree single-node extraction (sibling preservation)
- `.dna` cookie packet validation gate (defensive hardening)
- GFF3 `##FASTA` multi-record raise (current behavior is "first wins")
- Idempotency cache O(N) eviction (perf optimisation)
- Various LOW cosmetic items

### Paranoid alignment audit (already in this release)

User feedback: alignment is the highest-stakes area in the codebase after data integrity. Two adversarial deep audits produced a 23-item punch-list; this release lands every HIGH and MED finding plus the actionable LOW items.

#### Bug fixes (correctness)

- **IUPAC ambiguity counted as match, not mismatch.** Pre-fix the pairwise aligner did strict character equality — a primer with `N` aligned against an `A` target scored the `N` position as a mismatch and dropped `identity_pct`. Now `_pairwise_align`'s match/mismatch counting and all four state-classifier helpers (`_alignment_to_*_segments/letters`) use a new `_iupac_compatible(a, b)` predicate: `N` vs any base = match, `R` (A/G) vs `A` = match, `R` vs `C` = mismatch, etc. The Aligner ITSELF still uses scalar match/mismatch scoring (which biases the layout slightly for ambiguity-rich pairs); identity COUNTING is what surfaces in the UI and that's now biologically correct.
- **RNA `U` silently mismatched DNA `T`.** Pasting an RNA consensus into a DNA-only field used to score 0% identity with no hint why. Now `_normalize_dna_for_align` maps `U` → `T` before the aligner runs.
- **Wrap-spanning alignments produced phantom lanes.** When `_pick_best_rotation` returned target-rotated segments and the rotation point fell inside a matched region, `t_lo/t_hi` spanned the whole plasmid even though most positions had no segment. The lane-packer allocated visual rows at every view position. Fixed at the visibility filter: an alignment only takes a lane when at least one segment intersects the visible bp window.
- **Duplicate alignments under concurrent workers.** Two `_align_worker` invocations completing near-simultaneously against the same target each minted a fresh uuid → merge appended both as distinct stored rows even though aq/at were identical. `_merge_stored_alignments` now does in-batch content-key dedup (`target_id + axis + aq_sha8 + at_sha8`). Dedup is intentionally NOT applied against existing on-disk entries — a user legitimately re-running the same alignment as a new event still gets a fresh row.
- **Alignment Manager save race with workers.** Both `action_open_alignment_manager`'s save callback AND `_persist_alignment_manager_updates` ran the read-modify-write OUTSIDE `_cache_lock`. A concurrent worker flush could interleave: worker loads → manager loads → worker saves → manager overwrites with stale data. Both paths now hold `_cache_lock` across the full RMW (RLock allows the inner `_save_library` to re-enter).
- **`_alignment_target_hash` whitespace-sensitive.** Pre-fix hashed the raw target sequence; if `_normalize_dna_for_align` stripped whitespace at align time, the stale-detection on hydrate compared a clean hash against a raw hash and falsely reported every stored alignment as stale. Now hashes the normalised form (whitespace / digits / FASTA headers stripped, `U`→`T`, uppercase).
- **Frame-shift fall-through corrupted segment positions silently.** `_rotate_aligned_to_original_target_frame` and `_rotate_aligned_to_original_query_frame` used to log + return the inputs unchanged when the cut point wasn't found — but those strings were still in ROTATED frame, so downstream segments rendered at the wrong canvas bp. Now strict: raise `ValueError`. The fall-through is only reachable in `mode="local"` (`_pick_best_rotation` uses global exclusively), so existing flows are unchanged; the raise loudly catches any future local-mode caller.
- **`_stored_id` not validated as uuid4 hex.** A corrupted in-memory `_stored_id` (`""`, `"garbage"`) used to be preserved as-is through serialise — could collide with another entry's id under the merge logic. Now validated as 32-char hex; invalid → fresh uuid.

#### New fields in pairwise-align result dict

- `n_gap_cols` — number of alignment columns where EITHER side has `-` (replaces the misleading `n_gaps`, now an alias for back-compat).
- `n_gap_opens_q`, `n_gap_opens_t` — number of contiguous gap RUNS per side. A 10-bp deletion in the query reports `n_gap_opens_q=1, n_gap_cols=10` — matches BLAST's gap-open semantics that downstream consumers expect.

#### Renderer correctness

- **Off-by-one on the right margin.** The boundary check `margin_l <= col <= margin_l + usable_w` allowed painting at `margin_l + usable_w` (one past the last valid col, bleeding into the right gutter). Changed to strict `<` on the right side at the letter-mode paint AND the arrow-tip placement.
- **Asymmetric clamp in lane packer.** `cx0` clamped to `w-1` while `cx1` clamped to `margin_l + usable_w` — on small terminals the bar could collapse to 1 col. Now both clamp consistently to `[margin_l, margin_l + usable_w)`.

#### Tests

- **30 new tests** in `tests/test_alignment_overlay.py`:
  * `TestIupacCompatible` (10 cases) — pure helper covering each ambiguity code and edge case.
  * `TestPairwiseAlignIupacAndGapFields` (6 cases) — `N` vs `A` matches, `R` vs `C` mismatches, `U` → `T` mapping, gap-cols vs gap-opens distinction.
  * `TestNormalizeMapsURnaToT` (4 cases) — RNA normalisation.
  * `TestRotateFrameRaisesOnFallthrough` (2 cases) — strict-raise on cut-point miss.
  * `TestAlignmentContentKey` (6 cases) — dedup key derivation.
  * `TestMergeDedupConcurrentRace` (2 cases) — in-batch dedup vs. existing-on-disk preservation.
- The pre-existing `test_cut_not_found_falls_back_to_unchanged` was inverted to expect the new strict-raise behaviour.

#### Audit findings deferred

- **Rotation-picker tiebreak** (audit MED): the current `(n_matches, ungapped_identity_pct)` rank can prefer over-padded rotations on length-mismatched pairs. Changing this would shift which rotation wins for marginal cases; held until you can validate against real reads. Documented as a known consideration.
- **`_pick_best_rotation` early-stop vs. RC** (audit MED): the early-stop threshold can skip RC + target-rotation candidates when a forward-rotation candidate scores ≥ 99.5%. Same regression risk; deferred.

---

## [0.9.34] — 2026-05-27

### Alignment Manager: New Align button + identity color tiers

#### New features

- **"New Align…" button in the Alignment Manager.** You can now kick off pairwise alignments without leaving the manager modal. Click New Align, the multi-target picker comes up, mark however many library plasmids you want as targets (Space toggles selection), confirm — the worker runs every alignment, and the manager re-opens automatically with the new rows in the table. Press Save & Close to commit them to the band; the linear plasmid map updates immediately. Pending edits made in the manager BEFORE clicking New Align (visibility flips, deletions) are saved first so the New Align chain never silently drops curation work.
- **Manager opens on plasmids with zero stored alignments.** Pre-fix the modal refused to launch if the plasmid had no alignments yet — you had to know about Alt+A as a separate workflow. Now Alt+L always opens, and the empty-list case is the natural entry point for the New Align button.
- **Identity % cells are color-coded.** The Alignment Manager's Identity column and the Verification Report's identity cell now color the percentage by quality tier:
  - **100.0% (strict, no rounding)** → light blue
  - **≥ 90%** → green
  - **≥ 80%** → yellow
  - **≥ 51%** → orange
  - **≥ 11%** → red
  - **≤ 10%** → gray
  - Non-numeric → neutral white
  Lets you scan a long list and spot the dodgy alignments at a glance. Strict 100% means a literal `n_matches == aligned_len` from the pairwise aligner — a 99.999% read does NOT promote to light blue.

#### Hardening

- **15 new tests** in `tests/test_alignment_overlay.py`:
  * `TestIdentityPctColor` (12 cases) — covers each tier boundary including the strict-100 cutoff, None handling, non-numeric fallback.
  * `TestAlignmentManagerNewAlignButton` (2 cases) — dismiss payload format (`{"_new_align": True, "alignments": [...]}`), pending visibility edits surface to the caller for save-first.
  * `TestAlignmentManagerOpensOnEmptyStorage` (1 case) — modal accepts an empty list and renders zero rows; the caller-side empty-stored gate is removed.
- The `_multi_align_worker` gained an optional `on_complete` callback fired after the summary + flush. The New Align chain uses it to re-open the manager; existing callers (Alt+A) pass it as None for a no-op so behavior is unchanged.

---

## [0.9.33] — 2026-05-27

### Alignment Manager: mark rows + delete marked

#### New features

- **Mark rows for bulk delete instead of nuking everything.** The Alignment Manager (Alt+L) used to give you one bulk option — a destructive "Delete All" button that wiped every stored alignment for the plasmid. Now Space toggles a transient × mark on the cursor row, and the bulk button is "Delete Marked" — only marked rows go. Mark a few bad lanes, delete them, leave the rest untouched. Marks are session-only (the × never lands on disk).
- **Visibility toggle moved to `v`** so Space's new mark binding doesn't collide. Existing Hide All / Show All buttons untouched — they still flip the persistent `visible` flag in bulk. Delete (the keybinding) still removes the cursor row instantly.
- **Status bar shows marked count.** Modal footer now reads "N stored (X visible, Y hidden) · Z marked" so you can see your selection at a glance before pressing Delete Marked. If you press the button with nothing marked, you get a toast hint instead of a silent no-op.

#### Hardening

- **6 new tests** in `tests/test_alignment_overlay.py`:
  * `TestAlignmentManagerMarkAndDeleteMarked` (5 cases) — default-off mark, toggle flips only cursor row, Delete Marked respects the selection, Delete Marked with nothing marked is a no-op, `_marked` flag stripped from the dismiss payload before reaching disk.
  * `TestAlignmentManagerBandRefreshAfterDelete` (1 case) — full round-trip pins down the user-reported "delete doesn't update band" flow: seed two alignments on disk, hydrate, open modal, mark + Delete Marked + Save & Close, verify the band updated to one alignment AND the library entry on disk matches. Passes — the band-refresh path works under the test harness.

---

## [0.9.32] — 2026-05-27

### Alignment overlay name + cross-collection persistence fix

#### Bug fixes

- **Alignments to plasmids in a different collection no longer vanish on restart.** When you ran a Plasmidsaurus zip (or Alt+A) from one collection (say BLUE) but the target plasmid lived in another (say DemoColl), the alignment showed on the band during the session but was lost the moment you swapped records or quit. The flush walked only the active library, which was BLUE's snapshot — couldn't find the DemoColl target's id, returned silently, never wrote anywhere. Now the flush falls back to walking `collections.json` and persists into whichever collection holds the target. You get a toast telling you where it landed ("Alignment saved to "DemoColl" collection — switch there to see it"). For ad-hoc records that aren't in any collection at all (file open, NCBI fetch never added), a clear warning surfaces so you know to add the plasmid to a collection if you want the alignment to stick.
- **Re-flushing the same alignment in one session no longer creates a duplicate row.** Pre-fix `_flush_active_alignments` minted a fresh uuid every serialize pass — so two quick `_align_worker` completions for the same target wrote the same alignment twice to disk. Now the canonical stored id is stamped back onto the in-memory entry (`_stored_id`) the moment serialise lands; the second flush matches it against the existing row by id and updates in place.

#### New features

- **Alignment name painted IN-PLACE on the bar.** When the overlay band is in bar mode (zoomed out), each alignment row now shows its name (read filename / query label) as black text overlaid on the colored bar — the same character reads on blue where the bar matches, red where it mismatches, gray where the read has a deletion. Lets you scan a pile-up and identify every read without losing the bar's data carry. The name truncates silently when the visible bar is shorter than the name; bars under 4 cols wide skip the overlay entirely (a 1-char fragment of a name carries no signal).
- **Lane indicator at the left margin in letter mode.** When you zoom in far enough to see raw bases (1 col / bp), the name overlay would clash with the letters, so it's replaced by a short right-justified lane number (" 1", " 9", "10", "9+" for >99) in the left margin. Fixed-width so the letter area's left edge stays stable across rows — easy to compare pile-ups from a sequencing run base-by-base while still knowing which lane is which.

#### Hardening

- **9 new tests** in `tests/test_alignment_overlay.py`:
  * `TestAlignmentNameOverlay` (12 cases) — pure helper that emits the (col, char, state) tuples consumed by the renderer; covers truncation, min-bar skip, per-column state lookup, empty/whitespace names, unknown-state fallback, and defensive non-int / non-dict inputs.
  * `TestAlignmentLaneIndicator` (9 cases) — 1-indexed format, two-digit rollover, "9+" overflow at width 2, negative / non-int → blanks, zero-width → empty.
  * Cross-collection persistence regression (`test_flush_persists_into_other_collection_when_target_lives_there`) — sets up two collections, loads the target from the inactive collection onto the canvas, registers an alignment, flushes, verifies it landed in the right collection's snapshot AND that `_stored_id` was stamped back so a second flush doesn't duplicate.
  * Helper-level coverage for `_persist_alignments_into_collection_for_target` (returns success path + the "no collection holds the target" case) and `_merge_stored_alignments` (stamp_pairs propagation prevents double-write).
- **Existing 4136-test suite passes** — added cleanup to one downstream test that interrogated the band row's whitespace (the new lane indicator added a leading " 1 " prefix; updated regex strips it before counting internal spaces in the letter area).

---

## [0.9.31] — 2026-05-27

### Tidy: test suite cleanup + doc freshness

#### Hardening

- **Test suite now runs warning-free.** Removed the malformed GenBank fixture in `TestConstructorMultiGrammarTabs::test_per_role_entry_vector_banner` whose hand-built LOCUS line had wrong column spacing AND declared 2500 bp while supplying only 60 bp of sequence — Biopython emitted 14 `BiopythonParserWarning`s per run. Fixture now uses a column-correct LOCUS line that declares 60 bp matching the actual ORIGIN block. Zero parser warnings across all 4136 passing tests.
- **80 stale references removed from test files** across 27 test modules: unused imports (e.g. `from textual.events import MouseMove`, `from copy import deepcopy`, top-level `import pytest` in test files that don't use the decorator), unused local variables (`extras = ...` then never read, `pane = await self._setup_lane(...)` then never referenced), and one f-string with no placeholders. All edits verified by re-running `pyflakes` (down to 8 documented-intentional findings: `# noqa: F401` markers and the `_IUPAC_RE`/`_PATTERN_CACHE` public-API re-exports). No test semantics changed; side-effect-only calls were preserved as bare statements.

#### Docs

- **`CLAUDE.md` line-count stale → fresh.** The "Near-single-file architecture" line claimed `splicecraft.py` (~65k lines) but the file has grown to ~105k. Updated.
- **`docs/agent-api.md` endpoint count stale → fresh.** The inventory header said "90+ endpoints" but the agent surface is now 119 endpoints. Updated to "~120 endpoints across:". `/tools` remains the live source of truth.

---

## [0.9.30] — 2026-05-27

### Sweep #41: CDS frame-break warning — `⚠` next to feature name when more than one stop forms

#### New features

- **A frame-breaking edit on a CDS surfaces a `⚠` next to the feature label.** When a CDS edit (insertion / deletion via Ctrl+E whose length isn't a multiple of 3) shifts the reading frame, the shifted codons often hit one or more premature stops mid-protein. The warning glyph appears at the start of the feature's label in BOTH the seq panel and the circular plasmid map — painted in red on top of the feature's palette colour so it pops. The check fires whenever the translation produces more than one `*` codon (more than the natural terminal stop). Auto-clears the instant frame is repaired (any edit that brings the stop count back to ≤1) or you Ctrl+Z the breaking edit — the next `_apply_record` re-parses, recomputes the count, and the decoration drops away.
- **Render-only decoration — does NOT pollute the on-disk label.** The warning is computed at parse time and stamped as `f["_premature_stops"]` on the in-memory feature dict; the underlying `f["label"]` is untouched, so .gb export, library save, undo snapshots, and feature-edit modal display all see the clean label. Re-importing a .gb the user just saved with a broken CDS still flags it (count re-runs from the imported sequence).
- **Universal Unicode glyph** — `⚠` (U+26A0, Warning Sign) without the U+FE0F variation selector, so it renders as a single text cell on every monospaced terminal font (DejaVu Sans Mono, Cascadia, Menlo, Consolas) rather than the 2-cell emoji form that would break the label's centered layout in narrow feature bars.
- **8 new tests** (`TestPrematureStopWarning` in `tests/test_smoke.py`) covering the glyph constant, the `_feat_decorated_label` clean / decorated / falsy-count / type-fallback paths, `_parse` stamping the flag on a frame-broken CDS, `_parse` NOT flagging a clean in-frame CDS, the warning surfacing through the label decorator, and the flag auto-clearing on a repair re-parse.

### Sweep #40: stop codons render red everywhere

#### New features

- **Every `*` in a translated protein view is now red.** Main canvas seq panel's CDS AA row, synthesis editor's AA+DNA grid, synthesis editor's AA-only row, mutagenesis preview's AA-only mode — all of them now paint the stop codon `*` with a hardcoded red foreground, regardless of the feature's palette colour. Red is the canonical "STOP" colour in every external protein viewer (UCSC Genome Browser, Geneious, SnapGene, ExPASy); a premature stop mid-protein used to hide in plain sight inside whatever the user picked for the CDS colour. Cursor / selection / highlight decorators are preserved — the override is fg-only.
- **5 new tests** (`TestStopCodonStyling` in `tests/test_smoke.py`): `_paint_cds_aa` paints stops red on forward + reverse strands, preserves the `reverse bold` decorator for highlighted stops, leaves non-stop AAs in the feature's palette colour, and the no-stops case never paints anything red.

### Sweep #39: unified sequence-edit modal (Ctrl+E) — insert / replace / delete / copy in one dialog

#### New features

- **Ctrl+E is now an "operations" dialog, not just an insert/replace prompt.** The dialog grew a mode-toggle row at the top: **Insert**, **Replace**, **Delete**, **Copy**. Initial mode follows context — selection → Replace, cursor only → Insert — but you can flip in-modal without closing + re-opening. Delete and Copy don't take input (the textarea hides), they just operate on the selection. Copy writes to the system clipboard via the existing OSC52 / xclip / pbcopy / file-fallback chain and dismisses without touching the canvas; Delete dispatches as a replace-with-empty so the existing canvas-mutation path commits it as one undo step.
- **Multi-line `TextArea` replaces the single-line `Input`.** Paste a 5 kb fragment, paste a multi-line FASTA, paste an NCBI-numbered "  60 ATCG ATCG" block — they all work. On submit, the dialog sanitises: drops FASTA header lines (`>foo bar`), strips all whitespace + newlines, removes leading digit position numbers, upper-cases, and U→T (RNA paste → DNA). The cleaned-up sequence is what gets validated against the IUPAC alphabet and what lands in the canvas.
- **Live preview line** under the mode row says exactly what OK will do: *"→ Insert 1,234 bp at position 5,678"* / *"→ Replace 50 bp (5..54) with 1,234 bp"* / *"→ Delete 50 bp (5..54)"* / *"→ Copy 50 bp (5..54) to clipboard"*. Updates as you type or flip modes — no more "guess what this dialog will do when I hit OK".
- **Ctrl+S and Ctrl+Enter submit** in addition to clicking OK, so a keyboard-driven flow stays on the keyboard. Esc cancels (unchanged).

#### Hardening

- **Region-required modes refuse to submit without a region.** Replace / Delete / Copy with no selection (cursor-only) refuses with a clear status line — picking one of these modes when there's no selection shows the warning in the preview line too, so the user can switch back to Insert. Caller `action_edit_seq` defaults cursor-only to Insert mode now (was Replace-single-base), since Insert is the only mode that genuinely works with just a cursor.
- **Tightened the sanitiser's digit handling.** The original implementation ran `re.sub(r"\d+", "", text)` globally, which silently corrupted any paste containing in-sequence digits (e.g., `"ATCG12345TGCA"` → `"ATCGTGCA"`) without ever surfacing the data loss to validation. Post-hardening: only line-leading position numbers anchored to `^\d+\s+` (the NCBI-numbered-FASTA case) get stripped; in-sequence digits survive to validation and the user sees a clear `Invalid: '1' '2' '3' …` error instead of silently shrinking bases.
- **Input length cap.** Pastes are now capped at 200 kbp (matches `_MAX_FEATURE_SEQ_LEN`). A 50 MB paste of valid IUPAC would previously flow all the way through to canvas-rebuild + the restriction-scan worker, freezing the UI for tens of seconds. Live status line surfaces the cap as you paste; submit refuses with the actual measured size + a suggestion to save the fragment as a feature or library entry.
- **One-shot dismiss guard.** A real-terminal click-cycle can post two `Button.Pressed` events for one physical click (the focus-transition + click-cycle interaction sweep #36's `_InstantPressButton` doc covers). Without the guard, the second event would re-dispatch the caller's `_edit_dialog_result` — committing the same edit twice + stacking two undo snapshots. `dismiss` is now idempotent: the first call flips `self._dismissed = True`, the second is a no-op.
- **OK + Cancel migrated to `_InstantPressButton`** so a single physical click registers on first try (same focus-transition workaround sweep #36 applied to `ColorPickerModal`).
- **16 tests total** (`TestEditSeqDialog` in `tests/test_smoke.py`): the original 11 + 5 hardening tests covering in-sequence digit preservation, whitespace-anchored leading-position-number strip, double-dismiss idempotency, over-cap paste refusal, at-cap paste acceptance.

### Sweep #38: per-row color picker no longer needs two saves to commit

#### Bug fixes

- **Clicking a color cell in the members table opens exactly one picker now.** Pre-fix a single physical click on the color column of a row was firing Textual's `DataTable.CellSelected` event TWICE (~50 ms apart on a real terminal — verified via `featedit.per_row.opened` events in the user log), so two `ColorPickerModal` instances stacked on top of each other. User picked a swatch, clicked Save — the top picker dismissed and the new color landed on the row correctly — but the SECOND picker was still on the stack, opened with the row's old current_color. The user saw it as "the preview reverted to the original color" and clicked the swatch + Save again, dismissing the duplicate. The bug presented as "needs two saves to set the color" even though the first save had already persisted the right value. Fixed with a re-entrancy guard in `_on_cell_selected` on both `FeatureEditModal` and `AddFeatureModal`: if this modal is no longer the topmost screen when the event arrives (because we already pushed a picker / rename / strand modal), the duplicate dispatch is dropped. Same fix protects the per-row label rename + per-row strand picker — all three were vulnerable to the same double-fire.

### Sweep #37: pull primers from the library in the PCR tab

#### New features

- **PCR tab now has a Library/Custom source toggle.** Open Simulator → PCR. A new **Source** dropdown at the top of the PCR pane lets you flip between **Custom (free text)** — the existing behaviour, you type primer sequences free-form — and **From primer library** — each primer slot becomes a Select dropdown populated from your saved primer library, with name + type tag + sequence preview. Pick forward + reverse from the library and click Run — no more re-typing primers you've already saved. Empty library shows a non-selectable "(primer library is empty — save primers first)" placeholder so the picker still mounts cleanly. Library entries dedupe by sequence so the dropdown doesn't carry visual duplicates. Switching modes preserves whatever's in the slot — flip Custom → Library and your previously-typed primer stays in the Input under the hood; flip Library → Custom and your previously-picked sequence is still there for you to edit.

### Sweep #36: color picker single-click

#### Bug fixes

- **Color picker buttons now register on a single physical click.** Picking a swatch + clicking "Auto (clear override)" / Save / Apply / Cancel used to take two clicks each because every button in `ColorPickerModal` was a plain `Button` — the Textual focus-transition gate ate the first click while focus shifted onto the modal, only the second click actually dispatched. User-reported: clearing the color override felt sticky and slow. All five action buttons + the 20 curated swatches now use `_InstantPressButton` (same drop-in pattern that sweep #31 applied to `StrandPickerModal`) so a single mouse-down fires `Pressed` immediately, bypassing the gate.

---

## [0.9.29] — 2026-05-27

### Sweep #35: adversarial audit findings — wrap-feature classifier, k-mer cache cap, delete-RMW lock + 5 hygiene fixes

#### Bug fixes

- **Auto-detect now recognises entry vectors whose backbone marker (rep_origin, KanR, AmpR, etc.) spans the origin.** Previously a wrap-spanning marker (encoded as a `CompoundLocation` of two parts) silently flattened to "covers the whole plasmid" inside `_detect_entry_vector_role` because BioPython returns `min(parts.start)=0` and `max(parts.end)=total` when you call `int(loc.start)` / `int(loc.end)` directly. Both fragments of any 2-cut digest tested positive for the marker → ambiguous → detection skipped. Now feature bounds route through `_feat_bounds` (sacred invariant #9, already wrap-aware for `_rebuild_record_with_edit`), so the marker slots into exactly one fragment and the classifier reaches the right answer. Symptom: rotating an acceptor plasmid in a 3rd-party editor before importing used to randomly break α/Ω auto-bind; now rotation is invariant the way it should be.
- **Bulk-align no longer accumulates hundreds of MB of resident k-mer sets on a long-running session.** The library-side k-mer cache (`_LIBRARY_KMER_CACHE`, keyed by `(entry_id, gb_hash)`) was invalidated on every `_save_library` but had no size cap between saves. A user running 5+ bulk-aligns on a 200-entry library without editing the library accumulated ~200 MB of resident k-mer sets per run — every other sibling cache (`_RESTR_SCAN_CACHE`, `_ENZYME_CUTS_CACHE`, `_BLAST_DB_CACHE`, `_GB_PARSE_CACHE`) has an explicit LRU cap; this one was the outlier. Now capped at 1024 entries with FIFO eviction (oldest insertion wins). Cache hits don't bump position so a frequent re-read of an old entry can't keep it permanently alive at the cost of newer entries.
- **Deleting an experiment project is now atomic against a concurrent agent endpoint that adds a project.** The four-step `_do_delete` sequence (load → save remaining → flip active pointer → mirror experiments) used to take `_cache_lock` inside each individual helper but drop it between steps. An agent endpoint `/create-experiment-project` firing between the load and save would have its new project silently overwritten by the `remaining` list (which was computed pre-add). Now the entire RMW runs under one outer `with _cache_lock:` so the sequence is serialized — `_cache_lock` is an RLock so the inner helpers re-enter freely. Bounded blast radius (single-user app + file lock keeps cross-process out), but agent + UI in-process races were real.

#### Hardening

- **Pre-update snapshot manifest now writes atomically.** The `pre_update_backups/<id>/manifest.json` file that gates snapshot validity at restore time was being written via bare `Path.write_text()`. The staging-dir + atomic-rename gate (`os.replace`) protected the visible snapshot from a truncated manifest in practice, but the layout drifted from the rest of the four-layer data-safety net — every other on-disk artifact in the app routes through `_atomic_write_text` or `_safe_save_json`. Now consistent across the board.
- **Shrink guard spills raw bytes when the prior file isn't JSON-extractable.** If `<file>.json` is valid JSON but the schema is mangled (hand-edited file, future schema we don't recognise yet, corrupted envelope) the shrink guard used to silently skip — `existing_count` stayed at 0 → no warning fired → no spill → the user lost track of what was in the prior file beyond the `.bak.<ts>` rotation. Now a parseable-but-not-extractable prior file (or genuinely invalid JSON) drops a raw byte-level copy into `lost_entries/<file>-raw-<ts>.json` so forensic recovery has something to `cat` / `grep` even if the timestamped rotation has been pruned.
- **Plasmidsaurus zip handle stays closed on any future-maintainer additions.** The dict/tuple setup between `zipfile.ZipFile(...)` and the existing `try/finally` block was exception-free in practice but sat in an unguarded window — wiring in a per-zip lookup that could raise would have leaked the handle until GC ran. Setup moved inside the try so the closure guarantee is tight regardless of future changes.
- **Agent `/list-primers` rejects non-integer `limit` / `offset` and clamps to `[0, 10_000]` at the boundary.** Python list slicing already tolerated out-of-range slice indices, so pre-fix `int(1e308)` didn't actually DoS — but it's tidier to validate at the JSON parse boundary than rely on slice clamping for safety. Booleans now filtered out explicitly (Python's `bool` is a subclass of `int`).
- **Parts bin `markers_redetected` flag now writes atomically.** A torn flag file from a crashed write would otherwise pass the "exists" check at next launch (suppressing the idempotent re-detection) while containing garbage that confuses diagnostic tools.
- **5 new regression tests:** wrap-spanning rep_origin must still classify (`test_wrap_feature_backbone_marker_still_detected`), k-mer cache stays at or below cap after a 5-entry sequence-fallback match (`test_cache_size_stays_at_or_below_cap`), cache hit doesn't reset eviction order (`test_cache_hit_does_not_reset_eviction_order`), `_do_delete` holds `_cache_lock` for the full RMW so a sibling thread probing non-blocking acquire can never succeed mid-call (`test_do_delete_holds_cache_lock_across_rmw`).

### Sweep #34: zero-length vs full-circle feature spans + selection-marker word boundaries + Rich-markup color sanitiser

#### Bug fixes

- **A hand-edited GenBank file with a zero-length feature (start == end) no longer paints a full-circle arc over the backbone.** The arc-span formula `(end_a - start_a) % TWO_PI or TWO_PI` mapped both 0-bp features AND legitimate full-circle features (start=0, end=total) to a 2π sweep — so a malformed CDS with `1..1` rendered as a backbone-spanning band, hiding everything else underneath it. Now disambiguated: a 0-bp feature gets a minimum-visible tick (~1 step of the circle) so you can still see + click it; a genuine full-circle feature still gets the full 2π. Applies to both restriction-site overlays and feature lanes.
- **Selection-marker detection no longer false-positives on substring collisions.** A CDS labelled `"category"` used to match the `"cat"` keyword and silently report Chloramphenicol as the marker — same false-positive vector with `"bla"` inside `"blast"` and `"smr"` inside `"smrt-seq"`. Detection now tokenises on non-alphanumeric separators so the match needs an isolated word; real labels (`cat`, `bla`, `kanR-cat-tet`) still resolve cleanly.

#### Hardening

- **Rich-markup injection via a hand-crafted color qualifier is now blocked.** A `.gb` file with `color="[red]X[/red]"` used to round-trip through the color helper unchanged and break out of the `f"[bold {color}]..."` interpolation, corrupting the rendered label (or whatever else followed in the markup). Brackets in a color value now drop the value entirely — the palette default fills in.

### Sweep #33: empty-record canvas guard

#### Bug fixes

- **Loading an empty record (NCBI returned a placeholder, a `.gb` import with no sequence, an aggressive in-modal delete-all) no longer crashes the plasmid map.** `_bp_to_angle(bp)` did `2π × (bp - origin) % total / total` without checking `total > 0` — an empty record produced `ZeroDivisionError` and `nan` propagated through to `math.cos` / `math.sin`, leaving the backbone unrendered and ticks at invalid coords. Now returns 0.0 (top of circle) as a neutral placeholder; the caller's draw loop already short-circuits on `total == 0` so the placeholder never actually paints anything visible.

### Sweep #32: save-failure surfacing + worker watchdog + dangling-collection toast

#### Bug fixes

- **Save failures now show a clear save-failed dialog instead of silently losing the rotating backup generation.** When the timestamped `.bak.<timestamp>` rotation couldn't be written (disk full, permission denied, read-only mount), `_safe_save_json` used to log a warning + continue — so the new data overwrote the previous-good file without the multi-generation rollback being in place. Now an OSError on rotation aborts the save BEFORE the new data lands, with the OS-level cause surfaced to the user via the standard save-failed flow. The legacy single-generation `.bak` written first remains as a safety net, and the existing on-disk file stays put.
- **Active-collection pointer that dangles after another session deletes the collection now pops a startup toast.** Pre-fix the library panel just came up empty with no explanation — `_restore_library_from_active_collection` silently no-op'd when the pointer named a non-existent collection. Now the dangling name gets stashed at startup; `PlasmidApp.on_mount` reads + clears it once the toast system is online and surfaces a warning with the collection name so the user knows why their workspace looks empty + can pick a different collection from the library panel.

#### New features

- **Soft watchdog on slow C-extension workers.** pyhmmer's `hmmscan`, primer3-py's `design_primers`, and the in-process BLAST search are synchronous library calls that release the GIL but can't be hard-cancelled mid-run — a hung sub-binary (malformed HMM database, primer3 deadlock, BLAST DB I/O wait) used to stare the user down behind a spinner with no feedback. The new `_worker_watchdog` context manager fires a UI notification after 60 s saying the operation is taking longer than usual and the sub-process may be hung. Nothing gets killed; the user just knows what's happening and can Ctrl+C if it never resolves. Wired up at four call sites: HMMscan run, BLAST DB build, BLAST search, Primer3 design.
- **Multi-row merge in Add Feature / Edit Feature members tables.** Click the first column on any row to toggle a MARK (□ / ■). Press **Merge** with 2+ rows marked and they fold together in `rel_start` order in one shot — gone are the days of "merge adjacent pair, repeat 4 times" for a 5-segment cassette. With fewer than 2 rows marked, Merge falls back to the legacy "selected row + next row" behaviour, so the existing single-pair flow still works exactly as before. Marks survive Add / Split / Remove (rows that no longer exist get pruned automatically).

### Sweep #31: edit-modal stability + per-row picker integrity + group-save perf

#### Bug fixes

- **Save on a sub-feature of a group now actually applies.** Editing one segment of a multi-part cassette used to silently no-op on Save — the validator was checking each member's `rel_end` against the single opened feature's span instead of the full group's span, so every other member got rejected as "out of range" and the dispatch returned early without committing anything. User-reported: "first colour pick goes to Auto, second one works" (the first save was getting eaten by the validator).
- **Arrowless arrow choice now sticks.** Every per-row "▒ Arrowless" pick on a group member was silently flipped back to "▶ Forward" by the save path. Root cause was the `int(x or 1)` falsy-coercion idiom used in eight different sites — `0 or 1` evaluates to `1`, so strand=0 round-tripped as strand=1 through the form, the validator, the canvas reload, and the modal re-open. Fixed via a `_coerce_strand` helper that preserves 0.
- **Strand picker buttons register on a single click.** The four arrow buttons stack vertically inside the dialog (the horizontal row clipped the last two on the 56-col dialog) and fire on mouse-DOWN via a new `_InstantPressButton` so they bypass Textual's focus-transition gate — that gate was swallowing the first click on a non-focused widget in real terminals, even though pilot couldn't reproduce it. Single physical click now wins.
- **Removing rows from a group sub-feature now persists.** Reducing the members table to a single row used to fall back to the legacy single-feature save path, which mutated only the cursor's feature and left every other group member stale on the canvas (the "weird offset feature with the old ones still lingering" report). The atomic group-replace path now runs whenever the modal opened on a grouped feature, regardless of post-edit member count.
- **Per-row colour picker no longer poisons sibling rows.** Picking a colour on row 0 used to write the rendered palette-ref strings (`color(208)` etc.) as ApEinfo_fwdcolor qualifiers on every other row, which then surfaced as "Auto" on the next picker open (because palette refs filter to None by design). Now only real hex strings become qualifiers; non-hex values pop the colour qualifier entirely so the feature falls back to the palette at render time — the correct "no explicit colour" state.
- **Colour picker no longer applies to the wrong row if you delete rows mid-pick.** The picker captured `row_idx` at open time; if you removed a different row while the picker was open, the captured index could point at an entirely different segment by the time you confirmed. The picker now captures the row's identity (`id(member)`) at open and re-finds it in the live members list on dismiss — match-not-found prints a status line and discards the pick rather than corrupting the wrong row.
- **Add Feature: prefilling with `strand=0` (arrowless) now correctly lights the Arrowless radio.** Two helpers (`_solo_row_from_entry`, `_entry_from_members`) had the same `int(x or 1)` coercion. Now any captured arrowless feature opens the dialog with `▒ None (arrowless)` lit instead of `▶ Top (forward)`.
- **Legacy `_apply_feature_edit` refuses to mutate a grouped feature.** The agent HTTP API and any future direct caller could land an `action="save"` payload on a feature carrying `feature_group=<uuid>`; the in-place mutation would leave the OTHER group members stale and silently desync the cassette. The legacy path now refuses these with a clear notification — use the modal's atomic Save instead.

#### Performance

- **Group edit / split saves no longer trigger a full enzyme rescan.** `_apply_feature_split` and `_apply_group_edit` were clearing `_restr_cache` and dispatching a full enzyme scan over the entire sequence after every save — but the sequence doesn't change in these paths, only feature metadata, so the overlay was already valid. Same pattern `_apply_feature_edit` already uses (preserve the cache, just re-display it). Saves ~100–300 ms per save on a dense plasmid with the standard enzyme set.

#### Hardening

- **6 new regression tests** in `tests/test_smoke.py` covering: arrowless strand round-trip through group-edit save, palette-ref pollution prevention on non-picked siblings, single-click on the new instant-press button, identity-captured rows surviving mid-picker row removal, restriction cache surviving a non-sequence-changing group edit, and the `_apply_feature_edit` refusal-on-grouped-feature guard. Plus the existing `test_edit_modal_remove_row_to_one_member_persists` already covered the dispatch-fallthrough fix.

### Sweep #30: unified Add / Edit Feature modals — split/merge in the same dialog

- **Highlight → feature and split-into-sub-features now both live in the same modal.** The simple flow is unchanged: select bases on the canvas, Ctrl+F, type a name, Save — the feature lands as a single feature on the canvas. The complex flow lives below: a Members table at the bottom of the modal lets you click **Split…** to chop the feature into N sub-features (each with its own colour / strand / type / label), **Merge** to collapse adjacent sub-features back into one, **+ Add row** to append another sub-feature, **- Remove** to drop one. A 1-row table saves as a regular single-feature entry; a 2+ row table saves as a group entry that lands all members atomically on the canvas. No more "Save as multi-part group" checkbox to remember.

- **One UX for solo + group features.** The "New Feature" modal no longer has a "Save as multi-part group" checkbox + textarea. Every feature is now internally a list of N ≥ 1 sub-feature rows (1 row = solo entry, 2+ rows = group entry) and the modal renders a members table that's always visible. The form's Type / Strand / Color / Sequence fields edit whichever row is currently highlighted in the table — click a different row, the fields repopulate. For the common solo-feature case the table just has one row and the modal behaves the same as before; for groups, every row carries its own type / strand / colour / label.

- **Edit Feature modal: same Members table.** The four legacy group-op buttons (Split… / Group with… / Ungroup / Save group…) are gone — subsumed by the Members table's own Split/Merge/Add/Remove buttons. A single **Save as library entry…** button replaces the old "Save group…" path; it works for both solo features and grouped ones (defaults to a sensible auto-name and pushes the same `GroupNamePromptModal` for confirmation). Structural ops (split/merge/add/remove) are disabled while the modal is in Edit mode — same guardrail as the previous flow — so the form's in-progress edits can't race a bulk-op write to the record.
- **`+ Add row` / `Split…` / `Merge` / `- Remove` buttons** sit directly below the members table. **Split** prompts you for a position (default = midpoint) and replaces the row with two contiguous halves that inherit the parent's metadata. **Merge** collapses the highlighted row with the next adjacent row into a single span. **Add row** appends a new sub-feature row at the tail of the sequence. **Remove** disabled when only 1 row remains (every entry needs at least one member).
- **Sequence box auto-syncs `rel_end` for the 1-row solo case.** Type more bases → the single row's range grows with you. No more manually tracking `rs`/`re` for a normal feature add. For 2+ row groups, the user controls each row's range via Split / Merge.
- **Full-screen layout for both modals.** AddFeatureModal + FeatureEditModal grew busy enough with the members table + Split/Merge/Add/Remove buttons + form fields that the previous centered dialogs felt cramped. Both modals now use 98% × 96% (matching BlastModal / AlignmentScreen) so every widget has room to breathe and there's space for future additions. Members table comfortably shows 10 rows (scrolls for the `_MAX_GROUP_MEMBERS = 64` cap); sequence + notes restored to 6-row comfort heights; structural button row no longer collides with the status line.

- **In-modal mutation for FeatureEditModal structural buttons.** Add / Split / Merge / Remove now mutate `self._members` in place + refresh the table — no more "click Add and the modal exits". Changes accumulate; Save commits them all in one shot. Cancel abandons. Save dispatches `action="split"` with the full members list for 2+ row tables (legacy `action="save"` for the 1-row solo case to preserve field-edit semantics). Form's label/type/strand/color edits land on row 0 before the split dispatch so the user's rename isn't lost.

- **`+ Add row` is now midpoint-split for adjacency.** Pre-2026-05-26 (sweep #30 v1) the Add button appended a new row at `[rightmost_re, seq_len]` which routinely produced a 1-bp overlap with the existing tail row when the table tiled the full sequence. Now `+ Add row` calls `_split_member` at the selected row's midpoint, so the two resulting rows are CONTIGUOUS (head.end == tail.start, no overlap, no gap). User-reported.

- **Highlight cascade on split fixed.** The DataTable's `RowHighlighted` event fires transiently for each row as the cursor passes during a clear-then-add-row rebuild. Each event triggered `_save_form_into_row(old) + _load_row_into_form(new)`, cascading the form through every intermediate cursor position. Wrap `_refresh_table` in `self._syncing_form = True` (with a `try/finally` reset) so events fired during the rebuild are ignored. User-reported "highlight goes absolutely nuts" after split.

- **Edit Feature modal structural buttons gate on Edit mode.** Add / Split / Merge / Remove start disabled when the modal opens in read-only inspection mode (the existing convention for the form fields). Pressing **Edit** enables both the form AND the structural buttons; pressing Save / Cancel disables them again. User-reported the previous unguarded behavior took them "to an escape sequence" since clicks dispatched canvas mutations without consent. Save-as-library… remains independent (non-canvas-mutating; works in read-only mode for quick library export).

- **Hardening (paste-attack-resistant).** Prefill with `is_group=True` but malformed members (out-of-range coords, member count past `_MAX_GROUP_MEMBERS = 64`, missing fields) silently falls back to a 1-row solo synthesised from the entry's top-level fields rather than crashing the modal. `+ Add row` refuses to grow past the member cap even if the button is hammered. Split refuses on rows of width < 2 (no interior position exists). Selecting a row with the cursor saves the form's current state into the old row first so a click mid-edit never loses in-progress changes.
- **Save-path sanitisation across both modals.** Free-text inputs (Name, Description, Notes) pass through `_sanitize_label` / `_sanitize_note` before landing in the entry dict — control chars (null, ESC, bell, etc.) scrubbed, lengths capped (200 chars label, 8 KB note). Sequence input capped at `_MAX_FEATURE_SEQ_LEN = 200 Kbp` (anything longer belongs in the plasmid library, not the feature library) and validated against the IUPAC alphabet. FeatureEditModal save is now atomic: members payload is built in a local list without mutating `self._members` and validated via `_validate_group_members` BEFORE dispatching — if validation fails, the modal stays open with a clear status-line error instead of dismissing with a bad payload.
- **Sequence-shrink edge case.** When the user types a long sequence, splits into multiple rows, then deletes most bases, rows whose `rel_start` ends up past the new sequence length get DROPPED from `_members` (rather than left with `rs >= re` post-clamp). If all rows would drop (extreme delete), a 1-row solo is synthesised from the first row's metadata so the modal isn't stuck at zero members.

- **Stale-guard sweep on both modals + synthesis tab.** Added `[INV-50]` double-dismiss guards: rapid Save/Cancel double-clicks no longer fire the canvas-mutation dispatch twice (the `_dismissed` flag short-circuits the second call). FeatureEditModal also captures a feature-identity signature (label + type + strand + start + end) at modal-open; on every COMMIT dismiss it re-checks the canvas feature at `self._idx` and refuses the dispatch with a clear status-line error if the signature has drifted. Defends against the rare-but-real case of an async writer (agent endpoint, background worker) inserting/removing features between modal-open and Save, which would otherwise silently mutate the wrong feature. Synthesis tab's existing bounds check is sufficient (no async mutators touch `ed._feats`).

- **Scroll + focus preservation on row mutation.** The members table no longer snaps back to the top after Add/Split/Merge/Remove. `_refresh_table` captures `scroll_y` before the clear-then-add-row rebuild and restores it after. Each structural button also calls `_focus_members_table()` so keyboard focus returns to the table — keeps your hands on the keyboard for chained ops (split → split → split). User-reported "scrolling to the top on each row add".
- **27 + 24 new tests** in `tests/test_add_feature.py`: `_split_member` unit tests (9 — simple split, metadata inheritance onto head + tail, tail label cleared, pos == rs / pos == re / out-of-range / invalid idx rejected, mid-list split, returns new list not mutation); `_merge_members` (8 — two-row merge, three-row full merge, non-adjacent rejected, < 2 selected rejected, duplicate idx rejected, invalid idx rejected, overlapping rows can merge, preserves unselected rows); `_entry_from_members` (5 — 1 row → solo, 2 rows → group, solo inherits row metadata, empty members raises, round-trip via `_solo_row_from_entry`); AddFeatureModal table integration (9 — table seeded on mount, 1-row save → solo, 2-row save → group, sequence auto-sync, `_MAX_GROUP_MEMBERS` cap on add, split refused on width < 2, last row remove refused, malformed prefill falls back to solo, 1000-member paste-bomb prefill falls back to solo).

### Sweep #29: feature library group entries — multi-part cassettes

- **Synthesis editor: Enter on a feature opens the edit dialog.** Press Enter while the cursor sits inside a feature's bp range and the FeatureEditModal pops up for that feature — same UX as Enter on the main-canvas seq panel. Smallest-enclosing rule matches the canvas convention (a tiny sub-feature inside a parent CDS wins focus), and the binding is scoped to the editor's scroll container via an explicit `has_focus` guard so Enter pressed in the library search / table / button row can never accidentally open the modal. Saves write back via `_feats = list(_feats); _feats[idx] = updated` (reassignment, not in-place) so the chunk cache invalidates cleanly — same pattern as the `add_feature` fix below.
- **Synthesis editor: focus returns to the textbox after Add Feature / library Insert / library Annotate / feature-edit Save.** The user's hands stay on the keyboard between actions: click Add Feature → fill modal → Save → cursor is back in the editor ready for the next base. Pre-2026-05-26 focus drifted to whatever widget the user clicked last (typically a toolbar button), so the next base keystroke missed the editor entirely and the user had to click the seq view again.
- **Synthesis editor: feature library Insert no longer produces a "weird" half-rendered DNA.** Pre-2026-05-26 (sweep #29) `SynthesisEditor.add_feature` did `self._feats.append(dict(feat))` — in-place mutation. The `_CHUNK_STATIC_CACHE`'s key is `(hash(seq), id(feats), line_width, show_connectors)` without `len(feats)`, so the append left `id(feats)` unchanged and the cache HIT a stale entry built BEFORE the new feature was added. The render came back with only the bare DNA rows — no feature lane, no `5'-`/`-3'` flank markers — visible symptom: "a weird version of the DNA visualization appears" after picking Insert from the side library; an arrow key moved the cursor to a different cache slot and the view rebuilt with the new feature. Sacred invariant #4 (CLAUDE.md): lists are reassigned on load, never mutated in place. Fix: `add_feature` now does `self._feats = self._feats + [dict(feat)]` so `id(feats)` bumps and every downstream cache invalidates cleanly.

- **A feature library entry can now bundle multiple sub-features as one "group".** The classic single-feature shape still works as before; the new `is_group=True` + `members=[...]` shape models a multi-part cassette where each sub-feature keeps its own colour / strand / type / label but the whole bundle inserts as one atomic action. Use case: Golden Gate / MoClo-style entry adapters where `GCGC pad + Esp3I + N + AATG overhang` is conceptually one insertion but renders as four bars with three different colours and two arrow types. A single Insert click lands all four features at the chosen anchor, all stamped with a shared `feature_group=<uuid>` qualifier so the UI can cascade operations (delete-group, ungroup, future "rename all members") in one shot. One undo step covers the whole bundle.
- **Group annotate is wrap-aware.** Circular plasmids: a member whose absolute end crosses the origin gets a `CompoundLocation` with two parts (sacred invariant #9), so `_feat_bounds` / `_parse` round-trips correctly. Linear plasmids refuse a would-wrap member with a clear `ValueError` rather than silently truncating. Per-member CDS divisibility check (`bp % 3 == 0`) mirrors the single-feature path so groups can't smuggle a partial-codon CDS past the gate. The selection span MUST match the group's `sequence` length exactly (validated against `_feat_len` for wrap selections) — no fuzzy fitting.
- **Group operations on canvas features.** `_set_feature_group(idx_list, group_id=None)` stamps a shared `feature_group` qualifier across the listed feature indices; passing `group_id=None` mints a fresh 12-char uuid hex. `_clear_feature_group(idx_list)` drops the qualifier. `_features_in_group(group_id)` returns the list of `PlasmidMap._feats` indices that share the id. `_save_features_as_group_entry(name, idx_list)` takes a contiguous set of canvas features and persists them as a single group library entry, computing each member's `rel_start` / `rel_end` against the leftmost feature's anchor. Wrap-spanning features refuse the save (rotate the plasmid first so the group is contiguous); the UI binding for these primitives lands in a follow-up sweep.
- **Sacred invariants honoured throughout.** #5 / #8: wrap-aware `_feat_len(start, end, n)` for the span check (selection span vs group sequence length) so a wrap selection compares correctly. #9: per-member wrap detection — `raw_start + rel_end > n` on a circular plasmid triggers `CompoundLocation([tail, head])` so the feature's `(tail_start, head_end)` shape survives `_feat_bounds`. #10: undo snapshot deepcopied once before the bulk mutation so a 4-member adapter group reverts atomically with Ctrl+Z. #7: library writes go through `_safe_save_json` via the existing `_save_features` path.

- **Full Edit Feature modal UI for group operations.** The FeatureEditModal grew a dedicated row of group-op buttons above the existing Edit/Save/Cancel row: **Split…**, **Group with…**, **Ungroup**, and **Save group…**. Buttons stay disabled while the modal is in Edit mode (forces you to commit / cancel the in-progress edit first so the bulk-op can't race a half-saved feature). Ungroup / Save-group disable when the current feature isn't in a group. Each button opens a dedicated sub-modal: `SplitFeatureModal` (textarea of `<rs>-<re> <label> <color> <strand>` rows for the sub-feature breakdown), `GroupFeaturePickerModal` (checkbox table of every other canvas feature for "group with…"), `UngroupScopeModal` (radio — "just this feature" vs "whole group"), `GroupNamePromptModal` (input for the library-entry name). Each modal's confirm carries an `action=` tag that the modal dispatcher routes to one of four `_apply_*` methods on `PlasmidApp` — split → `_apply_feature_split`, group-with → `_apply_feature_group_with`, ungroup → `_apply_feature_ungroup`, save → `_apply_save_group_as_entry`.
- **Add Feature modal can build a multi-part group library entry directly.** New "Save as multi-part group" checkbox in the AddFeatureModal reveals a members textarea (one row per sub-feature: `<rel_start>-<rel_end> <label> <color> <strand>`) that gets validated through the same `_validate_group_members` pipeline as the canvas-save path. Toggle off → standard single-feature entry (unchanged back-compat). Toggle on → entry stamped with `is_group=True` + `members=[...]`. Live show/hide on the checkbox so the form stays compact when you don't need a group.
- **Hardening across the group UI — copy-paste cannot smuggle bad data through.** Every user-supplied string field on a group library entry now passes through a sanitisation layer before persistence: `_CONTROL_CHARS_RE` scrubs C0 / DEL bytes (null, ESC, bell, CR, etc.) from labels, descriptions, colors, qualifier keys, and qualifier values; `_sanitize_label` caps labels at 200 chars; colors get a 32-char cap (suspiciously long "colour" → drop to None, palette fallback kicks in at render); qualifier values get 8 KB caps; non-string qualifier keys are dropped; member count capped at `_MAX_GROUP_MEMBERS = 64`. The two textarea parsers (SplitFeatureModal._save + AddFeatureModal._parse_group_members_text) cap input at 32 KB total + 1024 chars per line so a paste of a 5 MB binary blob can't DoS the parser. ANSI escapes / control chars in pasted lines get stripped at parse time, then again at validator time for defense-in-depth.
- **66 new tests** in `tests/test_add_feature.py` covering the full sweep #29 surface: `_validate_group_members` unit tests (23 — happy path, empty / non-list / non-dict, rel coords out of range / negative / unparseable, missing feature_type defaults, invalid strand clamped, non-string color dropped, overlapping members allowed, gaps allowed; sweep #29 hardening: 65-member rejection, exactly-64 passes, control-char scrub on label / color / qualifier keys+values, oversized label truncated, oversized color dropped, non-string qualifier keys dropped, mixed-control-char color preserved-after-scrub), `_is_group_entry` detector (4 — legacy / malformed / non-dict / well-formed), end-to-end annotate flow (12 — Esp3I→AATG cassette: per-member coords / colours / strands persist via `ApEinfo_fwdcolor` + `SpliceCraft_strand`, selection-span mismatch / empty / linear-wrap / circular-CompoundLocation, single undo step, CDS codon divisibility, strand=2 round-trip), group ops on canvas (6 — set / clear / `_features_in_group` ordering / idempotent same-id / replace on different-id), library entry round-trip (2 — group via JSON, legacy load-back), AddFeatureModal multi-part toggle (6 integration — hidden by default / toggle reveal / `_gather` builds group entry / empty rejected / paste-bomb rejected / single-feature path unchanged), `AddFeatureModal._parse_group_members_text` parser (16 — simple parse, blank+comment lines ignored, empty input → empty list, whitespace-only → empty, non-string → empty, oversized total → ValueError, oversized line → ValueError, malformed first token → ValueError, non-int coords → ValueError, out-of-range coords → ValueError, inverted coords → ValueError, invalid strand → clamped to 1, non-int strand → clamped, color optional, label optional, control chars in line scrubbed at parse, member cap triggers).

### New features (sweep #28)

- **Bulk-mark + move/copy plasmids across collections.** In the Library panel's plasmids view, press **Space** to mark a row (▶ shows in the status-ball column), then **M** to move the marked plasmids to another collection or **Y** to copy them. With no marks set, the hotkeys fall back to the cursor row so a single-plasmid move is one keypress. All entry metadata follows — status badge, alignments, history XML, color overrides, custom fields, `_plugin_data` — and the target-collection picker hides the source for move so you can't accidentally move into yourself. Name collisions in the target silently rename the landing entries with a " COPY" / " COPY 2" suffix (no overwrites). `Ctrl+Shift+C` clears marks; switching collections also clears them.
- **Duplicate marked plasmids in place.** Press **Y** with marks set (or a cursor row) and pick the active collection from the destination list — it's offered as `(duplicate here)`. Each landing gets a `COPY` / `COPY 2` suffix; originals are untouched. The destination picker now appears even when only one collection exists (since duplicating in place no longer needs a second collection). The picker modal also got a polish pass: centered on screen, primary-bordered surface matching the parts-bin / actions / collection pickers, and the collection table takes initial focus (rather than the Cancel button) so Enter on your highlighted choice confirms.
- **HMM database downloader** in the BLAST modal (sweep #28 from earlier this session — Pfam-A + NCBIfam + custom URLs, hardened network code).
- **Synthesis editor: paste now works** via Ctrl+V (or your terminal's native paste shortcut — Cmd+V on macOS, Ctrl+Shift+V on most Linux terminals). The empty-fragment placeholder said "Ctrl+E to insert from clipboard" but Ctrl+E actually opens the Edit Sequence dialog; the new `on_paste` handler routes bracketed-paste content through the same IUPAC filter + size cap as keyboard typing.
- **Synthesis editor: cursor can hop onto the 5'/3' hyphens.** Press End on the last base to hop onto the trailing `-3'` marker (the hyphen reverses to show the cursor); press Home on the first base to hop onto the leading `5'-` marker. Typing at the marker appends (3') or prepends (5'); the cursor stays on the marker after an append so you can keep typing without re-pressing End. Backspace at the 3' marker deletes the last base; Delete at the 5' marker deletes the first base.
- **Synthesis editor: cursor visible at the natural sequence ends, too.** Pre-2026-05-26 the cursor "vanished" when you pressed → off the last base — the natural past-last-base position (`cursor = n`) reversed nothing because the per-base highlight loop only paints [0, n) and the hyphen-reverse only triggered on the *hop-on* positions (`-1` / `n+1`). Now `cursor = 0` reverses the `5'-` hyphen and `cursor = n` reverses the `-3'` hyphen too, so the cursor is always on a visible cell at either boundary. At `cursor = 0` the existing base[0] reverse continues to paint, so the cursor visually straddles the hyphen→base boundary — an unambiguous "you're at the very start" affordance. Defensive marker-helper clamping added so a subclass / fixture override of the marker constants degrades to a no-reverse render instead of slicing past `len(marker)`.

### Bug fixes

- **Pairwise alignment viewer: chunk rows no longer overflow into the next visual line.** Pre-2026-05-26 the alignment body's chunk width was sourced from `body.content_size.width`, which excludes the border but NOT the scrollbar gutter (Textual 8.2.6 reserves 2 cells on the right for the scrollbar thumb + divider on `VerticalScroll`). Each data row was rendered 2 chars wider than the visible draw area, and the rightmost 2 chars wrapped onto the next visual line — visible as "2 basepair overflow of end of row into next row chunk" on the user-facing snapshot. The fix prefers the inner `#aln-body-content` Static's own measured `size.width` (which Textual sets to the actual drawable area after subtracting border + scrollbar) and falls back to `body.content_size.width - _SCROLLBAR_RESERVED` (a documented 2-cell constant) when the Static hasn't been measured yet. The pre-layout `_estimate_chunk_w` now uses the same `_SCROLLBAR_RESERVED` so the very first render is correct, not just resize-corrected.
- **Pairwise alignment viewer: chunk header surfaces bracketing bp instead of `?..?` for all-gap chunks.** When a chunk lands entirely inside a target-gap stretch (long query-only insertion), the header used to read `target bp ?..?` because no `col_to_t_bp[i] >= 0` index fell within the chunk. The header now scans backward from `chunk_s` for the last preceding target bp and forward from `chunk_e` for the next, and renders one of: `target bp X→Y · query-only (N cols)` (gap mid-alignment), `target start→bp Y · query-only head (N cols)` (gap at the alignment start), `target bp X→end · query-only tail (N cols)` (gap at the end), or a degenerate "no target bases" label for the empty-target case. The user knows where in target space they are even when no target base is locally present.
- **Edit Feature modal: color picker now actually applies the picked color.** Pre-2026-05-26 the `Pick Color` button in the FeatureEditModal opened the ColorPickerModal correctly, but the dismiss callback expected a bare hex string and the picker actually returns a `{"color": "#xxxxxx", "set_default": bool}` dict — so `self._color` got set to the WHOLE dict, the swatch displayed garbage, and the saved feature's color qualifier carried a Python repr of a dict. The callback now matches `AddFeatureModal._on_color`: extracts `result["color"]` with the same isinstance + truthy check, honors `set_default=True` by writing into the per-type user-defaults palette, and falls through to None for cancellation. Also: the picker is invoked with the user's EXPLICIT hex color (not the palette fallback `color(N)` value `_parse` stamps when no `/ApEinfo_*color` qualifier exists) so Rich's preview-swatch parser doesn't trip on `color(N)`. The `Pick Color` + `Auto` buttons stay disabled until the user presses `Edit`, matching the rest of the modal's read-only-then-editable convention.
- **Edit Feature modal now has the "Double (◀▶)" strand option.** The AddFeatureModal has had the four strand options (Forward / Reverse / Arrowless / Double) since sweep #28, but the FeatureEditModal only exposed three — so a feature created with the Double radio could not be edited back to Double from the edit modal, and the radio simply didn't exist on edit. Adding the fourth radio (and the matching strand-radio readback) gives create + edit parity. Round-trip persistence: BioPython's `FeatureLocation` strand only encodes ±1 / 0 / None, so a SpliceCraft-internal `SpliceCraft_strand=["double"]` qualifier carries the bit through save/reload — `_annotate_with_feature_impl` + `_apply_feature_edit` write the qualifier when strand=2 and drop it when the user picks any other direction; `PlasmidMap._parse` reads it back and promotes the dict-side strand to 2 so the `◀…▶` rendering in `_paint_feature_bar` survives. Pre-fix, the user picked Double in AddFeature, saved, and the very next `_parse` collapsed it to strand=0 (arrowless).
- **Arrowless features now actually render arrowless in the seq panel + plasmid map.** Picking "Arrowless (▒)" in the New Feature / Edit Feature modal correctly saves the feature with BioPython `loc.strand = None`, but `PlasmidMap._parse` (the canonical feature-dict builder, shared between the map and the seq panel) read it back via `getattr(loc, 'strand', 1) or 1` — and `None or 1 == 1` quietly coerced every arrowless feature to forward. So the user picked Arrowless, hit Save, and still saw a `▶` arrowhead. The fix maps `loc.strand == None` to dict-strand `0` (the canonical arrowless code, already handled by the rendering path with `▒` block fill in `_paint_feature_bar`). Same fix applied to the wrap-aware `_feat_bounds` helper used by primer design. Round-trip behaviour: features saved without an explicit strand qualifier (legacy plasmids loaded from `.gb` files where the strand was never set) now also render arrowless instead of forward — that's the correct GenBank-conventional reading and matches what the FeatureEditModal now shows when you open such a feature.
- **BLAST modal is now full-screen with a tab scaffold for future search tools.** Pre-2026-05-26 the BlastModal was a centered 96-wide × 38-tall dialog and the HMM database section (picker Select, Manage button, status banner, hidden back-compat path Input) collided onto each other — the `.-hidden` class on the legacy path Input had no CSS rule so the "hidden" widget actually rendered, eating 3 rows right in the middle of the HMM section. The modal now uses `width: 98%; height: 96%` matching `AlignmentScreen`, and the body lives inside a `TabbedContent` with a `BLAST / HMMscan` `TabPane` — so adding sibling search tools later (pairwise align, ORF finder, restriction-site search) is one new `TabPane` rather than another full-modal restructure. The shared status line + Build/Run/Close button row stay outside the tabs as a modal-level footer. `.-hidden` is now scoped to `#blast-hmm-path.-hidden { display: none }` so the back-compat carrier reserves no layout space while still being queryable by id for the worker / legacy tests. HMM row gets explicit `height: 3` so the Select + Manage button can no longer spill into the banner.
- **Selected feature bar in the linear plasmid map no longer "shrinks" to the label width.** Pre-2026-05-26 the selection highlight used `"reverse " + color` on the `█` body glyph. Reverse swaps FG and BG so the cell renders with the default terminal text colour on a colour BG — and `█` covers the entire cell, hiding the BG. Visually the body cells outside the label area lost the feature colour, while label cells (drawn with `"bold black on " + color`) kept it, so the bar appeared to collapse to only the label's width when the user clicked the translated CDS bar in the seq panel (which selects the feature in the map). Fix uses `"bold " + color` instead, keeping the FG colour visible (slightly brighter). Selection is still indicated by the sidebar row highlight and the seq panel's `_user_sel` over the feature's bp range. Source-level guard test rejects any future re-introduction of `reverse + color` on the body / head style without first switching the body glyph from `█` to a partial-fill char (`▓` / `▒`) where reverse renders correctly.
- **Picking a color in the New Feature modal now actually colors the feature.** The AddFeatureModal's color picker correctly captured the user's choice into `self._color` and the in-modal swatch repainted, but `_annotate_with_feature_impl` (the helper that builds the SeqFeature and appends it to the record) never read `entry["color"]`. The feature went onto the canvas with no `ApEinfo_fwdcolor` / `ApEinfo_revcolor` qualifier, so the type-default palette color won at render time — user picked red, saw the type default. The fix writes both qualifiers (mirroring `_apply_feature_edit`, so create + edit are symmetric AND the choice round-trips through `.gb` export). Empty / whitespace-only color values are still treated as "Auto" (no qualifier written) so the rendering palette can pick a fresh default.
- **New Feature modal now remembers your last picks.** Feature type, strand, and color persist across modal sessions via a class-level `_LAST_USER_PICKS` dict that's updated on every COMMIT dismiss path (Save / Insert / Annotate — NOT Cancel / Esc, so a cancelled exploration session can't overwrite the previous saved picks). Open the modal again — even minutes later, or after a different feature flow in between — and you start with the previous session's category picks instead of the cold defaults (CDS / Forward / Auto). Per-feature fields (name, sequence, qualifiers, description) stay defaulted because they vary per feature. Explicit prefill from Import-from-plasmid or parts-bin "Add as new" still wins — when the caller hands you specific values, those are what you see. Hardened: every sticky value is type-checked and range-checked on read so a corrupt dict (future bug, malicious monkey-patch, or a test that planted nonsense) can't pre-check no radio or trip the Select's `allow_blank=False` contract — invalid values fall through to cold defaults instead. The `dismiss` override is wrapped in a broad except so persistence can never block the dismiss itself.

### Hardening

- **`_apply_feature_edit` color validation now matches `_annotate_with_feature_impl`.** Both create + edit paths now use the same type-check + strip-whitespace + treat-empty-as-Auto logic so the two flows can't drift. Pre-hardening, the edit path used `if new_color is not None: target.qualifiers[…] = [str(new_color)]` — so an empty string `""` (or whitespace-only) left junk qualifiers on the feature that round-tripped through `.gb` export. Now both paths silently strip whitespace, reject non-string types via the `isinstance` guard, and clear all three historical qualifier names (`ApEinfo_fwdcolor`, `ApEinfo_revcolor`, `color`) when the value is Auto.

### Built-in HMM database downloader

- **One-click download.** The BLAST modal's HMM-database picker no longer requires you to manually download Pfam-A and paste an absolute path. Pick a registered database from the dropdown (Pfam-A and NCBIfam ship as builtins) and click **Manage…** to download with a single click — the file is streamed, decompressed, and `hmmpress`ed automatically so subsequent `hmmscan` runs are fast. Per-DB status badge shows `✓ ready`, `update available`, or `not downloaded`.
- **Custom HMM database URLs.** The Manage modal has an **Add custom URL…** button for any HMMER3-format `.hmm.gz` database (Dfam, organism-specific HMMs, internal collections). Add, rename, edit, remove — same UX as the built-ins. Future-proof against the canonical EBI / NCBI URLs changing: you can override any built-in's URL in-place.
- **Automatic update detection.** On modal open, the active DB's remote version file is polled (24h cache so reopening the modal doesn't re-poll on every click). If the remote release is newer than what's on disk, the banner shows "update available". Manual **Check for updates** button forces a re-poll.

### Hardening (the download path talks to the internet — careful)

- **HTTPS-only by default.** http URLs are refused unless you explicitly enable `hmm_db_allow_http` in settings — opt-in for legacy mirrors that don't serve TLS.
- **Bounded redirects + explicit SSL context.** Custom urllib opener follows at most 5 redirects (urllib's default is 10) and uses `ssl.create_default_context()` so certificate validation always goes through the system trust store.
- **Content-Type guard.** Responses with `text/html`, `application/json`, or `application/xml` are rejected as error pages (some CDNs serve a "blocked" page with HTTP 200 — pre-sweep we'd happily save 12 KB of HTML as `db.hmm.gz` and bewilder you later).
- **Magic-byte verification.** Downloaded gzip stream must start with `0x1f8b`; decompressed output must start with `HMMER3/` or `HMMER2.0`. Catches a download that was the right size but the wrong file (CDN substitution, mirror drift, README served instead of database).
- **Disk-space pre-check.** Before any byte hits disk, `shutil.disk_usage` confirms ≥ 2.5× the Content-Length is free (or ≥ 5 GB if Content-Length is unknown). Refused with a clear message rather than mysteriously dying mid-download.
- **Retry on transient failures.** One retry with 250 ms backoff for `URLError` / `socket.timeout`, matching the existing PyPI + NCBI fetch pattern.
- **Cancel-aware long ops.** The download and decompress loops poll `is_mounted` between chunks — closing the modal mid-download aborts cleanly and removes the partial `.download_tmp` / `.gz_tmp` file.
- **n_profiles == 0 → failure.** A `hmmpress` that returns 0 profiles means the file parsed but was empty; treated as a download failure (and the half-pressed `.h3*` siblings cleaned up).
- **Cross-modal download slot.** A global `_HMM_DB_DOWNLOAD_INFLIGHT` set prevents starting a second download of the same DB even if you close + reopen the modal mid-download.
- **URL credential redaction.** A user-pasted URL with `user:pass@host` is scrubbed in every log line so the diagnostic bundle never leaks credentials.
- **Zip-bomb defence.** Decompressed output capped at the configured per-DB max (4 GB by default); legitimate Pfam-A is ~2 GB so this is comfortable headroom while refusing a 100:1 bomb.
- **`_USER_DATA_DIR_ATTRS` covers `_HMM_DATABASES_DIR`.** Master Delete + pre-update snapshots both pick up the downloaded HMM databases automatically.

### Tests

- 57 new tests in `tests/test_hmm_db_catalog.py` covering catalog persistence, URL/id sanitisation (ASCII-only, no path traversal, no NUL, no control chars), credential redaction, scheme policy, content-type guard, disk-space check, magic-byte verification, decompression hardening (zip-bomb refused, corrupt gzip refused, cancel works), hmmpress cleanup, network retry, version-file parsing, per-DB local state with 24h cache, and both new modals' 160×48 boundary smoke.
- 19 new tests in `tests/test_library_bulk_mark.py` covering the bulk-move/copy commit: basic move + copy, deep-copy isolation (mutating source after copy doesn't bleed into target), name-collision suffix (single + multi), move-source==target refused, copy-source==target duplicates-in-place (originals intact + COPY suffix), repeated duplicate-in-place increments to COPY 2, duplicate-in-place re-mirrors `plasmid_library.json` so the panel sees the new entries, source-disappeared-mid-commit, invalid mode, partial-id filtering, metadata-preserved-fully (status / alignments / history XML / `_plugin_data` / custom fields), active-mirror re-stages on move-from-active + copy-to-active, id-collision rename, two-thread concurrency without corruption.
- 10 new tests in `tests/test_synthesis.py::TestFlankMarkers` for cursor-on-hyphen behavior at the natural sequence boundaries: `cur == 0` → 5'- hyphen reverses; `cur == n` → -3' hyphen reverses; existing hop-on `cur == -1` / `cur == n+1` regressions; interior cursor leaves both hyphens unhighlighted; single-base sequence (n=1) handles `cur == 0` vs `cur == 1` as different hyphens (each test independently); bottom strand never carries the cursor (top-strand-only typing convention); `_marker_with_cursor` clamps an out-of-bounds idx (defensive); end-to-end pilot navigation past last base lands at `n` and the hop-on `n+1` (with the existing `[-1, n+1]` clamp).
- 2 new tests in `tests/test_smoke.py` for the alignment-viewer chunk-width fix: every data line produced by `_body_text(chunk_w)` is at most `chunk_w` cells wide across realistic chunk widths (40 / 60 / 100 / 157 / 200); and `_SCROLLBAR_RESERVED` is a small positive int (≤ 4) — a sentinel that fires if a future Textual upgrade changes scrollbar metrics so the empirical constant gets re-measured rather than silently regressing the row-overflow.
- 3 new tests in `tests/test_smoke.py` for the all-gap chunk header: a mid-alignment gap chunk renders `target bp X→Y · query-only (N cols)` (not `?..?`); a leading-gap chunk renders `target start→bp Y · query-only head (…)`; a trailing-gap chunk renders `target bp X→end · query-only tail (…)`. All three sweep on a synthetic alignment dict so chunk_w slicing deterministically yields the target case.
- 2 new tests in `tests/test_smoke.py` for the arrowless-feature parse fix: `PlasmidMap._parse` returns dict-strand 0 for a feature with `loc.strand=None` (not 1), and the same for the wrap-aware `_feat_bounds` helper. Forward + reverse features still parse as `1` / `-1` respectively.
- 5 new tests in `tests/test_smoke.py` for the AddFeatureModal sticky-picks: a new modal inherits `_LAST_USER_PICKS` when no prefill is given; explicit prefill overrides sticky picks (Import-from-plasmid still works); empty sticky dict (first-ever open) uses cold defaults without crashing; corrupt sticky values (non-string type, out-of-range strand, non-string color, whitespace-only string) are silently dropped instead of poisoning the form; cancel / Esc paths do NOT capture into sticky so a cancelled session can't overwrite the previous saved picks.
- 4 new tests in `tests/test_add_feature.py` for the color-qualifier fix + hardening: an entry with `color="#xxxxxx"` lands `ApEinfo_fwdcolor` + `ApEinfo_revcolor` on the SeqFeature; entries with no color / empty string / whitespace-only color don't write the qualifier so the renderer's palette logic picks a fresh default; non-string color types (int, list, dict, bool) are rejected via the `isinstance` guard; color values with leading / trailing whitespace are stripped before landing in the qualifier; writing the color qualifiers doesn't clobber user-supplied `note` / `db_xref` / etc. qualifiers.
- 2 new tests in `tests/test_add_feature.py` for the Double-strand round-trip: a strand=2 annotation writes `SpliceCraft_strand=["double"]` and BioPython's `loc.strand` stays None; `PlasmidMap._parse` reads the qualifier back and the feat dict's `strand` is 2 (the `◀…▶` render path); editing the strand AWAY from 2 (to forward) drops the qualifier so the next reload doesn't ghost-promote back to double, and editing BACK to 2 re-stamps the qualifier.
- 3 new tests in `tests/test_smoke.py::TestShiftClickFeatureExtend` for the FeatureEditModal color flow: Pick Color + Auto buttons start disabled and unlock only after pressing Edit; end-to-end picker round-trip (open Edit modal → press Edit → press Pick Color → ColorPickerModal opens → dismiss with `{"color": "#ABCDEF"}` → modal's `_color == "#ABCDEF"` → press Save → feature's `ApEinfo_fwdcolor`/`ApEinfo_revcolor` qualifiers are `["#ABCDEF"]`); Auto button clears all three historical color qualifier names so the renderer falls back to the type-default palette colour.
- 1 new test in `tests/test_smoke.py::TestShiftClickFeatureExtend::test_apply_feature_edit_color_parity_with_annotate` for the edit-path hardening: empty / whitespace-only / non-string `new_color` clears all three historical color qualifier names; valid hex with surrounding whitespace lands in stripped form. Mirrors the create-path tests so the two paths can't drift.
- 1 new test in `tests/test_sweep25.py::TestSweep26WrapFeatsIdx::test_linear_flag_selected_style_does_not_use_reverse` — source-level guard that the selected feature's body/head style line is `"bold " + color`, not the buggy `"reverse " + color` that made the `█` body cells render as default-colour blocks. Catches a re-introduction of the bug without needing to render the canvas + walk the spans, and includes the rationale in the failure message so a future contributor sees why reverse is forbidden on this specific glyph.
- 3 new tests in `tests/test_blast.py::TestBlastModalIntegration` for the BLAST-modal layout overhaul: the dialog renders at near-full-screen (`region.width >= 150`, `region.height >= 39` on a 171×43 pilot terminal); the back-compat hidden path Input reserves zero layout rows (`region.height == 0` via the scoped `#blast-hmm-path.-hidden { display: none }` rule); the body lives inside a `TabbedContent` + `tab-blast-hmm` `TabPane` so adding sibling search-tool tabs later doesn't restructure the modal.

### New invariant

- **[INV-84]** HMM database registry: every cross-internet helper goes through `_hmm_db_build_url_opener` (bounded redirects + explicit SSL) + `_hmm_db_assert_content_type_ok` + URL credential redaction; every persisted catalog entry passes through `_normalise_hmm_db_entry` so a hand-edited `hmm_db_catalog.json` can't smuggle un-sanitised ids or URLs into the live runtime.

---

## [0.9.28] — 2026-05-26

_(auto-generated changelog — no notable commits found since the previous release)_

---

## [0.9.27] — 2026-05-25

_(auto-generated changelog — no notable commits found since the previous release)_

---

## [0.9.26] — 2026-05-25

### Bug fixes

- **Switching parts bins no longer fails with a catastrophic-shrink error.** Switching from a populated parts bin (e.g. "DemoColl Parts" with 26 parts) to an empty one (e.g. a freshly-created "FFE Parts") used to be refused by the catastrophic-shrink guard — your data was always safe (the guard saved every "lost" part to `lost_entries/` for triple safety), but the UI bin switch failed with no recovery path. The bin-switch save now correctly signals to the shrink guard that this is a deliberate mirror swap (the outgoing bin's parts are intact under their original name in `parts_bin_collections.json`). Same fix applied to collection-switch, project-switch (UI + agent endpoint), and project-delete-with-auto-promote.
- **Bare `@work` decorators caught at test time.** A new AST-walk test asserts every `@work(...)` decorator carries `thread=True`. A missing `thread=True` silently runs the worker on the UI thread as a coroutine — defeats the worker contract and freezes the app. Catches the next regression at test time instead of bug-report time.
- **GFF3 strand column now validated.** Pre-sweep any string in the strand column was silently mapped to strand 0 (neither); a malformed GFF3 with embedded ANSI escape codes or HTML in the strand column would parse and could surface in toasts unescaped. Rows with strand outside `{+, -, ., ?}` are now skipped with a debug log.
- **FASTA Open dialog can't OOM the app.** A 1 GB FASTA pasted into the Open dialog used to OOM the worker before any size check fired (`SeqIO.parse` is eager). New `_FASTA_MAX_BYTES = 64 MB` cap rejects oversized files BEFORE the parse runs, with a clear error message.

### New features

- **Agent API rate limiting.** Per-token bucket (60 tokens, refilling 30/sec; writes cost 2). A misbehaving local script with the bearer token can no longer fire unlimited mutations against the server. Exhausted bucket returns HTTP 429 with a back-off hint.
- **Agent API idempotency keys.** Optional `X-Idempotency-Key` header on write endpoints. Retries within 60 s replay the prior response without re-invoking the handler, so a hiccupy network can't silently double-create entries. Cached responses carry `_idempotent_replay: true` so the caller can tell a replay from a fresh execution.
- **Pillow decompression-bomb hard ceiling.** `Image.MAX_IMAGE_PIXELS` set at module import to match our existing `_EXPERIMENT_CLIP_MAX_PIXELS = 50 MP`. A malicious clipboard paste now blocks at decoder time, BEFORE Pillow allocates the decompressed RGB buffer.

### Hardening

- **L2 chokepoint extended to deletes.** New `_refuse_unauthorized_delete` helper covers `_delete_dna_original`, `_clear_autosave`, crash-recovery pruning. Pre-sweep an unsandboxed `import splicecraft` script could call these helpers and unlink user data; now refused unless `_authorize_writes_for_sandbox` has been called.
- **L2 chokepoint on `_save_ui_snapshot`.** The last `_atomic_write_text` caller under `_DATA_DIR` that bypassed the chokepoint. Same gate as `_save_dna_original` / `_save_experiment_image` / `_do_autosave`.
- **5 agent endpoints stop leaking exception text.** `_h_load_file`, `_h_load_entry`, `_h_transfer_annotations`, `_h_diff_plasmid`, `_h_align_plasmidsaurus_zip` now route exception messages through `_scrub_path` or collapse to opaque "see log" responses. Pre-sweep an `OSError` carrying `strerror` / `filename` could leak filesystem layout to a token-holding local attacker.
- **NCBI Entrez `tool` identifier.** We now identify our traffic to NCBI via `Entrez.tool = "SpliceCraft/<version>"` as their E-utilities policy requests. Pre-sweep we set `email` only; NCBI could throttle or block unidentified traffic.
- **`Authorization` header case-insensitive.** The "bearer" scheme keyword is now matched case-insensitive per RFC 7235; the token comparison itself stays case-sensitive (URL-safe base64) and constant-time.
- **Three threading caches converted to `RLock`.** `_GB_PARSE_CACHE_LOCK`, `_BLAST_CACHE_LOCK`, `_BLAST_FINGERPRINT_CACHE_LOCK` were `threading.Lock` (non-reentrant) while the rest of the codebase standardised on `RLock` so save chains can nest. A future caller that builds a BLAST DB while holding `_cache_lock` no longer risks deadlock for no good reason.
- **`_find_usages_worker` shutdown-safe.** The primer-usages-lookup worker now bails before `call_from_thread` if its screen is unmounted or the app is exiting. Pre-sweep a race during shutdown could call `call_from_thread` after the runtime had already started tearing down workers.
- **Autosave timer cancelled on app exit.** Hygiene: explicit `timer.stop()` in `on_unmount` + every quit path, so the 3 s debounce can't fire against a record we're abandoning.
- **Crash-injection regression test.** New `tests/test_sweep27.py::TestCrashInjectionSafeSaveJson` SIGKILLs a child process mid-`_safe_save_json` and confirms the `.bak` recovery returns a non-torn payload. Codifies the atomic-write contract from `[INV-37]`.
- **Concurrency fuzz regression test.** N-thread random save/load schedule against the library; post-run we assert every entry is dict, every id is non-empty, no duplicate ids, and JSON on disk parses. Would have caught the 20 RMW races sweep #26 fixed individually.
- **Golden-file regression for JSON envelopes.** Tests pin the envelope shape (`{"_schema_version": 1, "entries": [...]}`, indented for diffability, legacy bare-list back-compat). A regression in the writer (key order, indent drift) gets caught at test time.
- **Single `_now()` time source.** `_now()` returns tz-aware datetime; `_monotonic()` returns float. New callsites should route through these; existing 18 `datetime.now()` sites can migrate incrementally. Side benefit: deterministic timestamps in tests via a single monkeypatch.
- **`_safe_data_repr` helper for error messages.** Type/length-only summary; never echoes raw user data. Use in `notify(...)` / error paths instead of f-string interpolating sequences, names, or other content that could carry terminal escape codes from a malicious paste.
- **New invariants pinned**: `[INV-75]` delete chokepoint, `[INV-76]` crash-injection test, `[INV-77]` concurrency fuzz, `[INV-78]` single time source, `[INV-79]` golden-file envelope, `[INV-80]` idempotency keys, `[INV-81]` data-value scrub helper, `[INV-82]` `@work` thread enforcement, `[INV-83]` mirror-write helper.

---

## [0.9.25] — 2026-05-25

_(auto-generated from commits since v0.9.24)_

* Sweep #26 — adversarial audit · L2 chokepoint extension · 20 agent RMW locks · 3 TOCTOU fixes · hot-path deepcopy elimination · UI modal hardening · invariant #74

---

## [0.9.24] — 2026-05-25

_(auto-generated changelog — no notable commits found since the previous release)_

---

## [0.9.23] — 2026-05-25

### Bug fixes

- **Bulk-align no longer freezes the UI before the confirm modal opens.** The matcher used to run synchronously on the UI thread — for a sizeable library (e.g. DemoColl ~90 entries × 18 kb plasmids) it could lock the app for many seconds with no feedback, looking like a complete hang. The matcher now runs on a worker thread with a visible "Matching N samples to M library entries…" status and a rolling progress indicator.
- **Closing the Plasmidsaurus sequencing screen no longer crashes the app.** Hitting Close (or Esc) twice in quick succession, or having the screen dismissed by a callback chain mid-close, used to raise `ScreenStackError: Can't pop screen`. The cancel path is now one-shot and guards against being called when the screen is already gone.
- **Status modal pops up reliably after rapid status changes on a large library.** Pre-fix, after a few quick `s`-key status updates on a 100+ MB library, the queued async collection-mirror writes saturated the cache lock for several seconds; subsequent `s` presses blocked silently with no modal appearing. Two fixes: the picker now reads its current-status display lock-free, and the actual save runs on a background worker (with optimistic cell repaint so you see the new status immediately). Rapid-fire status changes no longer freeze the UI thread waiting for in-flight mirror saves.
- **Letter-mode overlay positions are now correct on rotated query alignments.** When the alignment had a non-zero query rotation (Alt+A diff against an RC'd or rotated read), the letter-mode display passed the wrong axis offset to the per-bp letter helper, shifting the rendered bases by N positions on the plasmid.
- **Soft-masked / mixed-case alignments no longer show false mismatches.** The detail-view match track used case-sensitive comparison on the alignment strings — soft-masked (lowercase) repeat regions rendered as red mismatch despite being identical to the target. Comparison is now case-insensitive (matches the segment classifier).
- **Rotation picker now ranks by absolute matched bp + ungapped identity instead of gap-inclusive identity.** Pre-fix, on length-mismatched pairs (e.g. a 200 bp Plasmidsaurus consensus against a 5 kb plasmid), a rotation that padded gaps over more length could outrank a rotation whose matched region was small but high-quality — leading to biologically wrong alignment frames. The picker now picks the rotation that aligns the most actual bp.

### New features

- **Bulk-align now shows live per-sample progress.** Instead of a silent multi-minute wait, you see `Aligning 3/10: DEMO34 → DEMO_38…` and a filling progress bar in the Plasmidsaurus Samples tab. The progress widget activates immediately when you press Run (synchronously, before the first alignment kicks off) so there's no silent gap between confirming the batch and seeing things move. The final tally (aligned / added / add-failed / failed) stays on screen for 6 seconds after the batch completes, then auto-hides.
- **ERROR plasmid status (red ball).** Fifth canonical workflow status next to DESIGNING / CLONING / SEQUENCING / VERIFIED. Use for plasmids whose sequencing came back showing a failed clone (wrong insert, frame-shift, contamination, etc.) that need revision. The library panel shows a red status ball; the status picker offers ERROR as a sibling of the existing options.

### Performance

- **Bulk-align matcher k-mer cache.** The matcher rebuilt the k-mer set for every library entry on every click (~10–15 s on a ~90-entry × 18 kb library). The library-side k-mer sets are now cached in module memory keyed by (entry id, gb_text hash) — second and subsequent matcher clicks against an unchanged library are near-instant. Cache is invalidated on every `_save_library`, so an edit/add/delete picks up cleanly.
- **Bulk-align does ONE library save at the end of the batch instead of N.** Pre-fix each successful alignment triggered a full `_flush_active_alignments` (~1–2 s for the 156 MB collections-mirror save) — for a 10-sample batch, ~10–20 s of pure I/O. The worker now accumulates all alignments + add-as-new entries in memory and commits them in a single transaction at the end. The per-sample canvas-swap (`_apply_record`) is also gone — alignments materialize on their targets at end-of-batch instead of flashing each target through the canvas. Net effect on a 10-sample × 18 kb × ~90-entry library: roughly **2–3× faster end-to-end**.

---

## [0.9.22] — 2026-05-25

### Bug fixes

- **Bulk alignment now applies to every confirmed sample.** Previously, after you confirmed N samples in the Plasmidsaurus bulk-align modal, only the first one actually got its alignment and SEQUENCING tag applied — the rest were silently dropped. Fixed.
- **The Seq-column ✓ no longer disappears when you change a plasmid's status.** Setting a SEQUENCING-tagged plasmid to VERIFIED used to wipe its stored alignment from the library panel. Now the ✓ stays put.
- **Aligned plasmid rows show clean names.** Plasmidsaurus alignment labels used to read `1 RUN42_1_DEMO34` with the raw run prefix and underscores. Now they read `1 DEMO34` — Plasmidsaurus prefix stripped and any remaining underscores converted to spaces.
- **Concurrent alignment workers no longer overwrite each other's saves.** If two alignment workers (Alt+A multi-align, Plasmidsaurus bulk, Alt+\\ diff) ran at the same time, the second one could clobber the first one's stored alignments. The flush path is now properly serialised.
- **The verification report can't run the app out of memory anymore.** A divergent alignment (e.g., picking the wrong target) used to walk every column into a variant record — for a 200 kb mismatch, that's 200 000 dicts. Capped at 10 000 with a clear truncation indicator.
- **Short samples no longer match the wrong plasmid by accident.** A tiny (~25 bp) Plasmidsaurus consensus could score a coincidental 100% k-mer hit against any library entry containing a primer-length match region, then get filed against the wrong plasmid. The matcher now requires a minimum-quality signal before trusting a strong sequence match.
- **Toast vs verification-report coverage numbers stay in sync.** The same `min(100%, …)` clamp + zero-target guard runs at both display sites, so a corrupted result can't render ">100% coverage" anywhere.

### New features

- **F9 diagnostic bundles now include a structured event summary.** `events_summary.json` carries the last 200 `_log_event` entries as JSON (rotated backups walked too) — bug reports are parseable without regex against the raw log.
- **Diagnostic bundles capture terminal + locale info.** `system_info.json` now records `TERM`, `COLORTERM`, `LANG`, `LC_*`, TTY-vs-pipe flags, etc. — rendering bugs on `TERM=dumb`, mojibake from `LANG=C`, and CJK / RTL locale issues are now visible in triage.
- **Bulk-align outcomes survive past the toast.** `_bulk_align_worker` emits a structured `alignment.bulk.summary` event with the per-batch totals (aligned / added / add-failed / failed / committed), so the diagnostic bundle captures the result even after you dismiss the toast.
- **Alignment-failure logs name the inputs.** When an alignment worker raises, the log line now carries the query/target ids, sequence lengths, and topology — bug reports become reproducible without spelunking through UI snapshots.

### Hardening

- Stored alignment rotation metadata (`picked_rotation`, `query_rotation`, `target_rotation`, `query_rc`) now validates on load — a corrupted file gets coerced to safe defaults with a warning rather than silently misframing downstream segments.
- New `_display_label_for_gbk` helper centralises Plasmidsaurus filename → TUI-friendly label conversion, so future call sites stay consistent.
- New `_coverage_pct_from_result` helper centralises the coverage display math.
- `_action_log` decorator now leaves a debug breadcrumb if structured event emission itself fails (was silent before).

### Code quality

- Workspace pyright now reports **0 errors, 0 warnings**. The `tests/` tree opts out of Textual Widget generic-type narrowing issues (which aren't real bugs in TUI integration tests) via `executionEnvironments` — main source code keeps strict checking. Two real test bugs caught in pass and fixed: unbound `result` in a smoke test's timing helper, duplicate method name in a genbank parser test.
- 27 new alignment regression tests covering variant extraction caps, rotation enum validation, k-mer thresholds, status-badge boundaries, flush locking, and coverage-helper edge cases.

---

## [0.9.21] — 2026-05-23

_(auto-generated changelog — no notable commits found since the previous release)_

---

## [0.9.20] — 2026-05-23

_(auto-generated changelog — no notable commits found since the previous release)_

---

## [0.9.19] — 2026-05-23

_(auto-generated changelog — no notable commits found since the previous release)_

---

## [0.9.18] — 2026-05-22

_(auto-generated changelog — no notable commits found since the previous release)_

---

## [0.9.17] — 2026-05-22 — Vector-derived selection markers · entry-vector consistency warnings · CI deps refresh

### Selection markers (no hardcoded antibiotics)
- `_CONSTRUCTOR_BACKBONES` no longer carries hardcoded `selection`
  fields. Every TU / MOD save runs `_detect_selection_marker` on the
  bound entry vector's `gb_text` so a custom α-vector carrying AmpR
  propagates *Ampicillin* (not the historical pDGB3-α *Spectinomycin*
  default). Detection fallback is `"—"`, never an antibiotic name.
- Constructor "Will assemble into" validation banner + the entry-vector
  summary banner in the Constructor footer now show the detected
  marker for the bound vector.
- `EntryVectorsModal` status line surfaces two warning families:
  intra-pair mismatch (α1 ≠ α2 or Ω1 ≠ Ω2) and cross-family
  collision (α and Ω share an antibiotic). Partial bindings skip
  the corresponding check.
- One-shot launch migration `_migrate_parts_bin_markers_from_vector`
  re-detects markers on every existing parts-bin row whose stored
  value is the historical *Spectinomycin* / *Kanamycin* default;
  manually-edited markers are preserved. Idempotent via the
  `.markers_redetected` marker file.

### EntryVectorsModal labels
- Role display swapped from misleading forward/reverse to slot:
  `α1 — L1 slot 1`, `α2 — L1 slot 2`, `Ω1 — L2 slot 1`,
  `Ω2 — L2 slot 2`. The 1/2 suffix is a slot (overhang-pair)
  distinction, not a strand orientation — a TU cloned alone lands
  in the same direction in either α-vector. Also fixed a long-
  standing bug in the `_CONSTRUCTOR_BACKBONES` notes where Omega
  acceptors were labelled "L1 omega" instead of L2.

### UI polish
- EnzymeCollectionsModal: data tables now flex (`height: 1fr`)
  instead of being pinned at 18 rows, so the Add / Open / Delete
  buttons never get clipped on shorter terminals. Dropped the
  redundant `margin-top` on the Close-button row so it no longer
  butts against the dialog's bottom border.
- Removed `…` from every button label (Settings, EntryVectorsModal,
  EnzymeCollectionsModal, Parts Bin picker, Domesticator entry-vector
  picker, Constructor backbone change, Experiments attach/remove,
  master Delete, "+ Add new enzyme"). Progress notifications
  ("Assembling and saving", "Auto-detecting entry vectors") also
  lost their trailing ellipses.
- Feature Library and Experiments attachment buttons renamed
  "Remove" → "Delete" — they actually delete the row / `unlink()`
  the file, so the semantic now matches. Enzyme-collection editor's
  `← Remove` (transfer-list pair with `Add →`) keeps its name —
  it unlinks an enzyme from a collection without deleting it.

### Audit
- Verified all 201 `_NEB_ENZYMES` recognition sites + cut positions
  against REBASE/NEB canonical data. Fixed one comment-only error
  on `AclI` (cut pattern produces a 2-nt 5' overhang, not a 3'
  overhang as the comment claimed).

### CI + dependencies
- Bumped `actions/checkout` v4 → v6 and `actions/setup-python` v5 →
  v6 in both `test.yml` and `publish.yml` — clears the Node-20
  deprecation warning that will become a hard error in September
  2026.
- Bumped `pyright>=1.1.408` → `>=1.1.409` to match the latest
  pyright launcher version and silence the "new version available"
  nudge on every CI run.
- Refreshed every other floor pin to the version CI was already
  resolving to (hatchling 1.29, textual 8.2.7, Pillow 12.2.0,
  pyspellchecker 0.9.0, rich-pixels 3.0.1, hypothesis 6.152.9,
  ruff 0.15.14, coverage 7.14.0).
- Added `.github/dependabot.yml` — weekly Monday scans of
  `github-actions` + `pip` ecosystems. New action / pyright /
  ruff / textual releases land as PRs that CI auto-validates.
- Added `pyrightconfig.json` at workspace root mirroring the
  `[tool.pyright]` section in `pyproject.toml`, so IDE pyright
  integrations that don't read the pyproject section pick up
  the `tests/**` exclusion.

### Hardening
- Fixed two pyright errors in the agent-API `/load-file` handler
  that were blocking the CI Lint job: `_tui_source` attribute
  access now matches the established `# type: ignore[attr-defined]`
  pattern; `len(record.seq)` narrows via `is not None` to handle
  the BioPython stub's `Optional[Seq]` annotation.

### Tests
- `TestPersistedAssemblyMetadata`: two new tests confirming the
  save-path detects from bound vector + falls back to `"—"` when
  no marker is detectable.
- `TestMigratePartsBinMarkersFromVector`: eight new tests covering
  every combination of the migration's input space (detected
  Amp vs stored Spec, manual marker preservation, missing
  gb_text, idempotency, marker file creation on no-op runs).
- `TestMarkerWarnings`: eight new unit tests for the EntryVectorsModal
  warning logic — intra-pair mismatch, cross-family collision, both
  together, partial bindings, empty input.
- Two new e2e EntryVectorsModal tests for the hint column and
  pair-mismatch status surfacing.

---

## [0.9.16] — 2026-05-22

_(auto-generated changelog — no notable commits found since the previous release)_

---

## [0.9.15] — 2026-05-22

_(auto-generated changelog — no notable commits found since the previous release)_

---

## [0.9.14] — 2026-05-21

_(auto-generated from commits since v0.9.13)_

* Sweep #22 — load-bearing function audit + file-migration coverage · invariant #63
* Sweep #21 — modal-staleness audit · invariant #62
* Sweep #20 — agent-API gaps + event logger + invariant retrofit · invariant #61
* Sweep #17 — insert-at-cursor boundary-extend kwarg · invariant #58
* Sweep #16 — dithered protein lane art + distinct motif colors + CI lint gate · invariant #57
* Sweep #15 — pre-colored AA features + Edit buttons · invariant #56
* Clone Fragment prefills Domesticator direct-input atomically · invariant #55
* Synthesis audit sweep #14 — Save As / unique-id / Clone Fragment · invariant #55
* Synthesis composer (DNA + Protein tabs) · modal centering · invariants #53–#54

---

## [0.9.12] — 2026-05-21

_(auto-generated from commits since v0.9.13)_

* Sweep #22 — load-bearing function audit + file-migration coverage · invariant #63
* Sweep #21 — modal-staleness audit · invariant #62
* Sweep #20 — agent-API gaps + event logger + invariant retrofit · invariant #61
* Sweep #17 — insert-at-cursor boundary-extend kwarg · invariant #58
* Sweep #16 — dithered protein lane art + distinct motif colors + CI lint gate · invariant #57
* Sweep #15 — pre-colored AA features + Edit buttons · invariant #56
* Clone Fragment prefills Domesticator direct-input atomically · invariant #55
* Synthesis audit sweep #14 — Save As / unique-id / Clone Fragment · invariant #55
* Synthesis composer (DNA + Protein tabs) · modal centering · invariants #53–#54

---

## [0.9.11] — 2026-05-21

_(auto-generated from commits since v0.9.13)_

* Sweep #17 — insert-at-cursor boundary-extend kwarg · invariant #58
* Sweep #16 — dithered protein lane art + distinct motif colors + CI lint gate · invariant #57
* Sweep #15 — pre-colored AA features + Edit buttons · invariant #56
* Clone Fragment prefills Domesticator direct-input atomically · invariant #55
* Synthesis audit sweep #14 — Save As / unique-id / Clone Fragment · invariant #55
* Synthesis composer (DNA + Protein tabs) · modal centering · invariants #53–#54

---

## [0.9.13] — 2026-05-20

_(auto-generated from commits since v0.9.10)_

* Load-time collision modals + adversarial sweeps #10/#11 · invariants #49-#51
* UI audit sweep #12 — aspect-key notify spam fix · `_blocks_undo` retrofit on 12 input-bearing modals · invariant #52

---

## [0.9.10] — 2026-05-20

_(auto-generated from commits since v0.9.9)_

* Entry-vector UX + lenient TU classifier + sequence integrity audit · invariants #46-#47

---

## [0.9.9] — 2026-05-20

_(auto-generated from commits since v0.9.8)_

* Master Delete · File menu wipe-all-user-data · invariant #46

---

## [0.9.8] — 2026-05-19

_(auto-generated from commits since v0.9.7)_

* Every save is a full plasmid + cross-platform contract · invariants #44–#45

---

## [0.9.7] — 2026-05-19

_(auto-generated from commits since v0.9.6)_

* Adversarial audit sweep #9 · pre-v1.0.0 hardening · 21 HIGH/MEDIUM + 11 deferred

---

## [0.9.6] — 2026-05-19 — Experiments lab notebook · projects layer · gels library

Builds the Experiments toolbar entry from scratch (markdown editor,
image attach, spellcheck) and follows it with a same-day refactor
turning Experiments into a multi-project workspace mirroring the
parts-bin / collections pattern. Promotes saved agarose gels to a
first-class persisted object via `gels.json`. Tag system overhauled
to single-sigil syntax (`@` plasmid, `!` action, `&` gel) with
in-editor coloring and cursor-position click-to-open dispatch.

### Experiments lab notebook (new)

- **`Menu → Experiments`** opens the full-screen `ExperimentsScreen`
  for cloning runs, protocol notes, and observations. Split-pane
  layout: always-visible entries list on the left, `TabbedContent`
  with `Compose` (markdown `TextArea`) and `Attachments` (image
  grid) on the right.
- **Image attach** via `ImageAttachModal` — `DirectoryTree` filtered
  to image extensions. On Win/Mac the modal also exposes a "Paste
  from clipboard" button via `Pillow.ImageGrab.grabclipboard()`; on
  Linux/WSL the button is disabled (no pure-Python clipboard image
  API on those platforms).
- **Spellcheck** via pyspellchecker (bundled English wordlist, no
  network). `F7` or "Spellcheck" button → `SpellcheckModal` lists
  misspellings + suggestions with per-row Replace / Add-to-dict /
  Skip. Custom dictionary persists via the `experiments_custom_dict`
  setting. Code spans, URLs, markdown links, and plasmid xrefs are
  masked before tokenisation so non-prose regions don't pollute the
  list.
- **Persistence**: `experiments.json` envelope-v1 with the full
  four-layer data-safety net (invariant #31). Sized caps: 1 MB body,
  10 MB image, 100 MB per-entry attach dir. Registered with
  `_USER_DATA_FILE_ATTRS` / `_USER_DATA_DIR_ATTRS` so
  `splicecraft update` snapshots them before any install subprocess.

### Experiments projects (refactor)

- **`experiment_projects.json`** holds all named projects, each
  carrying its own `experiments: list[dict]`. Mirrors the parts-bin
  pattern — cache + `_cache_lock` + deepcopy-on-read+save.
- **`Menu → Experiments`** now opens `ExperimentProjectsPickerModal`
  first (1:1 mirror of `PartsBinPickerModal` — Open / New / Rename /
  Duplicate / Delete / Close). Picking a project sets it active and
  pushes `ExperimentsScreen` for that project's entries.
- **First-run migration** wraps existing `experiments.json` entries
  into `_DEFAULT_PROJECT_NAME = "Main Project"`. Called from
  `compose()` (not `on_mount`) per invariant #9.
- **New sacred invariant — Experiments mirror**: every entry save
  MUST go through `_save_experiments`, which calls
  `_sync_active_project_experiments` so `experiment_projects.json`'s
  active-project field stays in lockstep with `experiments.json`.
  Same threat model as invariant #10 (collections mirror).

### Gels library (new)

- **`gels.json`** holds named Simulator gel snapshots. The
  Save / Load / Rename / Delete flow lives in the Gel pane's new
  `Library` button. `GelLibraryModal` is dual-context (Simulator
  save+load OR Experiments tag-insert OR click-to-open
  scroll-to-entry).
- **Schema**: `{id, name, lanes, agarose_pct, notes, created_at,
  updated_at}` with envelope v1. Agarose clamped to 0.3–5.0 %
  (NaN / inf rejected); lane list capped at 20.

### Tag system — single sigils

- **`@<id>`** — plasmid xref (lime `#9AFF80`).
- **`!<id>`** — action xref (purple `#C77FFF`), curated catalog of
  19 actions across Design / PCR / Restriction / Assembly /
  Purification / Biological / Validation buckets.
- **`&<id>`** — gel xref (orange `#FFB347`).
- **In-editor coloring** via `_ExperimentMarkdownTextArea` — subclass
  overrides `_build_highlight_map` to inject regex-based highlights
  into the active theme's `syntax_styles`. ASCII fast-path skips
  per-match UTF-8 encoding; non-ASCII path builds a codepoint→byte
  table once per line.
- **Backspace at tag end** deletes the entire tag instead of one
  char. Mid-tag and prose backspaces fall through to default.
- **Lookbehinds** reject email (`user@example.com`), double-sigil
  (`@@`, `!!`, `&&`), and word-prefix false positives. The
  next-char-must-be-letter rule keeps markdown image syntax
  (`![alt](url)`) safe.
- **Legacy migration**: the pre-2026-05-18 `@plasmid:<id>` /
  `@actions:<id>` format is rewritten to single-sigil on every
  `_load_experiments` call. One-way migration; once a body lands
  back on disk through `_save_experiments`, the old format is gone.

### Click-to-open

- **`Ctrl+G`** scans the cursor's line for any tag spanning the
  cursor column and dispatches to the matching modal.
- **Double-click** in the `TextArea` posts a `TagOpenRequested`
  event that routes to the same handler (single-click cursor
  placement is untouched).
- Plasmid hit → auto-save dirty compose → search every collection
  via `_search_collections_library` → switch active + load via
  `_apply_record`. Gel hit → `GelLibraryModal(initial_gel_id)`
  scrolled to that entry. Action hit → `ActionsPickerModal` scrolled
  to that catalog row. No-tag / unknown id → friendly notify, screen
  stays put.

### Gel renderer polish

- **Lane bands align column-for-column with wells**
  (`line_left.ljust(label_col)`) — pre-fix, labelled rows shifted
  bands one column left.
- **Out-of-window fragments extrapolate via soft-asymptote** so
  multiple sub-resolution bands retain size ordering (pre-fix, two
  below-window fragments hard-clamped to the same row).
- **Sub-row fractional rendering** paints a faint `─` tail on the
  adjacent row for bands whose mobility falls between row centers —
  visible granularity below integer-row resolution.

### Hardening

- **Full-ancestor symlink walk** in `_experiment_attach_dir` (was
  2-level pre-refactor). A symlink at any depth — `_EXPERIMENTS_DIR`
  itself, `_DATA_DIR`, or any ancestor up to root — refuses the
  path.
- **Body-over-cap detection BEFORE save** with user notify (was
  silent truncate).
- **Dedup-by-id save** replaces ALL matches, not just the first —
  defensive against hand-edited JSON.
- **Clipboard tmp file cleanup** — `_EXPERIMENT_CLIP_TMP_PREFIX`
  files are unlinked after the bytes are copied (pre-fix the OS
  tmpdir slowly accumulated orphan PNGs).
- **Unsaved-changes guard** — `ExperimentsScreen.action_cancel` no
  longer silent-saves on Esc/Close when the compose buffer is dirty.
  `ExperimentUnsavedChangesModal` (Save / Abandon / Cancel) pops
  with default-Cancel; save failure keeps the screen alive so the
  user can retry without losing their buffer.

### Hard deps added

- `Pillow>=10.0` — image bytes + Win/Mac clipboard grab.
- `pyspellchecker>=0.8.0` — English wordlist.
- `rich-pixels>=3.0.0` — Unicode half-block image render in any
  terminal (kitty / sixel / iTerm protocols NOT required).
- All three are pure-Python wheels; no system shell-out.

### Tests

- **+260** across new `test_gels.py` + `test_experiment_projects.py`
  plus additions to `test_experiments.py`, `test_simulator.py`, and
  `test_modal_boundaries.py`. **2,841 passing.**

---

## [0.9.5] — 2026-05-18 — Auto-load picks natural-sort-first entry

`PlasmidApp.on_mount` was picking `_load_library()[0]` (insertion
order) on no-arg launch, but `LibraryPanel` sorts entries by
`_natural_sort_key` for display. A user whose first-inserted plasmid
sorted to the bottom of the visible list (e.g. a stray 1 kb `X`
record at the top of insertion order in a library full of `pBin*`
and NCBI-accession entries) would see the canvas load that bottom
plasmid instead of the visually-first one.

Fix: natural-sort the library BEFORE picking `[0]`. Sacred invariant
#33 (display sort and lookup sort must agree) — same class of bug
that landed in 0.7.4.5 for the Constructor / Parts Bin / Primer
pickers. Regression test in
`test_smoke.py::TestLibraryAutoLoadMatchesPanelSort`.

---

## [0.9.4] — 2026-05-18 — Sequencing toolbar · per-plasmid map mode · hardening sweep #8

Reshapes the Sequencing pane from a single-purpose Plasmidsaurus
alignment modal into a full-screen toolbar designed to absorb future
sequencing-ingest sources without rewriting the alignment path.
`map_mode` becomes per-plasmid (was per-app). Sweeps the rest of the
codebase for natural-sort consistency and narrow-terminal CSS
issues. Hardens the Plasmidsaurus zip ingester against a per-base
TSV zip-bomb path.

### Sequencing toolbar

- **`SequencingScreen` replaces `PlasmidsaurusAlignModal`** —
  full-screen with 4 nested sub-tabs (`General` / `Samples` /
  `Quality` / `Align`). `PlasmidsaurusAlignModal` is kept as a
  module-level alias for test + agent-API back-compat.
- **Structured Plasmidsaurus parser** (`_parse_plasmidsaurus_zip`)
  walks the zip and groups files per sample (`gbk`, `fasta`,
  `summary`, `perbase`, `histogram`, `coverage_plot`,
  `interactive_map`, `ab1_files`, summary text, per-base coverage
  stats). Run-level extras (`<run>_gel.png`, `README`) land in
  `run_files`. Summary bodies stream inline so the QC tab parses
  k-mer + contamination without re-opening the zip.
- **Sub-tab gating** runs through `_apply_subtab_gating(enabled)` —
  Samples / Quality / Align panes are disabled until a zip is
  loaded, and `tabs.active` is redirected back to General when
  disabling so the user can't be stranded on a disabled-now-empty
  pane.

### Per-plasmid map mode

- Library entries now carry a `map_mode` field; the active value is
  loaded via `_tui_map_mode` stash + `pm.load_record` honour, and
  persists across reloads via `_persist_map_mode_for_active`.
- **Sequencing-aligned plasmids auto-tag `linear`** so re-opens
  default to the diff-friendly view.

### Restriction scanner

- **Placement key change**: now `(start, end, recognition)` instead
  of `(start, end)`. HF / iso variants of the SAME enzyme still
  collapse, but two genuinely-different enzymes with accidental
  position overlap stay independent on the map.

### No-arg launch defaults

- **Removed the 1 kb synthetic demo preload** from `main()` — the
  demo plasmid used to fire on every empty-canvas launch, confusing
  users into thinking it was one of their saved plasmids. Still in
  source (`_make_demo_record` / `_DEMO_PLASMID_SEQ`) for tests + ad
  hoc dev.
- **Suppressed the first-run NCBI seed** of `MW463917.1` —
  `main()` now sets `_skip_seed = True`. Dev / demo builds wanting
  the historical auto-seed-on-empty-library behaviour can flip
  `_skip_seed = False` before `app.run()`.

### Library UX polish

- **Sticky delete cursor** — `LibraryPanel` captures `cursor_row`
  BEFORE library mutation (`LibraryDeleteConfirmModal` holds focus
  so the row index is still authoritative) and parks the cursor on
  `deleted - 1` after repopulate. Top-row delete clamps to 0;
  last-row delete skips restore cleanly. Locked in by 4 new
  `TestDeleteFocusRouting` cases (regression guard 2026-05-18).
- **Natural-sort sweep across remaining pickers** —
  `_list_gbk_members_in_zip` used case-folded lex sort and the
  Plasmidsaurus + Domesticator modals iterated load order; all
  three now route through `_natural_sort_key` so picker ordering
  matches `LibraryPanel` (`pA1, pA2, pA10` not
  `pA1, pA10, pA2`).

### Simulator CSS — narrow / short terminals

- PCR pane wrapped in `VerticalScroll`; primer + params rows bumped
  to `height: 3` so Input borders render (Textual clips Inputs
  below `height: 3`).
- Gel hint pulled out to its own row so the dot-separator stops
  wrapping.
- Lane `source` Select widened to 24 cols to fit "Plasmid
  (uncut)".
- Left / right gel split moved from fixed 64 to `1fr min 56 max
  72` so the lane config + gel image both adapt to width.

### Hardening sweep #8

- **Per-base TSV zip-bomb defence** —
  `_PLASMIDSAURUS_PERBASE_MAX_BYTES = 100 MB` two-layer cap:
  refuses upfront when central-directory `file_size` overshoots,
  and `_summarize_perbase_tsv` chunked-reads (64 KB) via
  `codecs.getincrementaldecoder` so a hostile zip decompressing
  into a single multi-GB line without newlines can't OOM
  `io.TextIOWrapper`'s line buffer.
- **`_batch_extract_gbk_meta`** reads every sample's gbk inside one
  `ZipFile` open instead of 50× re-opens. Test asserts the open
  count via `monkeypatch` on `zipfile.ZipFile.__init__`.
- **Narrowed bare `except Exception`** in `_target_options` and
  `_on_zip_picked` to typed surfaces per invariant #1.
- **NUL-anchored sentinels** —
  `_NO_GBK_KEY_PREFIX = "\x00no-gbk\x00"` and
  `_EMPTY_LIBRARY_SENTINEL = "\x00no-library\x00"` replace
  ambiguous string sentinels. NUL is rejected by
  `_is_safe_zip_member_name` and never appears in LOCUS-safe ids →
  collision-proof against any real row key.

### Tests

- 79 alignment-overlay (10 new hardening cases), 519 smoke (2 new
  no-arg-launch cases). **2,681 passing.**

---

## [0.9.3] — 2026-05-17 — Professional-audit sweep + adversarial audit sweep #7

Audit-pass sweep landing 17 of the 20 action items from a
professional code-review pass; 1 partial (`_run_update_subcommand`
refactored from 532 lines into a 200-line dispatcher + 6 named
helpers; the three cloning functions get documented deferred-refactor
notes pending dedicated regression scaffolding); 1 deferred (the
PlasmidApp controller split, with a written extraction plan).

Adversarial audit sweep #7 layered on top: 4 parallel audit agents
(concurrency, security, biology correctness, data integrity) found
3 HIGH race conditions in the agent-API feature handlers and 1
MEDIUM silent-failure in legacy-data migration.

### Adversarial sweep #7 — agent-API race + migration visibility

- **HIGH — `_record_load_counter` guards on three agent endpoints**:
  `_h_add_feature`, `_h_delete_feature`, `_h_update_feature` did
  all their work inside `_apply` closures dispatched via
  `call_from_thread`, but never captured `_record_load_counter`
  at handler entry. A user-triggered plasmid reload between agent
  dispatch and the queued UI-thread execution would cause the
  handler to mutate the WRONG molecule (delete feature idx N from
  the newly-loaded plasmid, write annotation coordinates that point
  into the new sequence, etc.) — silent cross-record data
  corruption. Now each handler captures the counter at entry and
  the `_apply` closure returns 409 `"canvas reloaded mid-edit"`
  if it shifted. Sacred invariant #28 now covers these three
  endpoints. Regression tests in
  `TestAddFeatureHandler.test_stale_load_counter_rejects` and
  `TestDeleteUpdateFeatureStaleLoadGuard` (3 tests).
- **MEDIUM — legacy-data migration visibility**: `_migrate_legacy_data`
  pre-0.9.3 silently swallowed `OSError` on `_atomic_copy` and
  marker write. A RO mount, disk-full, or permission-denied on the
  destination data dir left users thinking their library had
  vanished — the new data dir was missing entries that lived at
  the source path. Now writes a clear stderr message at startup
  listing each unmigrated file and pointing at
  `$SPLICECRAFT_DATA_DIR` as the workaround. The logger isn't
  wired up that early in import, so stderr is the right surface
  (pipx / pixi / dev shells all show it).
- **Test fixture warning**: corrected LOCUS-line column widths in
  `_minimal_gb_text()` to match Biopython's SeqIO formatter; the
  two `TestEntryVectorEndpoints` tests no longer emit
  `BiopythonParserWarning: malformed locus line`.

### Professional audit — hardening

- **Real bug fix**: 4 sites where an `except Exception as exc:`
  closure later referenced `exc` from a `call_from_thread` callback,
  which would raise `NameError` after PEP 3110 cleared the binding.
  Captured the message into a closure-safe local at the `except`
  site. Affected `OpenFileModal` open-failed path and the
  Plasmidsaurus alignment worker's error reports.
- **F-rule sweep**: 12 ruff auto-fixes (unused imports, extraneous
  f-prefixes), 10 manual F841 cleanups (dead `starts_here`,
  `ends_here`, `reh_color`, `gff_strand`, `hover_dna`,
  `grammar_id_for_color`, `dropout_start`/`end`, `total`, `t`).

### Code organisation

- **Extracted `splicecraft_biology.py`**: first deliberate
  extraction from the single-file rule. Pure biology primitives
  (`_IUPAC_RE`, `_IUPAC_COMP`, `_DNA_COMP_PRESERVE_CASE`,
  `_PATTERN_CACHE`, `_iupac_pattern`, `_rc`, `_feat_len`,
  `_seq_len`, `_slice_circular`) live in their own module and are
  re-imported into `splicecraft.py` so `sc._rc(...)` keeps working
  for every existing caller. Sacred invariants #3, #4, #8 are now
  owned by the new module.
- **Four giant functions refactored** into helpers with explicit
  signatures (no shared closure state, behaviour bit-identical,
  every existing test still passes):
  - `_run_update_subcommand` (532 → 210 line dispatcher + 7
    `_update_*` helpers). Sacred invariant #39 (snapshot before
    install subprocess) preserved.
  - `_simulate_gibson_assembly` (370 → 100 line dispatcher + 7
    `_gibson_*` helpers). All 47 Gibson tests pass.
  - `_assembly_fragment_from_source` (346 → 100 line dispatcher
    + 7 `_assembly_fragment_*` helpers). Cache contract preserved
    (invariant #17). All 569 domesticator + traditional-cloning
    tests pass.
  - `_clone_part_into_entry_vector` (355 → 95 line dispatcher
    + 6 `_clone_part_*` helpers). Both digest paths (primer-flanked
    overhang match and synthetic-insert fallback) extracted. All
    616 cloning tests pass.
- **PlasmidApp controller split — evaluated, declined as cosmetic**
  (V1_GATE.md S6 resolved). The candidate mixin clusters (Undo,
  Autosave, Settings, RestrictionScan) cut through call chains
  rather than around them — every method touches widget queries,
  `_current_record`, `_record_load_counter`, etc. A mixin
  extraction would be a pure rename of the class hierarchy with
  no decoupling benefit. The real decoupling project is a v2.x
  viewmodel layer beneath PlasmidApp. Documented at length in
  PlasmidApp's class docstring.

### Tests

- **`tests/test_perf_regression.py`** (`@pytest.mark.slow`):
  best-of-N regression gates against `tests/perf-baseline.json`.
  Best-of-N (not p50/p99) because under pytest-xdist load the
  median drifts; the MINIMUM sample is "is the code capable of
  meeting the budget" which is the real regression signal.
- **`tests/test_cli_client.py`** (31 tests): covers
  `splicecraft_cli.py` — token-file size cap + boundary, malformed-
  token rejection, response-size cap + boundary, HTTP error decode,
  connection-refused messaging, argparse surface, every documented
  subcommand registered.

### CI

- **`ruff check .`** as a CI gate (F + E9 rules; intentional E-style
  rules disabled to match codebase conventions; tests excluded).
- **`pyright`** as a CI gate (strict; production code only —
  splicecraft.py + splicecraft_biology.py + splicecraft_cli.py).
- **`coverage`** + Codecov upload on Python 3.12 (informational;
  doesn't gate merges).
- Concurrency: cancel in-flight CI on rapid push to same ref.

### Documentation

- **`SECURITY.md`** — disclosure channel, threat model, in-scope /
  out-of-scope, scope-mapping table from each sacred invariant to
  the defence it owns.
- **`CONTRIBUTING.md`** — local setup, single-file rule + three-test
  extraction criteria, test cadence, no-bare-except rule,
  security-sensitive code surfaces.
- **`V1_GATE.md`** — 14 hard gates + 8 soft gates for v1.0.0,
  documents the maintainer-approval-required principle.
- **`.github/ISSUE_TEMPLATE/bug.yml` + `feature.yml` + `config.yml`** —
  bug template requires version / Python / OS / terminal / install
  method up front; feature template asks for the bench workflow.
  Security disclosures routed to email via `config.yml`.
- **`docs/` tree + `mkdocs.yml`** — split the README's deep dive
  into `install.md`, `getting-started.md`, `features.md`,
  `keybindings.md`, `data-safety.md`, `agent-api.md`, `cli.md`,
  `architecture.md`. README slimmed from 598 → 126 lines.
- **CHANGELOG**: 12-month archive-rotation policy documented at
  the top.
- **Conda recipe**: clarified that the in-repo `meta.yaml` IS the
  reference copy (not a stale mirror).
- **RELEASE_CHECKLIST.md**: per-terminal video-archive convention
  added for diff-on-regression workflows.

### Repo metadata

- Description: "Terminal-based plasmid map viewer, sequence editor,
  and cloning/mutagenesis workbench in pure Python".
- Added discovery topics: textual, primer3, golden-braid, moclo,
  biopython, cloning, mutagenesis, restriction-enzymes. Removed
  vague topics (next-generation-sequencing, research, science,
  laboratory, sequence).

### Hygiene

- `.gitignore` explicit `.hypothesis/` + coverage artifacts.

---

## [0.9.2] — 2026-05-17

_(auto-generated from commits since v0.9.1)_

* Launch-time update prompt modal · never-stale CHANGELOG auto-gen · structured update.* events

---

## [0.9.1] — 2026-05-17 — Friendlier agent launch · downgrade-recovery via `splicecraft update VERSION`

Two ergonomic improvements layered on the existing data-safety net.

### New: `--agent` / `--agent-port` aliases

Launching the side-door for an external AI agent (Claude Code, Cursor,
aider) is now a single short flag:

* `splicecraft --agent` — alias for `--agent-api`. The original
  surface is preserved (stable contract per invariant in CLAUDE.md);
  the alias is purely additive.
* `splicecraft --agent-port=PORT` — alias for `--agent-api-port`.

Discoverable in `splicecraft --help` and in the "no SpliceCraft
session found" error message from `splicecraft-cli`.

### New: `splicecraft update VERSION` (downgrade / version pin)

If a release ships broken code, you can roll the install itself back
to the previous working version without remembering the
pip/pipx/uv/pixi incantation:

```
splicecraft update 0.9.0          # positional (most ergonomic)
splicecraft update --pin 0.9.0    # explicit flag form
```

Implementation:

* PEP 440-lite validator (`_validate_pin_version`) accepts canonical
  PyPI version strings — including `vX.Y.Z` from a git tag — and
  rejects shell-injection, extras syntax, environment markers, and
  comparison operators at the input boundary. An unvalidated string
  would land in the install subprocess argv as `splicecraft==<raw>`.
* `_build_upgrade_command(..., pin_version=...)` produces the correct
  `--force`-style command for every supported install method
  (`pipx install --force`, `uv tool install --force`,
  `uv pip install --reinstall`, `pixi global install --force`,
  `pip install --force-reinstall …`). Required because every front
  end refuses to "upgrade" to an older version; pinning needs an
  explicit reinstall.
* Refusal methods (editable / source / pixi-project) remain refused —
  the user's working tree / project manifest is still the source of
  truth.
* **Pre-update snapshot still runs first.** The sacred invariant from
  the 0.7.x data-safety pass holds: the pinned install is itself
  reversible via `splicecraft update --restore-pre-update latest`.
  Tested by `test_update_pin_snapshot_still_taken`.
* Same-as-current pin without `--force` is a no-op.
* Confirm prompt explicitly flags **DOWNGRADE** direction and points
  at the restore command for an extra layer of safety net.

### Discoverability

Main `splicecraft --help` now surfaces the recovery escape hatches so
a panicking user under stress can find them:

* `splicecraft update 0.8.10` (downgrade / pin)
* `splicecraft update --restore-pre-update latest` (roll back the
  library / collections / parts / primers to the snapshot taken
  before the last `splicecraft update` run).

README documents the future-proof-updates guarantee end-to-end.

### Tests

21 new regression tests (`TestUpdateVersionPin` × 17 + `TestAgentFlagAlias` × 3 +
the new positional + flag conflict guards). Full smoke + agent_api
suite (694 tests) green.

---

## [0.9.0] — 2026-05-17 — Simulator workbench (PCR + agarose gel)

A new menu-bar workbench — `Simulator` — that pairs in-silico PCR with
an agarose-gel renderer. Built behind the same hardening bar the rest
of the codebase has been held to: bounded inputs, narrow exception
types, structured event logging, and 56 regression tests (37 agent
endpoint + 19 pure-function / hardening guards) before the merge.

### New: in-silico PCR

`_simulate_pcr` enumerates every legal amplicon for a `(fwd, rev)`
primer pair on the loaded template. Binding model is exact-match
(verbatim primer on top strand for fwd; reverse-complement on top
strand for rev) — no mismatch tolerance, no Tm-aware annealing. The
MVP is intentionally minimal: cloning primers with 5' tails are
designed via the existing Primer Design workbench; this surface is
for hypothesis-testing "do these primers actually amplify what I
think they do?" against a real template.

* Wrap-aware on circular plasmids — amplicons that cross the origin
  are detected, reported with `wraps=True`, and the amplicon
  sequence is reconstructed as `seq[fwd:] + seq[:rev_end]`.
* `_PCR_MAX_AMPLICONS = 50` cap on result count so a mispriming
  primer on a repetitive template can't generate thousands of rows
  (a `(result capped at 50)` hint surfaces in the status bar when
  this fires).
* `_PCR_MAX_TEMPLATE_BP = 5 Mb` cap so a chromosome-scale FASTA
  import doesn't freeze the UI; refusal surfaces a clear message.
* `_PCR_MIN_PRIMER_LEN = 10` / `_PCR_MAX_PRIMER_LEN = 80`; primers
  outside this range are rejected at the input boundary.
* Primers must be ACGT only — IUPAC ambiguity is rejected at the
  boundary (the exact-match model can't honour `N`, and silently
  failing to amplify would be worse than refusing).
* **`_PCR_MAX_PRIMER_HITS = 5,000` defence-in-depth cap.** A
  pathological case (e.g. a 10-bp all-A primer on a polyA template)
  could yield millions of binding positions, blowing up the
  `fwd × rev_rc` double loop into trillions of pairings. The cap
  refuses with an empty result rather than freeze the UI; surfaces
  the same "no amplicons" status the user sees for any other
  null-result case.

Amplicons round-trip to the plasmid library as linear DNA entries
with `primer_bind` features auto-annotated at both ends (the fwd
primer at `[0, len(fwd))` on the top strand, the rev primer at
`[len(seq) − len(rev), len(seq))` on the bottom). The save path
respects the stale-canvas guard (invariant #28) — if the user paged
to a different plasmid between PCR run and Save click, the save is
refused with a re-run hint.

### New: agarose gel renderer

`_agarose_mobility` translates fragment size + DNA form to a
relative migration distance using the Helling-Goodman-Boyer (1974)
empirical observation: within each agarose %'s resolution window,
migration distance ∝ −log₁₀(bp). Plus the standard form corrections
from Lewis & Slater (1986): supercoiled migrates at 0.7× its linear
size, nicked / open-circle at 1.4×.

Per-lane sources cover the realistic bench workflow:

* **Ladder** — 1 kb Plus / 1 kb / 100 bp / Lambda-HindIII; sized to
  the loaded ladder, smallest band at dye front.
* **Plasmid (uncut)** — circular templates resolve into supercoiled
  + nicked bands; linear templates resolve as one band.
* **Digest** — restriction-digest the template with one or more
  enzymes (comma-separated in the lane's detail field); each
  fragment becomes one linear band.
* **PCR amplicon** — the currently-selected amplicon from the PCR
  sub-tab; `Send to Gel lane` puts it in scope.

Agarose percentage snaps to the configured choices (0.5 / 0.7 / 0.8
/ 1.0 / 1.2 / 1.5 / 2.0 / 2.5 / 3.0 / 4.0%) with each %'s
resolution window from Sambrook & Russell 3e Table 5-1. Up to
8 lanes per gel in the UI (16 via agent for batch flows). The
rendered image is a single Rich `Text` block — one column per lane,
well-at-top to dye-front-at-bottom, with the leftmost ladder
contributing a bp-label tick column.

### New: agent endpoints — `simulate-pcr`, `simulate-gel`

Both read-only (no token required), mirror the `simulate-gibson`
shape:

* `POST /simulate-pcr {template_seq, fwd_primer, rev_primer,
  circular?, max_amplicon?}` → `{ok, n, capped, amplicons:[...]}`.
* `POST /simulate-gel {lanes:[{source, name?, detail?}],
  agarose_pct?, template_seq?, template_circular?, pcr_amplicon?,
  height?, lane_width?, include_image?}` → `{ok, agarose_pct,
  height, lane_width, lanes:[{index, name, source, detail,
  bands:[{bp, form, mobility, row}]}], image?}`.

Same validation policy as `simulate-gibson`: types checked at the
boundary, size caps enforced (template ≤ 5 Mb, lanes ≤ 16, primers
10–80 bp ACGT, height ≤ 200), unknown sources return 400 with the
allowed set listed. `include_image=true` returns the rendered gel
as a plain-text string the agent can paste into a terminal or LLM
context window.

### Structured event logging

Six new events (`_log_event`) on the user-visible state transitions:

* `simulator.pcr.run` (UI) / `simulator.pcr.agent` (agent) — template
  length + circularity + primer lengths + max amplicon + result
  count + whether the result was capped.
* `simulator.amplicon.saved` — entry id + size + wrap flag.
* `simulator.amplicon.sent_to_gel` — selected idx + amplicon length
  + wrap flag.
* `simulator.lane.added` / `simulator.lane.removed` /
  `simulator.lane.removed_specific` — lane count after the
  operation (+ suffix for the targeted-delete case).
* `simulator.gel.run` (UI) / `simulator.gel.agent` (agent) — lane
  count + agarose % + per-source histogram + whether a PCR amplicon
  was in scope.

Sacred privacy invariant #38 (no sequence content in logs) is
preserved — events log lengths, counts, and flags, never bases.

### Defensive hardening

* **Malformed `pcr_amplicon` in `_gel_bands_for_lane`.** The agent
  endpoint accepts an arbitrary dict for `pcr_amplicon` (not just
  the shape `_simulate_pcr` produces). A hostile payload with a
  non-numeric `length` field used to surface as a 500 from
  `int("garbage")`; now coerces to 0 and renders an empty lane.
* **Non-dict `pcr_amplicon`.** Bare list / int / string would raise
  AttributeError on `.get("length")`. Now gates on `isinstance`.
* **`_PCR_MAX_PRIMER_HITS = 5,000` cap.** See above.

### UI polish

* **`on_mount` focus on `SimulatorScreen`** — the fwd primer Input
  is the natural first action; the screen mirrors the
  PrimerDesignScreen focus-the-primary-input pattern.
* **Help text now lists menu workbenches.** The `?` Help modal had a
  keyboard-shortcut-only convention which left Parts / Constructor
  / Mutagenize / Simulator undiscoverable from the help. New `Menu
  workbenches` section covers all four with one-line descriptions.
* **Duplicate CSS rule removed.** `OpenFileModal { align: center
  middle; }` appeared twice in `PlasmidApp.CSS`. Cosmetic but
  loud-in-diff cleanup.

### Tests

* `tests/test_simulator.py` — 19 new regression cases (primer-hit
  cap refusal, just-below-cap acceptance, malformed `pcr_amplicon`
  defensive paths, non-dict amplicon defensive paths).
* `tests/test_agent_api.py` — 37 new cases across
  `TestSimulatePcrHandler`, `TestSimulateGelHandler`, and
  `TestSimulatorAgentRegistration` (read-only / write-flag check).
* `tests/test_modal_boundaries.py` — `SimulatorScreen` added to the
  160 × 48 baseline-terminal fit matrix.
* File-scope `# pyright:` pragma added to `test_agent_api.py` and
  `test_simulator.py` to silence the `dict | tuple[dict, int]`
  narrowing noise. The project's `pyproject.toml` already excludes
  `tests/**` from pyright; the file pragma keeps editor / harness
  diagnostics aligned with that policy.

2,513 tests pass (up from 2,457; +56 new).

---

## [0.8.10] — 2026-05-15 — sweep #6 · deferred items · bioconda lint

Closes out the items deferred from sweep #5 + adds regression tests +
clears the bioconda lint blockers from PR #65440 so the recipe is
mergeable. CLAUDE.md invariant #46 documents the sweep. 2,457 tests
pass (up from 2,436; +21 new regression tests).

### Regression tests for sweep #5 safety paths

New `tests/test_sweep5.py` (21 cases) locks in the data-integrity
fixes a future refactor could quietly regress:

* Sidecar case-collision discrimination + legacy-path migration +
  path-length cap (T1a)
* `.bak` recovery atomicity (T1b) — verifies `_atomic_write_bytes`
  is the recovery path, not `shutil.copy2`
* SHA-256 mandatory on pre-update restore (T1c) — both refuse and
  accept paths
* Pre-update manifest size cap (T1d)
* Backup-prune glob matches collision-bumped `.bak.<ts>.<N>` files
  (T1f)
* `_safe_save_json` symlink refusal (T1g)
* `_load_dna_original` size cap (T1j)
* Orphan tempfile sweep (T1k) — old removed, recent kept, user files
  with `.tmp` substring left alone

### Cross-thread cache-reassignment lock

New module-level `_cache_lock` (RLock) wraps every `_save_*` JSON
helper's disk-write + cache-reassignment pair. Without it, two
concurrent saves could land their `os.replace` calls on disk in
order A → B while their cache reassignments land in order B → A —
leaving `_<label>_cache` pointing at older state than what's on
disk. Applied to 11 helpers: `_save_library`, `_save_collections`,
`_save_custom_grammars`, `_save_entry_vectors`, `_save_settings`,
`_save_parts_bin`, `_save_parts_bin_collections`, `_save_primers`,
`_save_features`, `_save_feature_colors`, `_codon_tables_save`.
Reads don't take the lock — `_typed_clone`-on-return plus the GIL
already protect callers from partial states.

### Stale-collection guard on `_index_usage_worker`

PrimerDesignScreen's primer-usage indexer now captures the active
collection name at dispatch and refuses-on-apply if it switched
mid-scan. Pre-fix, a scan running against the OLD library's
contents at the moment of switch would land its result in the NEW
collection's `_primer_usage_index`, surfacing wrong counts until
the next save invalidated the cache. Mirrors the
`_record_load_counter` pattern (CLAUDE.md invariant #28) along the
collection axis.

### MultiAlignPickerModal off-thread parse

`action_open_align_picker._on_picked` no longer parses GenBank
synchronously on the UI thread. Selecting 10 multi-Mb targets used
to block the picker for several seconds before the worker even
started. Now the worker receives `(entry_id, gb_text)` tuples and
parses + size-checks each off-thread, surfacing per-target warnings
via `call_from_thread`.

### Observability: heavy-op timing + state-transition + net-retry events

* `@_timed` added to 9 heavy ops (load_genbank, simulate_traditional_cloning,
  write_commercialsaas_dna_bytes, parse_commercialsaas_history,
  bulk_import_folder, create/restore_pre_update_snapshot,
  clone_assembly_into_entry_vector, create_diagnostic_bundle).
* `_set_active_collection_name` emits `collection.switched`.
* `_set_setting` emits structured `settings.changed` (covers
  active_grammar / active_parts_bin switches via the key=).
* `_migrate_entries` emits `migration.step` / `migration.step.done`
  / `migration.failed`.
* Network retries (NCBI + PyPI) emit `net.retry` events with
  endpoint, attempt, and exception class.

### Defence-in-depth

* `_gb_text_to_record` caps input at 64 MB before handing to
  BioPython's GenBank parser. Library entries are already gated via
  `_safe_load_json`'s 1 GB cap and zip extracts via the 50 MB member
  cap, but the parser itself was internally unbounded.
* `_h_capture_snapshot._apply` narrows the broad `except Exception`
  to `(ValueError, AttributeError, TypeError)` so a genuine bug (or
  KeyboardInterrupt during shutdown) propagates rather than being
  mapped to a generic 500.

### Bioconda recipe — pre-merge lint fixes

PR #65440 (the 0.8.9 first-submission) was rejected by the bot for
two recipe issues; both fixed here:

* `run_exports` added under `build:` with `max_pin="x.x"` (0.x.y
  semver permits breaks between minor releases, so downstreams must
  pin to the same minor to stay compatible). Bumps to ≥1.0.0 should
  relax this to `max_pin="x"`.
* `about.summary` trimmed to a short title; the long description
  moved into `about.description`. Matches bioconda's contributor
  policy where summary acts as a title in listings.

`./release.py` re-runs `_sync_conda_recipe` + `_submit_bioconda_pr`
automatically for 0.8.10, so the bot will see the fixes on the new
PR; the 0.8.9 PR can be closed once 0.8.10's is verified green.

---

## [0.8.9] — 2026-05-15 — adversarial audit sweep #5 · data integrity first

Seven-surface parallel audit on top of sweep #4, with **data integrity
elevated to top priority by the user**. Every corruption-class and
silent-mutation finding lands first; defence-in-depth follows. All
2,436 tests still pass; CLAUDE.md invariant #45 has the full ledger.

### Data-integrity HIGHs

* **Sidecar case-collision (corruption).** `_dna_sidecar_path` now
  case-folds the basename AND appends an 8-char SHA-1 prefix of the
  raw `entry_id`. Pre-fix, on case-insensitive filesystems (macOS
  APFS default, NTFS) two library entries `pUC19` and `puc19`
  collided on the same on-disk `.dna` sidecar path — silently
  overwriting each other's round-trip bytes, so exporting the older
  entry emitted the wrong molecule. Legacy path fallback at load
  time migrates existing sidecars on first access. Basename capped
  at 200 chars to keep the full path under NTFS's 260-char default.
* **`.bak` recovery atomicity (corruption).** `_safe_load_json`'s
  recovery branch routes through `_atomic_write_bytes` instead of
  `shutil.copy2`. Pre-fix, a power loss mid-recovery left the main
  file truncated — paradoxically *less* recoverable than the corrupt
  state we were rescuing from.
* **`_migrate_legacy_data` atomicity (corruption).** The one-shot
  legacy-data-dir → `_DATA_DIR` copy now uses an inline atomic-copy
  helper (tempfile + fsync + `os.replace`). Pre-fix, a crash
  mid-launch left a permanently-corrupt copy that the `not
  dst.exists()` idempotency check would skip on every subsequent
  launch — silent lock-in of the corruption.
* **Pre-update SHA-256 mandatory.** `_restore_pre_update_snapshot`
  refuses restore when the manifest entry's `sha256` field is
  missing or empty (was: silently skipped verify). This was one of
  invariant #39's "sacred-four" checks; the backup directory is
  user-writable, so a tampered manifest with `sha256` stripped used
  to bypass the check entirely.
* **Pre-update manifest size cap.** New
  `_PRE_UPDATE_MANIFEST_MAX_BYTES = 4 MB` applied at both
  `_list_pre_update_snapshots` and `_restore_pre_update_snapshot`.
  Pre-fix a planted multi-GB manifest would OOM the launch path.

### Durability + symlink hardening

* `_save_dna_original`, `_export_commercialsaas_dna`,
  `_create_diagnostic_bundle`, and the `_AGENT_TOKEN_FILE` writer
  all now call `_fsync_parent_dir` after `os.replace`. POSIX rename
  is atomic at the inode level but the directory entry update is
  journalled separately — without the parent-dir fsync, a power
  loss between rename and the next directory sync can leave the
  directory entry pointing at the OLD inode after fsck.
* `_safe_save_json` refuses to save through a symlinked target.
  Pre-fix, a symlinked `_LIBRARY_FILE` pointing at `/etc/passwd`
  would let the backup-read step copy the link target into a
  user-readable `.bak`. Belt-and-braces with the existing agent-side
  `_check_agent_write_path` symlink walk.
* New `_check_agent_read_dir` rejects symlinked folder args on
  `bulk-import-folder` and `create-collection` endpoints —
  `Path.is_dir` follows symlinks, so a pre-placed symlink could
  let an agent caller scan `/etc` etc.

### Operational hygiene

* `_sweep_orphan_tmp_files` collects leftover `.tmp` / `.migrating`
  / `.restoring` files in `_DATA_DIR` from SIGKILL'd / OOM-killed
  previous runs. Called from `main()` only when the data-dir lock
  was acquired AND only for files older than 1 h, so legitimate
  in-flight writes are never collected.
* `_backup_filename_patterns` returns `(base, base + ".*")` so
  collision-bumped `.bak.<ts>.<N>` files (slow-burn disk fill on
  rapid Ctrl+S in the same wall-second) are pruned alongside the
  base.
* Lockfile creation uses `O_EXCL` first so a contention failure
  can clean up only the lockfile we just created — no race-removing
  another process's lockfile.
* `_restore_from_backup` staging tmp switched from deterministic
  `<target>.restoring` to `tempfile.mkstemp` so concurrent UI +
  agent restores can't truncate each other mid-copy.
* `_load_dna_original` now size-capped via `_safe_file_size_check`
  (matching the 50 MB write cap).
* `_sync_active_collection_plasmids` + `_sync_active_parts_bin_parts`
  switched from shallow `dict(e)` to `_typed_clone` (invariant #17
  requires deep on both read AND save sides).

### Concurrency

* `_settings_flush_worker` wrapped in `try/finally` so an
  unforeseen exception (e.g., a non-JSON-serialisable value
  sneaking past `_validate_settings`) cannot wedge
  `_settings_flush_running = True` forever, silently disabling all
  subsequent setting saves. Broadened except envelope catches the
  unexpected case + logs.
* `SPLICECRAFT_SKIP_SETTINGS_FLUSH=1` test bypass mirrors the
  existing `_skip_*` flag pattern (deterministic disk state in
  tests without a trailing daemon thread).
* `_h_set_entry_vector` wrapped in `_agent_save_or_500` (8th
  endpoint); pre-fix, a disk failure here silently returned 200 OK.
* `_h_replace_sequence._apply` catches `NoMatches` / `AttributeError`
  from screen unmount during the big-rebuild apply window.
* `_AgentRequestHandler._read_body` catches socket `OSError` on
  broken connections (cleaner 400 than the dispatch wrapper's
  generic 500).
* `PlasmidsaurusAlignModal._show` adds `is_mounted` guard before
  `self.dismiss(result)` (mirror of the export modals' pattern).
* `_blocks_undo: bool = True` added to `PrimerDesignScreen`,
  `PartsBinModal`, `FeatureLibraryScreen` so Ctrl+Z under those
  screens can't pop the canvas undo stack mid-save.
* Three `@work(group="blast_run")` decorators (HMMscan / BLAST run
  / BLAST build) split into distinct groups so a build no longer
  cancels an in-flight search via shared-group `exclusive=True`.

### Attack surface

* `_h_diff_plasmid` pre-caps both seqs at `_PAIRWISE_MAX_LEN`
  before `_find_circular_alignment_offset` doubles the target — a
  50 MB library entry used to allocate 100 MB before
  `_pairwise_align`'s own cap kicked in.
* Export endpoints (`export-genbank` / `export-gff` / `export-fasta`)
  enforce extension whitelists via `_check_export_extension`.
  Pre-fix an agent could write `~/.bashrc` as GenBank text.
* `_sanitize_path` refuses `~user` syntax (bare `~` for the running
  user is still fine) — pre-fix a user-enumeration oracle via
  agent-side `_h_load_file`'s 404 vs 400 distinction.
* `splicecraft_cli.py` caps both the agent response body (50 MB,
  symmetric with server cap) and the token file (1 KB) at read time.

### Performance

* `_repopulate_plasmids` no longer calls `_load_library()` twice
  per filter keystroke — the caller already loaded into
  `lib_entries`; the redundant second call was a full `_typed_clone`
  of the cached library (hundreds of ms on a 1000-row library with
  `gb_text` blobs).
* Two seq-panel O(N) feature scans (the Enter key handler and
  `_seq_lane_clicked`'s bp-fallback branch) migrated to
  `pm._smallest_enclosing_feature(bp)`. Sweep #4 introduced the
  helper but missed these callers.

### Observability

* `_notify_save_failure` (the central choke point through which
  `_bg_notify_save_failure` and 30+ direct save sites route on
  failure) now emits a structured `save.failed` event with `target`,
  `exc_type`, and `exc_msg` — every disk-full / RO-mount / EACCES is
  now AI-parseable from log dumps.
* `_apply_record` emits `record.loaded` at every canvas swap (rec,
  bp, n_features, topology, clear_undo) so post-load events
  (restriction scan, sidebar populate, overlay paint) correlate
  against a single boundary.
* `_log_event(event, *, _stacklevel: int = 2, **fields)` —
  decorators `@_action_log` and `@_timed` now pass `_stacklevel=3`
  so the logger's `funcName:lineno` prefix lands on the wrapped
  action method, not on the wrapper closure. Restores invariant
  #43's documented contract.
* `lock.acquired` / `lock.contended` / `lock.stale` events route
  the lockfile path through `_scrub_path` so a shared log doesn't
  leak `/home/<user>/`.
* `SPLICECRAFT_DEBUG=1` env var bumps `_log` to DEBUG level —
  surfaces network-retry events and other diagnostic-only signals
  that normally stay below INFO.

### Deferred to sweep #6

Cross-thread cache-reassignment races on
`_parts_bin_collections_cache` / `_grammars_cache` /
`_entry_vectors_cache` / etc.; stale-collection guard on
`_index_usage_worker` (primer-usage scan landing in the wrong
collection's index after a switch); `MultiAlignPickerModal._on_picked`
UI-thread GenBank parse. All three require structural refactors with
dedicated test scaffolding that sweep #5's scope didn't budget.

---

## [0.8.8] — 2026-05-15 — dep bumps · Python 3.13 in CI · primer3 error logging

### Dependency floors bumped to latest

Test suite re-verified against every bumped version (2,436 tests
passing, ~5 min on 8 cores). Pins tightened from `>=` to the floor
we tested at so end-user `pipx install splicecraft` pulls the same
minimum we shipped against.

| Package | Old floor | New floor | Notes |
| --- | --- | --- | --- |
| `textual` | 8.2.5 | **8.2.6** | text-selection UX patch; no API changes |
| `pyhmmer` | 0.12 | **0.12.1** | `Profile.transition_scores` removed (we didn't use it); `Sequence.L`, `HMM.emit_sequence`, `Profile.emit_sequence` added |
| `platformdirs` | 4.9 | **4.9.6** | patch-stream |
| `pytest` | 9.0 | **9.0.3** | patch-stream |
| `pytest-asyncio` | 1.3 | **1.3.0** | unchanged effective floor |
| `pytest-xdist` | 3.8 | **3.8.0** | unchanged effective floor |
| `hypothesis` | 6.152 | **6.152.7** | shrinker / explain polish |
| `build` (dev) | unpinned | **1.5.0** | drops Python 3.9 (we already required 3.10+) |
| `twine` (dev) | unpinned | **6.2.0** | first explicit floor |

No breaking changes affecting any SpliceCraft call site. Verified
via `python -m build && twine check dist/*` end-to-end.

### Python 3.13 added to CI matrix

`.github/workflows/test.yml` and `pyproject.toml` classifiers extended
to include Python **3.13** alongside 3.10 / 3.11 / 3.12. Verified that
none of the Python 3.13 stdlib removals (`imp`, `crypt`, `imghdr`,
`distutils`, `telnetlib`, etc.) are used in SpliceCraft or its test
harness.

### Edge-case + error-logging audit (CLAUDE.md known pitfall #1)

Four `except Exception:` blocks around primer3 calls (`_mut_tm`,
`_mut_hairpin_dg`, `_mut_homodimer_dg`, and the bulk-import `_calc_tm`
fallback) were silently swallowing exceptions. Per the convention that
bare `except Exception` always pairs with `_log.exception`, each now
emits a diagnostic log line before falling back to the GC approximation
(or returning 0.0 for the secondary-structure helpers). A wave of
degenerate-sequence primers will now show up as a diagnosable bundle
entry instead of silent mis-Tm on every primer.

### Adversarial audit sweep #4 (CLAUDE.md invariant #44)

Six-surface parallel audit (exception handling, attack surface,
concurrency, data safety, performance, observability) consolidated
150+ raw findings into the patches below. All 2,436 tests still pass.

**Privacy invariants restored** — `seq.chunk_dump` no longer routes
raw DNA bases through `_log.info`; `seq.hover_copy` logs `text_len`
not the DNA letter under cursor; `_format_ui_snapshot._kv_block`
scrubs settings values through `_scrub_path` (so `hmm_db_path` etc.
don't leak the username when a raw `.md` snapshot is shared without
bundling); stale clipboard-helper docstring corrected.

**Atomic backup writes** — new `_atomic_write_bytes` byte-mode
counterpart to `_atomic_write_text`. Legacy `.bak`, timestamped
`.bak.<ts>` rotation, and daily-snapshot copies all route through
it; a mid-write crash can no longer truncate the recovery files that
the four-layer safety net depends on. Collision protectors on the
rotating-backup + lost-entries spill paths so two saves in the same
wall-second don't silently overwrite each other.

**Agent-API save contract uniform** — new `_LIVE_APP_REF` +
`_agent_save_or_500` + `_bg_notify_save_failure` helpers. 7 agent
write endpoints (`delete-from-library`, `create-collection`,
`delete-collection`, `rename-collection`, `set-active-collection`,
`bulk-import-folder`, `set-plasmid-status`) now return explicit
`500 {"error": "save failed for X: ..."}` AND notify the UI user
on disk failure (was: opaque generic 500 with the cache desynced
from disk). `set-active-collection` rolls back the active pointer
when the library save fails. 4 daemon-thread save sites
(`_drain_collection_sync_loop`, `_settings_flush_worker`,
`_sync_active_parts_bin_parts`, delete-bin re-seed) now route
through `_bg_notify_save_failure`.

**Stale-canvas guards extended** — `_h_transfer_annotations` now
captures `_record_load_counter` at handler entry and returns `409`
on concurrent canvas swap (mirrors `_h_replace_sequence`).
`ConstructorModal._save_to_library_worker` wraps
`_clone_assembly_into_entry_vector` in try/except (silent worker
death is gone). `_persist_assembly` splits the library + parts-bin
saves into per-call try blocks so partial commits surface a
`library saved as X but parts-bin write failed` toast instead of a
misleading "Save failed".

**Attack surface tightening** — `_check_agent_write_path` walks the
FULL ancestor chain via `resolve()` divergence + per-segment
`is_symlink()` check (was: immediate parent only); `_h_hmmscan`
routes `hmm_path` through `_safe_file_size_check` with a 2 GB cap
(was just `exists()` — `/dev/zero` would DoS via `pyhmmer.HMMFile`);
`_backup_info` / `_restore_from_backup` / `_safe_load_json` `.bak`
fallback now apply the 1 GB cap symmetrically (recovery paths
used to bypass the cap the main load enforces).

**Performance** — new `_smallest_enclosing_feature(bp)` helper uses
the existing `_feats_starts_sorted` bisect index + wrap second pass;
replaces the O(N) `enumerate(self._feats)` scan in `_feat_at` /
`_feat_at_linear` (UI hang on 1000+ feature WGS contigs). Settings
load/save/set swapped from `deepcopy` to `_typed_clone` (pure win
on every persistable-toggle keystroke). Startup banner reuses
cached `_RUNTIME_PLATFORM` instead of re-shelling `platform.platform()`.

**Observability** — 6 user-facing actions decorated with
`@_action_log` (`app.save.trigger`, `app.library.add`,
`app.feature.add`, `app.diff_plasmid.trigger`,
`app.export.commercialsaas`, `app.whats_new.show`); 3 heavy ops
decorated with `@_timed` (`op.blast_search`, `op.hmmscan`,
`op.annotation_transfer`); `action_undo` / `action_redo` wrappers
emit structured `undo.trigger` / `undo.refused` / `redo.trigger` /
`redo.refused` (were unstructured `_log.info`); lock + drain
lifecycle now emits `lock.acquired` / `lock.contended` /
`lock.stale` / `lock.released` + `shutdown.drain.ok` /
`shutdown.drain.timeout`; `app.click_debug_toggle` renamed to
`app.click_debug.toggle` to match the `<area>.<verb>` convention.

### Pyright config

Added `[tool.pyright]` to `pyproject.toml`:

```toml
[tool.pyright]
include = ["splicecraft.py", "splicecraft_cli.py"]
exclude = ["tests/**", "build/**", "dist/**", ...]
```

Tests duck-type heavily on Textual's `App.push_screen()` return
(typed as `Screen[object]`) and the BioPython `Position |
ExactPosition` stubs — the resulting hundreds of diagnostics
drowned out genuine errors on the application surface. Real test
breakage is still caught by `pytest -n auto -q` which already runs
against the same files.

---

## [0.8.7] — 2026-05-15 — argparse migration · pyright sweep #2 · comment hygiene

### CLI (issue #11, Psy-Fer)

* `main()`, `splicecraft logs`, and `splicecraft update` now parse
  arguments via `argparse` instead of manual `sys.argv` scanning.
  Same flag surface (every existing flag works in any position),
  same error wording (`unknown argument …`, `--out requires a path
  argument`), and the agent-API contract (`--agent-api`,
  `--agent-api-port`, `SPLICECRAFT_AGENT_API` env) is preserved
  verbatim.
* New `_SubcommandParser` / `_CliExit` scaffolding converts parser
  errors into int return codes so `_run_logs_subcommand` /
  `_run_update_subcommand` keep their historical "returns an exit
  code, never sys.exit" shape.
* Small UX improvement: flag-after-positional now works — e.g.
  `splicecraft L09137 -V` prints the version instead of erroring
  with "takes at most one positional argument".

### Pyright sweep #2

* New `_seq_len(record)` helper — guards `len(record.seq)` against
  BioPython's `Seq | MutableSeq | None` typing. Applied at every
  call site where pyright was flagging implicit None propagation.
* `_coerce_int(value, *, name)` return shape changed from
  `tuple[int | None, str | None]` to `int | str`. Callers narrow
  via `isinstance(result, str)` — no separate `assert value is not
  None` needed at every callsite. All 22 callsites migrated.
* Three `action_*` overrides renamed to avoid Textual's
  `reportIncompatibleMethodOverride` flag:
  - `HistoryViewerModal.action_dismiss` → `action_dismiss_history`
  - `MultiAlignPickerModal.action_toggle` → `action_toggle_selection`
  - `LoadPartSourceModal.action_toggle` → `action_toggle_selection`
  Bindings updated to match. `DomesticatorModal._design` attribute
  renamed to `_design_result` (the button-handler method `_design`
  was unchanged).
* ~30 narrow `# type: ignore[...]` annotations added where pyright
  couldn't follow attribute access on third-party types (Textual
  `App` / `Screen`, BioPython `Location.start`, primer3 kwargs).
  All changes are typing-system only — no runtime behavior change.

### Comment hygiene

Six stale comments fixed across `splicecraft.py` and tests:

* Two line-number refs (`"line 2569"`, `"line 916"`) replaced with
  function-name refs (`_scan_restriction_sites`, etc.) — line
  numbers rot; function names are stable.
* `LoadPartSourceModal._update_status_line` docstring referenced
  the pre-rename `action_toggle`.
* `test_domesticator.py:4296` mentioned the pre-rename `_design`
  attribute.
* `tests/conftest.py` module docstring listed three JSON files but
  the actual `_DATA_FILES` list has twelve.
* `release.py` usage example bumped from `./release.py 0.4.0` to a
  current-style example.

---

## [0.8.6] — 2026-05-14 — Polish: flake fix · Pyright sweep · docs

Cleanup release. No new features; four small categories of fixes.

### Test stability

* `test_unmount_cancels_pending_debounce` (test_smoke.py) was flaking
  ~5% of full-suite runs under xdist — the assertion fired before the
  `Input.Changed` message could dispatch the debounce timer. Added
  `await pilot.pause()` between the value mutation and the timer
  check so the test passes deterministically regardless of parallel
  load.

### Pyright tech debt

Knocked down the persistent module-level errors that have been
bleeding into every diagnostic stream:

* `_bulk_import_folder`: `progress_cb` annotation switched from the
  builtin `callable` to `_Callable` (the actual type).
* `Style.from_rich_style = classmethod(...)` monkey-patch: explicit
  `# type: ignore[assignment]` since Pyright can't model dynamic
  attribute assignment on third-party classes.
* `PlasmidMap._draw` / `_draw_linear_map` use `getattr(record, "name",
  None)` on the post-`render`-guard record so Pyright can't see a
  spurious `None` access.
* `_pairwise_align` reads `first.score` via `getattr` (the attribute
  is stable BioPython API but missing from Pyright's stubs).
* `_echo_click_modifiers` calls on `self.app` (PlasmidMap /
  FeatureSidebar / SequencePanel) routed through `getattr` — Pyright
  was complaining about attribute access on `App[Unknown]` for a
  method that only exists on the `PlasmidApp` subclass.
* `_do_save` / `_discard_changes` on `LibraryPanel._btn_back` same
  fix.
* `PlasmidApp._preload_record` annotated `"object | None"` so test
  scaffolding can assign a `SeqRecord` to it without a type error.

These are all typing-system limitations, not behavior changes. The
remaining splicecraft.py errors are BioPython stub gaps (Position
arithmetic in CompoundLocation) or test-file Screen-attr access —
not actionable in the main module.

### GitHub issues

* **#4 closed** — the `[ v = linear ]` discoverability hint on the
  circular view shipped in v0.7.8.1 alongside Koeng101's open-issue
  sweep. The issue was still open; reading the code confirms the
  fix is already in place.

### Documentation

* `README.md`:
  - **Cloning** section now mentions **Gibson assembly** as a
    Constructor tab and describes the RC-orientation hint.
  - **Agent API** section enumerates the ~60 endpoints across
    Records / Files / Library / Parts / Design / Alignment /
    History / Codon tables / Search / Data safety / Settings /
    Utility — bringing the doc in sync with the 0.8.x growth.
  - **Key bindings** table: `F1`–`F4` focus modes, `F5` restore
    panels, `F6` / `Ctrl+H` history viewer, `Alt+D` UI snapshot,
    `Alt+Shift+D` hover-debug. The pre-fix `Alt+D` description
    was stale (it moved from hover-debug to UI-snapshot in 0.7.x).
  - **Menus** table updated: Settings menu present; Enzymes
    custom-enzyme entry; History menu tab; Constructor tab
    breakdown (Traditional + Gibson + GB / MoClo).
  - **Data files** table: parts_bin_collections, entry_vectors,
    dna_originals, logs, ui_snapshots, snapshots/lost_entries,
    pre-update backups.

### Release checklist

* `RELEASE_CHECKLIST.md` de-versioned (was hard-coded to "1.0.0.0
  release checklist") so the file is reusable across releases. The
  per-terminal matrix, agent-API smoke list, and documentation-freeze
  steps all generalise; only the literal version strings changed.

### Tests

Full suite: 2436 passed, 5 skipped (451 s on 8 cores).

---

## [0.8.5] — 2026-05-14 — Plasmidsaurus agent endpoints + diff-plasmid circular

Cleans up the last deferred item from 0.8.4 — the Plasmidsaurus
alignment flow now has an agent-API surface — plus a related fix
to `diff-plasmid` that the 0.8.1 alignment work missed.

### `diff-plasmid` runs circular rotation

Pre-fix the endpoint passed query and target straight into
`_pairwise_align` without the seed-kmer rotation the UI path
adopted in 0.8.1 (GH #16). For a circular target whose origin
didn't match the query's, the C-loop paid hundreds of gap
penalties to slide the smaller offset back into register. The
fix mirrors the UI path:

* Auto-detect `circular` from the target's topology annotation.
* Probe a unique-kmer seed via `_find_circular_alignment_offset`.
* Rotate the target before alignment when an offset is found.
* Return `rotation_offset` so agents can map matches back to the
  target's original coords.

`circular` can be passed explicitly (`true`/`false`) to override
the auto-detect — useful when the source GenBank doesn't carry a
topology stamp.

### Plasmidsaurus zip alignment (2 new endpoints)

* **`list-plasmidsaurus-members`** (read; cap-protected by
  `_PLASMIDSAURUS_ZIP_MAX_BYTES` = 500 MB). Body: `{path}`.
  Returns `{members: [{name, size}], count, path}`.

* **`align-plasmidsaurus-zip`** (read). Body: `{path, member,
  target_id? | target_name?, mode? = "global", circular?}`.
  Runs the same extract → parse → rotate → align pipeline the
  UI's `_align_worker` uses, returns the full `_pairwise_align`
  result plus `rotation_offset` + `query_name` so the agent can
  label matches.

Symlinks, oversized zips, oversized members, and bad zip
signatures all bounce at the boundary (the helpers'
`_safe_file_size_check` + `_is_safe_zip_member_name` + zip-lib's
own signature check). The `_PAIRWISE_MAX_LEN` cap on each side is
surfaced as 413 before the alignment kicks off so the error is
specific.

### Tests

`tests/test_agent_api.py::TestPlasmidsaurusEndpoints` adds 10
tests covering list-members happy / sad paths (missing path, bad
zip, non-gbk filtering) and align happy / sad paths (self-vs-
self, target-by-name resolution, 404 / 422 / 400 error shapes).
`TestDiffPlasmidHandler` got three new tests for the circular
rotation behaviour. Full suite: 2436 passed, 5 skipped (462 s on
8 cores).

---

## [0.8.4] — 2026-05-14 — Agent-API parity + collections async + screen resume

Closes the 0.8.3 "deferred items" list: 19 new agent endpoints
bringing the side-door surface to UI parity, three hardening
fixes on existing endpoints, async collections-save in the
LibraryPanel, a BLAST stale-collection guard, and `on_screen_resume`
refresh hooks on FeatureLibraryScreen / PartsBinModal /
PrimerDesignScreen.

### New agent-API endpoints (19)

* **Parts bin CRUD** — `list-parts` (filterable by grammar / level /
  position; compact rows), `get-part` (full entry incl. `gb_text`),
  `delete-part` (write), `classify-part` (read; runs
  `_classify_part_from_plasmid` against a candidate sequence).
* **Codon tables** — `add-codon-table` (write; Kazusa fetch by
  taxid OR raw `{codon: count}` dict — 64-codon cap, IUPAC
  validation), `delete-codon-table` (write; built-ins refused).
* **Design + simulation** — `simulate-gibson` (read; dry-run),
  `gibson-assemble` (write; simulate + save), `design-mutagenesis`
  (read; SOE-PCR primers from a `W140F`-style mutation string),
  `design-gb-part` (read; Golden Braid / MoClo domestication
  primers), `design-primers` (read; generic Primer3 detection +
  RE-cloning).
* **Data safety** — `list-backups` (read; per-label, the four
  recovery tiers), `restore-backup` (write; verifies the
  source_path belongs to the label's backup set before applying),
  `list-pre-update-snapshots` (read), `restore-pre-update-snapshot`
  (write; sacred four checks enforced before `os.replace`).
* **Utility** — `get-history` (read; returns the parsed
  `_CommercialSaaSHistoryNode` tree as nested JSON),
  `check-primer-duplicates` (read; flags shared-sequence groups),
  `capture-snapshot` (write; same content as Alt+D, returns path).

All write endpoints carry `write=True` (token-gated). Input
validation:
* Sequence caps: 1 Mbp on classifier, 30 kbp on mutagenesis CDS,
  `_PAIRWISE_MAX_LEN` on primer-design template.
* Grammar lookup goes through `_all_grammars()` (built-ins +
  user-defined).
* Backup `source_path` parameter is verified against the live
  `_list_recoverable_backups` output — agents can't read or write
  arbitrary files through the restore path.
* Snapshot id rejected at the wire boundary against
  `_PRE_UPDATE_NAME_RE` before reaching the underlying restorer.

### Existing endpoint hardening

* `_h_search_library` caps the `query` parameter at 200 chars.
* `_h_export_genbank` / `_h_export_gff` / `_h_export_fasta` now
  run `_check_agent_write_path` — refuses to write through a
  symlink at the destination OR a parent-dir symlink (TOCTOU
  defense). Parent dir must exist (no auto-mkdir for arbitrary
  paths).
* `_h_set_setting` got `write=True` in 0.8.3; coverage assertion
  added.

### Collections save → async pattern

`LibraryPanel`'s collection rename / delete / new flows
(splicecraft.py:12814/12862/12934) used to call `_save_collections`
synchronously — a 100+ MB collections.json froze the UI 5–10 s on
every click. New `_save_collections_async` helper updates the
in-memory cache + invalidates dependent caches (BLAST, primer-usage)
synchronously and dispatches the disk write to
`_collections_save_to_disk`
(`@work(thread=True, exclusive=True, group="collections_save")`).
Errors surface via `_notify_save_failure` on the worker side.

### BLAST stale-collection guard

`_BLAST_CACHE_GENERATION` counter bumps on every
`_blast_clear_cache()` (collection mutation paths fire this).
`BlastModal._do_build` captures the generation at entry; the
`_build_done` callback compares and surfaces "Index discarded —
collections changed during the build. Click Index again to
rebuild" instead of displaying an index tied to the old
collection set.

### Screen resume hooks

`FeatureLibraryScreen.on_screen_resume`,
`PartsBinModal.on_screen_resume`, and
`PrimerDesignScreen.on_screen_resume` now re-fetch their backing
list when the screen comes back to focus — so agent mutations
underneath (`delete-part`, `update-primer`, etc.) are reflected
without close+reopen. `FeatureLibraryScreen` skips the reload
when there are pending edits so unsaved work isn't silently
discarded.

### Tests

Targeted suite: 264 passed (agent + collections + BLAST). Full
suite: 2422 passed, 5 skipped (328 s on 8 cores). One initial
failure (`test_edit_replaces_entry_and_marks_dirty`) flagged that
`FeatureLibraryScreen.on_screen_resume` was eagerly reloading
in-flight edits; fixed by gating the reload on `_dirty_indices`.

### What's not in this release

* Agent endpoints for the Plasmidsaurus zip alignment flow (would
  need a worker pattern + result-streaming, deferred).
* Per-endpoint integration tests beyond the sanity passes above.

---

## [0.8.3] — 2026-05-14 — Audit sweep: consistency, hardening, observability

Mostly-mechanical follow-up sweep driven by four parallel audits
(atomic persistence, event-logger coverage, agent-API completeness,
stale-state across UI transitions). Twelve fixes landed; gap items
are tracked for a future release.

### Security + correctness

* **Agent-API `set-setting` now requires the bearer token.** The
  `@_agent_endpoint("set-setting")` decoration was missing
  `write=True`, so the token gate was skipped — any local process on
  the loopback (when `--agent-api` is on) could mutate `settings.json`
  without the token. Allowlist + validators bounded the damage but
  the contract was violated. Regression guard in
  `test_agent_api.py::test_write_flag_is_correct` now asserts
  `set-setting` carries `write=True`.

* **Agent-API `delete-from-library` now clears the canvas when the
  loaded record is the deleted entry.** Pre-fix the agent path left
  the canvas pointing at the now-deleted entry; a subsequent Ctrl+S
  would re-create the row from the stale in-memory record. Mirrors
  the manual delete path's cleanup.

* **Constructor `_save_to_library_worker` captures
  `_record_load_counter` at dispatch.** When the user navigates the
  canvas mid-assembly, the save still completes (the assembly is
  library-bound, not canvas-bound) but the `reveal_entry_id` scroll
  is skipped — the panel repopulates without yanking the user's
  cursor away. Matches the Gibson worker's pattern (invariant #28).

### Persistence consistency

* **`LibraryPanel.add_entry` now uses the sync-cache + async-disk
  pattern** the delete path adopted in 0.7.15.1. The `_save_library`
  was synchronous on every add; a 100+ MB library froze the UI for
  5–8 s per Save. New `_add_save_to_disk`
  (`@work(thread=True, exclusive=True, group="library_add_save")`)
  writes off-thread; `_notify_save_failure` via `call_from_thread`
  surfaces disk errors.

* **Eight `@work(thread=True)` decorators got `exclusive=True,
  group=…` kwargs**: `OpenFileModal._do_load` (`file_open_load`),
  `BlastModal._do_build` (`blast_run`),
  `PartsBinModal._load_parts_bulk_worker` and `._load_part_worker`
  (both `parts_bin_load`),
  `SpeciesPickerModal._do_search` (`codon_taxid_search`),
  `SpeciesPickerModal._do_fetch` (`codon_kazusa_fetch`),
  `PlasmidApp._check_for_updates_worker` (`pypi_update_check`),
  `PlasmidApp._seed_default_library` (`seed_library`). The
  parts-bin pair is the most consequential — a click+bulk-click race
  could otherwise leave the in-memory cache reflecting the loser's
  snapshot.

* **`notify(f"Save failed: {exc}")` → `_notify_save_failure(...)`**
  at six callsites (feature colors at 25860, custom grammars at
  31067 + 31600, parts-bin edit at 33360 + delete at 34174, feature
  library at 55350). Consistent labeling + log routing.

* **Wrapped bare `_save_*` callsites** in `_codon_tables_load`'s K12
  seed (log-only — no app context) and `_codon_tables_save` from
  SpeciesPickerModal delete (`_notify_save_failure`). Pre-fix a
  disk-full would surface as a Textual crash dialog.

* **`_load_feature_colors` / `_save_feature_colors` now use
  `_typed_clone`** instead of shallow `dict(mapping)`, aligning
  with the rest of invariant #17. Functionally safe today (values
  are `str`) but breaks the pattern silently if a future schema
  bump adds a nested value.

### Observability

* **Event-logger coverage** extended to four previously-unlogged
  surfaces: `gibson.save.ok` / `gibson.save.failed`,
  `alignment.registered`, `alignment.cleared`,
  `history.viewer.open`, `agent.write.ok` / `agent.write.failed`.
  Bug-report archives now carry forensic trails for these flows.

### Performance

* **`LibraryPanel._repopulate` eliminated triple `_typed_clone`
  per Enter.** Pre-fix: `_apply_panel_width` →
  `_compute_name_col_width` → `_load_library() + _load_collections()`,
  then `_repopulate_plasmids` repeated both. Now: load each once at
  the top of `_repopulate` and thread the results down through the
  per-view methods.

* **`_parse_fasta_single` runs `_safe_file_size_check`** before
  parsing. The Domesticator's FASTA picker pre-fix bypassed the
  symlink + size guard; a multi-GB FASTA piped in would OOM the
  worker. Matches `OpenFileModal._do_load`'s protected path.

### Documentation

* **CLAUDE.md invariant #23** updated: `_SAFE_LOAD_JSON_MAX_BYTES`
  is 1 GB (not 50 MB — that's the separate `_BULK_IMPORT_MAX_BYTES`
  cap on the agent-API `load-file` endpoint).

### GitHub issues

* **#9, #13, #15, #16 closed** after a user's bug-report sweep
  in 0.8.1.
* **#17 (whitespace → backslash in feature names)** has its
  defensive override regression-tested via
  `tests/test_commercialsaas_io.py::TestGH17LabelOverride` (4 new
  tests). Awaiting a user's retest on v0.8.2 before close.

### Tests

`tests/test_commercialsaas_io.py` grew by 4 tests
(`TestGH17LabelOverride`); `tests/test_agent_api.py` got the
`set-setting` write-flag guard; `tests/test_domesticator.py` updated
to match the new FASTA size-check error path; `tests/test_smoke.py`
self-isolates `_compute_name_col_width_caps_at_ceiling`. Full
suite: 2422 passed, 5 skipped (518 s on 8 cores).

### Audit findings deferred to future releases

Recorded in audit reports; not addressed here:

* 12 agent-API endpoints missing (Gibson, mutagenesis, GB primer
  design, generic primers, Plasmidsaurus zip alignment, parts-bin
  CRUD, codon-table add/delete, history viewer, restore-backup,
  pre-update snapshots, primer-dup check, UI snapshot capture).
* Several sync `_save_collections` UI callsites (rename / delete /
  edit) — large collections still freeze briefly on commit.
* `BlastModal._do_build` lacks a stale-collection guard.
* Open screens (`FeatureLibraryScreen`, `PartsBinModal`,
  `PrimerDesignScreen`, `BlastModal`) don't re-fetch on
  `on_screen_resume` — agent mutations underneath aren't reflected
  until the screen is dismissed + reopened.

---

## [0.8.2] — 2026-05-14 — Gibson assembly hardening

Six fixes against the new Gibson-assembly pane (introduced in this
working tree, never shipped) caught by a pre-release audit pass before
the feature went live.

* **`_on_save` converted to a `@work` worker.** The save handler used
  to call `_record_to_gb_text` + `_load_library` + `_save_library`
  synchronously on the UI thread; a 50 kb Gibson product would freeze
  the modal for 200–500 ms. New `_gibson_save_worker`
  (`@work(thread=True, exclusive=True, group="gibson_save")`)
  snapshots lane + product on the UI thread, dispatches the heavy
  serialisation + disk write off-thread, and routes failures through
  `_notify_save_failure` via `call_from_thread` — matching the
  Traditional / Constructor save paths and obeying the
  worker-pattern convention in CLAUDE.md invariant #42.

* **Stale-record guard (invariant #28).** Worker captures
  `_record_load_counter` at dispatch; if the canvas moves to a
  different plasmid between Simulate and Save, the entry is still
  saved (lane fragments are self-contained, not pinned to the
  canvas) but its `source` field is tagged
  `constructor:gibson:stale-canvas` for diagnostic clarity.

* **RC-orientation hint at failed junctions.** When forward-orientation
  overlap detection fails at a junction, the simulator now probes
  `_rc(b_seq)` and `_rc(a_seq)` at a 10 bp threshold and surfaces a
  targeted "did you mean to flip 'Fx'?" hint in both the
  `overlaps[i]["rc_hint"]` payload and the user-facing error. Common
  failure mode for PCR products whose primer-pair orientation got
  inverted at the bench; silently failing with "no homology" hid
  the actual problem.

* **Wrap-feature shift refactor.** Old shift loop reasoned about the
  product wrap from `ms <=> me` ordering, which is ambiguous when
  modulo collapses both ends to the same value. New logic decides
  product topology from `span` (linear length, invariant under
  shift), eliminating the `else` ambiguity. Aligns the simulator's
  wrap math with the `_feat_len` semantics every other wrap path
  in SpliceCraft uses.

* **Wrap-pair sentinel tagging + product re-merge.**
  `GibsonAssemblyPane._record_features` now tags both halves of a
  source-plasmid wrap feature with `_wrap_pair` / `_wrap_role` /
  `_wrap_total` markers. The simulator's shift loop detects pair
  adjacency at the product wrap and re-merges into a single wrap
  feature when conditions fire (defensive — Gibson chemistry's
  homology-arm trim makes the merge unreachable today, but the
  scaffold is in place for future wrap-preserving assembly modes).
  Sentinel fields are always stripped before features leave the
  simulator.

* **Negative-offset skip (was clamp).** Features that fall before the
  product start (pathological middle-fragment exhaustion path) are
  now skipped instead of silently clamped to `start=0`. Clamping
  silently shifted biological coordinates; skipping is honest
  about the lost annotation.

### Tests

`tests/test_gibson.py` grew by 9 tests in a new `TestGibsonHardening`
class:

* `test_rc_hint_when_second_fragment_flipped` + the upstream-flipped
  variant + the no-hint-on-real-failure negative case
* `test_wrap_sentinels_stripped_from_output` (no `_wrap_*` keys leak)
* `test_wrap_pair_halves_both_survive_when_split_in_product`
* `test_wrap_pair_remains_split_when_halves_separated`
* `test_wrap_pair_head_inside_leading_overlap_filtered`
* `test_record_features_marks_wrap_pair`
* `test_save_dispatches_worker` (B1 regression — patches the worker
  and asserts dispatch + Save-button disable-on-click)

Full suite: 2418 passed, 5 skipped (310 s on 8 cores).

---

## [0.8.1] — 2026-05-14 — a user issue sweep: F5 + alignment offset + custom enzyme list

Four threads, all driven by a user's open GH issues:

* **GH #15 — F5 muscle-memory restoration.** F5 was reassigned from
  "restore all panels" to "show construction history" in 0.7.11.0;
  a user reported that the new binding kept showing "No construction
  history recorded" instead of returning him to the split-window
  layout. Reverted: F5 → `focus_panel_all` (the F1-F4 inverse);
  history moves to F6 + Ctrl+H + the History menu tab. The
  "F5 = restore" hint baked into the focus-mode notify strings now
  matches reality again.

* **GH #16 — Circular alignment offset.** Plasmidsaurus reads + the
  GenBank reference both start at arbitrary origins on a circular
  plasmid, but the pairwise align was naively pairing bp 1 of each
  sequence — producing huge mismatch / gap counts that disagreed
  visibly with the equivalent alignment in another editor. The
  align worker now finds a unique seed kmer in the query, locates
  it in the target, and rotates the target so the seeds register
  before running the global align. Synthetic test case: a 700-bp-
  rotated read aligned at 66% identity / 526 gaps pre-fix vs 100% /
  0 gaps post-fix. The target record's features are rotated by the
  same offset so the AlignmentScreen's feature lane lines up with
  the alignment columns.

* **GH #13 — Custom enzyme list.** New `Enzymes → Edit custom enzyme
  list…` menu entry opens a modal where the user types comma- or
  newline-separated enzyme names. Save commits the parsed CSV to
  `restr_custom_enzymes` (settings.json) and toggles
  `restr_use_custom_list`; when active, the restriction overlay
  shows ONLY those enzymes, with the `unique_only` and
  `min_recognition_len` filters bypassed (the user has hand-picked
  the set, so a multi-cutter or 4-cutter shouldn't be hidden).
  Unknown names are silently dropped with a yellow count summary —
  a typo or HF-variant rename doesn't strand the rest of the list.
  MVP single-list design; multi-named lists can land in a future
  release if users start asking for them.

* **GH #9 verification.** The intron-aware translation fix shipped
  in v0.7.9.0 is still working — `_exons` stamping in
  `PlasmidMap._parse`, splice-aware `_cds_aa_list`, and
  `_spliced_idx_to_genomic_bp` are all intact. Posted on GH asking
  a user to confirm so we can close.

### Added: `_find_circular_alignment_offset` + `_rotate_seq_record`

Two new helpers in the alignment path. `_find_circular_alignment_offset`
walks the query in even-spaced strides, tries each kmer as a seed
against a doubled target (so wrap-spanning seeds resolve cleanly), and
returns the FIRST unique-hit seed's offset. Low-complexity seeds
(<4 distinct bases) skipped so homopolymer runs don't dominate.
`_rotate_seq_record` builds a new SeqRecord whose sequence + features
are rotated so a chosen position becomes the new origin; features
that straddle the new origin emit as a `CompoundLocation`.

### Tests

- 13 new regression tests:
  * 6 for `_find_circular_alignment_offset` + `_pairwise_align`
    behaviour at the rotation boundary
  * 4 for `_rotate_seq_record` (zero offset, simple shift, metadata
    preservation, wrap-aware feature handling)
  * 8 for the custom-enzyme allow-list filter (min-len override,
    unique-only override, unknown-name drop, empty-list semantics)
- F5 / F6 binding swap reflected in the existing
  `test_app_has_history_and_restore_bindings` assertion.

---

## [0.8.0] — 2026-05-14 — Async save sweep + GB chain hardening + .dna label override

Five threads: every remaining sync `_save_library` / `_save_primers` on
a hot UI path moved to a `@work` worker (collection switch, delete
plasmid, primer status cycle, Traditional cloning Save Fwd/Rev,
Domesticator Save Primers); the Constructor's L2→L3 iteration now has
regression coverage; the Constructor auto-clears the lane and refreshes
the palette after a successful save so the next iteration stages
without manual reset; a yellow hint cues the user to verify the bound
backbone matches the new level after a source-level radio switch; and
the `.dna` import path pins each feature label to the raw 0x0A XML
`name` attribute as a defensive override against upstream parser
whitespace mangling (GH #17).

### Fixed: five more UI freezes on multi-hundred-MB libraries

Same pattern as the 0.7.15.1 rename fix — sync in-memory cache update
+ UI refresh, then dispatch the slow disk write to a
`@work(exclusive=True)` worker. On a 156 MB `plasmid_library.json` +
mirrored collection, each of these used to block the UI for 5-15 s on
a button click or keypress; they're now effectively instant.

- **Collection switch** (`LibraryPanel._collection_switch_save_to_disk`):
  picking a different collection in the side panel updates the cache
  + repopulates the table sync, then writes the new library off-thread.
  Skips the active-collection mirror entirely since the plasmids
  literally came from the collection we just activated — mirroring
  back is a no-op data-wise but used to cost another 156 MB write.
- **Delete plasmid** (`LibraryPanel._delete_save_to_disk`): completes
  the half-fix from earlier where `async_sync=True` only deferred the
  collection mirror — the main library write is now async too. The
  parts-bin cascade (removing bin rows that mirror the deleted
  library entry) also goes off-thread now.
- **Primer status cycle** (`PrimerDesignScreen._primer_status_save_to_disk`):
  Shift+S on a primer-library row cycles Designed → Ordered → Validated.
  Sync save was 5-15 s per keypress on a 10k+ primer library; the
  exclusive group means rapid keypresses cancel earlier writes.
- **Traditional cloning save** (`TraditionalCloningPane._trad_save_to_disk`):
  Save Forward / Save Reverse buttons. Same async pattern.
- **Domesticator primer save** (`DomesticationScreen._dom_primers_save_to_disk`):
  the "Save N primers to library" button after a domestication run.

### Added: L2 → L3 chain regression coverage

The Constructor's MOD-source radio (`source_level=2`) is a catch-all
for level ≥ 2 sources — `_level_matches_tab(N, 2) = True` for any
N ≥ 2 means an L3 plasmid surfaces in the MOD palette and a saved L3
product gets tagged as MOD. The biology works (Alpha ↔ Omega
alternation handles the cycle position; the enzyme auto-detect
fallback in `_assembly_fragment_from_source` finds the right cutter
regardless of stored level) but had no test guard before:

- `TestCloneAssemblyIntoEntryVector.test_l2_to_l3_assembly_uses_primary_enzyme`
  — runs the full L0 → L1 → L2 → L3 chain end-to-end and asserts the
  L3 product carries content from both parent L2 MODs.
- `TestPersistedAssemblyMetadata.test_persist_mod_to_next_stores_level_3`
  — drives `_persist_assembly` directly with `source_level=2` and
  verifies the parts-bin entry gets `level=3`, `type="MOD"`, and the
  right overhang fallback when the digest probe can't release a
  clean L3 fragment.

### Added: Constructor auto-clears the lane after save

`_on_constructor_save_success` now wipes the lane for the matching
grammar and refreshes the palette + validation. Pre-fix the user had
to click "Clear Lane" or switch radios before staging the next
iteration; now the constructor is immediately ready for the next
build. Best-effort — wrapped in try/except so a mid-dismissal modal
doesn't trip on a missing widget.

### Added: backbone rebind hint at source-level switch

The GB cycle alternates vector families (Alpha for Esp3I-dropout
destinations, Omega for BsaI-dropout destinations) every level. A
backbone bound at L0 → TU has the wrong dropout enzyme for TU → MOD,
and vice versa. We don't auto-clear the binding because the user
might legitimately pick a custom vector that breaks the convention,
but the level-radio handler now fires a yellow notify when stepping
up to remind the user to verify the binding fits the new cycle.
Stepping down doesn't trigger (the bound vector was already valid for
the lower level).

### Hardened: `.dna` feature labels pin to raw 0x0A XML

`_augment_dna_record_from_packets` now extracts the `name` attribute
from each `<Feature>` element in the 0x0A packet alongside the colour
extraction, and overrides `feat.qualifiers["label"]` after BioPython's
parse. Whatever the upstream parser does with whitespace, the
displayed label now matches the source XML byte-for-byte (after only
stripping NUL / CR / LF, which would break a single-row sidebar
render). Defensive — a user reported feature names with spaces
appearing with backslashes after import (GH #17); we couldn't
reproduce it with synthetic or real fixtures, but the override
ensures whatever the XML actually carries is what the user sees.

### Tests

- 2 new tests for the L2 → L3 chain (above).
- All 788 tests across collections / domesticator / primers /
  traditional cloning / data safety / commercial-format I/O continue
  to pass after the async-save migrations.

---

## [0.7.15.1] — 2026-05-13 — Async rename + display-name preservation + markup hygiene

Three threads: rename now writes off-thread so the UI doesn't freeze
on multi-hundred-MB libraries; saved plasmid / part / TU / MOD names
preserve spaces, `+`, and other printable symbols (id stays sanitised
for GenBank LOCUS validity, but the user-facing `name` field carries
the typed string verbatim); NamePlasmidModal's live-dup-check status
line and the rename Label now `rich.markup.escape` every user-
controlled string so a saved entry like `TU [draft]` can't break the
markup parser.

### Fixed: rename no longer freezes the UI

- `_rename_library_entry` updates the in-memory `_library_cache`
  synchronously (panel + title bar refresh instantly), then
  dispatches the actual disk write to a `@work(exclusive=True,
  group="rename_save")` worker. With a 156 MB plasmid_library.json
  + 160 MB collections.json mirror, the sync save was burning
  ~600 MB of disk I/O (including `.bak` rotation) on every rename
  — 5-15 s of frozen UI. The async path keeps the rename feel
  instant; the disk catches up in the background.
- Exclusive group on the worker means rapid back-to-back renames
  cancel the in-flight write; the second worker's `entries`
  already includes both renames (cache updated sync between
  mutations), so the cumulative state still lands on disk.

### Fixed: spaces and `+` survive in saved display names

- `_persist_assembly` (Constructor TU / MOD save) gained a
  `display_name` parameter; both `lib_entry["name"]` and
  `bin_entry["name"]` use it. SeqRecord `.id` / `.name` stay
  sanitised so the GenBank LOCUS line is valid, but the library /
  parts-bin display name carries the user's typed string verbatim.
  History XML's parent-label also uses the display name.
- `LibraryPanel.add_entry` (Ctrl+Shift+A) reads
  `record._tui_display_name` if set (re-saving an already-loaded
  entry no longer downgrades "DEMO 32 + Test" to the sanitised
  LOCUS form).
- `LoadPartSourceModal._resolve_match_to_record` stashes the
  library entry's `name` on the picked record as
  `_tui_display_name`. The Load Part worker (single + bulk) reads
  it so parts-bin entries inherit the user-typed name instead of
  the sanitised LOCUS.
- Existing path / control-char sanitisation in
  `_sanitize_plasmid_name` is untouched — `/`, `\`, NUL, and C0
  control chars are still stripped before any name reaches the
  persist layer.

### Added: title bar + map header show the typed display name on reload

- New `PlasmidApp._record_display_name(record)` helper reads
  `_tui_display_name` (stashed on every library-load path) with a
  fallback to `record.name` for unsaved records.
- Three callsites updated: plasmid map circular header (`_draw`),
  linear flag header (`_draw_linear_flag`), and window title in
  `_mark_dirty` / `_mark_clean`. Reload "DEMO 32 + Test" from the
  library and every visible header reads it back exactly as
  typed — the underscored LOCUS form lives on the on-disk file
  only.
- `_rename_library_entry` also updates the loaded record's
  `_tui_display_name` so the title bar reflects the rename
  immediately.

### Hardened: Rich markup injection in NamePlasmidModal + RenamePlasmidModal

- `NamePlasmidModal._refresh_dup_state` now `rich.markup.escape`s
  every user-controlled string (existing entry names, soft-hit
  list, the cleaned-input preview) before interpolating into the
  `Static(markup=True)` status line. Without this, a library
  entry called `TU [draft]` would render `[draft]` as a malformed
  Rich-markup tag.
- `RenamePlasmidModal` escapes `current_name` before passing it
  to the "Current name:" Label. Same hygiene that the History
  viewer (invariant #11) already follows.
- New test `test_markup_chars_in_existing_name_dont_break_status`
  guards.

### Added: live dup-check is more sensitive

- Three severity tiers replace the prior exact-only check:
  * **Exact** case-folded name OR sanitised-id match → bold red
    `✗ DUPLICATE` + Save disabled.
  * **Substring** match in either direction (typed name is a
    substring of an existing entry, or vice versa, and not an
    exact match) → yellow `⚠ similar to: ...` (up to 3) + Save
    enabled. Catches "DEMO 32" while you're typing "DEMO 32 V2"
    without blocking the legit distinct name.
  * **Available** → bold green `✓ Name available`.
- Cleaning-hint preview ("will save as: X") shows as the user
  types, replacing the prior 2-press confirmation cycle.
- Reference table below the input lists every library entry in
  the active collection (natural-sorted; dim placeholder when
  empty) so the user can scan for collisions at a glance.

### Tests

- 5 new tests for `PlasmidApp._record_display_name` (precedence:
  `_tui_display_name` > `record.name` > `record.id` > `"?"`;
  whitespace-only stash falls through).
- 4 new tests for `NamePlasmidModal` (existing library listed,
  empty-library placeholder, substring soft warning, markup chars
  don't break status).

---

## [0.7.15.0] — 2026-05-12 — Multi-bin parts + GB classifier rewrite + naming-modal duplicate guard

Five threads land in this release: multi-bin parts storage (mirrors the
plasmid Collections architecture), a multi-select Load Part picker
(bulk-classify TUs in one shot), a classifier rewrite that fixes
DEMO-25-in-Alpha-2 + MoClo TUs in any acceptor (try BOTH digest
fragments + drop enzyme-parity inference + per-acceptor stuffer-pair
matching), `gb_text` storage on L1+ parts so the Constructor can chain
them into MODs (with a library-fallback for existing parts-bin entries
saved before this version), and a NamePlasmidModal that lists existing
library entries + refuses duplicate names in real time.

### Added: parts-bin collections (multi-bin storage)

- New `parts_bin_collections.json` mirrors the plasmid
  `collections.json` architecture: each bin is a named snapshot with
  ``{name, description, parts, saved}``. Active-bin pointer in
  `settings.json` (`active_parts_bin`).
- New `PartsBinPickerModal` opens before the parts bin proper: list
  bins with name / #parts / description / saved date, plus
  **New / Rename / Duplicate / Delete / Open** buttons. Refuses to
  delete the last remaining bin (notify rather than dismiss).
- `_ensure_default_parts_bin` migration runs in `App.compose()` —
  wraps any pre-existing `parts_bin.json` contents into a "Main Parts
  Bin" wrapper on first launch; idempotent on subsequent launches.
- `_save_parts_bin` mirrors into the active bin's `parts` list via
  the new `_sync_active_parts_bin_parts` helper (same sacred-contract
  as `_save_library`'s collection mirror — invariant #10).
- Constructor scope = active bin only (mirrors the plasmid
  Library / Collections architecture so bins are project-isolated).

### Added: multi-select Load Part picker

- `LoadPartSourceModal` now has a Sel-checkbox column; **space** or
  **click** toggles the cursor row. Renamed the action button to
  **Load Selected**.
- Dismiss payload changed from a single `SeqRecord` to
  `list[SeqRecord]`; the Open file… path wraps its single record in
  a 1-item list for uniform downstream handling.
- New `_load_parts_bulk_worker` classifies every toggled plasmid in
  one batch, accumulates the resulting parts, and writes them to the
  active bin in ONE `_save_parts_bin` call. Per-record failures
  (linear topology, parse error, unclassifiable overhangs) skip with
  per-row diagnostics; the batch always proceeds. Single summary
  toast on completion.
- Empty-selection on Load Selected is refused with a notify (no more
  silent no-op dismiss).

### Fixed: TU/MOD classifier rewrite — covers both Golden Braid conventions

- `_classify_part_from_plasmid` now iterates **both** digest fragments
  instead of `_pick_insert_fragment`'s single guess. Library entries
  without `rep_origin` / antibiotic-resistance annotations no longer
  fall through to the wrong half when the insert outgrew the carrier
  (the DEMO 26 family in a user's DemoColl collection: 3250 bp body with
  the correct GGAG/GTCA overhangs but a 1850 bp backbone with the
  mirrored GTCA/GGAG — pre-fix, the backbone got picked and matched
  nothing).
- **Dropped the enzyme-parity-based MOD vs TU distinction.** Overhang
  shape alone can't tell L1 from L2 across both Golden Braid
  conventions — the pDGB1 / GB 2.0 convention used in real labs has
  BsaI at L0 and Esp3I at L1, opposite from splicecraft's earlier
  assumption (Esp3I = primary = L0). Any TU-boundary or per-acceptor
  match now returns `level=1`; users tag L2 MODs manually via Parts
  Bin → Edit when needed.
- New `_grammar_acceptor_tu_pairs(grammar_id, enzyme)` helper digests
  each configured entry vector and extracts its stuffer's overhang
  pair. The classifier's third-pass check matches against these
  pairs so a TU assembled into Alpha2 / Omega1 / Omega2 (with
  non-canonical boundary overhangs) classifies as
  `TU ({role})`. Cached per `(grammar_id, enzyme)` and invalidated
  by `_save_entry_vectors`.
- Verified live on DemoColl: all 7 DEMO 25-31 plasmids now classify
  correctly with the right Alpha role surfaced.

### Fixed: Constructor assembly from Load-Part-saved TUs (MOD-from-TU chaining)

- `_load_part_worker` + `_load_parts_bulk_worker` now stash `gb_text`
  on the parts-bin entry when `level >= 1`. The Constructor's
  `_assembly_fragment_from_source` needs the full plasmid gb_text to
  re-digest TUs at the level-up enzyme for chaining into MODs.
  Pre-fix, parts-bin entries only carried the released body
  sequence — enough for L0 chaining but not for L1 → L2 cycles.
- `_assembly_fragment_from_source` library fallback: when a
  parts-bin entry has no inline gb_text, cross-reference the library
  by `id` OR `name` to recover it. Parts-bin entries saved before
  this version auto-fix on next Constructor use without re-Load.
- Verified live on DemoColl: all six possible DEMO 26-31 × DEMO 25 → Omega1
  MOD assemblies now succeed (each 10,409 bp or 10,730 bp depending
  on insert variant).

### Added: NamePlasmidModal — duplicate guard + reference list

- Reference DataTable below the Input lists every plasmid in the
  active collection (natural-sorted; dim italic placeholder when the
  collection is empty).
- Live duplicate-name detection on `Input.Changed`: case-folded
  match against existing display names AND against the sanitised
  id space (catches `DEMO 32` vs `DEMO/32` both → `DEMO_32`).
- Save button disabled while a duplicate is detected; red status
  line names the existing entry. Cleaning hint preview as the user
  types ("will save as: X") replaces the old 2-press confirmation
  cycle.
- `_try_submit` re-validates on Enter so a programmatic Enter
  bypassing the disabled button is still refused.
- Logs a warning at modal open if the library already contains
  case-fold duplicate names — surfaces pre-existing data-integrity
  issues via the diagnostic bundle.

### Hardened

- `_pick_insert_fragment` / `_pick_backbone_fragment` log a warning
  when falling back to size-based pick AND no fragment has any
  backbone-marker features. Surfaces the "wrong fragment because no
  `rep_origin` annotation" failure mode in the diagnostic bundle —
  relevant for Traditional cloning paths.
- `PartsBinPickerModal._open` defensively filters the bin's `parts`
  field through `isinstance` before re-seeding `parts_bin.json` —
  a hand-edited `parts_bin_collections.json` with non-list `parts`
  no longer corrupts the live bin.
- `_grammar_acceptor_tu_pairs` exception handling promoted from
  debug to warning — a misconfigured EV (missing gb_text, parse
  failure) is now surfaced in the diagnostic bundle instead of
  silently failing the classification.
- `_alignments_generation` counter (alignment overlay): bumps on
  `_clear_alignments` even when the band is already empty, so
  in-flight workers stop registering after Alt+Shift+A.
- `_register_alignment` refuses degenerate input (empty
  `aligned_q` / `aligned_t`).

### Tests

- 17 new tests for `tests/test_parts_bins.py` (round-trip + deepcopy
  hygiene, active-bin pointer, migration edge cases, mirror sync).
- 4 tests for per-acceptor TU classification
  (`TestClassifyPartFromPlasmidPerAcceptor`).
- 4 tests for MoClo classifier paths
  (`TestClassifyPartFromPlasmidMoClo`).
- 3 tests for `_assembly_fragment_from_source` library fallback
  (`TestAssemblyFragmentFromSourceGbTextFallback`).
- 5 new tests for `NamePlasmidModal` (existing-library listed,
  empty-library placeholder, duplicate-name detection, duplicate-id
  collision, Enter-on-duplicate refused).
- `PartsBinPickerModal` registered in
  `tests/test_modal_boundaries.py::_MODAL_CASES`; fits in 160 × 48.
- `NamePlasmidModal` CSS bumped 70 × auto → 80 × 32; still fits.

**Contributors:** a user Mozza (issue: DEMO-25-in-Alpha-2 misclassification,
DemoColl collection diagnostic data).

---

## [0.7.14.1] — 2026-05-12 — CHANGELOG backfill + release.py gate

Five releases (0.7.11.0 through 0.7.14.0) shipped without
`CHANGELOG.md` entries; the What's New modal users saw on upgrade
still showed 0.7.10.x at the top of the brief list. Backfilled every
missing entry from the matching feature commit, then gated
`release.py` on a `## [<new_version>]` heading so the gap can't
recur silently.

### Fixed: missing CHANGELOG entries for 0.7.11.0 → 0.7.14.0

- All five releases now have full entries in the same voice as the
  existing 0.7.10.x sections (intro paragraph + categorised
  bullets). Users upgrading to this version (or any prior 0.7.1x
  release) will see the actual change list when they open
  `File → What's New…`, instead of the stale 0.7.10.x top entries.

### Hardened: release.py gates on CHANGELOG entry

- New `_ensure_changelog_entry(version)` check runs before the
  version bump and tag check in `release.py`. Aborts the release
  with a friendly message if the target version doesn't have a
  `## [<version>]` heading in `CHANGELOG.md`.
- Prevents the silent five-release drift from recurring. Trying to
  release `X.Y.Z` without a CHANGELOG entry now fails fast before
  the test suite even runs, so the writer notices and fixes the
  brief before the version is bumped.

---

## [0.7.14.0] — 2026-05-12 — Linear-map alignment overlay

Stack sequencing reads / library diffs as a band of coloured bars below
the rev-feature lanes on the linear plasmid map. Blue match · red
mismatch · gray gap, with the same 3-colour scheme switching from bars
to query base letters once zoom exceeds 1 col/bp. IGV-style greedy
first-fit packing so short reads share rows; click a read lane to drill
into the full AlignmentScreen viewer.

### Added: stacked alignment overlay below the linear-map rev features

- New band paints each registered alignment as a single row. Bar mode
  at <1 col/bp uses solid `█` blocks (blue match, red mismatch) and
  dithered `░` for gaps; letter mode at ≥1 col/bp renders the query
  base at each target column in the same 3-colour palette so per-base
  divergence is visible without leaving the map.
- IGV-style greedy first-fit lane packing — alignments sort by target
  start ascending, length descending, and each one slots into the
  first lane where its column extent doesn't overlap an already-placed
  read. Short alignments pile into the same row; the lane count grows
  only when there's no fitting row.
- Strand arrowhead `▶` at the right tip of each bar; read name drawn
  in dim white to the left if there's room.
- Force-linear when alignments are present: the first registration
  against a circular plasmid pins `_map_mode` to "linear" and
  `action_toggle_map_view` refuses to flip back until the band is
  cleared (Alt+Shift+A), with an explanatory toast.

### Added: Alt+A multi-target alignment picker

- New `MultiAlignPickerModal` — multi-select library plasmids (space
  toggles the cursor row's checkbox column) to align against the
  currently-loaded record. Filters the current plasmid out so you
  can't accidentally self-align. Capped at 20 targets per batch.
- `_multi_align_worker` runs the picks sequentially in a non-exclusive
  worker group. Unlike `_diff_align_worker`'s `exclusive=True`, a
  second Alt+A doesn't cancel the first — both batches contribute to
  the overlay band.
- **Alt+Shift+A** clears every registered alignment with the count
  surfaced in a toast. Help modal lists both keybinds under Cloning +
  analysis.

### Changed: alignment entry points register on the overlay instead of pushing AlignmentScreen

- `PlasmidsaurusAlignModal`'s worker and `_diff_align_worker` (the
  "Compare against library plasmid" path) now append to
  `app._alignments` and refresh the map rather than auto-pushing the
  full-screen viewer. AlignmentScreen stays reachable via a click on
  the read lane, so detail review is one click away — but the default
  after each alignment is the in-context overlay row, which is what
  users actually want for comparing against features + restriction
  sites in the same view.

### Hardened: clear-vs-worker race + degenerate-result rejection

- `_alignments_generation` counter bumps on every `_clear_alignments`
  call (even when the band is already empty). All three worker
  callbacks (`_multi_align_worker._apply` / `_summary`,
  `_diff_align_worker._show`,
  `PlasmidsaurusAlignModal._align_worker._show`) capture the counter
  at entry and refuse to register if it advanced — so hitting
  Alt+Shift+A mid-batch doesn't leave the user with "cleared"
  alignments partially reappearing as later workers land.
- `_register_alignment` refuses degenerate input (empty `aligned_q`
  or `aligned_t`); without this a corrupted result would surface as a
  phantom zero-width row in the lane stack.
- Lane click drill-in guards against missing `target_record` or empty
  `result` before pushing AlignmentScreen — the viewer's body
  dereferences `target_record.seq`, so a malformed entry would crash
  the push.
- `MultiAlignPickerModal._ok` refuses to dismiss with an empty
  selection — surfaces a notify nudging the user to space-toggle a
  row.

### Tests

- 28 unit tests for `_alignment_to_target_segments` +
  `_alignment_to_target_letters` covering match / mismatch / gap
  classification, target-resolution coordinate math (target gaps
  consume no target column), case-insensitive matching, and
  segmenter↔letters consistency across 7 parametrized inputs.
- 4 pilot-driven lifecycle tests asserting the clear-generation
  contract, that empty-band clear still bumps, and that
  `_register_alignment` rejects degenerate input.
- `MultiAlignPickerModal` registered in
  `tests/test_modal_boundaries.py::_MODAL_CASES`; fits in 160 × 48.

---

## [0.7.13.1] — 2026-05-12 — UI safety + honesty sweep: 18 fixes from a misleading-display audit

Audited the codebase for UI features that mislead the user — silent
failures, lying success notifications, wrong-coordinate displays, stale
state, and contract violations. Eighteen fixes across three severity
tiers.

### Fixed: HIGH severity (scientifically wrong or data-loss)

- **HMMscan "id%" column was `-log10(evalue)`, not identity.**
  Biologists read "50.0" in an id% column as 50 % identity; it was
  actually a score transform. Now computes real identity from the
  best domain alignment; score-only hits render "—" rather than fake
  a percentage.
- **AnnotationTransferModal displayed 0-based half-open coords under
  GenBank-style "Target start" / "Target end" headers.** Every other
  coord display in the app is 1-based inclusive; this modal silently
  disagreed by one.
- **`action_add_to_library` / library rename / 9 other `_save_*`
  callsites fired green "Saved" toasts regardless of write outcome.**
  `add_entry` now returns `bool` and all paths route success
  notifications through `_notify_save_failure` (the existing helper
  that re-raises and notifies on disk-full / RO mount / permission
  denied) instead of green-lighting writes that didn't happen.
- **8 agent-API write endpoints bypassed the documented
  `_agent_dirty_guard` contract** (`delete-from-library`, create /
  delete / rename collection, `set-active-collection`,
  `bulk-import-folder`, `set-plasmid-status`, `set-entry-vector`).
  Without the guard, an agent could mutate persisted state while the
  user has unsaved record edits, leaving the on-disk library
  inconsistent with what the user sees.

### Fixed: MEDIUM severity

- **PlasmidsaurusAlign Cancel didn't stop the worker pushing
  AlignmentScreen on completion.** PairwiseAligner's C-loop is
  uncancellable, so a clicked Cancel left the worker mid-compute;
  when it finished, it happily painted an alignment screen the user
  had dismissed. Cooperative cancel flag added.
- **Trad cloning + diff_align stale-record drops left "Simulating…" /
  "Aligning…" placeholders hanging forever.** Workers that captured
  `_record_load_counter` and detected staleness silently exited; the
  modal's status string never updated, so the user assumed the
  operation had hung. Now notify "Cancelled — active plasmid
  changed".
- **BLAST modal showed previous Program / Source results until the
  next Run.** Stale cache wasn't invalidated when the modal reopened.
- **Restriction-scan worker swallowed exceptions silently.** A scan
  failure produced empty overlays with no toast — the user assumed
  the plasmid had no sites. Now surfaces a notify.
- **PrimerDuplicatesModal said "X entries share" where X was the
  to-be-removed count.** Off by one per group; the entry that wins
  the dedupe wasn't part of "X".
- **`_feat_span_label` produced 0-based output while every callsite
  expected 1-based.** FeatureSearchModal and trad cloning span
  columns silently disagreed with the sidebar / tooltip by one
  position.
- **LibraryPanel didn't refresh after agent-API library mutations.**
  Agent-driven add / delete / rename happened on disk but the
  in-process panel never reloaded.

### Fixed: LOW severity (polish + consistency)

- EditSeq / ORFFinder / AnnotationTransfer apply paths now check
  `_record_load_counter` — guards against agent-driven plasmid swap
  while a modal is open.
- `_h_save` returns `{"error": "<reason>"}` from a new
  `_last_save_error` attribute so agents can distinguish disk-full
  from "no source path" without parsing the user-facing toast.
- Truncation ellipsis on primer seq, BLAST subject / collection, plus
  a `S+1..0..E` wrap-feature indicator in FeatureSidebar.
- Primer delete count reports actual entries removed, not requested.
- `_pairwise_align` grew `ungapped_identity_pct`; AlignmentScreen
  summary shows both flavours to disambiguate gap-inflated global
  alignments (a 200 bp insert vs 5 kb backbone reads as ~4 %
  gap-inclusive even when the aligned region is 100 % matched).

---

## [0.7.13.0] — 2026-05-11 — Biology audit: enzyme catalog + `codon_start` + wrap-cut highlight

a user Mozza (issue #14) led a deep biology audit that surfaced
24 cleavage-tuple errors in the enzyme catalog, a `/codon_start`
qualifier ignored everywhere except GFF3 export, and several
wrap-feature edge cases that flattened to whole-plasmid spans.

### Fixed: enzyme catalog drift vs REBASE

- ~24 enzyme cleavage tuples corrected against BioPython / REBASE.
- **BsbI** and **BspLU11III** removed (no commercial supplier / not a
  real enzyme).
- **BtsImutI** renamed to **BtsIMutI** (canonical REBASE
  capitalisation).
- Recognition sites corrected for **BstXI**, **AccI**, **BaeI**.
- Four new regression-test classes lock the catalog: existence,
  recognition, cleavage tuple, and HF / v2 isoschizomer parent
  agreement.

### Fixed: GenBank `/codon_start` qualifier silently ignored

- `_translate_cds`, `_cds_aa_list`, `_paint_cds_aa`, the AA-click
  handler, and Ctrl+C protein copy all assumed `codon_start=1`. Any
  NCBI-fetched fragment with `codon_start=2` or `3` was frame-shifted
  by 1–2 bp past the leading partial codon — protein sequences
  silently wrong on every operation that wasn't GFF3 export.
- All five paths now honour the qualifier.

### Fixed: wrap-CDS rendering + Type IIS wrap-cut classification

- `_resite_highlight_dict`: Type IIS cuts that wrap the origin no
  longer drag `hi_start` across the plasmid. Wrap-encoded as
  `hi_end < hi_start`, with a wrap-aware renderer and per-strand cut
  classification.
- Mutagenize wrap-CDS loader: routed through `_feat_bounds` so
  `CompoundLocation` head-first `join()` ordering no longer flattens
  the wrap to whole-plasmid.
- `_design_detection_primers`: `% total` gating prevents a primer
  3'-ending at `bp total - 1` from being encoded as a wrap
  `CompoundLocation`.
- `_rebuild_record_with_edit`: insertion at bp 0 or bp `total`
  preserves the wrap-feature canonical shape (head / tail anchor
  invariants survive origin-edge inserts).
- `_prefill_from_feature`: wrap-aware via `_feat_bounds`;
  wrap-feature qualifiers no longer drop silently when capturing
  through AddFeatureModal.

### Changed: GFF3 split-feature ordering + mutagenize alt-start warning

- GFF3 split-feature rows now in 5'→3' biological order (was
  insertion order, which surprised downstream tools that assume
  monotonic ascending coords).
- Mutagenize modal: explicit warning when the target feature starts
  with GTG or TTG. The AATG fusion overhang silently substitutes ATG;
  users designing primers against alt-start ORFs were ending up with
  ATG-replaced inserts and didn't realise.

**Contributors:** a user Mozza (issue #14).

---

## [0.7.12.0] — 2026-05-11 — Robustness sweep #3: worker conversions + primer dedupe modal

22-finding audit closed. The headline change is a fanout of synchronous
heavy operations to background workers — exports, primer design,
mutagenize, trad cloning, constructor, multi-FASTA import. Worker-shaped
now also = stale-record cancellable now, extending sacred invariant
#28 from canvas-mutating workers to modal / screen workers.

### Changed: heavy operations now run off the UI thread

- **3 export modals** (GenBank / GFF / FASTA) → `@work`-decorated with
  `is_mounted` dismiss guards.
- **PrimerDesignScreen**: 4 handlers fan out via a shared
  `_design_worker`.
- **MutagenizeModal**: `_optimize` + `_design` workers.
- **TraditionalCloningPane**: full off-thread via
  `_trad_simulate_worker`; `_build_*_fragment` refactored to return
  `(frag, err_msg)` tuples so the worker can surface failures cleanly.
  UI thread pre-captures `_collect_simulate_inputs` to avoid touching
  widgets from a thread.
- **ConstructorModal**: `_save_to_library_worker` for the 5–15 s
  persist (deep multi-step assemblies were freezing the UI).
- **OpenFileModal**: `_fasta_collection_worker` for multi-FASTA
  import.
- **Agent-API `_h_replace_sequence`**: rebuild runs off-thread against
  a deepcopy snapshot via a new `source_record=` param on
  `_rebuild_record_with_edit`; `_apply` guarded by `entry_counter`.

All new workers capture `_record_load_counter` at entry and drop
results if the canvas reloaded mid-flight — extends invariant #28 from
canvas-mutating workers to modal/screen workers.

### Added: PrimerDuplicatesModal — two-pass primer DB cleanup

- Runs at splash dismiss when the legacy primer DB carries duplicates
  (common after `.dna` imports).
- Two passes: sequence-collisions (existing sacred dedupe policy) AND
  name-collisions (longest-sequence wins). Defaults to KEEP (focus +
  Escape both choose Keep) so a stray Enter during splash dismiss
  can't accidentally delete data.
- `_skip_primer_dedupe_check` test flag matches the existing
  `_skip_seed` / `_skip_update_check` / `_skip_snapshot` pattern.

### Changed: primer dedup UX in PrimerDesignScreen

- Save-time warning now names the colliding entry: "matches
  `P-amp-1-F`, saved 2026-04-15".
- Design-time results pane shows a yellow "⚠ Already in primer
  library — Save will be refused" hint so users see the collision
  before they get to the naming step.

### Hardened

- `_snapshot_data_files` iterates all 10 `_USER_DATA_FILE_ATTRS`
  (was 4).
- `_restore_from_backup` preserves higher-than-current
  `_schema_version` so a v2 backup restored on v1 doesn't demote
  the on-disk version.
- OpenFileModal `lstat` + `S_ISLNK` rejects symlinks at the
  large-file confirm step.
- `_augment_dna_record_from_packets` wrap-aware via `_feat_bounds`.
- `_record_to_gff3` per-part strand for mixed-strand compound joins.
- `_save_settings` deepcopy on read AND save (closes a
  cache-poisoning hole, see invariant #17).
- `_blocks_undo` annotation on Constructor / Domesticator /
  Mutagenize / PrimerDuplicates modals.
- 3 unwrapped `_save_library` callsites routed through
  `_notify_save_failure`.
- `FetchModal._do_fetch` got `exclusive=True, group="ncbi_fetch"` to
  prevent racing fetches on rapid clicks.
- `_load_part_worker` `is_mounted` check.
- Trademark scrub closed 5 verbatim regressions.

---

## [0.7.11.0] — 2026-05-11 — History viewer + Constructor history wiring

New top-bar **History** tab + fullscreen `HistoryScreen` for the loaded
plasmid's construction lineage. `ConstructorModal` now attaches
`history_xml` to every saved entry, with parents inheriting their
nested subtree so L0 → TU → MOD lineage chains correctly through
multi-step builds (matches the TraditionalCloningPane pattern).

### Added: construction-history viewer

- New `History` menu tab + fullscreen `HistoryScreen` for the loaded
  plasmid.
- Bound to **Ctrl+H** and **F5**; the previous F5 binding
  (`focus_panel_all`) moved to **F6**.

### Changed: ConstructorModal persists assembly history

- `_persist_assembly` attaches `history_xml` to the library entry on
  every save.
- Parent records inherit their nested subtree so L0 → TU → MOD
  multi-step lineage chains correctly (matches the
  TraditionalCloningPane pattern).

### Hardened: history viewer + CLAUDE.md trim

- Iterative tree build with a node-count cap (no recursion-limit
  ceiling on deep histories).
- `rich.markup.escape` on every XML-controlled string (name,
  operation, manipulation, enzyme, parents) so a hostile `.dna`
  import can't inject styling into the viewer.
- Title / label / list truncation with `+N more` overflow indicators
  when the lineage is wider than the viewport.
- CLAUDE.md trimmed from 41 k → 32 k chars (items #36–41 condensed to
  operational summaries; full rationale lives in git).

---

## [0.7.10.1] — 2026-05-11 — `.dna` import recovers colours, primers, and feeds the primer library

The 0.7.10.0 release shipped the `.dna` augmentation path that recovers
per-feature colours and primer information BioPython's commercial-SaaS-
format parser silently drops, but two follow-up issues surfaced once it
landed in real use: bulk-folder imports never reached the primer library,
and legacy duplicate sequences accumulated in `primers.json` without a
cleanup path.

### Fixed: bulk-folder `.dna` imports now seed the primer library

- `_bulk_import_folder` (used by **New Collection → Bulk import from
  folder…** and any other folder-walk import) called `load_genbank` on
  every file — which DID run the augment helper and stash
  `_dna_primer_entries` on each SeqRecord — but the rec was discarded
  after being converted to a library entry, so the primer entries
  never reached `primers.json`. The user saw imported plasmids in the
  library but no primers in the Primers tab.
- Now `_bulk_import_folder` accumulates `_dna_primer_entries` across
  the batch and merges them into `primers.json` at the end of the
  walk. Dedupe by sequence (case-insensitive) so re-importing the
  same folder doesn't pile up duplicates, and cross-file dedupe so a
  M13 fwd/rev appearing in every plasmid of a 5-plasmid pUC-derived
  collection only lands once.
- Save failures are logged but don't abort the import — the library
  entries themselves are still built and the caller persists them;
  the primer DB sync is a side-effect convenience.

### Fixed: pre-stamped `primer_seq` qualifier no longer skips the DB append

- `_augment_dna_record_from_packets` early-`continue`d when a
  `primer_bind` feature already carried a `primer_seq` qualifier.
  That skipped both the sequence-derivation AND the primer-DB entry
  append — so any `.dna` file round-tripped through splicecraft (or
  exported from ApE / any tool that stamps `primer_seq`) silently
  lost its primers from the imported DB.
- The audit caught it: of 6 `.dna` fixtures, AB303066 (a splicecraft
  round-tripped file) reported `0/2` primer entries queued while the
  5 FFE fixtures reported `2/2`. Fixed by restructuring the
  primer_bind loop: when `primer_seq` is pre-stamped, use it verbatim
  (preserves any 5' flap longer than the bound region — deriving
  from the bound region would drop the flap); when absent, derive
  from the bound region. Either way, queue the DB entry.

### Fixed: `tm=None` no longer crashes the primer library table

- The `_refresh_library_table` row builder formatted Tm as
  `f"{p.get('tm', 0):.1f}°C"`, which crashed with
  `unsupported format string passed to NoneType.__format__` if any
  primer carried `tm=None` (legacy hand-edited entries, imports from
  before this release). Now non-numeric Tm renders as `—` instead.
- Also: every `.dna`-imported primer now gets a computed Tm at
  augment time (`primer3-py` if available, 2+4 rule fallback) — same
  shape as designed primers, no more `None` to defend against.

### Fixed: legacy duplicate primers in `primers.json` finally clean up

- The 0.7.10.0 dedupe paths (`_apply_record`, `_bulk_import_folder`)
  only filtered NEW additions — they didn't remove duplicates that
  already existed in `primers.json` from earlier sessions (manual
  JSON edits, pre-dedupe imports, etc.). The user accumulated "many
  copies of the same primer with identical sequence" over time
  without any way to clean them up short of editing the JSON.
- Now `_save_primers` itself dedupes by sequence (case-insensitive)
  on every write. First-by-position wins so callers that prepend MRU
  at index 0 keep their newest copy. Sacred policy now enforced
  end-to-end: **one entry per unique sequence** across every save
  path. Existing duplicates collapse on the next save (any import,
  design, status cycle, rename, or delete triggers cleanup).
- Defensive: entries without a usable `sequence` (string-typed and
  non-empty) are kept verbatim — losing them silently would be
  worse than leaving the user a one-off oddity to investigate.

### New: `PlasmidMap._parse` honours `ApEinfo_*color` qualifiers

- Pre-fix, every feature got a deterministic-but-unrelated colour
  from `_FEATURE_PALETTE` rotation regardless of what the source
  file said. Now the parse path reads `ApEinfo_fwdcolor`,
  `ApEinfo_revcolor`, or `color` qualifiers first (validated as
  CSS-hex shape) and falls back to the palette only when none is
  present. Helps `.gb` files from ApE and Geneious too, not just
  `.dna` imports.

### Tests

- **`test_commercialsaas_io.py`** — 13 new tests in
  `TestDnaImportAugmentation` / `TestAugmentHelperUnit` /
  `TestColorQualifierReadInPlasmidMap` pin every fix above:
  per-feature colour recovery from real FFE fixtures, primer_seq
  derivation from bound region, RC for reverse-strand primers,
  primer DB stash, palette overridden by qualifier, pre-stamped
  `primer_seq` still appending DB entry, flap-preservation when a
  longer `primer_seq` is present, bulk-import flush to `primers.json`,
  cross-file dedupe in the bulk path, malformed colour rejected,
  colour qualifier wins in `PlasmidMap._parse`, palette fallback
  when no qualifier.
- **`test_primers.py`** — 6 new tests in
  `TestPrimerLibraryShowsImported` / `TestPrimerLibraryScrollable`:
  imported primer appears in the library DataTable on screen open,
  `tm=None` legacy entry renders without crash, library scrolls past
  viewport (60 unique primers, cursor navigates to row 59), dedupe
  on save collapses 5 entries → 2 by sequence, and a missing-sequence
  entry survives the dedupe.
- Net: 2208 → 2229 passing (+21 from this release).

---

## [0.7.10.0] — 2026-05-10 — full GB 2.0 grammar + performance sweep + CDS start-codon fix

### New: full Golden Braid 2.0 grammar (`_GB_POSITIONS` expanded 7 → 17 slots)

The Golden Braid L0 grammar now exposes every position from the
canonical GB 2.0 fusion-site table (Sarrion-Perdigones et al. 2013),
not just the BASIC subset. Users can now domesticate and assemble
parts for the **SECRETED**, **CT-FUSION**, **NT-FUSION**, **OP-PROM-A**,
and **OP-PROM-B** workflows from the official figure.

- **5' Non-Transcribed** — `Promoter` (combined PromUTR+ATG; Pos 01-12,
  unchanged for BASIC workflow), `Promoter-only` (PromUTR without LINK),
  `Operator-A` (Pos 01-02, OP-PROM-A operator), `Operator-B` (Pos 02,
  OP-PROM-B operator), `Min Promoter` (Pos 03-12, pairs with either
  Operator).
- **5' UTR** — `5' UTR` (kept under this name for backward compat; it's
  technically the LINK position Pos 12 in canonical GB 2.0), plus
  `Distal 5' UTR` (Pos 03-11, the actual GB 2.0 5'UTR upstream of LINK).
- **Translated region** — `Signal peptide` (Pos 13, SECRETED workflow
  N-terminal coding extension), `CDS` (Pos 13-16, full CDS with stop;
  unchanged for BASIC), `CDS-NS` and `C-tag` (legacy 2-part split,
  preserved for back-compat), plus canonical variants `CDS-NS (CT)`
  (Pos 13-15, CDS no-stop for CT-FUSION), `CT-tag` (Pos 16, canonical
  C-terminal tag), `CDS-after-SP` (Pos 14-16, CDS body after a signal
  peptide).
- **3' Non-Translated** — `Terminator` (Pos 17-21, combined 3'UTR+TER;
  unchanged for BASIC), `3' UTR` (Pos 17 alone), `Terminator-only`
  (Pos 21 alone).
- Each new slot has its own colour in `_GB_TYPE_COLORS` (5'NT shades of
  green, 5'UTR shades of cyan, translated shades of yellow/orange, 3'NT
  shades of blue) and INSDC mapping in `_GB_PART_TYPE_TO_INSDC`
  (`Signal peptide → sig_peptide`, `Distal 5' UTR → 5'UTR`, `3' UTR →
  3'UTR`, etc.).
- **No breaking changes**: existing user parts classified under the
  pre-existing slot names keep their `position` / `oh5` / `oh3` fields
  unchanged. Legacy `Pos 1` / `Pos 1a` / `Pos 1b` / `Pos 3-4` / `Pos 3`
  / `Pos 4` / `Pos 5` labels are preserved on the back-compat slots so
  parts-bin entries that hardcoded these stay readable.
- **Cross-grammar collision trade-off** — three new GB positions
  (`3' UTR` GCTT/GGTA, `Terminator-only` GGTA/CGCT, plus the existing
  `Promoter` GGAG/AATG) share overhangs with MoClo Plant Pos 4 / Pos 5
  / Pos 1. Post-cloned MoClo C-tag / Terminator / Promoter parts (no
  BsaI sites left to disambiguate from GB's level_up enzyme) will
  classify as gb_l0; the user can re-tag via the Parts Bin Edit modal.
  Same precedent as the 0.7.7.2 Promoter expansion.

### Fixed: CDS annotation in cloned L1 plasmids now includes the ATG start codon

**User report**: "CDS's cloned seem to lose the annotation of their
ATG because it also occupies the AATG overhang."

Real bug. The GB 2.0 fusion overhang at the Pos 12→13 boundary is AATG
(= A + ATG, where the A is a spacer and ATG is the start codon). The
domesticator's forward primer absorbs the ATG into this overhang and
PCR-binds at codon 2 of the source CDS — so the L0 part's `sequence`
field (the body between overhangs) starts at codon 2 and the ATG lives
only inside the AATG fusion. When the L0 part was assembled into an L1
plasmid, the CDS feature on the assembled product spanned only the
body, visibly dropping the start codon from the plasmid map.

- New helper `_atg_offset_for_part(part_oh5, part_type)` returns the
  3-nt upstream extension that pushes a coding-part feature's 5'
  boundary back into the AATG overhang so the ATG is included. Returns
  3 for any coding part type (`CDS`, `CDS-NS`, `Signal peptide`,
  `CDS-NS (CT)`) whose 5' overhang is AATG; 0 otherwise. Defensive
  against `None` / non-string inputs.
- Applied at two fix points: `_reconstruct_l0_features_in_seq`
  (re-deriving L0 part features on legacy L1 plasmids) and the
  chained-features loop in the assembly path (where new L1 cassettes
  get their features synthesised). Strand-aware: forward parts get
  the extension at the lower coordinate, reverse-strand parts at the
  upper coordinate. Clamps to `[0, insert_len]` so the linear-insert
  case can't produce a negative start.
- Regression guarded by `TestAtgOffsetForPart` (5 tests on the helper)
  + `TestReDerivedCdsIncludesStartCodon` (4 integration tests covering
  the forward CDS path, the Promoter-doesn't-extend path, the Signal
  peptide path, and the origin-clamp edge case).

### Performance sweep

A profile-driven pass shaved hot-path costs on multi-plasmid workflows
and library I/O. Each change was bench-validated via
`scripts/perf_probe.py` and `scripts/perf_probe_render.py` (both new,
not pytest targets — kept for future regression detection).

- **`_typed_clone` replaces `copy.deepcopy` in 19 cache sites** —
  library / collections / features / parts-bin / primers / grammars /
  entry-vectors / codon-tables / assembly-fragment caches. Shares
  immutables by reference (strings — the bulk of `gb_text` payloads —
  don't need re-allocation), recursively clones dict / list / tuple,
  falls through to `deepcopy` for any unexpected type so sacred
  invariant #17 ("caller mutations can't poison the cache") is
  preserved end-to-end. **Bench**: 2.4–3.1× faster on every library
  size from 10 entries × 5 kB up to 100 entries × 100 kB. `_load_library()`
  is called from 50 sites across the codebase, so the speed-up
  compounds on the Ctrl+S / library-add hot paths.
- **`@lru_cache(maxsize=4)` on `_rc(seq)`** — repeated reverse-complement
  calls on the same sequence drop from 0.95 ms to 8 µs on a 200 kb
  cosmid (~100× on cache hit). Tiny cache (cached strings can be
  200 kB+) covers the dominant workload (per-keystroke restriction
  scan on the current sequence).
- **`_PATTERN_CACHE` converted to bounded LRU(256)** — was an
  unbounded `dict`. Defensive (memory, not speed); enzyme catalog is
  ~120 unique sites so steady-state is well under the cap.
- **`_BUILD_SEQ_CACHE_MAX` + `_CHUNK_LAYOUT_CACHE_MAX` bumped 4 → 16**
  to match the downstream `_CHUNK_STATIC_CACHE` / `_CHUNK_OVERLAY_CACHE`
  sizes. The previous cap evicted entries during multi-plasmid LRU
  hopping; on a 50 kb × 5-plasmid cycle the working set drops from
  19 ms to 11 ms per hop (1.8× faster). `_CHUNK_STATIC_CACHE` and
  `_CHUNK_OVERLAY_CACHE` already absorbed cursor + selection moves
  correctly, so no deeper render-pipeline reshape was warranted.

### Tests

- `tests/test_data_safety.py::TestTypedClone` — 11 tests pinning the
  invariant-#17 contract (immutables shared, mutables cloned, mutation
  isolation, deepcopy-equivalence for JSON-typed payloads, LRU bump,
  max-size enforcement, bool/int discrimination, cycle awareness).
- `tests/test_domesticator.py::TestAtgOffsetForPart` (5 tests) +
  `TestReDerivedCdsIncludesStartCodon` (4 tests) — the start-codon
  fix.
- Updated existing tests touched by the GB 2.0 expansion: hardcoded
  INSDC mapping list (`TestGbPartTypeToInsdcMap`), `test_grammar_pos_slots_includes_cds_ns_alias`
  (made robust to grammar expansion by asserting the alias relationship
  rather than a hardcoded slot index), and the MoClo fall-through
  classification test (moved from `(GGTA, CGCT)` to `(AATG, AGGT)`
  since the former now collides with the new GB `Terminator-only`).
- Net: 2199 → 2208 passing tests (+9 from the CDS start-codon
  regression suite; the GB 2.0 expansion contributed +41 from the
  parametrized iterations over `_GB_POSITIONS.keys()`).

### Tooling

- `scripts/perf_probe.py` — microbench for the data-clone /
  reverse-complement / restriction-scan / save-json hot paths. Reports
  median per-call ms across multiple library sizes.
- `scripts/perf_probe_render.py` — keystroke-to-paint bench for
  `_build_seq_text` under cursor-move / selection-change / per-char
  edit / rotation / 5-plasmid LRU-hop workloads. Reports cache
  occupancy alongside timing.

---

## [0.7.8.0] — 2026-05-10 — community contributions: map/seq resize + crash fix

> **Thank you, Harley King ([@har1eyk](https://github.com/har1eyk)),
> for both of these.** The closed PRs #7 and #8 sat in the repo for
> nearly two weeks because the branches were on v0.3.3 and the
> intervening rewrites made a literal merge impossible. The work was
> still real — this release lands the useful pieces of both, with
> credit going to the human who did the thinking.

### New: drag handle to resize the map/sequence split (PR #8)

- New `MapSequenceResizeHandle` widget sits as a 1-row strip between
  the top row (Library / Map / Sidebar) and the SequencePanel.
  Click + drag vertically to rebalance the split:
  - **Drag UP** grows the SequencePanel, shrinks the top row.
  - **Drag DOWN** shrinks the SequencePanel, grows the top row.
- Clamped on both ends — the seq panel can't go below 6 rows, and
  the top row can't shrink below 14 rows. No matter how aggressively
  you drag, the layout stays usable.
- **Persisted** across sessions: the final height after each drag
  lands in `settings.json` under `seq_panel_height`, hydrated back
  on the next launch. Same pattern as `show_restr` / `restr_unique_only`
  / etc.
- Drag handle's render-cost was the maintainer's biggest concern in
  the review of the original PR — every mouse-move tick was firing
  `app.refresh(layout=True)` which invalidated `PlasmidMap._draw_cache`
  (keyed on viewport height) and triggered a full braille re-render
  ~10×/sec. This implementation refreshes only the SequencePanel; the
  map's draw cache survives the drag and the resize stays smooth on
  50 kb plasmids.

### Fixed: `FetchModal` crash on NCBI fetch failure (PR #7)

- **Real bug that's been live since the modal was written**: when
  NCBI returns an error (timeout, 503, malformed payload, etc.), the
  error-rendering closure inside `_do_fetch` referenced `exc` directly.
  Python 3 deletes the `except` binding at scope exit, so by the time
  the closure ran later via `call_from_thread` it crashed with
  `NameError: cannot access free variable 'exc'`. Caught by Harley
  King in PR #7 with assist from ChatGPT-5.5 — fix captures
  `err_msg = str(exc)` before the closure is built. Thank you, Harley.

### Other cleanups (PR #7)

- `uv.lock` added to `.gitignore` — pure local artifact, shouldn't
  ship.
- `# noqa: E402` annotations on the Textual / Rich imports below
  `_log_startup_banner()`. The placement is intentional (banner
  setup runs before importing the heavy Textual stack so the cold-
  launch path is leaner), but lint tools rightly flag the order; the
  noqa makes the intent explicit.
- Multi-line `import fcntl, os, struct, termios` → one-per-line
  split (in `_detect_char_aspect`). Same for `urllib.request,
  urllib.parse` in `_ncbi_taxid_search`.
- Unused-import / unused-local cleanups: `AddFeatureModal._gather`
  no longer queries `#addfeat-strand-fwd` (the forward state is the
  fall-through default); `_rebuild_record_without_feature` no longer
  imports `FeatureLocation` (it reuses each feature's existing
  `feat.location` directly).

### Tests

- 5 new tests in `test_smoke.py::TestMapSequenceResize` covering:
  handle mount, mouse-down begins drag (end-to-end pilot routing),
  drag-up grows the seq panel, clamp holds below minimum,
  persistence to settings.json, hydration from settings on launch.
- Updated `TestAppBootstrap::test_all_panels_present` to assert the
  resize handle is part of the canonical widget set.
- Full suite: 2,140+ tests passing in ~5 min.

---

## [0.7.6.0] — 2026-05-08 — self-update + diagnostics + robustness pass

> Pre-1.0 sweep adding three connected operational surfaces — a
> cross-package-manager `splicecraft update` subcommand, a diagnostic
> bundle workflow for bug reports, and a 10-item robustness pass —
> plus six future-proofing scaffolds for the upcoming 1.0 freeze.
> NOT v1.0.0; the 1.0 tag remains gated on the commercial SaaS round-trip
> work + explicit user sign-off.

### New: `splicecraft update` subcommand

- Auto-detects the install method (pipx, uv tool, uv venv, pixi
  global, pip --user, pip in venv, system pip, editable install,
  source clone, pixi project) and runs the matching upgrade command.
- **Pre-update snapshot is sacred**: every running upgrade path
  takes a complete, atomic copy of the user's library, collections,
  parts bin, primers, feature library, custom grammars, codon
  tables, settings, crash-recovery autosaves, and `.dna` sidecars
  BEFORE invoking pip / pipx / uv / pixi. Stored at the sibling
  `<DATA_DIR>/../<DATA_DIR.name>-update-backups/` so a hypothetical
  bug that recursively wipes `_DATA_DIR` cannot destroy the recovery
  copy. Override location with `$SPLICECRAFT_UPDATE_BACKUP_DIR`.
- Refusal paths: editable + git-clone + pixi-project installs are
  read-only here (pull from git / run `pixi update splicecraft`
  yourself). System-wide pip prints the sudo command but never
  auto-runs sudo.
- `--check`, `--dry-run`, `--force`, `--yes`/`-y` flags for the
  expected variations.
- `--list-snapshots` and `--restore-pre-update [<id>|latest]` for
  recovering from a botched upgrade. Restore validates the
  manifest's schema_version, restricts `attr` to the published
  user-data whitelist, rejects path-traversal in `name` fields, and
  re-verifies SHA-256 before overwriting live data — all four
  checks are sacred and have dedicated regression tests.
- See CLAUDE.md invariant #39 for the complete contract.

### New: diagnostic logging + UI snapshot + bundle

- **Alt+D** captures a Markdown UI snapshot to
  `<DATA_DIR>/ui_snapshots/ui-snapshot-<ts>.md` containing app
  version + Python + platform, screen stack, focused widget, last
  mouse position, terminal size, current record metadata (id /
  name / topology / length / cursor / view origin / rotation /
  dirty — **never sequence content**), persisted settings, active
  collection / grammar, and a 200-line tail of the rotating log
  with home-directory paths scrubbed (`/home/<user>` → `~`).
  Defensive: every accessor wrapped in try/except so a half-mounted
  app can still capture. The previous Alt+D (seq-panel hover-debug
  toggle) moved to Alt+Shift+D.
- **`splicecraft logs --bundle [--out PATH]`** packs the rotating
  log files + last 5 UI snapshots + sanitized `settings.json` +
  `system_info.json` + a README into a single ZIP, atomically.
  Path scrubbing on every text artifact handles `/home/<user>`,
  `/Users/<user>`, `C:\Users\<user>`, plus `Path.home()` literal.
  Default filename `splicecraft-debug-<sessionID>-<ts>.zip` lands in
  CWD. The user attaches the ZIP to a bug report; no usernames leak.
- Rotating log bumped from 2 MB × 2 backups → 5 MB × 4 backups
  (~20 MB ceiling) for diagnostic depth.
- Structured event logs added to undo / redo, settings changes
  (with bounded `_repr_for_log` so a chatty toggle can't blow out
  the rotation window).
- See CLAUDE.md invariant #38 for the complete diagnostic surface.

### Robustness pass (10 items)

- **Multi-instance lock** at `<DATA_DIR>/splicecraft.lock` (POSIX
  `fcntl.flock` / Windows `msvcrt.locking`) refuses a second
  concurrent splicecraft against the same data dir — without it,
  two processes can desync on the in-memory library cache and
  silently overwrite each other's saves. Lockfile carries holder
  PID for the contention message. Bypass with
  `$SPLICECRAFT_SKIP_LOCK=1`.
- **`threading.excepthook` global hook** routes any unhandled
  worker exception through `_log.error` so a missed try/except in a
  background thread lands in the diagnostic bundle instead of dying
  silently.
- **0o600 perms** on the rotating log + every diagnostic bundle
  ZIP via `_chmod_user_only` (POSIX-only). Protects path/error
  metadata on multi-user hosts.
- **Settings type validation** (`_SETTINGS_SCHEMA` +
  `_validate_settings`): coerces wrong-typed settings.json values
  (`"yes"` for a bool, `True` for an int) back to the schema
  default + logs a warning. Strict bool-vs-int discrimination —
  `True` does NOT slip into an `int` field.
- **Worker drain at exit**
  (`_drain_in_flight_workers(timeout_s=2.0)`) joins non-daemon
  threads with the budget, logs leftovers so the diagnostic bundle
  reflects what was running.
- **One-retry network fetches** for both PyPI (update check) and
  NCBI (`fetch_genbank`) — 250 ms backoff between attempts.
- **Clipboard fallback chain**: app clipboard → OSC 52 → atomic
  file at `<DATA_DIR>/clipboard/<ts>-<label>.txt` (0o600) →
  log-only. Always logs the text so SSH-without-X11 sessions still
  have a way to retrieve copies.
- **Modal stack soft cap** of 12; refuses pushes past the cap
  with a no-op awaitable + warning notification (catches runaway
  `compose`/`on_mount` recursion).
- **Big-plasmid heads-up** when loading a record ≥ 5 Mb so the
  user knows render lag is expected, not a bug.
- **Daily snapshot per-file size cap** of 50 MB. A 1 GB library
  × 30 days = 30 GB of mostly-redundant snapshots; the existing
  `.bak` rotation + pre-update snapshots cover rollback for huge
  files. See CLAUDE.md invariant #37 for the complete list.

### Future-proofing scaffolds

- **Entry-level migration framework**: `_ENTRY_MIGRATIONS`
  registry (per-label `(from_v, to_v)` → callable) walks chained
  migrations on load so every consumer sees current-schema
  entries. Missing intermediate steps are no-ops; failed migrators
  preserve the entry + warn rather than drop user data.
- **PyPI URL override** via `$SPLICECRAFT_PYPI_URL` (validated
  http/https only; rejects `file://`, `javascript:`, etc.).
- **Manifest provenance**: pre-update snapshots record
  `from_python_version` + `from_platform` so cross-Python /
  cross-platform restores are diagnosable.
- **Data-dir version stamp** at `.splicecraft-data-version`
  detects downgrades (older SpliceCraft against newer data) and
  warns the user.
- **Plugin namespace reservation**: `<DATA_DIR>/plugins/` created
  empty at launch + included in `_USER_DATA_DIR_ATTRS` so future
  plugin data is auto-snapshotted. Reserved field name
  `_plugin_data` on entries; round-trip preservation tested.
- **Self-audit tests**: every `_*_FILE` constant is classified
  user-vs-operational; every `_INSTALL_METHODS` entry is
  buildable-or-refused; every method appears in the help text. A
  contributor adding a new persisted file or install method now
  trips an explicit test rather than silently shipping a gap.
- See CLAUDE.md invariant #36 for the complete list.

### Test coverage

- 122 new tests (24 robustness + 39 diagnostics + 36
  future-proofing + 23 update flow). Targeted suite (`test_smoke`
  + `test_dna_sanity` + `test_data_safety`) now runs 631 tests in
  ~1m54s. Full suite ~5 min on 8 cores.

### Documentation

- 4 new sacred invariants in CLAUDE.md (#36 future-proofing, #37
  robustness, #38 diagnostics, #39 update-snapshot). Cross-
  references the test classes that protect each invariant.

---

## [0.7.5.0] — 2026-05-08 — audit + hardening sweep

> Pre-1.0 readiness sweep — bug fixes, cache discipline, worker
> safety, doc refresh. NOT v1.0.0; the 1.0 tag is gated on the
> commercial SaaS round-trip work landing in full and explicit user
> sign-off, neither of which is in this sweep.

### Bug fixes

- **Traditional cloning: cursor → entry mismatch.** `_record_for_table_row`
  AND `_current_source_entries` in `TraditionalCloningPane` now apply
  the same natural sort that `_populate_library_tables` uses for
  display. Pre-fix the reload was unsorted, so a click on display row
  N digested whichever plasmid happened to land at on-disk position N
  — and the construction-history XML recorded the wrong vector as a
  parent. Sacred invariant: any screen that sorts a `DataTable` for
  display must resolve every `cursor_row` lookup against the same sort
  (now codified in CLAUDE.md as invariant #33).
- **Cache poisoning on save.** `_save_library`, `_save_parts_bin`, and
  `_save_primers` now `deepcopy(entries)` when re-seating the in-memory
  cache. Pre-fix the cache shared dict refs with the caller, so a
  caller that kept editing `entries` after save (e.g. cancelled modal
  follow-up edits) leaked post-save mutations into the next reader.
  `_load_library` also now deepcopies on read for symmetry with the
  other `_load_*` helpers (sacred invariant #17 made stricter).
- **Library delete / collection switch silently swallowed disk errors.**
  `LibraryPanel._request_plasmid_delete`'s confirmation callback and
  `_coll_row_selected`'s collection-load path now wrap `_save_library`
  in `try / except OSError` and surface the failure with
  `severity="error"` instead of letting the exception bubble into the
  Textual event loop. The user now sees a notification on disk-full /
  RO mount / permission-denied rather than a silent no-op.

### Performance + UX

- **`PartsBinModal._load_part` runs in a worker.** The Type IIS digest
  loop in `_classify_part_from_plasmid` now executes inside
  `_load_part_worker` (`@work(thread=True)`) so a multi-grammar digest
  on a 50 kbp plasmid no longer freezes the modal for 200–500 ms. The
  pre-flight checks (record present, circular topology) still run on
  the UI thread so warning toasts are immediate. UI updates inside
  the worker bounce through `call_from_thread`.
- **`FeatureLibraryScreen` cursor restore is O(1).** Added
  `_entry_idx_to_row` reverse dict alongside `_row_to_entry_idx`.
  Pre-fix `_repopulate_table` did `_row_to_entry_idx.index(...)`
  (O(N)) on every restore — now O(1) regardless of feature library
  size. The silent fallback (selected_index outside the row map) now
  logs a warning so the underlying drift surfaces in dev mode.

### Documentation

- **CLAUDE.md** refreshed:
  - line count corrected from ~32k to ~39k.
  - test runtime corrected from ~3 min to ~5–6 min for the full suite.
  - sacred invariant #17 made stricter: cache helpers now deepcopy on
    BOTH read and save (not just read).
  - new invariants #33 (natural-sort row-mapping symmetry across the
    7 surfaces that now sort), #34 (`_classify_part_from_plasmid`
    Type IIS digest pattern + worker requirement), #35 (CommercialSaaS
    `.dna` writer's full default packet inventory).
- **README.md** refreshed: 1700+ test count, 35 sacred invariants,
  4-layer data-safety net spelled out, Restore from backup flow
  surfaced, `.dna` round-trip + construction history mentioned, Load
  Part button described, pairwise-alignment / Plasmidsaurus ingestion
  surfaced, cross-collection plasmid search highlighted.

### Tests

- 4 traditional-cloning tests (`test_traditional_pane_pcr_mode_simulate`,
  `test_traditional_pane_save_forward_to_library`,
  `test_traditional_pane_save_records_history_xml`,
  `test_save_buttons_redisable_on_input_change`) updated to match the
  new sort-aware semantics — pre-fix they computed `target_idx` from
  disk order and accidentally passed because the underlying bug
  mirrored the test's own bug.
- 2 new modal-boundary cases (`DropdownScreen`,
  `GrammarEditorModal.builtin`) bring the boundary suite to 56
  modals at 160×48.

### Punch-list follow-ups (audit cleanups)

- **`_search_collections_library` switched to `heapq.nsmallest`** for
  O(N + limit·log(limit)) search ordering. The pre-fix `out.sort()`
  was O(N·log(N)) and noticeable on libraries beyond ~1k plasmids;
  for a 5k catalog the heap form saves ~30 ms per search keystroke.
  Same returned ordering — only the asymptotic complexity changed.
- **Defense-in-depth response cap on the agent API.** Added
  `_AGENT_RESPONSE_MAX_BYTES = 50 MB` (mirrors the read-side
  `_SAFE_LOAD_JSON_MAX_BYTES` / `_BULK_IMPORT_MAX_BYTES`).
  `_AgentRequestHandler._send` now refuses to ship any response above
  the cap — returns a 500 with `{body_too_large: true, body_bytes,
  cap_bytes}` so the client can branch (re-query with a tighter
  filter) instead of blocking the worker thread on a multi-MB serialise
  + loopback write. Catches the unbounded-list class of bugs in any
  future agent endpoint without rewriting per-handler caps.
- **`PartsBinModal` design rule documented in code.** Added a paragraph
  to `_populate` spelling out *why* this modal sorts `_rows` in-place
  (without a separate `_row_to_part_idx` mapping) and what would have
  to change before any code path could mutate `self._rows` mid-flight
  — surfaces sacred invariant #33's reasoning at the call site so a
  future contributor doesn't accidentally introduce the same class of
  bug `TraditionalCloningPane` had.
- **`from copy import deepcopy` hoisted to module level.** Replaced 30
  function-local imports (and 2 `_shallow_copy` ones) with a single
  `from copy import copy as _shallow_copy, deepcopy` at the top.
  Python caches the import either way; the consolidation just makes
  the deepcopy / shallow-copy contract immediately visible from the
  imports block instead of scattered through the file.

---

## [0.7.4.4] — 2026-05-07

### Hardening — origin rotation clamp on sequence shrink

- ``SequencePanel.update_seq`` now clamps ``_view_origin_bp`` to
  ``% len(seq)`` (or 0 for empty seq) at the canonical sequence-change
  entry point. Pre-fix the only clamp lived in ``set_view_origin``
  (called on rotation), so an edit-then-shrink path that bypassed the
  ``pm.load_record`` reset could leave ``_view_origin_bp > len(seq)``,
  silently degrading ``_get_rotated_state`` (no rotation visible, but
  feature shifts mis-aligned). The "rotation survives across edits"
  semantic is preserved — non-shrinking edits still leave the rotation
  untouched.
- ``SequencePanel._get_rotated_state`` defensively re-clamps origin
  via ``% n`` on entry as a belt-and-braces safety net for any future
  path that might leave the origin stale before render.
- Cleaned up a multi-paragraph comment in ``_MutPreview.on_click``
  (landed earlier today for the CSS-gutter off-by-one fix) to a
  single line per CLAUDE.md style.

### Tests

- 2 new ``test_smoke.py::TestOriginRotationCascade`` cases pin the
  shrink-clamp + the render-path re-clamp.

---

## [0.7.4.3] — 2026-05-07

### Fixed

- **Mutagenize AA click is no longer off by one amino acid.**
  ``_MutPreview.on_click`` was using ``event.screen_x - self.region.x``
  which includes the widget's CSS ``border: solid`` + ``padding: 0 1``
  (4 cols of horizontal chrome, 2 on each side); the resolved column
  was 2 cols right of the click target so each click landed on the
  codon ~one AA to the LEFT of where the user actually clicked. The
  handler now reads ``event.x`` / ``event.y`` directly — Textual
  reports those in widget-content coordinates, so the click coord
  matches the rendered AA position exactly. Same fix applies to clicks
  on the lane art (label / bar) and DNA-row rows; they all share the
  ``_click_to_aa`` codon math.
- 1 new end-to-end regression test in
  ``tests/test_codon.py::TestMutagenizeClickAlignment`` mounts the
  modal under a real CSS context, drives synthetic ``Click`` events
  with content-relative ``event.x`` for codons 0 / 1 / 2, and asserts
  the cursor lands on the clicked AA.

---

## [0.7.4.2] — 2026-05-07

### Changed — Mutagenize preview + Feature Library snippet share SequencePanel pipeline

- **Mutagenize CDS preview now renders via ``_build_seq_text``.** The
  ``_MutPreview`` widget previously rolled its own DNA + AA renderer
  (``_mut_build_preview_text``); per user request it now synthesizes a
  full-span CDS feature and hands the visualization off to the same
  ``_chunk_layout`` / ``_paint_feature_label`` / ``_paint_feature_bar``
  / ``_paint_cds_aa`` helpers the main SequencePanel uses. Each chunk
  now renders as label + bar + AA + fwd DNA + rev DNA + trailing
  blank — consistent stacking and layout logic across the app.
  The cursor codon is marked via ``user_sel`` (3-bp subtle white bg);
  a designed mutation is marked via ``sel_range`` (3-bp bold +
  underline). AA-only mode (protein source before optimization) keeps
  its compact one-line-per-row render. Click any cell within a codon's
  column to place the cursor — the AA-click → codon mapping math is
  pinned by ``_MutPreview._click_to_aa`` and the row count per chunk
  is constant (6 rows; lane art always present, no wrap).
- **Feature Library snippet panel ("``_FeatureSnippetPanel``") line
  width tracks terminal width.** Pre-fix used a hardcoded
  ``line_width=60`` so the lane art never expanded past the leftmost
  60 cols of the modal regardless of terminal size; on wide terminals
  that left the right half of the preview empty. The panel now reads
  its own widget width on mount and on every resize and recomputes
  ``line_width`` accordingly.
- **Modal preview pane vertical room.** ``#mut-preview`` ``max-height``
  bumped 10 → 18 so ~3 chunks of the new render fit comfortably; the
  pane still scrolls for longer CDSes.
- **Removed dead helpers.** ``_mut_build_preview_text``,
  ``_mut_click_to_aa_index``, and ``_MUT_PREVIEW_MUT_COLOR`` had no
  remaining callers after the refactor; deleted along with the old
  unit tests in ``tests/test_mutagenize.py::TestPreviewText`` /
  ``::TestClickToAA`` (both classes rewritten to exercise the
  ``_MutPreview`` render path directly).

### Hardening

- **CDS label sanitized.** ``_MutPreview.bind_content`` now routes the
  incoming ``cds_label`` through ``_sanitize_label`` (max 64 chars) so
  a parts-bin / protein-source name with embedded ``\\x1b`` / NUL /
  newline / BEL bytes can't smuggle terminal escape sequences into the
  lane art rendered via ``_paint_feature_label``.
- **Mutation codon length is strict.** ``_recompute_display`` now
  requires ``len(mut_codon) == 3``; pre-fix a 2-nt or 4-nt mutant
  codon would shift every downstream codon's reading frame after the
  splice (``dna[:lo] + mut_c + dna[lo+3:]`` extends / shrinks the
  CDS), silently corrupting the protein for the rest of the visible
  preview.
- **``line_width`` clamped to ``[20, 500]``.** Both ``_MutPreview``
  and ``_FeatureSnippetPanel`` ``_refresh_line_width`` cap an
  unrealistic super-wide widget at 500 cols so a pathological resize
  can't blow up ``_build_seq_text``'s per-row arrays. The ``except
  Exception`` around the ``self.size.width`` read is also narrowed to
  the actual failure modes (``AttributeError`` / ``TypeError`` /
  ``ValueError``).
- **Synth-feats list + dict identity preserved across cursor moves.**
  ``_recompute_display`` mutates the existing dict via ``dict.update``
  instead of reassigning ``list[0]``; both list ID and dict ID stay
  stable so the size-4 ``_BUILD_SEQ_CACHE`` / ``_CHUNK_LAYOUT_CACHE``
  hit on every cursor scroll instead of churning the main
  SequencePanel's entries out of cache. Length / sequence changes
  still flip the cache key (``len(seq)`` + ``hash(seq)`` are part of
  it) so styles get recomputed when needed; label-only swaps land on
  the same dict so cached references see the new value.
- **AA-only mode reassigns ``_synth_feats`` instead of clearing in
  place.** The DNA → AA-only transition now does
  ``self._synth_feats = []`` rather than ``del self._synth_feats[:]``
  — list ID changes so any stale ``_BUILD_SEQ_CACHE`` /
  ``_CHUNK_LAYOUT_CACHE`` entries from the prior DNA mode that still
  hold ``annot_feats`` references to the old dict can't return a
  stale hit if the next DNA load lands at a colliding ``hash(seq)``.
- **``_FeatureSnippetPanel._render_dna`` line_width also capped at
  500.** Defensive even though the panel's own ``_refresh_line_width``
  already enforces the cap; an external caller passing an unbounded
  ``line_width`` can't blow up ``_build_seq_text``'s per-row arrays.
- **Dead ``rerender`` kwarg removed from
  ``_MutPreview._refresh_line_width``.** The parameter was never
  inspected; callers always read the bool return and dispatched
  ``_render_and_update`` themselves.
- 8 new tests in ``tests/test_mutagenize.py::TestPreviewHardening``
  pin the sanitization, codon-length strictness, line_width cap,
  list-identity contracts (across cursor moves AND across DNA
  ↔ AA-only transitions), and dict-identity stability for label-only
  swaps within DNA mode.

---

## [0.7.4.1] — 2026-05-07

### Fixed

- **Cursor + scroll snap to the new origin on rotation.** Previously
  rotating the map (Alt+O / ← / → / wheel) updated the seq panel's
  display rotation and the sidebar order, but left the cursor at
  its old absolute position and the seq panel scrolled wherever
  the user had been reading. Now ``set_view_origin`` snaps the
  cursor to the rotated view's first base (= absolute bp
  ``origin_bp``), clears feature highlight + drag selection (they
  pointed at positions valid only under the previous rotation),
  and scrolls the seq panel to display row 0 so the new starting
  base is at the top — matches the semantic of ``Home`` (reset
  origin → seq panel back to top).
- 2 new regression tests in ``test_smoke.py::TestOriginRotation
  Cascade`` covering the cursor snap + scroll behaviour.

---

## [0.7.4.0] — 2026-05-07

### Added — origin rotation cascades across all three views

- **Map rotation now reorders the feature sidebar.** When the user
  rotates the plasmid map (← / → / [ / ] / Shift+ / mouse wheel),
  the FeatureSidebar re-sorts so the feature nearest the new
  origin (clockwise) lands at row 0. Sort key is the modular
  distance ``(start - origin_bp) % total`` with a tiebreak on
  ``end``; wrap features get the same modular shift so they land
  at the right position. With ``origin_bp == 0`` the sort reduces
  to the historical ``(start, end)`` ordering — no change for
  users who don't rotate.
- **Map rotation now shifts the sequence viewer.** The seq panel
  rotates its display so the new origin's base is the first cell
  of the viewer (display row 0, column 0). Internal state stays
  in absolute record coords — clicks, hover tooltips, edits,
  saves, undo / redo, and selection ranges are all converted at
  the boundary so the rotation is purely cosmetic. Line numbers
  show display coords (1, 61, 121, ... starting from the new
  origin); ``Home`` resets to the absolute origin.
- **Alt+O sets the highlighted feature as the new origin.** Bound
  on the plasmid map, feature sidebar, and sequence panel — all
  three route through ``PlasmidMap.action_set_origin_to_selected``
  so a single keystroke from any panel re-anchors the display
  origin at the highlighted feature's start. No-op on linear maps
  (rotation only makes sense on a circular topology); notifies
  the user when nothing is selected.
- **OriginChanged Message** — the cascade backbone. Whenever
  ``origin_bp`` reassigns on PlasmidMap, the watcher posts
  ``OriginChanged(origin_bp, total_bp)``; the App handler calls
  ``FeatureSidebar.set_view_origin`` and ``SequencePanel.set_view_
  origin``. Decouples the panels — they don't need to know about
  PlasmidMap directly.

### Internal

- ``SequencePanel`` gains ``_view_origin_bp``, ``_get_rotated_state()``
  (cached on ``(seq id, feats id, origin)``), and the
  ``_abs_to_disp`` / ``_disp_to_abs`` coordinate-conversion helpers.
- ``_click_to_bp``, ``_bp_to_content_row``, ``_hover_at`` now use
  the rotated views for chunk lookup + convert back to absolute
  on return so click resolution + hover stay correct under
  rotation. Hover-tooltip ``bp`` field reports absolute coords so
  the user always sees their record position.
- 6 new tests in ``test_smoke.py``: 2 sort-key tests for the
  origin-rotation math, 4 cascade integration tests covering the
  full ``map rotation → sidebar reorder → seq panel rotate``
  pipeline + the Alt+O binding + the absolute↔display round-trip.

### Documentation

- Help modal (``?``) lists Alt+O and the ``[`` / ``]`` rotation
  keys. Existing rotation entry now mentions all the supported
  keystrokes.

---

## [0.7.3.0] — 2026-05-07

### Fixed (correctness — Golden Braid L0 cloning simulation)

- **IIS-cloning simulation now respects the entry vector's dropout
  overhangs, not the part's BsaI junction overhangs.** The user's
  `oh5`/`oh3` on a parts-bin entry are the L1-junction overhangs
  exposed AFTER L0 cloning (e.g. `AATG`/`GCTT` for a Golden Braid
  CDS, exposed by BsaI in the next assembly step). The L0 cloning
  step itself uses Esp3I and the entry vector's dropout overhangs
  (e.g. `CTCG`/`TGAG` for pUPD2 / FFE 1 ENTRY UPD). Previously
  `_clone_part_into_entry_vector` matched the part's `oh5`/`oh3`
  against the vector's Esp3I cut overhangs and bailed when they
  didn't match — so a CDS designed in SpliceCraft's Domesticator
  (BsaI overhangs only) saved into a real pUPD2-style entry vector
  silently fell back to the pUPD2 stub backbone instead of the
  user's actual vector. Now the simulator identifies the dropout
  fragment first (smallest fragment after IIS digest), then
  synthesises an insert with the dropout's overhangs as sticky
  ends and `oh5 + insert + oh3` as the cloned content. Result:
  byte-exact correct cloned plasmids that match a real bench
  reaction. Verified end-to-end with Chromo (`/blueWT.fasta`)
  cloned into `FFE 1 ENTRY UPD.dna` via Esp3I → 2433 bp plasmid
  with Reporter cassette excised + Chromo in its place.
- **Save-to-Collection diagnostic notify.** When a part lands in
  the collection with a stub backbone instead of the user's
  configured entry vector (no vector configured, vector lacks
  ≥2 enzyme cuts), a per-part warning toast surfaces the reason
  via the new `_diagnose_part_cloning(part)` helper. Without this
  the user just saw "Saved N parts" and had no idea their
  cloning fell back. Notification timeout extended to 12 s so
  the explanation has time to land.

### Added (UI + UX)

- **Multi-record FASTA → bulk import.** Loading a FASTA with
  multiple records now prompts to import all sequences into a new
  collection. Per-record linear/circular detection.
- **Parts-bin Save-to-Collection.** New button + multi-select
  (Ctrl/Shift/Alt+click + drag). Selected parts are simulate-cloned
  into the active grammar's entry vector (or stub fallback) and
  added as fresh library entries. Acts on toggled parts uniformly
  whether the toggle came from modifier-click or drag.
- **Parts-bin Delete + multi-delete.** New Delete button + Delete
  keyboard binding. Multi-select deletes show a count in the
  warning modal. Removes the built-in catalog rows (no sequence
  → not actionable from this UI).
- **File browsers everywhere paths were typed.** Ctrl+O modal,
  Library `+` button, Domesticator source pickers, etc. Highlights
  FASTA in pink, `.dna` in orange.
- **Settings: typeable minimum primer length.** Replaced the
  cycling presets with a free-form integer input.
- **Feature sidebar sort by genome order from origin.** Sorts
  ascending by `start`, ties broken by `end`. Wrap features
  appear at their origin-relative position.

### Fixed (UI consistency)

- **Stale data clearing on deletion.** Deleting the currently-
  loaded plasmid from the library now clears the canvas + sequence
  panel + sidebar. Same fix applied to parts-bin deletes (the
  loaded part's data no longer lingers after the part is removed).
- **Crash-recovery notice fires once per leftover set.** Previously
  it re-displayed on every load while leftovers existed.
- **Domesticator: source group moved to the top.** First thing a
  user picks is where the part comes from.
- **Backbone + selection marker reflect the user's configured
  entry vector** for L0 parts (not the hardcoded pUPD2 /
  Spectinomycin defaults).

### Internal

- New helpers `_clone_part_into_entry_vector` (rewritten with
  synthesis fallback), `_splice_part_into_vector_by_overhang`
  (refuses sequence-splice when vector has IIS cuts whose
  overhangs conflict with part's overhangs — prevents silent
  wrong-position splice), `_diagnose_part_cloning` (Save-to-
  Collection notify backend).
- Test coverage: 4 new edge-case tests for the synthesis path
  (3-cut vector, zero-overhang part, no-cuts vector diagnostic,
  no-vector diagnostic) plus a regression test capturing the
  exact Chromo + FFE-1-style scenario that motivated the fix.

---

## [0.7.2.0] — 2026-05-06

### Fixed (review pass — hardening + correctness)

- **Render-cache eviction.** `_BUILD_SEQ_CACHE`, `_CHUNK_LAYOUT_CACHE`,
  `_CHUNK_STATIC_CACHE`, and `_CHUNK_OVERLAY_CACHE` were converted from
  blanket-`.clear()` / FIFO-pop eviction to `OrderedDict` LRU with
  `move_to_end` on hit and `popitem(last=False)` on miss. Matches the
  proven `_RESTR_SCAN_CACHE` idiom. Cycling through 5+ open plasmids
  no longer pays the full chunk-layout rebuild cost on every cycle.
- **`fetch_genbank` size cap.** New `_NCBI_GB_MAX_RESPONSE_BYTES` (64 MB)
  + `handle.read(MAX + 1)` + bail pattern. Closes the last NCBI ingest
  path that wasn't size-capped — every legitimate plasmid / cosmid /
  BAC / small chromosome still fits while a multi-GB pathological
  response (compromised server, MITM) is refused.
- **`notify()` markup-injection escapes.** ~12 `notify()` callsites
  that interpolate user-controlled names (collection / feature /
  grammar / plasmid / primer / record names + feature labels) now
  pass `markup=False`. A library entry named `[red]boom[/]` can no
  longer break the toast layout or render misleading markup.
- **`_CommercialSaaSHistoryNode.walk()` iterative.** Replaced the
  yield-from recursion with a stack-based pre-order traversal. A
  hostile `.dna` history XML with 1000+ deep nested `<Node>` chains
  can no longer trip the CPython recursion limit.
- **`_feature_library_match` memoization.** The `(name, type) →
  sequence` index is now cached by `_features_generation` so the
  one-off lookup helper doesn't iterate the whole feature library on
  every call.
- **`_restr_scan_worker` `NoMatches` debug log.** When widgets are
  unmounted between scan start and apply, the swallow now logs at
  `DEBUG` instead of vanishing silently — surfaces in transcripts
  for future diagnosis.
- **`_tick_progress` is_mounted guard.** Bulk-import progress callbacks
  fired after the modal closes now early-return cleanly instead of
  doing two `query_one` calls + double `except NoMatches` blocks per
  tick.
- **`_spill_lost_entries` atomicity.** The lost-entries safety dump
  now routes through `_atomic_write_text` so a mid-write crash
  (disk full, RO mount, power loss) leaves either nothing or a
  complete recovery dump — never a half-written file masquerading as
  evidence. Safety-net for the safety-net.

### Added (responsiveness)

- **Async settings writes.** `_set_setting` updates the in-memory cache
  synchronously and dispatches the disk flush to a daemon thread with
  coalescing — a burst of 5 toggles in 50 ms now collapses to 1–2 disk
  writes instead of 5. UI no longer blocks on fsync when the user
  toggles `r` / `c` / aspect / etc. New `_settings_flush_sync()` is
  called from `main()`'s `finally` so the user's last toggle reaches
  disk before the daemon thread is killed by interpreter shutdown
  (bounded 2 s wait).
- **`LibrarySearchModal` debounce.** `Input.Changed` schedules
  `_refresh` via `set_timer(0.15 s)` instead of running the cross-
  collection scan per-keystroke. A 5-character query in a 200 ms burst
  now triggers 1 search instead of 5 — matters on libraries with
  thousands of plasmids.
- **`OpenFileModal` background load.** Large `.gb` / `.dna` parses
  (BAC/cosmid records, `.dna` files with rich history XML) now run on
  a `@work(thread=True)` worker that mirrors the `FetchModal._do_fetch`
  pattern. The modal shows "Parsing…" immediately + disables the
  buttons + remains interactive (Esc cancels). Stale-modal guard via
  `is_mounted` so a user who hits Esc mid-parse doesn't crash on
  dismiss-after-dismiss.

### Changed (UX)

- **`LibraryPanel` width fixed at 25 cells** (sum of the plasmid-view
  button row: 4 buttons × 5 `min-width` + 4 × 1-cell margin + 1
  border-right). Pre-2026-05-06 the panel grew to fit the longest
  plasmid name (capped at ~59 cells), eating map real estate for
  libraries with descriptive names. Names + status + bp wider than
  the panel now scroll horizontally inside the table via
  `overflow-x: auto`. The map gains the freed cells; the column
  width logic is preserved for the in-table scroll bounds.

### Fixed (packaging)

- **CHANGELOG.md bundled in the wheel.** Added to
  `[tool.hatch.build.targets.wheel].only-include` so `pipx`/`pip` users
  get the in-app "What's New" modal text without falling back to the
  GitHub-link placeholder. Added a third lookup candidate
  (`Path(__file__).parent.parent / "CHANGELOG.md"`) for editable
  installs.

### Tests

- `test_round_trip_through_disk` updated to call
  `_settings_flush_sync()` between `_set_setting` and the cache-clear
  re-read, since the disk write is now async.
- F-key panel-restore tests updated for the new 25-cell library
  width.
- All 1606 tests pass; the suite picked up no regressions.

---

## [0.7.1.0] — 2026-05-06

### Fixed (data safety — defense in depth)

A user-reported library wipe motivated a four-layer hardening of the
JSON persistence path. None of these change the on-disk schema; every
existing library + collections file keeps loading without migration.

- **Layer 1 — multi-generation rotating backups.** `_safe_save_json`
  now writes the prior content to BOTH `<file>.bak` (the legacy single-
  generation kept for back-compat with existing tooling) AND
  `<file>.bak.YYYYMMDD-HHMMSS` (timestamped, lex-sortable). The last
  `_BACKUP_RETENTION_COUNT` (10) rotating backups are retained on disk;
  older ones pruned after each save. Two consecutive bad saves can no
  longer wipe history.
- **Layer 2 — daily launch-time snapshot.** On every new calendar day
  the user starts SpliceCraft, `_snapshot_data_files` copies each
  persistent JSON file (`plasmid_library.json`, `collections.json`,
  `parts_bin.json`, `primers.json`) to
  `<DATA_DIR>/snapshots/<stem>-YYYY-MM-DD.json`. Last
  `_SNAPSHOT_RETENTION_DAYS` (30) days are retained. Best-effort —
  silent on permission / disk-full failures so a sandboxed install
  never aborts the launch.
- **Layer 3 — suspicious-shrink spillover.** When a save would discard
  >50% of a populated library (with at least 5 prior entries), the
  dropped entries are dumped to
  `<DATA_DIR>/lost_entries/<stem>-<timestamp>.json` BEFORE the save
  proceeds. The save itself still runs (the user may have legitimately
  pruned the library), but the data is never silently destroyed.

### Added (data safety — recovery surface)

- **Layer 4 — Settings → Restore library / collections from backup…**
  opens `RestoreFromBackupModal` listing every recoverable copy across
  the four storage tiers (legacy bak, rotating bak, daily snapshot,
  lost-entries spillover) for a chosen target file. Pick a row and the
  live file is overwritten with the chosen source — itself routed
  through `_safe_save_json` so the *current* state lands in a fresh
  rotating backup. Every restore is reversible.

### Tests

- 18 new tests in `tests/test_data_safety.py`:
  - `TestSafeSaveJsonMultiGenBackup` — rotation, retention cap, no
    spurious backup on first write.
  - `TestSafeSaveJsonShrinkSpillover` — suspicious-shrink dumps, routine-
    delete passthrough, threshold suppression on small libraries.
  - `TestSnapshotDataFiles` — write-once-per-day, missing/empty file
    skip, retention prune, OSError tolerance.
  - `TestListAndRestoreBackups` — discovery across all four tiers,
    restore-creates-fresh-backup, unparseable-source rejection.
- New modal-baseline coverage for `RestoreFromBackupModal`.

### Roadmap

- v1.0.0.0 scope status: 6/6 v1.0 features done; the data-safety
  hardening backfills a "STABLE" requirement from before features.
  commercial SaaS .dna round-trip remains the long-pole.

---

## [0.7.0.0] — 2026-05-06

### Added

- **Diff with another plasmid** (Phase 2.1) — File → Diff with another plasmid… opens `PlasmidPickerModal` to choose a comparison target, runs `_pairwise_align` in a `@work(thread=True, exclusive=True, group="diff_align")` worker so the UI stays responsive, then pushes the existing `AlignmentScreen`. New `_h_diff_plasmid` agent endpoint returns the same alignment result dict (`{score, identity_pct, aligned_q, aligned_t, n_matches, n_mismatches, n_gaps, q_len, t_len}`) shape so an agent can answer "how similar are these two" in one round-trip.
- **Annotation transfer** (Phase 2.2) — Edit → Transfer annotations from… picks a source library entry, runs the new `_find_annotation_transfers` exact-sequence matcher across both strands (and across the origin on circular targets), and previews the matched coords in `AnnotationTransferModal`. "Apply all" appends matched features as `SeqFeature`s on the loaded record (wrap matches become `CompoundLocation` of `[start, n) + [0, end)`) — undo-able in one Ctrl+Z. New `_h_transfer_annotations` agent endpoint with `dry_run` (default true) so an agent can preview before committing. Skips features below 30 bp by default to silence primer-binding-site noise.
- **GFF3 export** (Phase 3) — File → Export as GFF3 (.gff3)… writes the loaded record as GFF3 1.26: `##gff-version 3` header, `##sequence-region` pragma, synthesised top-level `region` row carrying `Is_circular=true` for circular plasmids, one tab-separated row per `FeatureLocation` part. Wrap features become two rows joined by a shared `ID=...` (the standard GFF3 split-feature convention); attribute values are percent-encoded so labels containing `;` / `=` round-trip cleanly. New `_h_export_gff` agent endpoint mirrors the existing `_h_export_genbank` / `_h_export_fasta` shape.

### Tests

- 29 new tests across `_find_annotation_transfers` (forward / RC / wrap / min-length / no-match / source-feature-skip), `_record_to_gff3` (header / coords / strand / wrap split / `Is_circular` / `source` skip / attribute escaping), `_export_gff_to_path` round-trip, the three new agent endpoints (`diff-plasmid`, `transfer-annotations`, `export-gff`), and modal-fits-in-baseline-terminal coverage for `AnnotationTransferModal` and `GffExportModal`.

### Roadmap

- v1.0.0.0 scope status: FASTA export ✓, GFF export ✓, diff view ✓, ORF finder ✓, annotation transfer ✓, cross-collection search ✓, commercial SaaS .dna round-trip (in flight), stability gate (next).

---

## [0.6.0.0] — 2026-05-06

### Added

- **Whole-plasmid FASTA export** — File → Export as FASTA (.fa)…  Pushes `FastaExportModal` (already used by the feature-library + parts-bin export flows) pre-populated with the loaded record's name + sequence. The `_h_export_fasta` agent endpoint already existed; this wires the GUI front-door.
- **ORF finder** — Edit → Find ORFs… opens `ORFFinderModal` showing every six-frame ORF over the loaded record. Configurable min length (default 30 aa) + opt-in alternative bacterial starts (GTG / TTG). Wrap-aware on circular plasmids: ORFs crossing the origin are reported with `end < start` matching the existing wrap-feature convention. Row pick highlights the ORF in the seq panel + map. New `_find_orfs` helper + `_h_find_orfs` agent endpoint.
- **Cross-collection plasmid search** — File → Find plasmid (all collections)… opens `LibrarySearchModal` with a fuzzy-matched live-filtered table of every plasmid across every collection on disk. Selecting a row switches the active collection (if needed) and loads the plasmid through the existing `_apply_record` flow. New `_search_collections_library` helper + `_h_search_library` agent endpoint.

### Tests

- 26 new tests covering `_find_orfs` (forward / reverse / wrap / alt-starts / dedupe), `action_export_fasta`, `_search_collections_library`, `action_find_plasmid`, the new agent endpoints (`find-orfs`, `search-library`), and modal-fits-in-baseline-terminal coverage for `ORFFinderModal` and `LibrarySearchModal`.

### Roadmap

- v1.0.0.0 scope locked: FASTA export ✓, GFF export, diff view, ORF finder ✓, annotation transfer, cross-collection search ✓, commercial SaaS .dna round-trip (in flight), stability gate. No CLI — every new feature ships an agent-API endpoint instead.

---

## [0.5.13.0] — 2026-05-06

### Security

- **`.dna` history XML routes through `_safe_xml_parse`.** `_parse_commercialsaas_history` previously called `ET.fromstring` directly, leaving the import path open to billion-laughs / DOCTYPE entity expansion on a hostile `.dna` file. Now defangs DOCTYPE/ENTITY before parsing.
- **Streaming LZMA decompression for the `.dna` history packet.** `_extract_commercialsaas_history_xml` now uses `LZMADecompressor(...).decompress(payload, max_length=cap+1)` so a compressed bomb that would expand to gigabytes is rejected at the cap rather than after materialising the full plaintext.
- **NCBI esearch / esummary and Kazusa response reads are size-capped.** New constants `_NCBI_MAX_RESPONSE_BYTES` (4 MB) and `_KAZUSA_MAX_RESPONSE_BYTES` (1 MB); a hostile / mis-configured upstream can no longer stream gigabytes at the worker. Mirrors the existing PyPI cap pattern.
- **`_h_load_file` agent-API endpoint is size-capped at `_BULK_IMPORT_MAX_BYTES` (50 MB)** with `force=true` override for legitimate chromosome-scale assemblies. A runaway agent script can no longer OOM the worker by pointing at a 10 GB file.
- **`_safe_load_json` is size-capped at `_SAFE_LOAD_JSON_MAX_BYTES` (50 MB).** Defends against a corrupt / mis-restored / hostile-shared library file that would otherwise be slurped whole before validation.
- **`_dna_sidecar_path` tightened.** Path traversal IDs (`..`, `/`, `\`, NUL bytes) and dot-only segments are normalised via `Path(...).name` + sentinel fallback so the resulting sidecar always lands inside `_DNA_ORIGINALS_DIR`.

### Fixed

- **`_safe_save_json` re-raises on save failure.** Previously the outer `except Exception` logged-and-swallowed; UI state silently desynced from disk on disk-full / RO-mount / permission-denied. Callers can now catch and `notify` the user. Sacred invariant #7 documents the new contract.
- **`AlignmentScreen` per-part dissects target wrap features.** `int(loc.start)` on a `CompoundLocation` returns `min(parts.start)` and silently flattens wrap CDS (sacred invariant #9). The alignment annotation lane now iterates `loc.parts` so each arc-half labels its own columns. Wrap CDS no longer renders across the wrong arc.
- **`_excise_fragment_pair` rejects ≥3-cut digests on circular plasmids.** Helper now surfaces a clear "got N cut sites; need exactly 2" error so callers can't silently ship `fragments[0:2]` from an ambiguous N-fragment pool. Restriction-cloning correctness depends on this.
- **`_load_parts_bin` and `_load_primers` deepcopy on read.** Previous shallow `list(...)` copy let caller mutations of nested `qualifiers` / primer-pair dicts poison the cache for every subsequent reader. Sacred invariant #17 now extends to both.
- **BLASTP DB-build silent skips now `_log.debug`.** Malformed entries / failed translations were dropped without a trace; the failure is now diagnosable from the log.

### Changed

- **Persisted `.dna` and helper-script identifiers are renamed.** Public API for the trademarked binary plasmid format (the popular commercial plasmid editor's `.dna`) now uses generic identifiers (`_iter_commercialsaas_packets`, `_extract_commercialsaas_history_xml`, `_inject_commercialsaas_history`, `ExportCommercialSaaSModal`, `_CommercialSaaSHistoryNode`, etc.). The `.dna` file format magic bytes and the BioPython API contract string are stored hex-encoded as `_COMMERCIALSAAS_COOKIE_MAGIC` and `_BIOPYTHON_DNA_FMT`. User-facing prose says "popular commercial plasmid editor file format". `.dna` import / export / round-trip behaviour is unchanged.
- **Three confirmed-dead functions removed** (~31 lines): `_blast_index_kmers`, `SequencePanel._scroll_to_row`, `SequencePanel._annot_feats_sorted`. No callers in source or tests; verified before removal.
- **`tests/test_commercialsaas_io.py` integration tests** are now gated by the `SPLICECRAFT_DNA_FIXTURES_DIR` environment variable instead of a hard-coded local path, so the suite skips cleanly on machines without the fixtures.
- **CLAUDE.md** documents 8 new pitfalls / invariants (#18–#25) covering the scrub policy, the streaming-decompress contract, response-size caps, sidecar sanitisation, the agent-endpoint cap, the load-json cap, and the excise-2-cut rule.

### Added

- **Traditional restriction-digest + ligation cloning engine** — `_enzyme_cuts`, `_digest_with_enzymes`, `_make_synthetic_fragment`, `_excise_fragment_pair`, `_simulate_traditional_cloning`, and the supporting `_close_circular` machinery. Powers the `ConstructorModal` "Traditional" tab. Wrap-feature aware on circular plasmids; sticky and blunt overhangs handled separately; orientation enumerated for both forward and reverse-complement insert pairings; per-fragment `_split_features_at_cuts` preserves annotation lineage across the cut. Tests in `tests/test_traditional_cloning.py`.
- **Round-trip writer for the popular commercial plasmid editor's `.dna` binary format** — `_write_commercialsaas_dna_bytes` builds a from-scratch `.dna` from a SeqRecord (cookie + DNA + features XML + notes + optional history), `_inject_commercialsaas_history` splices a new `<HistoryTree>` XML into existing sidecar bytes preserving every unhandled packet verbatim, and the construction-history `<HistoryTree>` is modelled as a typed `_CommercialSaaSHistoryNode` tree (XML ↔ Python). The popular commercial editor's free viewer can open the resulting `.dna` files.
- **`_BIOPYTHON_DNA_FMT` constant** — single hex-encoded source of truth for the BioPython SeqIO format identifier used by the `.dna` parser. Replaces scattered string literals.
- **Agent-API endpoints for entry vectors and plasmid status** (`set-entry-vector`, `get-entry-vector`, `set-plasmid-status`, `get-plasmid-status`, plus 8 more parity endpoints), wired to the same code paths the GUI uses so external CLI agents can drive every flow the GUI offers without UI duplication.

### Tests

- +17 regression guards documenting the 2026-05-06 fix date in their docstrings: streaming-bomb rejection, alignment-screen wrap-feature dissect, agent-endpoint size cap (4 cases), NCBI + Kazusa response caps (2), `_excise_fragment_pair` ≥3-cut, `_dna_sidecar_path` traversal / dot-only / NUL / absolute-path (4), `_load_parts_bin` + `_load_primers` deepcopy (2), `_safe_save_json` re-raise + tempfile cleanup (2), `_safe_load_json` size cap.
- Total: 1528 (was 1511, with 4 sample-file integration tests now gated by env var).

---

## [0.5.12.0] — 2026-05-04

### Added

- **Plasmid workflow status field.** Each library entry can now carry a workflow status — `DESIGNING` (purple), `CLONING` (orange), `SEQUENCING` (blue), or `VERIFIED` (green) — set via `PlasmidStatusPickerModal` (5-radio picker, Esc to cancel). Triggered by pressing `s` on a library row in the plasmids view. The status persists across re-saves, mirrors into the active collection through `_save_library`, and survives renames.
- **Status column in the library panel** — dedicated column rendering the status text in its colour, plus a colour-circle prefix on the plasmid name itself for at-a-glance scanning. Rows with no status reserve the same 2-cell prefix slot so name columns stay aligned.
- **Dynamic plasmid-name column width.** Library panel measures the longest plasmid + collection name on every repopulate and resizes both panel and column to fit, clamped to `[12, 30]` cells. Long names no longer clip to 14; absurdly long names still cap so they can't push the map / sidebar off-screen.
- **PyPI update check on launch.** Background `@work` worker hits `https://pypi.org/pypi/splicecraft/json`, compares the published version against the running `__version__`, and toasts a friendly upgrade hint (`pipx upgrade splicecraft`) when a newer release is available. Pure-stdlib (urllib + json), 3 s timeout, 24 h cache in `settings.json` (`last_known_latest` + `last_update_check_ts`), 256 KB response cap, polite UA. Toggle via `Settings → [✓] Check for updates on launch` (persisted as `check_updates`); skipped under tests via the class-level `_skip_update_check` flag.
- New helpers: `_sanitize_plasmid_status`, `_parse_pypi_version`, `_is_newer_pypi_version`, `_fetch_latest_pypi_version`, `_primer_tm_safe` (memoized).

### Changed

- **What's New modal — content trimming + colour overhaul.** Body is now capped at the 3 most recent releases by default (`_WHATS_NEW_MAX_VERSIONS = 3`); previous all-24-versions render was visibly slow on cold open. Footer now points at the GitHub changelog (`https://github.com/Binomica-Labs/SpliceCraft/blob/master/CHANGELOG.md`) for older releases. Dialog colour scheme moved off the loud `$accent` (orange in `dark-ansi`) and onto `$success` (green) for the title, border, every Markdown heading level (H1–H4), inline code spans (`MarkdownBlock > .code_inline`), and links. Cache key upgraded to `(path, mtime)` so an in-session edit to `CHANGELOG.md` isn't masked by a stale render.
- **`[Unreleased]` block in `CHANGELOG.md` folded into `[0.4.4]`** with a leading "catch-up entry" note — covers the features that landed across the 0.2.x → 0.4.x development arc before the per-release changelog convention. The What's New modal also now filters out any non-numeric heading defensively, so future `[Unreleased]` staging during dev won't sneak into the modal.
- **PrimerEditModal performance + hardening.** Per-keystroke Tm calc is memoized via `@lru_cache(512)` on `_primer_tm_safe` so retyping doesn't re-run primer3 thermodynamics; `_seq_changed` now does a single TextArea query and threads the value through both stats line and preview repaint. Bare `except Exception` in `_stats_line` narrowed to `(ImportError, OSError, ValueError, RuntimeError, TypeError)`. Custom 5'-prefix capped at 100 bp (defence against pasted blobs); primer sequence capped at 500 bp on save; preview window capped at 2000 cells (malformed feat coords can't allocate giant cell lists).

### Fixed

- **Pre-compiled regexes** for the changelog heading parser and the IUPAC primer-prefix validator — both were being recompiled on each call (Python's regex cache amortised it, but explicit module-level compilation is clearer and faster on cold paths).

### Tests

- +13 tests covering: plasmid status sanitizer (strict canonical-only acceptance), status persistence through re-save, name-column width cap + floor, `PlasmidStatusPickerModal` boundary, `_parse_pypi_version` strict parser, `_is_newer_pypi_version` comparator, `_primer_tm_safe` bounds + cache hit, `_build_whats_new_body` truncation + GitHub footer + no-truncation footer + `[Unreleased]` filter, oversized custom prefix rejection, oversized primer save rejection. Total: 1350 (was 1337).

---

## [0.5.11.0] — 2026-05-04

### Added

- **5'-add-on workbench in `PrimerEditModal`.** New "Add 5':" row sits between the primer-sequence textbox and the live preview: a curated dropdown of 17 common cloning enzymes (EcoRI, BamHI, HindIII, XhoI, SacI, KpnI, SalI, PstI, NotI, SpeI, XbaI, NcoI, NdeI + Type IIS BsaI/BsmBI/BbsI/SapI), a free-form custom-bases Input (DNA/IUPAC validation), and an `+ Apply` button that prepends the chosen prefix to the primer sequence. Custom prefix takes precedence when non-empty so the user can combine the dropdown's `(none)` with a typed value.
- **Live primer preview** inside the modal — a 4-row mini-rendering of the primer's flap + bound bar aligned to the template binding site, mirroring the seq-panel visualisation. Repaints on every keystroke in the sequence textbox so users see the bound region grow/shrink as they type or apply prefixes. Out-of-template flap bases (5' overhang dangling past a linear plasmid's end) are padded with spaces so the layout stays aligned.
- **What's New modal (`WhatsNewModal`).** Auto-pushed once per version after the splash dismisses; stays quiet on subsequent launches at the same version. Available any time from `File → What's New…` for users who want to re-read the release notes. Body is built from `CHANGELOG.md` at open time, sorted newest-version-first by parsed SemVer components. Scrollable; closes on Escape, `q`, or the Dismiss button. The header reserves space for per-release contributor credits — feature requests and code contributions get visible recognition without users having to dig through git log.
- New `last_seen_version` setting, persisted in `settings.json`, drives the auto-trigger.

### Tests

- +5 tests covering the 5'-add-on workflow: `_build_primer_preview` for fwd / rev / wrap-unsupported scenarios, the EcoRI dropdown round-trip, custom prefix DNA/IUPAC validation.
- +6 tests for the What's New modal: CHANGELOG section parser round-trip, version sort key, body composition orders newest-first, auto-push fires after splash on version change, auto-push skipped when version already seen, modal-boundary check at the 160×48 baseline.

---

## [0.5.10.0] — 2026-05-04

### Added

- **Primer-specific editor (`PrimerEditModal`).** Opens when a `primer_bind` feature is activated via Enter on the sidebar, double-click on a sidebar row, or Enter on the seq panel with a primer selected. Read-only by default like `FeatureEditModal`; `Edit` button unlocks the form. Edit fields: name, full primer sequence (5'→3'), strand, notes. Live stats line updates as the user types: length / GC% / Tm (via primer3, lazy-imported). Save round-trips through the `/primer_seq` qualifier so the seq-panel re-renders the bound + flap visualisation with the new bases. Position is intentionally NOT editable from this modal — relocation goes through delete + re-add (same trade-off as `FeatureEditModal`).
- **Type-aware dispatch in `_open_feature_editor`.** Primer features land in `PrimerEditModal`; other features land in `FeatureEditModal`. Each path opens for the EXACT `idx` passed in — so when a user clicks one feature out of an overlapping stack, the editor opens for THAT feature, not for any feature it shares column-space with. Verified via three tests covering primer dispatch, non-primer dispatch fallback, and the no-leak invariant on identically-positioned overlapping CDSs.

### Tests

- +5 tests in `test_smoke.py`: primer-modal dispatch on a `primer_bind` feature, fallback dispatch on a non-primer feature, idx-specific opening on overlapping CDSs (no leak), end-to-end primer save round-trip through the `/primer_seq` qualifier, plus `PrimerEditModal` boundary check at the 160×48 baseline terminal.

---

## [0.5.9.1] — 2026-05-04

### Fixed

- **Wrap-primer bound bases overflowed past the half's column range.** A primer whose bound region crossed the origin (e.g. `start=95, end=5` on a 100-bp plasmid) got split by `_feats_in_chunk` into a tail half + head half, but `_paint_primer_bound_bar` wrote ALL of the bound's bases starting at each half's left edge — so a 10-bp wrap primer painted `AAAAA▶AAAA` (10 chars) into the head half's 5-cell window. Now the painter inspects `_orig_start` / `_orig_end` (stamped by `_feats_in_chunk` on each half) and slices `_primer_seq[flap_len:]` so the tail half holds the FIRST bases and the head half holds the LAST. Arrow suppression is symmetric: only the half owning the primer's 3' end paints the arrow (head for fwd, tail for rev).
- **Full-binding primers (primer_seq present, no flap) now show their bases inline** with the strand instead of falling back to the legacy `▒▒▒▒` block fill. `_primer_seq` and `_bound_len` are stamped on every `primer_bind` feature whose qualifier is set, regardless of flap presence; the renderer dispatches to the bases-inline painter on the bound row when `_primer_seq` is available, and uses the floating-flap row only when `_flap_bases` is also set. Full-binding primers keep their name label on the row above the bar.

### Tests

- +2 regression tests in `test_smoke.py`: `test_wrap_primer_bound_bases_dont_overflow` exercises the head-half slicing directly with a synthesised wrap primer; `test_full_binding_primer_renders_bases_inline` verifies the bases-in-bar painter fires for a primer with `_primer_seq` but no flap.

---

## [0.5.9.0] — 2026-05-04

### Added

- **Partial-binding primer visualisation in the seq panel.** Primers added to the map from the library now carry the original 5'→3' sequence as a `/primer_seq` qualifier. When the primer is longer than its bound region (typical for cloning primers with restriction-site / Gibson-overhang 5' tails), the seq-panel renders the **bound bases** inline with the strand and the **flap bases** on a floating segment one row farther from the strand. The bar's primer-color background spans both rows so the eye reads them as one continuous primer; the flap is offset horizontally so it never vertically overlaps the bound region. Forward-primer flap floats UP-and-LEFT; reverse-primer flap floats DOWN-and-RIGHT (mirror geometry).
- **Hybridization parameter `min_primer_binding`** (default 15 bp) added to `settings.json` — minimum contiguous binding length below which a primer is flagged as weak. Range-checked at hydrate (1-60 bp inclusive); a hand-edited settings entry that smuggles a non-int / out-of-range value falls back to 15. Surfacing in the Settings menu + a per-primer warning glyph follow in the next iteration; the field is wired through now so the data model is in place.
- Rendering: bound bar uses 9 cells per 8 bp (was 8 — the arrow now takes its own extra cell beyond the bound region's `[start, end)` range so every bound base stays visible). The arrow extends one cell past the bound bar (col `end` for fwd, col `start - 1` for rev). Other features sharing the arrow's column won't collide visually because the arrow paints last in the row.

### Tests

- +3 tests in `test_smoke.py`: forward/reverse primer flap data computed correctly on the parsed feat dict (`_flap_bases`, `_flap_start`, `_flap_end`, `_flap_len`, `_bound_len`); full-binding primers (no flap) skip the extra fields entirely; end-to-end seq-panel render contains the flap bases at the expected columns.

---

## [0.5.8.1] — 2026-05-04

### Added

- **Entry-vector banner on `DomesticatorModal`.** The vector chosen for the active grammar (set in Grammar editor → Entry vector) is now also surfaced at the top of the Domesticator with a `Change…` button — mirrors the Constructor banner so users designing L0 parts can confirm at-a-glance which destination plasmid the part will land in. Auto-refreshes when the cloning grammar changes via the existing dropdown so a switch from `gb_l0` (FFE 1) to `moclo_plant` (pAGM4673) updates the banner without leaving the modal.

---

## [0.5.8.0] — 2026-05-04

### Added

- **Per-grammar entry-vector assignment.** Each cloning grammar (Golden Braid L0, MoClo, custom) can now have a canonical destination plasmid (e.g. pUPD2 for GB L0, pAGM4673 for MoClo L1). Set via the **Grammar editor** (a new "Entry vector" row near the top with `Pick from library…` / `Open file…` / `Clear` buttons) and surfaced as a banner at the top of the **Constructor modal** (`Entry vector: <name> (<size> bp)  [Change…]`). The Change button on the constructor jumps directly into the grammar editor for the active grammar.
- **Storage**: new `entry_vectors.json` file (envelope schema v1, atomic save via `_safe_save_json` like every other persisted library). Each entry embeds the full GenBank text rather than a library-id reference so the vector survives library renames / deletes. Schema: `{grammar_id, name, size, source ("library:<id>" | "file:<path>"), gb_text}`. Editable for built-in grammars too — entry vector is grammar-scoped meta, not part of the canonical (immutable) grammar definition.
- New helpers: `_load_entry_vectors`, `_save_entry_vectors`, `_get_entry_vector(grammar_id)`, `_set_entry_vector(grammar_id, vector | None)`. Type-strict (non-string grammar_id silently rejected, mirroring the `_sanitize_*` family). Hooked into `_check_data_files` for startup corruption detection + .bak recovery.

### Changed

- **`FeatureEditModal` layout fix.** Replaced the `height: 90%` rule that always inflated the dialog to ~43 rows (leaving a big vertical gap below the form) with `height: auto; max-height: 38`. The dialog now hugs its content, while the sequence + notes textboxes carry their own scrollbars (sized at 4 rows each — the modal-boundary check enforces fit on a 48-row terminal). Inline position row (`Position: 100..400 (300 bp)`), `border_title` on the sequence + notes widgets to drop the redundant external labels, body wrapped in a `ScrollableContainer` only as a fallback so tiny terminals stay reachable.

### Tests

- +4 entry-vector tests in `test_smoke.py`: `_set_entry_vector` round-trip with multi-grammar separation, type-strict rejection of bad `grammar_id`, the Grammar editor's entry-vector row renders + is enabled even on built-ins, and `_commit_entry_vector` persists through `_get_entry_vector`.

---

## [0.5.7.0] — 2026-05-04

### Performance

Three render-path optimizations targeting the user-perceived sluggishness in fullscreen panel modes (F1-F5) and modal dialogs on older WSL2 hardware:

- **Skip redundant `Static.update()` in `SequencePanel._refresh_view`** — when the cache key is unchanged, both the rebuild AND the push are now skipped. Previously the push fired on every call, costing ~18 ms per redundant repaint on a 45-row fullscreen seq panel because Textual's `Static.update` triggers a full layout pass even with an unchanged renderable. Tracked separately as `_pushed_view_key` so cache invalidations (e.g. connector toggle, restriction overlay change) still force the next call to repush.
- **Memoize `textual.style.Style.from_rich_style`** — profiling on a 5 kb plasmid in fullscreen seq mode showed 87 % of every cursor-move's wall-clock time inside Textual's Rich-Text-to-Content conversion, dominated by 912 `from_rich_style` calls per repaint. The conversion is pure within a single app run (Rich `Style` is frozen-hashable; `console` is the singleton App console), so memoizing on the Rich Style hash with a 2048-entry LRU saves ~2 ms per cursor move and ~30 ms per cold PlasmidMap render. Patched at module-import time near the `textual.style` import. As a happy side-effect the test suite itself runs ~30 % faster (rendering shows up across many widget tests).
- **`ColorPickerModal` xterm grid: 256 Buttons → 1 Static (`_XtermColorGrid`).** The picker used to mount 256 individual cell Buttons + iterate them in `on_mount` to set per-cell `styles.background`; on a T480s baseline that pushed the modal-open latency to ~2 s. Replaced with a single `Static` subclass that renders the entire 256-color grid as one Rich Text canvas (3 spaces per cell with a coloured background) and hit-tests clicks via integer math against the widget's region — three orders of magnitude fewer widgets, modal-open latency drops to ~490 ms (4.1× faster). Drag-preview behaviour is unchanged: `on_mouse_down` / `on_mouse_move` still drive the live preview, just routing through the new `cell_at(x, y)` helper instead of a `get_widget_at` widget-tree lookup.

Measured on a T480s baseline plasmid (5 kb, 80 features), 50 sustained cursor moves:

| Mode | Before | After | Speedup |
|---|---|---|---|
| Multi-panel (F5) cursor move | 2.91 ms | 1.39 ms | **2.1×** |
| Seq-panel only (F4) cursor move | 11.44 ms | 3.53 ms | **3.2×** |
| PlasmidMap cold render (F2 fullscreen) | 39 ms | 8 ms | **4.8×** |
| Seq panel warm `_refresh_view` (no input change) | 18 ms | 0.1 ms | **180×** |
| ColorPickerModal push + settle | 2025 ms | 491 ms | **4.1×** |
| Test suite wall time (no functional change) | 256 s | 183 s | 1.4× |

The 180× win on warm `_refresh_view` is what makes holding an arrow key feel snappy in fullscreen seq mode — every keystroke triggered the redundant `Static.update` cycle even when the cache was warm. The cumulative effect across selections, scroll, hover, and resize is a noticeably less choppy app on slower hardware.

### Hardening

- **`/note` qualifier sanitization (`_sanitize_note`).** New helper strips `\x00..\x08`, `\x0b..\x1f`, and DEL (preserving `\t` and `\n` so multi-paragraph Markdown round-trips), caps at 8 KB, and is type-strict (a JSON dict / int payload becomes empty rather than `str()`-coerced — same convention as `_sanitize_label`). Wired into `FeatureEditModal._on_save` so user-typed notes can't smuggle ANSI escape sequences into the `.gb` export, and into `_apply_feature_edit` as defence-in-depth for non-modal call paths (tests, future agent-API endpoint).
- **Defence-in-depth on the read path.** `_open_feature_editor` now also runs sanitization when extracting notes + sequence from a freshly-opened SeqRecord. A malicious `.gb` whose `/note` qualifier or sequence body carries terminal-escape bytes can no longer reach the modal's Markdown widget or read-only sequence TextArea unfiltered. `Bio.Seq` doesn't enforce a DNA alphabet, so the same `_CONTROL_CHARS_RE` filter applied to labels now scrubs the sequence display too. +3 regression tests cover the sanitizer behaviour, the read-path notes path, and the read-path sequence path.

---

## [0.5.6.0] — 2026-05-04

### Added

- **Feature editor modal (`FeatureEditModal`).** Opens read-only by default — every input (label, type, strand, color, notes) is `disabled` so a stray click can't mutate the record. The user presses **Edit** to unlock the form, then **Save** to commit (or **Cancel** to discard). Position is shown but never editable from this modal — wrap-feature invariants (CLAUDE.md sacred #5/#8/#9) make that path significantly more involved than the safe label/type/strand/color/notes edits, so position changes still flow through delete + re-add.
- **Sequence box + notes box.** The body now includes:
  - A **read-only sequence TextArea** (8-row scrollable) showing the feature's 5'→3' bases, wrap-aware so a feature spanning the origin renders its tail + head as a contiguous string (extracted from the SeqRecord at open time, not stored on the modal).
  - A **notes / references field** that round-trips through the standard GenBank `/note` qualifier. Renders as a Markdown widget in view mode (clickable URLs and `[text](url)` links) and swaps to a TextArea in edit mode for raw Markdown editing. Multi-paragraph notes (separated by blank lines) are split into one `/note` qualifier per paragraph so they round-trip cleanly through `.gb` files via SeqIO.
- **Three triggers** all funnel through the same `PlasmidApp._open_feature_editor(idx)`:
  1. **Enter** on a row in the feature sidebar (priority binding pre-empts `DataTable.action_select_cursor` so it actually fires on a resting cursor).
  2. **Double-click** on a sidebar row (`Click.chain >= 2` captured in `_on_table_click` and consumed in `_row_selected`, which then posts `RowOpened` instead of the highlight-only `RowActivated`).
  3. **Enter** while the SequencePanel has focus and the plasmid map has a selected feature.
- **Layout fix.** Title docks top, action buttons (`Edit` / `Save` / `Cancel`) and status row dock bottom — both **always visible** regardless of body height. The form fields, sequence box, and notes box live in a `1fr` ScrollableContainer in between, so dense content scrolls inside the dialog instead of pushing the buttons off-screen. Resolves the "buttons out of viewport" bug from the prior layout, where `height: auto` on the dialog combined with `max-height: 28` on the body let the modal grow past the visible area on certain terminal sizes.
- Save flow mirrors the agent-API `_h_update_feature` endpoint so the UI and the API can't drift — both rebuild the SeqRecord via `deepcopy` + per-feature mutation, push undo, and refresh all panels. Color persists via the de-facto-standard `ApEinfo_fwdcolor` / `ApEinfo_revcolor` qualifiers (used by Benchling and the popular commercial plasmid editor); notes via the standard GenBank `/note` qualifier.

### Tests

- +1 modal-boundary case for `FeatureEditModal` to verify it fits in the 160×48 baseline terminal (now exercising the new sequence + notes args).
- +10 tests in `test_smoke.py`: opens-read-only, Edit-unlocks-the-form, Save-applies-edits (label change round-trips through the SeqFeature qualifiers), Cancel-discards-edits, sequence-box-shows-feature-bases, wrap-feature sequence assembles tail + head, notes round-trip through `/note` qualifier (multi-paragraph splits), seq-panel Enter on a selected feature opens the modal, seq-panel Enter without a selection no-ops, sidebar `action_open_feature_at_cursor` opens the modal.

---

## [0.5.5.3] — 2026-05-04

### Added

- **Natural-order sort in the plasmid library and collections list.** Plasmids named `pBin1`, `pBin2`, …, `pBin10`, `pBin20` now display in human-readable numeric order instead of the lexicographic `pBin1, pBin10, pBin2, pBin20`. New `_natural_sort_key` helper splits each name into alternating text + integer runs and uses `(0, str)` / `(1, int)` discriminator tuples so mixed-prefix names (`5kb_backbone` vs `pBin1`) compare without raising on cross-type tuple comparison. Applied to both `_repopulate_plasmids` and `_repopulate_collections`.

### Performance

- **Cold-launch import time cut by ~33 %** (≈ 180 ms saved on a T480s baseline). `Markdown` is no longer imported eagerly at the top of `splicecraft.py` — it's lazy-imported inside `HelpModal.compose` and `AlignmentScreen.compose`, the only two places that use it. The eager import was pulling `markdown_it`, `pygments`, and `rich.markdown` (~125 ms cumulative dependency cost), penalising every `splicecraft` invocation even though the help modal opens only on `?` and the alignment viewer is rare. Profiled top-level cumulative import time dropped from ~558 ms to ~327 ms; first user-visible splash frame correspondingly comes up sooner.

### Audit findings (no-action)

- `Bio.SeqIO` (~241 ms): already lazy-imported inside fetch / open / save helpers — paid only when the user actually opens a file. No further win available.
- `pyhmmer` (~53 ms), `primer3` (~9 ms): already lazy.
- `http.server` + `socketserver` (~24 ms cumulative): used only when the agent-API is opted in via `--agent-api`. Marginal win, would require restructuring the `_AgentRequestHandler` / `_AgentAPIServer` classes — deferred until the saving justifies the surgery.
- Splash screen `_compose_splash` is ~10 ms per frame; animation runs at 25 FPS. Not on the critical path to first-paint.

### Tests

- +5 tests in `test_smoke.py` covering `_natural_sort_key` directly (numeric ordering, mixed prefix, no-digits fallback, digit-prefix mixed types) and an end-to-end check that the LibraryPanel DataTable lists plasmids in natural order after they're added in random order.
- Updated `test_delete_collection_via_panel` to look up the row by collection name instead of relying on insertion order — collections now sort alphabetically.

---

## [0.5.5.2] — 2026-05-04

### Fixed

- **Panel focus shortcuts moved from Alt+N to F1-F5.** Alt+digit was eaten by Windows Terminal / iTerm2 / GNOME Terminal for tab-switching before reaching the app — same root cause as the Ctrl+digit failure in 0.5.5.0 (terminals intercept the keystroke before Textual sees it). Settled on `F1`-`F5`: function keys send dedicated CSI/SS3 sequences that no terminal hijacks. HelpModal + toast hints updated; the `pilot.press` regression test now drives F-keys.

---

## [0.5.5.1] — 2026-05-04

### Fixed

- **Panel focus shortcuts moved from Ctrl+N to Alt+N.** Most terminals don't emit a distinct byte sequence for `Ctrl+1` / `Ctrl+3` / `Ctrl+4` / `Ctrl+5` — only `Ctrl+@` / `A-Z` / `[ \ ] ^ _ ?` get unique control bytes, so Ctrl+digit reaches the app as a bare digit and the binding silently never fires. Swapped to `Alt+1` … `Alt+5` (sends `ESC <digit>` cross-terminal reliably). HelpModal updated; toast hint updated. Added an end-to-end `pilot.press("alt+N")` regression test so the keystroke→action wire is enforced, not just the action methods.

---

## [0.5.5.0] — 2026-05-04

### Added

- **Linear viewport "flag" layout (Settings → Linear layout).** Alternative to the default centered layout: features stack into greedy first-fit lanes ABOVE (forward) and BELOW (reverse) a thin rail, each with a single-column stem (`│`) connecting feature-midpoint to rail. Forward heads use `▶`, reverse `◀`. Designed for densely-annotated regions where the centered layout's shared 2-row strip causes overlap. Toggleable via Settings menu and persisted to `settings.json` as `linear_layout` (`"centered"` default | `"flag"`). The two layouts are interchangeable — same zoom + pan + click-target conventions; click hit-testing audited on both layouts.
- **Panel focus mode (Ctrl+1 … Ctrl+5).** Collapse the 4-panel layout down to a single panel for focused work: `Ctrl+1` library only, `Ctrl+2` plasmid map only, `Ctrl+3` feature list only, `Ctrl+4` sequence panel only, `Ctrl+5` restores the multi-panel layout. The remaining panel fills the freed space — Library / Sidebar widths and the SequencePanel height are overridden to `1fr` (and snapshotted in `_panel_dims` so Ctrl+5 puts them back). `self.refresh(layout=True)` after each transition so live terminals see the swap immediately. All five bindings are `priority=True` so they fire even when an inner Input or DataTable holds focus; `check_action` blocks them on modal screens. Documented in the `?` Help modal under "Layout".

### Tests

- +4 tests for the flag-layout in `test_smoke.py`: glyphs, default-is-centered, `action_toggle_linear_layout` round-trip + settings persistence, and overlapping-feature multi-lane packing.
- +7 tests for panel focus mode covering each `action_focus_panel_*` action, the seq-panel "hide top-row" path with explicit height-fills-screen check, the restore-everything path including the seq-panel height roundtrip, and a chained `Ctrl+1 → Ctrl+2 → Ctrl+3 → Ctrl+5` to verify the snapshot logic. Cumulative: 1,291 tests.

---

## [0.5.4.0] — 2026-05-03

### Added

- **Linear plasmid-map redesign — single-lane, backbone-centered.** Features now render in one strip that runs through the middle of the backbone line: 2-row arrows with corner-triangle heads (`◥/◢` forward, `◤/◣` reverse) sitting astride the backbone. Forward and reverse share the same row pair; direction is encoded purely by which end the arrowhead lands on. Cleaner at a glance, and lets the eye scan a slice without hopping lanes.
- **Linear-view zoom + pan.** New `_linear_zoom` and `_linear_offset_bp` reactives on `PlasmidMap`. `+`/`=` zoom in 1.5×, `-` zoom out, `0` reset, `[`/`]`/`←`/`→` pan in linear mode (preserving rotate semantics in circular). The renderer always paints only the **visible bp range** — naturally implements a fog-of-war for large records.
- **Auto-fog for large records.** Plasmids longer than `_LINEAR_LARGE_BP = 100,000` open with the linear viewport zoomed in to a `~50,000 bp` window, so the user gets a readable slice instead of an unreadable strip. User can `0` to reset or `-` to zoom back out.
- **Lazy chunk rendering in the SequencePanel.** `_build_seq_text` now accepts a `viewport_y_range` and emits blank-line placeholders for chunks outside the visible scroll window. The outer `_view_cache_key` includes a quantized viewport tuple, and `SequencePanel.on_mount` watches the inner ScrollableContainer's `scroll_y` to fire a refresh when the user crosses a chunk boundary. **Result: 5 Mb chromosome first-render drops from ~30 s to ~50 ms; cursor refreshes on a 100 kb plasmid drop ~100×.**
- **Restriction-site scan cache.** `_scan_restriction_sites` is now a thin wrapper over `_scan_restriction_sites_impl`, memoising results in a 4-entry LRU `_RESTR_SCAN_CACHE` keyed on `(id(seq), min_recognition_len, unique_only, circular)`. **Result: `r`-toggle on a 5 Mb record drops from ~3 s to ~5 µs after the first scan.** Auto-invalidates on edits since `_rebuild_record_with_edit` allocates a fresh SeqRecord.
- **Sorted-by-start feature index.** `PlasmidMap._feats_by_start` is built in `load_record`; the linear renderer uses bisect to find the upper bound of visible features and walks only those, instead of iterating every feature. Negligible cost on small plasmids; decisive on multi-thousand-feature WGS contigs.
- **`LargeFileConfirmModal`.** A `File → Open` on a `>5 MB` file pushes a confirm modal with **No focused by default** and `Yes, load` styled as a warning. Threshold respects `_LARGE_LOAD_DISK_BYTES` (5 MB on disk) and `_LARGE_LOAD_SEQ_BP` (200 kb parsed). Replaces the prior two-click inline warning so a stray Enter bails out of an accidental large-file load instead of committing to it.
- **Plasmid-load topology default.** Records carrying `topology=linear` (PCR products, sequencing fragments, mitochondrial linear DNA) open in linear view; everything else defaults to circular. `map_mode` is no longer persisted across sessions — every plasmid load re-derives the default from the record itself.
- **Bulk-import progress bar.** `NewCollectionModal` now runs the import in a `@work(thread=True)` worker with a determinate `ProgressBar` and per-file ticker (`ok  filename.gbk  (37/47)` / `FAIL  …`). UI stays responsive even on a 500-plasmid archive. Cached on the modal instance so the caller's `_picked` callback skips the foreground re-import.

### Hardening

- **Clean shutdown.** `main()`'s `finally` block now also catches `KeyboardInterrupt`, cancels pending Textual timers, and explicitly calls `logging.shutdown()` so rotating-file log handlers flush before process exit. The agent-API HTTP server already shut down via `_stop_agent_api` (and removed its token file); `KeyboardInterrupt` no longer dumps a stack trace on its way out.

### Changed

- **`PlasmidMap.on_click` and friends use smallest-enclosing feature** for both circular and linear paths (already in 0.5.3.0; reaffirmed by the linear redesign).
- **HelpModal** documents the new linear-view zoom + pan keys (`+`/`-`/`0`).

### Tests

- +12 new tests across `test_smoke.py` and `test_modal_boundaries.py`: linear corner-triangle render, zoom in/out, pan-clamping, auto-fog target window, zoom-no-op-in-circular, topology-driven default view, restriction-scan cache identity / separation / LRU eviction, sorted-by-start index, lazy chunk rendering speed budget, `LargeFileConfirmModal` boundary check. Cumulative: 1,280 tests.

---

## [0.5.3.0] — 2026-05-03

### Added

- **Plasmidsaurus alignment skeleton** — `File → Align sequencing run (Plasmidsaurus .zip)…` opens a directory-tree picker that highlights `.zip` archives lime-green; click one to list every `.gbk` / `.gb` / `.genbank` member inside, pick a target plasmid from the active collection, click Align. A full-screen `AlignmentScreen` shows the pairwise result: identity %, score, mismatch / gap counts, parallel target / query rows with mismatches in red, gaps as `─`, and a feature-annotation lane between the strands so it's immediately obvious whether a mismatch lands inside a CDS. Helpers (`_list_gbk_members_in_zip`, `_extract_gbk_member`, `_pairwise_align`) are size-capped (500 MB zip / 50 MB member / 200 kb per-side alignment) and reusable from the agent API or future Plasmidsaurus-account API tab.
- **Settings menu** — new tab in the menu bar between File and Edit. Currently surfaces "Show feature hover tooltips" and "Click debug echo (Alt+M)" as boolean toggles; designed for easy expansion (append a `(label, action)` tuple in `open_menu`'s `Settings` entry).
- **Persistent user preferences** — `show_feature_tooltips`, `click_debug`, `show_restr`, `restr_unique_only`, `restr_min_len`, `show_connectors`, and `map_mode` now persist across sessions via `settings.json`. Each `action_toggle_*` writes through `_set_setting`; `PlasmidApp.compose()` hydrates the in-memory mirror at startup. Defensive: `restr_min_len` falls back to 6 if a hand-edited settings.json carries a non-(4|6) value.
- **Hover tooltips on feature bars + labels** — both plasmid map and sequence-panel lane art surface a `Type Label / start..end bp (strand) · length bp / [optional /note or /product]` popup on hover. Wrap-aware (shows `951..1000, 1..50` style for origin-spanning features). Toggle off via the Settings menu. Skipped during drag so selection gestures don't flicker.
- **Shift / Ctrl + click feature → extend selection** — works on the plasmid map, sequence-panel lanes, and sidebar rows. Anchor stays put across chained extensions (click A, ctrl-click B, ctrl-click C → A through C, not B through C). Smallest-enclosing feature wins on nested clicks so an inner annotation anchors at its own start, not the surrounding CDS's. **Ctrl is offered as a synonym for Shift** because many terminals (xterm, macOS Terminal, GNOME Terminal) intercept Shift+click for native text-selection so the click never reaches the app — Ctrl+click is the reliable cross-terminal default. Documented in the help modal.
- **Click-debug toast** (`Alt+M`) — every click in the map / seq-panel / sidebar posts a notification echoing the modifier state (`shift=False  ctrl=True`), so users on terminals that swallow Shift+click can confirm what arrives. After 4 modifierless clicks the modal surfaces a one-time hint pointing at Ctrl+click.
- **Linear plasmid map redesign** — features now render as 2-row cell-based block bars with corner-triangle arrowheads (`◥/◢` forward, `◤/◣` reverse) instead of the old single-row braille arrows, mirroring the sequence-panel's per-feature footprint. Single-column features still render visibly (arrowhead-only). Restriction sites moved to the gap row adjacent to the backbone via cell glyphs (`─`) so they no longer collide with lane-0 feature rows.

### Fixed

- **Shift+Arrow on a feature-clicked selection collapsed to ~half the feature.** Pre-fix, the cursor was at the click bp (often mid-feature) and `_sel_anchor` was at the feature's 5' end, so the first Shift+Arrow computed `(min(anchor, cursor+1), max(anchor, cursor+1)+1)` — selection collapsed to anchor … one-past-cursor. Now the cursor snaps to the **free end** (opposite the anchor) before stepping by 1 bp, matching every text editor's selection-extend convention.
- **Nested-feature clicks resolved to the wrong feature.** Both `PlasmidMap._feat_at` (circular) and `_feat_at_linear` returned the first feature whose bp range contained the click; clicking an inner annotation routed to the surrounding outer feature, anchoring shift+click extends from the wrong span. Both now return the smallest-enclosing feature, mirroring the sequence-panel's existing fallback.

### Tests

- +20 new tests across `test_smoke.py` and `test_modal_boundaries.py`: pairwise-align engine + edge cases, zip ingestion + size-cap protection, persistence hydrate / fall-back, Plasmidsaurus modal flow with directory-tree selection, shift+arrow boundary fix, ctrl-as-synonym, click-debug toggle, hover-tooltip format / wrap / persistence, settings tab presence + position, linear-view corner-triangle render. Cumulative: 1,264 tests.

---

## [0.5.2.0] — 2026-05-03

### Added

- **Bulk import (GenBank or popular commercial plasmid editor format)** — clicking `+` on the LibraryPanel collections view opens a redesigned `NewCollectionModal` with an embedded `DirectoryTree`; pick a folder, click "Create", and every `.dna` / `.gb` / `.gbk` / `.genbank` file inside is loaded into a fresh collection. Per-file failures isolated; notify summary calls out counts. Designed so an archive from the popular commercial plasmid editor migrates in one shot.
- **Headless bulk-import CLI** — `scripts/bulk_import.py` is a thin wrapper around the same `_bulk_import_folder` core for very large archives / CI / automation.
- **Min-size guard on launch** — `main()` checks `shutil.get_terminal_size()` before `app.run()`; below 100×30 SpliceCraft prints a friendly resize-and-retry message and exits with code 2 rather than rendering a clipped UI.
- **Agent-API parity** — eight new endpoints so external CLI agents can drive every flow the GUI offers:
  - `add-current-to-library` (Ctrl+Shift+A equivalent)
  - `create-collection` / `delete-collection` / `rename-collection` / `set-active-collection`
  - `bulk-import-folder` (server-side folder import into a target collection)
  - `blast` (BLASTN / BLASTP against the user's collections; mirrors the GUI BlastModal)
  - `hmmscan` (HMMER 3 profile scan via pyhmmer)

### Hardening

- **Token-comparison timing oracle closed** — `_AgentRequestHandler._check_token` now uses `secrets.compare_digest` instead of `==`, eliminating the per-byte timing leak that a local-process attacker could have exploited to recover the bearer token byte-by-byte.
- **Token-file create race closed** — `_start_agent_api` now writes the token via `os.open(..., O_CREAT | O_EXCL, 0o600)` to a `.tmp` and `os.replace`s it into place, so the token file is mode 0600 from creation. The prior `write_text` + `chmod` sequence left the file briefly readable under the default umask (0644).
- **Type-strict sanitisers** — `_sanitize_label` / `_sanitize_feat_type` / `_sanitize_accession` / `_sanitize_path` now reject non-string payload values (dict, list, int, None) instead of silently coercing via `str()`. A JSON `{"name": {"x": 1}}` to `create-collection` no longer becomes a collection literally named `"{'x': 1}"`; it returns 400.
- **Numeric overflow on float `Infinity` / `NaN` closed** — new `_coerce_int` helper rejects `float('inf')` and `float('nan')` with a clean 400, replacing the implicit `OverflowError → 500` path that bit `int(payload["max_hits"])` and equivalents. All existing `int(payload[...])` sites also widened their except-tuple to include `OverflowError`.
- **Dispatcher defends against non-dict bodies** — `_AgentRequestHandler._handle` normalises any body that isn't a dict (including `None`, lists, scalars) to `{}` before handing off to handlers, removing a class of `AttributeError on .get()` crashes.
- **Bulk-import per-file isolation** — `_bulk_import_folder` catches `OSError` / `PermissionError` on `iterdir`, `is_file`, and `stat` calls; folders that don't exist or can't be read return a single folder-level failure rather than crashing. Per-file size cap (`_BULK_IMPORT_MAX_BYTES = 50 MB`), zero-length-sequence skip, and Biopython `struct.error` rewrap (truncated `.dna` files) all surface as friendly per-file failures.
- **Display-name sanitisation** — `_record_to_library_entry` strips control chars (`\n`, `\t`, NUL) from the source filename and caps display names at `_BULK_IMPORT_MAX_NAME_LEN = 256` chars.
- **Markup-injection prevention** — LibraryPanel cells render via `Text(name)` (opaque to Rich's markup parser); `notify` calls in the bulk-import callback use `markup=False`; the modal "Selected: …" label escapes the path via `rich.markup.escape`. A folder named `[red]EVIL[/red]` in the picker now renders as the literal string instead of injecting style.
- **Modal-input normalisation** — `CollectionNameModal` and `NewCollectionModal` route typed names through the same `_normalize_collection_name` helper the agent API uses (strip control chars, trim, cap length).

### Changed

- **README rewrite** — leads with capability and robustness; new dedicated "Robustness is a feature" section documenting atomic writes, sacred invariants, no-external-blast install, hardened input boundaries, and bulk-import isolation. Maintainer narrative ("actively maintained by a practicing bioengineer who uses it as their primary day-to-day tool") added in the hero block and reinforced in a closing Maintenance section.
- **CLAUDE.md trimmed** from 396 → 89 lines: kept the ten sacred invariants and seventeen pitfalls, dropped per-section subsystem walkthroughs, line-range tables, and per-file test tables (all derivable from the source). Updated stale claims (line count, latest version).
- **conda-recipe** brought current — version bumped from 0.2.2 → 0.5.2.0, dropped pLannotate from the description, added `pyhmmer ≥ 0.12` and `splicecraft-cli` entry point. Recipe README de-personalised (no hardcoded `/home/seb/...` paths).

### Removed

- Stale `screenshot.jpg` (superseded by `splicecraftScreenshot.png`); pyproject sdist include now ships the canonical `splicecraftScreenshot.png` + `splicecraftLogo.png`.
- Dead `# pLannotate integration removed —` comment block in `splicecraft.py` (removal predates 0.4.0; the marker was just clutter).
- Legacy untracked user-data files from the repo root (`parts_bin.json`, `plasmid_library.json` + `.bak`, `primers.json` + `.bak`) — pre-`_DATA_DIR` artifacts; the one-shot migration in `splicecraft.py` already moved equivalents into the user data dir on first run.

### Tests

- **+36 hardening tests** across three sweeps (1,197 → 1,233): `TestBulkImportHardening`, `TestNewCollectionModalFlow`, `TestTokenHardening`, `TestNewLibraryEndpoints`, `TestNewSearchEndpoints`, `TestAdditionalAgentHardening`, `TestTypeStrictSanitisation`, `TestNumericCoercionHardening`, `TestRequestDispatcherHardening`. Every adversarial input class (path traversal attempt, oversized file, empty sequence, control-char filename, markup-bearing filename, JSON `Infinity`/`NaN`, dict-as-string-field, non-dict body) has at least one regression guard.

---

## [0.5.1.2] — 2026-05-01

### Changed

- **HelpModal** (`?` key) now renders via Textual's `Markdown` widget instead of a `Static` with manual `[bold]…[/]` markup. Body is structured as Markdown tables (one per topic group) so users can drag-select a key combo to copy it. Added missing post-0.5.1.0 keybinds (Ctrl+B BLAST, Ctrl+N New Plasmid, Ctrl+A select-all, Ctrl+P primer design, Ctrl+Q quit).

---

## [0.5.1.0] — 2026-05-01

Versioning switched to 4 components (MAJOR.MINOR.PATCH.MICRO) to allow finer-grained micro-releases without burning patch numbers.

### Added

- **BLAST modal (`Ctrl+B`)** — three-tier similarity search against the user's plasmid collections:
  - **BLASTN** (DNA → DNA) and **BLASTP** (protein → protein) default to a `pyhmmer`-backed engine (HMMER 3 in-process via `nhmmer` / `phmmer`); a hand-rolled pure-Python BLAST stays in tree as a fallback for very short queries (< 20 bp DNA / < 6 aa) where HMMER's profile builder won't bite.
  - **HMMscan** reads any HMMER 3 `.hmm` / `.h3m` / `.h3p` profile file directly via `pyhmmer.hmmer.hmmscan`; lazy file read so Pfam-scale (~1 GB) databases don't pre-fetch into RAM.
  - DB build + search run in a `@work(thread=True)` worker so the UI stays responsive on a 50-plasmid index.
  - 4-entry LRU DB cache, auto-invalidated by `_save_collections`.
  - HMM database path persists in `settings.json` across sessions.
- **New Plasmid modal (`Ctrl+N`)** — paste a sequence, optionally name it + set topology, then commit via plain Create / "Annotate from library" (substring match) / "Annotate via BLAST" (BLASTN against all collections; ≥ 90 % identity hits become `misc_feature` annotations).
- **Help modal (`?`)** — full keyboard-shortcut reference; dismisses on any key.
- **`Ctrl+A`** — select the entire plasmid sequence for clipboard copy.
- **`Ctrl+Q`** — Quit (replaces `q`, which is too easy to type by accident).
- **Footer keys**: `f`, `Ctrl+O`, `Ctrl+S`, `Ctrl+N`, `Ctrl+A`, `Ctrl+F`, `Ctrl+P`, `Ctrl+B`, `Ctrl+Q`, `?` show in the bottom row.
- **`pyhmmer ≥ 0.12`** added as a hard runtime dependency (wheels ship HMMER 3 source pre-compiled — no system-package install).

### Changed

- Runtime dep floors bumped: `textual ≥ 8.2.5`, `platformdirs ≥ 4.9`, `pyhmmer ≥ 0.12`. Dev deps: `pytest-xdist ≥ 3.8`, `hypothesis ≥ 6.152`. Verified against the full 1,170-test suite.
- `release.py` runs `pytest -n auto` instead of serial — release flow drops from ~13 min to ~5–7 min total.

### Hardening

- BLAST query sanitisation centralised in `_detect_query_program`: FASTA-header strip (with leading-whitespace tolerance), alphabet filter (BLASTN: IUPAC; BLASTP: 20 AAs + B/Z/X/*), 100 KB length cap with a soft "(query truncated)" warning.
- `_annotate_seq_from_feature_library` capped at 5,000 hits to keep a chromosome paste with a common library entry from blowing up.
- `_blast_search_pure` capped at 200,000 ungapped extensions per search to bound runtime on tandem-repeat queries.
- `rich.markup.escape` on subject names + collection labels in the BLAST results panel — a malicious / odd qualifier with `[red]…[/red]` can't inject styling.
- **Modal-active gate**: `App.on_key` and `App.on_click` early-return when a modal is on top of the screen stack so seq-cursor moves, selection slides, and RE-highlight clears can't fire underneath. `Ctrl+Z` / `Ctrl+Y` stay above the gate as global fallbacks.
- BlastModal re-entrancy guarded by `_busy` so mashing **Run** drops extras instead of queuing.

### Tests

- New `tests/test_blast.py` (49 tests): BLOSUM62 sanity, BLASTN / BLASTP both backends, dispatcher fallback (monkeypatch spies), HMMscan via on-the-fly built `.hmm` fixture, query sanitisation, modal-active gating, HMM-path persistence, markup-injection regression.
- New `tests/test_new_plasmid.py` (17 tests): `_annotate_seq_from_feature_library` + NewPlasmidModal Create / Annotate-from-library / Annotate-via-BLAST flows.
- New `tests/test_integration_realistic.py` (9 tests): exercises the new modals + keybindings against a 2.7 kb synthetic plasmid (`realistic_plasmid` fixture).
- `tests/test_modal_boundaries.py`: HelpModal, NewPlasmidModal, BlastModal added to the per-modal layout regression suite.

---

## [0.5.0] — 2026-05-01

### Added

- **Agent API expansion** (14 new endpoints): `get-sequence`, `replace-sequence`, `delete-feature`, `update-feature`, `get-feature`, `export-genbank`, `export-fasta`, `list-library`, `list-collections`, `delete-from-library`, `list-restriction-sites`, `list-codon-tables`, `optimize-protein`, `load-file` (bypasses the 1 MiB JSON-body cap for chromosome-scale imports). Now covers every GUI action external AI agents need.
- **`Alt+D` debug mode** — toggleable hover-status diagnostic row in the seq panel; shows raw bp-resolution under the cursor for bug-report transcripts.
- **Centralised input sanitisers**: `_sanitize_label`, `_sanitize_feat_type`, `_sanitize_accession`, `_sanitize_path`, `_sanitize_bases` — applied at every user-input boundary (modals, agent-API endpoints, NCBI fetch).
- **Path-traversal + control-char defenses**: feature labels / qualifier values strip control chars; NCBI accessions whitelist-validate; agent-API request bodies cap at 1 MiB by default.

### Changed

- **Codon "harmonization" → "optimization"** rename throughout the UI and code paths. We do frequency-matching codon optimization (Hatfield/Kazusa), not Angov-style harmonization (which requires a source organism's codon-usage table). Old name was confusing.

### Hardening

- Oversized request bodies, malformed payloads, and shell-meta in NCBI accessions are now rejected at the boundary with a clean error rather than reaching internal helpers.

---

## [0.4.8] — 2026-05-01

### Added

- **Hover diagnostic mode** (`Alt+D`) toggles a one-line debug strip in the seq panel showing under-cursor metadata. Off by default, so the strip doesn't eat real estate during normal use.

### Performance / UX

- Sequence-panel render-cache improvements; cleanups around the inline-AA painter.

---

## [0.4.7] — 2026-04-30

### Fixed

- **Click-resolution divergence** — the renderer (`_render_packed_strand`) and the click resolver (`_click_to_bp` / `_hover_at`) sorted features differently, so a click could land on a different feature than what the user saw. Now both paths use the same insertion order — the "click the bar I see, not a different one underneath" invariant is restored.
- **Feature creation visibility** — newly added features auto-highlight their DNA span on creation so users see what landed.
- **Tiny-jiggle absorption** — micro-movements during a click on a feature bar no longer drop into "drag-select" mode.
- **Plasmid-map label clicks** — clicking a feature label routes to the same feature as clicking its arc.
- **AA-row empty-cell click** — clicking an empty cell in the inline-AA row now clears the prior selection rather than no-op'ing.
- **Lane click semantics** — picks the actually-clicked feature, not "smallest at bp" (which surprised users on overlapping bars).
- **CDS divisibility gate** — features whose length isn't a multiple of 3 are no longer rendered as CDS (no AA strip, no nonsensical translation).

### Added

- **Theme + focus visuals** — pinned `splicecraft-black` theme; consistent focus borders.
- **`Home` / `End` / `Ctrl+Arrow` seq-panel keys** — jump to row start / end / coarse step.
- **New-features-stack-on-top packing** — recently added features render above older ones for visibility.
- **Insert-feature button** — annotate a selection range without splicing DNA (label-only).

### Diagnostics

- **`SIGUSR1` stack-dump handler** for hang debugging in the field.
- Mouse-down + slow-path event logging for bug-report transcripts.

---

## [0.4.6] — 2026-04-29

### Added

- **Agent API (initial)** — localhost JSON-over-HTTP surface (`--agent-api` flag) so external AI agents can drive a running SpliceCraft session: status, fetch, load-entry, add-feature, save, plus tools-discovery. Bearer-token auth on write endpoints.
- **Selection prefill on `Ctrl+F`** — opening the Add-Feature modal with an active selection pre-fills the start/end and unlocks the "Insert feature" button.

### Hardening

- Codebase-wide review of error paths; narrow `except` types replace bare `except Exception` in I/O paths; `_log.exception` adopted in workers.

---

## [0.4.5] — 2026-04-30

### Added

- **Inline amino-acid translation in the sequence panel.** Each CDS
  feature now has an extra row of one-letter AA codes drawn at codon
  midpoints, directly above (forward) or below (reverse) its bar. No
  more popping the translation strip in/out — the protein is always
  visible alongside the bases. Wrap-around CDS features (those that
  span the origin) translate correctly across the join.
- **Click an AA letter → highlight that codon's three bases on the
  DNA strand.** Cursor parks at the codon centre; Ctrl+C copies the
  3 bp. Empty cells between AA letters are no-ops by design.
- **Per-strand restriction-cut visualization.** Clicking a sticky
  cutter (EcoRI, HindIII, …) in the lane art now tints the upstream
  bases on each strand blue and the downstream bases red, showing
  the staggered overhang correctly — top and bottom strands carry
  different bg colours over the offset bps.
- **Library search input.** Pre-fills "Search"; clears on focus;
  Enter applies a fuzzy subsequence filter to the visible table
  (collections or plasmids); empty Enter clears the filter and
  restores the prefill.
- **Bottom-strand copy** — Alt+C (and Ctrl+Shift+C as an alias for
  terminals that distinguish it from Ctrl+C) reverse-complements
  the current selection before copying.
- **Enter on the seq cursor** highlights the smallest feature
  enclosing that bp — keyboard equivalent of clicking a feature.
- **Up arrow on the focused map** resets the origin to bp 1
  (keyboard partner to Home).
- **Pure-black UI theme** (`splicecraft-black`) — pinned at startup
  so panels and modals match the logo's true-black backdrop instead
  of textual-dark's near-black greys.
- **Toast notifications carry semantic colour.** Saves/loads/copies
  flash green ("success"); information stays neutral; warnings amber;
  errors red. Notifications fired while the splash is up are queued
  and replayed on dismiss so startup messages aren't lost.

### Changed

- **2D feature-lane packer** replaces the three-tier RE / 1bp /
  multi-bp lane stack. Every feature now sits in lane 0 (adjacent
  to the DNA strand) by default; only bp-range collisions push a
  feature up. Restriction sites participate in the same lanes as
  ordinary features — the parens row prints far from DNA, the cut
  arrow close. Lane depth is uncapped — features pile up as deep
  as the data demands.
- **Layout rework.** The library, plasmid map, and feature sidebar
  share one horizontal top row; the sequence panel sits beneath
  them and spans the full window width. The old per-feature detail
  box in the sidebar was removed (info still surfaces via the row
  + map highlight); the redundant `Sequence` header strip in the
  seq panel is gone too.
- **Map / sidebar feature picks now park the cursor at the feature's
  5' end** rather than its midpoint. Long CDS rows used to land the
  cursor mid-feature; the new behaviour anchors at the feature's
  start so users read top-down.
- **Lane clicks no longer scroll the seq panel.** The user clicked
  something they were already looking at, so jumping the viewport
  away from their cursor would be jarring.
- **Map rotation keys are focus-gated.** `[` / `]` and arrow keys
  rotate only when the plasmid map has focus — they no longer
  fire from modal screens or the seq panel.
- **Arrow keys clear the active RE highlight** and park the cursor
  immediately upstream (Left) or downstream (Right / Up / Down) of
  the top-strand cut.
- **Arrow keys exit a feature highlight** at the matching end and
  step one base in the arrow's direction, instead of being absorbed
  by the highlight.
- **Backbone clicks on the map** (or anywhere outside the four main
  panels) now clear every panel's highlight in one go.
- **Loading a library entry that's already loaded is now a no-op,**
  instead of clobbering undo/redo and any unsaved edits.
- **Performance budgets bumped** for the inline AA row + inter-chunk
  gap (`50 KB cursor ≤ 50 ms`, `150 KB cursor ≤ 120 ms`).

### Fixed

- **Wrap-CDS inline AA painting.** The new AA row was placing letters
  at the wrong bps with the wrong reading frame for any CDS that
  crosses the origin (head halves were translated as if they were
  fresh 0-indexed CDS fragments). `_feats_in_chunk` now stamps the
  original `(start, end)` on each split half as `_orig_start` /
  `_orig_end`, and `_paint_cds_aa` / `_cds_aa_list` / the AA-letter
  click handler all use those for codon math. Regression test in
  `TestWrapCDSInlineTranslation`.
- **`SequencePanel.on_mouse_down` AttributeError on first click.**
  The new lane-click skip-scroll logic read `self._last_lane_click`
  before any prior `on_click` had a chance to initialise it. Now
  set in `__init__` and reset before every `_click_to_bp` call so
  the flag reflects only the current click.

### Removed

- Three vestigial helpers (`_build_chunk_translation`, `_emit_aa_row`,
  `_chunk_has_cds`, ~125 lines) from an earlier AA-row prototype that
  was superseded by `_paint_cds_aa`. No callers, no tests.
- Sequence-panel header strip and translation footer (`#seq-hdr`,
  `#seq-trans`).
- Feature-sidebar detail box (`#detail-box`); `show_detail` is now
  a no-op kept for caller compatibility.

---

## [0.4.4] — 2026-04-29

_Catch-up entry covering features and fixes that accumulated across
the 0.2.x and 0.4.x development arc, prior to the per-release
changelog convention. Listed under 0.4.4 — the last untagged-in-
CHANGELOG release before structured logging began at [0.4.5]._

### Added

- **`.dna` file import (popular commercial plasmid editor format)** —
  `File → Open` and the `o` hotkey now accept the native binary `.dna`
  format via Biopython's built-in parser. No manual GenBank export step
  required. Files are dispatched by extension (`.gb`, `.gbk`,
  `.genbank` → GenBank; `.dna` → binary parser), case-insensitively.
  Malformed `.dna` files produce a user-friendly error pointing to the
  likely cause.

### Fixed

- **Golden Braid primer validation** — `_design_gb_primers` now returns a
  clear error when the selected region is shorter than 18 bp, instead of
  silently producing a too-short primer with `Tm=0.0`. `_run_goldenbraid`
  surfaces that error in red in the results pane.
- **pLannotate race condition** — if the user loaded a different plasmid
  while pLannotate was still running, the worker would silently replace
  the newly-loaded plasmid with the merged old one. The worker now checks
  `self._current_record is record` before applying and drops the stale
  result with a warning.
- **Undo stack leaked across plasmid loads** — pressing `Ctrl+Z` after
  switching plasmids could yank the user back to an unrelated edit on
  the previous plasmid. `_apply_record` now clears undo/redo on a fresh
  load (fetch / file open / library pick). In-place record changes
  (pLannotate merge, sequence edits) keep their undo entries intact.
- **Wrap-around restriction sites** — enzymes whose recognition sequence
  spans the origin of a circular plasmid are now found and rendered as
  two linked pieces (labeled tail + unlabeled head). Previously those
  sites were silently invisible.
- **Zero-width feature click detection** — a malformed feature with
  `start == end` used to match every click on the backbone in linear
  view. The linear click handler now shares `_bp_in`'s half-open
  `[start, end)` semantics, making zero-width features unclickable.
- **Shrink-guard widened** — the data-safety guard now logs any library
  shrink (not just nukes to zero entries), making accidental entry
  deletion easier to audit in `/tmp/splicecraft.log`.

### Added

- **Feature deletion** — press `Delete` to remove the selected feature (annotation only,
  sequence is untouched); fully undo/redo-able with `Ctrl+Z` / `Ctrl+Shift+Z`.

- **Toggleable linear map view** — press `v` to switch the circular map panel between
  circular and horizontal linear views.  Linear view uses the same braille-pixel rendering
  with per-strand feature bars, arrowheads, lane stacking, and feature labels.

- **Strand-aware DNA sequence panel layout** — forward-strand features always appear
  *above* the DNA sequence line; reverse-strand features always appear *below*, making
  strand identity immediately apparent.  Overlapping features on the same strand stack
  into additional lanes on their respective side.

- **Braille feature bars in sequence panel** — annotation bars now use solid braille
  block characters (`⣿`) matching the aesthetic of the map viewer, with `▶`/`◀`
  arrowheads at the true start/end of each feature.

- **Single-bp feature triangles** — features that are one base-pair wide render as `▼`
  (above DNA) or `▲` (below DNA), pointing inward toward the sequence line.

- **Label-above / label-below layout** — feature names appear outside the bar (above the
  bar for forward features, below for reverse), keeping the braille bar itself clean.
  Multiple non-overlapping features share a single horizontal row pair.

- **Feature connector lines** (`l` key toggle) — draws a `┊` connector between each
  feature label and its braille bar in the sequence panel, and a dotted radial leader
  line from the arc to the label in the circular map.  Both panels respond to the same
  toggle.

- **Full NEB restriction enzyme catalog** — ~200 enzymes from New England Biolabs,
  including Type IIS (BsaI, BsmBI, BbsI, …) with non-palindromic cut sites.  Each hit
  is visualized as two distinct overlays:
  - **Recognition sequence bar** (`resite`) — thin braille arc outside the backbone for
    forward-strand hits, inside for reverse-strand hits; same strand-above/below layout
    in the sequence panel.
  - **Cut site marker** (`recut`) — `↓` (forward) or `↑` (reverse) arrow in the
    sequence panel; radial `┼` tick on the circular and linear map at the exact cut
    position.  Type IIS cut sites appear displaced from the recognition sequence as
    expected.
  - Recognition sequence IUPAC codes (R, Y, W, S, M, K, B, D, H, V, N) are handled
    via regex; both strands are scanned.  Enzyme labels appear in the circular map
    alongside regular feature labels using the same proximity placement algorithm.

- **Circular map: inside tick marks** — bp graduation marks and labels now sit *inside*
  the backbone ring rather than outside, keeping the outer ring clean for feature labels.
  Two constants (`TICK_DR_MARK`, `TICK_DR_LABEL`) control the inset depth and scale
  automatically with the `,` / `.` aspect-ratio keys.

- **Circular map: full-length feature labels** — removed the 16-character truncation;
  labels now display their full name.

- **Circular map: proximity label placement** — labels are placed as close to the arc as
  possible, greedy-stepping radially outward only when a label would overlap an
  already-placed one.  `LABEL_DR_MIN` (default `9`) sets the minimum clearance.

- **Default library entry** — MW463917.1 (pACYC184) is fetched and added to the library
  automatically on first launch.  The NCBI fetch dialog pre-fills with this accession.

---

## [0.1.0] — 2026-03-23

### Added

- Initial release: braille-canvas circular plasmid map, NCBI live fetch, local `.gb`
  file loading, persistent plasmid library, feature sidebar with CDS translation,
  sequence panel with click-to-cursor, drag selection, undo/redo, and restriction-site
  overlay.
- ASCII logo and README.
