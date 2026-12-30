# The endpoint surface, organised by job

324 endpoints as of SpliceCraft 1.3.32. **`splicecraft-cli tools --json` is
always authoritative** — this file helps you find the right name and warns you
about the sharp edges; the endpoint's own `doc_full` is the contract.

Naming convention, worth learning once: `list-X`/`get-X` read · `create-X`/
`update-X`/`delete-X` write · `simulate-X` is a read-only dry run whose write
twin takes the *same payload*.

---

## The core set

| # | Endpoint | Why it's core |
|---|---|---|
| 1 | `tools` | Discovery root — exact body shapes, one round-trip instead of N 400s |
| 2 | `status` | What's loaded, is it dirty (every write is dirty-guarded) |
| 3 | `plasmid-overview` | Best first look: name, length, topology, features, **unique cutters grouped by the feature they land in** |
| 4 | `search-library` | Cross-collection fuzzy find; turns a human name into a loadable id (`puc` matches `pUC19`) |
| 5 | `load-entry` | Open a library plasmid; resolves across collections |
| 6 | `features` | The `idx` handles every annotation write takes |
| 7 | `find-feature` | Name → coordinates + sequence + translation + unique cutters inside; forgiving of case/spacing/hyphens/Greek (`lacZ alpha` finds `LacZ-α`) |
| 8 | `get-sequence` | Pull bases from any span, wrap-aware (`bottom` for reverse complement) |
| 9 | `list-restriction-sites` | "What cuts, where, once?" with real cut offsets |
| 10 | `add-features` | Batch annotation under one lock — **not** N × `add-feature` |
| 11 | `add-current-to-library` | The explicit persist step. Without it the work evaporates |
| 12 | `simulate-golden-gate` → `golden-gate-assemble` | Dominant modern cloning path |
| 13 | `simulate-traditional-cloning` → `traditional-clone` | Restriction cloning, with the self-ligation off-target report |
| 14 | `design-primers` / `amplify-feature` | Primer design with binding verified |
| 15 | `check-primer-pair` / `check-primer` | Is the pair sound — Tm gap, hairpins, dimers — where does each bind, and what does it produce |
| 16 | `optimize-protein` | Codon optimization with host-hazard + cryptic-splice scrubbing |
| 17 | `verify-against-reads` | The other end: reads came back, does the clone match |
| 18 | `digest` | Overhang-aware digest of a **raw sequence you supply** — QC any junction you just designed |
| 19 | `create-experiment` | Write the bench record |
| 20 | `reference-lookup` | Curated local registries for named reagents — prefer over recall |

---

## Session, state, introspection

`tools` `status` `plasmid-overview` `get-settings` `set-setting` `undo` `redo`
`discard-changes` `restart` `shutdown` `capture-snapshot`

- `discard-changes` is the recovery path for a stuck-dirty canvas. After it,
  `status.dirty` is false and dirty-guarded mutations proceed without `force`.
- `undo` returning `undone: false` means the stack was empty — not an error.
- `set-setting` does not refresh live in-memory mirrors; most toggles take effect
  next session.
- `shutdown` / `restart` are **headless-only** (both 409 in an interactive
  `--agent` session). `restart` drops the canvas and undo stack, and is how a
  daemon picks up a `splicecraft update`.

## Getting DNA in and out

`fetch` `genbank-search` `fetch-protein` `load-entry` `load-file` `new-plasmid` `save`

**Read `repair_note` on `load-file` and `fetch`.** A GenBank file the reader
had to repair — a feature whose location could not be read and was left out,
or one kept across the origin of a molecule the file calls linear — returns a
sentence there, and the record you got is then not the file on disk. It is
`null` on a clean read and never absent. `repairs` carries the raw counts and
includes harmless LAYOUT fixes too, so a non-empty `repairs` with a `null`
`repair_note` means nothing was lost.
`add-current-to-library` `bulk-import-folder` `bulk-export-collection`
`export-genbank` `export-fasta` `export-embl` `export-gff`
`export-commercialsaas` `export-map-image` `export-migrate-archive`
`export-region` `apply-gff3` `import-feature-preset` `ingest-url` `read-url`
`recover-qualifiers-from-dna`

- **The fetch → save trap.** `fetch`, `load-file` and `new-plasmid` load for
  inspection/editing only; `saved` is always `false` to make that explicit. A
  bare `save` on such a record returns `409` — creating a library entry needs
  `{"create": true}`, or use `add-current-to-library`.
- `load-entry` resolves across collections (active first). Ambiguity → `409`
  listing holders; pass `collection` to pin.
- `load-file` / `add-current-to-library` take `{id, name}` overrides — essential
  in batch loops (see SKILL.md §3). `load-file` is capped at 50 MB, `force`
  overrides.
- `apply-gff3` requires a GFF3 with **no** `##FASTA` section (that case is
  `load-file`).
- `export-region` returns the TEXT of an arbitrary span (`nt` / `protein` /
  `genbank`) and writes no file. For `protein`, **read `basis`**: it says
  whether the frame came from a CDS annotation or from an assumed frame 1
  forward, and `basis.trailing_partial_codon` counts bases dropped at the 3'
  end. A feature clipped by the region boundary loses its `/translation` and
  `/codon_start` and says so in a `/note` — the stored protein is not the
  protein of a partial CDS.
- `export-migrate-archive` has no inverse over the API by design — import
  replaces all data, the same risk class as a master wipe.

## Looking at a plasmid

`plasmid-overview` `features`(=`list-features`) `get-feature` `find-feature`
`find-sequence` `get-sequence` `span-contains` `list-restriction-sites` `digest`

- **`entry` reads a library entry in place.** `get-sequence`,
  `plasmid-overview`, `features`/`list-features`, `get-feature`,
  `find-feature`, `list-restriction-sites`, `find-orfs`, `simulate-gel` and
  `get-history` take an optional `entry` (name or id, `collection` to pin it)
  and answer about that entry without loading it. That is the way to browse a
  library on a `--read-only` attach, where `load-entry` 409s. Any other
  endpoint refuses `entry` instead of answering about the canvas.
`list-enzymes` `find-orfs` `get-history` `get-plasmid-protocol` `diff-plasmid`
`simulate-gel` `replace-sequence` `get-feature-colors` `set-feature-color`
`set-origin` `reverse-complement`

- `set-origin` re-cuts a CIRCULAR plasmid so a chosen base (or a named
  feature's start) becomes base 1; `reverse-complement` flips the whole record.
  Both re-frame every feature, keep spliced exons and origin wraps intact, are
  undoable with `undo`, and CLEAR stored alignments — every coordinate moved, so
  a band drawn against the old frame now points at the wrong bases. `set-origin`
  **422s on a linear record**: rotating it would join two ends that aren't
  joined. Flipping a linear record is fine.
- `list-restriction-sites` respects the active enzyme collection; the full
  catalogue returns hundreds of hits (309 on pUC19). Returns `cut_bp` /
  `bottom_cut_bp` so fragment sizes need no private offset table.
- **"What cuts it once?" is `{"unique_only": true}`** (38 on pUC19), not a scan you
  filter yourself. Add `respect_active_collection: false` to ask the whole
  catalogue regardless of the user's bench collection. An enzyme with one site
  *inside your region of interest* may still cut elsewhere on the plasmid and so
  won't linearise it — `unique_only` is what separates those.
- **An unknown enzyme name is a `400`, never an empty result** — the failure it
  replaced was wrong-answer-shaped, a typo returning `count: 0` that reads as "no
  sites here" rather than "I never looked".
- Isoschizomers and commercial synonyms resolve by the name you asked for
  (`Esp3I`=`BsaI`-family `BsmBI`, `Eco31I`=`BsaI`, `LguI`=`SapI`, `AarI`=`PaqCI`).
  **Neoschizomers stay apart**: XmaI (`C^CCGGG`) and SmaI (`CCC^GGG`) read the
  same six bases and leave different ends.
- `digest` works on a raw sequence in the body, not the canvas — use it to verify
  a junction or dropout overhang you just designed.
- `span-contains` exists because `a <= x < b` reports every base of an
  origin-spanning marker or operon as *outside* it.
- `find-orfs` takes `min_aa` in **amino acids**; `min_length`/`min_bp` are
  rejected 400 so a unit mix-up can't silently return a default-length result.
- `replace-sequence` drops features consumed entirely by the replace.
- `get-plasmid-protocol` renders construction history as paste-ready bench
  markdown; `recover-history-from-dna` rebuilds history from a `.dna` file
  (dry-run by default).

## Annotation

`add-feature` `add-features` `update-feature` `delete-feature`
`transfer-annotations` `annotate-from-presets` `apply-gff3`
`list-feature-presets` `get-feature-preset` `import-feature-preset`
`list-feature-library` `get-feature-library` `create-feature-library`
`update-feature-library` `delete-feature-library` `capture-features`

- **`add-feature` / `add-features` annotate the LOADED RECORD and write
  nothing to the feature library.** To get a plasmid's annotations INTO the
  library (to re-annotate them onto other constructs) use
  `capture-features`, which is the only way in besides
  `import-feature-preset`. It takes `names` / `types` filters and captures
  from the LOADED record (`load-entry` first to harvest one); each feature
  stores its own 5'→3' DNA (reverse-strand features store the revcomp, a
  spliced gene is assembled in traversal order), and re-capturing replaces
  the entry with the same `(name, feature_type)`. A requested name that is
  not on the molecule is a 404 and writes nothing.
- `add-features` batches under one UI-thread lock and one stale-check. Prefer it.
- `add-feature`'s `strand` is the **arrow type**: `1` forward, `-1` reverse, `0`
  arrowless, `2` double-stranded. A `CDS` must span whole codons or it's rejected.
- `update-feature` is a partial update by `idx`; only supplied fields change.
- Both `transfer-annotations` and `annotate-from-presets` are **dry-run by
  default** (`{"apply": true}` to commit). Preset matching is **exact**, so an
  allelic variant won't be called — use `blast` for near-identical hits.
- Both also take `select`: a list of 0-based indices into the `transfers` the
  SAME call computes, to apply a SUBSET (matching is by sequence, so a call can
  be correct but not wanted). Dry-run first, read `transfers`, then apply with
  the indices you want. Strict — an empty list, a non-integer, a duplicate or
  an out-of-range index is a 400, never a quietly dropped pick; the response
  adds `selected_from`, the count the narrowing ran against, so a list that
  moved under you is visible in the answer. Omit `select` to apply everything.
- `apply-gff3` is **not** dry-run: it writes on the first call and returns
  `{ok, features_added}` with no `applied` field. See the commit-key table in
  SKILL.md §3 — the dry-run endpoints do not all take the same key.
- `transfer-annotations`: **read `skipped`** (see SKILL.md §4).

## Library management

`list-library` `search-library` `index-library` `list-collections`
`get-active-collection` `set-active-collection` `create-collection`
`rename-collection` `delete-collection` `copy-plasmid` `copy-plasmids`
`move-plasmid` `move-plasmids` `rename-plasmid` `delete-from-library`
`restore-deleted-plasmid` `set-plasmid-status` `list-plasmid-statuses`

- `rename-plasmid`, `set-plasmid-status`, `delete-from-library` and
  `diff-plasmid` act on the **active collection only**.
- `move-plasmid`/`move-plasmids` are atomic under one lock — use them instead of
  copy + delete, which leaves a window where the plasmid exists nowhere.
- `copy-plasmid`'s `to` must **not** be the active collection (copying into the
  active set goes through `add-current-to-library`).
- `delete-from-library` matches by **name**, so one call can remove several
  entries. `restore-deleted-plasmid` undoes the most recent deletion —
  including your own — putting each entry back in the SLOT it came from. A
  bulk delete restores as ONE unit: all of it or none, because restoring part
  of a batch and reporting success reads as complete recovery. It 409s if the
  active collection changed since the delete (the records stay recoverable
  until you switch back).
- **There is no agent endpoint for the master wipe, deliberately.** Deleting
  and undoing individual plasmids is yours; erasing the whole data directory
  is the user's, at the keyboard. Don't offer to do it.

## Primers

`design-primers` `amplify-feature` `design-mutagenesis` `check-primer`
`check-primer-pair` `list-tm-profiles`
`check-primer-duplicates` `simulate-pcr` `save-amplicon` `pcr-program` `list-polymerases`
`create-primer` `get-primer` `update-primer` `delete-primer` `delete-primers`
`move-primer` `list-primers` `export-primers`
`create-primer-collection` `rename-primer-collection`
`delete-primer-collection` `list-primer-collections`
`get-active-primer-collection` `set-active-primer-collection`
`update-stored-primer` `import-primers`

- `design-primers` has **four** modes: `detection` (diagnostic amplicon inside
  the region), `cloning` (needs `site_5`+`site_3`, appends RE tails), `generic`
  (binding-only), and `allele_specific` (SNP / genotyping — it pins the primer's
  3' TERMINUS on the discriminating base, where the other modes slide the window;
  an A/T discriminating base is reported as precluding a GC clamp rather than
  silently scored down). For Type IIS grammar overhangs use `design-gb-part`.
  Each returns `qc` — the pair check below — so read `qc.warnings` too.
- `check-primer-pair` is the QC for a pair you were GIVEN (a colleague's, a
  paper's, a supplier's): pass the oligos as ordered and, for a tailed primer,
  its 3' annealing arm as `forward_binding` / `reverse_binding` — otherwise the
  tail is scored as mismatches and the Tm is the whole oligo's. Report
  `warnings` verbatim, and `pair.product.product_bp` (tails included — the band
  on the gel) rather than `template_bp`. `single_product: null` means the
  search was capped, not that there is one product.
- A Tm is only comparable under the same conditions. If the user quotes a Tm
  from Benchling, pass `tm_profile: "benchling_compatible"` (it reads ~4-5 °C
  lower than SpliceCraft's default); `list-tm-profiles` gives the conditions.
  Never convert one tool's Tm to another's by hand.
- Always surface `binds_as_designed` and `other_sites` — a primer that displays
  somewhere other than where it anneals is a wrong experiment.
- `save-amplicon` files one of `simulate-pcr`'s products as a linear library
  entry (it re-runs the same payload, so preview and save cannot disagree).
  `amplicon_index` 0 is the LONGEST product — pass the index you saw, don't
  assume there is only one. `name` is required.
- `update-stored-primer` renames a STORED primer, moves it through
  Designed→Ordered→Validated, or sets the `$` cart flag; `export-primers
  {cart: true}` then writes the cross-collection cart. Note `update-primer` is
  a DIFFERENT endpoint — it edits a `primer_bind` feature on the canvas.
- `import-primers` is the inverse of `export-primers {format: "generic"}`.
  Invalid rows are skipped and reported in `skipped`, never filed as broken
  primers — read it, a partial import is normal for a hand-edited sheet.
- `simulate-pcr`'s binding model is **exact-match**: no mismatch tolerance, no
  Tm-aware annealing. Don't present it as a thermodynamic prediction.
- `pcr-program` with no Tms anneals at a conventional 55 °C and **says so** in
  `notes` rather than presenting an invented number as derived.
- `export-primers` emits an order sheet (`generic` / `idt` / `plate`).
- `update-primer` requires the feature at `idx` to be a `primer_bind`; coordinate
  edits are excluded — relocate via delete + re-add.
- `delete-primer(s)` refuses (409) to delete from a named collection while it's
  **active** — switch away first. (Same rule for `delete-part`/bins and
  `delete-experiment`/projects; last-one guards apply too.)

## Cloning, assembly, and the Golden Braid / MoClo system

Preview → commit: `simulate-golden-gate`→`golden-gate-assemble` ·
`simulate-gibson`→`gibson-assemble` ·
`simulate-traditional-cloning`→`traditional-clone`

Homology-directed (In-Fusion) and recombinational (Gateway):
`design-infusion-primers` `simulate-infusion` `plan-gateway`

Pipeline: `design-gb-part` `design-synthesis-fragment` `domesticate-part`
`domesticate-parts` `make-l0-part-from-fragment` `assemble-into-entry-vector`
`classify-part` `auto-detect-entry-vectors` `check-acceptor-vector`
`scrub-plasmid` `lint-synthesis` `scan-repeats`
`assemble-operon` `assemble-expression-cassette` `save-cassette` `simulate-pcr` `pcr-program`

Entry vectors / grammars / parts bins: `list-entry-vectors` `get-entry-vector`
`set-entry-vector` `clear-entry-vectors-for-grammar` `list-grammars`
`get-grammar` `create-grammar` `update-grammar` `delete-grammar` `list-parts`
`get-part` `create-part` `update-part` `delete-part` `move-part`
`list-parts-bins` `create-parts-bin` `rename-parts-bin` `delete-parts-bin`
`set-active-parts-bin` `get-active-parts-bin`

- `simulate-infusion` is a Gibson product by another name and says so
  (`engine: "gibson"`); `design-infusion-primers` takes the **already
  linearized** vector, because where to open it is a design decision the
  call cannot see.
- `plan-gateway` is a PLANNER: it answers the reaction's STRUCTURE (roles,
  cassette, dropout, backbone, byproduct) and emits **no product DNA**,
  because a product att site is a hybrid whose arms this build does not
  carry. `product.bp` is absent rather than estimated and `frame.certified`
  is always `false`. It reads att sites from ANNOTATION only, refuses
  MultiSite `att3`–`att5` by name, and warns when the arc from site 1 to
  site 2 carries the origin / resistance marker — the signal that the two
  sites are swapped. It does **not** report an intramolecular inversion
  risk: the 1 and 2 sites carry different overlap regions and cannot
  recombine with each other.
- **Nothing is ever picked by fragment size.** `simulate-traditional-cloning`
  tries every (vector fragment × insert fragment × orientation) and returns all
  compatible products; a stacked-TU insert can outgrow its carrier vector, which
  is exactly why size is banned as a heuristic. Choose by what the fragment
  carries (origin, resistance marker).
- Read `self_ligation` on your chosen product: `vector_self_closes` (expect
  background colonies), `double_insert` (tandem/inverted), `orientation_ambiguous`,
  and `clean` with a `clean_note` when nothing off-target closes.
- A circular vector or insert must cut **exactly twice**; an ambiguous ≥3-cut
  digest is refused with the cut list. Type IIS enzymes are refused for the
  insert — use the Golden Braid path.
- `simulate-golden-gate`: parts may be in **any order**, overhangs set the order;
  each part must release exactly one fragment. The vector **may** be cut more
  than twice and all pieces go back in. When nothing closes, the error lists
  every fragment's two overhangs so the dangling one is visible.
- Pass `carry_annotations: true` or the assembled product saves **feature-bare**;
  then check `carried` / `carry_warnings`.
- `domesticate-part` and `assemble-into-entry-vector` **fail loud (422)** rather
  than emit a stub backbone — a stub L0 is a wrong construct an automated caller
  can't distinguish from a real clone. Treat the 422 as information.
- `lint-synthesis` is the pre-order pre-flight for a PART (internal Type IIS
  sites, GC extremes, homopolymers, repeats, ORF check, 0–100 score). For a
  VECTOR pass `acceptor_enzymes` instead of `forbidden_enzymes`: an acceptor is
  supposed to carry the assembly enzyme's sites — exactly two — so naming them
  as forbidden scores a working acceptor near zero, which is literally correct
  and backwards.
- `scan-repeats` finds long internal DIRECT and INVERTED repeats (default
  `min_length` 100, floor 20 — below that k-mers recur by chance). This is NOT
  what `lint-synthesis` screens: that one reports only TANDEM repeats with a
  unit of at most 4 bases repeated 5+ times, i.e. microsatellites, a synthesis-
  vendor problem. Two copies of the same 250 bp terminator, or a promoter
  duplicated head-to-head, are invisible to it. A direct repeat recombines out
  the DNA between its copies and an inverted one folds into the hairpin that
  seeds silencing, so in a clonally-propagated host neither can be segregated
  away. One repeat is ONE finding, at its maximal length.
- `assemble-expression-cassette` is the EUKARYOTIC counterpart to
  `assemble-operon`: it stacks promoter / 5'UTR / intron / signal peptide / CDS
  / C-tag / terminator and answers the four things that make a nuclear TU
  different — frame across the signal-peptide→CDS→tag ORF, motif hygiene by
  synonymous rewrite (coding block ONLY), Type IIS scar compatibility, and
  internal repeats. `layout` tiles the sequence with no gap or overlap, same
  contract as `assemble-operon`. Scrubbing needs a translation: pass
  `codon_table` plus either `protein` or a coding block whose length is a
  multiple of 3, or the scrub is SKIPPED with a warning rather than the
  sequence being rewritten against a guessed frame.
- `simulate-golden-gate` reports `result.parts_released` — what each part
  actually gave up, with its overhang pair and the topology it was read as.
  Parts are digested as LINEAR fragments unless you pass `part_circular`. That
  matters: a part handed over as a whole circular PLASMID whose cassette spans
  bp 0 releases its BACKBONE as the "part", and `ok` is still true. There is no
  way to tell a fragment from a plasmid from the bases alone, so check
  `parts_released` or declare the topology — `part_circular: [bool, …]`, a
  list with one entry per part, in part order (a bare `true` is a 400).
  `golden-gate-assemble` reads that declaration exactly as the preview does,
  so the two cannot disagree about a part's shape ([INV-247]).
- `check-acceptor-vector` answers "is this plasmid a usable acceptor for this
  grammar": sites per enzyme, which fragment is the stuffer and what overhangs
  it presents, the detected α/Ω role (**with the reason when detection fails**),
  and — the finding it exists for — every SURPLUS fragment whose ends match one
  of the grammar's own part slots, because that fragment competes with a real
  part at both junctions of the assembly. Run it on an entry vector before
  trusting any Golden Gate step through it; `entry` works, so a whole library
  can be screened without loading anything.
- `scrub-plasmid` plans a clone-free, protein-preserving site scrub; an
  unrecognised enzyme name is a 400, never a scrub that quietly removes nothing.

## Mutagenesis and residue editing

`design-mutagenesis` `plan-residue-edit` `edit-residue` `replace-sequence`
`undo` `redo` `discard-changes`

`plan-residue-edit` resolves the three plasmid bp a codon occupies **through
strand, `/codon_start`, introns and the origin** — the mapping you'd otherwise do
by hand, which is where frame errors come from. It lists synonymous
`alternatives`. `edit-residue` applies it as a 3-for-3 substitution, so nothing
shifts, every feature keeps its coordinates, and it's undoable.
`design-mutagenesis` gives SOE-PCR outer/inner pairs for e.g. `"W140F"`.

## Codon optimization and protein

`optimize-protein` `analyse-cds` `list-codon-tables` `add-codon-table`
`delete-codon-table` `set-active-codon-table` `get-active-codon-table`
`list-protein-motifs` `set-protein-motif` `delete-protein-motif`
`taxon-search`
`list-protein-collections` `get-protein-collection`
`create-protein-collection` `rename-protein-collection`
`delete-protein-collection` `save-protein` `delete-protein`

- `optimize-protein`: `mode` = `frequency` (default) or `max_cai`, plus
  `hazard_hosts` (plant/mammalian/bacterial), `forbidden_motifs`, GC banding and
  `avoid_repeats_with` to diversify a panel. GC-window and diversify passes are
  capped at 1500 codons. Check `remaining_motifs`/`remaining_repeats`/`fixes`.
- **`hazard_hosts` is a FLOOR of consensus strings, not a screen** — `GTRAG`
  does not match `GGTAAC`, a donor the trained plant matrix scores at 1.5x its
  threshold. Naming the `plant` host therefore also runs that matrix and the
  reply carries a `splice` block (`n_sites`/`sites` with scores, `n_pairs`/
  `pairs` with `in_frame_loss` — a PAIR is what actually excises sequence).
  `scrub_splice_sites: true` repairs them by synonymous swap; the repair is
  opt-in so an already-ordered design keeps coming back the same, and a site no
  synonym can fix stays listed with its score. `check_splice: false` skips.
- **A clean splice scan is not a clean sequence.** The matrix cutoffs are
  anchored at a ~1% decoy FALSE-POSITIVE rate, not at a sensitivity target:
  they admit ~46% of real donors and ~33% of real acceptors. Read
  `splice.basis` (or `splice-model`) before telling a user their CDS is clear,
  and pass `splice_margin` (bits) to repair sites sitting just under the bar —
  a miss silently deletes protein, a false alarm costs one synonymous codon.
  Pairs carry `both_above_threshold` / `sub_threshold_ends`, because the
  pairing stage scans lower than the reporting stage: a mediocre donor plus a
  strong acceptor is the shape two separate cutoffs miss.
- **Two plant screens, one answer.** A plant optimisation also returns a
  `three_prime` block — regions the plant would read as the END of the
  message, which fails exactly as silently as a cryptic splice site. The
  splice repair refuses a synonymous swap that would add such a region
  (it picks another codon instead), so you can no longer be handed a CDS
  that traded a splice site for a polyadenylation site — which once came back
  with a *better* CAI and a worse construct. Report both blocks, not just
  `splice`.
- **In `predict-transcript`, read `n_pairs_excising_cds`.** A pair is judged
  by where the excision lands, not by whether an end is annotated — a REAL
  donor reaching a cryptic acceptor that outscores its own partner is exon
  skipping, and a real donor makes it likelier, not safer. Report
  `in_frame_loss` pairs explicitly: they delete whole codons, so the product
  can still be antibody-positive while being wrong.
- `predict-transcript`'s `unit.genomic` is **0-based half-open** and says so,
  with 1-based values beside it. `tx_start`/`tx_end` take the 0-based form.
- `optimize-protein` takes `splice_external_sites` ([{kind, offset, score}],
  offset relative to the CDS start, negative upstream) so the splice repair
  can see partners outside the CDS. Without it a weakened site can stay
  paired with the real upstream donor and still excise the CDS. **Pass it
  even when the CDS scans clean** — a site that needs it is BELOW the
  reporting bar by definition, so "0 sites" does not mean there is nothing
  to repair. If one survives, read
  `splice.n_sites_paired_outside_the_cds` / `sites_paired_outside_the_cds`:
  nothing else in the response can show it, and only the non-coding end is
  left to change.
- `splice-model` / `scan-splice-sites` are the model's own doors — the latter
  scores a bare transcribed sequence (`margin`, explicit thresholds,
  `annotated_edges` to mark real intron boundaries). For a unit on a loaded
  record use `predict-transcript`, which splices first.
- Three tables ship (*E. coli* K12, *Nicotiana tabacum* 4097, *N. benthamiana*
  4100); `add-codon-table` fetches any other from Kazusa by taxid, builds from
  an NCBI genome, imports a local CDS FASTA offline, or takes a pasted usage
  table with `{"source": "tsv", "text": "..."}` — use that for an exported
  table rather than `raw`, which takes whole-number counts only and so makes
  the scale decision yours. Either source is a `422` with `missing_aas` if the
  table cannot encode some residue at all — optimization raises only for a
  protein containing it, so a partial table reads as fine until the first
  construct that needs it. Omitting zero-count rows is fine; omitting `ATG` is
  not. `list-codon-tables`
  gives each table's `n_codons` — the benthamiana table is 100 CDS against
  tobacco's 1,534, which is what decides how far to trust it.
- `analyse-cds` is the read half: CAI, GC3, `rare_pct`, `tandem_rare_runs`,
  `worst_window`, 5′ `ramp`.

## Large chromosomes

`plan-chromosome-segments` `list-assembly-strategies`

- A 1 Gbp target can't be ordered as one piece. `plan-chromosome-segments`
  cuts it into orderable segments and **proves the junctions are
  unambiguous** — read `n_ambiguous_junctions` and `ok` before the segment
  table. Two junctions sharing an overlap (or one being another's reverse
  complement) give an assembly that is chemically happy and structurally
  wrong: segments swap or insert inverted, and it surfaces after sequencing.
- `strategy` is REQUIRED — the chemistry sets the overlap size (Gibson ~30 bp,
  yeast HR ~120 bp, Golden Gate 4 nt), so there is no sensible default. See
  `list-assembly-strategies`.
- **Boundaries are nudged, not just taken.** Each cut moves within `nudge_bp`
  to the nearest clean junction; Golden Gate searches widest because 4 nt
  leaves only 256 overhangs and arbitrary cuts collide constantly. Segment
  lengths therefore vary. `nudge_bp: 0` takes the arithmetic cuts and shows
  you the collisions a fixed layout would have had.
- Forbidden sites come from the STRATEGY: only Golden Gate consults an
  internal Type IIS site. Pass `forbidden_enzymes` to override.
- `offtarget_checked: false` means that search was over budget and SKIPPED —
  not that nothing was found. Junction uniqueness is always checked.
- Pass `name`/`id` to read a library entry; a chromosome won't fit in the
  1 MiB body. `include_sequences` is off by default (a 2,000-segment plan
  carrying every base is tens of MB).
- The MAP aggregates above ~2,000 features (`map_lod_feature_threshold`):
  rotation went from 40 s to 8 ms at 200,000 features. A 76-column braille map
  has ~16,000 dots, so individual features can't be drawn at that scale —
  zoom in to resolve them.

## Sequence analysis

`blast` `blast-online` `hmmscan` `hmmer-web` `multi-align` `diff-plasmid`
`find-orfs` `map-transcription` `predict-transcript` `scan-promoters`
`score-initiation-context` `initiation-model`
`scan-terminators` `rbs-strength` `design-rbs` `assemble-operon` `fold-rna`
`cofold-rna` `eval-rna-structure`
`add-hmm-database` `get-hmm-database` `list-hmm-databases`
`download-hmm-database` `delete-hmm-database`
`get-active-hmm-database` `set-active-hmm-database`

- `blast` is in-process against the user's own collections and **never leaves the
  machine**. A whole large library can exceed the DB build cap and 400 — pass
  `collections` to scope it. `blast-online`/`hmmer-web` ship data out and are
  403-gated (SKILL.md §6).
- `map-transcription` walks the circle from every promoter to every CDS: "what
  *else* transcribes this gene?" Checking terminators downstream of a cassette —
  the natural move — cannot see a read-through, because the read-through arrives
  from behind. `silent` vs `silent_in_host` are different claims and the gap is
  the point: a T7-only cassette is silent in a strain with no T7 RNAP *unless*
  something reads through into it.
- `predict-transcript` gives the mature mRNA of one unit plus Kozak and uORFs,
  separating real uORFs from ATGs `removed_by_splicing`. Introns come from
  **annotation only**; an unavailable model reports `skipped`, never an empty
  list that would read as clean.
- `kozak.pwm` is the calibrated answer; `kozak.score`/`strength` is the -3/+4
  consensus RULE kept beside it. Prefer `pwm.percentile` ("stronger than N% of
  real plant start codons") — the rule puts 38% of real starts and 13% of
  upstream ATGs in one bucket and cannot order them. uORFs carry `rank` 1 for
  the strongest context; `rank: null` means the ATG sits closer than 12 nt to
  the 5' end, where a partial window is not comparable. `pwm.score: null` is
  never 0.0 standing in for "no answer" — 0.0 means "as likely a start as an
  upstream ATG".
- `score-initiation-context` does the same for a bare message or a leader you
  are designing; `initiation-model` returns what it is calibrated against,
  including the three things it **refuses** (no initiation rate, no window past
  +4, no partial windows).
- `scan-promoters`: `score` **ranks, it does not predict** — no trained model,
  not a transcription rate. `rbs-strength`'s `rel_strength` is relative-only.
- `scan-terminators`: one record per hairpin (a scan reporting every register
  separately turns one hairpin into twenty "terminators").
- `cofold-rna` answers the INTER-strand ΔG: a bound state needs at least one
  pair across the two strands, so strands that cannot pair report `+4.10`
  (duplex initiation alone), never one strand's own hairpin.
- `eval-rna-structure` scores a structure you ALREADY have (a published
  hairpin, a terminator you designed) under the same model, so its `dg` is
  directly comparable with `fold-rna`'s. It evaluates what you give it — a
  non-MFE structure scores worse, which is the point; it is not a check
  that your structure is the most stable one.
- `save-cassette` files an assembled cassette as a LINEAR library entry. It
  takes `assemble-expression-cassette`'s own payload plus `{name, collection?,
  notes?, force?}` and RE-RUNS the assembler — you do not hand it a sequence,
  so a preview call shows exactly what will be saved. **It refuses a
  frameshifted ORF with 422 unless `force: true`**, naming the element: with
  `scrub_motifs: false` the assembler returns `ok: true` on an out-of-frame
  construct, and filing that silently is a broken protein. Each layout
  element is filed as a typed INSDC feature plus one CDS over the whole ORF.
- `design-rbs` runs ~80 fold/cofold evaluations and blocks for a few seconds.
- `diff-plasmid` is rotation- and RC-aware and reports `inverted_segments`;
  `multi-align` is the batch form (≤20 targets).

## Plant cis-regulatory annotation (Regulettuce)

`list-cis-elements` `scan-cis-elements` `scan-tata-boxes` `scan-3prime-risk`
`regulettuce-calibration`

- **Read `informativeness` before reporting a cis-element hit, and report
  `summary` beside `hits`.** Each catalogue row carries its measured
  `promoter_rate` (of 3,089 verified plant promoters) against `null_rate` (of
  12,000 composition-matched genomic windows). `ubiquitous` means 80%+ of random
  DNA — `GT1-motif` is in 94.8% of random 400 bp windows, so a promoter carrying
  one is not evidence of anything; `depleted` means real promoters avoid it.
  Only `enriched` and `weak` belong in a finding. `summary` gives `observed` vs
  `expected` on the queried sequence's own base composition, because a 6 bp
  motif occurs by chance every ~2 kb per strand. A hit is sequence, never
  measured occupancy.
- `strand: 0` means the same bases read as the element either way (palindromic
  consensus) — one duplex, one record, not two hits.
- `scan-tata-boxes` **requires `anchors` and 400s without them.** `TATAWA` is 1
  per 429 bp of real plant DNA (~47 chance hits on a 10 kb plasmid read both
  ways); position is the entire signal, peaking at −40..−31 (3.17×). `offset` is
  in the anchor's frame, so a reverse-strand anchor's upstream hits sit at
  HIGHER forward coordinates and still report a negative offset. No score. An
  anchor off a LINEAR molecule 400s rather than wrapping to a base that exists;
  on a circle it wraps, which is correct there.
- `scan-3prime-risk` reports a REGION. **Never report a predicted poly(A)
  position from it** — the response says `predicts_cleavage_site: false`,
  because a position-specific model on 600 real plant poly(A) sites located them
  BELOW chance (±20 nt in 27.2% vs 29.1% expected). AUC 0.895 vs CODING
  sequence, 0.575 vs plant genomic: the claim is "unlike coding sequence", not
  "unlike plant DNA", so a hit in a backbone means much less than one in a CDS
  being designed.
- `regulettuce-calibration` returns `not_modelled`: the three models built,
  measured and refused (the poly(A) position; a plant promoter caller at AUC
  0.646, 5.0% sensitivity at a usable background; the Y-patch at 1.05×). Call it
  before quoting any score here. Reporting a plant promoter strength from this
  subsystem would be reporting something it measured itself unable to do.

## CRISPR

`list-cas-variants` `design-guides` `score-guide` `guide-offtargets`
`guide-cloning-oligos`

Variants differ in PAM geometry (SpCas9 NGG 3′, SaCas9 NNGRRT 3′, LbCas12a TTTV
5′ with a staggered cut). `score-guide` returns **named mechanistic flags**, not
a fabricated efficiency number. `offtarget_searched_bp` is the honest scope of
any off-target claim; omit the search and it's `0`, so silence can't be read as
"clean". No genome-wide prediction exists here and none is implied.
`guide-cloning-oligos` builds the annealed pair — writing the bottom oligo as
`AAAC + rc(guide)` is the classic error.

## Sequencing reads

`verify-against-reads` `read-consensus` `analyse-read-heterogeneity`
`read-trace` `store-alignment` `list-alignments` `update-alignment`
`delete-alignment`
`plasmidsaurus-items`(=`list-plasmidsaurus-items`) `list-plasmidsaurus-members`
`download-plasmidsaurus` `align-plasmidsaurus-zip`

- See SKILL.md §4 for the `identity_pct` / `uncovered_spans` traps.
- `read-trace` base-calls a Sanger `.ab1`/`.abi` and returns `bases` +
  `phred_quality` — the input `verify-against-reads`' `read_quality` wants.
  Feed them straight across to get the trace-quality split: a mismatch under a
  low-quality basecall is an instrument artefact, not a mutation.
- `store-alignment` aligns a read against a library plasmid and PERSISTS it,
  which is what `read-consensus` reads. **You name the read and the target;
  the engine computes the alignment** — there is deliberately no way to hand
  in gapped strings, because a caller-built alignment is a caller-built
  verdict. Re-storing the same read is idempotent. `list-/update-/delete-
  alignment` manage the stored rows (a `visible: false` row stays on disk and
  still counts in `read-consensus`).
- **Judge a read on `covered_identity_pct`, never raw `identity_pct`.** The
  raw figure counts the plasmid the read didn't reach as gaps, so a PERFECT
  800 bp Sanger read of a 5 kb plasmid scores ~16 %. Read it with
  `covered_pct`: "perfect over the third it covered" is the honest sentence.
- `analyse-read-heterogeneity` answers "is this culture one thing?" —
  `clonal` / `minor_variants` / `mixed` / `inconclusive` / `no_reads`. A
  Plasmidsaurus consensus is depth 1, so `read-consensus` cannot see a
  heterogeneous population; it consenses to wild type and reads as clean.
  A verdict only describes the bases the reads REACHED and the basecalls that
  cleared `min_phred`: `inconclusive` means the only thing that looks mixed is
  a position whose every observation fell below that threshold AND whose
  apparent fraction is substantial (lower `min_phred` to have those judged) —
  a smaller apparent fraction in poor basecalls is the instrument's error
  floor and stays `clonal`, with a warning. `no_reads` covers `covered_bp: 0`
  as well as nothing aligning. Nothing is muted silently — every position the verdict could not
  count is still listed with `muted_by` naming the reason, and `warnings` says
  what was set aside.
- `verify-against-reads` reports `match` only when the reads agree on NO
  difference and carry no indel more reads show than contradict —
  `min_identity` is a tolerance for substitution noise and cannot express "no
  indel" (a 100 bp deletion in a 10 kb plasmid is 99 %). `inverted` means the
  orientation is the only thing wrong; check `inversions_only` and
  `identity_outside_inversions_pct`. Partial reads of any length are placed on
  the stretch of reference they actually span, so an insert a read is missing
  reads out as that deletion. A read with nothing to compare (all `N`, or
  placed over no reference base) carries `no_data: true`; when every read is
  like that the verdict is `inconclusive`, not `mismatch` — re-sequence
  rather than discarding the clone.
- Plasmidsaurus: **pick by `has_results`, not `status`** — ~40% of a real listing
  is shipping-label orders marked `complete` with no results zip, and they sort
  to the top. `download-plasmidsaurus` runs synchronously (download → parse →
  save), so size your timeout. A `429` means the 10 req/min budget is spent.

## Lab notebook, gels, protocols

`create-experiment` `get-experiment` `update-experiment` `delete-experiment`
`duplicate-experiment` `move-experiment` `list-experiments` `search-experiments`
`experiment-backlinks` `export-experiment` `attach-experiment-image`
`experiment-step-template` `list-experiment-actions`
`create-experiment-project` `rename-experiment-project`
`delete-experiment-project` `list-experiment-projects`
`get-active-experiment-project` `set-active-experiment-project`
`list-gels` `get-gel` `create-gel` `update-gel` `delete-gel` `simulate-gel`
`save-protocol` `get-protocol` `list-protocols` `delete-protocol`
`create-protocol-collection` `list-protocol-collections`
`delete-protocol-collection`

Entry bodies carry cross-reference sigils `@plasmid`, `!action`, `&gel`,
extracted automatically. `search-experiments` requires **all** query terms and
**all** named tags. `experiment-backlinks` should be passed both the id and the
display name (a button writes the id, a human types the name).
`experiment-step-template` is the steps you're *about* to do;
`get-plasmid-protocol` is what the program *did*. `simulate-gel` renders an
in-silico agarose gel from ladder/plasmid/digest/pcr lanes.

## Robotics — Opentrons OT-2

`ot2-discover` `ot2-status` `ot2-calibration` `ot2-compile` `ot2-deck-map`
`ot2-analyze` `ot2-run` `ot2-run-control` `ot2-position-check` `ot2-home`
`ot2-disengage` `ot2-lights` `ot2-normalize` `ot2-plate-map`
`ot2-cherrypick`
`save-custom-labware` `get-custom-labware` `list-custom-labware`
`delete-custom-labware` `create-labware-collection`
`list-labware-collections` `delete-labware-collection`
`get-active-labware-collection` `set-active-labware-collection`
`get-active-protocol-collection` `set-active-protocol-collection`

Canonical order: `ot2-discover` (find the robot) → `ot2-plate-map`/
`ot2-normalize` (plan) → `ot2-compile` (offline validate) → `ot2-analyze` (the
robot's own simulate, no motion) → `ot2-position-check` (motion, no liquid) →
`ot2-run` → `ot2-status`.

**Start with `ot2-discover`** when you don't already know the robot's address:
every other `ot2-*` endpoint needs a `host`, the `ot2_host` setting is withheld
from the agent allowlist, and so there is otherwise no way to learn it. It
returns confirmed robots (a real `/health` with an Opentrons signature) plus
`probed`, the number of addresses contacted — an empty `robots` means "nothing
answered on those addresses", not "this network has no OT-2". It takes no host
list; to contact one specific robot pass `host` to `ot2-status`.
`ot2-deck-map` renders a plan's deck (slots 1-11 + trash) as text, offline —
not to be confused with `ot2-plate-map`, which maps a collection onto one
labware's wells.

`ot2-run` and `ot2-position-check` are **gated physical actuation**: both need
`{"confirm": true}` *and* a passing analysis, and refuse on an already-faulted
robot. Without `confirm` you get an analysis-only result and no motion.
`ot2-normalize` computes per-sample volumes to equalise DNA mass — pure compute,
no robot needed. "A plate is a collection": `ot2-plate-map` maps a plasmid
collection onto labware wells, and `ot2-cherrypick` turns a selection of those
plasmids — picked by NAME or id, not by coordinate — into transfer steps, using
the same mapping so the two doors cannot name different wells for one plasmid.
More picks than destination wells is refused (`422`, both counts named) rather
than silently truncated; `allow_partial: true` reports the `unplaced` instead.
A repeated destination well is refused too — it would pool two plasmids into
one well and make the destination map wrong — and `overflow` reports plasmids
past the source plate's capacity, the same figure `ot2-plate-map` gives. An
unknown `new_tip` spelling is a `400` in both this and `ot2-normalize` rather
than being silently swapped for the plan default, which would leave the steps
naming a tip policy the robot will not run.

## Enzymes

`list-enzymes` `list-custom-enzymes` `get-custom-enzyme` `create-custom-enzyme`
`update-custom-enzyme` `delete-custom-enzyme`
`create-enzyme-collection` `update-enzyme-collection`
`delete-enzyme-collection` `get-enzyme-collection`
`list-enzyme-collections` `get-active-enzyme-collection`
`set-active-enzyme-collection`

Enzyme collections scope a restriction scan to what's actually on the bench.

## Knowledge, literature, reference lookup

`reference-lookup` `recall-knowledge` `index-library` `ingest-url`
`remember-fact` `memory-list` `memory-forget` `learn-start` `learn-status`
`learn-results` `learn-list` `learn-merge` `babs-status` `literature-search`
`patent-search` `web-search` `wikipedia-search` `read-url` `uniprot-search`
`fpbase-search`

- `reference-lookup` is **local and instant**: curated registries of antibiotics
  with working concentrations, promoters, terminators, origins, Type IIS enzymes,
  strains and genotypes, binary/CRISPR vectors, base and prime editors, media,
  PGRs, recipes. Prefer it over your own recall for any named reagent.
- **Call `babs-status` first when anything in this cluster 400s**, or before
  you tell the user the corpus has nothing. The corpus tools shell a separate
  repo (the "Babs engine", usually `~/babs`), and three different things read
  alike from the outside: no checkout (`state: "missing"`), a checkout too old
  for this SpliceCraft (`state: "outdated"` — `missing` lists the scripts or
  flags it lacks and `hint` is the exact command to give the user), and one
  that works but has stopped growing (`update.stale`, with `update.timer`
  saying whether the nightly update is `enabled`; `update` and `config` are
  `null` when `state` is `missing`). It also reports which chat and embedding
  model a job you launch will run on (`config`), and `ready`. Read-only and
  local. **Never tell a user to clone the repo when `state` is `outdated`** —
  the directory is there and holds their corpus; relay `hint` as it is,
  including its `--dir`.
- `recall-knowledge` returns ranked **cited passages** from the local corpus, not
  a generated answer. `index-library` indexes the user's own plasmids, primers,
  parts and notebook into a private local pack, so recall can answer "which of my
  plasmids carries a KanR and a T7 promoter?"
- **Every search in this cluster is egress-gated (403)** behind
  `allow_online_lookups` ("Allow Babs online database lookups"):
  `fpbase-search`, `uniprot-search`, `literature-search`, `genbank-search`,
  `fetch-protein`, `wikipedia-search`, `web-search`, `patent-search`,
  `read-url`, plus `learn-start`, `ingest-url` and
  `recall-knowledge {web:true}`. That is a
  DIFFERENT setting from `allow_online_search`, which gates only `blast-online`
  and `hmmer-web` — see SKILL.md §7. `reference-lookup` and a plain
  `recall-knowledge` are local and ungated.
- `fetch-protein` loads a PROTEIN record by accession. `fetch` is
  nucleotide-only, so a `genbank-search {db: "protein"}` hit had nowhere
  to go even though `blast` and `hmmscan` both take protein queries. It
  returns the amino-acid `sequence` and loads nothing onto the canvas (a
  protein is not a molecule the map can draw); feed it to `blast`,
  `hmmscan` or `optimize-protein`.
- `web-search` has **three providers** and its `provider` field names the one
  that answered, so read it rather than assuming: a self-hosted **SearXNG**
  when the user set `searxng_base_url` (open-source, keyless), else **Brave**
  when a key is set, else keyless **DuckDuckGo**, which is best-effort and
  rate-limits (a `502` with a hint). You cannot set any of the three — they
  are egress configuration and outside the agent settings allowlist. If a
  SearXNG returns a 403 about `format=json`, relay it verbatim: that
  instance needs `json` added to its `search: formats:` list, which is a
  one-line change the user makes on their own server.

## Backup and maintenance

`snapshot-data` `reclaim-disk` `list-backups` `restore-backup`
`list-pre-update-snapshots` `restore-pre-update-snapshot`
`export-migrate-archive` `cite`

`cite` gives the APA reference, the BibTeX entry and the Zenodo concept
DOI for the version that is actually running — use it for a methods
section instead of writing a citation from memory. The DOI resolves to the
newest release; `version` is what is running.

**`snapshot-data` before a risky batch.** It takes a complete, restorable copy
of the data on disk right now and returns an `id` that
`restore-pre-update-snapshot` accepts — create, list, restore, all from here.
Do not reach for the daily snapshot tier instead: it writes one copy per file
per calendar day and the launch already took today's, so nothing you do
mid-session is covered by it. Retention is shared with `splicecraft update`'s
rollback copies (five, oldest first), so the reply reports what it `pruned`
and refuses with `409` rather than take the last copy it did not make
(`force: true` overrides). `reclaim-disk` does what a relaunch does — compress
and prune backups, bound the spillover, GC orphan blobs, prune expired daily
snapshots — and reports the bytes. It takes no parameter at all.

`list-backups` with no `label` summarises every user-data file across the
four-layer safety net (`legacy_bak`, `rotating_bak`, `snapshot`,
`lost_entries`). `restore-backup`'s `source_path` must come from a prior
`list-backups` response, and takes a fresh backup of current state first so the
pre-restore data isn't lost. Only ever on explicit user request.

Restoring the `settings` label does **not** roll back the egress gates
(`allow_online_*`), the SearXNG URL, the API credentials or the BABS/robot
keys: this machine keeps its own values for those and the response lists them
in `kept_local_settings`. They are human-only by design, and a whole-file
restore would otherwise have been a way around that.
