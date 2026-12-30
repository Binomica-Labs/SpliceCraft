# SpliceCraft

![SpliceCraft Logo](https://raw.githubusercontent.com/Binomica-Labs/SpliceCraft/master/splicecraftLogo.png)

[![PyPI](https://img.shields.io/pypi/v/splicecraft.svg)](https://pypi.org/project/splicecraft/)
[![DOI](https://zenodo.org/badge/1190666059.svg)](https://zenodo.org/badge/latestdoi/1190666059)
[![100% Python](https://img.shields.io/badge/100%25-Python-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![TUI: Textual](https://img.shields.io/badge/TUI-Textual-5A45FF?logo=python&logoColor=white)](https://textual.textualize.io/)
[![Tests](https://github.com/Binomica-Labs/SpliceCraft/actions/workflows/test.yml/badge.svg)](https://github.com/Binomica-Labs/SpliceCraft/actions/workflows/test.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Status: stable](https://img.shields.io/badge/status-stable-4EBF71.svg)](https://github.com/Binomica-Labs/SpliceCraft)

## Your whole cloning workflow, in the terminal.

SpliceCraft is a plasmid workbench that runs where you already work. Open a
map, edit the sequence, design primers, plan a Golden Braid or MoClo assembly,
BLAST a hit, check your Sanger reads, and keep a lab notebook — all from the
keyboard, in one place, no browser tab and no cloud account. Circular and
linear maps render as crisp Unicode braille graphics in any modern terminal,
and export to publication-quality PNG or SVG.

It's built by a practicing bioengineer for daily bench work: the bug reports
come from real cloning, and so do the fixes.

![SpliceCraft screenshot](https://raw.githubusercontent.com/Binomica-Labs/SpliceCraft/master/splicecraftScreenshot.png)

**Why give it a try:**

- **Fast and local.** No Electron, no web app, no login. `pipx install splicecraft` and you're designing in seconds.
- **It does the whole job.** View → edit → design → clone → simulate → verify → document — one tool that understands how those steps connect.
- **It guards your data like it's irreplaceable** (because it is — see below).
- **It's scriptable.** A 300+ endpoint local API and a stdlib CLI let an agent or a shell script drive every workflow.

## Quick start

```bash
pipx install splicecraft
splicecraft                      # empty canvas
splicecraft L09137               # fetch pUC19 from NCBI on launch
splicecraft myplasmid.gb         # local GenBank or .dna
```

Press `?` once running for the keyboard reference, or `Ctrl+K` for a fuzzy
command palette that jumps straight to any tool by name.

x86-64 Linux, Intel macOS, and Windows install entirely from prebuilt wheels.
On **ARM64 Linux** and **Apple Silicon**, one dependency (`primer3-py`) has no
ARM wheel and compiles at install, so install a C toolchain first
(`sudo apt install build-essential python3-dev`, or `xcode-select --install`).
On **Windows**, use Windows Terminal — the console is auto-configured for
UTF-8 + ANSI at startup, though this path is CI-tested via mocks and not yet
confirmed on real Windows hardware. If braille shows as boxes, toggle
**'ASCII plasmid map'** in Settings → Display.

Full matrix: [`docs/PLATFORMS.md`](docs/PLATFORMS.md) · other install methods:
[`docs/install.md`](docs/install.md).

## A workhorse that just works

Your plasmid library is months — sometimes years — of work, so SpliceCraft is
built to be a daily driver you never have to worry about:

- **Your data is sacred.** Every save is atomic, backed up (`.bak` + rotating
  timestamps + daily snapshots), and guarded by a "suspicious shrink" refusal
  that won't replace a 156 MB library with an empty file. Name collisions
  always ask — skip / copy / overwrite — and self-updates snapshot everything
  first. Bulk actions preview what they'll do, and one press of **`u`** puts
  the whole batch back.
- **The biology is correct, and proven.** Palindromes, Type IIS,
  origin-spanning cuts, wrap-around features, non-standard genetic codes, and
  IUPAC are pinned to the base — behind **12,000+ tests** plus property-based
  fuzzing on the biology, crash-injection on the save path, and concurrency
  fuzzing on the data layer.
- **We go looking for trouble.** A long list of sacred invariants
  ([`CLAUDE.md`](CLAUDE.md)) and multi-pass pre-release audits hunt edge cases,
  data-loss windows, races, and security gaps before they reach you.

Details: [`docs/data-safety.md`](docs/data-safety.md) ·
[`SECURITY.md`](SECURITY.md).

## A guided tour

Everything hangs off a menu bar across the top, read left to right. Full
reference: [`docs/features.md`](docs/features.md).

### BLAST

Search without leaving the app (`Ctrl+B`). **Local** runs BLASTN / BLASTP /
HMMscan against your own library in-process via `pyhmmer` — no external
`blast+` to install — with a one-click Pfam-A / NCBIfam downloader. **Online**
sends DNA, protein, a feature, or a whole plasmid to NCBI or EMBL-EBI and
tables the hits, with a Cancel that really stops. Agents can only search online
once you tick the setting for it, so a script can never silently ship your
sequences off-box.

### Enzymes

Drive the restriction overlay — all sites, unique cutters, 6+/4+ bp, or just
the Golden Braid connectors. Multi-cutters wear a live **superscript
cut-count** (EcoRI², BsaI³) that ticks down as you edit a site out. Build named
**enzyme collections** from the 200+ NEB catalog plus your own customs; the
active collection scopes every scan. Ask by whichever **name your supplier
uses** — Eco31I finds BsaI's sites, LguI finds SapI's, AarI finds PaqCI's.

### Features

A library for your reusable annotations — promoters, RBSs, tags, CDSs. Capture
a region off any plasmid, then drop it onto another to annotate or splice it
in. It ships pre-loaded: **Presets** opens a catalogue of 117 common elements
across 20 categories — AmpR, KanR and eight more markers, the pUC, p15A, f1,
SV40, 2μ and R6Kγ origins, T7 through CMV, EF-1α, U6, GAL1 and 35S promoters,
terminators and polyA signals, EGFP, mCherry and luciferase, His/FLAG/HA/Myc/V5
tags, TEV and thrombin sites, loxP, FRT and attR. Search it, tick what you
want, and copy it into your library. Every sequence was pulled out of a public
GenBank record rather than typed from memory, and each entry cites the
accession and how many independent submissions carry it byte-for-byte. Already have the plasmid
open? **File ▸ Annotate from library + presets** draws its markers, origin,
promoters and polylinker for you, on both strands and across the origin, with
a preview before anything lands and one **Ctrl+Z** to take it all back. Pasting
a new one instead? **New plasmid ▸ Annotate from library** does the same as you
create it.

**Picking which annotations to add, and removing ones you don't want.** The
preview lists every match: **Space** ticks the row under the cursor, then
**Apply ticked** adds only those — matching is by sequence, so it will
sometimes offer a call that is correct but not how you annotate that region.
**Apply all** always means all. To **remove an annotation without touching the
DNA**, select the feature — click it on the map, or move the cursor onto its
row in the **Features** sidebar on the right — and press **Delete**, or press
**Enter** to open the editor and click its **Delete** button. The annotation
goes, the bases stay, and **Ctrl+Z** puts it back. (With no feature selected,
**Delete** opens the base-edit dialog instead, so you can never delete DNA by
accident while aiming at a label.) **On a Mac** `Delete` means **`Fn`+`Delete`**:
the key labelled *Delete* is backspace, which the app reads as a different key —
the editor's button works whatever your keyboard does. **Enter** on a Features
row opens the editor if you'd rather change a feature than drop it.

**Ctrl+F** finds a subsequence fuzzily on both strands; **Ctrl+/** (or
**Ctrl+_**, the key to use where Ctrl+/ doesn't arrive, as macOS Terminal.app
is reported not to send it) jumps to a feature by name or type; **Ctrl+C** on
a CDS copies the protein rather than the DNA. **Alt+Shift+R** flips the whole
record end-for-end with every feature re-framed; **Alt+Shift+O** re-cuts a
circular plasmid so the cursor becomes base 1 — a real, undoable edit, refused
on a linear record. **File ▸ Find ORFs** runs a wrap-aware six-frame scan.

### Primers

A full-screen Primer3 designer for detection, cloning, Golden Braid, and
generic primers, each with a **Designed → Ordered → Validated** lifecycle.
Every design comes with a **pair check**: hairpins, self-dimers, the
primer-dimer between the two, and the Tm gap, judged the way Primer3 judges its
own designs — a hairpin is flagged when it holds a primer's 3′ end at the
annealing temperature, a dimer when it is stable above 47 °C. The
**Primer Check** tab runs in-silico PCR across your library: one primer lists
every plasmid it anneals to with % identity, strand, and position; two add the
amplicon length and the feature amplified, ranked ✓ / ⚠ / ~ / ✗, and the same
pair check for what you pasted. Binding is judged on the 3′ end, so a 5′
cloning tail lowers identity rather than vanishing. The library organises into
collections with fuzzy search, and imports/exports order-ready **CSV** —
generic or the **IDT bulk-upload** template.

Tick primers in the library and press **Add to map** to draw them on the open
plasmid. Where each one lands is worked out from the plasmid's own sequence
rather than from whatever coordinates the primer was stored with, so an oligo
imported from a spreadsheet — which has no coordinates and no orientation,
because the same 20-mer is a forward primer on one plasmid and a reverse
primer on the next — is placed by measuring both orientations and drawn facing
the way it actually extends. One that anneals nowhere on this molecule is named
and skipped rather than drawn somewhere wrong.

### Mutato

Site-directed mutagenesis. Point at a CDS, name the change (`L54A`), and
SpliceCraft designs the SOE-PCR primers — falling back to a 2-primer
modified-outer strategy near the ends, and only offering the shortcut when the
primer genuinely carries the change, so you never amplify wild-type by
accident. It also turns a pasted protein into an orderable CDS with
frequency-matched codon optimization.

Its **Scrub** tab cures a whole plasmid of restriction sites with no cloning:
pick the enzymes and SpliceCraft finds the minimal point changes that kill each
site — silent across every overlapping reading frame, never spawning a new one,
and reported when a site can't be cured silently. **Apply cure** re-circularizes
by QuikChange or Golden Braid, really digesting and ligating each amplicon, so
**History** reads as a genuine assembly.

### Synthesis

A gene-synthesis composer in three tabs. **DNA** is a scrolling linear editor
with strand markers, feature stripes, live translation, feature-aware paste,
click-to-highlight restriction sites, and zoom-to-overview. Its side panel lists
your own snippets and the preset catalogue together, so a T7 promoter or a
His tag is two keystrokes away; an inserted preset carries its GenBank
accession into the annotation. **Protein** fills
codons in from your chosen table as you type, with a built-in motif library
(His6, FLAG, HA, TEV, P2A, NLS, +30) and a tabbed codon-table manager that
builds tables from an NCBI genome, a local CDS file, Kazusa, or TSV. A pasted
table that leaves some amino acid with no codon at all is turned away where
you paste it, naming the residue: optimization would otherwise only fail later,
on the first protein that happened to contain it. Three
tables ship — E. coli K12 and both *Nicotiana* — and a plant design is also
screened with the trained splice matrix, not just the `GTRAG` consensus the
matrix outscores. That screen tells you how hard it looked: its cutoffs sit at
a 1% false-positive rate, so roughly half of real donors fall under the bar,
and every result says so rather than letting an empty list read as "clean".
Ask for a `splice_margin` and it repairs the near-misses too.
**Operon Design** reverse-designs every RBS in its real assembled context, and
domesticates a *natural* operon by curing forbidden Type IIS sites with
primer-encoded synonymous edits.

Compose a part, hit **Clone Fragment**, and pick a path: a modular grammar
hands it to the Domesticator; Gibson or Traditional open the Constructor.
Ordering synthetic instead? **L0 Fragment** wraps the sequence in the correct
nested overhangs for direct synthesis — two-tier aware, so a category pair
nests inside the entry vector's external pair automatically.

### Parts

Your **Parts Bin** — the Level-0 blocks for grammar-based assembly, in
per-grammar bins. Multiple bins live side by side as collections, so a yeast
toolkit and a plant toolkit never get mixed up.

### Constructor

The assembly bench: Traditional, Gibson, Golden Braid, MoClo, or your own
grammar, driven by a 4-source part picker. Every assembly lands as one library
entry carrying every parent feature forward, so you can trace a finished L3
construct back to its L0 parts. A cloning site the ligation puts back together
reads as intact rather than broken in two, and each junction's sticky overhang
is labelled with the bases that actually anneal there. A **linear** donor — a
stored fragment, a gBlock — clones like one: cutting it at both ends releases
your insert and discards the two off-cut ends, the way you would on a gel.
Traditional cloning also answers the question the product alone can't: **what
else will grow on the plate**. A backbone whose two ends match each other —
one enzyme, two blunt cutters, or a pair like SalI and XhoI that both leave
TCGA — closes with no insert at all, and that empty vector is where most empty
colonies come from. Simulate flags it, says whether a diagnostic digest could
even spot it, and names the fix. Double inserts, a shorter chain closing
without the rest, and flipped or swapped fragments are listed too; a reaction
with no such route says so outright.
Deleted something by mistake? **`u`** brings it
back — the last 100 deletions of the session are undoable.

Ordered a synthetic fragment and it arrived? **New Part from Syn Frag** *runs
the cloning* — cutting fragment and entry vector, ligating, closing the circle
— then files the part and saves the finished L0 plasmid with its History. A
fragment whose ends don't match the type you picked is turned away rather than
filed as a part that can't assemble.

### Simulator

In-silico PCR and agarose gels. Pick a template, run the PCR, then save the
amplicon or send it to a gel lane. Gels render at 0.5–4% on a real
Helling–Goodman–Boyer mobility curve; stack lanes, save a gel to reload later,
or cite it as `&<gel>` in your notebook.

### CRISPR

Scan the open plasmid for guide sites — SpCas9, SaCas9 or LbCas12a — and get
ranked with the concerns named rather than scored: a `TTTT` that stops Pol III
mid-transcript, a GC window out of range, a spacer that folds on itself. Pick one
and the annealed cloning oligos land on your clipboard, with the 5' G added only
when the spacer needs one. **It will not claim to check off-targets
genome-wide** — that needs an index this program doesn't have, so it searches the
plasmid in front of you and tells you how many base pairs that was. And there's
no efficiency score, because a number that looked like one and wasn't would be
worse than the flags you can check.

`Alt+Shift+G` edits a *residue* and lets the DNA follow: pick a CDS, a residue
number and the new amino acid, and the codon it resolves to is shown — through
the strand, the reading frame offset, any introns and the origin — before
anything changes.

### Regulettuce

Read the open plasmid the way a *plant* would. **`Alt+Shift+L`** gives you three
scans, and the most useful column in all of them is the one saying how much the
hit means.

**Cis-elements** finds the curated plant regulatory set — ABRE, G-box, DRE/CRT,
W-box, GARE, the light and seed and circadian elements — and shows next to every
hit how often it turns up in DNA that *isn't* a promoter. Other tools will tell
you your promoter contains a GT1-motif; this one tells you GT1-motif is in 94.8%
of random 400 bp windows, so finding one means nothing. Every element is graded
**enriched** through **ubiquitous** to **depleted**, measured over 3,089 verified
plant transcription starts against a composition-matched genomic background, and
the status line says how many of your hits chance alone explains on your own base
composition.

**TATA boxes** are measured *from a start site*, never hunted loose. `TATAWA`
turns up once per 429 bp of real plant DNA — about 47 times on a 10 kb plasmid —
so position is the whole signal; it reads the start sites off your CDS features
and flags the hits landing in −40..−31, where real ones pile up. No anchor, and
it tells you rather than showing an empty table, because an empty table reads as
"none" when the truth is "not asked".

**3'-end risk** catches the failure that costs a month: a stretch of your
construct that a plant reads as the end of the message, truncating the transcript
while the DNA sequences perfectly.

**It will not predict a poly(A) site.** A position-specific model trained on 600
real plant poly(A) sites located them *worse than chance*, so there's no arrow to
draw and no field to hold one. There's no plant promoter-strength score either —
the best composite managed AUC 0.646 — and no Y-patch scan, because the
"plant-specific" pyrimidine patch measured 1.05× over background. Ask
`regulettuce-calibration` and it hands back every number, including the ones that
killed the features it doesn't have.

### Compare two sequences

Press **`Alt+A`** to align library plasmids against whatever you have open — up
to 20 at once. Each lands as its own lane under the linear map: **blue** where
it matches, **red** where it doesn't, grey for gaps, magenta for a region that
went in backwards. Zoom in (`+`) and each lane switches to showing the other
sequence's actual bases, one per column, so a single-base change is legible;
zoom out and that change survives as a red fleck rather than averaging away.
Click a lane to jump the sequence panel to that spot.

**`Alt+L`** lists your alignments, and `Enter` on one opens the base-by-base
view: target above, query below, mismatches in red, deletions as `─`, with the
features each column falls in shown alongside — plus match / mismatch / gap
counts and identity both with and without gaps. `File ▸ Diff with another
plasmid…` does the same for a single pair and reports inverted segments.

This is the same machinery the Sequencing tab uses; the difference is only what
you feed it.

### Sequencing

Verify constructs against real reads. Drop in a Plasmidsaurus `.zip` or fetch a
run straight from their API, then walk run → sample → target and **Align**: the
read lands as a colored bar (blue match / red mismatch / gray gap / magenta
inverted) on the linear map — click it to jump the sequence panel to that exact
spot. A region that went in **backwards** is recognised as such instead of
being written off as a bad alignment: SpliceCraft re-checks the parts that
don't match against the reverse complement and marks the ones that do. **Bulk
auto-align** matches a whole folder in one pass. The **Verification Report**
grades every construct (✓ verified / ⚠ near / ~ partial / ⇄ inverted /
✗ divergent), and a true sub-100% identity never rounds up to "100%".

Reads that cover only part of the plasmid are placed on their own terms, at
any length: a 10 kb nanopore read or a 50 kb one is anchored on the stretch of
reference it actually spans, so an insert it is missing shows up as the
deletion it is rather than as a wall of invented differences. A verdict only
ever describes the bases a read reached and the basecalls good enough to
judge — "matches" is never reported beside a difference the reads agree on,
and "inverted" means the orientation is the *only* thing wrong. A read with
nothing readable in it at all comes back "inconclusive" rather than
"mismatch": no information is not evidence against your clone, and one usable
read beside it still decides.

Drop in a Sanger `.ab1` and **Check against canvas** asks the question you
actually care about: *is that mismatch real?* Both ends of every trace are
unreliable, so SpliceCraft reads the basecall quality under each difference and
reports "1 real change, 1 in unreliable basecalls" rather than a flat count —
which is what stops a good clone reading as divergent because the chemistry ran
out. A read with no recorded quality says so instead of guessing.

Hand the API a raw **FASTQ** and it answers a different question: *is this
culture one thing?* Per-base allele fractions across all the reads, so a
sub-population shows up as "this base is 10% T" rather than being averaged
away. It matters because a consensus is a single read — a population of
escapers each carrying a different inactivating mutation, none of them
dominant, consenses back to wild type and looks perfectly clean. Differences
sitting in unreliable basecalls don't get a vote — at 1% the instrument's own
error floor looks like a sub-population — but they are still reported, with
the reason they were set aside, because a mixture nobody could read clearly is
not the same answer as a clonal culture. Tell it the platform —
nanopore, Illumina or Sanger — and the noise floor matches the instrument;
homopolymer indels are shown but don't get a vote, because every sequencer
miscalls run length. The verdict reads the *shape* of the distribution rather
than counting positions, so one clone's platform noise doesn't masquerade as a
mixed culture.

### Expression

Two questions a plasmid map alone won't answer. **Where does transcription
start and stop** — a σ70 promoter scan and an intrinsic-terminator scan, both
wrap-aware, one record per hairpin. And **what else transcribes this gene**:
SpliceCraft walks the circle from every promoter to every CDS and reports the
ones that reach it, the terminators in between, and whether they actually stop
anything. A plasmid is a circle with no ends, so checking the terminators
*downstream* of a cassette — the natural thing to do — cannot see a read-through
arriving from behind. It separates "nothing is aimed at this gene" from
"nothing the **host** polymerase can read reaches it", which is the difference
between a cassette that is silent by design and one that is silent in the
strain you actually transformed. **Codon analysis** reads an existing CDS the
way the optimiser writes one: GC3, CAI, rare-codon load, tandem rare runs, the
worst window, and the 5' ramp on its own.

And **what the ribosome actually sees.** Given an annotated transcription unit,
SpliceCraft reconstructs the mature mRNA — splicing out annotated introns, never
guessed ones — and scores every ATG a scanning ribosome meets on it. The upstream
ones come back *ranked*, strongest initiation context first, because that is the
one that captures ribosomes and starves your real start codon. Ranking is done
with a plant initiation matrix trained against the upstream ATGs it has to
compete with: it puts a real plant start above a competing upstream ATG 77% of
the time, against 71% for the −3/+4 consensus rule everyone quotes, and unlike
that rule it can still order the ATGs *inside* its own "strong" bucket — where
38% of real plant starts and 13% of upstream ATGs land together. Scores read as
a percentile against real plant start codons, and the model publishes what it
refuses to do: no initiation rate, no window past +4 (extending it scores better
by reading coding-vs-UTR base composition, which says nothing about
initiation), and no number at all for an ATG too close to the 5' end to score.
The separate answer that matters most is **which upstream ATGs splicing
removes** — the ones a screen run against the plasmid sequence reports as
hazards and the ribosome never meets.

### Experiments

A genuine lab notebook in markdown: a split-pane editor, entries grouped into
**projects**, and live colored cross-references — type `@plasmid`, `!action`,
or `&gel` and `Ctrl+G` jumps to the source. Attach images, previewed inline,
and spellcheck with `F7`. Attachments are no longer images only — the
`.ab1` the vendor sent, the plate-reader CSV, a supplier PDF all live with
the entry, images previewing inline and everything else listing as a file.

It reads back, too. The filter box narrows the open project as you type
(`#tag` filters by tag); `Ctrl+F` searches **every** project — words that must
all appear, in the title, the tags or the body, with the matching line shown
beside each hit. From the other direction, `n` on a library row answers *what
did I already write about this plasmid?* and opens those entries.

**Protocol** pulls a plasmid's recorded build steps straight into the entry, so
you stop retyping what the program already knows — and because it only writes
steps that were actually recorded, there is no invented transformation in it.
**Steps** does the opposite for work not yet done: pick the bench actions and
you get a heading per step with its tag. **Copy** starts a new entry from one
you already wrote. `Ctrl+E` exports an entry or a whole project to Markdown
(the body verbatim, so it pastes back with its refs intact) or to a standalone
HTML page with the stylesheet inlined, ready to print or send.

### History

Every plasmid remembers how it was made. **History** opens with a **Protocol** —
a numbered recipe that reads left → right like the bench — above a lineage tree
you can drill into as deep as you like. Pick any step and you get everything the
record holds: what it did and where, the conditions, the primers with each
binding site's position, strand and Tm, the fragment's end chemistry, and the
enzymes regenerated.

If a record claims something the plasmid doesn't bear out — a site that isn't
there, a primer that no longer binds — the view says so instead of presenting
it as fact. It only ever reports: your sequences and your history are never
edited to make a warning disappear. Lineage rides along through `.dna` import /
export, and `recover-history-from-dna` finds the original by sequence — even
under a different name — to put a lost build record back.

### BABS

A chat assistant that lives next to your plasmids: a direct conversation with a
**local [Ollama](https://ollama.com) model** — no cloud, no API key, nothing
leaves your machine. Streaming markdown answers, a **❤ context lifebar**, slash
commands, and a copy-pasteable transcript (**Ctrl+E** exports it).

Flip **Agent** on and Babs can *drive SpliceCraft herself*, calling the same
endpoints the `--agent` API exposes — read the plasmid, design primers, run a
digest, clone, manage the library, even drive the OT-2 — with everything
showing up live in the app, and if a change you asked for failed or never ran,
the turn ends by saying so, whatever her answer claims. She **asks before every
write** by default;
destructive whole-library wipes are never reachable, and **physical robot
motion always asks first**. Turn **Corpus** on and answers come grounded in a
research corpus with cited sources, grown by the built-in **paper scraper** and
topic-focused **Learn** crawls, or by indexing **your own library** into a pack
that is private by construction. Online database lookups (FPbase, UniProt,
Europe PMC, NCBI, patents) stay off until you tick the setting, and even then
only your query string is sent — never your sequence. Whatever she reads online
is treated as data, never as instructions, and once she has read something from
the web, even hands-off mode asks before she changes your data. Any local model
works: one without native tool calling gets a JSON protocol that Ollama
enforces, and — from a source checkout — `scripts/babs_eval.py` grades your models on
everyday tasks.

Needs Ollama running locally; `splicecraft babs-setup` bootstraps the engine in
one command (`--update` brings an older checkout current, and a re-run keeps
your model settings). The tab shows which model its background jobs run on and
when the corpus last updated, and says so when it has stopped growing. Details:
[`docs/features.md`](docs/features.md).

### AUTOLAB

SpliceCraft drives an **Opentrons OT-2** liquid handler. **Find Robots** scans
your network for OT-2s; the **Deck** draws the robot top-down as a clickable
grid you fill with labware; the **Designer** builds an ordered step sequence
(transfer, distribute, consolidate, mix, delay, pause). A **Library** tab binds
a deck plate to a plasmid collection so wells map to your plasmids — then
cherry-pick, replate by identity, or normalise DNA to a target ng/µL. Compile
to a real Opentrons protocol, analyze on the robot's simulate, and run it
behind Arm + a clean analysis + health, calibration, pipette and door checks,
with live Pause / Resume / Abort and a telemetry panel (state, progress + ETA,
fault banner). Every bit of it is scriptable.

### File & Settings

**File** opens / fetches (NCBI) / saves / exports (GenBank · FASTA · GFF3 ·
map image as PNG/SVG, one plasmid or a whole collection), bulk-imports a
folder (and, if you tick *Include subfolders*, every folder inside it), and
restores from backup; every GenBank it writes stamps a traceable `Created by
SpliceCraft v…` COMMENT. Exports are checked against the published format
specs — the NCBI/INSDC GenBank layout, the ENA EMBL flat file, GFF3 1.26 — by
validators written from those documents, and then re-read with parsers that
did not come from this project, so what leaves SpliceCraft opens anywhere; and
files arrive tolerantly, byte-order marks, Windows encodings and odd line
endings included. It also hosts the **selection → cloning hub**
(**Alt+Shift+P**): highlight any DNA and pick Traditional, Golden Braid /
MoClo, or Gibson — each opens pre-loaded with the selection *and its
features*. **Migrate Data** packages your entire setup into one
checksum-verified `.zip` to move between machines; **Master Delete** is a
triple-gated full wipe. **Settings** collects every toggle plus the grammar,
entry-vector, enzyme-collection, and codon-table editors.

### Scripting

A 300+ endpoint localhost JSON API (`splicecraft --agent`, or `--headless` for
a no-UI server with a `/healthz` probe) and a stdlib-only CLI
(`splicecraft-cli`, including a `call` passthrough to every endpoint) drive
every workflow. `/tools` self-describes each endpoint's request schema.
`check-primer-pair` analyses a whole PCR pair against a template — each 3′
annealing arm's Tm, hairpins and dimers on the full tailed oligos, every
product with its size including the tails — and every Tm-reporting primer
endpoint takes a `tm_profile` (`benchling_compatible` reads the same oligo on
Benchling's scale, ~4–5 °C lower; `list-tm-profiles` gives the conditions).
A **tamper-evident provenance ledger** records every successful agent write to
an append-only hash chain (`provenance/ledger.jsonl` in your data directory):
each entry carries the SHA-256 of the one before it, so altering or removing
anything written earlier shows up immediately. `ledger-verify` recomputes the
chain; `ledger-tail` reads recent history. It proves **order and integrity, not
time** — every timestamp is your own machine's clock, not anchored to anything
outside it, and the app never claims more than that. What an external anchor
would and would not add is written up in `docs/provenance-anchoring.md`, along
with why it is not built. There is deliberately no endpoint that writes an
entry: an actor that can author its own ledger entries can author its own
alibi. Master Delete records its human authorization before wiping, and hands
back the final chain hash on the way out — the ledger is erased with everything
else, because a clean slate with exceptions is not one. `get-settings` likewise
now reports the settings an agent may **not** write, with the reason
(credential, network gate, retargeting, dedicated endpoint, or internal) — for
a credential it reports only whether one is configured, never its value. A
setting that *names* something — your active enzyme, protocol or labware
collection, your grammar — is now checked against what exists before it is
written, and refused if it would point at nothing; clearing it is still fine.
Pointing the active enzyme collection at a name with a typo used to be
accepted, and a collection that isn't found reads as no collection at all,
which means every restriction scan quietly widens to the full catalog while
still looking like your curated list.
`capture-features` pulls a plasmid's annotations into your feature library so
you can re-annotate them onto other constructs — the agent API could add
features to the open record but had no way to put one in the library.
`fetch-protein` loads a protein record by accession, which a protein search
hit previously had no way to follow up on. `cite` hands back the APA
reference, BibTeX entry and DOI for the version you are running, and
`eval-rna-structure` scores a structure you already have on the same scale
`fold-rna` reports. `save-cassette` files an assembled expression cassette
into the library with every element as a properly typed feature, and refuses
a frameshifted one unless you insist. And a GenBank file the reader had to
repair now says so through the API as well as in the app, so an agent is told
when the record it loaded is not quite the file on disk. `snapshot-data` takes
a complete, restorable copy of your data on demand — before a batch of changes,
rather than only at launch — and hands back the id that restores it, while
`reclaim-disk` reclaims the space the backup safety nets have built up, doing
only what a relaunch would already do. Both say what they removed: a recovery
copy that silently stopped existing is the one thing worse than not having
taken it. A cherry-pick for the OT-2 can now be asked for by plasmid name
rather than by well, and a codon-usage table can be pasted in as the table you
exported, counts per thousand and all, instead of being retyped as whole
numbers. `--agent --read-only` attaches **alongside a running GUI** — every read answers,
every write returns 409 naming the process holding the lock, and nothing on
disk changes (`status` reports `read_only` and that PID, so a UI can grey out
its writing half with the reason attached instead of discovering it on a
click). Reads such as `get-sequence`, `plasmid-overview`, `find-sequence` and
`predict-transcript` take an optional `entry` naming a library entry, so a
read-only session can answer about what it is browsing without loading it onto
a canvas the GUI owns (`docs/agent-api.md` lists every one of them — a count
here only goes stale). A read handed some *other* spelling of which molecule —
`name`, `id`, `sequence`, `plasmid`, `collection` — refuses with a `400`
naming the key rather than quietly answering about the canvas instead. `ot2-discover` answers *where is the robot*: it sweeps your own network (USB
link-local included), confirms each candidate with a real health check carrying
an Opentrons signature, and reports how many addresses it contacted alongside
what it found — so an empty answer reads as "nothing replied on these
addresses", never as "you have no robot". Every other `ot2-*` call needs an
address, and the saved one is not a setting an agent may read, so without this
an agent on a fresh machine could neither find the robot nor be told where it
was. It takes no address list of its own, by design; to reach one specific
robot you name it to `ot2-status`. `ot2-deck-map` draws a planned deck as text
without a robot attached. `--workbench-dir ./ui` *also* serves a browser UI
from the API's own origin, so a front-end needs neither CORS nor a
hand-copied token — it arrives as `window.SPLICECRAFT = {token, version,
data_dir}`, and the bundle may serve molecular coordinates (`.pdb`, `.cif`,
`.mmcif`, `.bcif`) alongside its own assets (or
`--cors-origin http://localhost:5173` to allow one named origin while you
develop against a hot-reloading dev server). See
[`docs/agent-api.md`](docs/agent-api.md) and [`docs/cli.md`](docs/cli.md).

### Claude Skill

SpliceCraft ships a [Claude Skill](https://docs.claude.com/en/docs/claude-code/skills)
that teaches Claude to drive the agent API properly — how to connect (including
attaching read-only to a session you already have open), the canvas-vs-library
model, the coordinate convention, the preview-then-commit pairs, and the failure
modes that look like success (a Golden Gate that can't close answers HTTP 200
with `ok: false`). To use it, copy it into a project or your user config:

Install it as a Claude Code plugin — this repo is also a plugin marketplace:

```bash
claude plugin marketplace add Binomica-Labs/SpliceCraft
claude plugin install splicecraft@splicecraft
```

Or copy the folder in by hand, if you'd rather not add a marketplace:

```bash
# from a checkout
cp -r plugin/skills/splicecraft ~/.claude/skills/

# from an installed copy (find_spec locates the package without importing it)
SC=$(python3 -c "import importlib.util,pathlib;print(pathlib.Path(importlib.util.find_spec('splicecraft').origin).parent)")
cp -r "$SC/plugin/skills/splicecraft" ~/.claude/skills/
```

Claude then picks it up whenever a task involves plasmids, cloning, primers or a
`.gb`/`.dna` file. The skill is documentation only — nothing imports it, it adds
no dependencies, and it makes no changes of its own. It costs ~340 tokens of
always-on context and loads the rest only when it fires.

## Documentation

| Topic                         | Where                                                                |
|-------------------------------|----------------------------------------------------------------------|
| Install methods               | [`docs/install.md`](docs/install.md)                                |
| First five seconds with pUC19 | [`docs/getting-started.md`](docs/getting-started.md)                |
| Full feature list             | [`docs/features.md`](docs/features.md)                              |
| Keybindings + menus           | [`docs/keybindings.md`](docs/keybindings.md) — **on macOS, Option is not Alt until you configure it** |
| Data safety + backups         | [`docs/data-safety.md`](docs/data-safety.md)                        |
| Agent API (HTTP)              | [`docs/agent-api.md`](docs/agent-api.md)                            |
| CLI sidecar                   | [`docs/cli.md`](docs/cli.md)                                        |
| Architecture                  | [`docs/architecture.md`](docs/architecture.md)                      |
| Sacred invariants             | [`CLAUDE.md`](CLAUDE.md)                                            |
| Contributing                  | [`CONTRIBUTING.md`](CONTRIBUTING.md)                                |
| Security policy               | [`SECURITY.md`](SECURITY.md)                                        |
| Changelog                     | [`CHANGELOG.md`](CHANGELOG.md)                                      |

## Tests

```bash
python3 -m pytest -n auto -q                  # full suite (~5–6 min on 8 cores)
python3 -m pytest tests/test_dna_sanity.py    # biology correctness only (< 2 s)
```

All tests run offline against synthetic `SeqRecord`s and monkeypatched data
paths; the autouse `_protect_user_data` fixture guarantees no test can write to
real user files.

## Maintenance

Actively maintained by a practicing bioengineer running real cloning workflows
in it daily; releases typically go out the same week a problem surfaces at the
bench. Issues and PRs welcome — see [`CONTRIBUTING.md`](CONTRIBUTING.md) before
opening a non-trivial one.

## Citing SpliceCraft

If SpliceCraft did part of the work in something you publish, please cite it.
Every release is archived on [Zenodo](https://zenodo.org/) with its own DOI, so
a methods section can point at the exact version that produced the design. The
concept DOI [`10.5281/zenodo.21960400`](https://doi.org/10.5281/zenodo.21960400)
always resolves to the newest release.

```bash
splicecraft --citation     # APA reference + BibTeX, pinned to your version
```

The repository also ships a [`CITATION.cff`](CITATION.cff), so GitHub's **Cite
this repository** button exports APA or BibTeX directly.

### Preprint

A manuscript describing SpliceCraft — its design principles, data-safety
model, calibration discipline, and an account of what went wrong building it
with LLM assistance — is being prepared for submission. The working draft
lives in [`paper/`](paper/) and is **not peer-reviewed**; it is in the
repository so that every figure in it can be checked against the code it
describes, which is the point the paper itself argues for. Until it is
posted, cite the software via the DOI above rather than the draft.

## License

MIT
