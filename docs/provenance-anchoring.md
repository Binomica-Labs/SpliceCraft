# Provenance: timestamps and external anchoring

SpliceCraft keeps a tamper-evident provenance ledger — an append-only hash
chain at `provenance/ledger.jsonl` in your data directory. This page explains
exactly what that chain proves, what it structurally cannot prove, and what
anchoring it to something outside your machine would and would not add.

Anchoring is **not built**. This page is the write-up of that decision, kept
here so the reasoning survives and so nobody has to re-derive it. For what the
ledger does today, see [Data safety and backups](data-safety.md) and the
Provenance section of the [Agent API](agent-api.md).

*External facts on this page were checked on 2026-12-27. Service availability
and project activity go stale; re-check before acting on them.*

## What the chain proves today

Each entry carries the SHA-256 of the entry before it. Altering or removing
anything written earlier invalidates every hash after it, so `ledger-verify`
can name the first entry that does not check out.

That is **order and integrity**. It is not time. Every `ts` field is written
from your own machine's clock, which the machine's owner can set to anything,
so the chain says *entry N came before entry N+1 and neither has changed* and
says nothing at all about the wall-clock moment either one happened.

That is a property of hash chains, not a gap in this implementation. No
rewrite of the module fixes it. The only thing that can is a record of the
chain's head held somewhere you do not control.

## What an anchor actually buys, and the direction matters

Anchoring means taking the chain head — one 64-character hash that commits to
the entire history behind it — and getting a third party to attest they saw it
before some time *T*. Everything already in the chain at that moment is then
provably older than *T*.

**The guarantee is one-directional, and this is the single most important
thing to understand about it:**

- An anchor proves the data existed **at or before** *T*.
- It never proves the data was created **at** *T*.
- It says nothing about how much earlier than *T* the data existed.

So an anchor supports *"this construct design was in my records by 14
November"*. It can never support *"I designed this on 14 November and not
before"*. For most working uses that is the useful direction anyway — showing
a design existed in your records by a given date, or showing that data
delivered to someone has not been altered since. But it does mean the
per-entry `ts` field stays unverifiable forever: anchoring bounds the chain at
anchor points, not entry by entry.

### Anchor cadence is your timestamp resolution

An anchor bounds only the entries that were already in the chain when it was
taken. Anchor once a day and an entry's provable age is "sometime on or before
that day"; anchor once a week and it is that week. There is no way to get a
finer bound than your anchor interval without anchoring more often.

That makes cadence a real design decision with a real cost, not a detail to
settle later.

## Option 0 — publish the head yourself

The cheapest anchor needs no new code at all. `ledger-verify` already returns
the chain `head`, and Master Delete hands back the authorizing entry's hash on
the way out. Writing that hash somewhere dated and outside the machine — a lab
notebook, a message to a collaborator, a commit in a repository you push — is
weak anchoring that costs nothing and works when the network does not.

It is weak because it depends on whoever holds that copy, and on them keeping
it. It is still strictly better than nothing, and it is available today.

## Option A — an RFC 3161 timestamp authority

Send a hash to a timestamp authority over HTTP; get back a signed token
binding that hash to a time. `openssl ts` speaks the protocol, and the token
is stored next to the ledger.

**For**

- One HTTP round trip, and the result is immediate. No second phase.
- The token is a few KB and verifies offline later, given the authority's
  certificate chain.
- A mature, widely implemented standard.
- Free endpoints exist — FreeTSA, EuroTSA, and Certum's public authority
  (free for private and non-profit use).

**Against**

- **You are trusting that authority.** If its signing key leaks, or it
  colludes, the token means nothing.
- If the authority shuts down, verification depends on having archived its
  certificate chain yourself. That archival is now your problem.
- Free endpoints make no uptime or longevity commitment, and none of them
  carries the EU "qualified" label — stated here as a property of those
  services and nothing more.
- Needs network access at the moment of anchoring.

The trust-one-party weakness is best cured by anchoring to two or three
independent authorities rather than by switching mechanism. They are cheap
enough that this is the obvious move.

## Option B — OpenTimestamps (Bitcoin)

Submit the hash to a free calendar server. It batches many hashes into a
Merkle tree and periodically commits the root into a Bitcoin transaction. The
stamp is later "upgraded" to carry the proof down to a block.

**For**

- **No single trusted party.** Verification reduces to *this hash is committed
  in block N, whose header says time T*.
- Free, no account, and the proof file is small.
- Still maintained as of this writing: client 0.8.0 (27 October 2026), server
  repository last updated 3 November 2026, and the public `alice` / `bob` /
  `finney` calendars responding.

**Against**

- **It is two-phase, and the second phase is where it silently fails.** The
  initial receipt is only the calendar's promise. Until the Bitcoin
  attestation is fetched, the stamp is *pending* and proves nothing beyond
  that promise.
- Latency is hours, not seconds — the `alice` calendar self-reports roughly
  1.24 h between transactions.
- Verifying needs block headers. A full node is the honest answer; a block
  explorer quietly reintroduces a trusted party.
- The project is in maintenance mode with no announced roadmap.

### The pending state is the failure shape this project exists to kill

A pending stamp reads as done and is not. That is the same shape as a splice
scan returning `[]` from an uncalibrated model, or a grammar reporting a clean
part because its forbidden-site map was empty — a check that looks like it
ran, and did not.

So if this is ever built, `ledger-verify` must distinguish *anchored in block
N* from *submitted, not yet anchored*, must never let the second read as the
first, and must say which one it means in its own response — the same
discipline as `above_calibrated` on the splice scan. A field that collapses
the two is worse than having no anchor at all, because it converts a known
limit into a hidden one.

(Reports of stamps left sitting pending for weeks circulate. The ones found
were single-sourced, so treat any specific number as a warning rather than a
measurement. The mechanism is the durable fact.)

## What building it would involve

- Extend `splicecraft_ledger` (L1) with the anchor submit/verify paths.
- A second append-only file, `provenance/anchors.jsonl`, beside the ledger.
- A `ledger-anchor` endpoint, plus anchor status surfaced in `ledger-verify`.
- Egress through the hardened opener in `splicecraft_net`, gated by the
  fail-closed `_demo_block_network_hook` like every other network path.

Two consequences follow from policy already settled elsewhere in the tree:

1. Anchoring is **network egress**, so it is off by default and **human-armed
   only, never agent-armable**. An agent that can both arm the gate and make
   the call has escalated itself; that is the `[INV-240]` finding and it
   applies here unchanged.
2. Anchoring sends **a hash and nothing else**. No sequence, no name, no
   file. That is what makes sending anything at all acceptable — but note
   that the authority or calendar still learns *that* you anchored, and how
   often, which is an activity pattern even when the content is opaque.

## Where this stands

Deferred, deliberately, and recorded under `[INV-250]` rather than built
quietly and half-done.

If and when it is picked up, the recommendation is **RFC 3161 first,
OpenTimestamps second and only if wanted**: one call, immediate, no pending
state, no block-header dependency, with the single-authority weakness cured by
using several independent authorities. OpenTimestamps is worth adding later as
an anchor that fails differently from the first — it should not be the only
one.

Until then, the ledger says plainly what it does not do, in its module
docstring and in the `ledger-verify` response, rather than reading stronger
than it measures. A test holds a deny-list of overclaiming words and checks
the outputs against it.
