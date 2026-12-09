# State: slice-3   (updated 2026-12-09, by the orchestrator)

Branch: `claude/core-repr-needs-2-694a35` (the integration branch)

## Where it stands

GATE 1 closed (891f4115d). PLACES merged (df8e140e6) and reviewed, with R18; the authors' amendments to P4 and H2
agreed; GATE 2's checks green (quick 19,259, medium 1,101, `repr` heavy 51); GATE 2's read done, its design lines
fixed (4ecb21ea9), its code and spec fixes merged with lane GATE2 (b7be5e913); GATE 2 closed. Stage 3's designs agreed and reviewed, the padding by nested
self-describe tags.

## In progress

- ALIGN and THROUGHPUT, beside each other.

## Next

Their reviews and merges; GATE 3; the measurements; SPECREAD; the last gate; FINALIZE.

## Followups

- JSON and MessagePack count a data form nested in `args` as two levels (the args list, then the node) where the
  S-expression reader counts one, so they refuse a nest past 256 that the S-expression reads to 512; on master
  already, for every data form (HEADS). To `packages/core/TODO.md` at the close.

- A def nested inside a body is counted differently by the skeleton and by expansion; on master already (RECORDS).

- The S-expression read heavy row (`codec/_test/read.heavy.test.ts`, 900 ms bound) fails under another process's
  load though 2.3× its measure; the heavy lane runs alone (the loop's rule), else it reads as a regression.

- The ref index's chunks below an id-less child keyed by position, not by old index (child-places' Consequences):
  correct, the build within 1 % of the parent; an insert at `k` rebuilds the chunks after `k` (PLACES's review).
- MessagePack's typed columns unaligned the same way CBOR's were (column-alignment's review): a padding count in the
  ext payload.
- `patch/lcs.ts`'s bounded longest common subsequence is generic: a candidate for `algorithms/sequence` (a public API:
  the authors').

- The method (for the fold-back): a gate's check run stages `packages/core` while a gate reader writes a scratch test
  in the tree; one was committed by the next scaffold commit (32755b39a, removed 074d5c127). A reader's scratch files
  go outside the tracked tree, or the checks run after the read.

## Blockers and open questions

- None.


## Verify

The instance's checks in `../../AGENTS.md` (Checks).
