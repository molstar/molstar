# State: slice-3   (updated 2026-12-09, by the orchestrator)

Branch: `claude/core-repr-needs-2-694a35` (the integration branch)

## Where it stands

GATE 1 closed (891f4115d): HEADS, RECORDS and GATE1 merged and reviewed; quick 19,228, medium 1,098, `repr` heavy 48,
every check exit 0. Needs R12–R14 (the language's blocking three) built on this branch and reported.

## In progress

- None: PLACES waits on the authors' word on R16–R18's placement only for its scope (R18 with it, recommended).

## Next

PLACES (child-places P1–P4; R18 with it if agreed); GATE 2; the measurements; SPECREAD; the last gate; FINALIZE.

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

## Blockers and open questions

- R16 (the S-expression reader's throughput) and R17 (CBOR columns aligned), sent later by the language's work as
  non-blocking: a stage 3 of this slice, or `packages/core/TODO.md`: the authors' call, asked at GATE 1. R18 (no
  empty `children` or `remarks` left by a patch): recommended inside PLACES, which rewrites the child lists.

## Verify

The instance's checks in `../../AGENTS.md` (Checks).
