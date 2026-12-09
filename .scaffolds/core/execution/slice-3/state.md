# State: slice-3   (updated 2026-12-09, by the orchestrator)

Branch: `claude/core-repr-needs-2-694a35` (the integration branch)

## Where it stands

Gate 0 and the six review calls agreed; the designs revised by their reviews. HEADS merged (6c8e55fc6) and RECORDS
(b83471511), each reviewed; the merge checks green (quick 19,223, medium 1,098, `repr` heavy 48). GATE 1's fresh read
running.

## In progress

- GATE 1's fresh read of the spec against H1, H2, G1; its fixes a lane of their own (with the carried nits below).

## Next

GATE 1: the checks, the spec read against H1, H2, G1 by a fresh agent; the three needs reported; then PLACES.

## Followups

- JSON and MessagePack count a data form nested in `args` as two levels (the args list, then the node) where the
  S-expression reader counts one, so they refuse a nest past 256 that the S-expression reads to 512; on master
  already, for every data form (HEADS). To `packages/core/TODO.md` at the close.

- A `set` putting a hole into a typed slot inside a def body (`target: (arg t)`) is refused (`param.type`):
  `validateChanges` reads the value with no current language, so the hole check never runs; on master already, with or
  without record kinds (RECORDS). A GATE 1 fix or `packages/core/TODO.md`.
- RECORDS's review nits, for GATE 1's fix lane: merge's synthetic `set` holder's kind looked up in `theirs` at a stale
  `op.at` after a later move (the stale address on master already); validation counts a def's `parameters` key only
  where expansion counts all its params and custom data.
- A def nested inside a body is counted differently by the skeleton and by expansion; on master already (RECORDS).

## Blockers and open questions

- R16 (the S-expression reader's throughput) and R17 (CBOR columns aligned), sent later by the language's work as
  non-blocking: a stage 3 of this slice, or `packages/core/TODO.md`: the authors' call, asked at GATE 1. R18 (no
  empty `children` or `remarks` left by a patch): recommended inside PLACES, which rewrites the child lists.

## Verify

The instance's checks in `../../AGENTS.md` (Checks).
