# Plan: slice-4

The loop is [loop.md](loop.md); the items are [checklist.md](checklist.md).

Work id `slice-4`. What a language reading and writing large trees on `repr` still works around, read against
`master` in [drafts/inventory.md](drafts/inventory.md) (R20–R23): the S-expression printer at a rate (23 µs a small
node of seven float32s before it, 4.5 µs after), a section's id left implied by its head, `isUnder` public, and
a unit that opens with `/` (asked). One draft, [drafts/printing.md](drafts/printing.md). At the close the printer's cost is
linear in its output and its text byte for byte the same, a language may print its sections by head, and `isUnder` is
`repr/tree`'s. `@molstar/ui`'s and Seq\*'s seventh slices run beside it; none shares a file with this one.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `slice-1` to `slice-3` (closed) | values, definitions, heads | atoms, remarks, codecs, classes; definitions; dotted heads, record kinds, child places |
| `slice-4` | writing at scale | the printer's rate, implied ids, `isUnder`, a unit after a slash |

## The designs

| Design | Lanes |
|---|---|
| [reader-throughput](../../design/reader-throughput.md) by [drafts/printing.md](drafts/printing.md) P1–P3 | PRINT |
| [spellings](../../design/spellings.md) by [drafts/printing.md](drafts/printing.md) P4–P6 | SPELL |

## How this work runs

- Slice-3's loop as it stands ([loop.md](loop.md)); every merge runs the whole workspace's quick lane.
- A pure speed-up first proves its output unchanged: the recorded fixture (R16) and a seeded sweep print byte for byte
  as before the change, measured before and after in the brief.

## Done when

- PRINT: widths before text; `float32Text` by exact powers of ten, the same text for all 2^32 bit patterns; the rate
  guard (`print-rate.test.ts`) and the identity test (`print-identity.test.ts`) against the earlier printer.
- SPELL: `KindSpec.idIsHead` printed and read back (a round-trip test, a node of that kind with another id printing
  it); `isUnder` from `repr/tree` with its test and the copies on it; P6 as Gate 0 answers it.
- The checks pass: the repository's and the instance's (`../../AGENTS.md`).

## Gate 0

**Answered 2026-12-10** (the authors: "have the child session also fix 2-4. and 1 as recommended"): question 2 as
recommended, a unit may open with `/`; question 4, PRINT agreed as built; question 5, both fixed in this slice, a third
lane UTIL (an `HttpStatusError` with the status as data, `ungzip`'s output bounded); questions 1 and 3 later the
same day, as recommended (the author: "all as recommended"): R22 in, `KindSpec.idIsHead`. P6 built with UTIL, ahead of SPELL's other items.

1. **Scope**: R20, R22, R23 in; R21 as question 2. **Recommended**: yes.
2. **A unit opening with `/`** (P6): the reader takes `0.01/h` as a quantity of unit `/h`, or the spelling stays and a
   language writes `0.01h^-1`. **Recommended**: the unit (how people write a rate).
3. **The implied id** (P4): declared per kind by a language (`KindSpec.idIsHead`), the reader giving the head as the id
   when none is written. **Recommended**: yes. Alternative name: `impliedId`.
4. **PRINT built ahead of GATE 0** (the authors asked for the printer's fix at once): P1–P3 in this branch, uncommitted,
   proven byte for byte; its tick waits on this gate. **Recommended**: agree it as built.
5. **Two more core needs found in the same reading work, outside `repr`**: an HTTP status on the asset manager's errors
   (a 404 read from the message today), and `ungzip`'s stream path bounding its declared size by a ratio. In this slice
   (a third lane, `util`), or filed in `packages/core/TODO.md`. **Recommended**: filed; asked by their own work.

## Testing strategy

- PRINT: seeded trees around the break in every printing and float32 words byte for byte against the earlier printer
  (`print-identity.test.ts`, a medium sweep beside it); the rate by `itWithin` (`print-rate.test.ts`), a hundredth in
  the quick lane.
- SPELL: round trips with and without a language; the address test's table.

## Stages and lanes

### Stage 0

- GATE 0: this plan and the draft agreed.

### Stage 1

- **PRINT** (`briefs/print.md`, strong): P1–P3. Owns `repr/codecs/sexpr/print.ts`, `util/number.ts`'s `float32Text`.
- **SPELL** (`briefs/spell.md`, strong): P4–P6. Owns `repr/codecs/sexpr/read.ts`, `repr/tree/values.ts`,
  `repr/tree/index.ts`, `repr/schema`'s `KindSpec`. P4 touches the printer's node doc: after PRINT's merge.
- GATE 1: the rate measured, the fixture unchanged; the round trips.

### Last stage

- **FINALIZE** (the loop's).

## Measurements

| What | Path and test | Budget | Stage |
|---|---|---|---|
| the printer's rate | `print-rate.test.ts` (heavy by `itWithin`) | a 10^6-triple column under 3 s (0.74 s measured, 7.2 s before); 10^5 nodes under 2.5 s (0.45 s, 2.3 s before) | 1 |
| the reader's rate | `sexpr-rate.heavy.test.ts` | not lowered | 1 |

## Order and parallelism

PRINT first; SPELL after PRINT's merge (both touch `print.ts`). `isUnder` (P5) may go first, alone.

## Hot files (the orchestrator's only)

`packages/core/package.json`, `pnpm-lock.yaml`, `.v6/changelogs/`, `packages/core/TODO.md`, this work folder.

## Known risks

- A faster `float32Text` that differs on a rare float: the sampled sweep and the powers of two; a difference stops the
  lane.

### Re-plan 2026-12-10

UTIL (`util/data-source.ts`, `util/zip/zip.ts`, `util/internal/inflate-blocks.ts`, `util/internal/range-pages.ts`):
`HttpStatusError` (`status`, `code` `'http-status'`, `source`; the message as before) on a whole and a range download;
`ungzip` bounded by what its size holds and `GzipLimits.maxBytes` on every path. P6 in `tree/values.ts` with the
fixture's records re-recorded as a rules change (one corpus record, four of the sweep). And `patch/rows.ts` imports
`OrderedSet`'s functions, not its namespace (Seq\*'s viewer −3.9 kB).

## Out of scope

A second printer; `repr`'s definitions reached by a language that declares none (Seq\*'s viewer carries about 50 kB of
them; the authors, 2026-12-10, raised Seq\*'s size targets instead: "we can just increase the limit").

## Briefs to write

PRINT and SPELL after GATE 0.
