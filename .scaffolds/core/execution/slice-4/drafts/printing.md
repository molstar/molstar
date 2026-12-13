# Draft: the S-expression printer at a rate, a section's id implied, `isUnder` public, a unit after a slash (amends reader-throughput, spellings)

Amends [reader-throughput](../../../design/reader-throughput.md) (the printer joins the reader's rate) and
[spellings](../../../design/spellings.md) (an implied id; a unit's first character). Needs R20–R23
([inventory](inventory.md)).

## Intent

A language that stores its trees as text writes a large one in about the time it reads it, prints its sections as its
people write them, and uses `repr`'s own address test.

## Precedents

- Wadler's and Oppen's pretty printers (the text of a group measured once, then laid out against the width): taken, a
  subtree's flat width and text computed once, bottom up.
- Clinger's fast path (a decimal read exactly when its digits and its power of ten are exact doubles): taken, a
  candidate formed in one rounding; not taken, Ryū's tables (the string search's choices kept byte for byte).
- UCUM's unit grammar (`/h`, `1/s`): taken, a unit may open with `/` after a number.

## Decision

- **P1. Widths before text** (R20): each layout spec's one-line width measured once (a `WeakMap`, as `broken`), never
  by building its text; `layout` compares widths with the room left, then builds only what fits, appended in one walk
  (`flatTo`); the cost is linear in the output. The text is byte for byte the string-building layout's (a property test
  against it, kept in the tests as the oracle).
- **P2. `float32Text` by exact powers of ten** (R20): the same search (the nearest `p`-digit decimal, then one unit
  either side, the nearest that reads back) with each candidate formed as an integer times or over an exact power of
  ten (one rounding, as `Number` reads its string), not through `toExponential` and string parses; where it cannot
  tell the string search's choice from rounding error (a decimal half within 10^-6, a value next to a power of ten) or
  the power leaves the exact table (below 10^-14, from 10^22), the string search answers. The same text for every
  float32 (all 2^32 bit patterns checked once; a seeded sample and the edges in the tests).
- **P3. A rate and its guard** (R20): a column of 10^6 float32 triples and 10^5 small nodes of seven float32s printed
  whole under bounds with room for a slower machine (`print-rate.test.ts`, heavy by `itWithin`, a hundredth in the
  quick lane); the figures before and after in the changelog entry.
- **P4. An implied id** (R22): a language declares a kind's id implied by its head (`KindSpec.idIsHead?: true`). Its
  printer writes `(cell …)` for a node of kind `cell` whose id is `cell`, and the reader gives such a node its head as
  its id when none is written; a node of that kind with another id prints it. Without a language the printer writes
  every id. Why the language's: the tree has one id field; whether its text may leave it out is the spelling's rule.
- **P5. `isUnder` from `repr/tree`** (R23): exported as it is (an address at or below another), with its test; the
  copies in `patch/paths.ts` and its callers on it.
- **P6. A unit after a slash** (R21, asked): `UnitPattern` lets a unit open with `/` (`0.01/h`, `5/s`), so the word is a
  quantity in the `typed` dialect; or the spelling stays and a language writes `0.01h^-1`. **Recommended**: the unit,
  since `/h` is how people write a rate; a number then `/` then a letter reads as nothing else.

## Defaults

Nothing drawn. **Mock**: none.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `KindSpec.idIsHead` | false | every id printed | |
| the printer's bounds | 3 s a 10^6-triple column, 2.5 s 10^5 nodes | room for a slower machine | |

## Rejected alternatives

- A second, fast printer for large trees: two printers drift; the one printer is made fast.

## Consequences

- `print.ts`, `util/number.ts` (`float32Text`), `tree/values.ts` (with P6), `tree/index.ts`; the codecs spec's
  Printing; a heavy row.

## Tensions

- An implied id against "every tree prints back to the same tree": held, since the reader gives the head back as the id.

## In the specs

| Decision | Where |
|---|---|
| P1–P3 | repr › Codecs (`codecs.md`, the S-expression's printing) |
| P4 | repr › Codecs; repr › Schema (`KindSpec`) |
| P5 | repr › Addresses |
| P6 | repr › Values and Atoms |
