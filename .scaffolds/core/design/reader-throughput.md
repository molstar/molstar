# Reader throughput: the S-expression reader and printer held to a measured rate, with no change to what they read and write

## Intent

The S-expression is a stored spelling, read whole when a document opens. A language
that wants its text spelling read at 20 MB/s or more, with its own node builder over `readForms` costing 15 to
20 %, is bound by the reader's rate. The reader is held to a rate a heavy test guards, and what it reads is fixed
by a recorded fixture (R16). A language that stores large trees as text also writes them: the printer's cost is
linear in its output, so a large tree prints in about the time it reads, its text byte for byte the same (R20).

## Precedents

- Hand-written tokenizers of fast JSON readers (one pass over char codes, no regular expression per token, numbers
  parsed from the codes, strings sliced once): taken, the techniques; not taken, a second reader (one reader, every
  rule kept).
- `repr`'s own text readers' heavy rows (`codec/_test/read.heavy.test.ts`), bounds in milliseconds with room for a
  slower machine: taken, the form of the guard.
- Wadler's and Oppen's pretty printers (a group's text measured once, then laid out against the width): taken, a
  subtree's one-line width computed once, bottom up, and its text built only where it fits.
- Clinger's fast path (a decimal read exactly when its digits and its power of ten are exact doubles): taken, a
  candidate float formed in one rounding; not taken, Ryū's tables (the string search's choices kept byte for byte).

## Decision

### T1 The rate and its guard

- **The text**: one seeded generator, shared by the guard and the profile (`repr/codec/_test/spec-text.ts`, its seed
  and atom mix named there): 10^5 nodes, three params a node (a symbol, a quantity, a string), about 6.5 to 7.5 MB in
  the `typed` dialect; the
  `strings` rows read the same text, valid in both dialects.
- **The goal**, on the reference machine named in the test's comment: `readForms` at least 30 MB/s in `typed` and
  45 MB/s in `strings`; `parseSexpr` (the reader and the node builder) at least 25 MB/s in `typed` and 35 MB/s in
  `strings`. Why these: a language's own builder over `readForms` then stays above 20 MB/s; `parseSexpr`'s figure is
  its own, since its node builder costs alike whatever the tokenizer does.
- **The guard** is a time in milliseconds a heavy row bounds (`itWithin`, best of three), set from the goal with room
  for a slower machine, as the text readers' rows are; and a ratio to `JsonCodec.decode` of the same tree
  (`ratioWithin`), which holds on any machine. The goal is a figure of the test, never a rule of the spec.

### T2 What it reads is unchanged

- **No rule moves**: every text reads to the tree and the issues (codes, offsets, paths) its fixture records: the
  codec conformance suite, the fuzz tests and the dialect tests unchanged, and a differential test over a corpus of a
  few hundred generated and hand-written texts (every atom kind, remarks,
  data forms, operators, errors at every kind of place): per text, in four readings (both dialects, remarks
  skipped and read, a language's data forms), the tree as the JSON codec's text (typed atoms in their tagged spelling),
  the issues whole (code, offset, path, hint; messages too) and a hash of `readForms`' forms; a medium sweep of
  seeded texts recorded by hash; recorded from the reader at
  the lane's base into a committed fixture under 1 MB by a script with an explicit `--update`, and compared after every
  change. A record that changes is a change of the reader's rules, reviewed as one; a
  text added to the corpus (a new conformance tree among them) appends its records, and `--update` changes no
  existing record without saying so. Why: a stored spelling's reader is its meaning.

### T3 The printer at a rate

- **Widths before text**: each layout spec's one-line width is measured once (memoized by the spec, as whether it holds
  a comment is) and never by building its text; the layout compares widths with the room left, then builds only what
  fits, appended in one walk. The cost is linear in the output. The text is byte for byte the string-building
  layout's: a property test against that layout, kept in the tests as the oracle.
- **`float32Text` by exact powers of ten**: the same search (the nearest `p`-digit decimal, then one unit either side,
  the nearest that reads back), each candidate formed as an integer times or over an exact power of ten (one rounding,
  as `Number` reads its string), not through `toExponential` and string parses. Where it cannot tell the string
  search's choice from rounding error (a decimal half within 10^-6, a value next to a power of ten) or the power leaves
  the exact table (below 10^-14, from 10^22), the string search answers. The same text for every float32: all 2^32 bit
  patterns checked once; a seeded sample and the edges in the tests.
- **The guard**: a column of 10^6 float32 triples and 10^5 small nodes of seven float32s printed whole within bounds
  with room for a slower machine (`print-rate.test.ts`, heavy by `itWithin`, a hundredth in the quick lane): the column
  under 3 s, the nodes under 2.5 s. As T1, the bounds are the test's figures, never a rule of the spec.

## Rejected alternatives

- **A second, fast reader for trusted text**: two readers drift. Rejected.
- **A second, fast printer for large trees**: two printers drift; the one printer is made fast. Rejected.
- **A budget without a guard**: a rate measured once is lost by the next change. Rejected.

## Consequences

- `repr/codecs/sexpr/read.ts`, the atoms' reading in `tree/` where the profile points (words, numbers, quantities and
  units by char codes, the regular expressions a fallback for non-ASCII; `tree/values.ts` `isUnitWord`); the
  imported names the read loop calls bound locally, since a module runner may reach an import through its namespace
  object each use; the address reader only if it shares the hot path.
- A heavy file for the rates; a differential test (quick representative, medium sweep).
- No rule of the reader's changes; the spec's Tests section names the fixture and the guard.
- `repr/codecs/sexpr/print.ts` (widths, the one-walk append), `util/number.ts` (`float32Text`); a heavy file for the
  printer's rate, an identity test against the earlier printer and `float32Text`'s string search (quick sample, medium
  sweep).

## Self-check

- Claim: the reader reads the spec at its goal on the reference machine, within its guard on any, and every text as
  its fixture records.
- Negated: a speed-up that changes an issue's offset or an atom's kind. The differential test reads every corpus text
  and compares it with the record
  the base reader left, failing on any difference.
- Claim: the printer writes any tree in time linear in its text, the same text as the string-building layout.
- Negated: a width that differs from its text's length, or a float32 whose fast candidate rounds otherwise than its
  string. The identity test prints seeded trees around the width's break in every layout and float32 words against the
  oracles, failing on any byte.

## In the specs

| Decision | Where | Lane |
|---|---|---|
| T1 the guard on the reader's rate | repr › Tests | THROUGHPUT, GATE3 |
| T2 one reader, its rules fixed by a fixture | repr › Tests | THROUGHPUT, GATE3 |
| T3 the printer linear in its output, its text unchanged | repr-codecs › Codecs | PRINT |
| T3 the guard on the printer's rate and its identity test | repr › Tests | PRINT |
