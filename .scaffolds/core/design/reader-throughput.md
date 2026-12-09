# Reader throughput: the S-expression reader held to a measured rate, with no change to what it reads

## Intent

The S-expression is a stored spelling, read whole when a document opens. A language
that wants its text spelling read at 20 MB/s or more, with its own node builder over `readForms` costing 15 to
20 %, is bound by the reader's rate. The reader is held to a rate a heavy test guards, and what it reads is fixed
by a recorded fixture (R16).

## Precedents

- Hand-written tokenizers of fast JSON readers (one pass over char codes, no regular expression per token, numbers
  parsed from the codes, strings sliced once): taken, the techniques; not taken, a second reader (one reader, every
  rule kept).
- `repr`'s own text readers' heavy rows (`codec/_test/read.heavy.test.ts`), bounds in milliseconds with room for a
  slower machine: taken, the form of the guard.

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

## Rejected alternatives

- **A second, fast reader for trusted text**: two readers drift. Rejected.
- **A budget without a guard**: a rate measured once is lost by the next change. Rejected.

## Consequences

- `repr/codecs/sexpr/read.ts`, the atoms' reading in `tree/` where the profile points (words, numbers, quantities and
  units by char codes, the regular expressions a fallback for non-ASCII; `tree/values.ts` `isUnitWord`); the
  imported names the read loop calls bound locally, since a module runner may reach an import through its namespace
  object each use; the address reader only if it shares the hot path.
- A heavy file for the rates; a differential test (quick representative, medium sweep).
- No rule of the reader's changes; the spec's Tests section names the fixture and the guard.

## Self-check

- Claim: the reader reads the spec at its goal on the reference machine, within its guard on any, and every text as
  its fixture records.
- Negated: a speed-up that changes an issue's offset or an atom's kind. The differential test reads every corpus text
  and compares it with the record
  the base reader left, failing on any difference.

## In the specs

| Decision | Where | Lane |
|---|---|---|
| T1 the guard on the reader's rate | repr › Tests | THROUGHPUT, GATE3 |
| T2 one reader, its rules fixed by a fixture | repr › Tests | THROUGHPUT, GATE3 |
