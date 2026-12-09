# Reader throughput: the S-expression reader held to a measured rate, with no change to what it reads

## Intent

The S-expression is a stored spelling, read whole when a document opens. Its reader (`readForms`, and `parseSexpr`
over it) reads 18 to 19.5 MB/s in the `typed` dialect on a seeded spec of 10^5 nodes with three params a node (6.45
MB), and a language's own node builder over it adds 15 to 20 %; a language that wants its text spelling read at 20
MB/s or more is bound by the reader alone. Once built, the reader is held to a rate a heavy test guards, and what it
reads is unchanged byte for byte (R16).

## Precedents

- Hand-written tokenizers of fast JSON readers (one pass over char codes, no regular expression per token, numbers
  parsed from the codes, strings sliced once): taken, the techniques; not taken, a second reader (one reader, every
  rule kept).
- `repr`'s own text readers' heavy rows (`codec/_test/read.heavy.test.ts`), bounds in milliseconds with room for a
  slower machine: taken, the form of the guard.

## Decision

### T1 The rate and its guard

- **The text**: one seeded generator, shared by the guard and the profile (its file, seed and atom mix named in the
  test): 10^5 nodes, three params a node (a symbol, a quantity, a string), about 6.5 to 7.5 MB in the `typed` dialect.
- **The goal**, on the reference machine named in the test's comment: `readForms` at least 30 MB/s in `typed` and
  45 MB/s in `strings`; `parseSexpr` (the reader and the node builder) at least 25 MB/s in `typed` and 35 MB/s in
  `strings`. Why these: a language's own builder over `readForms` then stays above 20 MB/s; `parseSexpr`'s figure is
  its own, since its node builder costs alike whatever the tokenizer does.
- **The guard** is a time in milliseconds a heavy row bounds (`itWithin`, best of three), set from the goal with room
  for a slower machine, as the text readers' rows are; and a ratio to `JsonCodec.decode` of the same tree
  (`ratioWithin`), which holds on any machine. The goal is a figure of the test, never a rule of the spec.

### T2 What it reads is unchanged

- **No rule moves**: every text reads to the same tree and the same issues (codes, offsets, paths) as before: the
  codec conformance suite, the fuzz tests and the dialect tests unchanged, and a differential test over a corpus of a few hundred generated and hand-written texts (every atom kind, remarks,
  data forms, operators, errors at every kind of place): per text the tree as the JSON codec's text (typed atoms in
  their tagged spelling) and the issues whole (code, offset, path, hint; messages too), recorded from the reader at
  the lane's base into a committed fixture under 1 MB by a script with an explicit `--update`, and compared after every
  change. Regenerating the fixture later is a change of the reader's rules, reviewed as one. Why: a stored spelling's reader is its meaning.

## Rejected alternatives

- **A second, fast reader for trusted text**: two readers drift. Rejected.
- **A budget without a guard**: a rate measured once is lost by the next change. Rejected.

## Consequences

- `repr/codecs/sexpr/read.ts`, the atoms' reading in `tree/` where the profile points; the address reader only if it
  shares the hot path.
- A heavy file for the rates; a differential test (quick representative, medium sweep).
- No spec rule changes; the spec's Tests section names the guard.

## Self-check

- Claim: the reader reads the spec at its goal on the reference machine, within its guard on any, and every text as
  before.
- Negated: a speed-up that changes an issue's offset or an atom's kind. The differential test reads every case with
  both readers and fails on any difference.

## In the specs

| Decision | Where | Lane |
|---|---|---|
| T1 the guard on the reader's rate | design-only: a figure a test holds, never a spec rule | THROUGHPUT |
| T2 one reader, its rules unchanged | design-only: no rule changes | THROUGHPUT |
