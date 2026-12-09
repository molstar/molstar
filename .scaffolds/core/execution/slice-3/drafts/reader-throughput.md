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
- `repr`'s own MessagePack and CBOR readers, whose heavy rows guard their rates: taken, the form of the guard.

## Decision

### T1 The rate and its guard

- **The budget**: `readForms` in the `typed` dialect at least 30 MB/s on the seeded spec above (so a language's
  builder over it stays above 20 MB/s), and `parseSexpr` within 15 % of `readForms` on it; both in the `strings`
  dialect too. A heavy row holds each, as a bound with the best of three runs (`itWithin`), the spec seeded so every
  run reads the same text.
- **Measured before changed**: the lane profiles the reader on the spec first and changes what the profile names
  (tokenizing, the word rule, numbers and quantities, allocation per form), one change a commit with its measure.

### T2 What it reads is unchanged

- **No rule moves**: every text reads to the same tree and the same issues (codes, offsets, paths) as before: the
  codec conformance suite, the fuzz tests and the dialect tests unchanged, and a differential test over a corpus of generated and hand-written texts (every atom kind, remarks, data forms,
  operators, errors at every kind of place): their trees and issues recorded from the reader at the lane's base as a
  committed fixture, compared after every change. Why: a stored spelling's reader is its meaning.

## Rejected alternatives

- **A second, fast reader for trusted text**: two readers drift. Rejected.
- **A budget without a guard**: a rate measured once is lost by the next change. Rejected.

## Consequences

- `repr/codecs/sexpr/read.ts`, the atoms' reading in `tree/` where the profile points; the address reader only if it
  shares the hot path.
- A heavy file for the rates; a differential test (quick representative, medium sweep).
- No spec rule changes; the spec's Tests section names the guard.

## Self-check

- Claim: the reader reads the spec at 30 MB/s or more and every text as before.
- Negated: a speed-up that changes an issue's offset or an atom's kind. The differential test reads every case with
  both readers and fails on any difference.

## In the specs

| Decision | Where | Lane |
|---|---|---|
| T1 the guard on the reader's rate | design-only: a figure a test holds, never a spec rule | THROUGHPUT |
| T2 one reader, its rules unchanged | design-only: no rule changes | THROUGHPUT |
