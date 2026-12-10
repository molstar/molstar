# slice-4: writing at scale (2026-12-10)

<!-- The record's draft, kept in the work folder until the authors decide the fold-back's questions; then completed
     ("Decided" and "Learned" from their line), moved to `records/slice-4/2026-12-10-slice-4.md` and this file deleted
     in the closing commit. -->

## Asked

- From a language's work reading and writing large trees on `repr`: R20–R23 (the printer at a rate, a unit after a
  slash, an implied id, `isUnder` public), by the method: drafts agreed, a plan with Gate 0, lanes reviewed, a gate,
  the fold-back for the authors, never pushed, no PR opened.
- Gate 0 (2026-12-10): "have the child session also fix 2-4. and 1 as recommended"; later the same day, questions 1
  and 3: "all as recommended". PRINT agreed as built; P6 and UTIL built at the authors' word.

## Decided

- Gate 0 as recommended: R20, R22, R23 in; R21 as a unit opening with `/` (not `0.01h^-1` only); `KindSpec.idIsHead`
  (not `impliedId`); PRINT agreed as built; UTIL a third lane in this slice (the recommendation was to file it).
- In folding and building (the orchestrator's, for the authors' agreement, the fold-back's question 1): the implied id
  on the tree's own nodes only (a node held as a value writes its id), an id kind with `ids: 'required'` and no data
  form, the printer throwing on an id-less node of such a kind there, the reader told the kinds as a set
  (`ReadOptions.idIsHead`, `idIsHeadOf`), the codec its own language's. Spellings S3.
- <the authors' line on the fold-back>

## Delivered

| Lane | What | Commits | Verified by |
|---|---|---|---|
| PRINT | the S-expression printer linear in its output; `float32Text` by exact powers of ten | d0dd70a16 | the identity test against the earlier printer (quick, medium); all 2^32 float32 patterns once; the heavy rate rows |
| UTIL, P6 | `HttpStatusError`; `ungzip`'s bound on every path; a unit after `/` | d0dd70a16 | their tests; the reader's fixture re-recorded as a rules change |
| the fold | the draft into reader-throughput T3 and spellings S3–S5; SPELL's brief | 349c36ed5 | the scaffold checks |
| SPELL | `KindSpec.idIsHead`, `idIsHeadOf`, `ReadOptions.idIsHead`; `isUnder` from `repr/tree`; the spec | 551303f11, 3452b3103 | a fresh strong review and its re-review; round trips through the codec in both printings and dialects, every place a node sits; failing on the parent |
| GATE 1 | the rates, the fixture, the round trips; reconcile; the fold-back drafted | <the gate's commit> | below |

Measured against SPELL's parent (349c36ed5), best of seven interleaved, load 4–18: the printer's 10^6-triple column
649 → 648 ms, 10^5 nodes 335 → 326 ms (bounds 3000 and 2500); `parseSexpr` typed 184 → 186 ms, strings 119 → 120 ms
(within noise; not lowered). The reader's fixture unchanged (no `--update`). <the gate's check counts>

## Learned

- Both of P4's bugs were places a node can sit that the draft never listed (a slot, a value); proposed B1.
- PRINT was agreed as built on its predecessor kept as the oracle; proposed B2.
- A heavy rate row failed under three sibling sessions' load and passed alone; proposed B3.
- Making a helper public left copies in tests and in another package; proposed B4.
- <the authors' decision on B1–B4>

## Left open

- `packages/core/TODO.md`, Repr: a kind that reads as a literal; the readers' rate rows under load; slice-3's items.
- Seq\*'s private `under` (`check-changes.ts`) onto `isUnder`: its owners' (the fold-back's question 3).
- Nothing pushed, no PR; the branch holds the work for the coordinating session's merge.

## Self-check

<when the fold-back changes the principles or the loop: the claim checked, what integrated, what is carried>
