# Fold-back: what slice-4 taught (draft, for the authors)

Slice-4 made writing at scale work for a language on `repr`:
- **Built before Gate 0, at the authors' word**: PRINT (the S-expression printer linear in its output, `float32Text`
  without string round trips, byte for byte the same; R20), P6 (a unit after `/`; R21) and UTIL (`HttpStatusError`,
  `ungzip`'s bound), in d0dd70a16.
- **SPELL**: an implied id (`KindSpec.idIsHead`; R22) and `isUnder` public (R23), reviewed by a fresh strong agent,
  its fix round reviewed again (551303f11, 3452b3103).
- **GATE 1**: the printer's rate, the reader's fixture unchanged, the round trips.

Nothing here is applied before the authors' line at the end. Each proposed change is one item: "Proposed: … Why: …
Where: …", coded as before (P principles, D design, S spec, C check, L loop).

## A. What each lane, gate and read found, by kind

From `findings.md`.

| Lane, gate or read | Bug | Missing design | Other |
|---|---|---|---|
| PRINT, UTIL, P6 | 0 (proven byte for byte; all 2^32 float32 patterns) | 0 | built before its gate at the authors' word; agreed as built |
| Folding the draft (the orchestrator) | 0 | P4: the reader's side (a set of kinds, `idIsHeadOf`) and what a language declares with it (an id kind, `ids: 'required'`, no data form) were not in the draft | — |
| Building SPELL | 1: the draft's "a slot's node in its language" broke the codec's `decode(encode(x))` (its reader knows one language) | S3 amended | — |
| SPELL's review | 1 must-fix: an id-less node of an implied kind held as a value (custom data, an `any` param, a slot, a remark's data) gained an id on reading; 2 should-fix (the spec's "never a slot's" untrue for a slot of the printer's own language; test gaps: remarks, a list param, `printSexprLine`); S5's "the tests' copies" left two in `repr` and one in Seq\* | S3 amended again: the tree's own nodes only | a nit filed (a kind that reads as a literal) |
| GATE 1 | 0 | 0 | `readForms`' typed heavy row over its bound at a load of 10–14 (three sibling sessions' tests), green alone |

Read:
- **Both of P4's bugs were one question the draft never asked**: where can a node of the kind sit, and does every
  place read back? The draft stated the rule for the tree's own nodes and the codec's guarantee for every tree; the
  places between (slots, values, custom data, remarks' data) were found by building and by the review.
- **Building before the gate held**: PRINT's identity test against the earlier printer, kept as the oracle, let the
  authors agree it as built.
- **The machine is shared**: three slices ran at once; a heavy rate row failed under their load and passed alone.

## B. What this slice taught

1. **A rule about what a spelling writes is stated for every place a node can sit.** (D, L)
   - Proposed: a draft that changes what a codec writes or reads for a node (an id, a kind, a key) has a table of the
     places a node can sit (the root, a child, a slot of the same and of another language, a list or record param, an
     untyped place, custom data, a data form's arg, a remark's data) with what it writes and reads in each and the
     round trip; Gate 0 reads the table, the brief's tests name a case a row.
   - Why: P4's two bugs (A) were rows of that table, missing from the draft and found late.
   - Where: the design template's Decision (`_method/design.md`, offered to the method); the instance's How work
     happens here.
2. **A speed-up ships its predecessor as the oracle.** (L)
   - Proposed: a lane that makes a path faster without changing its output keeps the earlier code in its tests
     (`_test/legacy-*.ts`) as the oracle of a byte-for-byte property test, quick and medium, until the next close.
   - Why: PRINT was agreed as built on that proof alone (A); slice-3's THROUGHPUT did the same with a recorded fixture.
   - Where: the brief template's oracle rule (B4's, slice-1).
3. **Heavy rate rows are run on a quiet machine, the load recorded.** (L)
   - Proposed: a gate's heavy run notes the load average beside each rate; a row that fails at a load above the
     machine's core count is run again alone before it is a finding; sibling sessions' gates do not run heavy lanes at
     once (a line in the shared notes folder while one runs).
   - Why: `readForms`' row failed three of three at a load of 10–14 and passed alone a minute later (A); slice-3's
     S-expression row did the same.
   - Where: the loop's Checks; the TODO's two rate-row items close when it is applied.
4. **Making something public finds its copies across the workspace.** (L)
   - Proposed: a lane that exports a helper searches every package for private copies, moves those in its own paths and
     files the others with their owners (a line to their session or their TODO).
   - Why: S5 left two copies in `repr`'s tests and one in Seq\* (`packages/seq/core/src/lang/check-changes.ts`,
     `under`), found by the review.
   - Where: the brief template's Composers line.

## C. The earlier fold-backs' rules, checked against this work

- Slice-3's B1 (checks on a temporary index) held: no scratch file reached a commit, though the review and the
  measurement each wrote a throwaway test into the tree and deleted it. B3 (a rate under its runner) held: the rates
  were measured under the heavy lane. B5 (a lane writes its Tests and Configuration rows) held: SPELL's spec item named
  both, and PRINT's missing Tests rows were written by SPELL.
- Slice-2's B1 (the review reads the design rule by rule) found the must-fix.

## D. Not proposed (to `packages/core/TODO.md`)

- A kind that reads as a literal (`true`, `false`, `nan`, `nil`) passes `KindPattern` but heads no child form.
- The readers' rate rows under load (with slice-3's).
- Seq\*'s private `under` onto `isUnder`: Seq\*'s owners' (question 3).

## Self-check, on the claim "these proposals make the loop truer to what was built"

1. **Assume it holds.** B1 turns P4's late bugs into a Gate 0 table; B3 keeps load out of findings; B2 and B4 write
   down what worked.
2. **Negated.** P4's bugs were cheap: found and fixed within the slice, each with a test.
3. **The negated world** explains the cost; it does not explain why the codec's own guarantee, stated in the spec,
   was not read against the draft before it was agreed.
4. **Both held.** B1 is a table a draft fills only when it changes a spelling; B3 is a line in the loop.

## Questions for the authors left by this close

1. **S3 as amended while building** (spellings.md): the implied id on the tree's own nodes only (a node held as a value
   writes its id); a language declares it on an id kind with `ids: 'required'` and no data form; the printer throws on
   an id-less node of such a kind there; the reader told the kinds as a set (`ReadOptions.idIsHead`, `idIsHeadOf`),
   the codec its language's. **Recommended**: agree (each keeps `decode(encode(x))`; the alternative, implied ids in
   every place, needs the reader to know every place's language).
2. **Which of B1–B4 to apply?** Each is one decision. **Recommended**: all four.
3. **Seq\*'s private `under`** (`check-changes.ts`) onto `isUnder`, by Seq\*'s session. **Recommended**: yes.

## Decided by the authors

Decided by the author, 2026-12-10: merged: "All as recommended".

Applied:
- Question 1: spellings S3 as amended stands (the implied id on the tree's own nodes only; an id kind with
  `ids: 'required'` and no data form; the printer's throw; the reader told the kinds as a set, the codec its own).
- B1–B4 in the instance's [AGENTS.md](../../AGENTS.md) (How work happens here, item 8), for the next loop; and in the
  method's templates, in words with no scaffold in them: B1 in `_method/design.md` (Decision), B2 and B4 in
  `_method/brief.md` (How), B3 in `_method/loop.md` (one wide run at a time across works; the heavy lane's load noted,
  a row failing under load run again alone). The TODO's two rate-row items removed: B3 is their rule.
- Question 3: Seq\*'s private `under` moves onto `isUnder` in Seq\*'s own session, after this branch is merged into the
  base; nothing in `packages/seq` changed here.
