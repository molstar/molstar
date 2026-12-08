# Fold-back: what slice-1 taught (draft, for the authors)

Slice-1 built what `repr` lacked for richer languages, in seven lanes and two stages:
- **Stage 1** (values and identity): ATOMS (symbols, quantities, address atoms, bytes; the two text dialects), REFS
  (refs as address atoms), REMARKS (remarks and anchors, the remark hash, revisions by both hashes).
- **Stage 2** (spellings and patches): CBOR (`data/cbor`, the codec, the tag block 45504–45511), ROWS (`set-rows`),
  STORED (the stored S-expression, shortest floats, declared order, comments as remarks), CLASSES (change classes).

Each lane ran on the strong model, then got a fresh strong review, a fix round by the lane, and a merge with the
checks. This was this instance's first slice, so it was the first to run the method's loop on `@molstar/core`.

Nothing here is applied before the authors' line at the end. Each proposed change is one item: "Proposed: … Why: …
Where: …".

| Code | Where |
|---|---|
| **P** | principles (the instance's adaptations) |
| **D** | a design |
| **S** | a package `_spec` |
| **C** | a check |
| **L** | the next loop file (and `_method/`) |

## A. What each gate, lane and use found, by kind

From `findings.md`.

| Gate, lane or use | Bug | Missing design | Look | Other |
|---|---|---|---|---|
| Lane reviews (7, all strong) | 7 must-fix, 23 should-fix | 4 (the stored codec's anchors inside tagged forms, the relink marker, a removed entry's mark, replace-then-move) | — | about 30 nits |
| Stage gates (1, 2) | 1 (the Struct\* test REFS broke, found at CBOR's merge) | 0 | — | `hashNode` +2.4 % over its 2 % budget, accepted |
| The last stage's measurements | 0 | 0 | — | every budgeted row within budget |
| The spec read against the designs | 0 | 13 stale design lines; the spec's missing Configuration table | — | history wording, a design citation and composer names in the spec |
| The authors' decisions | — | 3 (`hashNode` accepted; shortest float32 public; the review's refinements) | — | — |

Read:
- **The independent reviews found the bugs, every lane.** Seven must-fix in seven lanes. Three of them were found by
  turning a test's own knob: 600 seeds instead of 6, or an injected second copy.
- **The tests the lanes wrote to prove their work were weaker than they claimed in four lanes.** CBOR's test never
  wrote `f7`; STORED's float test reused the code's rule; ROWS's bound could not see a second copy; CLASSES's property
  test was too small.
- **The one cross-package break slipped through Gate 1**, because the gates ran the package's quick lane only.

## B. What this slice taught

1. **A merge runs the quick lane of what a change can reach.** (L, C)
   - Proposed: a merge runs the quick lane of the changed packages and of every package that depends on them, taken
     from the workspace graph, never listed by hand. For `@molstar/core` that is the whole workspace. A gate runs the
     whole workspace. A lane's edit loop stays on its package. `vitest related <files>` is a cheaper option, not the
     rule: a break through a re-export or a runtime registry escapes it.
   - Why: REFS (fd83f0ce7) broke `apps/struct-viewer/src/_test/compose.test.ts`. The loop's Checks listed core's
     dependents by hand and left that app out, and the gates ran `packages/core` only, so the break passed REFS's
     checks, its review, REMARKS and GATE 1. It was found at CBOR's merge and bisected. The whole workspace's quick
     lane took 68–118 s against 9 s for `packages/core`; for a leaf package the rule costs nothing more.
   - Where: the loop's Checks and Merge step; the instance's AGENTS.md.
2. **A proof test is checked against a mutation of what it guards, not only against its parent.** (L)
   - Proposed: a bound or a property test is shown to fail when the regression it guards is put in on purpose. A
     second copy for a copy count, a reverted fix for a sweep, a known-bad input for an oracle. The brief asks for it,
     and the review runs it.
   - Why: four lanes' tests passed while proving less than they claimed (A). ROWS's fixed test failed with `[2, 1]`
     on an injected copy. CLASSES's 600-seed sweep failed at seeds 126 and 26 with each fix reverted.
   - Where: the brief template's Proof and the review prompt.
3. **A property test has a medium sweep of at least 100× its quick seeds.** (L)
   - Proposed: a seeded property test keeps a quick representative and a medium sweep in the same file (AGENTS.md's
     lanes). Its review raises the seeds before signing off.
   - Why: CLASSES's 6 seeds × 150 patches missed two defects that 600 seeds found.
   - Where: the brief template, the review prompt.
4. **An oracle is independent of the code it checks.** (L)
   - Proposed: a test's expected values come from a rule other than the code's: exact arithmetic, a walk of both
     roots, raw bytes from another encoder. The review asks where each expectation comes from.
   - Why: STORED's float test used `toPrecision`, the code's own rule, and missed three powers of two. CBOR's
     `undefined` test went through the encoder that drops `undefined`.
   - Where: the review prompt.
5. **The spec gets rules and reasons; measurements and history stay out.** (L, S)
   - Proposed: a lane's spec edit adds the rule and its reason. Figures go in the test, and "was", "now" and "before"
     go in the commit message. A design's Configuration rows go into the spec's Configuration table in the same lane.
   - Why: the spec read found 10 history phrases, three measurement passages and no Configuration table. It also
     found composer names in a core spec, against the instance's `{#core-own-terms}`.
   - Where: the brief template's "The spec" item, and the instance's principles adaptations.
6. **The spec is read against the designs at every stage gate, not only at the end.** (L, C)
   - Proposed: each stage gate runs the spec read for the designs its lanes built. `designs-in-specs` checks pointers
     only; it says so in its output.
   - Why: the last read found 13 design lines stale against code and spec. Several dated from stage 1 (the quantity
     hash, `not-rewritten`, `-0` tagged), so lanes built on stale text through stage 2.
   - Where: the loop's gates.
7. **Parallel lanes don't share a section of a hot file, or the orchestrator owns it.** (L)
   - Proposed: the spec's Tests section is the orchestrator's hot file during a slice, as the changelog is. A lane
     names its tests in its report, and the orchestrator writes the line at the merge.
   - Why: three merges stopped on a conflict in the spec's Tests paragraph (STORED after ROWS, CLASSES after STORED).
   - Where: the plan's Hot files.
8. **Lanes write logs to their own files.** (L)
   - Proposed: a brief says to write logs under a name of the lane's own, never a shared name in the scratchpad.
   - Why: STORED read ROWS's log as its own and committed on that run.
   - Where: the brief template's Checks.

## C. The earlier fold-backs' rules, checked against this work

This instance has no earlier fold-back. The method's rules this slice ran:
- the independent review per lane: held (B intro);
- a test failing on its parent: held, with two named exceptions per lane (measurements, coverage cases); amended by
  B2;
- the file-size question at 800 lines: held (`sexpr.ts` split, `work.ts` split twice); `refs.ts` at 983 lines stays
  flagged;
- the hot files the orchestrator's: held for exports and changelog; amended by B7.

## D. Not proposed

- **Plainness by place for every codec**: a shared column or ref prints tagged where a typed place alone would print it
  plain. It is a schema change, so it belongs in slice-2's plan, not a rule.
- **A chunked column hash**: `set-rows` met its budget. The whole-column hash, 22 ms at 10^7 rows, is the remaining
  cost, and a holder's write rate decides it. It is in `packages/core/TODO.md`.
- **A perf lane for `hashNode`**: the authors accepted +2.4 %.

## Self-check, on the claim "these proposals make the loop truer to what was built"

1. **Assume it holds.** B1–B4 close the gap between a lane's proof and what it guards: the gates found one break
   late, and the reviews found weak tests in four lanes. B5–B8 keep the spec and the shared files true as lanes run
   in parallel.
2. **What it rests on, negated.** The independent reviews already caught every weak test, so B2–B4 add cost for no
   bug found.
3. **The negated world.** It explains why no weak test reached a merge. It predicts the reviews keep catching them.
   But it holds only while every review is strong and reruns the knobs, and the CLASSES review found its two defects
   only by raising the seeds, which no rule asked for.
4. **Both held.** The proposals move what the reviews did by judgement into the brief and the review prompt. The cost
   is a few minutes a lane. Carried as a tension: a mutation per test can grow; the brief asks for one per proof.

## Questions for the authors left by this close

- Which of B1–B8 to apply? Each is one decision.

## Decided by the authors

Decided by the authors, 2026-12-08: merged: "ok, do it and accept others too." (B1 reworded first, after the authors
asked "i think this is quite strong, no?": from "the whole workspace's quick lane at every merge" to the quick lane of
the changed packages and their dependents, the whole workspace at gates.)

Applied:
- B1–B8 in slice-2's [loop.md](../slice-2/loop.md) (Rules, Checks, Hot files);
- B1 in the instance's [AGENTS.md](../../AGENTS.md) Checks;
- B5 beside `{#core-own-terms}` in the instance's [principles](../../principles/README.md).

The method's shared templates (`_method/brief.md`, `_method/loop.md`) are not edited here: other instances read them.
B2–B4 and B7–B8 are offered to them through this record.
