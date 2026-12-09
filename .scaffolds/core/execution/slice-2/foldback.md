# Fold-back: what slice-2 taught (draft, for the authors)

Slice-2 built definitions in `repr`, in nine lanes and three stages:
- **Stage 1** (addresses): SPLIT (`patch/refs.ts` under 800 lines), RELATIVE (relative addresses), GATE 1.
- **Stage 2** (definitions): SPLIT-V (`schema/validate.ts`), SPLIT-SPEC (the spec as six files), DEFS-SCHEMA (defs,
  uses, holes, the skeleton, the surface), DEFS-INTEGRITY (the override language, link integrity through uses),
  EXPAND (`repr/def`: `expand`, `ExpandCache`, `usesOf`; D6's encoders), GATE 2 (its read's fixes, reviewed).
- **The last stage**: the measurements, the spec read whole (SPECREAD), the last gate.

Each lane ran on the strong model, got a fresh strong review and a fix round, and merged with the whole workspace's
quick lane (slice-1's B1). Nothing here is applied before the authors' line at the end. Each proposed change is one
item: "Proposed: … Why: … Where: …".

| Code | Where |
|---|---|
| **P** | principles (the instance's adaptations) |
| **D** | a design |
| **S** | a package `_spec` |
| **C** | a check |
| **L** | the next loop file (and `_method/`) |

## A. What each gate, lane and read found, by kind

From `findings.md`.

| Gate, lane or read | Bug | Missing design | Look | Other |
|---|---|---|---|---|
| Lane reviews (RELATIVE, DEFS-SCHEMA, DEFS-INTEGRITY, EXPAND; all strong) | 7 must-fix and 18 should-fix in the first three; EXPAND's six findings (an exponential cost, a stale cache hit, lost exposed names, order-dependent judging, weak tests) | 0 | — | the authors' calls: six (DEFS-SCHEMA), four (EXPAND) |
| Splits (SPLIT, SPLIT-V, SPLIT-SPEC) | 0 | 0 | — | one knock-on: Seq\*'s scaffold re-keyed to the split spec |
| GATE 1's fresh read | 3 code gaps | 0 | — | 7 untrue spec statements, 9 B5 breaches, 13 stale design lines |
| GATE 2's fresh read | 10 code gaps | 0 | — | 5 untrue spec statements, 4 B5 breaches, 7 stale design lines |
| The review of GATE 2's own fixes | 3 must-fix (an upward import and a cycle; validation blind to a use's own values; keys by place, a stack overflow from written text) | 0 | — | the stack margin at depth 512 cut and restored |
| The spec read whole | 2 must-fix (an unused def never bounded; a def hashed by place before counted) | 2 design rules the code did not follow | — | 6 duplicated rules, 13 broken cross-references, 11 code citations to missing sections, B5 breaches |
| The review of SPECREAD's fixes | 0 must-fix, 8 should-fix (two costs doubled, back to the parent's; a pre-existing validation walk by place, 2^40 never finishing) | 0 | — | 2 nits |
| The measurements | 0 | 0 | — | every row within budget |

Read:
- **Every fresh read at a gate found code gaps the lane reviews had passed.** 3 at GATE 1, 10 at GATE 2, 2 must-fix at
  the last read. The reviews read the code against the lane's brief; the gate reads read it against the design's
  rules one by one, and that is where the gaps were.
- **Cost by place, not by object, came back in every definitions lane.** DEFS-SCHEMA ran out of memory on doubling
  uses; EXPAND was exponential in a doubled argument; GATE 2 found five more walks by place; its review found a sixth
  (keys), the last read a seventh (the def's hash). Each was found by a reader constructing a doubling, never by a
  lane's own tests.
- **A gate's fix lane is a lane.** GATE 2's fixes brought three must-fix of their own and SPECREAD's two cost
  regressions, found only because they were reviewed.
- **GATE 1 ran late**: it was unticked when DEFS-SCHEMA started, and nothing stopped it.

## B. What this slice taught

1. **A lane's review reads the design's rules one by one.** (L)
   - Proposed: the review prompt lists the design sections the lane builds and asks, for each rule, whether the code
     does it and which test shows it; a rule with no test is a finding. The gate's fresh read stays.
   - Why: the gate reads found 13 code gaps and 2 must-fix after reviews that passed the same code (A).
   - Where: the review prompt; the brief template's Proof.
2. **Every walk over values that may be shared has a doubling test.** (L, S)
   - Proposed: a lane that adds a walk over a tree or a value (count, hash, key, normalize, fill, judge) proves it costs
     the distinct objects: a value doubled n times (2^n places) in memory and in written text, a call count or object
     identity in the quick lane, a time bound in the heavy. The spec states the cost rule once, and its exceptions.
   - Why: seven walks by place across four lanes and two reads; each found by a reader's doubling (A).
   - Where: the brief template; `repr`'s spec, "Bounded" (done in GATE 2).
3. **A gate's fixes are a lane, reviewed.** (L)
   - Proposed: the fixes a gate's read asks for go to a lane with its own worktree, brief and independent review, as
     any lane.
   - Why: GATE 2's lane brought an upward import, a validation gap and a cut stack margin, all caught by its review.
   - Where: the loop's Gates.
4. **A gate is ticked before the next stage's first lane starts.** (C, L)
   - Proposed: the `closed-work` check fails when a lane after a gate is ticked while the gate is not.
   - Why: GATE 1 was unticked when DEFS-SCHEMA started; its read ran late and found code DEFS-SCHEMA had built on.
   - Where: `_method/_checks/closed-work.ts` (offered to the method), the loop's Gates.
5. **A brief quotes the design's rule, never restates it.** (L)
   - Proposed: a brief names the design's section and quotes the rule it builds; a paraphrase is the orchestrator's
     only where the design is silent, and marked so.
   - Why: the DEFS-SCHEMA brief said `maxNodes` counts distinct nodes; D4 said placed nodes (3a7cfa4c3).
   - Where: the brief template.
6. **Module layers are checked, not only written.** (C)
   - Proposed: `repr`'s one-way imports (`tree ← schema ← patch ← def`) as a lint rule or a workspace check, as the
     package boundaries are; the quick test GATE 2 added (`schema/_test/layers.test.ts`) stands until then.
   - Why: GATE 2's lane imported `def/` from `schema/`, a cycle no check caught.
   - Where: `biome.json`'s `noRestrictedImports` for `packages/core/src/repr`, or `scripts/workspace/`.
7. **A split spec keeps each rule once.** (S)
   - Proposed: after a spec is split by area, a rule lives in the file of its area and others point to it by file and
     section; a cross-reference names the file. The spec read checks both.
   - Why: the read found six rules stated twice or three times (one pair differing) and 13 bare section names into
     another file, after SPLIT-SPEC moved the text verbatim.
   - Where: the instance's principles beside B5; the spec read's prompt.
8. **`designs-in-specs` resolves nested leads, or says it cannot.** (C)
   - Proposed: the check resolves "Section › Lead › Sub-lead", or its output says a nested lead is not resolved.
   - Why: GATE 1's rows to nested leads failed; they were repointed to single-level leads, losing precision.
   - Where: `_method/_checks/designs-in-specs.ts` (offered to the method).

## C. The earlier fold-back's rules, checked against this work

Slice-1's B1–B8, as applied in slice-2's loop:
- B1 (the whole workspace's quick lane at every merge): held at every merge; no cross-package break reached a merge.
- B2 (proofs against their regression): held; every fix's report named its failing assertion. It did not find the
  walks by place: a regression test proves a fix, not a missing one (B.2 above).
- B3 (medium sweeps at 100×): held (the skeleton 30000, integrity 6000, expansion 6000 seeds).
- B4 (independent oracles): held (an oracle by uid, one by substitution).
- B5 (rules and reasons in the spec): held in lanes' edits only in part: both gate reads found mechanism and internal
  names (B.7 above, and the reads).
- B6 (the spec read at every gate): held, late once (B.4 above); it found most of what was found.
- B7, B8 (hot files the orchestrator's; lanes' own logs): held, no conflict, no shared log.

## D. Not proposed

- **A `set`'s values read by place below the cap** (2^20: about 150 ms): within the cap; the patch work's, in
  `packages/core/TODO.md`. Validation's walk of an argument by place, found at GATE 2, was fixed by SPECREAD.
- **A use held in an `any` param never validated as a use** (DEFS-INTEGRITY's review, pre-existing): validation's; in
  `packages/core/TODO.md`.

## Self-check, on the claim "these proposals make the loop truer to what was built"

1. **Assume it holds.** B1–B3 move what the gate reads did into each lane: the design's rules read one by one, a
   doubling per walk, a review of the gate's own fixes.
2. **What it rests on, negated.** The gate reads already found every gap before the close, so moving them into lanes
   adds cost for nothing.
3. **The negated world.** It explains why no gap reached the close. It predicts nothing about what a lane builds on:
   DEFS-INTEGRITY and EXPAND built on gaps GATE 1 found late, and GATE 2's fixes on EXPAND's gaps, each costing a fix
   round on code already merged.
4. **Both held.** The gate reads stay; the lanes' reviews read the design too, so a gate finds less. Carried as a
   tension: the review prompt grows with the design; it names sections, not every rule.

## Questions for the authors left by this close

- Which of B1–B8 to apply? Each is one decision.

## Decided by the authors

Decided by the author, 2026-12-09: merged: "Accept the call, apply all eight fold-back proposals".

Applied:
- B1, B3, B4, B5 in the instance's [AGENTS.md](../../AGENTS.md) (How work happens here, item 6), for the next loop;
- B2 as `{#core-once-an-object}` and B7 beside `{#core-own-terms}` in the instance's
  [principles](../../principles/README.md); B2's cost rule in `repr`'s spec (GATE 2, SPECREAD);
- B4 in the method's `closed-work` check (no item ticked after an unticked gate; self-check cases; no other instance's
  result moved);
- B6 as `noRestrictedImports` overrides for `packages/core/src/repr`'s folders in `biome.json` (the layers test
  stays);
- B8 in the method's `designs-in-specs` check (a nested bold lead under the leads above it; every instance's output
  unchanged).

The method's shared templates (`_method/brief.md`, `_method/loop.md`) are not edited: other instances read them; B1,
B3 and B5 are offered to them through this record.
