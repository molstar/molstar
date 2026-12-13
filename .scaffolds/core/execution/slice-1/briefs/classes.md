# Lane CLASSES: change classes from a patch's net changes

**Model**: strong. **Base**: `core/scaffold` after ROWS's merge. Branch `core/classes` in `.claude/worktrees/core-classes`.

**Why**: slice-1, stage 2; [change-classes](../../../design/change-classes.md), C1, C2 (Gate 0 Q10; the seventh class
`relink`, the authors, 2026-12-08: "Agree all four").

**Read first**: the design whole; the spec's Patches (`Changes`, the draft, refs follow); `patch/{work,apply,merge}.ts`,
`schema/{changes,language}.ts`.

**Items**, a commit at each:

1. **`Changes` gains** `reordered` and `ParamChange.rewritten`, recorded by the draft (no walk of the tree). Proof:
   tests per op sequence (a reorder, a move out and back, a rename then a rewrite).
2. **`classifyChanges(changes, { language? })`**, `ChangeClass`, `ClassedChange`; `KindSpec.ordered`. Proof: the patch
   conformance cases gain their expected classes; a seeded property test against an oracle that walks both roots.
3. **`merge3`'s `changes`** carry the new fields. Proof: a merge test.
4. **The cost**: `classes.test.ts` on `scale.test.ts`'s spec, 10 renames and 10 reorders, under 0.1 ms.
5. **The spec**: Patches (classes), Schema (`ordered`). Proof: the diff.

**How, Where, Checks, Commit, Stop, Report**: as [atoms.md](atoms.md)'s.
