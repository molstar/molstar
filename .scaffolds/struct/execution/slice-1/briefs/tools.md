# Lane TOOLS: shapes, unit cell, clipping, move, superposition, transforms, the state tree

**Model**: fast (a closed list of commands over the engine's own builders, named outputs). **Base**: `struct-viewer`
(`git reset --hard struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later
one; stop otherwise). Branch `struct/tools`. Starts after SEL's merge. Beside you: EXTHOST, ADAPTER.

**Why**: stage B, wave 6 ([plan](../plan.md); [slicing.md](../../foundations/slicing.md), slice-1: TOOLS). Rows
F-SHAPE-1, F-CLIP-\*, F-MOVE-1, F-SUP-\*, F-TREE-\*, plugin part.

**Read first**: [commands.md](../../../design/commands.md) (the commands by area for these; Params: desired state;
History: gestures coalesce); [scene-model.md](../../../design/scene-model.md) (Node kinds); [selection.md](../../../design/selection.md)
(Acting on the selection: clipping, superposition, move take a target); [features.md](../../../design/features.md) (the
rows above); the code mocks `code/api/models.ts`.

**Items**, a commit at each:

1. **Shapes and the unit cell** as features with their commands. Proof: `features/shape/_test/`.
2. **Clipping** on a target. Proof: tests.
3. **Move and transforms**; a drag with `gesture` one step. Proof: "a move dragged is one step".
4. **Superposition** of targets. Proof: tests.
5. **The state tree's model and node selectors** (read-only nodes, `state.update` with `ref` + `path`). Proof: tests.
6. **Spec sections**: their plugin rows. Proof: the sections.

**How**: each command enters CORE's conformance suite; probes for typed commands; reuse the engine's builders, never a
copy; every number a configuration item.

**Where**: a worktree on `struct/tools`. Touches `src/features/{shape,clipping,move,superposition,state-tree}/`. Hot
files never touched; `spec.ts` lines in your report. Never touch the network.

**Checks**: `pnpm test:unit packages/struct/plugin`; `npx tsc -b`; `pnpm lint`; `pnpm format:check`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused.

**Report** (under 400 words): commits; each item with its proof; checks; `spec.ts` lines; followups.
