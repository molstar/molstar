# Lane VOLPART: volumes and particles

**Model**: strong (two lazy areas and a streaming settle source). **Base**: `struct-viewer` (`git reset --hard
struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop
otherwise). Branch `struct/volpart`. Starts after DATA's merge. Beside you: SEQ, CMD.

**Why**: stage B, wave 5 ([plan](../plan.md)); [formats.md](../../../design/formats.md) (Structures, trajectories,
volumes, particles, shapes), [scene-model.md](../../../design/scene-model.md) (Particle lists; Lazy contents). Kept
whole (Gate 0, 9). Rows F-VOL-\*, F-PART-\*, plugin part.

**Read first**: formats.md; scene-model.md (Node kinds, Particle lists); [themes.md](../../../design/themes.md) (color from
another volume); [plugin-context.md](../../../design/plugin-context.md) (Settle: volume streaming's counter);
[security.md](../../../design/security.md) (the streaming reads that bypass the asset manager); the code mocks
`code/api/scene.ts`.

**Items**, a commit at each:

1. **Volumes**: `data.load-volume`, representations, levels (absolute or relative to sigma), the transfer function,
   color from another volume. Proof: `features/volume/_test/`.
2. **Density streaming** through the read policy; settle waits on its counter (ENGINE's). Proof: "settle waits for a
   streamed read" (fixture reads, no network).
3. **Particles** as one lazy feature: lists, targets, frames on the trajectory model, representations, source form.
   Proof: `features/particles/_test/`.
4. **Spec sections**: their plugin rows. Proof: the sections.

**How**: host neutral; the streaming reads routed through the asset manager (security.md's list); probes for typed
commands; every number a configuration item.

**Where**: a worktree on `struct/volpart`. Touches `src/features/{volume,particles}/`. Hot files never touched; `spec.ts`
and `bridge.ts` lines in your report. Never touch the network.

**Checks**: `pnpm test:unit packages/struct/plugin`; `npx tsc -b`; `pnpm lint`; `pnpm format:check`;
`node packages/struct/_measure/sizes.mjs`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused.

**Report** (under 500 words): commits; each item with its proof; checks; hot-file lines; drift and followups.
