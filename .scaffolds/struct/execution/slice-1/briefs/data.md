# Lane DATA: the format registry, structures, trajectories, MolViewSpec

**Model**: strong (loads on untrusted input, one pipeline for every format). **Base**: `struct-viewer` (`git reset
--hard struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop
otherwise). Branch `struct/data`. Starts after SESS's merge. Beside you: HOVER, CANVAS.

**Why**: stage B, wave 4 ([plan](../plan.md)); [formats.md](../../../design/formats.md). Rows F-LOAD-\*, F-TRAJ-\*,
F-HOME-1…3 (the load commands), plugin part ([slicing.md](../../foundations/slicing.md), slice-1).

**Read first**: formats.md (One pipeline, The format registry, Structures and trajectories, MolViewSpec, Opening files
and drops, Failure and partial states, Load actions and the models Home reads); [session.md](../../../design/session.md)
(MolViewSpec); [security.md](../../../design/security.md) (Every read has an origin; Bounds);
[commands.md](../../../design/commands.md) (Params: loads take exactly one source, EC-244; a lane command composing
others through `group`); the code mocks `code/api/formats.ts`.

**Items**, a commit at each:

1. **The format registry**: by extension, then content; an undetectable one fails listing the known formats; lazy
   owners as stubs (EXTHOST fills them). Proof: `load/_test/registry.test.ts`.
2. **Loads**: `data.load-entry`, `load-url`, `load-data`, `load-files`, `load-trajectory`, `run-action`, each through the
   read policy with its origin; an entry already loaded says so unless `copy: true`. Proof: tests on fixtures (EC-244
   in a title).
3. **Trajectories**: frames, playback, periodic boxes, models as frames. Proof: tests.
4. **MolViewSpec**: `data.load-mvs` with its options, the extensions on or off, onto SESS's snapshots. Proof: tests on
   `.mvsj` and `.mvsx` fixtures.
5. **Load actions as a model** (`plugin.models.loadActions`). Proof: a test.
6. **The `loaded` event and its behaviors** (BEHAVIORS-CODE built the registry): emit `loaded` (events.md) with what
   a load made and whether it set the camera; register `camera.behavior.frame-on-load` (composition.md's table) and
   move `scene.behavior.properties-on-load` from state `scene` to event `loaded`. Proof: tests (a session or an MVS
   file with a camera is not framed; an undo never re-runs properties).
7. **Spec sections**: formats' plugin rows. Proof: the sections.

**How**: host neutral (files, drops and the network are the host's ports); a read that bypasses the asset manager
routed through it (security.md's list); module state (the format registry): three quick runs, one shuffled; probes for
typed loads (required args, one source); every number a configuration item.

**Where**: a worktree on `struct/data`. Touches `src/load/`, `src/features/{data-loads,trajectory,mvs}/`. Hot files
never touched; `spec.ts` lines in your report. Fixtures from the repository; never the network.

**Checks**: `pnpm test:unit packages/struct/plugin` three times, one shuffled; `pnpm test:medium packages/struct/plugin`;
`npx tsc -b`; `pnpm lint`; `pnpm format:check`; `node packages/struct/_measure/sizes.mjs`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused.

**Report** (under 500 words): commits; each item with its proof; checks; `spec.ts` lines; drift and followups.
