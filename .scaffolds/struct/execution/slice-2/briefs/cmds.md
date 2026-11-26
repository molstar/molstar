# Lane CMDS: the commands two or more views need

**Model**: strong (new commands in the plugin's typed table, designed where their design is). **Base**: `struct-viewer`
(`git reset --hard struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later
one; stop otherwise). Branch `struct/cmds`. Beside you: PUBLIC (the plugin's root, specs, the snapshots and audio stubs)
and FORMS (`packages/ui` params form).

**Why**: slice-2, stage A, wave 1 ([plan](../plan.md), Gate 0's Re-plan line, 2026-11-26: "As recommended": CMDS builds
only the commands two or more views need; the rest land with their view). G-10 and the mocks' drift notes.

**Read first**: `.scaffolds/struct/design/` commands.md (the command table, Ids, Consequences), selection.md (targets,
what runs on a selection), views.md (the views that run them), features.md (F-SEQ-\*, measurement rows),
ux-principles.md (the interaction matrix's rows for the selection summary); the plugin's `_spec/README.md`; the built
features `src/features/{measurement,representation,scene,camera,sequence}/`; `src/_test/api-types.ts`; the mocks that
run them (`packages/struct/storybook/src/_stories/mocks/{Selection,Export,Sequence,Scene,Particles}/`, by `grep`).

**Items**, a commit at each:

1. **Measurements**: `measurement.add` (a kind and its targets, one entry for the four `add-*` the mocks reach) and
   `measurement.start` (the measure tool: a kind, picks collected from `scene.pick` or clicks until complete, cancel on
   Escape or a new start); edge cases: too few targets, a target removed mid-pick, undo of an added measurement.
   Proof: `features/measurement/_test/` tests by those names.
2. **`representation.show` / `representation.hide`** on a target (the selection summary's Hide; Show as), one
   checkpoint each, undoable; edge cases: an empty target, a target over several structures, hide then show restores
   the same look. Proof: tests.
3. **`scene.pick`**: what is under a point or a ray as a target and its label (the measure tool's and the views'
   picks), headless through the canvas port; edge cases: nothing under the point, a hidden object. Proof: tests.
4. **`camera.save-view`**: a named view (a camera state) kept in the session, restored by `camera.set`; edge cases: a
   name reused, undo. Proof: tests.
5. **The `sequence.*` family** commands.md lists (`set-chains`, `set-legend`, `set-style`, `add-track`, `set-colors`
   and the track's remove or visibility if the table has it), over the built sequence model. Proof: tests.
6. **Designs and probes**: each command not yet in commands.md's table added there as a small amendment with its line
   (in your report as a diff summary; the design is in `.scaffolds/struct/design/`, which you may edit for these lines
   only); typed probes and `@ts-expect-error` negatives in `src/_test/api-types.ts`; the conformance rows the table's
   tests check. Proof: the probes in `tsc -b`, the design lines.

**How**:
- **host neutral**: the pointer, the keymap, the menus are the viewer's; commands take targets and points, never DOM.
- **the minimal bundle is full** (+139.9 of +140 kB, PUBLIC is trimming it): every command lives in a default-spec
  feature or a lazy chunk; the `plugin, minimal` row must not grow. Check it.
- **fixes fit the architecture**: through features, behaviors, ports, registries; a missing mechanism is a stop.
- **minimal code**: reuse `@molstar/core` and the built features' helpers; a file past 800 lines is a question, past
  1500 a failure.
- **its performance representative**: `measurement.start`'s pick path allocates nothing per pointer move (a quick
  allocation case if it is on a frame's path).
- Don't touch `src/index.ts` or the specs' modules (PUBLIC's); name the root exports you need in the report.

**Where**: a worktree on `struct/cmds`. Touches `packages/struct/plugin/src/features/{measurement,representation,
scene,camera,sequence}/`, `src/commands/` only where a table entry needs it, `src/_test/api-types.ts`,
`_spec/README.md` (those commands' sections), commands.md's table lines. Out of scope: `src/index.ts`, `spec*.ts`,
snapshots and audio (PUBLIC), `packages/ui` (FORMS), the storybook's mocks (the views'). Headers: the repository's rule
(`@author` of the git user, year range to 2026). Hot files never staged: the lockfile, manifests, configs, the work
folder, `.v6/`, `packages/struct/TODO.md`. Never `git stash`. Write only in your worktree and your own temporary
space. Never touch the network.

**Checks**, each its own command from your worktree's root, green only on exit 0 with a non-zero test count; every
test run filtered and always with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`:
`pnpm test:unit packages/struct/plugin <excludes>` (three times, one with `--sequence.shuffle`); `npx tsc -b`;
`npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`; `pnpm format:check`; `pnpm check:workspace` (read
past the unbuilt-`lib/` lines); `node packages/struct/_measure/sizes.mjs` (read the rows). Already red at the base:
name it, don't fix it.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 600 words): commits; each item with its proof; each check with its exit code and test count; the
sizes rows; assertions deleted, skipped or weakened, and every changed expectation with why; the design lines added;
the root exports you need; drift, gaps and followups; the changelog text; what to look at.
