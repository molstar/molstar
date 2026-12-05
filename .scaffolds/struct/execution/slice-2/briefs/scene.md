# Lane SCENE: the tree and the inspector

**Model**: strong (a view that designs a command: the tree's picked row, G1-2). **Base**: `struct-viewer` (`git reset
--hard struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop
otherwise). Branch `struct/scene`. Beside you: MENU (`packages/ui/src/commands/`, the command menu view, the plugin's
lazy stubs moving to ui).

**Why**: slice-2, stage B, wave 3 ([plan](../plan.md); the slicing plan's SCENE row: Scene with the tree and the
inspector, the full form through the editor registry, the quick section; mock retired `Mocks/Scene`). GATE 1, G1-2
(the author, 2026-11-26, "as recommended"): `scene.pick` keeps its canvas meaning; SCENE designs the tree row's
command and moves the mocks that used `scene.pick {node}` onto it as each lands. Rows F-SCENE-1…9, F-STRUCT-\*,
F-COMP-\*, F-REPR-1…3, F-LOOK-1.

**Read first**: `.scaffolds/struct/design/` views.md › Scene (core) and its Defaults, the interaction matrix's Scene
rows (ux-principles.md), visual-language.md (B6: a row's facts), scene-model.md (the tree as data), commands.md (the
scene, structure, component, representation, contents, look commands), edge-cases.md (EC-248, EC-249, EC-251 for the
form); the mock `packages/struct/storybook/src/_stories/mocks/Scene/`; the viewer as built
(`packages/struct/viewer/_spec/README.md`: a view, a tab, Home as the precedent at `src/views/home/`); the params form's
rows (`@molstar/ui` `components/params/`: the editor registry, unclaimed rows, paging, changed marks, disabled); the
plugin's names sheet (`_spec/README.md` › Names).

**Items**, a commit at each:

1. **The tree row's command** (G1-2): design it in commands.md's scene row (name, args, `view` kind, its result) and
   the plugin's spec, build it with probes in `src/_test/api-types.ts`; the mocks that use `scene.pick {node}` (Scene,
   Sequence, Volume, Particles, model-archive) noted in the report for their lanes, Scene's own moved now. Proof: its
   tests, the probes.
2. **The tree's model** (headless, over `plugin.models.scene`): structures with trajectory row, Entities (lazy),
   Sequence, Components with representations, Other; Volumes, Particles, Shapes, Measurements; row facts, eye, "…", the
   own-look dot; a virtual list (the crowded case: 2,000 chains, "… N more", Show all). Proof: Node tests, the crowded
   case named.
3. **The tree's view**: rows per the design, row hover through `models.hover`, the eye and "…" menus running their
   commands, rename on components, search in the toolbar's place, Preset and Styles opening the command menu at their
   group (`view.open` of the menu with a group, a stub until MENU merges), Component options as a params form in a
   popover (`look.set`). Proof: jsdom tests per row (F-SCENE-\* in titles).
4. **The inspector**: header, facts, the quick section (the type strip, swatches with captions, opacity, size), the
   full form through the editor registry, contributed sections; fixed height. Proof: tests; the representative: a
   representation's full form (about 60 params, three levels) renders in one frame and an edit re-renders the changed
   field only.
5. **The mock retired**: `Mocks/Scene` deleted, a `Viewer/Scene` story over the real plugin in its place. Proof: the
   Storybook's type check.
6. **Spec**: the viewer's `_spec` › Scene. Proof: the section.

**How**: headless first (state in DOM-free models, views optional); commands for every action (no direct model
writes from a view); minimal code: compose `@molstar/ui` and the viewer's parts, a file past 800 lines is a question,
past 1500 a failure; lazy parts awaited in tests; code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/scene`. Touches `packages/struct/viewer/src/views/scene/`, the viewer's spec section,
the plugin's scene feature for the row command only, `src/_test/api-types.ts`, commands.md's scene row, `Mocks/Scene`
and its replacement story. Out of scope: `packages/ui/src/commands/` and the command menu (MENU's); the params form's
internals (FORMS merged: a need is a report line). Headers: the repository's rule (`@author` of the git user, year
range to 2026). Hot files never staged: the lockfile, manifests, configs, the work folder, `.v6/`,
`packages/struct/TODO.md`. Never `git stash`. Write only in your worktree and your own temporary space. Never touch the
network. Don't use the browser pane.

**Checks**, each its own command from your worktree's root, green only on exit 0 with a non-zero test count; every
test run filtered and always with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`:
`pnpm test:unit packages/struct packages/ui apps/struct-viewer <excludes>` (three times, one shuffled); `npx tsc -b`;
`npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`; `pnpm format:check`; `pnpm check:workspace`;
`node packages/struct/_measure/sizes.mjs`; `pnpm -C apps/struct-viewer build`; the scaffold's citation check
(`git add -A packages/struct && node .scaffolds/_method/_checks/no-design-citations.ts --instance .scaffolds/struct`).

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it), or the row command changes the plugin past a new command.

**Report** (under 500 words): commits; each item with its proof; checks with exit codes and counts; changed
expectations with why; the row command's design lines; the mocks left on `scene.pick {node}`; drift and followups; the
changelog text; what to look at in the pane (story ids, gestures).
