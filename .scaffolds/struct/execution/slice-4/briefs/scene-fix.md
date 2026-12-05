# Lane SCENE-FIX: Scene's rows, an extension row's compact body, Assembly symmetry's preset and axes

**Model**: strong (Scene's places and an extension place's shape). **Base**: `struct-viewer` at the orchestrator's head
(`git reset --hard struct-viewer` first, then `git log --oneline -1` shows `5fa9541bd` or later; stop otherwise).
Branch `struct/scene-fix`. UI-FIX runs beside you (`@molstar/ui`'s Select and overlays, the shell's busy card, Help,
Snapshots, Superpose: not Scene).

**Why**: slice-4's plan, stage 2, and its Gate 0 (the author, 2026-11-29: "Yes, as recommended"): an extension row's
body in the inspector always and a compact body under its row too; Assembly symmetry's preset declared in its stub and
its axes' node under the structure's Other group.

**Read first**: `.scaffolds/struct/design/extensions.md` › The places (Scene other row) and Lazy loading (a stub's
2 kB allowance); the viewer `_spec` › Places, Scene; `packages/extensions/assembly-symmetry/TODO.md` and its `_spec`;
slice-2's `fixes.md` › "A click on a Scene row once closed the panel"; the plugin `_spec` › Extensions (presets read at
creation).

**Items**, a commit at each:

1. **A click on a Scene row closed the panel** (twice, right after a load, on "Other" and "Sequence"; a click by ref did
   not): reproduce in the app first (real pointer input right after a load; the panel's toggle, a rail tab's focus, a
   double-click's Open); fix the cause. Proof: a test with real pointer events in the order seen (red on the parent);
   if not reproduced after a real attempt, report the attempts and leave a guard test.
2. **Select mode squeezes Scene's panel** (1280 px, Scene's toolbar 13 px past its panel with Assembly symmetry composed
   and the band showing four chains; maybe what left 4HHB's Other group empty): find the cause, fix it in the shared
   layout. Proof: the layout check on a story that composes the extension with the band (red on the parent); 4HHB's
   Other group in the app.
3. **An extension row's compact body**: an extension's Scene other row can show a compact body under its row (folded
   with the row), its full body in the inspector as now; the place's API gains the compact view (optional), designed in
   extensions.md › The places; used by Assembly symmetry (the symmetry select) and PAE (the row's line and its Open).
   Proof: the place's tests and the two extensions' (red), the stories, layout 0; the design and `_spec` lines.
4. **Assembly symmetry's preset in its stub**: v5's "Assembly Symmetry" representation preset declared in the stub so it
   is in Struct*'s preset catalog before the extension loads, applied through the lazy part. Proof: the catalog test
   and an apply test (red); the stub's start bytes in the report (≤ 2 kB allowance).
5. **Assembly symmetry's axes under the structure's Other group**: the axes' node shown under its structure's Other
   group (not a root shape row), its params edited there. Proof: the Scene tree test (red); 4HHB in the app.

**How**:
- **v5 fidelity**: every v5 option of the preset and the axes stays reachable.
- **fixes fit the architecture**: through the places, the extension context, the registries; a missing mechanism is a
  question in the report, not a local patch.
- **lazy parts awaited**; **the look**: drive the gestures (click, double-click, Enter, fold, Open) in the app, not only
  a render.

**Where**: a worktree at `.claude/worktrees/scene-fix` (made and installed by the orchestrator). Touches the struct
viewer's Scene and places, the plugin's extension places, `packages/extensions/assembly-symmetry`, Model Archive's row
(its compact body only); out of scope `@molstar/ui`'s components (UI-FIX), the engine. Headers per `AGENTS.md`
(`@author David Sehnal <david.sehnal@gmail.com>`, years to 2026). Hot files never staged: the lockfile, manifests,
configs, `.scaffolds/` (say the design text to write), `.v6/`, `packages/struct/TODO.md`. Never `git stash`. Write only in
your worktree and your own temporary space. Never touch the network except the app's own loads in the browser look.

**Checks**, each its own command, green only on exit 0 with a non-zero test count, every test run with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`:
`pnpm test:unit packages/struct packages/extensions/assembly-symmetry packages/extensions/model-archive apps/struct-viewer`;
`npx tsc -b`; `npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`; `pnpm format:check`;
`pnpm check:workspace`; `node packages/struct/_measure/sizes.mjs`; `pnpm -C apps/struct-viewer build` (start ≤
4,910,000 B); `pnpm check:layout --filter` on Scene's and the extensions' stories;
`node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/struct`. For the app look, serve your worktree's
build on a free port of your own and stop it after.

**Commit as you go**: each item committed before the next.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 600 words): commits; each item with its proof and its red run; each check with its exit code and
count; sizes; the design text for extensions.md; what to change in the TODOs and `fixes.md`; what to look at.
