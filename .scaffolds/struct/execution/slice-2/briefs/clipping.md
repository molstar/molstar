# Lane CLIPPING: Prism's clipping, in Struct*

**Model**: strong (a section, settings and 3D handles over the plugin's cuts). **Owner**: SELECTION's agent, resumed
(the Selection panel and `tool.set` are yours; MOVE follows on you). **Base**: `struct-viewer` (`git reset
--hard struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop
otherwise). Branch `struct/clipping`. Beside you: EXPORT (the export view, the rail's Export item, the plugin's export feature).

**Why**: the author's look, 2026-11-26, at the Selection panel's Clipping section (two choices, "Clip to it" and "Keep
it whole", and Apply): "clipping was also a lot more sophisticated in Prism". Prism's clipping
(`packages/prism/viewer/_spec/clipping.md`, `src/features/clipping/`, `src/sources/clipping/`) is the bar; v5's
clipping (representations' clip objects, the canvas's) stays reachable. [fixes.md](../fixes.md) Open;
[loop.md](../loop.md) › v5's fidelity.

**Read first**: Prism's clipping spec in full (§1 cuts read from the state, §2 the area, §3 the section, §4 gizmos, §5
keep whole, §6 drawn in the scene) and its code; Struct*'s `features/clipping/` (`clipping.add`, `update`, `remove`,
`clear`, `list`, `keep-whole`, `release`, `show-cut`; `cuts.ts`, `kept.ts`, `config.ts`) and the plugin's spec ›
Clipping; the viewer's `views/selection/` Clipping section and its `_spec`; `@molstar/graphics/util/gizmo` (the
controller, `transformHandles`) and `graphics/geo/clip-volumes.ts`; the plugin's `tool.set` (G1-1: a tool claims the
canvas's clicks) for the handles' clicks; views.md › Selection (Clipping) and Scene (row menus).

**Items**, a commit at each, a test each that fails on the parent:

1. **The plugin's area at Prism's level** (only what is missing): `clipping.settings` (variant pixel or instance, solid
   surface, ghost and its look, fade arrow; kept with the session), `clipping.apply` (a cut on or off per
   representation), shapes plane, sphere (ellipsoid), box, cylinder (elliptic), cone with `normal`, `rotation`,
   `twist`, `scale`, `invert`; placement by the target's atoms; Add again returning the like cut; another shape keeping
   place and size. Proof: plugin tests per Prism rule ported.
2. **The section**: Cuts with + Add, one active cut, rows (shape icon, name, what it cuts, drawn-in-scene toggle,
   remove); the editor (shape strip, cut away the other side, Cuts through, Kept whole, Position and size, In the
   scene); the Settings fold. Headless model and view. Clip… in the selection's menus, Clip this… in Scene's row menus.
   Proof: Node model tests, jsdom view tests.
3. **The 3D handles** for the active cut on the graphics gizmo library, its clicks claimed through `tool.set` (no focus,
   no select while dragging), a drag one undo step through `clipping.update`. If it needs an engine change, stop at the
   binding's design and report. Proof: binding tests headless (a drag's pose to the update's args).
4. **The active tool's chip** (fixes.md, the orchestrator, 2026-11-26): one stage chip while a tool claims the
   canvas (its name, what to click, the picks so far, Esc and Done), shared by measure, clip and move, in
   interaction.md's tool line and the viewer's stage spec. Proof: tests; the measure tool shows it.
5. **Drawn in the scene**: a cut's walls and edges (the `show-cut` drawing), one drawing per cut. Proof: tests.
6. **Specs**: the plugin's › Clipping; the viewer's › Selection › Clipping; views.md's Clipping line. Proof: the
   sections, a table in your report (Prism's and v5's control → where now).

**How**: headless first; commands for every action; port Prism's rules and their reasons, not its React-free code
blindly (Struct*'s ports and features, never Prism's sources imported); minimal code (a file past 800 lines is a
question); the minimal bundle is at about +138.6 of +140 kB: clipping's new code in its feature's lazy chunk or the
default spec (check it); code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/clipping`. Touches the plugin's `features/clipping/`, the viewer's selection Clipping
section (its own file if it grows), Scene's row menu entry, their tests and specs. Out of scope: other views' files
beyond the menu entry. Headers: the repository's rule (`@author` of the git user, year range to 2026). Hot files never
staged: the lockfile, manifests, configs, the work folder, `.v6/`, `packages/struct/TODO.md`. Never `git stash`. Write
only in your worktree and your own temporary space. Never touch the network. Don't use the browser pane.

**Checks**, each its own command from your worktree's root, green only on exit 0 with a non-zero test count; every
test run filtered and always with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`:
`pnpm test:unit packages/struct packages/ui apps/struct-viewer <excludes>` (three times, one shuffled); `npx tsc -b`;
`npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`; `pnpm format:check`; `node scripts/workspace/check.mjs`;
`node packages/struct/_measure/sizes.mjs`; `pnpm -C apps/struct-viewer build`; the scaffold's citation check.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it), or the handles need an engine change.

**Report** (under 600 words): commits; each item with its proof; checks with exit codes and counts; the table; drift
and followups; the changelog text; what to look at in the pane (story ids, gestures: clip a ligand's pocket, drag a
plane, keep the ligand whole, the ghost).
