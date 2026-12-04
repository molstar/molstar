# Lane EXPORT: one Export tab with every option, Prism's

**Model**: strong (a view family over the export feature, a live preview, v5's and Prism's export options). **Owner**:
LOOKS' agent, resumed (loop.md › Lanes reuse their owner's context: the canvas card and the image are yours). **Base**:
`struct-viewer` (`git reset --hard struct-viewer` first, then `git log --oneline -1` shows the head commit your launch
names, or a later one; stop otherwise). Branch `struct/export`. Alone (1 lane at a time); SETTINGS follows on you.

**Why**: the author's look, 2026-11-26, with Prism's Export panel beside it: "the screenshot tab is wider than the
rest.... i think it should be accessible via the 'export' tab on the left like it is in prism and the export tab should
have all the options". Today the rail's camera opens a stand-in card ("Export image") wider than the panels.
[fixes.md](../fixes.md) Open; [loop.md](../loop.md) › v5's fidelity, Layout is checked, Fidelity is run.

**Read first**: `.scaffolds/struct/design/views.md` › Export (the card, the preview, the crop, the footer, Camera; the
author's word now changes three of its lines: below); canvas.md (the image path, `config.export.image.maxPixels`,
EC-190…195, EC-305); Prism's export (`packages/prism/viewer/src/features/export-image/`, `export-session/`, its
`_spec`'s lines for them) and its Export panel's sections: Image & animation, Camera, Session & state, Upload to the
state server, Geometry, Models; v5's export controls (`packages/plugin/ui/src/viewport/screenshot.tsx` and the image
pass, the state's export: session, state, geometry export (the geo-export extension), models export (mmCIF/BCIF)) and
the actions they run; the plugin's `features/export/` (`export.image`, plan, render, png) and `snapshots`/`session`
features; the viewer's stand-in (`views.tsx`, `core.tab.export` or the camera rail item), `PinnedHeader`, `FormGroup`.

**Items**, a commit at each, a test each that fails on the parent:

0. **Two cross-file flakes first** ([fixes.md](../fixes.md)): looks "Color by's help" (yours) and seq/viewer theme
   "unchanged theme keeps the version": find what each file leaves or reads across files (`isolate: false`), make the
   file restore it; ten full shuffled runs of `packages/struct packages/ui packages/seq apps/struct-viewer` without
   either. Proof: the cause in your report, the runs.
1. **One Export view in the panel's place, the panels' width**: the rail's Export item (the camera icon's place; its
   label "Export"), the toolbar's export button and mod+E open it; the stand-in card goes; the design's
   `cardWidthPx` line amended (the author: the panels' width). Proof: tests; the layout check.
2. **Image & animation** as the design has it: the Image | Animation strip (Animation only with an exporter composed),
   the preview with the dashed crop box and Auto-crop, Resolution (Viewport, HD, Full HD, 4K, 8K, Custom, Print with
   mm/in and DPI), Format (PNG, JPEG, WebP, quality), Transparent, Axes, Scale, Legend, Name; the footer's output line,
   Copy and Download (`export.image` with `dryRun` for the reason); v5's screenshot options all reachable. Proof:
   Node model tests and jsdom view tests; `export.image` run headless for a crop and a print size.
3. **The other sections, as Prism's**: Camera (read-only facts, copy as a MolViewSpec camera, save and load the
   viewport state), Session & state (save the session, the state; the author's word replaces "saving the session is
   not here": the keys stay too), Upload to the state server (if a server is composed, else greyed with the reason),
   Geometry (v5's geometry export: glTF, STL, OBJ… as the engine has), Models (mmCIF / BCIF of the structures, a
   selection's). Each through a command (a missing one added to the plugin's feature, lazy). Proof: tests per section;
   each export run headless to bytes (format checked).
4. **v5 and Prism tables** (v5's control / Prism's section → where now), run, not tabled: each row a test or a run.
5. **Specs and design**: views.md › Export amended (the panel's width, the sections, Session & state here); the
   viewer's `_spec` › Export; the plugin's for any command. Proof: the sections.

**How**: headless first; commands for every action; one header pattern (`PinnedHeader`), `FormGroup` for a section's
forms; the layout rules (visual-language B12, L1–L7); new code in lazy chunks or the default spec: the minimal row is at
+139.9 of +145 kB, it must not grow; code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/export`. Touches the viewer's export view (`views/export/`), the rail and toolbar
entries, the plugin's `features/export/`, `session`, `snapshots` where a command is missing, the flakes' files, their
tests and specs, views.md's Export, `Mocks/Export` (retired) and `Viewer/Export` stories. Headers: the repository's rule
(`@author` of the git user, year range to 2026). Hot files never staged: the lockfile, manifests, configs, the work
folder, `.v6/`, `packages/struct/TODO.md`. Never `git stash`. Write only in your worktree and your own temporary space.
Never touch the network. Don't use the browser pane. Leave nothing running.

**Checks**, each its own command from your worktree's root, green only on exit 0 with a non-zero test count; every
test run filtered and always with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`:
`pnpm test:unit packages/struct packages/ui packages/seq apps/struct-viewer <excludes>` (three times, two shuffled);
`npx tsc -b`; `npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`; `pnpm format:check`;
`node scripts/workspace/check.mjs`; `node packages/ui/_measure/sizes.mjs`; `node packages/struct/_measure/sizes.mjs`;
`pnpm -C apps/struct-viewer build`; the scaffold's citation check; `pnpm check:layout` (alone, at the end: 0 findings).

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it), or an export needs an engine change.

**Report** (under 600 words): commits; the flakes' causes; each item with its proof; the tables; checks with exit
codes and counts; the minimal row; the changelog text; what to look at in the pane (story ids, gestures: export a
cropped 4K PNG, a print size, Copy, save the session, export a model as mmCIF).
