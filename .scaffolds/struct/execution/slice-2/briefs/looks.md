# Lane LOOKS: presets, styles, themes, the canvas card, legends

**Model**: strong (a view family over the look's registry, with pictures and a live preview). **Base**: `struct-viewer`
(`git reset --hard struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later
one; stop otherwise). Branch `struct/looks`. Beside you: SELECTION finishing its merge (the Selection panel, `tool.*`,
the layers from a selection, ui's context menu and `longPress`).

**Why**: slice-2, stage B ([plan](../plan.md); the slicing plan's LOOKS row: presets' Preset and Styles groups with
pictures, the theme picker as painted tiles, quick settings, palette and legend, wiggle, the canvas settings card,
built-in legends in the overlay corners; mock retired `Mocks/Presets`). Placed here by earlier lanes: SCENE's preset
hover preview, the keep-mine mode, thumbnails and Save look as preset; SELECTION's wiggle layer (v5's). The author's
rules ([loop.md](../loop.md) › What this slice adds): v5's fidelity kept (every v5 control reachable); panel chrome one
pattern; a look bug is a shared `@molstar/ui` pattern.

**Read first**: `.scaffolds/struct/design/` themes.md, presets.md, canvas.md, views.md (the Scene toolbar's Preset and
Styles; Settings and Canvas settings; the overlay corners), visual-language.md, ux-principles.md (Core tasks "Color a
chain", "Make a figure"); v5's controls this replaces, field by field: `packages/plugin/ui/src/structure/quick-styles.tsx`,
`packages/plugin/ui/src/viewport/simple-settings.tsx` and `canvas.tsx`, the representation presets
(`packages/plugin/core/src/state/builder/structure/representation-presets.ts`) and v5's wiggle; the mock
`packages/struct/storybook/src/_stories/mocks/Presets/`; the plugin's look feature (`features/look/`: presets, themes,
layers, `look.*`) and canvas feature; the viewer as built (`_spec`: Scene's toolbar and quick section, the command
menu's groups and `viewer.menu.open`, the stage's overlays, `PinnedHeader`, Swatches' Uniform tile).

**Items**, a commit at each:

1. **Preset and Styles in the command menu with pictures**: the groups MENU declared (Preset: apply, save current,
   remove saved; Styles: color by, color, palette, layers), each row with its thumbnail and description, the hover
   preview of a preset (applied as a preview, reverted on leave, within `config.themes.preview.budgetMs`), the
   keep-mine mode, Save look as preset. Proof: tests; the preview's budget as a quick representative.
2. **The theme picker as painted tiles** (themes.md): the themes as tiles painted from their colors, every registered
   theme (v5's list), its params reachable. Proof: tests.
3. **Quick settings, palette and legend; wiggle**: v5's quick styles (Default, Illustrative, Stylized, …) and the
   palette editor, the legend of the current theme; the wiggle layer as v5 has it (a layer kind, its params). Proof:
   tests per control.
4. **The canvas settings card** (canvas.md, views.md › Settings and Canvas settings): every v5 viewport setting
   (background, lighting, outline, occlusion, shadow, fog, clipping, camera, …) reachable, its sections as the design
   orders them, Back to the panel. Proof: a test comparing the card's params with v5's canvas params.
5. **Built-in legends in the overlay corners** (themes.md): the current themes' legends over the canvas. Proof: tests.
6. **The mock retired**: `Mocks/Presets` deleted, `Viewer/Looks` stories. **Spec**: the viewer's `_spec` › Looks, the
   canvas card. Proof: the Storybook's type check, the sections.

**How**: everything new lives in the default spec or a lazy chunk — the minimal bundle is at +136.9 of +140 kB, and
your row must not grow it (check it); headless first; commands for every action; one swatch and one header pattern
(reuse ui's); minimal code (a file past 800 lines is a question, past 1500 a failure); code and specs cite spec
sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/looks`. Touches `packages/struct/viewer/src/views/looks/` (and the canvas card), the
plugin's `features/look/` and `features/canvas/` where a command or argument is missing, their tests and specs,
commands.md's look and canvas rows, `packages/ui/src/components/` for a tile or legend row only, `Mocks/Presets` and
its stories. Out of scope: SELECTION's files. Headers: the repository's rule (`@author` of the git user, year range to
2026). Hot files never staged: the lockfile, manifests, configs, the work folder, `.v6/`, `packages/struct/TODO.md`.
Never `git stash`. Write only in your worktree and your own temporary space. Never touch the network. Don't use the
browser pane.

**Checks**, each its own command from your worktree's root, green only on exit 0 with a non-zero test count; every
test run filtered and always with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`:
`pnpm test:unit packages/struct packages/ui apps/struct-viewer <excludes>` (three times, one shuffled); `npx tsc -b`;
`npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`; `pnpm format:check`; `node scripts/workspace/check.mjs`;
`node packages/ui/_measure/sizes.mjs`; `node packages/struct/_measure/sizes.mjs`; `pnpm -C apps/struct-viewer build`;
the scaffold's citation check.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it), or the minimal row can't stay under its bound.

**Report** (under 600 words): commits; each item with its proof; checks with exit codes and counts; the minimal row;
the v5 table (v5's control → where now); changed expectations with why; drift and followups; the changelog text; what
to look at in the pane (story ids, gestures: Color a chain, a preset's preview, the canvas card).
