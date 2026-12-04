# Lane SHELL: the shell, the stage, the app

**Model**: strong (the viewer package's core and its composition root). **Base**: `struct-viewer` (`git reset --hard
struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop
otherwise). Branch `struct/shell`. Beside you: CMDS (`packages/struct/plugin` features; finishing a fix round) and
ENGINE2 (`packages/graphics`, `packages/plugin/core`, the plugin's engine bridge).

**Why**: slice-2, stage A, wave 2 ([plan](../plan.md); the slicing plan's SHELL row,
[slicing.md](../../foundations/slicing.md) › slice-2). Rows F-SHELL-1, 2, 4…9 (compact by width), 11…17; F-THEME-\*;
F-URL-1 (the app's `?pdb=`). The playback bar's host pieces move here from the Storybook (`packages/struct/TODO.md`,
SCRUB2). The orchestrator made the packages' skeletons (`packages/struct/viewer`, `apps/struct-viewer`: manifests,
tsconfigs, inventory, root references, their import rules in `biome.json`); declare anything more you need.

**Read first**: `.scaffolds/struct/design/` views.md (Intent; The shell; Stage chrome; Playback bar; Parts a custom UI
can mount alone; A custom panel in 50 lines; Defaults; Configuration), composition.md (The viewer spec; A custom UI;
The app: the composition root), packages.md (the viewer package, import rules; the `@molstar/ui` rows SHELL owns:
the stage's bottom-row slots, a card's own width, a floating window's corner kept per pane, a focused view claims
Escape), visual-language.md (and its Consequences: the lint rule), ux-principles.md, features.md F-SHELL-\*, F-THEME-\*,
F-URL-1; the mock `packages/struct/storybook/src/_stories/mocks/Shell/`; the Storybook's own canvas host and playback
pieces (`support/real-plugin.ts`, `support/story-playback.tsx`); `@molstar/ui`'s `shell/` and `stage/` and their
`_spec`; the plugin's names sheet (`packages/struct/plugin/_spec/README.md` › Names: import the root and `/default`
only).

**Items**, a commit at each:

1. **`createStructViewer` and `StructViewerSpec`** (`packages/struct/viewer`): a viewer over a `StructPlugin`, its
   tabs, toolbar and sections as a spec (`DefaultStructViewerSpec` in `src/spec.ts`), disposal. Proof:
   `src/_test/viewer.test.ts` (jsdom) creating and disposing a viewer over a real plugin.
2. **The shell**: canvas first, the tabbed panel, the rail, hide/show/reset tabs, cards, the Escape ladder, expand and
   fullscreen, compact below 720 px of its own width (F-SHELL-1, 2, 4…9), the kept layout. Proof: tests per row, named
   by the row id.
3. **The stage and its chrome**: the toolbar's camera items, the status column, the empty stage's glass mark, canvas
   ink, the busy overlay with Cancel, pinch scoping, panel places, the stage pane (F-SHELL-11…17); the `@molstar/ui`
   rows above. Proof: tests per row.
4. **`domPorts()` and `domCanvasHost`** in the viewer (the plugin's ports for a browser page); the Storybook's own
   canvas host replaced by it. Proof: a test, and the Storybook's stories on it (`tsc -p
   packages/struct/storybook/tsconfig.json`).
5. **The playback bar's host pieces** (`PlaybackOptions`, placement, fold, reduced motion) moved from
   `storybook/.../support/story-playback.tsx` into the viewer, the Storybook importing them. Proof: their tests moved
   with them.
6. **UI themes and style isolation** (F-THEME-\*): light, dark, blue, high contrast, auto; the viewer's styles in
   layers scoped to its root. Proof: tests; a dark UI leaves the canvas unchanged.
7. **The app** `apps/struct-viewer`: `compose.ts` (`DefaultStructPluginSpec()` plus the default viewer spec), the page,
   `?pdb=` (F-URL-1); `pnpm -C apps/struct-viewer build` green; its first size measured (report the bytes: the
   viewer's bound is set from it with about 10 % room). Proof: the build's output and a jsdom test of `compose.ts`.
8. **Visual-language's lint rule** (visual-language.md, Consequences) over the viewer's sources. Proof: `pnpm lint`
   failing on a planted violation, then green.
9. **Spec**: `packages/struct/viewer/_spec/README.md` skeleton (the stage A lane that creates it writes it) with the
   shell's, stage's and app's sections. Proof: the sections.

**How**:
- **host neutral**: the plugin is headless and stays so: nothing DOM in `packages/struct/plugin`; a command the shell
  needs that the plugin lacks is a stop (say which), not a local patch.
- **headless first** (memory: UI works headless): every view's state in a DOM-free model, tested in Node; the views
  optional over it.
- **the mock**: `Mocks/Shell` is the reference; the built shell matches it gesture by gesture; delete the mock at the
  end (its compact-height part stays: slice-4's HOSTS).
- **minimal code**: compose `@molstar/ui`'s shell and stage; reuse before writing; a file past 800 lines is a question,
  past 1500 a failure.
- **its performance representative**: the shell's first render with the default spec in one frame (a quick test
  counting renders); the hover path allocates nothing new from the shell.
- **lazy parts awaited** in tests before the gesture they check.

**Where**: a worktree on `struct/shell`. Touches `packages/struct/viewer/**`, `apps/struct-viewer/**` (but their
manifests and tsconfigs: declare changes), `packages/ui/src/shell/`, `packages/ui/src/stage/`,
`packages/struct/storybook/src/_stories/support/` (the canvas host and playback swap), the Shell mock's deletion. Out of
scope: `packages/struct/plugin/**` (CMDS, ENGINE2's bridge), `packages/ui/src/components/params/` (FORMS's, merged).
Headers: the repository's rule (`@author` of the git user, year range to 2026). Hot files never staged: the lockfile,
manifests, configs (tsconfig, biome), the work folder, `.v6/`, `packages/struct/TODO.md`. Never `git stash`. Write
only in your worktree and your own temporary space. Never touch the network. Don't use the browser pane: the
orchestrator looks.

**Checks**, each its own command from your worktree's root, green only on exit 0 with a non-zero test count; every
test run filtered and always with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`:
`pnpm test:unit packages/struct packages/ui apps/struct-viewer <excludes>` (three times, one with
`--sequence.shuffle`); `npx tsc -b`; `npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`;
`pnpm format:check`; `pnpm check:workspace` (read past the unbuilt-`lib/` lines); `node packages/ui/_measure/sizes.mjs`;
`node packages/struct/_measure/sizes.mjs`; `pnpm -C apps/struct-viewer build`. If `tsc -b` shows errors in files you
never touched, run `npx tsc -b <that package> --force` first (stale build info). Already red at the base: name it,
don't fix it.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it), or the shell needs a plugin command or engine change.

**Report** (under 700 words): commits; each item with its proof; each check with its exit code and test count; the
app's size; assertions deleted, skipped or weakened, and every changed expectation with why; the manifest and config
changes you need; what you left out; drift, gaps and followups; the changelog text; what the orchestrator should look
at in the pane (stories, the app, gestures).
