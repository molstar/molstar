# Lane MENU: the command menu complete; lazy stubs in ui

**Model**: strong (`@molstar/ui`'s command surface and a shared API). **Base**: `struct-viewer` (`git reset --hard
struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop
otherwise). Branch `struct/menu`. Beside you: SCENE (`packages/struct/viewer/src/views/scene/`, the plugin's scene
feature).

**Why**: slice-2, stage B, wave 3 ([plan](../plan.md); the slicing plan's MENU row: the command menu complete —
sentence, completions, own forms, Options fold, groups, Open where it lives; its `@molstar/ui` rows: the second
control, long explanation, `not-found` vs `invalid`, hint and `field`, group minimum and placement, `Choices` columns,
a row's thumbnail and description; mock retired `Mocks/Commands`). GATE 1, G1-5 (the author, 2026-11-26: "i think
let's do this is a common library, because other apps might use this in the future"): the lazy command stubs
(`packages/struct/plugin/src/commands/lazy.ts`) move to `@molstar/ui`'s command manager. Rows F-CMD-1…13.

**Read first**: `.scaffolds/struct/design/` views.md › Command menu (core) and its Defaults, ux-principles.md § 7 (EC-1
to EC-13), commands.md (Ids, In the command menu, Parameter UI everywhere, Keys), packages.md (the MENU rows); ui's
`packages/ui/src/commands/` and its `_spec` (§4.2 lazy commands, §6 keys); the plugin's `commands/lazy.ts` and its
tests, and the plugin's menu model (`createStructMenu`); the mock `packages/struct/storybook/src/_stories/mocks/Commands/`;
the viewer as built (its `_spec`; the rail's corner slot SHELL left for the menu); the plugin's names sheet.

**Items**, a commit at each:

1. **Lazy stubs in ui** (G1-5): a stub is the whole definition (params, check, when, needs) and the code loads its run
   on first use, as the plugin's `lazyCommands` does (one definition, a missing id a coded error, dispose mid-load
   safe, two first runs one load), generic over ui's command manager; ui's `_spec` §4.2 says it; the plugin's
   `lazy.ts` replaced by it, its tests kept green. Proof: ui tests for each edge; the plugin's lazy tests on ui's.
2. **The menu's ui rows**: the second control in a format, a long explanation, `not-found` vs `invalid`, a failed
   run's hint and `field`, group minimum (three) and placement, `Choices` columns, a row's thumbnail and description.
   Proof: ui tests per row.
3. **The command menu in the viewer**: centred modal over the stage wherever opened (a family's button opens it at
   its group: SCENE's Preset and Styles), Recent, groups, search, the sentence with completions (a target in two
   structures one row each; run as typed fails with a hint naming them), its own form or the non-flat params in the
   Options fold, Run and Open where it lives (Alt+Enter), prefixes, the Select group's shared mode; nothing loaded:
   structure commands greyed "Nothing is loaded." (EC-6); a failed run keeps the sentence with the error (EC-8);
   narrow full width; the rail's corner item and mod+K. Proof: jsdom tests (F-CMD-\*, EC-\* in titles).
4. **The mock retired**: `Mocks/Commands` deleted; a `Viewer/Command menu` story over the real plugin. Proof: the
   Storybook's type check.
5. **Spec**: ui's commands `_spec` and the viewer's `_spec` › Command menu. Proof: the sections.

**How**: headless first (the menu's model in ui, tested in Node); the plugin stays DOM-free; a ui public API change is
recorded in its spec and, if it breaks a v6 API, in your report for `breaking-v6-changes.md`; minimal code (a file past
800 lines is a question, past 1500 a failure); code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/menu`. Touches `packages/ui/src/commands/` (and its components for the menu),
`packages/struct/plugin/src/commands/lazy.ts` and its users (the swap only), `packages/struct/viewer/src/views/menu/`
(or where the viewer's layout puts it), the viewer's spec section, `Mocks/Commands` and its replacement story. Out of
scope: `packages/struct/viewer/src/views/scene/` (SCENE's). Headers: the repository's rule (`@author` of the git user,
year range to 2026). Hot files never staged: the lockfile, manifests, configs, the work folder, `.v6/`,
`packages/struct/TODO.md`. Never `git stash`. Write only in your worktree and your own temporary space. Never touch the
network. Don't use the browser pane.

**Checks**, each its own command from your worktree's root, green only on exit 0 with a non-zero test count; every
test run filtered and always with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`:
`pnpm test:unit packages/ui packages/struct apps/struct-viewer <excludes>` (three times, one shuffled); `npx tsc -b`;
`npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`; `pnpm format:check`; `pnpm check:workspace`;
`node packages/ui/_measure/sizes.mjs`; `node packages/struct/_measure/sizes.mjs`; `pnpm -C apps/struct-viewer build`;
the scaffold's citation check (`git add -A packages/struct && node .scaffolds/_method/_checks/no-design-citations.ts
--instance .scaffolds/struct`).

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 500 words): commits; each item with its proof; checks with exit codes and counts; the sizes rows;
changed expectations with why; any ui API change and breaking text; drift and followups; the changelog text; what to
look at in the pane (story ids, gestures).
