# Lane STRUCT: Struct\*'s viewer on the shared parts

**Model**: strong (an app's composition, its look kept). **Base**: `ui/scaffold` at the orchestrator's head, with
BANDS merged (`git reset --hard ui/scaffold` first; `git log --oneline -1` shows this brief's commit or later; stop
otherwise). Branch `ui/struct`. Beside you: CARRIED (`ui/carried`: `packages/ui/src/shell/` frame, Layouts, windows, the
shell mock); you never edit `packages/ui`, it never edits `packages/struct`. If a shared part lacks what Struct\* needs,
stop that item and report it (the orchestrator decides), never patch `packages/ui` from here.

**Why**: Struct\*'s viewer keeps its own copy of what the shell now offers (its layout keeper, its conditional tabs, its
ordered contributions, its chunked views, its bands' plumbing). One copy each, in the shell, and Struct\* composes them
with its own defaults (shell, Consequences › Reconciled with Struct\*'s viewer). Its look unchanged except where a design
says.

**Read first**: `.scaffolds/ui/design/shell.md` D9, D10, Consequences (the Reconciled bullet), Tensions (Struct\*'s look);
`packages/struct/AGENTS.md`, `packages/struct/viewer/_spec/` (its layout, stage and bands sections); the shell's
`_spec/README.md` §2 (keeper, contributions, `lazyView`, bands); the code: `packages/struct/viewer/src/layout.ts`
(`LayoutKeeper`, `conditionalTabs`), `places.ts` (`ordered`, `overridden`, `chunkView`), `panes.ts`, `bands.ts`,
`viewer.tsx`, `stage.tsx`, `commands.ts`; `packages/ui/src/shell/keep.ts`, `give-way.ts`, `contributions.ts`,
`view-frame.tsx` (`lazyView`), `bands.ts`, `band-view.tsx`, `shell-commands.ts`.

**Items**, a commit at each; each test that pins today's behaviour green before and after (show it), a new test for
anything the move changes:

1. **`keepLayout`**: Struct\*'s `LayoutKeeper` becomes `keepLayout(shell, port, …)` with a port over the plugin's
   `layout` preference store (never a session or a snapshot; an embedded viewer keeps nothing, as now); its `theme` and
   `playback` beside the layout as now; its reset and its floating box kept; `freeCorner` with its `occupied`. Its own
   debounce gone. Proof: its layout tests; a reload test (layout written, viewer remade, restored).
2. **Conditional tabs** become the shell's giving way (D9): `conditionalTabs` deleted where the shell's history does the
   same; what remains Struct\*'s (its conditions) stays. Proof: its tests of tabs appearing and going.
3. **Ordered contributions**: `places.ts`'s `ordered` and `overridden` call the shell's (`@molstar/ui/shell/contributions`);
   Struct\*'s error codes (`struct.viewer.*`) and its `removed` handling kept by mapping the shell's refusals. If the
   rules differ (an unknown id: the shell's `ordered` refuses, `overridden` ignores), report the difference with a test;
   Struct\*'s behaviour wins unless its spec says otherwise. Proof: its places tests unchanged.
4. **`chunkView` becomes `lazyView`**: its failed load now draws the shell's Retry line (a design says so: D9); its
   labels Struct\*'s. Proof: a failed-load test.
5. **Bands**: `bands.ts` deleted where the shell's bands do it (the sequence band's show and close, its kept size, its
   fit at `maxShare` 0.4, `relayHover`); what is Struct\*'s (when the band shows) stays in `viewer.tsx` or `views/`.
   Proof: its sequence tests; the floating pane below the band.
6. **The commands**: Struct\*'s `view.*` commands that duplicate `shellCommands` (back, expand, fullscreen, reset
   layout) taken from `shellCommands`; `view.set-layout` and `view.show-tabs` stay its own; key bindings and labels
   unchanged. Proof: its command tests and keymap.
7. **Corner parts and pane items**: only if the shared part draws the same: its corner overlays as `CornerStack`, its
   pane items as `paneToggle`. Otherwise leave them and say why. Proof: its look tests.
8. **Its spec**: the viewer's `_spec` sections that named its own copies now name the shared parts; the open question
   BANDS wrote (the sequence band `over` vs `push`) stays open for GATE 2.

**How**: Struct\* stays `beside` with its corner toolbar; no change to `packages/ui`; headers on modified files (year
range to 2026, `@author David Sehnal <david.sehnal@gmail.com>`). Its look tests green with no diff; a diff is reported
with a screenshot path, never silenced.

**Where**: a worktree on `ui/struct` (`.claude/worktrees/ui-struct`). Touches `packages/struct/` and
`apps/struct-viewer/` only. Hot files never staged: `pnpm-lock.yaml`, every `package.json`,
`scripts/workspace/inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`. Write only in your worktree and your own
temporary space. Never touch the network. Never use `git stash`.

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count; `npx tsc
-b --force` once at the start; Struct\*'s own checks from `packages/struct/AGENTS.md` (its look tests included):

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
node scripts/workspace/check.mjs
```

**Commit as you go**: each item committed before the next (`git commit -- <paths>`), messages `Struct* viewer: …`,
ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 400 words): commits; each item with its proof, or why it was left; lines deleted from Struct\*; any
rule difference found; any look diff; each check with its exit code and test count; the changelog text.
