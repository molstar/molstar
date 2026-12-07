# Lane CHROME: the toolbar line, the slots, corner stacks

**Model**: strong (the stage's chrome and its fits). **Base**: `ui/scaffold` at the orchestrator's head (`git reset
--hard ui/scaffold` first; `git log --oneline -1` shows this brief's commit or later; stop otherwise). Branch
`ui/chrome`. Beside you: PLACEMENTS (`ui/placements`: `packages/ui/src/shell/`, `place`, the region in `over`,
`placementItem`, `paneToggle`); you never edit `shell/`, it never edits `stage/`. You read the shell's `contentRect`
through the stage's `insets` prop (the app or story passes it), never by importing the shell into `stage/`.

**Why**: an app with tools and their options puts them in one line over its content that follows the parts as they
fold and never wraps; the stage's other chrome keeps to the content's rectangle and yields by cutting; a corner never
covers the content (shell D3, D6).

**Read first**: `.scaffolds/ui/design/shell.md` D3, D6 (all), Defaults (Toolbar line, Corner stacks), Configuration
(`viewMenuBelow`, `idleHideMs`, `CornerStack.max`), Tensions (two toolbars); `.scaffolds/ui/design/styles.md` 7.1 and
8.1; `packages/ui/src/stage/_spec/README.md` §2 (slots, insets, `topRight`), §3.1 (the hover label and
`data-msui-hover-source`), §3.2 (`StageToolbar`), §3.3 (the chip); the code: `stage/stage.tsx`, `stage-model.ts`
(`compact`), `toolbar.tsx`, `hover-label.tsx`, the components the line reuses (the toggle group, menus, `ToolChip`:
find each with `grep`, never write a second). The mocks as the behaviour to match (never imported):
`packages/ui/src/_stories/design/mocks/shell/toolbar-line.tsx`, `slots.tsx` and their twins in `_test/`.

**Items**, a commit at each; each new test shown failing on its parent:

1. **The insets on four edges**: the stage's bottom insets widened to `{ top, right, bottom, left }` (a `Stage` prop,
   reactive); every slot keeps to them. Proof: jsdom boxes with each inset; existing stage tests unchanged.
2. **The slots one line each** (D6): `toolbar`, `top`, `lead`, `topRight`, the bottom row (`status`, the `row` slots,
   `corner`), `overlays`; each yields by cutting (`overflow: clip`, ellipsis, whole on hover) in its line's order;
   `corner`, the chip and the hover label never yield; `topRight` scrolls in its column. Proof: tests at a narrow width;
   a `Slots` story under `stage/_stories/` porting the mock's cases.
3. **`ToolbarLine`** (`stage/`): 36 px (`--msui-stage-line`), `--msui-stage-edge` in from the insets' top, left and
   right; segments chip, tool (a toggle group, the active pressed, a refused one greyed with its reason), options,
   view; empty segments not drawn, nothing drawn with no items. Proof: tests; a `ToolbarLine` story.
4. **The three fits** (`full` | `view-menu` | `one-menu`): options shrink first under their ⋯ by declared widths;
   below `viewMenuBelow` (default 800, of the free width) the view segment is one "View" menu; compact the whole line
   one menu (face: the active tool's icon; the tools as a choice, the options, the view rows). The chip never yields.
   Measured once a write or resize, never per frame: the fit is pure (widths in, fit out), headless-tested. Proof:
   tests per fit and the boundaries; the story's width control through the real keymap (B6); a `*.quick.ts` showing a
   pointer frame over the stage allocates 0 B warm and does not refit.
5. **Idle hide** (`idleHideMs`, default off): segments fade and take no pointer after the idle time; any move, a key
   or `:focus-within` brings them back; off under reduced motion. Proof: fake-timer tests.
6. **`CornerStack`** (`stage/`): a corner's contributed parts after its own chrome, at most `max` (a state, default 2),
   the rest behind "N more" (a ghost button) and back with "Fewer" (`StageLabels.more(n)`, `fewer`); a part's own
   `when` decides whether it counts. Proof: tests, a reactive `max`; the Slots story's corner.
7. **`relayHover(from, stage)`**: pointer moves over an element outside the stage drive the stage's hover label, at
   most once a frame, as `data-msui-hover-source` does inside. Proof: a test with frames faked; disposal removes the
   listeners.
8. **The spec**: stage §2 (the `toolbar` slot, four-edge insets, slots by line, corner stacks, the relay), §3.3 (the
   chip in the line), its API table and labels. Each case of the toolbar-line and slots mocks' twins ported to a test
   of the built parts (name the mapping in your report; the mocks stay, CARRIED deletes them).

**How**: no app word in `packages/ui`; the corner toolbar (`StageToolbar`) stays as it is; every module under 800
lines; headers on new and modified files (year range to 2026, `@author David Sehnal <david.sehnal@gmail.com>`).
Struct\*'s look tests green with no diff (it uses neither the line nor the stacks yet).

**Where**: a worktree on `ui/chrome` (`.claude/worktrees/ui-chrome`). Touches `packages/ui/src/stage/` only (and the
shared component a fit needs, if one lacks a prop: say so in your report). Hot files never staged: `pnpm-lock.yaml`,
every `package.json`, `scripts/workspace/inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`. Write only in your
worktree and your own temporary space. Never touch the network. Never use `git stash`.

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count; `npx tsc
-b --force` once at the start; `node scripts/workspace/check.mjs` for any module you add (name the export entries an
internal module needs in your report):

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
pnpm -C packages/ui test:perf
pnpm -C packages/ui size
```

**Commit as you go**: each item committed before the next (`git commit -- <paths>`), messages `@molstar/ui stage: …`,
ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 400 words): commits; each item with its proof and how its test failed on the parent; the API added;
each check with its exit code and test count; the shell view's size and the stage's if measured; export entries
needed; the mock-twin mapping; the changelog text.
