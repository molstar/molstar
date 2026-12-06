# Lane PLACEMENTS: views placed on the stage

**Model**: strong (the region's placements and their view). **Base**: `ui/scaffold` at the orchestrator's head (`git
reset --hard ui/scaffold` first; `git log --oneline -1` shows this brief's commit or later; stop otherwise). Branch
`ui/placements`. Beside you: CHROME (`ui/chrome`: `packages/ui/src/stage/`, the toolbar line, the slots, corner stacks,
`relayHover`); you never edit `stage/`, it never edits `shell/` except where its brief says (none of your files).

**Why**: an app shows a view beside its content, over it or in its place with one call, and the person moves it with
the same words from the view's menu or the toolbar; the view refused a placement says why (shell D4). In `over` the
panes beside the content take their part of the free rectangle, not the whole box (D1, GATE 1's question 5).

**Read first**: `.scaffolds/ui/design/shell.md` D1 (placed views share the free rectangle), D4 (all), Defaults
(Placements), Configuration (over dim, placement motion), Consequences (edge cases, matrix cells);
`.scaffolds/ui/design/docking.md` L2 (`over` never a drop target); `.scaffolds/ui/design/styles.md` 7.1 (motion);
`packages/ui/src/shell/_spec/README.md` §2, §2.1 (the region: split, maximize, `top`), §3.3; the code: `view-split.ts`,
`view-placement.ts`, `region-view.tsx`, `view-menu.ts` (the `stage-*` rows), `move-to.ts`, `pane-map.ts`,
`shell-commands.ts`, `free-rect.ts`, `docking-view.ts`, `shell-model.ts` (799 lines: delegate, add nothing there but
one line per operation). The mock as the behaviour to match (never imported):
`packages/ui/src/_stories/design/mocks/shell/placements.tsx` and its twin `_test/placements.test.tsx`.
`.scaffolds/ui/execution/slice-2/fixes.md` (the two items marked PLACEMENTS).

**Items**, a commit at each; each new test shown failing on its parent:

1. **The region in `over` inside the free rectangle**: in `over`, the region's panes beside the content lie within
   `free` (a split pane never under a column or the rail, a maximized pane's header never under the left column);
   `contentRect` becomes `free` less the panes placed beside it (so far equal to `free`). `beside` unchanged (Struct\*'s
   look tests green with no diff). Proof: jsdom boxes in `over` with a split and a maximize; a headless test of
   `contentRect`; the Docking story with a split pane.
2. **`place(ref, placement, side?)`** (`replace` | `beside` | `over` | `off`) over the region's operations, in a module
   of its own: `beside` = split at `side` (default the view's first allowed); `replace` = the region's maximize of the
   view's pane; `over` a new region home, the view over the content inside the free rectangle inset by
   `--msui-stage-edge`, the content dimmed by `--msui-stage-over-dim` (0.6); `off` closes. At most one `over` and one
   `replace`: a new one ends the one before. A placement asked before the area is measured applies at its first size.
   `over` is never a drop target. Proof: headless tests per placement and side, the "one at a time" rule, the edge cases.
3. **Refusals**: `ShellViewDef.placements?: { sides?; refuse? }` (D4's type, `MaybeReactive` reasons); `place` returns
   `{ ok: true, changed }` or `{ ok: false, reason }` and a refusal changes nothing. `view.place` in `shellCommands`
   with a row per placement and side, a refused row greyed with its reason. Proof: tests, a reactive reason flipping a
   row.
4. **Escape removes the `over` view** (one rung: Escape with the over view showing removes it and stops there; focus
   returns to the content). Proof: a test through the real keymap (B6).
5. **Motion** (styles › 7.1): to or from `off` a cut; into or out of `over` a fade (`--msui-motion-base`); `beside` ↔
   `replace` a slide; reduced motion a fade at most; only the placed view moves. Proof: tests of the classes or
   animations under both media settings; the story.
6. **`PaneLinks`** (`pane-map.ts`, DOM-free: `link`, `unlink`, `linked`), the link mark on a linked pane's header, Link
   and Unlink in the pane menu (`ShellLabels`). **`placementItem(shell, ref, labels)`** and **`paneToggle(shell,
   ref)`**: toolbar items as D4 says (they are items, not drawn by you; CHROME's line draws them later). Proof: tests.
7. **The view menu's `stage-*` rows folded into Move to**: the placements appear in Move to (and `view.place`), the
   separate `stage-right`/`stage-below`/`stage-above`/`stage-top` rows gone; the `top` home's row stays only until
   BANDS (say so in a comment citing D10). Proof: the menu's tests; the fixes item.
8. **A `Placements` story** under `shell/_stories/` playing each case of the mock's (replace, beside on each side, over,
   a refusal, Escape) on the built parts, with its controls through the real keymap; each case of the mock's twin
   ported to a test of the built parts (name the mapping in your report; the mock stays, CARRIED deletes it).
9. **The spec**: shell §2.1 (placements, the `over` home, refusals, `PaneLinks`, the items), §2's API table, §6 labels.

**How**: no app word in `packages/ui`; every module under 800 lines (`shell-model.ts` gains at most delegation
lines); headers on new and modified files (year range to 2026, `@author David Sehnal <david.sehnal@gmail.com>`).
Struct\* stays `beside` and unchanged.

**Where**: a worktree on `ui/placements` (`.claude/worktrees/ui-placements`). Touches `packages/ui/src/shell/` only.
Hot files never staged: `pnpm-lock.yaml`, every `package.json`, `scripts/workspace/inventory.json`, `.v6/changelogs/`,
`.scaffolds/ui/`. Write only in your worktree and your own temporary space. Never touch the network. Never use `git
stash`.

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

**Commit as you go**: each item committed before the next (`git commit -- <paths>`), messages `@molstar/ui shell: …`,
ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 400 words): commits; each item with its proof and how its test failed on the parent; the API added;
each check with its exit code and test count; the shell view's size (and the stage view's if `size` has it); export
entries needed; the mock-twin mapping; the changelog text.
