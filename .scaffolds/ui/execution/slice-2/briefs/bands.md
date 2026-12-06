# Lane BANDS: a part laid along an edge of the content

**Model**: strong (a placement, its fit and its fold, across the shell and the stage). **Base**: `ui/scaffold` at the
orchestrator's head, with PLACEMENTS and CHROME merged (`git reset --hard ui/scaffold` first; `git log --oneline -1`
shows this brief's commit or later; stop otherwise). Branch `ui/bands`. Alone in its stage: no other lane beside you.

**Why**: a strip of data that reads with the content (a track over a scene, a ruler, a colour bar, a timeline) is one
concept at every edge and for every app, in place of the region's `top` home and its `TopMode` (shell D10). Folded, it
takes no room and waits in a corner stack.

**Read first**: `.scaffolds/ui/design/shell.md` D10 (all), D4 (placements, refusals), D6 (`CornerStack`,
`relayHover`), Defaults (Bands), Configuration (`band.mode`, `band.maxShare`), Consequences (Struct\*'s sequence band);
`.scaffolds/ui/design/docking.md` (the `band` `DockTarget`, the compass's outer guide, its pictogram and label);
`packages/ui/src/shell/_spec/README.md` §2, §2.1 (placements, the `top` home), §3.3 (`setFitter`), §3.9, §3.10;
`packages/ui/src/stage/_spec/README.md` §2 (the band slot, corner stacks, the relay); the code: `placements.ts`,
`region-view.tsx`, `view-split.ts`, `free-rect.ts`, `move-to.ts`, `dock-targets.ts`, `dock-overlay.ts`,
`stage/stage.tsx`, `stage/corner-stack.tsx`, `stage/hover-label.tsx` (`relayHover`). The mock as the behaviour to match
(never imported): `packages/ui/src/_stories/design/mocks/bands/` and its twin `_test/bands.test.tsx`.

**Items**, a commit at each; each new test shown failing on its parent:

1. **The `band` placement**: `place(ref, 'band', edge)` (`top` | `bottom` | `left` | `right`); `placements.edges`
   (default `top`, `bottom`), others refused with the view's reason; bands at one edge stack in their `order`, the
   first nearest the edge; a moved band goes last at its new edge. Saved with the layout (edge, mode, kept size,
   folded). Proof: headless tests per edge, the refusal, the order, save and restore.
2. **Over or pushing** (`band.mode`, the view's default `over`, the person's in its menu): `over` lies on the content,
   its backdrop the content's colour fading over `--msui-stage-band-fade`, the faded part taking no pointer, and the
   free rectangle inset by its extent; `push` a region pane at that edge (a split, its hairline). Stacking: pushing
   bands nearer the edge than bands over; top and bottom the full width, left and right the height between them.
   Proof: headless `free` and `contentRect` per mode; jsdom boxes and `pointer-events`.
3. **The fit**: the band takes its content's extent (`setFitter`), at most `band.maxShare` (0.4) of the main area, the
   rest scrolling; a drag on its inner edge sets a kept size (24 px up to the cap), a double-click fits again. Proof:
   tests of the cap, the kept size, the double-click; a layout write per drag frame at most.
4. **Little chrome**: no frame header; its title, menu (Fold, Over or Push, Move to another edge, Nearer the edge,
   Hide: Put back returns it) and fold on hover or focus at its end and on a right-click; keyboard reachable. Proof:
   tests through the real keymap (B6).
5. **Folded, no room**: the content gets the room back, `free` not inset; a 24 px icon button (its `icon`, title as
   tip, menu on a right-click) in one `CornerStack` (`band.foldTo`, default the stage's top right) over every band and
   its fade, the app's own parts after the folded bands. Proof: tests; never gone (a folded band always has its button).
6. **Hover from a band**: `relayHover` from each band to the stage's hover label. Proof: a test.
7. **By drag and Move to**: the compass's outer guide at each edge a band (`DockTarget { kind: 'band'; edge }`, its
   pictogram and label, greyed where refused); Move to's rows for the band edges. Proof: drag tests on the targets;
   `test:perf`'s dock frame still 0 B warm.
8. **`top` and `TopMode` removed**: the region's `top` home, `ViewPlacement`'s and `ViewHome`'s `top`, `TopMode`, the
   `stage-top` row and their labels, with no shim (never released). Where Struct\*'s viewer uses them (its sequence
   view, `home: 'top'`), the smallest change that keeps it working as a band at the top, `over`; its look tests green
   (a pixel diff is reported, not silenced). Struct\*'s own `bands.ts` stays for STRUCT. Proof: `grep` shows no `top`
   home or `TopMode` left in `packages/ui`; Struct\*'s tests.
9. **A `Bands` story** under `shell/_stories/` playing each case of the bands mock on the built parts, controls through
   the real keymap; each case of the mock's twin ported to a test of the built parts (name the mapping); then delete
   `mocks/bands/` (its stories and twin).
10. **The spec**: shell §2.1 (bands, `top` gone), §2's API table, §3.3, §3.10 (the band's target), §6 labels; stage §2
    (the band's layer and fade).

**How**: no app word in `packages/ui`; every module under 800 lines (`shell-model.ts` is at 798: delegation only, or
move a delegation out first); headers on new and modified files (year range to 2026, `@author David Sehnal
<david.sehnal@gmail.com>`). Struct\* stays `beside`.

**Where**: a worktree on `ui/bands` (`.claude/worktrees/ui-bands`). Touches `packages/ui/src/shell/`,
`packages/ui/src/stage/`, the bands mock, and Struct\*'s viewer only where item 8 says. Hot files never staged:
`pnpm-lock.yaml`, every `package.json`, `scripts/workspace/inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`. Write
only in your worktree and your own temporary space. Never touch the network. Never use `git stash`.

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

**Commit as you go**: each item committed before the next (`git commit -- <paths>`), messages `@molstar/ui shell: …`
or `@molstar/ui stage: …`, ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 400 words): commits; each item with its proof and how its test failed on the parent; the API added
and removed; each check with its exit code and test count; the shell view's size; export entries needed; the
mock-twin mapping; Struct\*'s change and any pixel diff; the changelog text.
