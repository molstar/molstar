# Lane STAGE: no lift over the scale bar; the rail's hide button

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/stage`. Beside you: CANVAS (`ui/canvas`: Struct\*'s canvas feature, `spec.ts`, `views/looks/` but `scale-bar-box.ts`, `views/settings/`, the app) and CROP (`ui/crop`: Struct\*'s export, the video's `struct/run.ts`); you never
edit their files.

**Why**: the authors (`gaps.md`, The authors' morning feedback: "the whole toolbar moves oddly with extra stuff";
decided: "the toolbar stays at the bottom right; covering the scale bar sometimes is fine… no lift for toasts").
ui's stage lifts the whole bottom row (`bottomLift`) when any part would cover an overlay box the app names (Struct\*'s
scale bar), so the corner's toolbar jumps when a selection bar or a toast appears. And the rail's hide button draws
`eye-off`, the icon of a thing's visibility everywhere else.

**Read first**: ui's stage spec (§2: the slots, Overlay boxes, `reserve`), `stage/stage-model.ts`, `stage/stage.tsx`,
`stage/_test/overlay-boxes.test.tsx`; Struct\*'s viewer spec › Stage (the bottom row, The scale bar),
`views/looks/scale-bar-box.ts` and its callers; ui's shell spec (the rail), `shell/rail-view.tsx`.

**Items**, each with a test that fails on its parent (or, for a removal, the tests that go and what pins the rest):

1. **No lift**: the bottom row (the status, its notices, the row's slots, the corner's toolbar) stays at the bottom at
   every width; `setOverlayBox`, `overlayBoxes`, `bottomLift` and `--msui-stage-clear-lift` go (no other use: search
   the workspace), with their tests and spec section; `reserve` stays (the bottom centre's width kept clear for the
   status). Struct\*'s `followScaleBar`/`scale-bar-box.ts` caller goes in the same change, its spec paragraph saying the
   scale bar may be covered at a narrow stage (the authors' words: "covering the scale bar sometimes is fine"). A test
   that the corner's toolbar keeps its place while a row slot and a notice show and hide.
2. **The rail's hide button**: a panel icon by the rail's side (Lucide `panel-right-close` where the rail is on the
   right, `panel-left-close` on the left: read the side the shell lays it out on), its name as now; the shell spec
   says it. (The authors were not asked for the icon itself: the report names it so they can see it.)

**How**: no app word in `packages/ui` (no Struct\* or Seq\* concept, kind, default or word: the test of a name is a
third app with another domain); a look correction takes the narrowest token; every class defined (styles § 9); a part
that removes the focused element says where the focus goes and its test reads `document.activeElement` after a keyboard
press (dom § 7); a change to what an app draws lists every composition site (a search, in Struct\*, Seq\* and the
extensions) and what changes there, the app's tests on the real part; a file grown past 800 lines is a question in the
report; headers on new and modified files (the Mol\* header, the year range ending 2026, `@author David Sehnal
<david.sehnal@gmail.com>` added after the existing authors); every rule in its package's `_spec` in the same commit. A
public API change beyond the brief is a question, not a change (ui, Struct\* and Seq\* are unreleased: no shims, no
breaking entries). A size budget is never met by loading late a control's name, the focus's place or what a key does.

**Where**: a worktree on `ui/stage` (`.claude/worktrees/ui-stage`). Touches `packages/ui/src/stage/`, `packages/ui/src/shell/rail-view.tsx` (and the shell's spec), Struct\*'s
`views/looks/scale-bar-box.ts` and the place that calls it (its spec paragraph and tests). Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need in the report),
`scripts/workspace/inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder
`scratchpad/stage-lane/`, never another's. Write only in your worktree. Never touch the network. Never start
Storybook, a dev server or any server. Never use `git stash`. Never merge another branch into yours. Code, comments,
tests and specs never cite the scaffold (no `.scaffolds/` path, no design file or item names, no lane or slice names).

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count; `npx tsc
-b --force` once at the start; every perf or size row past its baseline named in the report:

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq packages/extensions
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
pnpm -C packages/ui styles:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
node scripts/workspace/check.mjs
pnpm -C packages/ui test:perf
pnpm -C packages/ui size
pnpm -C packages/struct/plugin size
```

(`pnpm -C packages/struct/plugin size`'s `engine, default` row fails on the base, 1402.1 against 1393: report it, it is
not yours.)

**Commit as you go**: one commit an item (`git commit -- <paths>`), messages ``@molstar/ui: …` (`Struct*: …` for Struct\*) …`, the trailer
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` in its own paragraph at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 450 words): commits; each item with its proof and how its test failed on the parent; each check with
its exit code and test count; every size and perf row; every composition site of a changed part and what changes there;
export entries needed; the changelog text.
