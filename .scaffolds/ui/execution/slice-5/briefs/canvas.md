# Lane CANVAS: Struct*'s background, transparency, composed effects, effect order and kept theme

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/canvas`. Beside you: STAGE (`ui/stage`: ui's `stage/`, `shell/rail-view.tsx`, Struct\*'s `views/looks/scale-bar-box.ts` and its callers) and CROP (`ui/crop`: Struct\*'s `features/export/`, `views/export/`, the video export's `struct/run.ts`); you never
edit their files.

**Why**: the authors (`gaps.md`, The authors' morning feedback, each decided; reproduced by the orchestrator in the
preview where it says so).

**Read first**: Struct\*'s plugin spec › Canvas (Look and device, The shown background) and viewer spec › Settings
(What the canvas draws, Storage), `features/canvas/index.ts`, `model.ts`, `view-props.ts`, `look.ts`,
`look-params.ts`, the commands runner's origin (`commands/runner.ts`), `dom-canvas-host.ts`, `spec.ts`,
`views/looks/`, `views/settings/`, the app's `theme.ts` and `compose.ts`; ui's `components/reorder/`.

**Items**, each with a test that fails on its parent:

1. **The background reaches the canvas** (reproduced): `canvas.set` marks a person's background by `options?.origin
   === 'person'` (`features/canvas/index.ts` ~130), but a run without an origin is a person's (`runner.ts`:
   `options.origin ?? 'person'`), so Settings' edit is not marked and the theme's shown background
   (`look.behavior.background-follows-ui`, on in the viewer) stays drawn over the look's. Read the run's resolved
   origin (the same rule the runner applies), never the raw option. Test through Settings' row (the look's
   transaction), not only the command.
2. **Transparent shows checkers** (reproduced: the canvas clears to transparent, the stage paints the same color behind
   it, the device's checkered background off): while the look's background is transparent, the canvas draws the
   checkers (the device's `checkeredTransparentBackground` taken as on while transparent, or the look's rule, your
   call, said in the spec), so the person sees transparency; an image export with a transparent background unchanged
   (no checkers in the file).
3. **`StructViewerSpec.canvas`**: `{ effects?, passes? }` (the canvas's effects and its context's optional passes,
   `EffectList`/iterable and `PassRegistry`/set as `dom-canvas-host.ts` takes them), the full sets by default; the page
   host reads them from the spec (its own options removed or kept as the spec's carrier, no two ways to say it); the
   viewer spec's table row; a test that a spec leaving out an effect hides its Settings row (What the canvas draws).
4. **The effect order as a reorder list**: one row (Effect order) opening a list of the chain's effects (ui's
   `reorder`: drag and keys), its order written to the engine's priorities as the sliders do now (the look's
   `effectOrder`, one undo step a move); its names as now (`EffectNames`); keys and focus per ui's reorder spec. The
   sliders go.
5. **Storage lists the kept theme, with Forget**: the app tells the viewer what its page keeps (an option on the
   viewer or the host: the kept items, each a name, a value and a forget), Storage lists them beside the plugin's
   (the theme: "Theme · Dark", Forget clears `localStorage`'s key and the viewer returns to the spec's theme); "This
   viewer keeps nothing between visits." only when nothing is kept anywhere; an embedded viewer that keeps nothing
   lists nothing. Test in the app's tests and the viewer's.

**How**: no app word in `packages/ui` (no Struct\* or Seq\* concept, kind, default or word: the test of a name is a
third app with another domain); a look correction takes the narrowest token; every class defined (styles § 9); a part
that removes the focused element says where the focus goes and its test reads `document.activeElement` after a keyboard
press (dom § 7); a change to what an app draws lists every composition site (a search, in Struct\*, Seq\* and the
extensions) and what changes there, the app's tests on the real part; a file grown past 800 lines is a question in the
report; headers on new and modified files (the Mol\* header, the year range ending 2026, `@author David Sehnal
<david.sehnal@gmail.com>` added after the existing authors); every rule in its package's `_spec` in the same commit. A
public API change beyond the brief is a question, not a change (ui, Struct\* and Seq\* are unreleased: no shims, no
breaking entries). A size budget is never met by loading late a control's name, the focus's place or what a key does.

**Where**: a worktree on `ui/canvas` (`.claude/worktrees/ui-canvas`). Touches Struct\*'s `packages/struct/plugin/src/features/canvas/`, `packages/struct/viewer/src/` (`spec.ts`, `dom-canvas-host.ts`,
`views/looks/` but `scale-bar-box.ts`, `views/settings/`), `apps/struct-viewer/src/`, their specs and tests; ui's
`components/reorder/` only if the list needs a prop (its test and story with it). Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need in the report),
`scripts/workspace/inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder
`scratchpad/canvas-lane/`, never another's. Write only in your worktree. Never touch the network. Never start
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

**Commit as you go**: one commit an item (`git commit -- <paths>`), messages ``Struct*: …` (`@molstar/ui: …` for ui) …`, the trailer
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` in its own paragraph at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 450 words): commits; each item with its proof and how its test failed on the parent; each check with
its exit code and test count; every size and perf row; every composition site of a changed part and what changes there;
export entries needed; the changelog text.
