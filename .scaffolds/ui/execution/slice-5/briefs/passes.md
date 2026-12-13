# Lane PASSES: Struct\*'s canvas settings and graphics' render passes

## Part 1, the inventory (read-only, beside stage 1)

**Model**: strong. Read only: no edit, no commit, no worktree of your own; read `ui/scaffold` at the orchestrator's
head. Never touch the network; never start a server.

**Why**: origin/master brought graphics' modular render passes (`fa0d09748`), the HDR and linear colour chain, glow
light, the effects a canvas lists and their order, the screen-effects extension and shader backgrounds. Struct\*'s Canvas
settings took some of them in the merge; the rest is unknown.

**Read first**: `.v6/changelogs/modular-render-passes.md`, `hdr-chain.md`, `shader-backgrounds.md`; graphics'
`canvas3d/effects/` and `canvas3d/passes/` (`pass-set`, `supported-props`'s `getUnsupportedReasons`); the classic UI's
`packages/plugin/ui/src/viewport/canvas-features.tsx` (`limitCanvasSettings`) and `simple-settings.tsx`; Struct\*'s
`packages/struct/plugin/src/features/canvas/` (`look-params.ts`, `look.ts`, `view-props.ts`, `device.ts`), its
viewer's `views/looks/canvas-card*.ts(x)` and `views/settings/`; the viewer spec's Looks › Canvas settings; Struct\*'s
TODO (the effect order in the look).

**Report** (under 900 words): one table, a row per user-facing graphics setting or capability (each effect the default
registry lists and the extensions' effects, their order `postprocessing.priority`, glow light, bloom's reach, knee and
strength, tone mapping and its white, the colour space, the display range, shader backgrounds and their presets'
params, the optional passes illumination, multi-sampling, the volumes' resolution, the device's unsupported reasons):
the classic UI shows it (yes, where) / Struct\* shows it (yes, where; missing; hidden where not composed; disabled with
its reason) / what Struct\* would need (a row on an existing shared part, a new part, a look param, nothing). Then: what
the look carries that a session or snapshot saves; the composition sites; the risks (sizes, a look change). Facts with
file paths; mark a guess as one.

## Part 2, the build

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/passes`. Beside you: NAMES (`ui/names`:
Struct\*'s accessible names and accessibility test), GRAMMAR (`ui/grammar`: the lists), ADOPT later (`ui/adopt`: the
scene view, the inspector's quick section, the views' marks); you never edit their files.

**Why**: Part 1's inventory (`fa0d09748`'s render passes merged): Struct\*'s page canvas composes no effects and no
optional passes (`dom-canvas-host.ts`: `Canvas3DContext.create(…, {})`, `Canvas3D.create(context)` with no `effects`),
so since the merge the viewer draws no occlusion, shadow, outline, bloom, glow light, depth of field, tone mapping,
antialiasing, sharpening, illumination, multi-sampling or clip ghost; its look keeps the values, never drawn. Its
headless host composes the defaults (`DefaultCanvasEffects`, `DefaultPasses`), so its images differ from its page.

**Read first**: Part 1 above; the inventory's facts in this brief; `packages/plugin/headless/src/screenshot.ts`
(how the defaults are passed); `packages/plugin/ui/src/viewport/canvas-features.tsx` (`limitCanvasSettings`: hidden
where not composed, disabled with the device's reason); `@molstar/ui`'s `ParamsFormModel.disable(path, reason)` and
`isHidden` (`forms/params-form.ts`); Struct\*'s viewer spec, Looks › Canvas settings and Canvas host; its plugin spec
(the look); `packages/struct/TODO.md` (the effect order in the look).

**Items**, each with a test that fails on its parent (say which pins what stands); an item marked "check" is fixed if
real, else reported with how you looked:

1. **The page canvas draws what the viewer drew before the merge**: the DOM host composes the built-in effects and
   passes (`DefaultCanvasEffects`, `DefaultPasses`), as its headless host does, where the composition belongs (the
   viewer's host options, so an app may pass fewer; the struct-viewer app takes the defaults); a test on the host's
   canvas listing them and drawing a look's occlusion and outline; the plugin's and the app's sizes before and after
   named (the default effects' code lands on the bundle that composes them).
2. **Check: an engine-side write turning the look's effects off**: with nothing listed, `EffectList.apply` keeps an
   "on" value aside and the props read off, and the look follows the engine's settings events
   (`features/canvas/index.ts`, `lookOf(engine.canvas3d.props)`): a snapshot step or a reset may have written the look
   off. Reproduce on the parent with nothing listed; with item 1 it should not arise: a test that a snapshot step keeps
   the look's effects; fix what remains.
3. **What the canvas draws, shown so**: Struct\*'s Canvas settings hide a pass's rows where the canvas does not compose
   it (illumination, multi-sampling, the volumes' resolution) and disable a row the device cannot draw with its reason
   (`getUnsupportedReasons` over the canvas's own effects and passes, never the engine's lists, which stay empty after
   `attachCanvas3d`), on `ParamsFormModel.disable` and `isHidden`; tests per row on the testing canvas.
4. **The effect order in the look**: `postprocessing.priority` carried in the canvas look (a map by effect id over the
   effects the canvas lists), older looks read with today's order, `canvas.set` accepting it; the settings' order rows
   as the classic UI groups them, on the shared parts; Struct\*'s TODO line closed.
5. **The display range's status**: the device's display range row says what is in effect where the browser falls back
   (as the classic UI's status), a small description; check first that the row is drawn.

Out of this lane (asked of the authors): the screen-effects extension's effects and shader backgrounds in Struct\*
(new look parts and app dependencies).

**How**: no app word in `packages/ui` (no Struct\* or Seq\* concept, kind, default or word: the test of a name is a
third app with another domain); a look correction takes the narrowest token; every class defined (styles § 9); a part
that removes the focused element says where the focus goes and its test reads `document.activeElement` after a keyboard
press (dom § 7); a change to what an app draws lists every composition site (a search, in Struct\* and Seq\*) and what
changes there, the app's tests on the real part; a file grown past 800 lines is a question in the report; headers on
new and modified files (the Mol\* header, the year range ending 2026, `@author David Sehnal <david.sehnal@gmail.com>`
added after the existing authors).

A real-layout item names its browser case (`pnpm -C packages/ui test:browser`, Chromium, by hand: run it and give its numbers). A size budget is never met by loading late a control's name, the focus's place or what a key does.

**Where**: a worktree on `ui/passes` (`.claude/worktrees/ui-passes`). Touches `packages/struct/viewer/src/` (`dom-canvas-host.ts`, `views/looks/`, `views/settings/`), `packages/struct/plugin/src/features/canvas/`, their specs, tests and stories; `apps/struct-viewer/` only to read; `packages/ui` and `packages/graphics` only to read. Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need in the report), `scripts/workspace/inventory.json`,
`.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder `scratchpad/passes-lane/`, never another's. Write only in
your worktree. Never touch the network. Never start Storybook, a dev server or any server. Never use `git stash`. Never merge another branch into yours. Code, comments,
tests and specs never cite the scaffold (no `.scaffolds/` path, no design file or item names like "C2", no lane or
slice names).

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count; `npx tsc
-b --force` once at the start; every perf or size row past its baseline named in the report:

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
pnpm -C packages/ui styles:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
node scripts/workspace/check.mjs
pnpm -C packages/ui test:perf
pnpm -C packages/ui size
```

**Commit as you go**: one commit an item (`git commit -- <paths>`), messages `@molstar/ui: …`, the trailer
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` in its own paragraph at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 450 words): commits; each item with its proof and how its test failed on the parent (or that
it pins what stands); each check with its exit code and test count; every size and perf row; every composition site of a
changed part and what changes there; export entries needed; the changelog text.
