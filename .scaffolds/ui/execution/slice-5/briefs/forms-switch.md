# Lane FORMS-SWITCH: a group switched by its boolean, drawn as one switch row

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/forms-switch`. Beside you: MENUS
(`ui/menus`: `packages/ui/src/components/toolbar/`, `components/context-menu/`) and VIDEO (`ui/video`:
`packages/extensions/video-export/`); you never edit their files.

**Why**: the authors (`gaps.md`, The authors' morning feedback: "the lighting and effects settings is way too verbose
now… even the enabled version shows too much"; decided: "explicit hint"). Fog and bloom draw as one row (a switch and a
sliders button) because graphics declares them on/off `PD.MappedStatic`; illumination is a `PD.Group` with an `enabled`
boolean, so every form lays out its fourteen rows flat, and Struct\*'s Settings repeats "Turn on Illumination to change
this." under each while it is off. The values keep their shape (a saved look, a session, a snapshot load as before):
the shape of the form changes, not of the props.

**Read first**: core's `util/param-definition.ts` (`Info`, `Base`, `isEssential`) and its spec if any; ui's
`components/params/params-rows.tsx` (the on/off mapped param's row, §497 on), `params-form.tsx`, `params-folds.tsx`,
`forms/params-form.ts` (`paramSections`); graphics' `canvas3d/passes/params.ts` (`IlluminationParams`, its shadow);
Struct\*'s viewer spec › Settings › What the canvas draws, `views/looks/canvas-drawn.ts`, `features/canvas/look-params.ts`
and `look.ts` (how the Lighting and effects section is made from the engine's params).

**Items**, each with a test that fails on its parent:

1. **The hint** (core): an optional info field on `PD.Group` naming its boolean switch, `switchedBy: '<key>'` (the key
   of a `PD.Boolean` among the group's params; a key naming anything else is a programming error, thrown where the
   group is made or reported by a test helper, your call, said in the report). Additive: no existing caller changes.
   Documented where `PD.Info`'s fields are.
2. **The form** (ui): a group with `switchedBy` draws as the on/off shape: the group's label and its switch on one row
   (the switch writes the boolean), its other params behind the sliders button (the rows the on/off mapped param opens,
   essentials first, the rest under Advanced, as `paramSections` lays them), the button absent and the rows not drawn
   while off. Keys, names and focus as the on/off mapped row's (its tests are the model: the switch's name holds the
   label; the button's `aria-expanded`). Nested: a switched group inside an opened one draws the same way. The params
   spec (or `forms/` spec) says the rule.
3. **Graphics**: `IlluminationParams` as a switched group (`switchedBy: 'enabled'`), its shadow likewise if it is a
   group with its own boolean (if the shadow's switch is a flat `shadowEnable` beside its two rows, make it a nested
   group only if the props keep their shape; else report and leave it flat); the few rows a person tunes first
   `isEssential` (Steps, Bounces, Denoise; your read of the descriptions, named in the report), the rest under
   Advanced. Graphics' own tests green; the classic UI (`packages/plugin/ui`) ignores the hint (check it still draws).
4. **Struct\*'s Lighting and effects**: Illumination is one row like Fog (its switch, its sliders), not a heading and
   fourteen rows; the "Turn on Illumination to change this." reasons go (`disableWhileOff`: its rows are behind the
   switch); a device that cannot draw illumination disables the switch row with the device's reason, as now for the
   section. Search Struct\*'s settings, canvas card and their tests for every place illumination's rows are named and
   say what changes in each. The look's value and `canvas.set`'s patches unchanged.
5. **The browser case**: none needed (no layout behaviour); a story in ui's params stories shows a switched group, off
   and on.

**How**: no app word in `packages/ui` (no Struct\* concept, kind, default or word: the test of a name is a third app
with another domain); a look correction takes the narrowest token; every class defined (styles § 9); a part that
removes the focused element says where the focus goes and its test reads `document.activeElement` after a keyboard
press (dom § 7): the switch turned off while the focus is inside the opened rows; a change to what an app draws lists
every composition site (a search, in Struct\*, Seq\* and the extensions) and what changes there; a file grown past 800
lines is a question in the report; headers on new and modified files (the Mol\* header, the year range ending 2026,
`@author David Sehnal <david.sehnal@gmail.com>` added after the existing authors). Core's and graphics' edits are
additive; a public API change beyond the hint is a question, not a change.

A size budget is never met by loading late a control's name, the focus's place or what a key does.

**Where**: a worktree on `ui/forms-switch` (`.claude/worktrees/ui-forms-switch`). Touches `packages/core/src/util/`,
`packages/graphics/src/canvas3d/passes/params.ts`, `packages/ui/src/components/params/`, `packages/ui/src/forms/`,
Struct\*'s `features/canvas/` and `views/looks/` (illumination only). Hot files never staged: `pnpm-lock.yaml`, every
`package.json` (name the export entries you need in the report), `scripts/workspace/inventory.json`,
`.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder `scratchpad/forms-switch-lane/`, never another's. Write
only in your worktree. Never touch the network. Never start Storybook, a dev server or any server. Never use `git
stash`. Never merge another branch into yours. Code, comments, tests and specs never cite the scaffold (no `.scaffolds/`
path, no design file or item names, no lane or slice names).

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count; `npx tsc
-b --force` once at the start; every perf or size row past its baseline named in the report:

```sh
pnpm test:unit packages/core packages/graphics packages/ui packages/struct packages/plugin apps/struct-viewer packages/seq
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

**Commit as you go**: one commit an item (`git commit -- <paths>`), messages `@molstar/ui: …` (`@molstar/core: …`,
`@molstar/graphics: …`, `Struct*: …` for those packages' commits), the trailer `Co-Authored-By: Claude Opus 5.5
<noreply@anthropic.com>` in its own paragraph at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 450 words): commits; each item with its proof and how its test failed on the parent; the hint's
final name and where it is documented; the rows marked essential; each check with its exit code and test count; every
size and perf row; every composition site of the changed form row and what changes there; export entries needed; the
changelog text (`CHANGELOG.md`'s and the v6 entry's, for the orchestrator).
