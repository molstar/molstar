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
