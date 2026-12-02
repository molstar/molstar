# Lane CANVAS: the look, the camera, one image path, the export model, tiling

**Model**: strong (an engine change in the image pass). **Base**: `struct-viewer` (`git reset --hard struct-viewer`
first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop otherwise). Branch
`struct/canvas`. Beside you: HOVER, DATA.

**Why**: stage B, wave 4 ([plan](../plan.md)); [canvas.md](../../../design/canvas.md) (headless). Rows F-CANVAS-\*
(headless), F-EXPORT-1…12, plugin part; the gate's headless image of 1CBS, tiled equal to untiled within one level a
channel ([slicing.md](../../foundations/slicing.md), slice-1 Gate).

**Read first**: canvas.md (The look and the device, The look's items, The camera, The image path, The export model,
Headless and the graphics context, Performance, Consequences); [plugin-context.md](../../../design/plugin-context.md)
(Views; Lifetime: attach after load, ENGINE's); [commands.md](../../../design/commands.md) (a dry run: `export.image`
with `dryRun`); the code mocks `code/api/canvas.ts`, `code/examples/canvas.ts`.

**Items**, a commit at each:

1. **Look vs device**: the view's look in the session, device settings as preferences. Proof: tests.
2. **The camera** and its history (`camera.back`, 20 entries), keyed by view; every camera move a command makes passes
   `config.camera.transition.easing` (`cubic-in-out`), never the engine's linear default (ux-principles.md, Motion).
   Proof: tests, including "a camera move eases in and out by default".
3. **One image path** for screenshots, previews, video frames and headless images (`StructView.image`). Proof: tests.
4. **The export model**: resolution to `config.export.image.maxPixels`, crop, print size, viewport state;
   `export.image` with `dryRun` returning its `ExportPlan`. Proof: tests; a probe on the dry run's type.
5. **Tiling in the engine's image pass**: sub-frusta and overlap; the render target capped at 4,096. Proof: tests in
   `packages/graphics`; "tiled equals untiled within one level a channel" on 1CBS (native GL, medium).
6. **Performance**: an 8K PNG of 4V6X within its bound; a tiled 8,192² under `maxPixels`' estimate (heavy, native GL).
   Proof: the plan's Measurements command.
7. **Spec sections** and the `.v6/changelogs/plugin-tiled-image.md` text. Proof: the sections; the text in the report.

**How**: host neutral (the canvas and clock are ports; the animation loop stays the engine's until slice-3); every
engine consumer of the image pass checked (a breaking line where a signature changes); every number a configuration
item.

**Where**: a worktree on `struct/canvas`. Touches `src/features/{canvas,camera,export}/`, `packages/graphics/**` and
`packages/plugin/**` (the image pass only). Hot files never touched. An engine change past tiling stops the lane. Never
touch the network.

**Checks**: `pnpm test:unit packages/struct/plugin packages/graphics packages/plugin`; `pnpm test:native -- medium`;
`pnpm test:native -- heavy packages/struct/plugin/src/features/export`; `npx tsc -b`; `pnpm lint`; `pnpm format:check`;
`node packages/struct/_measure/sizes.mjs`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused.

**Report** (under 500 words): commits; each item with its proof; checks (native GL available or not); the images' paths
in your temporary space; numbers; consumers changed; changelog and breaking lines; drift and followups.
