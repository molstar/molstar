# Canvas: the look is the session's, the device is the person's; one image path

## Intent

A person sets up how the scene looks (background, lighting, outline, fog), moves the camera, plays an animation and
exports a picture at any size; a host does the same headless in Node. This draft says, per view
([plugin-context.md](plugin-context.md), Views: views keyed by id, one in v6), what of the canvas is the document
(saved and undone), what is the device's (a preference), how the camera behaves, what an animation is, and the one
path every image takes (a screenshot, a preview, a video frame, a headless render).

The plugin's part: the canvas and camera models per view, the animation model, the image pipeline and its commands.
The viewer's: the canvas settings card, the toolbar, the Export tab's image section (views.md), the animation card.

## Precedents

- **The Mol\* plugin engine's Canvas3D and its props** (renderer, trackball, post-processing, marking, illumination,
  multi-sample, camera with clipping and fog): taken whole, as the renderer behind a view. Not taken: one props object
  mixing the picture (background, outline) with the device (pixel scale, backend), saved whole in a state.
- **The engine's image pass** (an offscreen render at a size, read back once): taken as the single image step. Not
  taken: a screenshot helper owning its own size, crop and preview state beside the canvas.
- **The engine's animation registry** (camera spin, camera rock, assembly unwind, explode units, spin structure,
  model index, state snapshots, state interpolation, particles, time): taken as providers with params. Not taken: the
  animation loop owning time.
- **Image tiling in offline renderers** (render a large frame as sub-frusta and stitch, with an overlap for
  screen-space effects): taken past the device's render-target limit.

## Decision

### The look and the device

Every canvas setting is one or the other; the canvas settings card shows both, marked.

| Look (the document: `scene.canvas[viewId]`, committed, undone, saved) | Device (a preference: `plugin.models.settings`, never saved in a session, never undone) |
|---|---|
| background (color, transparent, a style from the registry: gradient, image, skybox) | pixel scale, resolution mode, pick scale |
| lighting: ambient, key light, the light's direction | graphics backend (auto, WebGPU, WebGL 2, WebGL 1), power preference |
| effects: occlusion, shadow, outline, fog, depth of field, bloom | antialiasing method, sample count of progressive effects |
| illumination on or off, its look (bounces, sky) | illumination's iteration budget per frame |
| marking (highlight, select colors and strengths, dimming) | frame-rate cap, rendering while hidden |
| clipping (near, far, the scene's radius factor) | XR on the toolbar (auto, always, never) |
| projection and field of view | camera controls' speeds and inversions; stereo (the viewer's hardware) |

- **Marking in 3D**: the engine has one highlight mark and one select mark, each with one color; the plugin's
  highlight channels (interaction.md) share the highlight mark in 3D in v6 (priority picks what it shows), and their own
  colors apply on 2D surfaces (the scene panel, the sequence band). The marking colors here are the 3D marks' colors.
- **Why this split**: a session opened elsewhere looks the same (the look travels) and runs as well as that machine
  allows (the device stays). The rule for a new setting: does it change the picture another person sees? Then it is
  the look.
- **Edits to the look** are commands (`canvas.set`, one command over the look's sections) with the `commit` effect,
  a slider coalesced to one step at release; edits to the device are `settings.set`, preferences, no step
  (commands.md, effects).
- **Per view**: the look is keyed by view id (`'main'` in v6); a second view (v6.x) starts with a copy of the first's
  look. The device settings are the plugin's (one per page's graphics context).
- **v5 sessions**: the engine's canvas props are split by this table on translation; device props are dropped with
  one info line (session.md, the v5 translator).
- **The engine's own writes are the look's**: a snapshot step's canvas, a MolViewSpec runtime's reset set the view's
  props through the engine; the look model follows them (their look items), so it stays the one owner. Why: what the
  model missed its next draw undoes (a MolViewSpec's white background drawn black after a look edit).
- **Quality**: representation quality is the scene's look (Component options, themes.md, F-LOOK-1), saved with the
  session; the device's lever on the cost is Pixel scale. A setting that is truly both is split into a look value and a
  device cap (Self-check).

### The look's items

`canvas.set { view, look }` takes the look by section. Each item is the engine's param of the same meaning (Canvas3D's
props), drawn by the one form from its definition, so a new engine param needs a row in the table test, not a new UI.
The card's quick rows are the items in bold; the rest is each section's form.

| Section | Items (the engine's params; the engine's defaults) |
|---|---|
| Background | **color** (`renderer.backgroundColor`), **transparent** (`transparentBackground`), style (`postprocessing.background.variant`: off, horizontal gradient, radial gradient, image, skybox; extensions' styles, F-EXT-BG-1, each with its params) |
| Lighting | **light direction** (`renderer.light`: inclination 150°, azimuth 320°, its color and intensity 0.6; a list, the first drawn as a direction control), ambient color and **intensity** (0.4), exposure |
| Occlusion | **on** (`postprocessing.occlusion`), samples, multi-scale, radius, bias, blur kernel and depth bias, resolution scale, color, transparent threshold |
| Shadow | **on**, steps, maximum distance, tolerance |
| Outline | **on**, scale, threshold, color, include transparent |
| Depth of field | **on**, blur size and spread, in-focus distance, center, mode |
| Bloom | **on**, strength, radius, threshold, mode, transparency |
| Fog | **on** (`cameraFog`, its intensity), with far clipping |
| Illumination | **on** (`illumination.enabled`), denoise and its threshold, its look; its iteration budget is the device's |
| Marking | highlight and select colors and strengths (`renderer.*Color`, `*Strength`), dim color and strength, edge colors, edge scale and strengths (`marking`), marker priority |
| Camera | **projection** (perspective, orthographic), **field of view** (45°); stereo is the device's |
| Clipping | radius (`cameraClipping.radius`), far, minimum near, the scene's radius factor, the clip ghost (`clipGhost`: what clip objects remove, drawn faint) |

Everything else in Canvas3D's props is the device's (multi-sampling, antialiasing and sharpening, transparency
iterations, volume resolution scale, culling, draw lists, sphere raster, the trackball, pointer and interaction helpers,
XR, the viewport); the table test classifies each prop, and a new one fails until classified.

### The camera

`plugin.models.camera.view(id)` (and `StructView.camera`): position, target, up, field of view, projection, near and
far clipping, the scene radius; a `ReadonlyState`. **Commands write the model, and the model writes Canvas3D.** During
the person's gestures (the trackball) and Canvas3D's own transitions, Canvas3D owns the camera and the model mirrors
it, updated at most once a frame; the engine has no hook to route a gesture through a model, so the model observes
after the fact (review 1). A command during a gesture interrupts the gesture.

- **Reset** (`camera.reset`) frames the visible scene: the bounding sphere of every visible representation, padded by
  `config.camera.framePadding`; with a `target`, that target. **Frame** (`camera.frame`) frames the selection, else
  everything. **Orient** aligns the principal axes of the target to the screen.
- **On load**: the first load into an empty scene frames it; later loads leave the camera. It is a behavior,
  `camera.behavior.frame-on-load` ([composition.md](composition.md), Behaviors: on the `loaded` event, runs
  `camera.frame`; `when`: `first-load` or `every-load`; off is never), so a host patches, switches or replaces it. A
  session open applies its saved camera instead; a MolViewSpec file applies its own unless asked to keep the camera
  (formats.md): such a load says it set the camera (`LoadEvent.camera`), and the behavior leaves it.
- **Transitions**: every camera move a command makes is animated over `config.camera.transition.durationMs` with
  `config.camera.transition.easing`; under reduced motion (the person's setting or the platform's) it is a cut. A transition
  is interrupted by a gesture or by the next move, never queued.
- **Camera history**: every finished move (not a drag in progress) is kept, `config.camera.historySize` deep; Back
  (`camera.back`) steps it (F-CANVAS-14).
- **Saved, not undone** (session.md, `view.cameras`): moving the camera never costs an undo step; snapshots carry a
  camera per view.
- **Headless**: the camera model exists with no view attached (a pending camera); `attachCanvas` applies it. Commands
  that need a size (frame with padding) use the view's size, else `config.camera.headlessSize`. Until the engine can
  attach a canvas after a load, a view is attached before the first load (plugin-context.md, Lifetime).

### Animation

- **Animations are providers** (`animation:<name>` in the editor registry, commands.md): the engine's built-in ones and
  extensions' (`engine.registry`). Each has params drawn by the one form and may bring its own editor.
- **`plugin.models.animation`** is view state: the chosen animation and its params (saved in the session's `view`
  level, not undone), whether it plays and its progress (transient, never saved).
- **The plugin's clock port drives time** (plugin-context.md, Ports), so a test steps a manual clock and a video
  export renders frame by frame at its frame rate, never in real time. Today the engine's animation loop reads the
  global time and Canvas3D's frame request; the plugin drives it through the loop's `tick(t, { isSynchronous })` from
  the clock. **An engine change** gives the loop and Canvas3D a clock, in a lane of the animation slice
  (plugin-context.md, Consequences).
- **Undo while playing** is unavailable with its reason (F-ANIM-2); a command that commits stops the animation first
  (`config.animation.stopOnCommit`, on).
- **Not animations**: snapshot transitions (session.md: frames of patches) and wiggle (a representation's look,
  themes.md). The animation card lists animations only.

### The image path

One pipeline for every picture: the screenshot, the Export tab's preview of the frame, an animation exporter's frames
(F-EXPORT-10), `StructView.image()` in a host and in Node.

```ts
interface ImageRequest {
  view?: string;                          // default: the focused view, else 'main'
  size: 'viewport' | 'hd' | 'full-hd' | 'uhd' | '8k'
    | { width: number; height: number; unit?: 'px' | 'mm' | 'in'; dpi?: number };   // mm, in: a print size at a DPI
  crop?: 'none' | 'auto' | { x: number; y: number; width: number; height: number };   // fractions of the frame
  transparent?: boolean;                  // PNG, WebP
  overlays?: { axes?: boolean; scale?: boolean; legend?: boolean };   // legend: the color themes in use
  format?: 'png' | 'jpeg' | 'webp' | 'rgba';   // 'rgba': raw pixels, for an encoder of the host's (video)
  quality?: number;                       // JPEG, WebP
  signal?: AbortSignal;
}
```

1. **Resolve the frame**: the size (a preset or custom; a print size is converted to pixels at its DPI; **one bound**,
   `config.export.image.maxPixels` on the frame's pixel count, and at least `config.export.crop.minPx` a side; out of
   range: `invalid` with the range), the camera (the view's, at the frame's aspect: the view's field of view kept, the
   frame widened or narrowed), the crop (auto: from the last settled preview's content box, else, with no settled
   preview (a host, Node), from the render's own; a box: validated, at least `config.export.crop.minPx` a side). The
   device's render-target size (8,192 on most) is not a bound: it decides only whether the frame tiles.
2. **Render offscreen** with the image pass at the frame's size. **Past the device's render-target limit**, the frame
   is rendered as tiles: sub-frusta of the one camera (Canvas3D's camera view offset, as its jitter uses), each with an
   overlap set per effect from its kernel (`config.export.tile.overlapPx` as the floor) for screen-space effects
   (occlusion, outline), stitched without seams. Effects that cannot tile (bloom's mip chain, progressive illumination's
   accumulation, depth of field over the whole frame) are turned off for a tiled render with one warning in the result
   (`config.export.tile.untileable`: `off`; `refuse` fails the request instead). The tile grid is known when the frame
   resolves, before any render. **An engine change**: the image pass renders the whole frame today; tiling is a lane of
   the export slice (review 1, A3).
3. **Overlays**: axes and the scale line drawn into the pixels at the frame's resolution.
4. **Crop, then encode** (the `files` port's encoder in Node; the browser's otherwise).
5. **Restore** every helper setting the render changed (F-EXPORT-7); the scene and the camera are untouched; the
   export is not a step.

- **One at a time**: a second request waits or is refused by `config.export.queue` (`wait`). A request is cancelled by
  its `signal`, and only so: the task's Cancel (the status column's, the card's own) aborts the run's signal; there is
  no `export.cancel` command, and a host aborts its own call.
- **Memory bound**: a frame past `config.export.image.maxPixels` is refused before rendering, with the bound (an RGBA
  frame costs 4 bytes a pixel before encoding); a print size past it is refused with the largest DPI that fits
  (EC-361).
- **A dry run resolves without rendering**: `export.image` with `dryRun` (commands.md, `run` options) returns the
  frame's pixel size, its tile grid, the effects a tiled render turns off, the memory estimate, or the refusal with
  the bound. The Export tab checks every change with it (its Download disabled with the reason), and the busy state
  counts the tiles it announced ("Rendering 4 of 9 tiles").
- **The Export tab's preview** (views.md, Export) is this path at `viewerSpec.export.preview.sidePx` on its long side,
  debounced, never claiming a crop until settled (EC-195); the canvas draws the frame's outline meanwhile. A host's
  thumbnail is the same path.
- **The crop in the preview**: a box is kept as fractions of the frame, so a change of size or aspect keeps it; a drag
  on the preview with None starts a box; the arrow keys move the box by 1 px of the frame (Shift: 10), Alt+arrows move
  its right and bottom edges (Alt+→ and Alt+← the right edge, Alt+↓ and Alt+↑ the bottom one), so its top-left corner
  stays; it never goes under `config.export.crop.minPx` a side. Download with Auto-crop waits for the preview to settle,
  bounded by `viewerSpec.export.frame.maxWaitMs` (views.md); past it, the crop comes from the render's own content box.
- **Print size**: switching mm and in converts the number shown; the pixels, and so the frame, stay.
- **Animation** (the Export tab's Animation output, encoded as video): an exporter asks for `rgba` frames at its size
  and frame rate, stepping the clock (Animation); the frame settings (size, crop, overlays) are the image section's.

### The export model

`plugin.models.export` (view state, never saved): the request being edited (the image settings, an `ImageRequest`;
the chosen output, Image or Animation, with the animation's settings when an exporter brings it), its resolution (the dry run above), the preview's state (`idle`, `rendering`, `settled`, or
`stale` after a change until the next settle), and the queue: the running export with its progress (tiles done of N,
frames of M, reported to its task, reporting.md) and the waiting ones. The Export tab binds it; a host's own export UI
reads the same model.

### Headless and the graphics context

- **Node**: `attachCanvas(headlessCanvasHost({ width, height }))` creates a view on the headless renderer (the canvas
  port); no frame loop runs: a frame renders when an image is asked for or `settle({ frames: true })` waits on one.
  Everything else is the same commands and models.
- **Context lost**: the view keeps its models; drawing stops; on restore the engine re-uploads and the view draws
  again. An image asked for while lost waits for the restore up to `config.canvas.contextRestoreTimeoutMs`, then fails with
  `struct.view.context-lost`. The page's live contexts are bounded (EC-247).

### Performance

- **Per frame, the plugin allocates nothing**: the camera model is written at most once a frame, from gestures and
  transitions; models derived from the camera (labels, the scale line) are computed on read. The guard: a camera
  transition of 60 frames, 0 B from the plugin's code, measured with the shared harness.
- **Frame budget**: the default look renders the 1CBS and the 4V6X fixtures within `config.canvas.frameBudgetMs` on the
  reference machine (a heavy-lane bound, best of three, `itWithin`); an effect over budget is reported by the
  measurement, not turned off silently.
- **Export cost**: an 8K PNG of 4V6X within its bound (heavy lane); a tiled render at the bound (8,192², with the
  device's render target capped at 4,096 in the test) peaks under `config.export.image.maxPixels`' estimate.

### Code mocks

The public surface as a host uses it; `../api/index.js` stands for `@molstar/struct-plugin` and `@molstar/struct-viewer`, and what the host brings is declared at the top.

```ts
import { manualClock, type StructPlugin } from '../api/index.js';

export async function exampleCanvas(plugin: StructPlugin) {
  // The look: committed, one undo step per edit.
  await plugin.commands.run('canvas.set', {
    view: 'main',
    look: { background: { color: 0x101418 }, outline: { on: true } },
  });

  // The device: a preference, never in the session.
  await plugin.commands.run('settings.set', { area: 'device', values: { pixelScale: 1.5, backend: 'webgpu' } });

  // The camera: frame the selection; reset; transitions from configuration.
  await plugin.commands.run('camera.frame', {});
  await plugin.api.camera.reset({ view: 'main' });

  // An image, in the browser or in Node: the same call.
  const view = plugin.views.value[0];
  const png = await view?.image({ size: { width: 10000, height: 6000 }, crop: 'auto', transparent: true }); // tiled

  // The Export tab's check: resolved, not rendered.
  const plan = await plugin.commands.run(
    'export.image',
    { size: { width: 180, height: 120, unit: 'mm', dpi: 600 } },
    { dryRun: true },
  );
  // → { ok: true, value: { width: 4252, height: 2835, tiles: 1, off: [], bytes: 149_480_811 } } (the peak: the frame, the PNG rows, the deflate)
  if (plan.ok && plan.value) console.log(plan.value.tiles);

  return png;
}

// An animation, driven by the clock port: deterministic in a test.
export async function exampleAnimation(plugin: StructPlugin, clock = manualClock()) {
  await plugin.commands.run('animation.play', { name: 'camera-spin', params: { speed: 0.5 } });
  clock.step(1000 / 60);
}
```

Compiled in the storybook package's `packages/struct/storybook/src/_stories/design/code/examples/canvas.ts`.

## Defaults

- **The look**: the engine's default canvas (light background, ambient occlusion and outline off, fog on far, the
  default lighting), perspective at the engine's field of view; a host's app may ship its own (`canvas.lookDefaults`).
- **The canvas settings card**: the look's sections first (Background, Lighting and effects, Camera, Clipping), then
  "This device" folded (Performance, Graphics backend when there are two, XR); a device row has a small device glyph and
  no undo hint.

```
┌ Canvas settings ──────────────── ✕ ┐
│ ▾ Background   ■ white  ☐ transparent│
│ ▾ Lighting and effects               │
│   Occlusion ○  Shadow ○  Outline ●   │
│   Fog ●──────  Illumination ○        │
│ ▸ Camera  Perspective · 45°          │
│ ▸ Clipping                           │
│ ▸ This device ⌁  Pixel scale 1 · Auto│
└──────────────────────────────────────┘
```

- **Camera**: the first load frames the scene; reset frames what is visible; moves take 250 ms.
- **Animation card**: the animation list (camera spin first), its params folded, Play.
- **Image**: Resolution Viewport, PNG, auto-crop (views.md); a tiled render shows "Rendering 4 of 9 tiles" in the
  busy state; the crop at least 32 px a side.

**Mock**: the canvas settings card is part of `Viewer/Settings` (the mock retired) (views.md), with the device section; the tiled busy
state part of `Viewer/Export`. **Precedent**: image editors' export dialogs (a size beyond the screen rendered in
tiles).

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `camera.behavior.frame-on-load` | on; `when`: `first-load` | a new scene is seen whole; later loads don't yank the view | `every-load`; off (never) |
| `config.camera.framePadding` | 0.1 of the radius | the frame's edge is not the molecule's | any |
| `config.camera.transition.durationMs` | 250 ms | long enough to follow, short enough not to wait | 0 (cut); per command (`durationMs`) |
| `config.camera.transition.easing` | `cubic-in-out` | moves start and stop softly; the engine's own default (linear) is never used | any easing of `@molstar/core/math/easing` |
| `config.camera.historySize` | 20 moves | Back reaches a few views back without holding many | any |
| `config.camera.headlessSize` | 1024 × 768 | framing needs an aspect with no view | a host's |
| `config.canvas.lookDefaults` | the engine's Canvas3D defaults, light background | the picture people know | a host's look (an app's dark canvas) |
| `config.canvas.contextRestoreTimeoutMs` | 5,000 ms | a restore usually comes; an image does not wait for ever | any; per request |
| `config.canvas.frameBudgetMs` | 16.7 ms (a test bound) | 60 frames a second at the default look on the fixtures | per fixture |
| `config.animation.stopOnCommit` | on | a commit while playing is a person taking over | off |
| `config.export.image.sizes` | viewport, HD 1280×720, Full HD 1920×1080, UHD 3840×2160, 8K 7680×4320 | the common screens and print | a host's list |
| `config.export.image.maxPixels` | 67,108,864 (8,192²; 256 MB as RGBA) | a bound on memory before rendering and encoding | a host's (16,384² is 1 GB) |
| `config.export.tile.overlapPx` | 64 px (a floor; each effect's own kernel when wider) | occlusion's and outline's default kernels | per effect |
| `config.export.tile.untileable` | `off` (the effect off for this render, one warning) | a large picture without bloom beats no picture | `refuse` (a host that must match the screen) |
| `config.export.tile.maxTargetPx` | 0 (the device's render target) | the device decides when a frame tiles | a cap below it (the tiled tests' 4,096 and 256) |
| `config.export.crop.minPx` | 32 px a side (the frame and the crop) | a box still grabbable and an image still an image | any |
| `viewerSpec.export.preview.sidePx` | 512 px | a preview cheap enough to refresh | any |
| `config.export.queue` | `wait` | one export at a time, none lost | `refuse` |
| `config.illumination.exportIterations` | 128 | an exported illuminated picture is converged enough to print | any (a device setting) |

(`viewerSpec.export.frame.restMs` and `viewerSpec.export.frame.maxWaitMs` are views.md's rows. There is no per-side
size bound: `config.export.image.maxPixels` is the one bound, and tiling takes the size past the device's limit up to
it.)

## Rejected alternatives

- **Every canvas setting in the session** (as the engine's props): a session from a fast machine forces its pixel
  scale and backend on a slow one.
- **No canvas setting in the session** (all preferences): a figure's look is lost on reopen.
- **Capping image sizes at the device's limit**: print sizes would depend on the graphics card; tiling removes it.
- **A separate screenshot model with its own camera and size**: two images of the same request would differ.
- **The engine's loop owning time**: a video and a test could not step frames deterministically.

## Consequences

- session.md: the `scene` level's `canvas` keyed by view id holds the look only (Edits).
- plugin-context.md: `StructView.canvas` is the look; device settings in `models.settings`; the animation row reads
  the clock port (Edits).
- views.md: the canvas settings card marks device settings ("This device") and draws the look's items above; the
  export card's Resolution goes up to `config.export.image.maxPixels`, tiled past the device's limit, checked by the
  dry run; the animation card lists animations only (Edits).
- packages.md and plugin-context.md (Consequences): engine changes, each a lane of the slice that first needs it:
  tiling in the image pass (sub-frusta with overlap) in the export slice, a clock for the animation loop and Canvas3D
  in the animation slice, attaching a canvas after load where plugin-context.md places it.
- plugin-context.md: `models.export` (The export model) in the models table.
- commands.md: `canvas.set` (look, commit), `settings.set` (device, no step), `camera.*` with `durationMs`,
  `animation.play|stop|set`, `export.image` with `ImageRequest` and `dryRun`; no `*.cancel` command.
- Tests: the look/device split by a table test (every Canvas3D prop classified, a new prop failing until classified);
  a session saved and opened keeps the look and not the device; the camera model is the one owner (a gesture and a
  command interleaved); a tiled render equals an untiled one within one level per channel at a size both can do; video
  frames by a manual clock are identical run to run; context lost and restored in the headless renderer.
- Edge cases: EC-300 to EC-309 below.

## Edge cases

In [edge-cases.md](edge-cases.md), Canvas: EC-300 to EC-309.

## Features

In [features.md](features.md): F-CANVAS-12 to F-CANVAS-13, F-EXPORT-11, F-ANIM-3.

## Tensions

- **Tiling and screen-space effects**: the overlap hides seams for kernels up to its width; a host's custom effect
  with a wider kernel seams. Carried: the overlap is per effect, and the tiled-equals-untiled test runs every default
  effect.
- **Illumination's look vs its budget**: progressive illumination's result depends on iterations; an export waits for
  `config.illumination.exportIterations` (a device setting) so two machines agree only to within noise.
- **Background "follow the UI theme"**: tempting for dark UIs, but the picture would differ by viewer; never in the
  default composition, a host's option only (`look.behavior.background-follows-ui`, off; themes.md, dark mode).

## Self-check

The claim: every canvas setting is either the look or the device. Negated: a setting is both (quality: a picture
difference on a fast machine, a cost on a slow one). Representation quality is the scene's look default (themes.md,
F-LOOK-1) with the device's pixel scale as the cost lever; a setting that is truly both is split into a look value and a
device cap. Carried for illumination (above).

## In the specs

| Decision | Where |
|---|---|
| The look in the session per view, the device a preference | plugin/events-and-canvas › Canvas › Look and device |
| The camera model, its rules and transitions | plugin/events-and-canvas › Canvas › Camera |
| Animations as providers, time from the clock | plugin/events-and-canvas › Canvas › Animation |
| One image path, tiling, one export at a time | plugin/events-and-canvas › Canvas › Image |
| Headless views and a lost context | plugin/events-and-canvas › Canvas › Headless |
| The export model and the dry run | plugin/events-and-canvas › Canvas › Export |
