# Canvas: the look is the session's, the device is the person's; one image path

**Provisional: for review with the other drafts.**

## Intent

A person sets up how the scene looks (background, lighting, outline, fog), moves the camera, plays an animation and
exports a picture at any size; a host does the same headless in Node. This draft says, per view
([plugin-context.md](plugin-context.md), Views: views keyed by id, one in v6), what of the canvas is the document
(saved and undone), what is the device's (a preference), how the camera behaves, what an animation is, and the one
path every image takes (a screenshot, a preview, a video frame, a headless render).

The plugin's part: the canvas and camera models per view, the animation model, the image pipeline and its commands.
The viewer's: the canvas settings card, the toolbar, the export card's image section (views.md), the animation card.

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
| projection and field of view | camera controls' speeds and inversions |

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

### The camera

`plugin.models.camera.view(id)` (and `StructView.camera`): position, target, up, field of view, projection, near and
far clipping, the scene radius; a `ReadonlyState`. **Commands write the model, and the model writes Canvas3D.** During
the person's gestures (the trackball) and Canvas3D's own transitions, Canvas3D owns the camera and the model mirrors
it, updated at most once a frame; the engine has no hook to route a gesture through a model, so the model observes
after the fact (review 1). A command during a gesture interrupts the gesture.

- **Reset** (`camera.reset`) frames the visible scene: the bounding sphere of every visible representation, padded by
  `config.camera.framePadding`; with a `target`, that target. **Frame** (`camera.frame`) frames the selection, else
  everything. **Orient** aligns the principal axes of the target to the screen.
- **On load**: the first load into an empty scene frames it (`config.camera.autoFrame`: `first-load`); later loads leave the
  camera (`every-load` and `never` are the alternatives). A session open applies its saved camera instead; a
  MolViewSpec file applies its own unless asked to keep the camera (formats.md).
- **Transitions**: every camera move a command makes is animated over `config.camera.transition.durationMs` with
  `config.camera.transition.easing`; under reduced motion (the person's setting or the platform's) it is a cut. A transition
  is interrupted by a gesture or by the next move, never queued.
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
  the clock. **An engine change** gives the loop and Canvas3D a clock, when the animations are built (plugin-context.md,
  Consequences).
- **Undo while playing** is unavailable with its reason (F-ANIM-2); a command that commits stops the animation first
  (`config.animation.stopOnCommit`, on).
- **Not animations**: snapshot transitions (session.md: frames of patches) and wiggle (a representation's look,
  themes.md). The animation card lists animations only.

### The image path

One pipeline for every picture: the screenshot, the export card's preview of the frame, an animation exporter's frames
(F-EXPORT-10), `StructView.image()` in a host and in Node.

```ts
interface ImageRequest {
  view?: string;                          // default: the focused view, else 'main'
  size: 'viewport' | 'hd' | 'full-hd' | 'uhd' | '8k' | { width: number; height: number };
  crop?: 'none' | 'auto' | { x: number; y: number; width: number; height: number };   // fractions of the frame
  transparent?: boolean;                  // PNG, WebP
  overlays?: { axes?: boolean; scale?: boolean };
  format?: 'png' | 'jpeg' | 'webp' | 'rgba';   // 'rgba': raw pixels, for an encoder of the host's (video)
  quality?: number;                       // JPEG, WebP
  signal?: AbortSignal;
}
```

1. **Resolve the frame**: the size (a preset or custom, within `viewerSpec.export.image.sidePx`; out of range: `invalid` with the
   range), the camera (the view's, at the frame's aspect: the view's field of view kept, the frame widened or
   narrowed), the crop (auto: from the last settled preview's content box; a box: validated).
2. **Render offscreen** with the image pass at the frame's size. **Past the device's render-target limit** (the
   smaller of `viewerSpec.export.image.sidePx` max and the device's maximum), the frame is rendered as tiles:
   sub-frusta of the one camera (Canvas3D's camera view offset, as its jitter uses), each with an overlap set per effect
   from its kernel (`config.export.tile.overlapPx` as the floor) for screen-space effects (occlusion, outline), stitched
   without seams. Effects that cannot tile (bloom's mip chain, progressive illumination's accumulation, depth of field
   over the whole frame) are turned off for a tiled render with one warning in the result. **An engine change**: the
   image pass renders the whole frame today (review 1, A3; the export slice).
3. **Overlays**: axes and the scale line drawn into the pixels at the frame's resolution.
4. **Crop, then encode** (the `files` port's encoder in Node; the browser's otherwise).
5. **Restore** every helper setting the render changed (F-EXPORT-7); the scene and the camera are untouched; the
   export is not a step.

- **One at a time**: a second request waits or is refused by `config.export.queue` (`wait`); a request is cancelled by its
  `signal`.
- **Memory bound**: a frame past `config.export.image.maxPixels` is refused before rendering, with the bound (an RGBA
  frame costs 4 bytes a pixel before encoding).
- **The export card's preview** (views.md, Export) is this path at `viewerSpec.export.preview.sidePx` on its long side,
  debounced, never claiming a crop until settled (EC-195); the canvas draws the frame's outline meanwhile. A host's
  thumbnail is the same path.
- **Animation** (the export card's Animation output, encoded as video): an exporter asks for `rgba` frames at its size and frame rate, stepping the clock (Animation); the frame
  settings (size, crop, overlays) are the image section's.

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
- **Export cost**: an 8K PNG of 4V6X within its bound (heavy lane); a tiled 16K render's peak memory under
  `config.export.image.maxPixels`' estimate.

### Code mocks

```ts
// The look: committed, one undo step per edit.
await plugin.commands.run('canvas.set', { view: 'main', look: { background: { color: 0x101418 }, outline: { on: true } } });

// The device: a preference, never in the session.
await plugin.commands.run('settings.set', { renderer: { pixelScale: 1.5, backend: 'webgpu' } });

// The camera: frame the selection; reset; transitions from configuration.
await plugin.commands.run('camera.frame', {});
await plugin.api.camera.reset({ view: 'main' });

// An image, in the browser or in Node: the same call.
const view = plugin.views.value[0];
const png = await view.image({ size: { width: 12000, height: 8000 }, crop: 'auto', transparent: true });   // tiled

// An animation, driven by the clock port: deterministic in a test.
await plugin.commands.run('animation.play', { name: 'camera-spin', params: { speed: 0.5 } });
clock.step(1000 / 60);
```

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
- **Image**: Viewport size, PNG, auto-crop (views.md); a tiled render shows "Rendering 4 of 9 tiles" in the busy
  state.

**Mock**: the canvas settings card is part of `Mocks/Settings` (views.md), with the device section; the tiled busy
state part of `Mocks/Export`. **Precedent**: image editors' export dialogs (a size beyond the screen rendered in
tiles).

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `config.camera.autoFrame` | `first-load` | a new scene is seen whole; later loads don't yank the view | `every-load`, `never`; per load |
| `config.camera.framePadding` | 0.1 of the radius | the frame's edge is not the molecule's | any |
| `config.camera.transition.durationMs` | 250 ms | long enough to follow, short enough not to wait | 0 (cut); per command (`durationMs`) |
| `config.camera.transition.easing` | ease-in-out | moves start and stop softly | linear |
| `config.camera.headlessSize` | 1024 × 768 | framing needs an aspect with no view | a host's |
| `config.canvas.lookDefaults` | the engine's Canvas3D defaults, light background | the picture people know | a host's look (an app's dark canvas) |
| `config.canvas.contextRestoreTimeoutMs` | 5,000 ms | a restore usually comes; an image does not wait for ever | any; per request |
| `config.canvas.frameBudgetMs` | 16.7 ms (a test bound) | 60 frames a second at the default look on the fixtures | per fixture |
| `config.animation.stopOnCommit` | on | a commit while playing is a person taking over | off |
| `config.export.image.sizes` | viewport, HD 1280×720, Full HD 1920×1080, UHD 3840×2160, 8K 7680×4320 | the common screens and print | a host's list |
| `config.export.image.maxPixels` | 67,108,864 (8,192²; 256 MB as RGBA) | a bound on memory before rendering and encoding | a host's (16,384² is 1 GB) |
| `config.export.tile.overlapPx` | 64 px (a floor; each effect's own kernel when wider) | occlusion's and outline's default kernels | per effect |
| `viewerSpec.export.preview.sidePx` | 512 px | a preview cheap enough to refresh | any |
| `config.export.queue` | `wait` | one export at a time, none lost | `refuse` |
| `config.illumination.exportIterations` | 128 | an exported illuminated picture is converged enough to print | any (a device setting) |

(`viewerSpec.export.image.sidePx`, `viewerSpec.export.frame.restMs`
are views.md's rows; tiling raises the size past the device's limit up to `config.export.image.maxPixels`.)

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
- views.md: the canvas settings card marks device settings ("This device"); the export card's size choice goes past
  8,192 px when tiled; the animation card lists animations only (Edits).
- packages.md and plugin-context.md (Consequences): engine changes: tiling in the image pass (sub-frusta with
  overlap), a clock for the animation loop and Canvas3D, attaching a canvas after load.
- commands.md: `canvas.set` (look, commit), `settings.set` (device, no step), `camera.*` with `durationMs`,
  `animation.play|stop|set`, `export.image` with `ImageRequest`.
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
- **Background "follow the UI theme"**: tempting for dark UIs, but the picture would differ by viewer; kept off
  (themes.md, dark mode).

## Self-check

The claim: every canvas setting is either the look or the device. Negated: a setting is both (quality: a picture
difference on a fast machine, a cost on a slow one). Representation quality is the scene's look default (themes.md,
F-LOOK-1) with the device's pixel scale as the cost lever; a setting that is truly both is split into a look value and a
device cap. Carried for illumination (above).

## In the specs

| Decision | Where |
|---|---|
| The look in the session per view, the device a preference | plugin › Canvas › Look and device |
| The camera model, its rules and transitions | plugin › Canvas › Camera |
| Animations as providers, time from the clock | plugin › Canvas › Animation |
| One image path, tiling, one export at a time | plugin › Canvas › Image |
| Headless views and a lost context | plugin › Canvas › Headless |

## Gate questions

1. **The look/device split** as tabled (the look saved and undone, the device a preference): recommended yes.
2. **Auto-frame on the first load only**: recommended yes.
3. **Tiled export past the device's limit** (an engine addition), raising the size bound to `config.export.image.maxPixels`:
   recommended yes, in the export slice.
4. **The clock port drives the engine's animation loop**, through `tick` now and a clock the engine takes later (an
   engine change): recommended yes (deterministic tests and video).
5. **The chosen animation saved in the session's `view` level**: recommended yes; playback never saved.
