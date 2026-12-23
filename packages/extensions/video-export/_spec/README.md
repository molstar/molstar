# Video export: the Struct\* entries

`@molstar/video-export-extension`'s Struct\* entries: an animation rendered frame by frame and encoded as a video file,
Export's Animation output. The encoders (`backend.ts`, `backends/`: the WebCodecs one over Mediabunny, the H.264 WASM
one) are the package's own. The classic plugin's entries (`index.ts`, `ui.tsx`, `controls.ts`, `encoder.ts`,
`headless.ts`) keep their names, options and output; `encoder.ts` encodes through the frames entry (Frames). This spec
is for working on the Struct\* code (`src/struct-plugin.ts`, `src/struct-viewer.tsx`, `src/struct/`); code comments cite
its sections.

The frames entry is this spec's too (Frames).

## Frames

`./frames` (`src/frames.ts`, `src/settings.ts`): an app that has frames of its own makes a video, with no plugin and no
state tree. It and the encoders (`backend.ts`, `backends/`) import `@molstar/core` and the encoders' libraries only,
types too (`_test/frames-imports.test.ts`): an app installs neither the engine, the graphics, a viewer nor a UI, and a
declaration file that names an absent package does not type-check.

- **`encodeFrames({ width, height, fps?, count, frame, format?, codec?, quality?, settings?, onProgress?, signal? })`**
  asks for each frame in order (`frame({ index, time, takesVideoFrames })`), the next once the last is encoded; the file
  is the encoder's `VideoResult`. `signal` stops at any time, a wait for a frame or for an encoder that no longer
  answers too (`dispose` does the same for `openVideo`): no file, the encoder disposed, on every failure too.
- **`openVideo(options)`** is the same video with the loop the caller's: `add(frame, duration?)`, `finish()`,
  `dispose()`. Why both: a run that steps a held clock and puts a scene back has a loop of its own. The classic export
  (`encoder.ts`) and Struct\*'s run (`struct/run.ts`) are such runs, on the same writer. Calls of `add` that overlap are
  queued in their order (a backend's session takes one frame at a time), each with its own time, counted at the call; a
  frame that fails to encode ends the video.
- **A frame** is a canvas, an `ImageBitmap`, a `VideoFrame` or RGBA bytes, of the video's size (another is refused,
  never scaled). It stays on the GPU where the encoder takes it so (`addVideoFrame`), else it is read back. A canvas is
  read in the call of `add`, before any wait and whatever is queued: a WebGPU canvas on the page is empty once the task
  that drew it ends. One whose device was lost is refused with the device's message: it draws blank with no error.
- **Whose a frame is**: a `VideoFrame` is closed on every outcome; a canvas stays the app's, an `ImageBitmap` too unless
  `closeFrames` hands the frames over. Bytes may be transferred to the encoder (no copy); a buffer given again is
  refused with that cause, not copied: the copy would cost every caller.
- **A refusal comes before any frame** (`chosenValues`): the encoder is asked with the settings at the size. MP4 is
  H.264 unless another codec is chosen; an odd side for it, transparency outside VP9 in WebM or MKV, and a format or
  codec asked of a backend that has none (a custom one's own params) are refused. A bitrate given is meant, over a
  preset. What else the encoder has no equivalent for is `unused`, at the open and in the result, never dropped
  silently. What is left out is the backend's own default. `backendParams` gives the backend's values as they are, in
  the choices' place.
- Mediabunny is a chunk of its own, loaded by the first `openVideo` that is given no backend. The H.264 WASM encoder
  (`backends/h264-wasm`, about 1 MB) is the app's import.

## Lazy

- `./struct-plugin` exports `videoExport({ backend?, fallback? })` and `VideoExport` (a `LazyStructExtension`: the
  WebCodecs encoder, no MP4 fallback), the ids and the shapes as types; `./struct-viewer` exports `VideoExportViews`
  (the `export-output` place, its id and label, its view a `chunkView`) and `loadAnimationView`. The stubs import
  `src/struct/ids.ts` only. Why: the app's start carries the ids (about 0.6 kB with both stubs); the plugin part
  (`src/struct/plugin.ts`) loads at the first use (a command, the Animation side shown), the encoder library
  (`mediabunny`) is a chunk of its own loaded by the first `video.encoders` or run, the H.264 WASM encoder
  (`h264-mp4-encoder`, about 1 MB) is opt-in (`fallback`), one loaded only when an MP4 needs it. Why opt-in: a bundle
  that inlines its lazy parts (Struct\*'s single-file viewer) would carry it whole.
- Biome holds both entries and `src/struct/` to core, io, model, graphics, the Struct\* plugin and viewer and ui (no
  `@molstar/engine`): the engine is reached through the hook's handle; the engine's exportable animations through the
  plugin's `engine/animations.ts`, imported by the hook.

## Commands

- **`video.export { animation?, params?, length?, fps?, format?, quality?, encoding?, name?, frame? }`**: an output (no
  step), `holds: true` (the busy overlay with its frames and Cancel), `restores: true` (it puts back what it changes:
  plugin › Commands › Effects), cancellable by its signal only (no `video.cancel`). Its `when`: a view attached
  (`struct.view.none`). Its dry run is the plan
  `{ width, height, frames, seconds, fps, format, codec, animation, rounded?, crop, upTo?, region?, silent?, name }`
  (`crop`: `drawn`, `auto`, `whole`) or the refusal: what the footer greys Render with. Result
  `{ file, width, height, frames, seconds, bytes, region? }`; the file is the result's and the model's (`last`, for Save
  again), never written by the plugin (a viewer saves it through its port).
- **`video.encoders { width, height, fps }`**: a read; each format and codec the composed encoder offers at that size
  and rate, `ok` or its reason; `reason` "This browser cannot encode video" when none (EC-197); `quantization` when the
  encoder's own row replaces Quality (the WASM one). Cached by its args for the session.
- **Codes** (the extension's): `struct.video.cannot-play` (the animation cannot play now, naming why: `invalid`, EC-392:
  an argument's state, so not `when`'s `blocked`), `struct.video.no-length` (EC-393, `field: 'length'`),
  `struct.video.too-many-frames` (past `config.video.maxFrames`, EC-394), `struct.video.bad-rate`,
  `struct.video.no-encoder` (the codec's reason with "try a smaller size or another codec", or EC-197's),
  `struct.video.failed`, `struct.video.context-lost` (EC-397), `struct.video.restore-failed` (a warning).

## The tasks

The four (Animation's first four), then Other; each greyed with its reason when it cannot play (EC-392): the select's
unavailable option (`disableChoices`), the reason under the label, not picked.

- **Spin** and **Rock**: the camera turned about an axis in camera space through its target (`turnedCamera`, v5's Camera
  Spin and Camera Rock math): Spin `2π × turns × i / n`, Rock `sin(2π × swings × i / n) × angle`; frame `i` of `n` from
  the camera at the start, so a turn loops without a doubled frame. Axis up is v5's `(0, -1, 0)` (counter- clockwise
  seen from above), right and forward likewise; clockwise negates it.
- **Story**: the first step shown (`snapshot.apply`), then `snapshot.play` (each step its duration, else the list's
  delay); this step's animation is `snapshot.play-transition`. Its length is the story's; a looping transition or a
  story of zero duration has none (EC-393).
- **Trajectory**: `trajectory.set-frame` per video frame for each structure with frames (or the one named), each frame
  waiting for its data: a pass (once, palindrome there and back; backward reversed); a frame per video frame (a loop
  with a Length repeats the pass) or a Length the pass fills.
- **Other**: the engine's exportable animations (`isExportable`, the four's own excluded) with their own params
  (`model.paramsOf`), played by the engine's animation manager, each frame ticked at its time with its phase (v5's
  encoder's) and again by the loop's tick on the held clock.

## The run

In order (`run.ts`): resolve the task, the frames (`ceil(length × fps)`, or the task's own) and the frame (the shared
frame: the export model's request unless `frame` is given); the plan (the image path's, the frame renderer's own
rounding, `frameRegion`, the sides made multiples of the codec's: even for H.264 and H.265, EC-394, before the codec is
asked where it is known: MP4's H.264 or the one chosen, since H.264 refuses an odd side; a drawn crop's outward, a pixel
more of the frame, the region encoded (the preview outlines it) never cut, so the output line says nothing; the whole
frame's inward, said ("1291 → 1290 px for H.264"); a drawn crop every frame, Auto-crop's box below); check the encoder
(`resolveVideoParams`); the frame renderer (plugin › Canvas › Image); hold the clock (plugin › Ports); start the task;
then for each frame the task's frame, the clock stepped to `t0 + i × 1000 / fps` to the microsecond, `t0` a whole
millisecond (never a sum of steps), the frame read as RGBA, added to the encoder at `i / fps`; finish. Progress:
"Rendering frame 2 of 120", then "Finishing the file". Frames never wait for the screen (EC-309, EC-399).

**Auto-crop** (the shared frame's `crop: 'auto'`, with its Expand) is the box every frame's drawing fits, one box for
the whole video (a box per frame would jump), then Auto-crop's margin and the Expand (`autoRegion`), given to the frame
renderer as a drawn crop (so made even outward as one, and the output line says no rounding for it):

- **Spin, Rock**: the scene's sphere (`boundingSphereVisible`) grown to be centred at the camera's target (its radius
  plus its centre's distance to it), projected at the frame's camera (`turnBox`): a turn about the target leaves that
  sphere's outline in place, so every frame's drawing is inside it. Known before the run: the plan's size and `region`
  are the box's. An empty scene or the camera inside the sphere: no Auto-crop to fit, Axes or Scale on or not: the
  plan's `crop: 'whole'`, no `region`, no `upTo`. With Axes or Scale on, the box also holds the camera helper (drawn in
  the frame's corner, as an image's Auto-crop keeps it): one frame read when the run starts, its drawn box joined to the
  sphere's; the plan `upTo`.
- **Story, Trajectory**: the union of the drawn boxes (`drawnBox`: what differs from the background drawn) of frames
  read before the run: 8 (`SampledFrames`) spread over it, its first and last among them; a story (its frames the
  clock's) stepped through every frame as the run steps it, and read again at each step's first frame. Why: a story
  moves at most one step a clock frame, so 8 jumps of the clock reach 8 steps only, and stepping (no render) costs
  little; a step's first frame is where its scene first draws. A trajectory sets its own frames: only the 8 are set.
  Each read is a draft (`draft`: no multi-sampling, no path tracing: a sample is read for what it draws, not its light),
  opaque, at 512 px on its long side in the frame's aspect (the short side at least `minPx`, the long one never past the
  frame, never larger than the frame on either side: `sampleSize`), with the camera helper's overlays (axes, scale; the
  legend is drawn after the crop, inside it); the union scaled to the frame outward. After the clock is held and the
  scene saved: the task started, its frames at whole milliseconds (the run's `t0` stays one), stopped; then the view put
  back as the restore does (the camera, the story's step and time, the story's model read again (`sync`) so its current
  step is the one put back; an engine animation is played again only at the end), the encoder asked again at the fitted
  size. Progress: "Fitting the crop". The plan cannot know the box (a dry run renders nothing): `upTo`, the whole
  frame's size, "up to 1290 × 720" on the output line, no rounding note; the result's `region` is the box, and its
  `rounded` where the box spans an odd side of the frame and is cut there by a pixel (said on the saved line: "Saved … ·
  101 → 100 px for H.264"; both sides cut: "101 × 77 → 100 × 76 px for H.264", as the output line says it). A motion
  between reads that leaves the union is cut (the margin and the Expand are the slack).
- **Other** (an engine animation): the whole frame (EC-396). Why: stopping an engine animation does not put its scene
  back, so a sampling pass would start the run from another scene.

The region encoded where it is a crop (a drawn one made even, a fitted one) is the plan's `region` and the result's
(fractions of the frame): the Animation side writes it to `models.export.region`: always the current request's (cleared
at once when the request changes, then the dry run's; the run's when it ends; a kept file's, `video.last`, never: a view
opened on one writes its own plan's), and the shared preview outlines it.

## The restore

On every outcome (finished, failed, cancelled: EC-397). The run puts back what is not the document: the task stopped,
the encoder disposed (nothing saved), the clock released, the story's current step and its time, the camera, an engine
animation that played before (stopped for the run, played again after). The document is the runner's (`restores`, plugin
› Commands › Effects): History's checkpoint (the tree and every checkpoint level: a step's look, behaviors, selections)
taken before the run and restored after it, outside History. The run is an output in the lane: a commit, an export or a
second video asked for meanwhile waits until it is back, so the restore never undoes another run. No history entry; a
story's steps and a trajectory's frames drop the redo list, as any shown step or frame does. The clock first: held by
another holder, `struct.video.busy` before anything is prepared.

## Encoders

`encoders.ts`, over the frames entry's `chosenValues` with Struct\*'s defaults: the composed backend
(`videoExport({ backend })`: one or its loader; default the WebCodecs one) by its params: `containers` (Mediabunny:
Format → `container`, Encoding › Codec → `codec.name`, Quality → `rate`, Custom bitrate → `rate.bitrate` in Mbps with
its mode, Advanced → hardware acceleration, `fullCodecString`, keyframe interval, VP9's alpha in WebM or MKV),
`quantized` (the H.264 WASM encoder: MP4 and H.264 only, Encoding's `quantization`, 18), or `plain` (a custom one: its
defaults). The frames are opaque on the look's background unless VP9 keeps alpha (EC-395): v5's `customBackground` is
the look's.

- **MP4 is H.264** unless another codec is chosen (Encoding › Codec, `encoding.codec`): the sides rounded to even, then
  H.264 asked; where it cannot encode at that size, a refusal (`struct.video.no-encoder`), never the format's next
  codec. Why: a player that opens MP4 (QuickTime Player) plays no VP8, VP9 or AV1 in it; a file that does not play is
  worse than a refusal. A codec chosen stays possible, its label naming it ("MP4 (VP9)"). Another format with none
  chosen: its first that encodes.
- **The MP4 fallback** (`videoExport({ fallback })`, `composedEncoders`): an H.264 encoder for an MP4 as H.264 that the
  backend cannot encode at the size (a browser's hardware H.264 ends near 4096 px a side) or at all (no WebCodecs). Only
  the one given (a backend or its loader:
  `() => import('@molstar/video-export-extension/backends/h264-wasm').then((m) => m.H264WasmBackend)`, lazy); none by
  default: such an MP4 is refused (`struct.video.no-encoder`). Why: the WASM encoder is about 1 MB, which a bundle that
  inlines its lazy parts (Struct\*'s single-file viewer) carries whole. Only where H.264 itself cannot encode: the
  backend asked again at the size with the defaults (no Encoding rows); where that encodes, the refusal was of the
  person's settings (a bitrate ≤ 0, a profile the browser does not know) and it stands, in the backend's own words (no
  size hint). A fallback that fails to load is `struct.video.failed` ("The H.264 encoder could not load: …") and is not
  kept: the next use loads it again (each composed encoder is loaded once, a failed load dropped). The plan says it
  (`software`: "H.264 in software" on the output line). Quality's presets become its quantization
  (`SoftwareQuantization`: Low 28, Medium 23, High 18, Very high 14; a Custom bitrate 18; a quantization given wins);
  what it has no equivalent for, set by the person (a Custom bitrate, a keyframe interval other than 2 s, a codec
  profile, a preference for hardware), is said (`unused`: "bitrate not used" after it), never dropped silently. Its
  refusal stands, never another codec: the WASM encoder writes H.264 level 5.1 at most (Baseline), so at most 36,864
  macroblocks a frame and 543 a side (`H264WasmLimits`): "At most 4096 × 2304 for MP4"; and at most 983,040 macroblocks
  a second (macroblocks × fps, `validate` with the frame rate): the highest rate at that size, "At most 26 fps at 4096 ×
  2304 for MP4". Why the bound: past it the stream still says 5.1 and a player may refuse it; far past it the encoder
  aborts.

## Defaults

Each a setting (`config.video`, plugin › Configuration, Extensions' areas): `config.video.defaults` (`video.export`'s
args, under a command's own: `model.withDefaults`; the form opens on them), `config.video.maxFrames` (18,000: 10 min at
30 fps, the file held in memory until saved), `config.video.frameTimeoutMs` (10,000: how long a frame waits for its
scene, a story's step or a trajectory's frame, before the run fails; never settle's 30 s silently).

| Item                      | Default                                                                                                                                                                     |
| ------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| animation                 | Story when there is a story; else Trajectory when a structure has frames; else Spin                                                                                         |
| Spin                      | 1 turn, 4 s, the view's up axis, counter-clockwise from above                                                                                                               |
| Rock                      | ±10°, 1 swing, 4 s, the up axis                                                                                                                                             |
| Story, Trajectory         | the whole story; a frame per video frame, once, forward, every structure with frames                                                                                        |
| frame rate, format, codec | 30 fps (1–120); MP4, H.264 (never another codec silently; another format: its first)                                                                                        |
| quality                   | High; Custom bitrate 8 Mbps, variable; keyframe interval 2 s; hardware acceleration auto                                                                                    |
| size, crop, transparency  | the shared frame's, even sides for H.264 and H.265 (a crop's outward); a drawn crop with its Expand, Auto-crop's box every frame fits (not Other's), else the whole; opaque |
| name                      | `<entries>_<animation>` with the format's extension (`1tqn_spin.mp4`)                                                                                                       |

## Viewer part

`src/struct/viewer.ts` over `animation-model.ts` (DOM-free): below the shared frame (viewer › Export, Outputs) one form
(Animation, the task's rows by `hideIf`, Length where it is the task's or asked for, Frame rate 24 · 25 · 30 · 50 · 60 ·
Custom, Format, Quality or Quantization, Encoding folded: Preset, Codec, bitrate, Advanced; Name) and Other's form; the
footer (`ActionFooter`): "Checking the encoder…", greyed with the dry run's refusal, the output line ("1288 × 720 · 120
frames · 4.0 s · 1290 → 1288 px for H.264", "H.264 in software", "Narration is not recorded": EC-394, EC-401), Render; a
file kept on the footer's row, no block of its own: the info line says it ("Saved 1tqn_spin.mp4 · 0.9 MB"), the footer's
`dismiss` ends it (an `x`, "Clear the file": back to the output line), Save again is its `secondary` (muted), both drawn
only while there is a file (the file kept until cleared, the next Render or the view goes, EC-400). Why: the file, what
drops it and what saves it again read as one line, where the output line was; "Cancelled · nothing saved". v5's presets
(Balanced, Fast preview, High quality, Smooth motion) set the frame rate and the quality. Axis Custom is v5's free
vector (x, y, z in camera space). The form opens on `config.video.defaults`, every row they name, and sends its values
back as they are. A run's result is the plugin's (`video.last`): saved when it ends even if the view went meanwhile, and
shown by the next view with Save again and its `x`.

## v5's options

Each reachable (`_test/struct-v5.test.ts`, a test each): Animation select → Animation (the four, then Other); Camera
Spin duration, speed, axis → Length, Turns, Axis; Camera Rock duration, speed, angle, axis → Length, Swings, Angle,
Axis; Unwind assembly, Spin structure, Animate time → Other; State snapshots → Story (whole); State snapshot transition
→ Story (this step's animation); Animate trajectory mode, direction, duration → Mode, Direction, Pacing; Resolution →
the shared frame; Frame rate; Format; Codec → Encoding › Codec; Quality, Custom bitrate → Quality; presets → Encoding ›
Preset; Hardware acceleration, Codec profile, Keyframe interval, Transparency → Encoding › Advanced; the WASM
Quantization → Quality's place; Render, Save Animation, Clear → Render, Save again, the info line's `x`; the headless
`saveAnimation` → `video.export` headless (a canvas host and `videoExport({ backend: H264WasmBackend })`);
`customBackground` → the look's background.
