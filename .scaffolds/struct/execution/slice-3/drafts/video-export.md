# Draft: video export, the entry for extensions.md › The supported extensions

A draft for Gate 0 (slice-3, plan.md). Agreed, it replaces the short "Video export" entry of extensions.md › The
supported extensions, its EC lines go into edge-cases.md, and the place and spec changes below go with the VIDEO lane.

#### Video export — planned, F-EXT-VIDEO-1 (with F-EXPORT-10, F-ANIM-3, EC-309)

- **Adds** (plugin part, `@molstar/video-export-extension/struct-plugin`, lazy):
  - `video.export { animation, params?, length?, fps, format, quality, encoding?, name?, frame?, dryRun? }`: renders the
    animation frame by frame at `fps` on the held clock (below) and encodes it; an output (not a step, F-EXPORT-7),
    `holds: true`, cancellable by its signal only (no `video.cancel`: the task's Cancel and the footer's abort the run).
    `frame` is the shared frame's request (`size`, `crop`, `overlays`), default the export model's. Result
    `{ file, width, height, frames, seconds, bytes }`; the file goes to the files port. `dryRun` returns the plan
    (`{ width, height, frames, seconds, codec }`) or the refusal, as `export.image`'s does: what the footer greys with.
  - `video.encoders { width, height, fps }` (read, not a step): the formats and codecs this platform encodes at that
    size and rate, each with its reason when not; cached by its arguments for the session.
  - Registry: nothing new. The animations are the engine's exportable ones (`isExportable`) as providers
    (`animation:<name>`, F-ANIM-3), and the plugin's Story and Trajectory (below).
- **Place**: Export output **Animation** (`video-export.output.animation`, icon `clapperboard`), the other side of
  Image | Animation. Its constraints: `evenSize` for H.264 and H.265, `alpha` only for VP9 in WebM or MKV, `maxFrames`
  `config.video.maxFrames`. Nothing else: no toolbar item (the toolbar's export button and mod+E reach the tab; the
  command menu's "Export a video…" runs `view.export { output: 'video-export.output.animation' }`).
- **UI**, under the shared frame (the preview with its crop, Resolution, Axes, Scale, Legend: the image's, kept when
  the switch flips; Format, Transparent and Name are each output's own):

```
│ [ ▣ Image  |  ▶ Animation ]          │
│ ┌ the preview, the crop (shared) ──┐ │
│ Resolution   Full HD             ▾   │   shared with Image
│ Axes ( )  Scale ( )  Legend ( )      │   shared
│ Animation    Spin                ▾   │   Spin · Rock · Story · Trajectory │ Other ▸
│ Turns 1   Length 4 s   Axis ↻ up ▾   │   the animation's own params, one form
│ Frame rate   30 fps              ▾   │   24 · 25 · 30 · 50 · 60 · Custom
│ Format       MP4 (H.264)         ▾   │   MP4 · WebM · MOV · MKV, each with its default codec
│ Quality      High                ▾   │   Low · Medium · High · Very high · Custom bitrate
│ ▸ Encoding                           │   preset, codec, bitrate, advanced (folded)
│ Name         1tqn_spin               │
│ 1920 × 1080 · 120 frames · 4.0 s   Render │  Render: the accent
```

  - **The four tasks** (Animation's first four; each greyed with its reason when it cannot play, EC-392):
    - **Spin** (a turntable): the camera turns about the view's vertical axis through the target; Turns (1–10),
      Length, Axis (up, right, forward; a vector under Custom), Direction. Frames sample `[0, 1)` of the turn, so the
      file loops without a doubled frame.
    - **Rock**: Angle (± degrees), Swings (1–10), Length, Axis. Ends where it began.
    - **Story** (the snapshots feature, a story of one step or more): Steps, the whole story (each step for its
      duration, its transition played) or this step's animation (the current step's transition); played through the
      story model on the held clock, as the playback bar plays it (views.md, Playback bar). Length is the story's, shown
      read-only; a looping transition asks for a Length (EC-393).
    - **Trajectory** (the trajectory or particles feature, one with more than one frame): Pacing, a frame per video
      frame (Length = frames ÷ fps) or a Length the frames fill; Mode (once, loop, palindrome), Direction (forward,
      backward); Structures (all with frames, or one). Each frame waits for its data (no frame is skipped, EC-111 does
      not apply).
  - **Other** (after a separator): every other exportable provider, its own params in the one form (the engine's:
    Spin structure, Unwind assembly, Time; an extension's).
  - **The footer**: the output line (size, frames, seconds; "1290 → 1288 px for H.264" when rounded, EC-394), Render
    greyed with the dry run's refusal or the encoder check's reason (async; "Checking the encoder…" meanwhile). Render
    runs `video.export`. Done: "Saved 1tqn_spin.mp4 · 4.2 MB" with **Save again** and ✕ (the file kept until ✕, the
    next Render or the tab closes, EC-400).
- **The task**: holds the app (`StructCommand.holds`), so past `viewerSpec.busy.showAfterMs` (1,000) the busy overlay
  shows it: its label "Rendering frame 120 of 300", then "Finishing the file"; its progress (frames done of N) and
  Cancel. Before that the status line's pill, past `config.reporting.tasks.showAfterMs` (500). Cancelled: "Cancelled ·
  nothing saved". Its run takes the export lane once (one export at a time, EC-194, EC-197).
- **The run** (`video.export`), in order: resolve the frame once (the image path's plan, size rounded to the
  encoder's, EC-394), check the encoder, hold the clock and the canvas, set the animation at its start, then for each
  frame: step the clock by 1000 / fps, settle (frames on), render the frame as `rgba` through the image path's
  renderer, add it to the encoder; finish; save; restore (below). A frame never waits for the screen (EC-309: the same
  frames on every run).
- **After the run**: the scene, the camera, the story's step and the trajectory's frames are as they were before
  Render, whether it finished, failed or was cancelled (EC-397). No history entry, no status message but the result's.
- **Headless**: the same command in Node with a canvas host; the encoder from the composition (`VideoExport({
  backend })`: the WebCodecs one by default, the H.264 WASM one where there is none, MP4 only, its Quantization
  (10–51, 18) the Quality's place).
- **Lazy**: the stub declares both commands with their params' shapes, the output place and its label; the extension
  loads when the Animation side is first shown or a command runs; the encoder library is a chunk of its own, loaded by
  the first `video.encoders`.
- **Mock**: none; the story `Struct*/Extensions/Video export` (each task, the footer's states, the overlay, narrow)
  comes with the VIDEO lane.

**In the specs**: video-export › `_spec` (the commands, the run, the restore, the defaults); viewer › Export (Outputs:
the shared frame drawn for every output); plugin › Ports (the held clock); plugin › Canvas › Image (the frame
renderer); plugin › Canvas › Animation (providers, F-ANIM-3).

### Defaults

| Item | Default | Why |
|---|---|---|
| animation | Story when the scene has a story; else Trajectory when a structure has frames; else Spin | the movie of what is loaded |
| Spin | 1 turn, 4 s, the view's up axis, counter-clockwise seen from above | the source exporter's (4 s, 1 turn, (0, -1, 0)) |
| Rock | ±10°, 1 swing, 4 s, the up axis | the source exporter's |
| Story | the whole story, each step its own duration (none: the list's delay) | a story played as written |
| Trajectory | a frame per video frame, once, forward, every structure with frames | each model frame shown once, none skipped |
| Other providers | their own params' defaults | |
| frame rate | 30 fps (1–120; picks 24, 25, 30, 50, 60) | plays everywhere |
| format, codec | MP4, H.264 (else the first that encodes: VP8, VP9, H.265, AV1, ProRes) | the most players |
| quality | High (the encoder picks the bitrate); Custom bitrate 8 Mbps, variable | the source exporter's |
| keyframe interval | 2 s | the source exporter's |
| hardware acceleration | Automatic | |
| size | the shared frame's (Viewport), rounded down to even sides for H.264 and H.265 | most players need even sides |
| crop | a drawn crop: that box, every frame; Auto-crop: the whole frame (EC-396) | content moves; a crop found per frame would jump |
| transparency | opaque (the look's background); VP9 in WebM or MKV with Keep: transparent | only that codec carries alpha |
| name | `<entries>_<animation>`, the extension the format's (`1tqn_spin.mp4`) | |
| `config.video.maxFrames` | 18,000 (10 min at 30 fps) | the file is held in memory until saved |

Dark: as the image side; the preview keeps the picture's background. Narrow (the sheet): the same form, the footer
pinned.

### Edge cases (EC lines to add)

| EC | Area | Case | Handling | Feature |
|---|---|---|---|---|
| EC-392 | video | An animation that cannot play now (no story, one frame, Unwind with nothing to unwind) | Greyed in the select with its reason; `video.export` `blocked` naming it | F-EXT-VIDEO-1 |
| EC-393 | video | An animation with no length (a looping transition, a story of zero duration, a provider of unknown length) | The Length field shown and required; without it `invalid` ("This animation has no length of its own: give one") | F-EXT-VIDEO-1 |
| EC-394 | video | A size the encoder refuses (odd sides, past its level, past `maxFrames`) | Odd sides rounded down for H.264 and H.265, said in the line; past the codec's limit Render greyed with the codec's reason and "try a smaller size or another codec"; past `maxFrames` `invalid` with the bound | F-EXT-VIDEO-1, F-EXPORT-3 |
| EC-395 | video | Transparent asked where the codec has no alpha | Rendered opaque on the look's background; the Transparent row offered only for VP9 in WebM or MKV | F-EXT-VIDEO-1 |
| EC-396 | video | Auto-crop with an animation | The whole frame; a drawn crop is fixed for every frame; the line says which | F-EXT-VIDEO-1, F-EXPORT-5 |
| EC-397 | video | Cancel, a failure or a lost context mid-run | The encoder disposed, nothing saved; the scene, camera, step and frames restored; "Cancelled · nothing saved" or the failure (`struct.video.failed`, `struct.video.context-lost`) | F-EXT-VIDEO-1, F-EXPORT-7 |
| EC-398 | video | The scene changed during the run (a host's command, streamed data) | Recorded as it comes (the person cannot: the app is held); a story step that fails to apply fails the run naming the step | F-EXT-VIDEO-1 |
| EC-399 | video | A hidden page or a paused clock during the run | The held clock steps without the screen's frames: rendering goes on (slower in a background tab); settle never waits for a frame | F-EXT-VIDEO-1, EC-309 |
| EC-400 | video | A download that fails or is blocked; a large file | The file kept with Save again until ✕, the next Render or the tab closes; its size in the line | F-EXT-VIDEO-1 |
| EC-401 | video | A story with narration (audio links) | Recorded silent; the line says "Narration is not recorded" | F-EXT-VIDEO-1 |

EC-197 gains: no encoder on the platform (no WebCodecs): Animation's Render greyed "This browser cannot encode video";
a host composes the WASM encoder.

### What the plugin and the viewer gain

- **A held clock** (plugin › Ports): a run takes the clock (`clock.hold()` → a stepper; the DOM clock's own frames
  ignored until released, released on every outcome). Why: a story and a trajectory play on the clock port; stepping
  it is the only way they render frame-exact.
- **A frame renderer below `export.image`** (plugin › Canvas › Image): the plan resolved once, the export's image pass
  kept, a frame read as `rgba` on demand, overlays drawn in. Why: a run holding the export lane cannot run
  `export.image` per frame (it would wait behind itself), and per-frame resolve and queue are waste.
- **Animation providers** (F-ANIM-3, `models.animation`): not built; until they are, the extension plays the engine's
  animations through its engine hook, on the held clock.
- **The shared frame** (viewer › Export): the Image body splits into the frame (preview, crop, Resolution, Axes,
  Scale, Legend) and the output's options; today a picked output replaces the whole body. `view.export` gains `output`.

### What the engine package lacks

- **The loop is the engine's**: `encodeVideoAnimation` plays through the engine's animation manager and loop and reads
  the screenshot helper's pass; the plugin's story and trajectory play on its clock and its frames take the image path.
  So the plugin part writes its own loop and reuses the backends (`VideoRendererBackend`, `resolveVideoParams`).
- **No signal**: cancel is the engine task's runtime only (the plugin's loop checks its signal between frames).
- **Even sides per codec**: the WebCodecs backend reports `dimensionAlignment` 1 while H.264 needs even sides; the
  constraint belongs on the codec.
- **No largest size**: the encoder check is yes or no; a refusal cannot say what would fit.
- **The whole file in memory** (`BufferTarget`): no streaming to the files port; hence `maxFrames`.
- **No audio track** (narration, EC-401).
- **Its entry is a behavior with a React panel** (`index.ts`, `ui.tsx`): the two Struct\* entries are new.

### Asks

1. **The Animation select**: the four tasks first, the other providers after a separator (recommended), or one flat
   list of every exportable animation as the source exporter had.
2. **The default animation by what is loaded** (Story, else Trajectory, else Spin) (recommended), or always Spin.
3. **Spin's length**: the source's 4 s a turn (recommended: fidelity), or 8 s (a slower turntable).
4. **Trajectory's pacing**: a frame per video frame, once (recommended: no frame skipped or doubled), or the source's
   5 s loop.
5. **Auto-crop with an animation**: the whole frame (recommended), or the box of the scene's bounding sphere for Spin
   and Rock (rotation keeps it) and the whole frame for the rest.
6. **After the run**: the scene restored to before Render (recommended: an export changes nothing), or left at the
   last frame as the source exporter did.
7. **Delivery**: saved when done, with Save again (recommended: one press), or the source's Render then Save.
8. **Narration**: silent now, an audio track an engine addition later (recommended), or in this slice.

### Notes (sources; never cited from code)

- Read: the engine package `packages/extensions/video-export/` (`encoder.ts`, `backend.ts`, `backends/`,
  `controls.ts`, `ui.tsx`, `headless.ts`), the engine's animations (`packages/plugin/core/src/state/animation/`),
  Prism's video export (`prism-viewer*.ts`: defaults 30 fps, MP4, High, a crop never found per frame, even sides).
- **v5's options, each mapped**: Animation select → Animation (the four, then Other); each animation's params → its
  form (Camera Spin duration, speed, axis → Length, Turns, Axis; Camera Rock duration, speed, angle, axis → Length,
  Swings, Angle, Axis; Unwind assembly duration, play once, target; Spin structure duration; Animate time duration;
  State snapshots → Story, whole; State snapshot transition → Story, this step's animation; Animate trajectory and
  particle trajectory mode, direction, duration fixed, computed (target fps), sequential (max fps) → Trajectory's
  Mode, Direction, Pacing: fixed is a Length, computed is a frame per video frame at its rate, sequential is
  computed (no length of its own, EC-393)); Resolution (the screenshot helper's size and crop) → the shared frame;
  Frame rate → Frame rate; Format MP4, WebM, MOV, MKV → Format; Codec H.264, H.265, VP8, VP9, AV1, ProRes →
  Encoding › Codec; Quality low … very high, Custom bitrate (Mbps, variable or constant) → Quality; presets Balanced,
  Fast preview, High quality, Smooth motion → Encoding › Preset; Hardware acceleration, Codec profile, Keyframe
  interval, Transparency (VP9 WebM/MKV) → Encoding › Advanced; the WASM backend's Quantization → Quality where that
  encoder is composed; Render → Render; Save Animation → Save again; Clear → ✕; the headless `saveAnimation` →
  `video.export` headless; the encoder's `customBackground` → the look's background (not a separate option).
