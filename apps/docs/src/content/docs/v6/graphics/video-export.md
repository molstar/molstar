---
title: Video export
description: 'Export an animation as a video: what each setting does and costs, which settings are fastest at the quality you see in the viewer, and how to call the export from code.'
---

The video export (`@molstar/video-export-extension`, `packages/extensions/video-export`) renders an animation frame by
frame at a fixed size and encodes it in the browser with WebCodecs (through Mediabunny), with a WebAssembly H.264
encoder as a fallback. The viewer's video controls and Prism's export both use it.

## Settings and what they cost

| Setting                 | Default               | What it changes                                                                                                                               |
| ----------------------- | --------------------- | --------------------------------------------------------------------------------------------------------------------------------------------- |
| Frame rate              | 30                    | Frames per second of animation: rendering and encoding work grow with it, the animation's duration stays.                                     |
| Antialiasing samples    | 2 (4 samples a frame) | Renders of the scene averaged per frame: each step about doubles the rendering. 2 matches what the viewer shows once the camera stands still. |
| Illumination iterations | the screenshot's      | With illumination on: path-tracing iterations per frame; each step about doubles the rendering, fewer is noisier.                             |
| Format and codec        | MP4, H.264            | H.264 plays almost everywhere; H.265, VP9 and AV1 make smaller files where the browser can encode them.                                       |
| Quality                 | High                  | The file's size and the codec's loss; no effect on the time.                                                                                  |
| Hardware acceleration   | Automatic             | A hardware encoder where the device has one for the codec (faster), else the encoder's own choice.                                            |
| Encoding mode           | Quality               | Realtime asks the encoder to keep pace with live video; it made no difference for H.264 where measured.                                       |

Prism's export (Export › Image › Animation, or `video.export`) has the format, codec, quality and frame rate; its codec
is "Automatic" by default, the format's first the browser can encode at the video's size and frame rate (H.264 for MP4,
VP8 for WebM). At sizes past the hardware's limits some codecs have no encoder: at 7680×4320, where measured, no H.264.

While the export runs, its progress says about how much time is left, at the pace of the frames so far.

## The fastest settings

The viewer draws one sample a frame while the camera moves and adds samples while it stands still (temporal
multi-sampling, 4 samples by default). An export at antialiasing samples 0 matches the moving view; the default, 2,
matches the settled one. On the hardware measured, the default is only a little slower than 0, so 0 is worth it for
quick previews only. Lower antialiasing samples and the frame rate are what shorten an export; the codec and quality
mostly change the file.

Measured at 1920×1080 (an RTX 4070 Ti; a protein as cartoon and ball-and-stick with the default postprocessing), ms a
frame:

| Settings                                | WebGL2 | WebGPU |
| --------------------------------------- | ------ | ------ |
| Antialiasing samples 0, H.264, hardware | 11.9   | 7.0    |
| Antialiasing samples 2 (default), H.264 | 13.1   | 7.5    |
| Antialiasing samples 4 (a screenshot's) | 17.6   | 11.4   |

On WebGPU each frame goes from the GPU to the encoder without a copy to the CPU; on WebGL it is read back first, which
is most of the difference between the two.

## From code

```ts
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { Task } from '@molstar/core/task';
import { AnimateCameraSpin } from '@molstar/engine/state/animation/built-in/camera-spin';
import { encodeVideoAnimation } from '@molstar/video-export-extension/encoder';
import { MediabunnyBackend } from '@molstar/video-export-extension/backends/mediabunny';

const video = await plugin.runTask(
  Task.create('Export a video', (runtime) =>
    encodeVideoAnimation(plugin, runtime, {
      animation: {
        definition: AnimateCameraSpin,
        params: { durationInMs: 4000, speed: 1, axis: Vec3.create(0, -1, 0) },
      },
      width: 1920,
      height: 1080,
      // the part of the image encoded (the screenshot's crop: `viewportScreenshot.getSizeAndViewport()`)
      viewport: { x: 0, y: 0, width: 1920, height: 1080 },
      fps: 30,
      backend: MediabunnyBackend,
      // the backend's settings; omitted values take their defaults (H.264, High, hardware where available)
      backendParams: { container: 'mp4' },
      pass: plugin.helpers.viewportScreenshot!.imagePass,
      // antialiasing samples: 2^level renders a frame (the video panel's `DefaultVideoSampleLevel`, 2); 0 for one;
      // omitted, the pass's own (the screenshot's)
      sampleLevel: 2,
    }),
  ),
);
// video.data: the file's bytes, video.mimeType, video.extension
```

## Frames of your own

An app that draws its own frames makes a video with `@molstar/video-export-extension/frames`: no plugin and no viewer,
`@molstar/core` is the only peer it needs. `encodeFrames` asks for each frame at its time:

```ts
import { encodeFrames } from '@molstar/video-export-extension/frames';

const video = await encodeFrames({
  width: canvas.width,
  height: canvas.height,
  fps: 30,
  count: 120,
  frame: ({ time }) => {
    draw(time);
    return canvas;
  },
  onProgress: (done, count) => showProgress(done / count),
  signal: controller.signal,
});
// video.data: the file's bytes, video.mimeType, video.extension; video.unused: chosen settings the encoder cannot keep
```

- A frame is a canvas, an `ImageBitmap`, a `VideoFrame` or RGBA bytes, of the video's size. H.264, the codec of an MP4
  unless you choose another, takes even sides.
- `format`, `codec`, `quality` and `settings` (a bitrate, a keyframe interval, transparency) choose the file; one the
  browser cannot encode is refused before the first frame.
- An `ImageBitmap` is yours to close, or `encodeFrames`' with `closeFrames: true`. Bytes are a new array for each frame:
  the encoder may take their buffer.
- `openVideo` is the same with a loop of your own: `add` the frames, `finish`, `dispose`.
- Without WebCodecs, give `backend: H264WasmBackend` (`@molstar/video-export-extension/backends/h264-wasm`).

<!-- prettier-ignore-start -->
:::caution[Work in progress]
v6 is in development: the APIs on this page may change between pre-releases.
:::
<!-- prettier-ignore-end -->
