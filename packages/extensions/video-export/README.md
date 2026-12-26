# @molstar/video-export-extension

Mol* extension that renders an animation frame by frame and encodes it as a video

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

Renders an animation frame by frame and encodes it as a video file, with a WebCodecs encoder and an H.264 WASM one.
Entries: `@molstar/video-export-extension` for the classic plugin, `/ui`, `/struct-plugin` and `/struct-viewer` for
Struct*, and `/frames` for an app with frames of its own, which needs no viewer.

## Install

For the classic plugin:

```sh
npm install @molstar/video-export-extension@dev @molstar/core@dev @molstar/graphics@dev @molstar/engine@dev @molstar/engine-headless@dev @molstar/plugin-ui-v5@dev
```

The packages an entry uses are peers: install them at the same version, so the app has one copy of each. All but
`@molstar/core` are optional, as each entry needs its own:

| Entry                                | Packages                                                                                                |
| ------------------------------------ | ------------------------------------------------------------------------------------------------------- |
| `/frames`, `/backend`, `/backends/*` | `@molstar/core`                                                                                         |
| `.`, `/ui`, `/controls`, `/encoder`  | `@molstar/core`, `@molstar/graphics`, `@molstar/engine`, `@molstar/plugin-ui-v5`, `react`               |
| `/headless`                          | those and `@molstar/engine-headless`                                                                    |
| `/struct-plugin`, `/struct-viewer`   | `@molstar/core`, `@molstar/graphics`, `@molstar/struct-plugin`, `@molstar/struct-viewer`, `@molstar/ui` |

## Frames of your own

`@molstar/video-export-extension/frames` needs `@molstar/core` only:

```sh
npm install @molstar/video-export-extension@dev @molstar/core@dev
```

`encodeFrames` asks for each frame at its time: a canvas, an `ImageBitmap`, a `VideoFrame` or RGBA bytes, of the video's
size. A canvas goes to the encoder without a copy to the CPU where the encoder takes it so. Hand a WebGL or WebGPU
canvas over in the task that drew it: return it, or give it to `add`, with no wait after the drawing (a timer, an
animation frame, `onSubmittedWorkDone`). Its picture is taken there and then; later the browser may have cleared it, and
the frame is empty.

```ts
import { encodeFrames } from '@molstar/video-export-extension/frames';

/** Four seconds of a canvas the app draws itself, as an MP4 file. */
export async function recordCanvas(
  canvas: HTMLCanvasElement,
  draw: (seconds: number) => void,
  onProgress?: (done: number, count: number) => void,
  signal?: AbortSignal,
) {
  const video = await encodeFrames({
    width: canvas.width,
    height: canvas.height,
    fps: 30,
    count: 120,
    quality: 'high',
    frame: ({ time }) => {
      draw(time);
      return canvas;
    },
    onProgress,
    signal,
  });
  return new File([video.data], `turn.${video.extension}`, { type: video.mimeType });
}
```

`format`, `codec`, `quality` and `settings` choose the file; one the browser cannot encode at the size is refused before
the first frame, and what its encoder has no equivalent for is named in the result's `unused`. H.264, the codec of an
MP4 unless another is given, takes even sides. `openVideo` takes the frames from a loop of your own (`add`, `finish`,
`dispose`).

A `VideoFrame` is closed for you. An `ImageBitmap` is yours to close; with `closeFrames: true`, `encodeFrames` closes
each once it is encoded, also when the video fails or is stopped.

Bytes are an array of their own for each frame: the encoder may take the buffer, which leaves the array empty. To reuse
one, give a copy (`bytes.slice()`).

Without WebCodecs, give the H.264 WASM encoder and the frames as bytes:

```ts
import { H264WasmBackend } from '@molstar/video-export-extension/backends/h264-wasm';
import { encodeFrames } from '@molstar/video-export-extension/frames';

/** Frames as RGBA bytes, encoded where there is no WebCodecs (Node): H.264 in WebAssembly. */
export function encodePixels(frames: Uint8Array[], width: number, height: number) {
  return encodeFrames({
    width,
    height,
    fps: 10,
    count: frames.length,
    backend: H264WasmBackend,
    frame: ({ index }) => frames[index],
  });
}
```

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/extensions/video-export>
- Licence: MIT
