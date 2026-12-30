---
title: Headless rendering
description: 'Render Mol* images in Node with @molstar/engine-headless and its optional native backends.'
---

`@molstar/engine-headless` runs a plugin in Node, without a DOM, and renders it to images. The graphics come from native
modules that you install and pass in; they are optional peers, so nothing native is installed unless you ask:

| Module    | For                                               |
| --------- | ------------------------------------------------- |
| `gl`      | the WebGL backend (the default)                   |
| `webgpu`  | the WebGPU backend (Dawn's Node bindings)         |
| `pngjs`   | PNG output                                        |
| `jpeg-js` | JPEG output                                       |
| `canvas`  | text labels in Node, for the `mvs-render` command |

```sh
npm install @molstar/engine-headless@dev @molstar/engine@dev @molstar/core@dev gl pngjs jpeg-js
```

`gl` builds from source where it has no prebuilt binary for your platform and Node version, which needs the platform's
build tools.

```ts
import fs from 'node:fs';
import jpegjs from 'jpeg-js';
import pngjs from 'pngjs';
import { setFSModule } from '@molstar/core/util/data-source';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { loadNativeModule } from '@molstar/engine-headless/native';
import { STYLIZED_POSTPROCESSING } from '@molstar/engine-headless/screenshot';

setFSModule(fs); // lets the plugin read file:// URLs

const gl = loadNativeModule('gl');
const plugin = new HeadlessPluginContext({ gl, pngjs, 'jpeg-js': jpegjs }, DefaultPluginSpec(), {
  width: 800,
  height: 800,
});
await plugin.init();

const data = await plugin.builders.data.download({
  url: 'https://www.ebi.ac.uk/pdbe/entry-files/download/1cbs.bcif',
  isBinary: true,
});
const trajectory = await plugin.builders.structure.parseTrajectory(data, 'mmcif');
await plugin.builders.structure.hierarchy.applyPreset(trajectory, 'default');

await plugin.saveImage('1cbs.png');
await plugin.saveImage('1cbs-large.jpg', { width: 1600, height: 1200 });
await plugin.saveImage('1cbs-stylized.png', undefined, STYLIZED_POSTPROCESSING);
await plugin.saveStateSnapshot('1cbs.molj');
plugin.dispose();
```

`loadNativeModule` is a `require` with a message that says what to install when the module is missing; passing your own
`require('gl')` works the same. Besides `saveImage`, the context has `getImageRaw`, `getImagePng` and `getImageJpeg`.

For the WebGPU backend, pass the `webgpu` module and create the context with `HeadlessPluginContext.create`, which waits
for the device:

```ts
import * as webgpu from 'webgpu';

const plugin = await HeadlessPluginContext.create(
  { webgpu, pngjs },
  DefaultPluginSpec(),
  { width: 800, height: 800 },
  { backend: 'webgpu' },
);
await plugin.init();
```

On WebGPU the smoothed colors of a surface differ a little each time it is made, mostly by a few levels of 255: the
smoothing samples every second or third vertex, and the GPU puts them in another order each time. To compare images to
the bit, sample every vertex with the representation's
`smoothColors: { name: 'on', params: { resolutionFactor: 2, sampleStride: 1 } }`, or turn smoothing off.

Video is not part of this package: `VideoHeadlessPluginContext` in `@molstar/video-export-extension/headless` renders
animations ([Video export](/docs/v6/library/video-export/)).
