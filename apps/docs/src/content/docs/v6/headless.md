---
title: Headless rendering and command-line tools
description: 'Render Mol* images in Node with @molstar/plugin-headless and its optional native backends, and the mvs-render, cif2bcif and cifschema commands.'
---

## A plugin in Node

`@molstar/plugin-headless` runs a plugin in Node, without a DOM, and renders it to images. The graphics come from native
modules that you install and pass in; they are optional peers, so nothing native is installed unless you ask:

| Module    | For                                               |
| --------- | ------------------------------------------------- |
| `gl`      | the WebGL backend (the default)                   |
| `webgpu`  | the WebGPU backend (Dawn's Node bindings)         |
| `pngjs`   | PNG output                                        |
| `jpeg-js` | JPEG output                                       |
| `canvas`  | text labels in Node, for the `mvs-render` command |

```sh
npm install @molstar/plugin-headless@dev @molstar/plugin@dev @molstar/core@dev gl pngjs jpeg-js
```

`gl` builds from source where it has no prebuilt binary for your platform and Node version, which needs the platform's
build tools.

```ts
import fs from 'node:fs';
import jpegjs from 'jpeg-js';
import pngjs from 'pngjs';
import { setFSModule } from '@molstar/core/util/data-source';
import { DefaultPluginSpec } from '@molstar/plugin/default-spec';
import { HeadlessPluginContext } from '@molstar/plugin-headless/context';
import { loadNativeModule } from '@molstar/plugin-headless/native';
import { STYLIZED_POSTPROCESSING } from '@molstar/plugin-headless/screenshot';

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

Video is not part of this package: `VideoHeadlessPluginContext` in `@molstar/video-export-extension/headless` renders
animations ([Video export](/docs/v6/graphics/video-export/)).

## Command-line tools

The commands are packages of their own. Install one in a project and run it with `npx`.

### mvs-render

Renders MolViewSpec files (`.mvsj`, `.mvsx`) to PNG or JPEG images. It needs `gl` and `canvas`:

```sh
npm install @molstar/mvs-render-cli@dev gl canvas
npx mvs-render -i 1cbs.mvsj -o 1cbs.png --size 800x600
```

| Argument                | What                                                           |
| ----------------------- | -------------------------------------------------------------- |
| `-i`, `--input`         | one or more `.mvsj` or `.mvsx` files                           |
| `-o`, `--output`        | one output path per input; `.png` or `.jpg`                    |
| `-s`, `--size`          | `{width}x{height}`                                             |
| `-m`, `--molj`          | also save the Mol\* state (`.molj`) beside each image          |
| `-n`, `--no-extensions` | do not apply Mol\*'s MVS loading extensions, only the standard |

### cif2bcif

Converts CIF to BinaryCIF and back:

```sh
npm install @molstar/cif2bcif-cli@dev
npx cif2bcif 1cbs.cif 1cbs.bcif
```

The arguments, the config file and the filter file are as in v5: see
[Convert CIF to BinaryCIF](/docs/v5/data-access-tools/convert-to-bcif/).

### cifschema

Generates a schema from a CIF dictionary (mmCIF, CCD, BIRD, SF or CIF core presets), as TypeScript for Mol\* or as JSON:

```sh
npm install @molstar/cifschema-cli@dev
npx cifschema --preset mmCIF --out mmcif.ts
```

`npx cifschema --help` lists the options. The generated TypeScript imports `@molstar/core/data` (`--moldataImportPath`
to change it).
