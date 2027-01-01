/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The helix by a canvas and commands: the smallest of the three, said step by step.

import { createStructCanvas } from '@molstar/struct-viewer/canvas';
import { blue, connect, orange, tip } from './article.js';

// #region canvas
const canvas = await createStructCanvas('picture', {
  loads: [{ kind: 'url', url: './1bna.bcif' }],
  background: 'transparent',
  scroll: 'page',
  tooltip: tip,
});
await canvas.loaded;
// #endregion

// #region canvas-look
const run = (id, args) => canvas.plugin.commands.run(id, args);
await run('contents.set-visibility', { structure: '1BNA', target: 'water', visible: false });
await run('representation.color', { target: 'A', color: blue });
await run('representation.color', { target: 'B', color: orange });
// (it is seen from its end: turned upright, as large as it fits)
const { value: seen } = await run('camera.snapshot', {});
const [x, y, z] = seen.target;
await run('camera.set', { camera: { position: [x + 62, y, z], up: [0, 0, -1] }, durationMs: 0 });
// #endregion

// (without Mol*'s axes and scale bar)
const off = { name: 'off', params: {} };
await run('settings.set', { area: 'device', values: { cameraHelper: { axes: off, scale: off } } });
export const shown = connect(canvas.plugin);
