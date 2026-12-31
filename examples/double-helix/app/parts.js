/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The helix by the parts alone: the same scene, bundled with the page from npm.

// #region parts
import { background, color, focus, rotate, show, structure, tooltip } from '@molstar/parts-extension';
import { Parts } from '@molstar/parts-extension/parts';
import { createMount } from '@molstar/struct-viewer/mount';
// #endregion
import { blue, connect, orange, tip } from './article.js';

// (without Mol*'s axes and scale bar)
const off = { name: 'off', params: {} };
const settings = { overrides: { device: { cameraHelper: { axes: off, scale: off } } } };
const mount = createMount([Parts], { config: { settings } });

const view = mount('picture', [
  background('transparent'),
  tooltip(tip),
  structure(
    './1bna.bcif',
    rotate('x', 90),
    show('cartoon', 'nucleic', { color: blue }),
    color(orange, 'chain B'),
    focus('nucleic', { radius: 0, from: [1, 0, 0] }),
  ),
]);

export const shown = view.ready.then(async ({ ok, issues }) => {
  if (!ok) console.warn(issues);
  await connect(await view.plugin);
});
