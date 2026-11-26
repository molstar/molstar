/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The the canvas design's code mocks: the look (committed), the device (a preference), the camera, one image path in the
// browser and in Node, the export card's dry run, an animation stepped by the clock port. Imports are the package's; `../api/index.js` holds only what it lacks (the viewer, `loci`, stock formats).

import { type StructPlugin } from '@molstar/struct-plugin';
import { manualClock } from '@molstar/struct-plugin/testing';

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

  // The export card's check: resolved, not rendered.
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
