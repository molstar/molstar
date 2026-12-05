/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { createCanvas3DComposition } from '@molstar/graphics/canvas3d/composition';
import { createPlaneHost } from './plane-host.js';
import { createViewer } from './viewer.js';

// A plane under the molecule drawn by the host's own WebGL or WebGPU code into Mol*'s frame, at `afterOpaque`: in
// the scene's colour and opaque depth, so the molecule and the plane hide each other as one scene, and SSAO, outlines,
// fog and antialiasing go over both.

async function main() {
  const container = document.getElementById('app') as HTMLDivElement;
  const { canvas3d, structure } = await createViewer(container, '1cbs');
  const composition = createCanvas3DComposition(canvas3d);
  const host = createPlaneHost(composition.raw);
  document.getElementById('status')!.textContent = `drawn with ${composition.raw.backend}`;

  // a square through the molecule's lower part, twice its size, in the world's frame
  const { center: c, radius: r } = structure.boundary.sphere;
  const y = c[1] - 0.5 * r;
  const corners = [
    [c[0] - 2 * r, y, c[2] - 2 * r],
    [c[0] + 2 * r, y, c[2] - 2 * r],
    [c[0] + 2 * r, y, c[2] + 2 * r],
    [c[0] - 2 * r, y, c[2] + 2 * r],
  ];
  const color = [0.55, 0.65, 0.75, 1];
  // in the linear colour space (the Natural and HDR light modes) the scene's colour holds linear light: the colour
  // decoded from sRGB, or the plane shows washed out
  const decode = (c: number) => (c <= 0.04045 ? c / 12.92 : ((c + 0.055) / 1.055) ** 2.4);
  const linearColor = [...color.slice(0, 3).map(decode), color[3]];

  canvas3d.frameStarted.subscribe(() => host.newFrame());
  // called synchronously while the frame records, once a sample and an eye, with that sample's camera
  composition.setLayer('afterOpaque', (draw) => host.quad(draw, corners, draw.linear ? linearColor : color));
}

main().catch((e) => {
  document.getElementById('status')!.textContent = String(e);
  console.error(e);
});
