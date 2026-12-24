/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { hasForeignResources, isMergedRenderObject } from '@molstar/graphics/gl/render-object';
import type { WebGPUContext } from '@molstar/graphics/gl/webgpu/context';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { WebGPU } from './webgpu-module.js';

/** Chains of `count` carbon atoms each, on a helix, `distance` Å apart along x, as PDB */
function chainsPdb(chains: number, count: number, distance: number) {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const lines: string[] = [];
  for (let c = 0; c < chains; ++c) {
    const chain = String.fromCharCode(65 + c);
    for (let i = 0; i < count; ++i) {
      const p = [c * distance + 2.3 * Math.cos(i * 1.75), 2.3 * Math.sin(i * 1.75), i * 1.5];
      const serial = String(c * count + i + 1).padStart(5);
      const residue = String(i + 1).padStart(4);
      lines.push(
        `ATOM  ${serial}  CA  ALA ${chain}${residue}    ${f(p[0])}${f(p[1])}${f(p[2])}  1.00  0.00           C`,
      );
    }
  }
  return `${lines.join('\n')}\nEND\n`;
}

describe.skipIf(!WebGPU.module)('GPU surfaces after the context is restored on WebGPU', () => {
  // two devices, each compiling its pipelines: a few seconds (medium)
  it('extracts merged GPU surfaces again on the new device after a release and restore, the image the same', {
    tags: ['medium'],
  }, async () => {
    const plugin = await HeadlessPluginContext.create(
      { webgpu: WebGPU.module! },
      DefaultPluginSpec(),
      { width: 64, height: 64 },
      { backend: 'webgpu' },
    );
    try {
      await plugin.init();
      const data = await plugin.builders.data.rawData({ data: chainsPdb(2, 24, 12), label: 'chains' });
      const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
      const model = await plugin.builders.structure.createModel(trajectory);
      const structure = await plugin.builders.structure.createStructure(model);
      const repr = await plugin.builders.structure.representation.addRepresentation(structure, {
        type: 'gaussian-surface',
        typeParams: { resolution: 0.5, tryUseGpu: true },
      });
      // the chains' surfaces in the vertex arena, merged: one object binding the arena's buffers
      const merged = () => repr.data!.repr.renderObjects.filter(isMergedRenderObject);
      expect(merged()).toHaveLength(1);
      const image = await plugin.getImageRaw({ width: 64, height: 64 });
      const graphics = plugin.canvas3d!.graphics as WebGPUContext;
      expect(graphics.takeErrors?.() ?? []).toEqual([]);

      const context = plugin.renderer.canvas3dContext!;
      const lost = new Promise<void>((resolve) => context.contextLost!.subscribe(() => resolve()));
      expect(context.release!()).toBe(true);
      await lost;
      expect(await context.restore!()).toBe(true);
      const restored = plugin.canvas3d!.graphics as WebGPUContext;
      expect(restored).not.toBe(graphics);
      const restoredImage = await plugin.getImageRaw({ width: 64, height: 64 });
      // the surfaces extracted again on the new device, not kept with the previous one's arena
      expect(merged()).toHaveLength(1);
      expect(hasForeignResources(merged()[0], restored)).toBe(false);
      // no buffer of the previous device bound
      expect(restored.takeErrors?.() ?? []).toEqual([]);
      expect(restoredImage.data).toEqual(image.data);
    } finally {
      plugin.dispose();
    }
  });
});
