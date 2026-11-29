/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { now } from '@molstar/core/util/now';
import { Color } from '@molstar/core/util/color';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { EveryLoci } from '@molstar/model/model/loci';
import { DefaultPluginSpec } from '@molstar/plugin/default-spec';
import type { WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

// The highlight's second tone (a marker's bit 4, `marker-action.ts`) drawn on WebGPU: in the renderer's
// `highlightSecondaryColor` where neither the highlight nor the select is; a highlight over it reads as the highlight,
// a select as today. Both paths: a whole object's status (the uniform) and a part of it (the marker texture).

/** a grid of atoms, one chain */
const GridPdb = `${Array.from({ length: 24 }, (_, i) => {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const [x, y] = [(i % 4) * 2.5, Math.floor(i / 4) * 2.5];
  return `ATOM  ${String(i + 1).padStart(5)}  CA  ALA A${String(i + 1).padStart(4)}    ${f(x)}${f(y)}${f(0)}  1.00  0.00           C`;
}).join('\n')}\nEND\n`;

const Size = 64;

/** The marks over a grid of spheres, on the material's tint (`marking` off) or the marking pass's fill and edges */
async function checkTones(marking: boolean) {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
  if (typeof ImageData === 'undefined') {
    vi.stubGlobal(
      'ImageData',
      class {
        constructor(
          readonly data: Uint8ClampedArray,
          readonly width: number,
          readonly height: number,
        ) {}
      },
    );
  }
  try {
    await plugin.init();
    const data = await plugin.builders.data.rawData({ data: GridPdb, label: 'grid' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = await plugin.builders.structure.createStructure(model);
    await plugin.builders.structure.representation.addRepresentation(structure, {
      type: 'spacefill',
      color: 'uniform',
      colorParams: { value: Color(0x808080) },
    } as never);
    const canvas = plugin.canvas3d!;
    canvas.setProps({
      multiSample: { ...canvas.props.multiSample, mode: 'off' },
      renderer: {
        ...canvas.props.renderer,
        colorMarker: true,
        backgroundColor: Color(0x000000),
        highlightColor: Color(0xff0000),
        highlightSecondaryColor: Color(0x0000ff),
        selectColor: Color(0x00ff00),
        highlightStrength: 1,
        selectStrength: 1,
        dimStrength: 0,
      },
    });
    let time = now();
    const frame = async () => {
      canvas.requestDraw();
      canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
      await canvas.graphics.resources.pending.whenReady();
      return (await (canvas.graphics as WebGPUContext).readDrawingBuffer()).data;
    };
    /** the summed red, green and blue of the drawn (non-black) pixels, after a few frames */
    const sums = async () => {
      for (let i = 0; i < 2; ++i) await frame();
      const px = await frame();
      const s = [0, 0, 0];
      for (let o = 0; o < px.length; o += 4) for (let c = 0; c < 3; ++c) s[c] += px[o + c];
      return s;
    };
    const dominant = (s: number[]) => ['red', 'green', 'blue'][s.indexOf(Math.max(...s))];
    canvas.commit(true);
    const plain = await sums();
    expect(plain[0]).toBeGreaterThan(0);
    const object = canvas.getRenderObjects().find((o) => o.state.visible)!;
    const half = (action: MarkerAction) => {
      for (let g = 0; g < 12; ++g)
        canvas.mark(canvas.getLoci({ objectId: object.id, instanceId: 0, groupId: g }), action);
    };
    {
      const enabled = marking;
      canvas.setProps({ marking: { ...canvas.props.marking, enabled } });
      // a whole object (its status, the uniform)
      canvas.mark({ loci: EveryLoci }, MarkerAction.HighlightSecondary);
      expect(dominant(await sums()), `secondary, marking ${enabled}`).toBe('blue');
      canvas.mark({ loci: EveryLoci }, MarkerAction.Highlight);
      expect(dominant(await sums()), `highlight over secondary, marking ${enabled}`).toBe('red');
      canvas.mark({ loci: EveryLoci }, MarkerAction.RemoveHighlight);
      expect(dominant(await sums()), `secondary again, marking ${enabled}`).toBe('blue');
      canvas.mark({ loci: EveryLoci }, MarkerAction.Select);
      expect(dominant(await sums()), `select over secondary, marking ${enabled}`).toBe('green');
      canvas.mark({ loci: EveryLoci }, MarkerAction.Clear);
      const cleared = await sums();
      expect(Math.abs(cleared[2] - plain[2])).toBeLessThan(plain[2] * 0.05 + 1);

      // a part (the marker texture): half the atoms, the rest unmarked
      half(MarkerAction.HighlightSecondary);
      const toned = await sums();
      expect(toned[2], `a part in the second tone, marking ${enabled}`).toBeGreaterThan(plain[2] * 1.5);
      half(MarkerAction.Highlight);
      const over = await sums();
      expect(over[0], `a part highlighted over it, marking ${enabled}`).toBeGreaterThan(over[2]);
      canvas.mark({ loci: EveryLoci }, MarkerAction.Clear);
    }
  } finally {
    plugin.dispose();
  }
}

describe.skipIf(!WebGPU.module)("the highlight's second tone on WebGPU", () => {
  it('drawn in its color; under a highlight the highlight, under a select the select; cleared (the tint)', async () => {
    await checkTones(false);
  }, 60_000);

  // medium: the marking pass's pipelines compiled too (the tint's case is the quick representative)
  it(
    'the same by the marking pass (its fill and edges)',
    { tags: ['medium'] },
    async () => {
      await checkTones(true);
    },
    60_000,
  );
});
