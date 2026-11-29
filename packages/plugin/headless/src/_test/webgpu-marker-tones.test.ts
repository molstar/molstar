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

// A mark's two tones (a marker's bits 8 and 4, `marker-action.ts`) drawn on WebGPU: in the renderer's
// `markPrimaryColor` and `markSecondaryColor`, the primary where both; a highlight over them reads as the highlight, a
// select as today, and the mark shows again when they go. Both paths: a whole object's status (the uniform) and a part
// of it (the marker texture).

/** a grid of atoms, one chain */
const GridPdb = `${Array.from({ length: 24 }, (_, i) => {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const [x, y] = [(i % 4) * 2.5, Math.floor(i / 4) * 2.5];
  return `ATOM  ${String(i + 1).padStart(5)}  CA  ALA A${String(i + 1).padStart(4)}    ${f(x)}${f(y)}${f(0)}  1.00  0.00           C`;
}).join('\n')}\nEND\n`;

const Size = 64;

/** The marks over a grid of spheres, on the material's tint (`marking` off) or the marking pass's fill and edges */
async function checkTones(marking: boolean) {
  await withGrid((canvas, sums) => tones(canvas, sums, marking));
}

type Canvas = NonNullable<Awaited<ReturnType<typeof createWebGPUPlugin>>['canvas3d']>;

/** A plugin with the grid in spacefill, the test's colors (highlight red, select green, primary blue, secondary cyan) */
async function withGrid(
  run: (
    canvas: Canvas,
    sums: () => Promise<number[]>,
    frame: () => Promise<Uint8ClampedArray | Uint8Array>,
  ) => Promise<void>,
) {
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
        markPrimaryColor: Color(0x0000ff),
        markSecondaryColor: Color(0x00ffff),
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
    canvas.commit(true);
    await run(canvas, sums, frame);
  } finally {
    plugin.dispose();
  }
}

/** The tones' checks, on the tint or the marking pass */
async function tones(canvas: Canvas, sums: () => Promise<number[]>, marking: boolean) {
  /** the nearest of the test's colors to the drawn pixels' (by direction) */
  const Colors = { red: [1, 0, 0], green: [0, 1, 0], blue: [0, 0, 1], cyan: [0, 1, 1] } as const;
  const dominant = (s: number[]) => {
    let best = '';
    let score = -1;
    for (const [name, c] of Object.entries(Colors)) {
      const d = (s[0] * c[0] + s[1] * c[1] + s[2] * c[2]) / (Math.hypot(...s) * Math.hypot(...c) || 1);
      if (d > score) [best, score] = [name, d];
    }
    return best;
  };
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
    const at = `marking ${enabled}`;
    // a whole object (its status, the uniform): primary blue, secondary cyan, the primary where both
    canvas.mark({ loci: EveryLoci }, MarkerAction.MarkPrimary);
    expect(dominant(await sums()), `primary, ${at}`).toBe('blue');
    canvas.mark({ loci: EveryLoci }, MarkerAction.MarkSecondary);
    expect(dominant(await sums()), `both: the primary, ${at}`).toBe('blue');
    canvas.mark({ loci: EveryLoci }, MarkerAction.UnmarkPrimary);
    expect(dominant(await sums()), `secondary, ${at}`).toBe('cyan');
    canvas.mark({ loci: EveryLoci }, MarkerAction.MarkPrimary);
    // a hover over the mark, then off it: the mark again
    canvas.mark({ loci: EveryLoci }, MarkerAction.Highlight);
    expect(dominant(await sums()), `a hover over it, ${at}`).toBe('red');
    canvas.mark({ loci: EveryLoci }, MarkerAction.RemoveHighlight);
    expect(dominant(await sums()), `the hover gone, ${at}`).toBe('blue');
    canvas.mark({ loci: EveryLoci }, MarkerAction.Select);
    expect(dominant(await sums()), `a select over it, ${at}`).toBe('green');
    canvas.mark({ loci: EveryLoci }, MarkerAction.Deselect);
    expect(dominant(await sums()), `the select gone, ${at}`).toBe('blue');
    canvas.mark({ loci: EveryLoci }, MarkerAction.Clear);
    const cleared = await sums();
    expect(Math.abs(cleared[2] - plain[2])).toBeLessThan(plain[2] * 0.05 + 1);

    // a part (the marker texture): half the atoms, the rest unmarked
    half(MarkerAction.MarkPrimary);
    const toned = await sums();
    expect(toned[2], `a part in the primary tone, ${at}`).toBeGreaterThan(plain[2] * 1.5);
    half(MarkerAction.Highlight);
    const over = await sums();
    expect(over[0], `a part hovered over it, ${at}`).toBeGreaterThan(over[2]);
    half(MarkerAction.RemoveHighlight);
    const back = await sums();
    expect(Math.abs(back[2] - toned[2]), `the part's mark back, ${at}`).toBeLessThan(toned[2] * 0.05 + 1);
    canvas.mark({ loci: EveryLoci }, MarkerAction.Clear);
  }
}

// R1: the marking mask is antialiased, so a texel across a hover|select seam averages the two kinds; read as one level
// of four it would be a tone there (a blue or cyan line between a hovered and a selected residue with no marks at all)
async function checkSeam() {
  await withGrid(async (canvas, _sums, frame) => {
    // accumulated jittered samples, as in the app: where the mask's texels average
    canvas.setProps({
      marking: { ...canvas.props.marking, enabled: true },
      multiSample: { ...canvas.props.multiSample, mode: 'on', sampleLevel: 2 },
    });
    const object = canvas.getRenderObjects().find((o) => o.state.visible)!;
    for (let g = 0; g < 24; ++g)
      canvas.mark(
        canvas.getLoci({ objectId: object.id, instanceId: 0, groupId: g }),
        g < 12 ? MarkerAction.Highlight : MarkerAction.Select,
      );
    for (let i = 0; i < 2; ++i) await frame();
    const px = await frame();
    let red = 0;
    let green = 0;
    let tone = 0;
    for (let o = 0; o < px.length; o += 4) {
      const [r, g, b] = [px[o], px[o + 1], px[o + 2]];
      if (r > g + 40 && r > b + 40) red++;
      if (g > r + 40 && g > b + 40) green++;
      if (b > r + 40) tone++;
    }
    expect(red, 'the hovered half').toBeGreaterThan(20);
    expect(green, 'the selected half').toBeGreaterThan(20);
    expect(tone, 'no tone at the seam').toBe(0);
  });
}

describe.skipIf(!WebGPU.module)("the highlight's second tone on WebGPU", () => {
  it('both tones in their colors, the primary where both; a hover or a select over them, then the mark again (the tint)', async () => {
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

  it(
    'a hovered residue next to a selected one, no marks: no tone at the seam (the marking pass)',
    { tags: ['medium'] },
    async () => {
      await checkSeam();
    },
    60_000,
  );
});
