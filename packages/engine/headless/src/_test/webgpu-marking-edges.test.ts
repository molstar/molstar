/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @module-tag medium

import { mkdirSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { crc32, deflateSync } from 'node:zlib';
import { describe, expect, it, vi } from 'vitest';
import { now } from '@molstar/core/util/now';
import { Color } from '@molstar/core/util/color';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { MarkerAction } from '@molstar/core/util/marker-action';
import type { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import type { WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import { createWebGPUPlugin, whenReadyWithin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const Width = 192;
const Height = 96;

/** an atom of its own chain each: an object each */
type Atom = readonly [x: number, y: number, z: number];

function pdbOf(atoms: readonly Atom[]) {
  const f = (v: number) => v.toFixed(3).padStart(8);
  return `${atoms
    .map(
      ([x, y, z], i) =>
        `ATOM  ${String(i + 1).padStart(5)}  CA  ALA ${String.fromCharCode(65 + i)}${'1'.padStart(4)}    ${f(x)}${f(y)}${f(z)}  1.00  0.00           C`,
    )
    .join('\n')}\nEND\n`;
}

async function addPerAtom(plugin: HeadlessPluginContext, atoms: readonly Atom[]) {
  const lines = pdbOf(atoms)
    .split('\n')
    .filter((l) => l.startsWith('ATOM'));
  for (const line of lines) {
    const data = await plugin.builders.data.rawData({ data: `${line}\nEND\n`, label: line.slice(21, 22) });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = await plugin.builders.structure.createStructure(model);
    await plugin.builders.structure.representation.addRepresentation(structure, {
      type: 'spacefill',
      color: 'uniform',
      colorParams: { value: Color(0x9a9a9a) },
    } as never);
  }
}

/** RGBA rows, top first, as a PNG */
function png(pixels: Uint8Array | Uint8ClampedArray, width: number, height: number) {
  const chunk = (type: string, data: Buffer) => {
    const length = Buffer.alloc(4);
    length.writeUInt32BE(data.length);
    const td = Buffer.concat([Buffer.from(type, 'ascii'), data]);
    const crc = Buffer.alloc(4);
    crc.writeUInt32BE(crc32(td) >>> 0);
    return Buffer.concat([length, td, crc]);
  };
  const header = Buffer.alloc(13);
  header.writeUInt32BE(width, 0);
  header.writeUInt32BE(height, 4);
  header.set([8, 6, 0, 0, 0], 8);
  const raw = Buffer.alloc((width * 4 + 1) * height);
  for (let y = 0; y < height; ++y) {
    raw[y * (width * 4 + 1)] = 0;
    raw.set(pixels.subarray(y * width * 4, (y + 1) * width * 4), y * (width * 4 + 1) + 1);
  }
  return Buffer.concat([
    Buffer.from([137, 80, 78, 71, 13, 10, 26, 10]),
    chunk('IHDR', header),
    chunk('IDAT', deflateSync(raw)),
    chunk('IEND', Buffer.alloc(0)),
  ]);
}

const Out = process.env.MOLSTAR_MARKING_EDGES_OUT;
function save(name: string, pixels: Uint8Array | Uint8ClampedArray) {
  if (!Out) return;
  mkdirSync(Out, { recursive: true });
  writeFileSync(join(Out, `${name}.png`), png(pixels, Width, Height));
}

type Canvas = NonNullable<HeadlessPluginContext['canvas3d']>;

async function withAtoms(
  atoms: readonly Atom[],
  distance: number,
  background: Color,
  run: (canvas: Canvas, frame: () => Promise<Uint8ClampedArray>) => Promise<void>,
) {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Width, height: Height });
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
    await addPerAtom(plugin, atoms);
    const canvas = plugin.canvas3d!;
    canvas.setProps({
      multiSample: { ...canvas.props.multiSample, mode: 'off' },
      marking: { ...canvas.props.marking, enabled: true },
      renderer: { ...canvas.props.renderer, backgroundColor: background, dimStrength: 0 },
    });
    let time = now();
    const frame = async () => {
      for (let i = 0; i < 3; ++i) {
        canvas.requestDraw();
        canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
        await whenReadyWithin(canvas.graphics, 'a frame');
      }
      return (await (canvas.graphics as WebGPUContext).readDrawingBuffer()).data as Uint8ClampedArray;
    };
    canvas.commit(true);
    await frame();
    canvas.camera.setState(
      {
        mode: 'orthographic',
        fov: Math.PI / 10,
        target: Vec3.create(6, 0, 0),
        position: Vec3.create(6, 0, distance),
        up: Vec3.create(0, 1, 0),
        radius: 20,
        radiusMax: 20,
      },
      0,
    );
    await frame();
    await run(canvas, frame);
  } finally {
    plugin.dispose();
  }
}

/** the edge rule's options (`MarkingParams.occluderEdges`, `closeGaps`), both on by default */
function setEdges(canvas: Canvas, on: boolean) {
  canvas.setProps({ marking: { ...canvas.props.marking, occluderEdges: on, closeGaps: on } });
}

function objectsOf(canvas: Canvas) {
  return canvas
    .getRenderObjects()
    .filter((o) => o.state.visible)
    .sort((a, b) => a.id - b.id);
}

function mark(canvas: Canvas, index: number, action: MarkerAction) {
  const objects = objectsOf(canvas);
  canvas.mark(canvas.getLoci({ objectId: objects[index].id, instanceId: 0, groupId: 0 }), action);
}

/** the select edge's colour (bright green), not the fill's or the background's */
function isEdge(px: Uint8ClampedArray, x: number, y: number) {
  const o = (y * Width + x) * 4;
  return px[o + 1] > 180 && px[o] < 90 && px[o + 2] < 90;
}

/** edge pixels in the columns `x0` to `x1` and the rows `y0` to `y1` (inclusive) */
function edgesIn(px: Uint8ClampedArray, x0: number, x1: number, y0: number, y1: number) {
  let n = 0;
  for (let y = y0; y <= y1; ++y) for (let x = x0; x <= x1; ++x) if (isEdge(px, x, y)) n += 1;
  return n;
}

/** the pixel column of `x` (Å) at the camera's `distance` (orthographic, the view `Height` pixels tall) */
function columnOf(x: number, distance: number) {
  const pixelsPerUnit = Height / (2 * Math.tan(Math.PI / 20) * distance);
  return Math.round(Width / 2 + (x - 6) * pixelsPerUnit);
}

/** the middle rows: away from the spheres' tops and bottoms */
const Mid0 = Height / 2 - 12;
const Mid1 = Height / 2 + 12;

/** a row of five touching spheres */
const Row: Atom[] = [0, 3, 6, 9, 12].map((x) => [x, 0, 0] as const);
/** one sphere behind two in front of it, its middle seen between them, its sides hidden */
const Behind: Atom[] = [
  [1, 0, 0],
  [11, 0, 0],
  [6, 0, -8],
];
/** three spheres, gaps of about 1 and 4 pixels between them at `GapsDistance` */
const Gaps: Atom[] = [
  [-0.5, 0, 0],
  [6.4, 0, 0],
  [13.6, 0, 0],
];
const GapsDistance = 40;

const Light = Color(0xffffff);
const Dark = Color(0x000000);

describe.skipIf(!WebGPU.module)('marking edges on WebGPU', () => {
  // both off (on by default): the edges as before the options, a line across the narrow gap and none where the occluders
  // cross the mark; each option alone draws its own rule only
  it('draws the edges as before with both options off, each rule with its option only', async () => {
    const narrow = columnOf(2.95, GapsDistance);
    const NarrowRows = [Height / 2 - 4, Height / 2 + 4] as const;
    await withAtoms(Gaps, GapsDistance, Light, async (canvas, frame) => {
      expect(canvas.props.marking.closeGaps).toBe(true);
      setEdges(canvas, false);
      for (let i = 0; i < 3; ++i) mark(canvas, i, MarkerAction.Select);
      const off = await frame();
      save('gaps-selected-off', off);
      expect(edgesIn(off, narrow - 3, narrow + 3, ...NarrowRows), 'the narrow gap, off').toBeGreaterThan(0);
      canvas.setProps({ marking: { ...canvas.props.marking, occluderEdges: true } });
      expect(edgesIn(await frame(), narrow - 3, narrow + 3, ...NarrowRows), 'the narrow gap, occluder edges only').toBe(
        edgesIn(off, narrow - 3, narrow + 3, ...NarrowRows),
      );
      canvas.setProps({ marking: { ...canvas.props.marking, occluderEdges: false, closeGaps: true } });
      expect(edgesIn(await frame(), narrow - 3, narrow + 3, ...NarrowRows), 'the narrow gap, closed').toBe(0);
    });
    await withAtoms(Behind, 30, Light, async (canvas, frame) => {
      expect(canvas.props.marking.occluderEdges).toBe(true);
      setEdges(canvas, false);
      mark(canvas, 2, MarkerAction.Select);
      canvas.setProps({ marking: { ...canvas.props.marking, ghostEdgeStrength: 0 } });
      const left = columnOf(1 + 3.4, 30);
      const off = await frame();
      save('behind-selected-ghost-0-off', off);
      expect(edgesIn(off, left - 4, left + 4, Mid0, Mid1), 'left occluder, off').toBe(0);
      canvas.setProps({ marking: { ...canvas.props.marking, closeGaps: true } });
      expect(edgesIn(await frame(), left - 4, left + 4, Mid0, Mid1), 'left occluder, closing only').toBe(0);
      canvas.setProps({ marking: { ...canvas.props.marking, closeGaps: false, occluderEdges: true } });
      expect(edgesIn(await frame(), left - 4, left + 4, Mid0, Mid1), 'left occluder, on').toBeGreaterThan(Mid1 - Mid0);
      // off again: the image as first drawn (the program rebuilt without the rule)
      canvas.setProps({ marking: { ...canvas.props.marking, occluderEdges: false } });
      expect(Buffer.compare(Buffer.from(await frame()), Buffer.from(off)), 'off again').toBe(0);
    });
  }, 120_000);

  // marked neighbours that touch share no edge; nor do they where a gap narrower than the edge parts them, a wider gap
  // keeps both (graphics spec, marking.md §2)
  it('draws no edge between marked neighbours, touching or within an edge of each other', async () => {
    await withAtoms(Row, 30, Light, async (canvas, frame) => {
      setEdges(canvas, true);
      for (let i = 0; i < 5; ++i) mark(canvas, i, MarkerAction.Select);
      const px = await frame();
      save('row-selected', px);
      expect(edgesIn(px, columnOf(0, 30), columnOf(12, 30), Mid0, Mid1)).toBe(0);
    });
    for (const [name, background] of [
      ['light', Light],
      ['dark', Dark],
    ] as const) {
      await withAtoms(Gaps, GapsDistance, background, async (canvas, frame) => {
        setEdges(canvas, true);
        for (let i = 0; i < 3; ++i) mark(canvas, i, MarkerAction.Select);
        const px = await frame();
        save(`gaps-selected-${name}`, px);
        const narrow = columnOf(2.95, GapsDistance);
        const wide = columnOf(10, GapsDistance);
        // where the spheres are nearest (the gap widens above and below, and the outline goes around where it closes)
        expect(edgesIn(px, narrow - 3, narrow + 3, Height / 2 - 4, Height / 2 + 4), 'the narrow gap').toBe(0);
        expect(edgesIn(px, wide - 3, wide + 3, Mid0, Mid1), 'the wide gap').toBeGreaterThan(Mid1 - Mid0);
      });
    }
  }, 120_000);

  // the visible part of a mark is outlined where an unmarked occluder crosses it, at any `ghostEdgeStrength`; its
  // hidden silhouette only by that strength (graphics spec, marking.md §2)
  it('outlines a mark where an unmarked occluder crosses it, its hidden part by `ghostEdgeStrength`', async () => {
    for (const [name, background] of [
      ['light', Light],
      ['dark', Dark],
    ] as const) {
      await withAtoms(Behind, 30, background, async (canvas, frame) => {
        setEdges(canvas, true);
        mark(canvas, 2, MarkerAction.Select);
        const images: Uint8ClampedArray[] = [];
        for (const ghost of [0, 0.3, 1]) {
          canvas.setProps({ marking: { ...canvas.props.marking, ghostEdgeStrength: ghost } });
          const px = await frame();
          save(`behind-selected-ghost-${ghost}-${name}`, px);
          images.push(px);
        }
        // the occluders' inner silhouettes over the mark, in the middle rows (the mark's own silhouette is hidden there)
        const left = columnOf(1 + 3.4, 30);
        const right = columnOf(11 - 3.4, 30);
        for (const px of images.slice(0, 2)) {
          expect(edgesIn(px, left - 4, left + 4, Mid0, Mid1), 'left occluder').toBeGreaterThan(Mid1 - Mid0);
          expect(edgesIn(px, right - 4, right + 4, Mid0, Mid1), 'right occluder').toBeGreaterThan(Mid1 - Mid0);
        }
        // nothing behind the occluders at 0: the mark's hidden silhouette (x 2.6 and 9.4)
        const hiddenLeft = columnOf(6 - 3.4, 30);
        expect(edgesIn(images[0], hiddenLeft - 2, hiddenLeft + 2, Mid0, Mid1), 'hidden at 0').toBe(0);
        // ... drawn by `ghostEdgeStrength`: at 0.3 the pixels that change from 0 are the hidden silhouette's, not the
        // visible mark's
        const changedIn = (x0: number, x1: number) => {
          let n = 0;
          for (let y = Mid0; y <= Mid1; ++y) {
            for (let x = x0; x <= x1; ++x) {
              const o = (y * Width + x) * 4;
              if (Math.abs(images[0][o + 1] - images[1][o + 1]) > 6) n += 1;
            }
          }
          return n;
        };
        const hiddenRight = columnOf(6 + 3.4, 30);
        expect(changedIn(hiddenLeft - 2, hiddenLeft + 2), 'hidden left, 0 against 0.3').toBeGreaterThan(Mid1 - Mid0);
        expect(changedIn(hiddenRight - 2, hiddenRight + 2), 'hidden right, 0 against 0.3').toBeGreaterThan(Mid1 - Mid0);
        expect(changedIn(left + 5, right - 5), 'the visible mark, 0 against 0.3').toBe(0);
        expect(changedIn(0, hiddenLeft - 12), 'the left occluder, 0 against 0.3').toBe(0);
        expect(edgesIn(images[2], hiddenLeft - 2, hiddenLeft + 2, Mid0, Mid1), 'hidden at 1').toBeGreaterThan(0);
        // at 1 without dimming the depth test is off: every marked texel reads hidden, no occluder edge
        expect(edgesIn(images[2], left - 4, left + 4, Mid0, Mid1), 'left occluder at 1').toBe(0);
        expect(edgesIn(images[2], right - 4, right + 4, Mid0, Mid1), 'right occluder at 1').toBe(0);
      });
    }
  }, 120_000);
});
