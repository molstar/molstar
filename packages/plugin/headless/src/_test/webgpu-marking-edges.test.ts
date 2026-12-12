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
import type { HeadlessPluginContext } from '@molstar/plugin-headless/context';
import { DefaultPluginSpec } from '@molstar/plugin/default-spec';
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
      renderer: { ...canvas.props.renderer, backgroundColor: Color(0xffffff), dimStrength: 0 },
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

/** a row of five touching spheres */
const Row: Atom[] = [0, 3, 6, 9, 12].map((x) => [x, 0, 0] as const);
/** one sphere behind two in front of it, partly hidden on both sides */
const Behind: Atom[] = [
  [1, 0, 0],
  [11, 0, 0],
  [6, 0, -8],
];

describe.skipIf(!WebGPU.module)('marking edges on WebGPU (survey)', () => {
  it('draws the cases as the pass stands', async () => {
    await withAtoms(Row, 30, async (canvas, frame) => {
      save('a-row-plain', await frame());
      for (let i = 0; i < 5; ++i) mark(canvas, i, MarkerAction.Select);
      save('a-row-all-selected', await frame());
      for (let i = 0; i < 5; ++i) if (i !== 2) mark(canvas, i, MarkerAction.Highlight);
      save('a-row-highlight-around-selected', await frame());
      for (let i = 0; i < 5; ++i) mark(canvas, i, MarkerAction.RemoveHighlight);
      for (let i = 3; i < 5; ++i) mark(canvas, i, MarkerAction.Deselect);
      canvas.setProps({ renderer: { ...canvas.props.renderer, dimStrength: 0.6, dimColor: Color(0xffffff) } });
      save('d-row-three-selected-dimmed', await frame());
    });
    await withAtoms(Behind, 30, async (canvas, frame) => {
      save('b-behind-plain', await frame());
      mark(canvas, 2, MarkerAction.Select);
      for (const ghost of [0, 0.3, 1]) {
        canvas.setProps({ marking: { ...canvas.props.marking, ghostEdgeStrength: ghost } });
        save(`c-behind-selected-ghost-${ghost}`, await frame());
      }
      for (let i = 0; i < 2; ++i) mark(canvas, i, MarkerAction.Highlight);
      for (const ghost of [0, 0.3]) {
        canvas.setProps({ marking: { ...canvas.props.marking, ghostEdgeStrength: ghost } });
        save(`e-behind-selected-front-highlighted-ghost-${ghost}`, await frame());
      }
    });
    // gaps between marked neighbours: about 1 and 4 pixels
    await withAtoms(
      [
        [-0.5, 0, 0],
        [6.4, 0, 0],
        [13.6, 0, 0],
      ],
      40,
      async (canvas, frame) => {
        for (let i = 0; i < 3; ++i) mark(canvas, i, MarkerAction.Select);
        save('f-gaps-selected', await frame());
      },
    );
    const diff = (a: Uint8ClampedArray, b: Uint8ClampedArray) => {
      let n = 0;
      for (let o = 0; o < a.length; o += 4)
        if (Math.abs(a[o] - b[o]) + Math.abs(a[o + 1] - b[o + 1]) + Math.abs(a[o + 2] - b[o + 2]) > 6) n += 1;
      return n;
    };
    for (const mode of ['off', 'on', 'temporal'] as const) {
      for (const dim of [0, 0.6]) {
        await withAtoms(Behind, 30, async (canvas, frame) => {
          canvas.setProps({
            multiSample: { ...canvas.props.multiSample, mode },
            renderer: { ...canvas.props.renderer, dimStrength: dim },
          });
          // dimming needs something unmarked and something marked
          mark(canvas, 2, MarkerAction.Select);
          const images: Uint8ClampedArray[] = [];
          for (const ghost of [0, 0.3, 1]) {
            canvas.setProps({ marking: { ...canvas.props.marking, ghostEdgeStrength: ghost } });
            for (let i = 0; i < 8; ++i) await frame();
            const px = await frame();
            images.push(px);
            save(`v-${mode}-dim${dim}-ghost-${ghost}`, px);
          }
          console.log(
            'VARIANT',
            mode,
            dim,
            'ghost0 vs 0.3',
            diff(images[0], images[1]),
            '0.3 vs 1',
            diff(images[1], images[2]),
          );
        });
      }
    }
    expect(true).toBe(true);
  }, 120_000);
});
