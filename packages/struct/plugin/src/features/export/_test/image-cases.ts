/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The image path's cases on a real backend, shared by the native GL file (`image-gl.test.ts`, medium) and the WebGPU
// one (`image-webgpu.test.ts`, Dawn): tiled equals untiled (the default look, effects on, both gradient backgrounds,
// zoomed in), a clamped crop, a PNG through the view; heavy: an 8K PNG of 4V6X and a tiled 8,192² under its estimate.

import { existsSync, readFileSync } from 'node:fs';
import { cpus } from 'node:os';
import { setFlagsFromString } from 'node:v8';
import { runInNewContext } from 'node:vm';
import type { ExternalModules } from '@molstar/engine-headless/screenshot';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { itWithin } from '@molstar/test-harness/timing';
import { headlessCanvasHost } from '@molstar/engine-headless/headless-canvas-host';
import { load1cbs, type SceneTestPlugin, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { renderImage } from '../render.js';
import type { ExportPlan, ImageRequest } from '../plan.js';

// a large fixture, fetched once (`node scripts/fetch-large-fixtures.mjs`), never committed
const Fixture4v6x = new URL('../../../../../../../data/large/4v6x.bcif', import.meta.url);

/**
 * How two RGBA images of one width differ: the largest channel difference (`max`), the pixels off by more than one
 * level (`pixels`), and the most of those on one row or column (`line`). A seam is a line: a tile edge drawn
 * differently runs along it. Scattered pixels are a silhouette's coverage flipping under the tile's projection (its
 * float rounding), not a seam.
 */
export function compare(a: Uint8Array, b: Uint8Array, width: number) {
  const height = a.length / 4 / width;
  const rows = new Uint32Array(height);
  const cols = new Uint32Array(width);
  let max = 0;
  let pixels = 0;
  for (let y = 0; y < height; ++y)
    for (let x = 0; x < width; ++x) {
      let d = 0;
      for (let c = 0; c < 4; ++c) d = Math.max(d, Math.abs(a[(y * width + x) * 4 + c] - b[(y * width + x) * 4 + c]));
      max = Math.max(max, d);
      if (d > 1) {
        ++pixels;
        ++rows[y];
        ++cols[x];
      }
    }
  return { max, pixels, line: Math.max(0, ...rows, ...cols) };
}
export type Difference = ReturnType<typeof compare>;

/**
 * Where two RGBA images of one width differ by more than one level, as text: the pixels by cell of an 8 × 8 grid (a seam
 * is a line of cells, a silhouette its outline), the rows and columns with the most and how far they reach
 */
function where(a: Uint8Array, b: Uint8Array, width: number) {
  const height = a.length / 4 / width;
  const cells = Array.from({ length: 8 }, () => new Array<number>(8).fill(0));
  const lines = new Map<string, number[]>();
  for (let i = 0; i < width * height; ++i) {
    if (![0, 1, 2, 3].some((c) => Math.abs(a[i * 4 + c] - b[i * 4 + c]) > 1)) continue;
    const x = i % width;
    const y = Math.floor(i / width);
    cells[Math.floor((y * 8) / height)][Math.floor((x * 8) / width)] += 1;
    for (const [line, at] of [
      [`row ${y}`, x],
      [`column ${x}`, y],
    ] as const) {
      const l = lines.get(line);
      if (l) l.push(at);
      else lines.set(line, [at]);
    }
  }
  const most = [...lines].sort((p, q) => q[1].length - p[1].length).slice(0, 6);
  return [
    ...cells.map((r) => r.map((n) => `${n}`.padStart(5)).join('')),
    ...most.map(([line, at]) => `${line}: ${at.length}, from ${at[0]} to ${at[at.length - 1]}`),
  ].join('\n');
}

type Compared = { tiled: { width: number; height: number }; diff: Difference; explain: () => Promise<string> };

/**
 * No seam: at most `share` of the pixels off by more than one level (0.1%), at most 16 of them on any row or column (a
 * seam runs along a tile edge: tens to hundreds). Where there is one, the failure says what it can of it (`explain`)
 */
async function expectNoSeam({ tiled, diff, explain }: Compared, share = 0.001) {
  const pixels = tiled.width * tiled.height * share;
  const why = diff.pixels > pixels || diff.line > 16 ? await explain() : '';
  expect(diff.pixels, why).toBeLessThanOrEqual(pixels);
  expect(diff.line, why).toBeLessThanOrEqual(16);
}

/**
 * The share for occlusion reaching past the tiles' overlap (the default look's, 32 Å at this zoom): its far samples read
 * the frame's context, a render at half the size, where the untiled image reads its own depth. Scattered pixels off by
 * two levels: 0.06% on WebGPU, 0.3% on native GL (closer on average, in coarser steps)
 */
const ContextShare = 0.005;

/** Each case's time in ms, each tiled-vs-untiled case's difference, the heavy memory case's peak and bound. */
export const timings: [string, number][] = [];
export const seams: [string, Difference][] = [];
export const peaks: [string, number, number][] = [];

const timed = async <T>(name: string, f: () => Promise<T>) => {
  const t0 = performance.now();
  try {
    return await f();
  } finally {
    timings.push([name, Math.round(performance.now() - t0)]);
  }
};

/** A full collection (V8's `gc`, exposed for this file's measurement) */
function collect() {
  setFlagsFromString('--expose-gc');
  (runInNewContext('gc') as () => void)();
}

/** A font that draws nothing: the image pass makes its scale line's label (Node has no canvas); no case shows it. */
function blankFont() {
  const context = {
    measureText: (text: string) => ({ width: 10 * text.length, actualBoundingBoxLeft: 0, actualBoundingBoxRight: 10 }),
    clearRect() {},
    fillText() {},
    getImageData: (_x: number, _y: number, w: number, h: number) => ({ data: new Uint8ClampedArray(w * h * 4) }),
  };
  setCanvasModule({ createCanvas: () => ({ getContext: () => context }) } as never);
}
function noFont() {
  setCanvasModule(undefined);
  clearFontAtlasCache();
}

/**
 * The cases on one backend; skipped without its module. `tags`: the 1CBS cases' lane (the 4V6X ones are heavy); the
 * calling file tags itself too (`@module-tag`), the lanes read it.
 */
export function imageCases(
  label: string,
  backend: 'webgl' | 'webgpu',
  modules: ExternalModules | undefined,
  tags: string[] = [],
) {
  const host = (width: number, height: number) =>
    headlessCanvasHost({ width, height, backend, ...(modules ? { modules } : {}) });

  describe.skipIf(!modules)(`the image path (${label})`, { tags }, () => {
    let p: SceneTestPlugin;
    beforeAll(async () => {
      blankFont();
      // targets capped at 256: a 512² image renders as tiles
      p = await sceneTestPlugin({ config: { export: { tile: { maxTargetPx: 256 } } } });
      await load1cbs(p.engine);
      await p.plugin.attachCanvas(host(256, 256));
      await p.plugin.settle({ frames: true });
    }, 120_000);
    afterAll(() => {
      p?.dispose();
      noFont();
    });

    /** The same request rendered whole and as tiles, through the one path. */
    async function both(name: string, look?: object, request?: Partial<ImageRequest>) {
      if (look) await p.run('canvas.set', { look });
      await p.plugin.settle({ frames: true });
      const req: ImageRequest = { size: { width: 512, height: 512 }, format: 'rgba', ...request };
      const dry = await p.plugin.commands.run('export.image', req, { dryRun: true });
      const plan = (dry.ok ? dry.value : undefined) as ExportPlan;
      // as the command's environment: the camera decides each effect's reach, so what the tiles cannot draw
      const cam = p.models.camera.view().value;
      const camera = {
        distance: Math.hypot(...cam.position.map((x, i) => x - cam.target[i])),
        radius: cam.radius,
        near: cam.near,
        fov: (cam.fov * Math.PI) / 180,
        mode: cam.projection,
      };
      const canvas3d = p.engine.canvas3d!;
      const env = {
        config: p.plugin.config,
        look: p.models.canvas.look().value,
        canvas3d,
        camera,
        effects: canvas3d.effects.all,
        traces: p.engine.canvas3dContext!.passes.set.has('illumination'),
      };
      const signal = new AbortController().signal;
      // what the tiles cannot draw at this zoom (an effect reaching past the overlap) is off in the untiled one too
      let off: readonly string[] = [];
      const drawTiled = () => renderImage(req, plan, { ...env, warn: (o: readonly string[]) => (off = o) }, signal);
      const drawUntiled = async () => {
        // the canvas's look draws the image (the pass's props): the effects the tiles dropped go off there for the
        // untiled one, then back
        const restore = Object.fromEntries(off.map((k) => [k, { on: true }]));
        if (off.length) await p.run('canvas.set', { look: Object.fromEntries(off.map((k) => [k, { on: false }])) });
        const whole = { ...env.config.export.tile, maxTargetPx: 0 };
        const config = { ...env.config, export: { ...env.config.export, tile: whole } };
        const untiled = await timed(`${name}, untiled`, () =>
          renderImage(req, plan, { ...env, look: p.models.canvas.look().value, config }, signal),
        );
        if (off.length) await p.run('canvas.set', { look: restore });
        return untiled;
      };
      const view = () => JSON.stringify(canvas3d.camera.getSnapshot());
      const views = [view()];
      const tiled = await timed(`${name}, tiled`, drawTiled);
      views.push(view());
      const untiled = await drawUntiled();
      views.push(view());
      const width = tiled.width;
      const [a, b] = [tiled.image as Uint8Array, untiled.image as Uint8Array];
      const diff = compare(a, b, width);
      seams.push([off.length ? `${name} (tiled without ${off.join(', ')})` : name, diff]);
      /** both drawn again: a difference gone then comes of when they were drawn, one that stays of how */
      const explain = async () => {
        const [a2, b2] = [(await drawTiled()).image as Uint8Array, (await drawUntiled()).image as Uint8Array];
        const say = (what: string, p: Uint8Array, q: Uint8Array) => `${what}: ${JSON.stringify(compare(p, q, width))}`;
        return [
          `${name}, ${label}, ${cpus().length} × ${cpus()[0]?.model}`,
          say('tiled against untiled', a, b),
          say('both drawn again', a2, b2),
          say('tiled against tiled again', a, a2),
          say('untiled against untiled again', b, b2),
          `the camera ${new Set(views).size === 1 ? 'stood still' : `moved: ${views.join(' ')}`}`,
          where(a, b, width),
        ].join('\n');
      };
      return { tiled, untiled, diff, explain };
    }

    it('a headless image of 1CBS: tiled equals untiled within one level a channel', async () => {
      const image = await both('1CBS');
      const { tiled, untiled } = image;
      expect(tiled.tiles).toBeGreaterThan(1);
      expect(untiled.tiles).toBe(1);
      await expectNoSeam(image, ContextShare);
    });

    it('with occlusion, outline and fog on: tiled equals untiled within one level', async () => {
      const image = await both('effects', {
        occlusion: { on: true },
        outline: { on: true },
        fog: { on: true },
      });
      await expectNoSeam(image, ContextShare);
    });

    for (const name of ['horizontalGradient', 'radialGradient']) {
      it(`a ${name} background spans the frame, not each tile: tiled equals untiled`, async () => {
        const image = await both(name, {
          occlusion: { on: false },
          outline: { on: false },
          background: { style: { name, params: { coverage: 'viewport' } } },
        });
        await expectNoSeam(image);
      });
    }

    it('a crop box (clamped to the frame) tiled equals untiled', async () => {
      await p.run('canvas.set', { look: { background: { style: { name: 'off' } } } });
      const image = await both('crop', undefined, {
        size: { width: 501, height: 384 },
        crop: { x: 0.5, y: 0.25, width: 0.5, height: 0.5 },
      });
      expect([image.tiled.width, image.tiled.height]).toEqual([250, 192]);
      await expectNoSeam(image);
    });

    it('zoomed in, occlusion and shadow on: the overlap covers their screen reach', async () => {
      await p.run('canvas.set', { look: { background: { style: { name: 'off' } } } });
      const snap = p.models.camera.view().value;
      await p.run('camera.set', { camera: { radius: snap.radius / 4 } });
      const image = await both('zoomed', {
        occlusion: { on: true },
        shadow: { on: true },
        outline: { on: true },
      });
      expect(image.tiled.tiles).toBeGreaterThan(1);
      await expectNoSeam(image);
      await p.run('camera.set', { camera: { radius: snap.radius } });
    });

    it('a PNG through StructView.image, headless', async () => {
      const png = (await timed('PNG HD', () => p.plugin.views.value[0].image({ size: 'hd' }))) as Uint8Array;
      expect([...png.subarray(1, 4)]).toEqual([0x50, 0x4e, 0x47]);
    });
  });

  describe.skipIf(!modules || !existsSync(Fixture4v6x))(
    `export cost (${label}, heavy; 4V6X by \`node scripts/fetch-large-fixtures.mjs\`)`,
    { tags: ['heavy'] },
    () => {
      let p: SceneTestPlugin;
      beforeAll(async () => {
        blankFont();
        p = await sceneTestPlugin({ config: { export: { tile: { maxTargetPx: 4096 } } } });
        await load1cbs(p.engine, '4v6x', new Uint8Array(readFileSync(Fixture4v6x)) as never);
        await p.plugin.attachCanvas(host(512, 512));
        await p.plugin.settle({ frames: true });
      }, 600_000);
      afterAll(() => {
        p?.dispose();
        noFont();
      });

      itWithin(
        'an 8K PNG of 4V6X',
        async (within) => {
          const png = await timed('4V6X 8K PNG', () =>
            within(60_000, () => p.plugin.views.value[0].image({ size: '8k' })),
          );
          expect((png as Uint8Array).length).toBeGreaterThan(0);
        },
        600_000,
      );

      it('a tiled 8,192² (targets capped at 4,096) peaks under its frame’s estimate', {
        timeout: 600_000,
      }, async () => {
        // the earlier cases' buffers collected first, or their collection during the run hides this one's
        collect();
        const before = process.memoryUsage().arrayBuffers;
        let peak = before;
        const timer = setInterval(() => (peak = Math.max(peak, process.memoryUsage().arrayBuffers)), 20);
        try {
          const req = { size: { width: 8192, height: 8192 }, format: 'rgba' } as const;
          const r = await timed('4V6X 8,192² tiled', () => p.plugin.commands.run('export.image', req));
          // the tiles render without yielding (the timer may never run): the result, still held, is sampled too; a
          // transient between yields is then not seen, so this bounds what the run holds at its end
          peak = Math.max(peak, process.memoryUsage().arrayBuffers);
          expect(r.ok).toBe(true);
        } finally {
          clearInterval(timer);
        }
        // the frame as RGBA, once more for the stitched copy the encoder reads, and a tile's read-back
        const estimate = 8192 * 8192 * 4;
        peaks.push(['4V6X 8,192² tiled', peak - before, 2 * estimate + 4096 * 4096 * 4]);
        expect(peak - before).toBeLessThanOrEqual(2 * estimate + 4096 * 4096 * 4);
      });
    },
  );
}
