/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The image path on the native GL backend (`pnpm test:native -- medium|heavy packages/struct/plugin/src/features/export`):
// skipped without `gl` (`pnpm native:install`). The heavy 4V6X image also needs its fixture (`data/examples/4v6x.cif`).

import { existsSync, readFileSync } from 'node:fs';
import { createRequire } from 'node:module';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { itWithin } from '@molstar/test-harness/timing';
import { headlessCanvasHost } from '../../../engine/canvas-host.js';
import { load1cbs, type SceneTestPlugin, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { renderImage } from '../render.js';
import type { ExportPlan, ImageRequest } from '../plan.js';

const require = createRequire(import.meta.url);
let gl: typeof import('gl') | undefined;
try {
  gl = require('gl') as typeof import('gl');
  if (!gl(1, 1)) gl = undefined;
} catch {
  gl = undefined;
}

// a large fixture, fetched once (`node scripts/fetch-large-fixtures.mjs`), never committed
const Fixture4v6x = new URL('../../../../../../../data/large/4v6x.bcif', import.meta.url);

/** The largest difference of one channel between two RGBA images of one size. */
function maxChannelDiff(a: Uint8Array, b: Uint8Array) {
  let max = 0;
  for (let i = 0; i < a.length; ++i) max = Math.max(max, Math.abs(a[i] - b[i]));
  return max;
}

describe.skipIf(!gl)('the image path, native GL', () => {
  let p: SceneTestPlugin;
  beforeAll(async () => {
    // targets capped at 256: a 512² image renders as tiles
    p = await sceneTestPlugin({ config: { export: { tile: { maxTargetPx: 256 } } } });
    await load1cbs(p.engine);
    await p.plugin.attachCanvas(headlessCanvasHost({ width: 256, height: 256, modules: { gl } }));
    await p.plugin.settle({ frames: true });
  });
  afterAll(() => p?.dispose());

  /** The same request rendered whole and as tiles, through the one path. */
  async function both(look?: object) {
    if (look) await p.run('canvas.set', { look });
    await p.plugin.settle({ frames: true });
    const req: ImageRequest = { size: { width: 512, height: 512 }, format: 'rgba' };
    const dry = await p.plugin.commands.run('export.image', req, { dryRun: true });
    const plan = (dry.ok ? dry.value : undefined) as ExportPlan;
    const env = {
      config: p.plugin.config,
      look: p.models.canvas.look().value,
      canvas3d: p.engine.canvas3d!,
    };
    const signal = new AbortController().signal;
    const tiled = await renderImage(req, plan, env, signal);
    const untiled = await renderImage(
      req,
      plan,
      {
        ...env,
        config: {
          ...env.config,
          export: { ...env.config.export, tile: { ...env.config.export.tile, maxTargetPx: 0 } },
        },
      },
      signal,
    );
    return { tiled, untiled };
  }

  it('a headless image of 1CBS: tiled equals untiled within one level a channel', { tags: ['medium'] }, async () => {
    const { tiled, untiled } = await both();
    expect(tiled.tiles).toBeGreaterThan(1);
    expect(untiled.tiles).toBe(1);
    expect(maxChannelDiff(tiled.image as Uint8Array, untiled.image as Uint8Array)).toBeLessThanOrEqual(1);
  });

  it('with the default effects on (occlusion, outline, fog): tiled equals untiled within one level', {
    tags: ['medium'],
  }, async () => {
    const { tiled, untiled } = await both({ occlusion: { on: true }, outline: { on: true }, fog: { on: true } });
    expect(maxChannelDiff(tiled.image as Uint8Array, untiled.image as Uint8Array)).toBeLessThanOrEqual(1);
  });

  for (const name of ['horizontalGradient', 'radialGradient']) {
    it(`a ${name} background spans the frame, not each tile: tiled equals untiled`, { tags: ['medium'] }, async () => {
      const { tiled, untiled } = await both({
        occlusion: { on: false },
        outline: { on: false },
        background: { style: { name, params: { coverage: 'viewport' } } },
      });
      expect(maxChannelDiff(tiled.image as Uint8Array, untiled.image as Uint8Array)).toBeLessThanOrEqual(1);
    });
  }

  it('zoomed in, occlusion and shadow on: the overlap covers their screen radius', { tags: ['medium'] }, async () => {
    await p.run('canvas.set', { look: { background: { style: { name: 'off' } } } });
    const snap = p.models.camera.view().value;
    await p.run('camera.set', { camera: { radius: snap.radius / 4 } });
    const { tiled, untiled } = await both({ occlusion: { on: true }, shadow: { on: true }, outline: { on: true } });
    expect(tiled.tiles).toBeGreaterThan(1);
    expect(maxChannelDiff(tiled.image as Uint8Array, untiled.image as Uint8Array)).toBeLessThanOrEqual(1);
    await p.run('camera.set', { camera: { radius: snap.radius } });
  });

  it('a PNG through StructView.image, headless', { tags: ['medium'] }, async () => {
    const png = (await p.plugin.views.value[0].image({ size: 'hd' })) as Uint8Array;
    expect([...png.subarray(1, 4)]).toEqual([0x50, 0x4e, 0x47]);
  });
});

describe.skipIf(!gl || !existsSync(Fixture4v6x))(
  'export cost (heavy, native GL; 4V6X by `node scripts/fetch-large-fixtures.mjs`)',
  { tags: ['heavy'] },
  () => {
    let p: SceneTestPlugin;
    beforeAll(async () => {
      p = await sceneTestPlugin({ config: { export: { tile: { maxTargetPx: 4096 } } } });
      await load1cbs(p.engine, '4v6x', new Uint8Array(readFileSync(Fixture4v6x)) as never);
      await p.plugin.attachCanvas(headlessCanvasHost({ width: 512, height: 512, modules: { gl } }));
      await p.plugin.settle({ frames: true });
    }, 600_000);
    afterAll(() => p?.dispose());

    itWithin(
      'an 8K PNG of 4V6X',
      async (within) => {
        const png = await within(60_000, () => p.plugin.views.value[0].image({ size: '8k' }));
        expect((png as Uint8Array).length).toBeGreaterThan(0);
      },
      600_000,
    );

    it('a tiled 8,192² (targets capped at 4,096) peaks under `config.export.image.maxPixels`’ estimate', {
      timeout: 600_000,
    }, async () => {
      const before = process.memoryUsage().arrayBuffers;
      let peak = before;
      const timer = setInterval(() => (peak = Math.max(peak, process.memoryUsage().arrayBuffers)), 20);
      try {
        const r = await p.plugin.commands.run('export.image', { size: { width: 8192, height: 8192 }, format: 'rgba' });
        expect(r.ok).toBe(true);
      } finally {
        clearInterval(timer);
      }
      // the frame as RGBA, once more for the stitched copy the encoder reads, and a tile's read-back
      const estimate = p.plugin.config.export.image.maxPixels * 4;
      expect(peak - before).toBeLessThanOrEqual(2 * estimate + 4096 * 4096 * 4);
    });
  },
);
