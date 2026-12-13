// @module-tag medium

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { createRequire } from 'node:module';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { headlessCanvasHost } from '@molstar/plugin-headless/headless-canvas-host';
import type { LoadResult } from '../../../load/types.js';
import type { StructPluginInternals } from '../../../plugin.js';
import type { SavedFile } from '../../../session/index.js';
import { testStructPlugin } from '../../../testing.js';
import { Volume } from '../index.js';
import { ccp4Map } from './fixtures.js';

// A direct volume's transfer function on a real node (plugin › Volumes): its control points and colors (the Volume
// Value theme over a custom domain) set by `volume.set-representation`, kept inline through a session saved and
// opened again. A direct volume's visual needs a GL context (nothing is drawn): the medium lane's native GL, skipped
// without `gl` (`pnpm native:install`).

const require = createRequire(import.meta.url);
let gl: typeof import('gl') | undefined;
try {
  gl = require('gl') as typeof import('gl');
  if (!gl(1, 1)) gl = undefined;
} catch {
  gl = undefined;
}

let p: StructPluginInternals;
beforeAll(async () => {
  if (!gl) return;
  p = (await testStructPlugin({ features: [Volume] })) as StructPluginInternals;
  await p.attachCanvas(headlessCanvasHost({ width: 64, height: 64, backend: 'webgl', modules: { gl } }));
});
afterAll(() => p?.dispose());

type Params = { type: { name: string; params: Record<string, unknown> }; colorTheme: { name: string } };
const params = (ref: string) => p.host.engine.state.data.cells.get(ref)!.transform.params as Params;
async function load() {
  const r = await p.api.data.loadVolume({ file: ccp4Map('blob.ccp4') });
  if (!r.ok) throw new Error(r.message);
  return r.value as LoadResult;
}

describe.skipIf(!gl)("a direct volume's transfer function, kept", { tags: ['medium'] }, () => {
  it('its control points and colors set on a real direct-volume node, saved and opened again', async () => {
    const r = await load();
    const volume = r.made.find((m) => m.kind === 'volume')!.ref;
    const added = await p.commands.run('volume.add-representation', { volume, type: 'direct-volume' });
    const ref = (added as { value?: { ref: string } }).value?.ref ?? '';
    expect(added).toMatchObject({ ok: true });
    const [v] = p.models.volumes.value;
    const points = [
      [0.2, 0],
      [0.5, 0.4],
      [0.8, 0],
    ];
    const set = await p.commands.run('volume.set-representation', {
      ref,
      params: {
        controlPoints: points,
        colorTheme: {
          name: 'volume-value',
          params: {
            colorList: {
              kind: 'interpolate',
              colors: [
                [0xff0000, 0.2],
                [0x00ff00, 0.5],
                [0x0000ff, 0.8],
              ],
            },
            domain: { name: 'custom', params: [v.stats.min, v.stats.max] },
          },
        },
      },
    });
    expect(set).toMatchObject({ ok: true });
    const kept = () => {
      const q = params(p.models.volumes.value[0].levels.find((l) => l.type === 'direct-volume')!.ref) as unknown as {
        type: { params: { controlPoints: number[][] } };
        colorTheme: { name: string; params: { domain: unknown; colorList: { colors: unknown[] } } };
      };
      return {
        points: q.type.params.controlPoints.map((c) => [c[0], c[1]]),
        theme: q.colorTheme.name,
        domain: q.colorTheme.params.domain,
        colors: q.colorTheme.params.colorList.colors,
      };
    };
    const before = kept();
    expect(before).toEqual({
      points,
      theme: 'volume-value',
      domain: { name: 'custom', params: [v.stats.min, v.stats.max] },
      colors: [
        [0xff0000, 0.2],
        [0x00ff00, 0.5],
        [0x0000ff, 0.8],
      ],
    });
    // the session keeps them inline: saved, cleared, opened again
    const file = (await p.commands.run('session.save', {})) as { ok: boolean; value?: SavedFile };
    expect(file.ok).toBe(true);
    await p.commands.run('session.clear', { confirm: true });
    expect(p.models.volumes.value).toEqual([]);
    const opened = await p.commands.run('session.open', { file: { name: file.value!.name, bytes: file.value!.bytes } });
    expect(opened).toMatchObject({ ok: true });
    await p.settle();
    expect(kept()).toEqual(before);
  });
});
