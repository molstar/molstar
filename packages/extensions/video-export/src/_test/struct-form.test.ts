/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import type { StructFile, StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { manualClock, testStructPlugin } from '@molstar/struct-plugin/testing';
import { fakeImagePass, standInCanvasHost, withImagePass } from '@molstar/struct-plugin/testing-canvas';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import type { VideoRendererBackend } from '../backend.js';
import { AnimationModel } from '../struct/animation-model.js';
import { type VideoExportArgs, videoExport } from '../struct-plugin.js';

// Export › Animation's form (the package's `_spec`, Viewer part, Defaults): it opens on `config.video.defaults`, every
// row they name, and sends them back as they are; v5's free axis; a render whose view went.

const Examples = new URL('../../../../../data/examples/', import.meta.url);

let gate: Promise<void> | undefined;
const backend: VideoRendererBackend = {
  name: 'Recording',
  dimensionAlignment: 1,
  getParams: async () => ({}),
  validate: async () => undefined,
  async create() {
    return {
      addFrame: () => gate,
      finalize: () => ({ data: new Uint8Array(10), mimeType: 'video/mp4', extension: 'mp4' }),
      dispose: () => {},
    };
  },
};

const defaults: VideoExportArgs = {
  animation: 'rock',
  params: { angle: 25, swings: 2, axis: { x: 1, y: 0, z: 0 } },
  length: 2,
  fps: 25,
  format: 'webm',
  quality: 'bitrate',
  encoding: { codec: 'vp9', bitrate: 12, bitrateMode: 'constant', keyFrameInterval: 4, alpha: 'keep' },
  name: 'clip',
};

let plugin: StructPlugin;
const saved: StructFile[] = [];
const ports = { save: (f: StructFile) => void saved.push(f) };

beforeAll(async () => {
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [videoExport({ backend })],
    clock: manualClock(),
    config: { video: { defaults } },
  });
  const r = await plugin.api.data.loadData(
    { data: new Uint8Array(readFileSync(new URL('1cbs_updated.cif', Examples))), format: 'mmcif' } as never,
    { origin: 'host' },
  );
  if (!r.ok) throw new Error(r.message);
  await plugin.settle();
  await plugin.attachCanvas(withImagePass(standInCanvasHost([64, 48]), fakeImagePass()).host);
  await plugin.extensions.load('video-export');
});
afterAll(() => plugin.dispose());

describe('Export › Animation’s form and config.video.defaults', () => {
  it('opens on every row the defaults name, and sends them back unchanged', () => {
    const m = new AnimationModel(plugin, ports);
    try {
      expect(m.form.values.value).toMatchObject({
        animation: 'rock',
        angle: 25,
        swings: 2,
        axis: 'custom',
        axisX: 1,
        axisY: 0,
        axisZ: 0,
        length: 2,
        rate: '25',
        format: 'webm',
        quality: 'bitrate',
        name: 'clip',
        encoding: { codec: 'vp9', bitrate: 12, bitrateMode: 'constant', keyFrameInterval: 4, alpha: 'keep' },
      });
      expect(m.args()).toMatchObject({
        ...defaults,
        params: { angle: 25, swings: 2, axis: { x: 1, y: 0, z: 0 } },
        encoding: defaults.encoding,
      });
    } finally {
      m.dispose();
    }
  });

  it("v5's free axis: Axis Custom with x, y, z (camera space)", () => {
    const m = new AnimationModel(plugin, ports);
    try {
      m.form.set('animation', 'spin');
      m.form.set('axis', 'custom');
      m.form.set('axisX', 0.5);
      expect(m.args().params).toMatchObject({ axis: { x: 0.5, y: 0, z: 0 } });
      m.form.set('axis', 'up');
      expect(m.args().params).toMatchObject({ axis: 'up' });
    } finally {
      m.dispose();
    }
  });

  it('a render whose view went mid-run: the file saved, and the next view shows it with Save again', async () => {
    let open!: () => void;
    gate = new Promise((r) => (open = r));
    const m = new AnimationModel(plugin, ports);
    m.form.set('length', 0.2);
    const rendering = m.render();
    for (let i = 0; i < 20; i++) await Promise.resolve();
    m.dispose();
    open();
    gate = undefined;
    expect(await rendering).toMatch(/^Saved clip\.mp4/);
    expect(saved.map((f) => f.name)).toContain('clip.mp4');
    const next = new AnimationModel(plugin, ports);
    try {
      expect(next.footer.value).toMatchObject({ kind: 'saved', result: { file: { name: 'clip.mp4' } } });
    } finally {
      next.dispose();
    }
  });
});
