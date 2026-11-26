/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { decodeMsgPack } from '@molstar/core/data/msgpack/decode';
import { Mat4 } from '@molstar/core/math/linear-algebra';
import { unzip } from '@molstar/core/util/zip/zip';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import {
  clearScene,
  exampleCif,
  load1cbs,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../../models/_test/scene-fixture.js';
import { Selection } from '../../selection/index.js';
import { ExportFiles } from '../files.js';
import type { StructFile } from '../../../engine/ports.js';

// The models' export (plugin › Canvas › Export, Models) and the state server's upload (plugin › Session), run headless
// to bytes.

let p: SceneTestPlugin;
beforeAll(async () => {
  p = await sceneTestPlugin({
    features: [...sceneFeatures(), Selection, ExportFiles],
    config: { session: { stateServer: 'https://states.example/api/' } } as never,
  });
});
afterAll(() => p.dispose());
afterEach(async () => {
  vi.unstubAllGlobals();
  await clearScene(p.engine);
});

const text = (f: StructFile) => new TextDecoder().decode(f.bytes);

/** The first atom's x in an mmCIF file (its `_atom_site` loop's Cartn_x column). */
function firstX(cif: string): number {
  const fields = cif.match(/^_atom_site\.\w+/gm)!;
  const atom = cif
    .match(/^ATOM .*$/m)![0]
    .trim()
    .split(/\s+/);
  return Number(atom[fields.indexOf('_atom_site.Cartn_x')]);
}

describe('export.models (v5’s model export)', () => {
  it('nothing loaded: blocked with the reason', async () => {
    await expect(p.run('export.models', {})).rejects.toMatchObject({ code: 'struct.command.nothing-loaded' });
  });

  it('one structure: an mmCIF file named by its label, its atoms and categories whole', async () => {
    await load1cbs(p.engine);
    const r = await p.run('export.models', { format: 'mmcif' });
    const file = r.data as StructFile;
    expect(file.name).toBe('1CBS.cif');
    const cif = text(file);
    expect(cif.startsWith('data_1CBS')).toBe(true);
    expect(cif).toContain('_atom_site.');
    expect(cif.match(/^ATOM|^HETATM/gm)?.length).toBeGreaterThan(1000);
  });

  it('BinaryCIF: one MessagePack file with the data block', async () => {
    await load1cbs(p.engine);
    const file = (await p.run('export.models', { format: 'bcif' })).data as StructFile;
    expect(file.name).toBe('1CBS.bcif');
    const decoded = decodeMsgPack(file.bytes) as { dataBlocks: { header: string }[]; encoder: string };
    expect(decoded.dataBlocks[0].header).toBe('1CBS');
  });

  it('two structures: a zip of their files (a name again numbered); a selection exports its atoms only', async () => {
    await load1cbs(p.engine);
    await load1cbs(p.engine, '1cbs-b');
    const zipped = (await p.run('export.models', {})).data as StructFile;
    expect(zipped.name).toBe('structures.cif.zip');
    const files = await unzip(SyncRuntimeContext, zipped.bytes.buffer as ArrayBuffer);
    expect(Object.keys(files).sort()).toEqual(['1CBS.cif', '1CBS_2.cif']);
  });

  it('a selection: its atoms only, the structures with none selected left out', async () => {
    await load1cbs(p.engine);
    await expect(p.run('export.models', { selection: true })).rejects.toMatchObject({
      code: 'struct.selection.empty',
    });
    await p.run('selection.set', { target: 'A:1-10' });
    const sel = (await p.run('export.models', { selection: true })).data as StructFile;
    expect(sel.name).toBe('1CBS.cif');
    const rows = text(sel).match(/^ATOM/gm)?.length ?? 0;
    expect(rows).toBeGreaterThan(10);
    expect(rows).toBeLessThan(200);
  });

  it('a structure moved (a superposition’s or a move’s transform): written where it is drawn, its selection too', async () => {
    const { structure } = await load1cbs(p.engine);
    const x0 = firstX(text((await p.run('export.models', {})).data as StructFile));
    await p.run('selection.set', { target: 'A:1-10' });
    const s0 = firstX(text((await p.run('export.models', { selection: true })).data as StructFile));
    await p.run('structure.transform', { structure, matrix: Mat4.fromTranslation(Mat4(), [30, 0, 0]) });
    expect(firstX(text((await p.run('export.models', {})).data as StructFile))).toBeCloseTo(x0 + 30, 2);
    // the selection's loci are the loaded structure's: remapped onto the moved one
    expect(firstX(text((await p.run('export.models', { selection: true })).data as StructFile))).toBeCloseTo(
      s0 + 30,
      2,
    );
  });

  it('a coarse (IHM) structure is left out with the reason, as v5 did; only it: nothing could be exported', async () => {
    await load1cbs(p.engine, '8zzh', exampleCif('ihm-coarse-8zzh.cif'));
    await expect(p.run('export.models', {})).rejects.toMatchObject({ code: 'struct.export.nothing' });
    expect(p.plugin.issues.value.some((i) => i.code === 'struct.export.skipped')).toBe(true);
    await load1cbs(p.engine);
    const file = (await p.run('export.models', {})).data as StructFile;
    expect(file.name).toBe('1CBS.cif');
  });
});

describe('session.upload (v5’s remote states)', () => {
  it('posts the state as JSON to the server’s set; no server: blocked with the reason', async () => {
    await load1cbs(p.engine);
    const fetch = vi.fn(async () => ({ ok: true, status: 200 }));
    vi.stubGlobal('fetch', fetch);
    const steps = p.models.history.steps.value.length;
    const r = await p.run('session.upload', { name: 'My view', description: 'a test' });
    // an output: no step
    expect(p.models.history.steps.value.length).toBe(steps);
    expect(r.data).toEqual({ url: 'https://states.example/api/set?name=My%20view&description=a%20test' });
    const [url, init] = fetch.mock.calls[0] as unknown as [string, RequestInit];
    expect(url).toBe('https://states.example/api/set?name=My%20view&description=a%20test');
    expect(init.method).toBe('POST');
    expect(JSON.parse(init.body as string)).toBeTypeOf('object');
    // the server refuses: said with its status
    vi.stubGlobal('fetch', async () => ({ ok: false, status: 500 }));
    await expect(p.run('session.upload', {})).rejects.toMatchObject({ code: 'struct.session.upload-failed' });
    // a state written as MessagePack is not posted
    const binary = await sceneTestPlugin({
      features: [...sceneFeatures(), ExportFiles],
      config: { session: { stateServer: 'https://states.example', encoding: 'msgpack' } } as never,
    });
    try {
      await load1cbs(binary.engine);
      await expect(binary.run('session.upload', {})).rejects.toMatchObject({ code: 'struct.session.not-json' });
    } finally {
      await binary.dispose();
    }
    const none = await sceneTestPlugin({ features: [...sceneFeatures(), ExportFiles] });
    try {
      await load1cbs(none.engine);
      await expect(none.run('session.upload', {})).rejects.toMatchObject({ code: 'struct.session.no-server' });
    } finally {
      await none.dispose();
    }
  });
});
