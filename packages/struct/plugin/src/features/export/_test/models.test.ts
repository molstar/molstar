/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { until } from '@molstar/test-harness/wait';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { decodeMsgPack } from '@molstar/core/data/msgpack/decode';
import { Mat4 } from '@molstar/core/math/linear-algebra';
import { unzip } from '@molstar/core/util/zip/zip';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { DefaultAssetManager } from '@molstar/core/util/assets';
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

/** The network's asset manager (the global `fetch`, each test's stub): the state server's reads. */
const network = () => ({ manager: new DefaultAssetManager() });

let p: SceneTestPlugin;
beforeAll(async () => {
  p = await sceneTestPlugin({
    assets: network,
    features: [...sceneFeatures(), Selection, ExportFiles],
    // the state server's host listed for a person's runs (the Export view's origin)
    config: {
      session: { stateServer: 'https://states.example/api/' },
      security: { test: { person: { hosts: ['states.example'] } } },
    } as never,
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

/** `session.upload` as the Export view runs it (a person's), its failure thrown with its code. */
async function upload(on: SceneTestPlugin, args: object = {}, signal?: AbortSignal) {
  const r = await on.plugin.commands.run('session.upload', args, { origin: 'person', ...(signal ? { signal } : {}) });
  if (!r.ok) throw Object.assign(new Error(r.message), { code: r.detail?.code ?? r.code });
  return r.value as { url: string; id: string };
}

describe('session.upload (v5’s remote states)', () => {
  /** The state server: `set` answers nothing (v5's), `list` its entries; each request recorded. */
  function server(entries: object[] = [], status = 200) {
    const calls: [string, RequestInit][] = [];
    const fetch = vi.fn(async (url: string, init: RequestInit) => {
      calls.push([url, init]);
      if (status !== 200) return new Response('no', { status });
      return new Response(url.endsWith('/list') ? JSON.stringify(entries) : '', { status: 200 });
    });
    vi.stubGlobal('fetch', fetch);
    return calls;
  }

  it('posts the state as JSON through the read policy, without credentials; returns the state’s own link', async () => {
    await load1cbs(p.engine);
    const calls = server([
      { id: 'old', name: 'My view', timestamp: 1 },
      { id: 'other', name: 'Else', timestamp: 3 },
      { id: 'new', name: 'My view', timestamp: 2 },
    ]);
    const steps = p.models.history.steps.value.length;
    const r = await upload(p, { name: 'My view', description: 'a test' });
    // an output: no step
    expect(p.models.history.steps.value.length).toBe(steps);
    expect(r).toEqual({ url: 'https://states.example/api/get/new', id: 'new' });
    const [url, init] = calls[0];
    expect(url).toBe('https://states.example/api/set?name=My%20view&description=a%20test');
    expect(init.method).toBe('POST');
    expect(init.credentials).toBe('omit');
    expect(init.signal).toBeInstanceOf(AbortSignal);
    expect(JSON.parse(init.body as string)).toBeTypeOf('object');
    expect(calls[1][0]).toBe('https://states.example/api/list');
  });

  it("a run given a scope only is judged as its scope's origin (`runOrigin`), never a person's", async () => {
    await load1cbs(p.engine);
    server([{ id: 'x', name: '', timestamp: 1 }]);
    const assets = p.engine.managers.asset as { forScope?: (s: { origin: string }) => unknown };
    expect(assets.forScope).toBeTypeOf('function');
    const spy = vi.spyOn(assets as Required<typeof assets>, 'forScope');
    try {
      await p.plugin.commands.run('session.upload', {}, { scope: { origin: 'host' } });
      expect(spy.mock.calls.at(-1)?.[0]).toEqual({ origin: 'host' });
      // an address sends nothing
      expect(await p.plugin.commands.run('session.upload', {}, { scope: { origin: 'url' } })).toMatchObject({
        ok: false,
        detail: { code: 'struct.security.link-refused' },
      });
    } finally {
      spy.mockRestore();
    }
  });

  it('a server that answers with the id: that link, no list read', async () => {
    await load1cbs(p.engine);
    const fetch = vi.fn(async () => new Response(JSON.stringify({ id: 'abc' }), { status: 200 }));
    vi.stubGlobal('fetch', fetch);
    expect(await upload(p)).toEqual({ url: 'https://states.example/api/get/abc', id: 'abc' });
    expect(fetch).toHaveBeenCalledTimes(1);
  });

  it('the run’s signal reaches the request: aborted, the upload ends aborted', async () => {
    await load1cbs(p.engine);
    let seen: AbortSignal | undefined;
    vi.stubGlobal('fetch', (_url: string, init: RequestInit) => {
      seen = init.signal!;
      return new Promise((_, reject) => init.signal!.addEventListener('abort', () => reject(init.signal!.reason)));
    });
    const c = new AbortController();
    const run = upload(p, {}, c.signal).then(
      () => 'done',
      (e: { code: string }) => e.code,
    );
    await until(() => !!seen);
    expect(seen).toBeDefined();
    c.abort();
    expect(await run).toBe('aborted');
    expect(seen!.aborted).toBe(true);
  });

  it('the server refuses: said with its status; a binary state is not posted; no server, or not https: blocked', async () => {
    await load1cbs(p.engine);
    server([], 500);
    await expect(upload(p)).rejects.toMatchObject({
      code: 'struct.session.upload-failed',
      message: 'The state server answered 500',
    });
    // a state written as MessagePack is not posted
    const binary = await sceneTestPlugin({
      assets: network,
      features: [...sceneFeatures(), ExportFiles],
      config: {
        session: { stateServer: 'https://states.example', encoding: 'msgpack' },
        security: { test: { person: { hosts: ['states.example'] } } },
      } as never,
    });
    try {
      await load1cbs(binary.engine);
      await expect(upload(binary)).rejects.toMatchObject({ code: 'struct.session.not-json' });
    } finally {
      await binary.dispose();
    }
    const none = await sceneTestPlugin({ features: [...sceneFeatures(), ExportFiles] });
    try {
      await load1cbs(none.engine);
      await expect(upload(none)).rejects.toMatchObject({ code: 'struct.session.no-server' });
    } finally {
      await none.dispose();
    }
    const plain = await sceneTestPlugin({
      assets: network,
      features: [...sceneFeatures(), ExportFiles],
      config: { session: { stateServer: 'http://states.example' } } as never,
    });
    try {
      await load1cbs(plain.engine);
      await expect(upload(plain)).rejects.toMatchObject({ code: 'struct.session.insecure-server' });
    } finally {
      await plain.dispose();
    }
  });

  it('the read policy judges the server: a private-network server is refused before anything is sent', async () => {
    const local = await sceneTestPlugin({
      assets: network,
      features: [...sceneFeatures(), ExportFiles],
      config: { session: { stateServer: 'https://192.168.1.5/api' } } as never,
    });
    try {
      await load1cbs(local.engine);
      const calls = server();
      await expect(upload(local)).rejects.toMatchObject({
        code: expect.stringMatching(/^struct\.security\./),
      });
      expect(calls).toEqual([]);
    } finally {
      await local.dispose();
    }
  });
});
