/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { Task } from '@molstar/core/task';
import { unzip } from '@molstar/core/util/zip/zip';
import type { StructFile, StructPlugin, StructResult } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { recordingAssets, testStructPlugin } from '@molstar/struct-plugin/testing';
import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { readTable, tagsOf } from '../index.js';
import { AppModel } from '../struct/app-model.js';
import { AppExport, type AppExportArgs, type AppPackage } from '../struct-plugin.js';

// The viewer's scene as a page (the package's `_spec`, From the viewer): the command and the section's model, headless.

const Cif = readFileSync(resolve(process.cwd(), 'data/examples/1crn.cif'), 'utf8');
const Site = 'https://viewer.example.org/page';
const Remote = 'https://files.example.org/1crn.cif?token=SECRET';

let plugin: StructPlugin;
let served: Record<string, string>;
let net: ReturnType<typeof recordingAssets>;
beforeEach(async () => {
  served = {
    [Remote]: Cif,
    [`${Site}/molstar/molstar-view.global.js`]: 'var molstar',
    [`${Site}/mvs-story/mvs-story.global.js`]: 'var story',
  };
  net = recordingAssets((url) => served[url]);
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [AppExport.with({ runtime: Site })],
    assets: net,
    config: { security: { host: 'app' } },
  });
});
afterEach(() => plugin.dispose());

const run = (args: AppExportArgs = {}) =>
  (plugin.commands as unknown as { run(id: string, a: object): Promise<StructResult<AppPackage>> }).run(
    'export.app',
    args,
  );
const made = async (args?: AppExportArgs) => {
  const r = await run(args);
  if (!r.ok) throw new Error(r.message);
  return r.value!;
};
const filesOf = async ({ file }: AppPackage) => {
  const zipped = file.bytes.slice().buffer as ArrayBuffer;
  const files = (await Task.create('', (ctx) => unzip(ctx, zipped)).run()) as Record<string, Uint8Array>;
  return Object.fromEntries(Object.entries(files).map(([name, b]) => [name, new TextDecoder().decode(b)]));
};
const load = async (source: { url: string } | { data: string }) => {
  const r =
    'url' in source
      ? await plugin.commands.run('data.load-url', { url: source.url, format: 'mmcif' }, { origin: 'host' })
      : await plugin.api.data.loadData({ format: 'mmcif', ...source }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
};

describe('a scene as a page', () => {
  it('has all it reads beside it, and says what is in it: a key in an address too', async () => {
    await load({ url: Remote });
    const before = net.reads.length;
    const app = await made({ title: 'A <small> protein' });
    expect(app).toMatchObject({ title: 'A <small> protein', steps: 0, gaps: [] });
    expect(app.file.name).toBe('A-small-protein.zip');
    expect(app.items.map(({ kind, keys }) => [kind, keys])).toEqual([
      ['scene', undefined],
      ['file', ['token']],
      ['molstar', undefined],
    ]);
    // what the viewer holds is not read again
    expect(net.reads.slice(before)).not.toContain(Remote);
    const files = await filesOf(app);
    expect(Object.keys(files).sort()).toEqual([
      'HOW-TO-CHANGE.md',
      'LICENSES.txt',
      'app.js',
      'data/files.js',
      'icon.svg',
      'index.html',
      'molstar/molstar-view.global.js',
      'style.css',
    ]);
    expect(files['index.html']).toContain('<h1>A &lt;small&gt; protein</h1>');
    expect(Object.keys(readTable(files['data/files.js']) ?? {})).toEqual(['./scene.molsx', Remote]);
    for (const { name, attributes } of tagsOf(files['index.html']))
      if (name === 'script') expect(files).toHaveProperty([attributes.src]);
  }, 30_000);

  it('a person\u2019s own file is marked, snapshots are a story, one HTML file has it all', async () => {
    await load({ data: Cif });
    await plugin.commands.run('snapshot.add', { title: 'One' } as never);
    const app = await made({ format: 'html' });
    expect(app.steps).toBe(1);
    expect(app.items.filter((i) => i.isOwn)).toHaveLength(1);
    const html = new TextDecoder().decode(app.file.bytes);
    expect(app.file.name).toMatch(/\.html$/);
    expect(html).toContain('<mvs-story');
    expect(html).toContain('var story');
    expect(tagsOf(html).filter((t) => t.name === 'script' && t.attributes.src)).toEqual([]);
  }, 30_000);

  it('says what will not be there: a file that cannot be read again', async () => {
    await load({ url: Remote });
    await plugin.commands.run('snapshot.add', {
      title: 'One',
      description: '![a](https://files.example.org/gone.png)',
    } as never);
    const { gaps } = await made();
    expect(gaps.map((g) => g.what)).toEqual(['gone.png']);
  }, 30_000);

  it('is not made with nothing loaded, nor without the file that draws it: said where it was looked for', async () => {
    expect(await run()).toMatchObject({ ok: false });
    await load({ data: Cif });
    delete served[`${Site}/molstar/molstar-view.global.js`];
    const r = await run();
    expect(r).toMatchObject({ ok: false, message: expect.stringContaining(`${Site}/molstar/`) });
  }, 30_000);
});

it('the section saves what it listed, and lists it no more once the scene is another', async () => {
  const saved: StructFile[] = [];
  await load({ data: Cif });
  const model = new AppModel(plugin, { save: (f) => void saved.push(f) });
  expect(model.reason.value).toBeUndefined();
  expect(await model.make()).toContain('.zip');
  const { file } = model.made.value!;
  expect(saved).toEqual([]);
  await model.save();
  expect(saved).toEqual([file]);
  await load({ data: Cif });
  expect(model.made.value).toBeUndefined();
  model.dispose();
}, 30_000);
