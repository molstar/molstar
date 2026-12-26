/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { ScenePluginSpec } from '@molstar/struct-plugin/mvs';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { chimerax, pymol, run, vmd } from '../struct/scripts.js';
import { example, ScriptPage } from './page.js';

// `run(view, script)`, whose reads a script's are, and its files (_spec §12).

const closes: (() => Promise<void>)[] = [];
afterEach(async () => {
  vi.unstubAllGlobals();
  for (const close of closes.splice(0)) await close();
});
async function pageOf(text = 'fetch 1cbs', options?: ConstructorParameters<typeof ScriptPage>[0]) {
  const p = new ScriptPage(options);
  closes.push(() => p.close());
  await p.shown(pymol(text));
  return p;
}

describe('run(view, script)', () => {
  it('answers, and is one step on what is shown', async () => {
    const p = await pageOf();
    const r = await run(p.view, pymol('color red, resi 5\ncount_atoms resn REA'));
    expect(r).toMatchObject({ ok: true, issues: [], files: [] });
    expect(r.outputs.map((o) => [o.line, o.kind])).toContainEqual([2, 'value']);
    expect(p.steps).toHaveLength(1);
    expect(p.steps[0].origin.kind).not.toBe('person');
  });

  it('that fails leaves nothing of it, and never rejects', async () => {
    const p = await pageOf();
    const before = p.picture;
    const r = await run(p.view, chimerax('color /A red\nshow /Z'));
    expect(r.ok).toBe(false);
    expect(r.issues[0].message).toMatch(/^line 2: /);
    expect(p.picture).toEqual(before);
    const gone = { ready: Promise.resolve(), plugin: Promise.resolve(undefined) };
    expect((await run(gone, pymol('as cartoon'))).issues[0].code).toBe('struct.mount.disposed');
    await expect(run(p.view, 'as cartoon' as never)).rejects.toThrow(/the script is pymol\(/);
  });

  it('works on a view that shows something else, which learns the language once', async () => {
    const plugin = await testStructPlugin({ replace: true, features: ScenePluginSpec().features });
    closes.push(() => plugin.dispose());
    const view = { ready: Promise.resolve(), plugin: Promise.resolve(plugin) };
    const files = [{ name: 'crambin.cif', data: example('1crn.cif') }];
    const [a, b] = await Promise.all([
      run(view, vmd('mol new crambin.cif', { files })),
      run(view, pymol('count_atoms all')),
    ]);
    expect([a.issues, b.issues]).toEqual([[], []]);
    expect(b.outputs.at(-1)?.text).toMatch(/327/);
  });

  it('has its own words for the run alone', async () => {
    const p = await pageOf();
    const words = [{ name: 'pocket', about: 'The ligand', select: 'resn REA' }];
    expect((await run(p.view, pymol('count_atoms pocket', { words }))).ok).toBe(true);
    expect((await run(p.view, pymol('count_atoms pocket'))).ok).toBe(false);
  });
});

describe('a file', () => {
  const File1 = [{ name: 'model.cif', data: example('1crn.cif') }];

  it('given is loaded with nothing read; the same bytes again are the same scene', async () => {
    const p = new ScriptPage();
    closes.push(() => p.close());
    await p.shown(pymol('load model.cif', { files: File1 }));
    await p.shown(pymol('load model.cif', { files: [{ name: 'model.cif', data: example('1crn.cif') }] }));
    expect(p.reads).toEqual([]);
    expect(p.structures).toHaveLength(1);
  });

  it.each([
    ['pymol', pymol('load data/model.cif')],
    ['vmd', vmd('mol new data/model.cif')],
    ['chimerax', chimerax('open data/model.cif')],
  ])('%s: that is not given is one beside the page', async (_, script) => {
    const p = await pageOf();
    p.reads.length = 0;
    vi.stubGlobal('document', { baseURI: 'https://lab.example/paper/index.html' });
    await p.shown(script);
    expect(p.reads).toEqual(['https://lab.example/paper/data/model.cif']);
  });

  it('is written by no scene, nor by a run', async () => {
    const p = await pageOf();
    const createElement = vi.fn();
    vi.stubGlobal('document', { createElement });
    const r = await p.shown(pymol('fetch 1cbs\npng figure.png'));
    expect(r.issues).toEqual([expect.objectContaining({ isHint: true, message: expect.stringMatching(/run\(view/) })]);
    await run(p.view, pymol('png figure.png'));
    expect(createElement).not.toHaveBeenCalled();
  });
});

describe('whose reads', () => {
  it('a file’s, unless the page says it wrote it', async () => {
    const p = await pageOf();
    const spy = vi.spyOn(p.plugin.commands, 'run');
    await p.show(pymol('fetch 1cbs\nas sticks'));
    await p.show(pymol('fetch 1cbs\nas spheres'), { readAs: 'host' });
    await run(p.view, pymol('as cartoon'));
    await run(p.view, pymol('as cartoon'), { readAs: 'host' });
    const of = spy.mock.calls
      .filter(([id]) => /^script\./.test(id as string))
      .map(([, , o]) => (o as { scope?: { origin: string } }).scope?.origin);
    expect(of).toEqual(['file', 'host', 'file', 'host']);
  });

  it('a script of the page’s address adds no command', async () => {
    const p = new ScriptPage({ origin: 'url' });
    closes.push(() => p.close());
    const words = [{ name: 'mine', about: 'Mine', args: [], run: () => 'as sticks' }] as never;
    const r = await p.show(pymol('fetch 1cbs\nmine', { words }));
    expect(r.ok).toBe(false);
    expect(r.issues[0].message).toMatch(/'mine' is not added/);
  });

  it('nothing else waits for a download', async () => {
    const p = await pageOf();
    let arrive!: () => void;
    p.held = new Promise((resolve) => (arrive = resolve));
    const loading = p.show(pymol('fetch 2ocj'));
    await vi.waitFor(() => expect(p.reads.at(-1)).toMatch(/2ocj/));
    const args = { target: 'ligand', color: 'lime' };
    expect((await p.plugin.commands.run('representation.color', args, { origin: 'person' })).ok).toBe(true);
    arrive();
    expect((await loading).ok).toBe(true);
  });
});
