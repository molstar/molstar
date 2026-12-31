/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { createServer } from 'node:http';
import type { AddressInfo } from 'node:net';
import { mkdir, mkdtemp, readdir, readFile, rm, symlink, writeFile } from 'node:fs/promises';
import { tmpdir } from 'node:os';
import { dirname, join, sep } from 'node:path';
import { runInNewContext } from 'node:vm';
import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { canSymlink } from '@molstar/test-harness/platform';
import { type Opened, whatAndWhere } from '../check.js';
import { changesOf, checkWords, helpOf, main } from '../cli.js';
import { findData } from '../data.js';
import { molstarAddress } from '../molstar-files.js';
import { pack, type PackOptions } from '../pack.js';
import { linesOnlyIn } from '../press.js';

// The steps on apps in a folder, with a small stand-in for Mol*'s file and for the databases: no network, no browser
// (`check` runs one: `check.test.ts`).

let folder: string;
const entries = async (ids: readonly string[]) =>
  ids.map((id) => ({ address: `https://db.org/${id}.bcif`, bytes: new TextEncoder().encode(`entry ${id}`) }));
const put = async (files: Record<string, string>, under = 'app') => {
  for (const [name, text] of Object.entries(files)) {
    const path = join(folder, under, name);
    await mkdir(dirname(path), { recursive: true });
    await writeFile(path, text);
  }
};
const read = (path: string) => readFile(join(folder, path), 'utf8');
/** Everything under a folder, named with `/` */
const all = async (under: string) =>
  (await readdir(join(folder, under), { recursive: true })).map((f) => f.split(sep).join('/')).sort();
const packIt = (o: Partial<PackOptions> = {}) =>
  pack({ app: join(folder, 'app'), out: join(folder, 'out'), molstar: join(folder, 'mol/view'), entries, ...o });

beforeEach(async () => {
  folder = await mkdtemp(join(tmpdir(), 'molstar-app-test-'));
  await put(
    {
      'molstar-view.js':
        '// Mol* 6.1.0. What is in here\nexport{a as mount,b as structure,c as panels,a as mountSequence,a as Sequence}from"./chunks/x.js";',
      'chunks/x.js': 'export const a = 1, b = 2, c = 3;',
      'molstar-view.global.js': 'globalThis.molstar = { mount: (...a) => said.push(a), structure: (e) => e };',
      'molstar-view.light.global.js':
        'globalThis.molstar = { mount: (...a) => said.push(a), structure: (e) => e }; // light',
    },
    'mol/view',
  );
  await put(
    {
      'mvs-story.js': 'import "./chunks/s.js";',
      'chunks/s.js': 'export const s = 1;',
      'mvs-story.global.js': 'said.push("mvs-story");',
      'mvs-story.light.global.js': 'said.push("mvs-story"); // light',
    },
    'mol/view',
  );
  await put({ 'first-picture.json': '["molstar-view.js", "chunks/x.js", "chunks/gone.js"]' }, 'mol/view');
});
afterEach(() => rm(folder, { recursive: true, force: true }));

/** Runs the plain scripts of a packed page, in order, as a browser does from a disk; what `mount` was given. */
async function open(under = 'out') {
  const html = await read(`${under}/index.html`);
  const said: unknown[] = [];
  const scope = {
    said,
    document: { baseURI: 'file:///x/index.html' },
    fetch: async (a: string) => Promise.reject(new Error(`network: ${a}`)),
    ...{ URL, Response, Uint8Array, atob, console },
  };
  const srcs = [...html.matchAll(/<script(?: defer)? src="([^"]+)">/g)].map((m) => m[1]);
  for (const src of srcs) runInNewContext(await read(`${under}/${src}`), scope);
  await new Promise((r) => setTimeout(r, 20));
  return { html, said, srcs };
}

const Page =
  '<!DOCTYPE html>\n<head><title>A</title></head><div id="a"></div><script type="module" src="main.ts"></script>';
const App = {
  'index.html': Page,
  'main.ts': `import { mount, structure } from 'molstar';
import { residue } from './lib/residue';
// structure('9zzz') is not read
const rows: unknown = await (await fetch('./rows.json')).json();
mount('a', structure('1tup'), rows, residue as number);`,
  'lib/residue.ts': 'export const residue: number = 175;',
  'rows.json': '[1,2]',
};

describe('pack', () => {
  it('an app with modules, types and a file of its own: one plain script after another, and it runs from a disk', async () => {
    await put(App);
    const report = await packIt();
    expect(report).toMatchObject({ layout: 'file', molstar: 'ready-made', left: [] });
    expect(report.data.map((d) => d.name)).toEqual(['./rows.json', 'https://db.org/1tup.bcif']);
    const { html, said, srcs } = await open();
    expect(srcs).toEqual(['data/files.js', 'molstar/molstar-view.light.global.js', 'app.js']);
    expect(html).not.toContain('type="module"');
    expect(said).toEqual([['a', '1tup', [1, 2], 175]]);
    // the app is as it was, and is in the package to go on from
    expect(await read('app/index.html')).toBe(Page);
    expect(await read('out/source/main.ts')).toBe(App['main.ts']);
  });

  it('as modules: the files where the code reads them, Mol* in its chunks', async () => {
    await put(App);
    await packIt({ layout: 'modules', source: false });
    const there = await all('out');
    expect(there).toEqual(expect.arrayContaining(['rows.json', 'molstar/chunks/x.js', 'data/1tup.bcif', '.nojekyll']));
    expect(there.some((f) => /global|source/.test(f))).toBe(false);
    expect(await read('out/app.js')).toMatch(/from\s*"\.\/molstar\/molstar-view\.js"/);
  });

  it('as modules: the page names what its first picture loads, where it starts with one', async () => {
    const hints = async (main: string, more: Record<string, string> = {}, layout: 'file' | 'modules' = 'modules') => {
      await put({ 'index.html': Page, 'main.ts': main, ...more });
      await packIt({ layout });
      return [...(await read('out/index.html')).matchAll(/<link rel="modulepreload" href="([^"]+)">/g)].map(
        (m) => m[1],
      );
    };
    const all = ['molstar/molstar-view.js', 'molstar/chunks/x.js'];
    const scene = `import { mount as show, structure } from 'molstar'; show('a', structure('1tup'));`;
    expect(await hints(scene)).toEqual(all);
    expect(await hints(scene, {}, 'file')).toEqual([]);
    expect(await hints(`import './scene.ts';`, { 'scene.ts': scene })).toEqual(all);
    expect(await hints(`import * as m from 'molstar'; m.mount('a');`)).toEqual(all);
    // (a click loads it, or it is no scene)
    expect(await hints(`document.onclick = () => import('./scene.ts');`)).toEqual([]);
    expect(await hints(`import { structure } from 'molstar'; document.title = String(structure);`)).toEqual([]);
  });

  it('as modules: the page names the files of the graphics backend that the browser has, not of both', async () => {
    const chunks = { 'chunks/gpu.js': 'export {}', 'chunks/gl.js': 'export {}' };
    const list = '{ "webgpu": ["chunks/gpu.js", "chunks/gone.js"], "webgl": ["chunks/gl.js"] }';
    await put({ ...chunks, 'first-picture-backends.json': list }, 'mol/view');
    await put({
      'index.html': Page,
      'main.ts': `import { mount, structure } from 'molstar'; mount('a', structure('1tup'));`,
    });
    await packIt({ layout: 'modules' });
    const html = await read('out/index.html');
    expect(html.match(/<link rel="modulepreload" href="[^"]*g(?:pu|l)\.js"/g)).toBeNull();
    const script = /<script>(for [^<]*)<\/script>/.exec(html)![1];
    const named = (navigator: object) => {
      const links: { rel: string; href: string }[] = [];
      const document = { createElement: () => ({}), head: { append: (l: (typeof links)[0]) => links.push(l) } };
      runInNewContext(script, { navigator, document });
      return links;
    };
    expect(named({ gpu: {} })).toEqual([{ rel: 'modulepreload', href: 'molstar/chunks/gpu.js' }]);
    expect(named({})).toEqual([{ rel: 'modulepreload', href: 'molstar/chunks/gl.js' }]);
  });

  it('with the light Mol* in one file, all of it where the code names what that has not, or on request', async () => {
    const scriptsOf = async (o: Partial<PackOptions>, code: string) => {
      await rm(join(folder, 'out'), { recursive: true, force: true });
      await put({ 'index.html': Page, 'main.ts': code });
      const { molstarSize } = await packIt(o);
      return [molstarSize, (await open()).srcs.filter((s) => s.startsWith('molstar/'))];
    };
    const mount = `import { mount, structure } from 'molstar'; mount('a', structure('1tup'));`;
    const full = ['full', ['molstar/molstar-view.global.js']];
    expect(await scriptsOf({}, mount)).toEqual(['light', ['molstar/molstar-view.light.global.js']]);
    expect(await scriptsOf({ full: true }, mount)).toEqual(full);
    expect(await scriptsOf({}, `${mount} globalThis.said.push('sequence.show');`)).toEqual(full);
    expect(await scriptsOf({}, `import { mountSequence } from 'molstar'; String(mountSequence);`)).toEqual(full);
    // (a version with no light one)
    await rm(join(folder, 'mol/view/molstar-view.light.global.js'));
    expect(await scriptsOf({}, mount)).toEqual(full);
  });

  it('as one page, with nothing beside it', async () => {
    await put({ ...App, 'a.css': 'p{color:red}', 'index.html': `<link rel=stylesheet href=a.css>${Page}` });
    const report = await packIt({ out: join(folder, 'one.html') });
    expect(report.notes).toEqual([]);
    expect(await read('one.html')).not.toMatch(/<(?:script|link)[^>]+(?:src|href)=/);
    await expect(packIt({ out: join(folder, 'two.html'), layout: 'modules' })).rejects.toThrow('no modules');
  });

  it('of an npm package: in the bundle, its licence beside it; no Mol* where none is imported', async () => {
    await put({
      'index.html': Page,
      'main.ts': `import { a } from 'pkg'; document.title = a;`,
      'node_modules/pkg/package.json': '{"name":"pkg","version":"1.2.3","license":"MIT","main":"i.js"}',
      'node_modules/pkg/i.js': `exports.a = 'of pkg'`,
      'node_modules/pkg/LICENSE': 'Copyright somebody',
    });
    const report = await packIt();
    expect(report.molstar).toBe('none');
    expect(await read('out/app.js')).toContain('of pkg');
    expect(await read('out/LICENSES.txt')).toMatch(/pkg 1\.2\.3 \(MIT\)\s+Copyright somebody/);
    expect(await readdir(join(folder, 'out/source'))).not.toContain('node_modules');
  });

  it('nothing is written when something cannot be: each named, with what to do', async () => {
    await put({ ...App, 'index.html': `${Page}<img src="no.png">` });
    await expect(packIt()).rejects.toMatchObject({ message: expect.stringContaining('no.png') });
    await put({ 'index.html': Page, 'main.ts': `import x from 'nowhere-here'; x()` });
    await expect(packIt()).rejects.toMatchObject({ next: [expect.stringContaining('npm install nowhere-here')] });
    await put({ 'main.ts': `import { panels } from 'molstar'; panels()` });
    await expect(packIt()).rejects.toMatchObject({ next: [expect.stringContaining('--layout modules')] });
    await put({ 'main.ts': `import '../secret'` });
    await put({ 'secret.ts': 'alert(1)' }, '');
    await expect(packIt()).rejects.toThrow('outside the app');
    expect(await readdir(folder)).not.toContain('out');
  });

  it('writes over a package it made, never over a folder of somebody', async () => {
    await put(App);
    await packIt();
    await put({ 'main.ts': `document.title = 'again'` });
    await packIt();
    expect(await read('out/app.js')).toContain('again');
    await put({ 'thesis.txt': 'mine' }, 'other');
    await expect(packIt({ out: join(folder, 'other') })).rejects.toThrow('did not make');
    expect(await readdir(join(folder, 'other'))).toEqual(['thesis.txt']);
  });

  it('keeps secrets of the folder out of the source it carries', async () => {
    await put({ ...App, '.env': 'KEY=1', '.env.local': 'KEY=2', '.git/config': 'x' });
    await packIt();
    expect((await readdir(join(folder, 'out/source'))).filter((f) => f.startsWith('.'))).toEqual([]);
  });
});

describe('what an app names on the network', () => {
  let server: ReturnType<typeof createServer>;
  let at: string;
  beforeAll(async () => {
    const files: Record<string, [string, string]> = {
      '/lib.js': ['text/javascript', `import { b } from './b.js'; export const a = b;`],
      '/b.js': ['text/javascript', `export const b = 'from afar';`],
      '/my.cif': ['text/plain', 'data_my'],
      '/s.css': ['text/css', '@font-face{src:url(/f.woff2)}'],
      '/f.woff2': ['font/woff2', 'WOFF'],
    };
    server = createServer((q, r) => {
      const f = files[q.url!];
      r.writeHead(f ? 200 : 404, { 'content-type': f?.[0] ?? 'text/plain' }).end(f?.[1]);
    });
    await new Promise<void>((done) => server.listen(0, '127.0.0.1', done));
    at = `http://127.0.0.1:${(server.address() as AddressInfo).port}`;
  });
  afterAll(() => void server.close());

  it('is brought in: a module and what it imports, a style and its font, a data file', async () => {
    await put({
      'index.html': `<link rel="stylesheet" href="${at}/s.css">${Page}`,
      'main.ts': `import { a } from '${at}/lib.js'; document.title = a + '${at}/my.cif';`,
    });
    const report = await packIt();
    expect(await read('out/app.js')).toContain('from afar');
    expect(report.data.map((d) => d.name)).toEqual([`${at}/my.cif`]);
    expect(await read('out/index.html')).not.toContain(at);
    expect(await read('out/styles/1-s.css')).toContain('data:font/woff2');
  });

  it('what is not there fails the pack, or stays outside when that is allowed', async () => {
    await put({ 'index.html': Page, 'main.ts': `document.title = '${at}/none.cif'` });
    await expect(packIt()).rejects.toThrow('answered 404');
    expect((await packIt({ allowNetwork: true })).left).toEqual([`${at}/none.cif`]);
  });
});

describe('files of somebody', () => {
  it('are never written over nor removed: beside a package, in it, or the app itself', async () => {
    await put(App);
    await packIt();
    await put({ CNAME: 'my.org', '.git/config': 'x', 'notes/mine.txt': 'mine' }, 'out');
    await put({ 'main.ts': `document.title = 'again'` });
    await packIt();
    expect(await all('out')).toEqual(expect.arrayContaining(['CNAME', '.git/config', 'notes/mine.txt', 'app.js']));
    // (what the first had and the second has not is gone)
    expect(await all('out')).not.toContain('molstar');
    // changed since
    await put({ 'source/main.ts': 'my work' }, 'out');
    await expect(packIt()).rejects.toThrow('source/main.ts');
    // going on from `source/`
    const at = { app: join(folder, 'out/source'), source: false };
    await expect(packIt(at)).rejects.toThrow('The app is in');
    expect(await read('out/source/main.ts')).toBe('my work');
    await expect(packIt({ app: join(folder, 'app/index.html'), out: join(folder, 'app/index.html') })).rejects.toThrow(
      'did not make',
    );
    expect(await read('app/index.html')).toBe(Page);
  });

  it('a page’s own out of its folder is neither read nor written', async () => {
    await put({ 'logo.png': 'secret', 'logo.json': '{}' }, '');
    await put({ 'index.html': `<img src="../logo.png">${Page}`, 'main.ts': `document.title = '../logo.json'` });
    await expect(packIt()).rejects.toThrow('outside the app');
    await put({ 'index.html': Page });
    const report = await packIt();
    expect(report.data).toEqual([]);
    expect(report.notes.join()).toContain('../logo.json');
  });

  it('nor by a link in its folder to another', async () => {
    await put({ 'logo.png': 'secret' }, 'beside');
    await put({ 'index.html': `<img src="l/logo.png">${Page}`, 'main.ts': '' });
    // a junction: Windows lets anyone make one
    await symlink(join(folder, 'beside'), join(folder, 'app/l'), 'junction');
    await expect(packIt()).rejects.toThrow('outside the app');
  });

  // links to files need a right Windows gives only in Developer Mode or to an administrator
  it.skipIf(!canSymlink())('nor by a link to a file', async () => {
    await put({ 'logo.png': 'secret' }, '');
    await put({ 'index.html': `<img src="l.png">${Page}`, 'main.ts': '' });
    await symlink(join(folder, 'logo.png'), join(folder, 'app/l.png'));
    await expect(packIt()).rejects.toThrow('outside the app');
  });

  it('of a page alone, only what it uses goes in; keys and settings never', async () => {
    const secrets = { 'tax.pdf': 'x', id_rsa: 'x', '.npmrc': 'x', 'my.key': 'x' };
    await put({ ...App, ...secrets, 'a.png': 'A', 'index.html': `<img src="a.png">${Page}` });
    const report = await packIt({ app: join(folder, 'app/index.html') });
    expect(report.source).toEqual(['a.png', 'index.html', 'lib/residue.ts', 'main.ts', 'rows.json']);
    expect((await packIt()).source).toEqual([
      'a.png',
      'index.html',
      'lib/residue.ts',
      'main.ts',
      'rows.json',
      'tax.pdf',
    ]);
  });

  it('of the same names as ours keep their names', async () => {
    await put({
      ...App,
      'index.html': `<script src="app.js"></script>${Page}`,
      'app.js': 'said.push("classic")',
      'out/keep.ts': '1',
    });
    const report = await packIt({ out: join(folder, 'elsewhere/out') });
    expect(report.source).toContain('out/keep.ts');
    const { said } = await open('elsewhere/out');
    expect(said[0]).toBe('classic');
    expect(said).toHaveLength(2);
  });
});

describe('usual pages', () => {
  it('a plain script: its data is found, whatever string is before it, and a table made before goes on', async () => {
    const run = (...argv: string[]) => main(argv, { out: () => {}, err: () => {} });
    await put({ 'computed.cif': 'data_c', 'données (1).cif': 'data_d', 'my.cif': 'data_m' });
    await run('data', join(folder, 'app/data'), join(folder, 'app/computed.cif'));
    await put({
      'index.html':
        '<script src="data/files.js"></script><script src="https://cdn.jsdelivr.net/npm/molstar@6.1.0/build/view/molstar-view.global.js"></script><script src="main.js"></script>',
      'main.js': `molstar.mount("p", molstar.structure("./my.cif")); globalThis.q = "./données (1).cif"; void { entry: "2024" }; globalThis.long = "${'word.'.repeat(80)}x"; globalThis.nul = "a\\0b.cif"; /["']/.test("x");`,
    });
    const report = await packIt({ entries: async () => Promise.reject(new Error('no such entry')) });
    expect(report.data.map((d) => d.name)).toEqual(['./computed.cif', './données (1).cif', './my.cif']);
    expect(report.notes.join()).toContain("'2024'");
    expect((await open()).said).toEqual([['p', './my.cif']]);
  });

  it('chunks, side effects, an import map, `import.meta`: the code runs as it did', async () => {
    await put({
      'package.json': '{"sideEffects":false}',
      'index.html': `<script type="importmap">{"imports":{"u":"./vendor/u.js"}}</script><script type="module" src="src/main.js"></script>`,
      'src/main.js': `import './side.js'; import { u } from 'u'; import { mount } from 'molstar'; import('./late.js');
        mount(u, import.meta.env.PROD, await (await fetch(new URL('./t.json', import.meta.url))).json());`,
      'src/side.js': `said.push('side')`,
      'src/late.js': `import { mount } from 'molstar'; export const late = mount;`,
      'src/t.json': '[3]',
      'vendor/u.js': `export const u = 'mapped';`,
    });
    const report = await packIt();
    expect(report.notes).toEqual([]);
    expect((await open()).said).toEqual(['side', ['mapped', true, [3]]]);
    await packIt({ layout: 'modules', out: join(folder, 'mod') });
    for (const f of (await all('mod')).filter((n) => /^[\w-]+\.js$/.test(n)))
      for (const [, at] of (await read(`mod/${f}`)).matchAll(/from\s*"(\.[^"]+)"/g))
        expect(await all('mod')).toContain(at.slice(2));
  });
  it('of a build (Vite): its chunks are asked for nowhere else, a chunk’s styles are the page’s', async () => {
    const deps =
      'const __vite__mapDeps=(i,m=__vite__mapDeps,d=(m.f||(m.f=["./late.js","./late.css"])))=>i.map(i=>d[i]);';
    await put({
      'index.html': '<script type="module" src="./assets/main.js"></script>',
      'assets/main.js': `${deps}
        const load = (f, deps) => deps.length ? Promise.reject(new Error('gone: ' + deps)) : f();
        load(() => import('./late.js'), __vite__mapDeps([0, 1])).then((m) => said.push(m.late));`,
      'assets/late.js': `export const late = 'late';`,
      'assets/late.css': '.late { color: red }',
    });
    await packIt();
    expect((await open()).said).toEqual(['late']);
    expect(await read('out/app.css')).toContain('.late');
  });
  it('every file that the page and its code name is there, or is told', async () => {
    const pictures = Object.fromEntries(['s1', 's2', 'post', 'bg', 'st', '100%', 'js'].map((n) => [`p/${n}.png`, n]));
    await put({
      ...pictures,
      'w.js': 'postMessage(1)',
      'index.html': `<style>p{background:url(p/bg.png)}</style><img src="p/100%.png" srcset="p/s1.png 1x, /p/s2.png 2x">
        <video poster="p/post.png"></video><i style="background:url('p/st.png')"></i><script type="module" src="a/main.js"></script>`,
      'a/main.js': `document.title = "/p/js.png"; new Worker(new URL('../w.js', import.meta.url));`,
    });
    const report = await packIt();
    const there = await all('out');
    for (const f of ['p/s1.png', 'p/s2.png', 'p/post.png', 'p/100%.png', 'p/js.png', 'w.js'])
      expect(there).toContain(f);
    const html = await read('out/index.html');
    expect(html).toContain('2x');
    expect(html).not.toMatch(/"\/p\/|, \/p\//);
    expect(html.match(/url\(["']?data:/g)).toHaveLength(2);
    expect(await read('out/app.js')).toContain('./p/js.png');
    expect(report.notes.join()).toContain('w.js is a worker');
    await packIt({ out: join(folder, 'one.html') });
    expect(await read('one.html')).not.toMatch(/p\/\w+\.png/);
  });

  it('a page whose addresses are from another place is told; the steps write over nobody', async () => {
    await put({ 'index.html': `<base href="static/">${Page}` });
    await expect(packIt()).rejects.toThrow('<base');
    let said = '';
    const io = { out: (t: string) => (said += t), err: (t: string) => (said += t) };
    await put({ LICENSE: 'mine', 'my.cif': 'x', 'data/my.cif': 'mine' }, 'site');
    const site = join(folder, 'site');
    expect(await main(['runtime', site, '--molstar', join(folder, 'mol/view')], io)).toBe(0);
    await put({ LICENSE: 'of Mol*' }, 'mol/view');
    await rm(join(site, 'molstar-view.light.global.js'));
    expect(await main(['runtime', site, '--molstar', join(folder, 'mol/view')], io)).toBe(2);
    expect(await read('site/LICENSE')).toBe('mine');
    await main(['data', join(site, 'data'), join(site, 'my.cif'), '--layout', 'modules'], io);
    expect(await read('site/data/my.cif')).toBe('mine');
    await put({ '.env': 'KEY' }, 'site');
    for (let i = 0; i < 2; i++) expect(await main(['zip', site, '-o', join(site, 's.zip')], io)).toBe(0);
    const zipped = (await readFile(join(site, 's.zip'))).toString('latin1');
    expect(zipped).toContain('my.cif');
    expect(zipped).not.toMatch(/\.env|s\.zip/);
  });

  it('a licence cannot end the comment it is in', async () => {
    await put({
      'index.html': Page,
      'main.ts': `import { a } from 'pkg'; document.title = a;`,
      'node_modules/pkg/package.json': '{"name":"pkg","version":"1.0.0","main":"i.js"}',
      'node_modules/pkg/i.js': `exports.a = 1`,
      'node_modules/pkg/LICENSE': 'a ---><img src=x>',
    });
    await packIt({ out: join(folder, 'one.html') });
    const html = await read('one.html');
    expect(html.slice(html.lastIndexOf('<img') - 20, html.lastIndexOf('<img'))).not.toContain('-->');
  });
});

it('finds the data that code names, and not what only looks like it', async () => {
  const code = `structure("1tup"); structure({ entry: 'AF-P04637-F1' }); { ids: ['1cbs', '4hhb'] }; structure(name);
    a('https://x.org/paper'); a('https://x.org/{id}.cif'); a('https://x.org/a.bcif.gz'); fetch('./a.json'); fetch('./gone.json'); \`\${x}.json\``;
  const found = await findData(code, async (p) => p === './a.json');
  expect(found).toEqual({
    entries: ['1tup', 'AF-P04637-F1', '1cbs', '4hhb'],
    addresses: ['https://x.org/a.bcif.gz'],
    files: ['./a.json'],
    perhaps: [],
    guessed: [],
    outside: [],
  });
});

it('finds an entry in a build’s code by its form, but for what Mol* itself names', async () => {
  const code = 'x=e=>q(`1tup`,n);y="30px";z="1cbs";w="1234";fetch("https://x.org/own.cif")';
  const found = await findData(code, async () => false, '', new Set(['1cbs', 'https://x.org/own.cif']));
  expect(found).toMatchObject({ entries: [], guessed: ['1tup'], addresses: [] });
});

it('an entry is found where a build that leaves Mol* outside calls `structure` by another name', async () => {
  // (as Vite writes it)
  const code =
    'import{mount as e,show as t,structure as n}from"https://cdn.org/molstar-view.js";var r=()=>n(`1tup`,t(`cartoon`)),s=x.n(`1cbs`),u=fn(`2dn1`),w=n(`30px`),v=t(`1abc`);';
  expect(await findData(code, async () => false)).toMatchObject({ entries: [], guessed: ['1tup'] });
});

it('knows the ready-made file on any host', () => {
  expect(molstarAddress('https://cdn.jsdelivr.net/npm/molstar@6.0.0/build/view/molstar-view.js')).toEqual({
    version: '6.0.0',
    file: 'molstar-view.js',
  });
  expect(molstarAddress('https://unpkg.com/molstar')).toEqual({ file: 'molstar-view.global.js' });
  expect(molstarAddress('https://x.org/molstar-tools.js')).toBeUndefined();
});

describe('the command', () => {
  const run = async (...argv: string[]) => {
    let out = '';
    let err = '';
    const code = await main(argv, { out: (t) => (out += t), err: (t) => (err += t) });
    return { code, out, err };
  };

  it('a wrong line says what is right', async () => {
    expect(await run()).toMatchObject({ code: 2, err: expect.stringContaining('molstar-app pack') });
    expect(await run('--help')).toMatchObject({ code: 0, out: expect.stringContaining('Exit codes') });
    expect((await run('pakc', 'x')).err).toContain('pack, check');
    expect((await run('pack', 'x')).err).toContain('-o <out>');
    expect((await run('check', 'x', '--layout', 'file')).err).toContain('It takes --from');
    expect(await run('pack', join(folder, 'none'), '-o', join(folder, 'o'))).toMatchObject({ code: 2 });
  });

  it('the parts of `pack`, in a layout of the agent’s own', async () => {
    const at = (p: string) => join(folder, p);
    await put({ 'my.cif': 'data_my', 'more.csv': 'a,b' }, 'site');
    const runtime = await run('runtime', at('site/vendor'), '--molstar', at('mol/view'));
    expect(runtime.out).toContain('<script src="vendor/molstar-view.light.global.js"></script>');
    expect((await run('data', at('site/d'), at('site/my.cif'))).out).toContain('<script src="d/files.js"></script>');
    await run('data', at('site/d'), at('site/more.csv'));
    expect(await read('site/d/files.js')).toMatch(/\.\/my\.cif[\s\S]*\.\/more\.csv/);
    await writeFile(
      at('site/index.html'),
      '<script src="d/files.js"></script><script src="https://x.org/a.js"></script>',
    );
    const inline = await run('inline', at('site/index.html'), '-o', at('one.html'), '--json');
    expect(inline.code).toBe(1);
    expect(JSON.parse(inline.out).left).toEqual([{ address: 'https://x.org/a.js', why: 'outside' }]);
    expect((await run('zip', at('site'), '-o', at('site.zip'))).code).toBe(0);
  });
});

describe('a story', () => {
  const node = (url: string) => ({ kind: 'download', params: { url } });
  const Story = JSON.stringify({
    kind: 'multiple',
    metadata: { version: '1', timestamp: '2026-01-01T00:00:00Z', title: 'S' },
    snapshots: [
      {
        metadata: { key: 'one', description: '![a](pictures/a.png)' },
        root: { kind: 'root', children: [node('one.cif')] },
      },
      { metadata: { description: '' }, root: { kind: 'root', children: [node('./one.cif')] } },
    ],
  });
  const Tag =
    '<script type="module" src="https://cdn.jsdelivr.net/npm/@molstar/mvs-stories@6.0.0/build/mvs-story.js"></script>';
  const StoryApp = {
    'index.html': `<!DOCTYPE html><head>${Tag}</head><mvs-story src="data/s.mvsj"><a href="data/s.mvsj">Open</a></mvs-story>`,
    'data/s.mvsj': Story,
    'data/one.cif': 'data_one',
    'data/pictures/a.png': 'a',
  };

  it('its element, its document and all that names, in both layouts', async () => {
    await put(StoryApp);
    const report = await packIt();
    expect(report).toMatchObject({ molstar: 'none', story: true, left: [] });
    expect(report.data.map((d) => [d.name, d.from])).toEqual([
      ['./data/one.cif', 'step "one" of ./data/s.mvsj'],
      ['./data/pictures/a.png', 'the text of step "one" of ./data/s.mvsj'],
      ['./data/s.mvsj', 'data/s.mvsj'],
    ]);
    const { said, srcs } = await open();
    expect(srcs).toEqual([expect.stringMatching(/files\.js$/), 'mvs-story/mvs-story.light.global.js']);
    expect(said).toEqual(['mvs-story']);

    await packIt({ out: join(folder, 'site'), layout: 'modules' });
    expect(await read('site/index.html')).toContain('<script type="module" src="mvs-story/mvs-story.js"></script>');
    expect(await read('site/mvs-story/chunks/s.js')).toContain('const s');
    expect(await read('site/data/one.cif')).toBe('data_one');
  });

  it('its element by an import, beside the scripts of the page; two copies are told', async () => {
    await put({
      ...StoryApp,
      'index.html':
        '<!DOCTYPE html><mvs-story src="data/s.mvsj"></mvs-story><script type="module" src="main.js"></script>',
    });
    await put({ 'main.js': "import '@molstar/mvs-stories'; import { mount } from 'molstar'; mount(1);" });
    const report = await packIt();
    expect(report.notes.join()).toContain('Two copies of Mol*');
    const { said } = await open();
    expect(said).toEqual(['mvs-story', [1]]);
  });

  it('every file that is missing is told at once, with where it is named', async () => {
    await put({ ...StoryApp });
    await rm(join(folder, 'app/data/one.cif'));
    await rm(join(folder, 'app/data/pictures/a.png'));
    await expect(packIt()).rejects.toThrow(
      /one\.cif, named by step "one" of \.\/data\/s\.mvsj, is not there\n.*a\.png, named by the text of step "one"/,
    );
    await expect(readdir(join(folder, 'out'))).rejects.toThrow();
  });

  it('an archive: what is in it is its own', async () => {
    const { MVSData } = await import('@molstar/mvs-builder');
    const data = JSON.parse(Story);
    const bytes = await MVSData.toMVSX(data, { assets: { 'one.cif': 'x', './one.cif': 'x' } });
    await put({ ...StoryApp, 'index.html': StoryApp['index.html'].replaceAll('.mvsj', '.mvsx') });
    await writeFile(join(folder, 'app/data/s.mvsx'), bytes);
    const { data: packed } = await packIt();
    expect(packed.map((d) => d.name)).toEqual(['./data/pictures/a.png', './data/s.mvsx']);
  });

  it('the step data follows a document too', async () => {
    await put(StoryApp);
    const said: string[] = [];
    const io = { out: (t: string) => said.push(t), err: (t: string) => said.push(t) };
    expect(await main(['data', join(folder, 'app/packed'), join(folder, 'app/data/s.mvsj')], io)).toBe(0);
    expect(said.join()).toContain('./data/pictures/a.png');
    await rm(join(folder, 'app/data/one.cif'));
    expect(await main(['data', join(folder, 'app/other'), join(folder, 'app/data/s.mvsj')], io)).toBe(4);
    expect(said.join()).toContain('./data/one.cif, named by step');
  });

  it('alone: it gets a page, with the files beside it; a document that is wrong is told', async () => {
    await put(StoryApp);
    const report = await packIt({ app: join(folder, 'app/data/s.mvsj') });
    expect(report.data.map((d) => d.name)).toEqual(['./one.cif', './pictures/a.png', './s.mvsj']);
    expect(await read('out/index.html')).toMatch(/<title>S<\/title>[^]*<mvs-story src="s.mvsj">/);
    expect(await read('out/source/one.cif')).toBe('data_one');

    await put({ 'data/s.mvsj': Story.replaceAll('"download"', '"downlode"') });
    const { notes } = await packIt({ app: join(folder, 'app/data/s.mvsj') });
    expect(notes.join()).toContain('Unknown node kind "downlode"');
  });
});

describe('new', () => {
  const run = async (...line: string[]) => {
    const said: string[] = [];
    const io = { out: (t: string) => said.push(t), err: (t: string) => said.push(t) };
    return { code: await main(line, io), said: said.join('') };
  };

  it('each template is packed as it is, whole, with a note for who goes on from it', async () => {
    const names = ['color', 'createMount', 'distance', 'focus', 'label', 'MolViewSpec', 'Parts', 'show', 'structure'];
    await put({ 'molstar-view.js': `export{${names.map((n) => `a as ${n}`).join()}}from"./chunks/x.js";` }, 'mol/view');
    for (const template of ['app', 'story'] as const) {
      const at = join(folder, template);
      expect((await run('new', at, '--template', template)).code).toBe(0);
      const fetched = globalThis.fetch;
      globalThis.fetch = async () => new Response('data_1STP');
      try {
        const report = await packIt({ app: at, out: join(folder, `${template}-out`) });
        expect(report).toMatchObject({ left: [], story: template === 'story' });
        expect(report.data.map((d) => d.name).join()).toContain(template === 'app' ? '1hew.bcif' : '1stp.bcif');
      } finally {
        globalThis.fetch = fetched;
      }
      expect(await read(`${template}-out/HOW-TO-CHANGE.md`)).toContain('pack source -o ../changed ');
    }
  });

  it('a session saved from the viewer: a story where it has steps, else a page around its scene', async () => {
    const url = 'https://files.example.org/1.cif';
    const session = (steps: object[]) =>
      JSON.stringify({
        kind: 'session',
        params: { version: '1.0.0', title: 'A <scene>' },
        children: [
          { kind: 'data', children: [{ kind: 'download', id: 'd', params: { url } }] },
          { kind: 'snapshots', children: steps.map((params, i) => ({ kind: 'step', id: `s${i}`, params })) },
        ],
      });
    const description = '![a](https://files.example.org/a.png)';
    await put({ 'one.molsj': session([]), 'told.molsj': session([{ title: 'One', description }]) });
    const names = ['createMount', 'SavedSession'].map((n) => `a as ${n}`).join();
    await put({ 'molstar-view.js': `export{${names}}from"./chunks/x.js";` }, 'mol/view');
    const fetched = globalThis.fetch;
    globalThis.fetch = async () => new Response('data_1');
    try {
      for (const [name, addresses] of [
        ['one', ['./one.molsj', url]],
        ['told', ['./told.molsj', url, 'https://files.example.org/a.png']],
      ] as const) {
        const report = await packIt({ app: join(folder, `app/${name}.molsj`), out: join(folder, name) });
        expect(report).toMatchObject({ left: [], story: name === 'told' });
        expect(report.data.map((d) => d.name)).toEqual(addresses);
        expect(await read(`${name}/index.html`)).toContain('<h1>A &lt;scene&gt;</h1>');
      }
    } finally {
      globalThis.fetch = fetched;
    }
    expect(await readdir(join(folder, 'one/source'))).toContain('app.js');
  });

  it('writes in a new folder only, and says what it cannot do', async () => {
    await put(App);
    expect(await run('new', join(folder, 'app'))).toMatchObject({
      code: 2,
      said: expect.stringContaining('nothing is written'),
    });
    expect(await read('app/index.html')).toBe(Page);
    await put({ 's.molsx': 'x' });
    expect((await run('new', join(folder, 'b'), '--scene', join(folder, 'app/s.molsx'))).said).toContain(
      'is no session of the viewer',
    );
    expect((await run('new', join(folder, 'b'), '--scene', join(folder, 'app/index.html'))).said).toContain('.molsx');
    expect((await run('new', join(folder, 'b'), '--template', 'c')).code).toBe(2);
  });

  it('no note without the source, nor over a file of the app of that name', async () => {
    await put({ ...App, 'HOW-TO-CHANGE.md': 'mine' });
    await packIt({ source: false });
    expect(await readdir(join(folder, 'out'))).not.toContain('source');
    await packIt({ out: join(folder, 'two') });
    expect(await read('two/source/HOW-TO-CHANGE.md')).toBe('mine');
  });
});

describe('the words of the command', () => {
  it('a step has a help of its own', () => {
    expect(helpOf('new')).toContain('--scene');
    expect(helpOf('new')).not.toContain('--layout');
    expect(helpOf('check')).toContain('--press');
    expect(helpOf('zip')).toContain('a .zip of it');
    expect(helpOf(undefined)).toContain('Steps:');
  });

  it('what a press did is told, and what there is to press when nothing was', () => {
    const opened: Opened = {
      from: 'disk',
      ok: true,
      shows: ['structure: 1CRN'],
      drawn: [true],
      controls: ["Step's view", 'Sticks'],
      pressed: [],
      asked: [],
      missing: [],
      errors: [],
    };
    const words = (o: Partial<Opened>) => checkWords({ ok: true, opened: [{ ...opened, ...o }], notes: [], next: [] });
    expect(words({})).toContain(`--press 'Step'\\''s view' --press 'Sticks'`);
    const press = { control: 'Sticks', now: [], gone: [], looksChanged: false };
    expect(words({ pressed: [{ ...press, now: ['representation: Line'] }] })).toContain('+ representation: Line');
    expect(words({ pressed: [press] })).toContain('NOTHING CHANGED');
    expect(words({ pressed: [{ ...press, problem: 'there is none' }] })).toContain(
      "there are: 'Step's view', 'Sticks'",
    );
  });

  it('what a press only hid, or showed again, is not told as gone or new', () => {
    const [seen, hid] = ['component: Water', 'component: Water (hidden)'];
    expect(changesOf({ now: [hid], gone: [seen] })).toEqual(['hidden: component: Water']);
    expect(changesOf({ now: [seen, 'a'], gone: [hid, 'b'] })).toEqual(['shown again: component: Water', '+ a', '- b']);
  });

  it('an error says where it was', () => {
    const at = (d: string) => whatAndWhere(d, (url) => url.split('/').at(-1)!);
    expect(at('TypeError: x\n    at f (file:///a/app.js:3:14)\n    at file:///a/b.js:1:1')).toBe(
      'TypeError: x (app.js, line 3, column 14)',
    );
    expect(at('Uncaught')).toBe('Uncaught');
  });

  it('lines are compared as often as they are there', () => {
    expect(linesOnlyIn('a\nb\n  b', 'b')).toEqual(['a', 'b']);
    expect(linesOnlyIn('b\nb', 'b')).toEqual(['b']);
  });
});
