/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { chimerax, pymol, run, type Script, vmd } from '../struct/scripts.js';
import { ScriptPage } from './page.js';

// What a page's script says when it cannot (_spec §12, Refusals): only what a page can do about it.

const closes: (() => Promise<void>)[] = [];
afterEach(async () => {
  vi.unstubAllGlobals();
  for (const close of closes.splice(0)) await close();
});
/** A page at an address; `isStrict`: its reads judged as a real page's. */
async function at(baseURI: string, isStrict = false) {
  const p = new ScriptPage({ isStrict });
  closes.push(() => p.close());
  await p.show(pymol('as cartoon'));
  p.reads.length = 0;
  vi.stubGlobal('document', { baseURI });
  return p;
}
const Lab = 'https://lab.example/paper/index.html';
const issueOf = async (p: ScriptPage, script: Script) => (await p.show(script)).issues[0];

describe('a file', () => {
  it.each([
    ['load file:///Users/a/model.pdb', pymol],
    ['load C:\\data\\model.pdb', pymol],
    ['load /Users/a/model.pdb', pymol],
    ['open /home/a/model.pdb', chimerax],
    ['mol new /Volumes/lab/model.pdb', vmd],
    ['mol new ~/model.pdb', vmd],
    ['open file:///Users/a/model.pdb', chimerax],
    ['open ~/model.pdb', chimerax],
    ['load FILE:///model.pdb', pymol],
    ['load File:///Users/a/model.pdb', pymol],
    ['open FILE:///model.pdb', chimerax],
    ['open C:\\data\\model.pdb', chimerax],
    ['mol new {C:\\data\\model.pdb}', vmd],
    ['mol new C:/data/model.pdb', vmd],
    ['mol new c:model.pdb', vmd],
    ['load //Users/a/model.pdb', pymol],
  ])('of the reader’s disk is asked for: %s', async (text, language) => {
    const p = await at(Lab);
    const { message, hint } = await issueOf(p, language(text));
    expect(message).toMatch(/^line 1: A page cannot read your disk: '.*model\.pdb'$/);
    expect(hint).toBe("Give it with the text: { files: [{ name: 'model.pdb', data }] }.");
    expect(p.reads).toEqual([]);
  });

  it('of a drive, whose backslashes Tcl takes, is asked for too, and read once it is given', async () => {
    const p = await at(Lab);
    const text = 'mol new C:\\d\\m.pdb';
    const { message, hint } = await issueOf(p, vmd(text));
    expect(message).toBe("line 1: A page cannot read your disk: 'C:dm.pdb'");
    expect(hint).toContain("name: 'dm.pdb'");
    expect(p.reads).toEqual([]);
    const files = [
      { name: 'dm.pdb', data: 'ATOM      1  CA  ALA A   1      11.104   6.134  -6.504  1.00  0.00           C' },
    ];
    expect((await p.show(vmd(text, { files }))).ok).toBe(true);
  });

  it.each(['media', 'mnt', 'tmp', 'data'])(
    'of a folder a site may have as well as a disk is asked of the site: /%s/',
    async (folder) => {
      const p = await at(Lab);
      expect((await p.show(pymol(`load /${folder}/model.cif`))).issues).toEqual([]);
      const { message, hint } = await issueOf(p, pymol(`load /${folder}/missing.pdb`));
      expect(message).toContain(`https://lab.example/${folder}/missing.pdb`);
      expect(hint).toBe(
        "A page can't read a file from its reader's disk: put it beside the page, or give it with the text: { files: [{ name: 'missing.pdb', data }] }",
      );
      expect(p.reads).toContain(`https://lab.example/${folder}/missing.pdb`);
    },
  );

  it('of such a folder names Open files and a drop where a viewer is there to have them', async () => {
    const p = await at(Lab);
    const registered = p.plugin.commands.registered.bind(p.plugin.commands);
    vi.spyOn(p.plugin.commands, 'registered').mockImplementation(((id: string) =>
      id === 'view.show-tabs' ? {} : registered(id as never)) as never);
    const { hint } = await issueOf(p, pymol('load /media/missing.pdb'));
    expect(hint).toMatch(/^Put it there, .* A file on your own disk is opened by Open files or a drop$/);
  });

  it('that is not beside the page names the address it was looked for at, asked once', async () => {
    const p = await at(Lab);
    for (const say of [(s: Script) => p.show(s), (s: Script) => run(p.view, s)]) {
      p.reads.length = 0;
      const [{ message, hint }] = (await say(pymol('load data/missing.pdb'))).issues;
      expect(message).toMatch(/^line 1: https:\/\/lab\.example\/paper\/data\/missing\.pdb: .*404/);
      expect(hint).toBe("Put it there, or give it with the text: { files: [{ name: 'missing.pdb', data }] }");
      expect(p.reads).toEqual(['https://lab.example/paper/data/missing.pdb']);
    }
  });

  it.each(['about:blank', 'about:srcdoc', 'blob:https://lab.example/1'])(
    'of a page with no folder: %s',
    async (url) => {
      const p = await at(url);
      expect((await issueOf(p, pymol('load model.pdb'))).hint).toMatch(
        /^Give it with the text: .* This page \((about|blob):\) has no folder to read one from\.$/,
      );
      expect((await issueOf(p, pymol('@style.pml'))).hint).toMatch(/files: \[\{ name: 'style\.pml', data \}\]/);
    },
  );

  it('outside what a file may read says how the page says that it wrote the text', async () => {
    const p = await at('http://localhost:8080/paper/index.html', true);
    const script = pymol('load ../data/model.cif');
    const { message, hint } = await issueOf(p, script);
    expect(message).toMatch(/^line 1: http:\/\/localhost:8080\/data\/model\.cif: /);
    expect(message).not.toMatch(/config\.security/);
    expect(hint).toMatch(/^This one is on the page's server, but outside.*\{ readAs: 'host' \}$/);
    expect(p.reads).toEqual([]);
    expect((await p.show(script, { readAs: 'host' })).issues).toEqual([]);
  });
});

describe('a hint', () => {
  it.each([
    ['isomesh a', pymol],
    ['set label_size, 3', pymol],
    ['save x.pse', pymol],
    ['scene new', pymol],
    ['distance d, resi 5, resi 6, mode=2', pymol],
    ['volume #1', chimerax],
    ['coordset #1', chimerax],
  ])('names no panel or menu, which a page has not: %s', async (text, language) => {
    const p = await at(Lab);
    const { message, hint } = await issueOf(p, language(text));
    expect(message).toMatch(/^line 1: \S.*[^:;]$/);
    expect(`${message} ${hint}`).not.toMatch(/panel|menu/i);
  });

  it('of a word written nearly right is that word alone', async () => {
    const p = await at(Lab);
    expect((await issueOf(p, pymol('colr red'))).hint).toBe('Did you mean color?');
    expect((await issueOf(p, pymol('color rd'))).hint).toMatch(/\bred\b/);
    expect((await issueOf(p, pymol('frobnicate red'))).hint).toMatch(/addWords/);
  });

  it('of an entry that is not there names no server a text cannot ask', async () => {
    const p = await at(Lab);
    const { message, hint = '' } = await issueOf(p, pymol('fetch 9zzz'));
    expect(message).toMatch(/9ZZZ/i);
    expect(message + hint).not.toMatch(/provider|source:/);
    expect(message).toMatch(/9ZZZ is not at PDBe, or there is no such entry$/);
  });
});

it('a run on a view disposed says so', async () => {
  const p = await at(Lab);
  vi.unstubAllGlobals();
  await p.plugin.dispose();
  const r = await run(p.view, pymol('as sticks'));
  expect(r.issues).toEqual([{ code: 'struct.mount.disposed', message: 'The view was disposed before this ran' }]);
});
