/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { chimerax, pymol, type Script, vmd } from '../struct/scripts.js';
import { ScriptPage } from './page.js';

// A script as a page's scene (_spec §12): the whole text, and what an update of it keeps.

const pages: ScriptPage[] = [];
afterEach(async () => {
  for (const p of pages.splice(0)) await p.close();
  vi.unstubAllGlobals();
});
function page(options?: ConstructorParameters<typeof ScriptPage>[0]) {
  const p = new ScriptPage(options);
  pages.push(p);
  return p;
}
const alone = async (script: Script) => {
  const p = page();
  await p.shown(script);
  return p.picture;
};
const lines = (...l: string[]) => l.join('\n');

describe('a script is a value', () => {
  it('that changes no more, and says what it cannot be', () => {
    const s = pymol('fetch 1cbs', { files: [{ name: 'a.pml', data: 'as cartoon' }] });
    expect(s).toMatchObject({ language: 'pymol', text: 'fetch 1cbs' });
    expect(Object.isFrozen(s)).toBe(true);
    expect(() => pymol(1 as never)).toThrow(/the text is PyMOL's commands/);
    expect(() => vmd('', { file: [] } as never)).toThrow(/no option "file"/);
  });
});

describe('the whole text', () => {
  it.each([
    ['pymol', pymol('fetch 1cbs\nas cartoon\ncolor red, resn REA')],
    ['vmd', vmd('mol new 1cbs\nset who resname\nmol modselect 0 top "$who REA"')],
    ['chimerax', chimerax('open 1cbs; color ligand red; show ligand')],
  ])('%s: shown, no step of the history', async (_, script) => {
    const p = page();
    expect(await p.show(script)).toEqual({ ok: true, issues: [] });
    expect(p.structures).toHaveLength(1);
    expect(p.steps).toEqual([]);
  });

  it('that has errors shows nothing of it, each with its line', async () => {
    const p = page();
    const r = await p.show(pymol('fetch 1cbs\nshw sticks\n\ncolor nocolor'));
    expect(r.ok).toBe(false);
    expect(r.issues.map((i) => i.message)).toEqual([
      expect.stringMatching(/^line 2: .*shw/),
      expect.stringMatching(/^line 4: .*nocolor/),
    ]);
    expect(r.issues[0].hint).toBeTruthy();
    expect(p.reads).toEqual([]);
    expect((await p.show(pymol(' \n'))).issues[0].message).toMatch(/no commands/);
  });

  it('with its files, and words of the page', async () => {
    const p = page();
    await p.shown(
      pymol('fetch 1cbs\n@style.pml\ncolor red, pocket', {
        files: [{ name: 'style.pml', data: 'as sticks' }],
        words: [{ name: 'pocket', about: 'Around the ligand', select: 'byres (resn REA around 5)' }],
      }),
    );
    expect(p.picture.join()).toMatch(/ball-and-stick/);
  });

  it('an ignored nicety is a hint', async () => {
    const r = await page().shown(pymol('fetch 1cbs, state=1\nas cartoon'));
    expect(r.issues.every((i) => i.isHint)).toBe(true);
  });
});

describe('an update', () => {
  const First = ['fetch 1cbs', 'as cartoon', 'color red, resi 20-30'];

  it('with the same text changes nothing; spaces and comments are none of it', async () => {
    const p = page();
    await p.shown(pymol(lines(...First)));
    const tree = () => [...p.plugin.host.engine.state.data.cells.values()].map((c) => c.transform.version);
    const before = tree();
    await p.shown(pymol(lines('# mine', ...First, '')));
    expect(tree()).toEqual(before);
  });

  it('with more lines runs those, on what the person changed', async () => {
    const p = page();
    await p.shown(pymol(lines(...First)));
    const { reads } = p;
    const count = reads.length;
    await p.person('representation.color', { target: 'ligand', color: 'lime' });
    const r = await p.shown(pymol(lines(...First, 'show sticks, resn REA')));
    expect(r.issues).toEqual([]);
    expect(reads).toHaveLength(count);
    expect(p.picture.join()).toMatch(/65280.*/);
    expect(p.picture.join()).toMatch(/ball-and-stick/);
  });

  it('after the last load goes back there: nothing read again, and says what a person loses', async () => {
    const p = page();
    await p.shown(pymol(lines(...First, 'select site, resn REA')));
    const data = p.plugin.models.scene.structureData(p.structures[0].id);
    const count = p.reads.length;
    await p.shown(pymol(lines('fetch 1cbs', 'as cartoon', 'color blue, resi 5')));
    expect(p.reads).toHaveLength(count);
    expect(p.plugin.models.scene.structureData(p.structures[0].id)).toBe(data);
    expect(p.picture).toEqual(await alone(pymol(lines('fetch 1cbs', 'as cartoon', 'color blue, resi 5'))));
    await p.person('representation.color', { target: 'ligand', color: 'lime' });
    const r = await p.shown(pymol(lines('fetch 1cbs', 'as sticks')));
    expect(r.issues).toEqual([
      {
        code: 'command-language.changes-lost',
        message: expect.stringMatching(/^Line 2 changed/),
        hint: "Append lines, or use parts, to keep the reader's changes",
        isHint: true,
      },
    ]);
    // said once
    expect((await p.shown(pymol(lines('fetch 1cbs', 'as spheres')))).issues).toEqual([]);
  });

  it('of what it loads, or of the language, is another scene', async () => {
    const p = page();
    await p.shown(pymol(lines('bg_color black', ...First)));
    await p.shown(pymol(lines('fetch 2ocj', 'as cartoon')));
    expect(p.structures).toHaveLength(1);
    expect(p.picture).toEqual(await alone(pymol(lines('fetch 2ocj', 'as cartoon'))));
    await p.shown(chimerax('open 1cbs'));
    expect(p.picture).toEqual(await alone(chimerax('open 1cbs')));
  });

  it('that fails leaves the picture there was, and the next goes on from it', async () => {
    const p = page();
    await p.shown(pymol(lines(...First)));
    const before = p.picture;
    const count = p.reads.length;
    for (const bad of ['color red, chain Z', 'shw'])
      for (const text of [
        [...First, bad],
        ['fetch 1cbs', bad],
        ['fetch 1cbs', 'fetch 2ocj', bad],
      ]) {
        const r = await p.show(pymol(lines(...text)));
        expect(r.ok).toBe(false);
        expect(r.issues[0].message).toMatch(new RegExp(`^line ${text.length}: `));
        expect(p.picture).toEqual(before);
      }
    p.reads.length = count;
    await p.shown(pymol(lines('fetch 1cbs', 'as sticks')));
    expect(p.reads).toHaveLength(count);
    expect(p.picture).toEqual(await alone(pymol(lines('fetch 1cbs', 'as sticks'))));
  });

  it('that a newer one passes is overtaken', async () => {
    const p = page();
    await p.shown(pymol('fetch 1cbs'));
    const [a, b] = await Promise.all([p.show(pymol('fetch 2ocj')), p.show(pymol(lines('fetch 1cbs', 'as sticks')))]);
    expect(a.overtaken).toBe(true);
    expect(b).toEqual({ ok: true, issues: [] });
    expect(p.picture).toEqual(await alone(pymol(lines('fetch 1cbs', 'as sticks'))));
  });

  it('that does not read leaves the one under way alone', async () => {
    const p = page();
    await p.shown(pymol('fetch 1cbs'));
    const [a, b] = await Promise.all([p.show(pymol('fetch 2ocj')), p.show(pymol('fetch 2ocj\nshw'))]);
    expect(a).toEqual({ ok: true, issues: [] });
    expect(b.ok).toBe(false);
    expect(p.picture).toEqual(await alone(pymol('fetch 2ocj')));
  });

  it('on what a person closed starts anew where it cannot go on', async () => {
    const p = page();
    await p.shown(pymol(lines(...First)));
    await p.person('structure.remove', { structure: p.structures[0].id });
    const r = await p.shown(pymol(lines(...First, 'show sticks, resn REA')));
    expect(p.picture).toEqual(await alone(pymol(lines(...First, 'show sticks, resn REA'))));
    expect(r.issues[0]?.code).toBe('command-language.changes-lost');
  });

  it("VMD's variables are the scene's, as they are at each line", async () => {
    const text = ['mol new 1cbs', 'set who "resname REA"', 'mol modselect 0 top $who', 'set who "resid 5"'];
    const p = page();
    await p.shown(vmd(lines(...text)));
    const more = [...text, 'mol addrep top', 'mol modselect 1 top $who'];
    await p.shown(vmd(lines(...more)));
    expect(p.picture).toEqual(await alone(vmd(lines(...more))));
    const other = ['mol new 1cbs', 'mol modselect 0 top $who'];
    expect((await p.show(vmd(lines(...other)))).issues[0].message).toMatch(/^line 2: .*who/);
  });

  it('keeps the camera a person turned, unless the text says another view', async () => {
    const p = page();
    const text = [...First, 'zoom resn REA'];
    await p.shown(pymol(lines(...text)));
    const camera = () => p.plugin.models.camera.view().value.position;
    const zoomed = camera();
    await p.person('camera.frame', { target: 'resn REA' });
    expect(camera().map(Math.round)).toEqual(zoomed.map(Math.round));
    const mine = { position: [50, 60, 70] };
    await p.person('camera.set', { camera: mine });
    await p.shown(pymol(lines(...First, 'color blue, resi 5', 'zoom resn REA')));
    expect(camera()).toEqual(mine.position);
    // the whole anew too
    await p.shown(pymol(lines('bg_color black', ...text)));
    expect(camera()).toEqual(mine.position);
    await p.shown(pymol(lines('bg_color black', ...First, 'set orthoscopic, 1')));
    const projection = () => JSON.stringify(p.plugin.models.canvas.committedLook().value);
    expect(projection()).toContain('orthographic');
    await p.shown(pymol(lines(...First)));
    expect(projection()).not.toContain('orthographic');
    await p.shown(pymol(lines('bg_color black', ...First, 'zoom resi 5')));
    expect(camera()).not.toEqual(mine.position);
  });
});

describe('undo', () => {
  const First = ['fetch 1cbs', 'as cartoon'];
  const text = pymol(lines(...First, 'show sticks, resn REA', 'color red, resi 5'));

  it('takes back what a person did, not what the page said since; a redo has it again', async () => {
    const p = page();
    await p.shown(pymol(lines(...First)));
    await p.person('representation.color', { target: 'ligand', color: 'lime' });
    await p.shown(text);
    const both = p.picture;
    expect(p.steps).toHaveLength(1);
    await p.person('history.undo');
    await p.shown(text, { restored: true });
    expect(p.picture).toEqual(await alone(text));
    await p.person('history.redo');
    await p.shown(text, { restored: true });
    expect(p.picture).toEqual(both);
    // what came again is a person's still
    expect((await p.shown(pymol(lines('fetch 1cbs', 'as sticks')))).issues[0]?.code).toBe(
      'command-language.changes-lost',
    );
  });
});
