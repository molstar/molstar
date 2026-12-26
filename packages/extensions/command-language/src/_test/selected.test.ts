/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import type { StructRunById } from '@molstar/struct-plugin';
import { chimerax, pymol, run, type Script, vmd } from '../struct/scripts.js';
import { ScriptPage } from './page.js';

// What a page's script leaves selected, which is drawn over the colors (_spec §12): what it selects, not what it names.

const pages: ScriptPage[] = [];
afterEach(async () => {
  for (const p of pages.splice(0)) await p.close();
  vi.unstubAllGlobals();
});
async function page(script: Script) {
  const p = new ScriptPage();
  pages.push(p);
  await p.shown(script);
  return p;
}
const atomsOf = (p: ScriptPage) => p.plugin.models.selection.summary.value.count.atoms;
const namesOf = (p: ScriptPage) => p.plugin.models.selection.named.value.map((n) => n.name);

describe('PyMOL', () => {
  it('a named selection only names', async () => {
    const p = await page(pymol('fetch 1cbs\nselect pocket, resn REA\ncolor marine, pocket'));
    expect(namesOf(p)).toEqual(['pocket']);
    expect(atomsOf(p)).toBe(0);
  });

  it.each(['select resn REA', 'select sele, resn REA', 'select lig, resn REA\nenable lig'])(
    'one with no name is drawn, till deselect: %s',
    async (text) => {
      const p = await page(pymol(`fetch 1cbs\n${text}`));
      expect(atomsOf(p)).toBe(22);
      await p.shown(pymol(`fetch 1cbs\n${text}\ndeselect`));
      expect(atomsOf(p)).toBe(0);
    },
  );

  it('a name leaves what is drawn, and deselect the name', async () => {
    const p = await page(pymol('fetch 1cbs\nselect resn REA\nselect site, resi 5'));
    expect(atomsOf(p)).toBe(22);
    await p.shown(pymol('fetch 1cbs\nselect resn REA\nselect site, resi 5\ndeselect\nshow sticks, site'));
    expect([atomsOf(p), namesOf(p)]).toEqual([0, ['sele', 'site']]);
  });

  it('a name given anew takes along what was enabled under it, and nothing else', async () => {
    const enabled = 'select a1, resn REA\nenable a1';
    const site = atomsOf(await page(pymol('fetch 1cbs\nselect sele, resi 5')));
    const p = await page(pymol(`fetch 1cbs\n${enabled}`));
    for (const [more, atoms] of [
      ['select a1, resi 5', site],
      ['select a1, resi 5\nselect a1, resn REA', 22],
      ['select b1, resi 5', 22],
      ['deselect\nselect a1, resi 5', 0],
      ['select a1, resi 5, enable=0', 0],
      ['select resi 5\nselect a1, resn REA', site],
      ['delete a1\nselect a1, resi 5', 0],
    ] as const) {
      const text = pymol(`fetch 1cbs\n${enabled}\n${more}`);
      await p.shown(text);
      expect(atomsOf(p), more).toBe(atoms);
      expect(atomsOf(await page(text)), `${more}, fresh`).toBe(atoms);
    }
    // what a person selected since is theirs
    await p.shown(pymol(`fetch 1cbs\n${enabled}`));
    await p.person('selection.set', { target: 'polymer', op: 'set' });
    const theirs = atomsOf(p);
    expect((await run(p.view, pymol('select a1, resi 5'))).issues).toEqual([]);
    expect(atomsOf(p)).toBe(theirs);
  });

  it('what is enabled before the last load stays with a change after it', async () => {
    for (const select of ['select resn REA', 'select a1, resn REA\nenable a1']) {
      const text = (...more: string[]) => pymol([`fetch 1cbs\n${select}\nfetch 2ocj`, ...more].join('\n'));
      const p = await page(text('color red'));
      await p.shown(text('color blue'));
      expect(atomsOf(p)).toBe(22);
      // what a person selected is gone with what they changed
      await p.person('selection.set', { target: 'polymer', op: 'set' });
      await p.shown(text('color green'));
      expect(atomsOf(p)).toBe(22);
      const more = text('select a1, resi 5');
      await p.shown(more);
      expect(atomsOf(p)).toBe(atomsOf(await page(more)));
      await p.shown(text('deselect'));
      expect(atomsOf(p)).toBe(0);
    }
  });

  it('the same in run(view, …); a script of the viewer selects it, as PyMOL', async () => {
    const p = await page(pymol('fetch 1cbs'));
    const text = 'select lig, resn REA';
    expect((await run(p.view, pymol(text))).issues).toEqual([]);
    expect([atomsOf(p), namesOf(p)]).toEqual([0, ['lig']]);
    const inViewer = p.plugin.commands.run as unknown as StructRunById;
    expect((await inViewer('script.run', { dialect: 'pymol', source: text })).ok).toBe(true);
    expect(atomsOf(p)).toBe(22);
  });

  // a person's selection, then a viewer's script that selects: its step remembers the person's
  const selectedTwice = async () => {
    const p = await page(pymol('fetch 1cbs'));
    await p.person('selection.set', { target: 'resi 5', op: 'set' });
    const inViewer = p.plugin.commands.run as unknown as StructRunById;
    const r = await inViewer('script.run', { dialect: 'pymol', source: 'select resn REA' }, { origin: 'person' });
    expect([r.ok, atomsOf(p)]).toEqual([true, 22]);
    return p;
  };

  it.each(['delete all; zoom resi 9999', 'fetch 2ocj; color red; zoom resi 9999'])(
    "a script's selection over a person's stays when an update fails: %s",
    async (more) => {
      const p = await selectedTwice();
      expect((await p.show(pymol(`fetch 1cbs; ${more}`))).ok).toBe(false);
      expect(atomsOf(p)).toBe(22);
    },
  );

  it('a scene shown as a step gives it back when undone; a page’s own update stays selected', async () => {
    const p = await selectedTwice();
    const text = 'fetch 1cbs; color red; select resi 20';
    await p.person('script.show', { language: 'pymol', text, files: [], anew: true });
    const own = atomsOf(p);
    expect([0, 22]).not.toContain(own);
    await p.person('history.undo');
    expect(atomsOf(p)).toBe(22);
    await p.person('history.redo');
    expect(atomsOf(p)).toBe(own);

    const q = await selectedTwice();
    await q.shown(pymol(text));
    await q.person('history.undo');
    expect(atomsOf(q)).toBe(own);
  });
});

it('ChimeraX: select is drawn till it is cleared, name names', async () => {
  const p = await page(chimerax('open 1cbs\nname lig :REA'));
  expect([atomsOf(p), namesOf(p)]).toEqual([0, ['lig']]);
  await p.shown(chimerax('open 1cbs\nname lig :REA\nselect lig'));
  expect(atomsOf(p)).toBe(22);
  await p.shown(chimerax('open 1cbs\nname lig :REA\nselect lig\nselect clear'));
  expect(atomsOf(p)).toBe(0);
  // its selection is the atoms selected then, whatever the name is later
  await p.shown(chimerax('open 1cbs\nname lig :REA\nselect lig\nname lig :5'));
  expect(atomsOf(p)).toBe(22);
});

it('VMD: a selection is a value, nothing is drawn', async () => {
  const p = await page(vmd('mol new 1cbs\nset lig [atomselect top "resname REA"]\n$lig num'));
  expect(atomsOf(p)).toBe(0);
});
