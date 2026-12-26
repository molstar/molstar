/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { Scripts, type Script, chimerax, pymol, vmd } from '../struct/scripts.js';
import { ScriptPage } from './page.js';

// However a page came to a text, its scene is the text's (_spec §12): scripts written line by line, one line changed.

const pages: ScriptPage[] = [];
beforeEach(() => {
  // (Node has no canvas to draw a label's letters on)
  const context = {
    measureText: () => ({ width: 8 }),
    clearRect() {},
    fillText() {},
    getImageData: (_x: number, _y: number, w: number, h: number) => ({ data: new Uint8ClampedArray(w * h * 4) }),
  };
  setCanvasModule({ createCanvas: () => ({ getContext: () => context }) } as never);
});
afterEach(async () => {
  for (const p of pages.splice(0)) await p.close();
  vi.unstubAllGlobals();
  setCanvasModule(undefined as never);
  clearFontAtlasCache();
});
const page = () => {
  const p = new ScriptPage();
  pages.push(p);
  return p;
};

type Case = [string, (text: string) => Script, string[], number, string];
/** A name, a language, the lines, and one of them changed. */
const Few: Case[] = [
  [
    'a site',
    pymol,
    [
      'fetch 1cbs',
      'as cartoon',
      'select site, byres (resn REA around 5)',
      'show sticks, site',
      'color orange, site',
      'hide cartoon, resi 1-10',
    ],
    4,
    'color marine, resn REA',
  ],
  [
    'VMD reps',
    vmd,
    [
      'mol new 1cbs',
      'mol modstyle 0 top NewCartoon',
      'set lig "resname REA"',
      'mol selection $lig',
      'mol representation Licorice',
      'mol addrep top',
    ],
    2,
    'set lig "resid 5 to 9"',
  ],
  [
    'ChimeraX',
    chimerax,
    [
      'open 1cbs',
      'hide atoms',
      'show cartoons',
      'color /A cornflowerblue',
      'name site ligand',
      'show site',
      'color site orange',
    ],
    3,
    'color /A:20-40 red',
  ],
];
const More: Case[] = [
  [
    'two entries',
    pymol,
    [
      'fetch 1cbs',
      'as cartoon',
      'fetch 2ocj',
      'color red, 1cbs',
      'hide everything, 2ocj and chain B',
      'color grey, 2ocj',
    ],
    5,
    'color green, 2ocj',
  ],
  ['before a load', pymol, ['fetch 1cbs', 'as cartoon', 'color red', 'fetch 2ocj', 'as sticks, 2ocj'], 1, 'as spheres'],
  [
    'settings',
    pymol,
    ['bg_color black', 'fetch 1cbs', 'as surface', 'set transparency, 0.4', 'color yellow, resi 1-50'],
    3,
    'set transparency, 0.8',
  ],
  [
    'distances',
    pymol,
    [
      'fetch 1cbs',
      'distance d1, resi 5 and name CA, resi 9 and name CA',
      'label resi 5 and name CA, resn',
      'as cartoon',
    ],
    1,
    'distance d2, resi 7 and name CA, resi 9 and name CA',
  ],
  [
    'hide and show',
    pymol,
    ['fetch 1cbs', 'hide everything', 'show cartoon', 'show spheres, resn REA', 'hide cartoon, resi 100-137'],
    1,
    'hide cartoon',
  ],
  ['removed', pymol, ['fetch 1cbs', 'fetch 2ocj', 'delete 1cbs', 'as cartoon', 'color cyan'], 2, 'delete 2ocj'],
  [
    'VMD colors',
    vmd,
    [
      'mol new 1cbs',
      'mol modcolor 0 top Chain',
      'mol modstyle 0 top VDW',
      'mol addrep top',
      'mol modselect 1 top "resname REA"',
    ],
    1,
    'mol modcolor 0 top ColorID 1',
  ],
];

async function check([, language, lines, at, other]: Case) {
  const p = page();
  const script = (l: readonly string[]) => language(l.join('\n'));
  const alone = async (l: readonly string[]) => {
    const q = page();
    await q.shown(script(l));
    return q.picture;
  };
  for (let n = 1; n <= lines.length; n++) await p.shown(script(lines.slice(0, n)));
  expect(p.picture).toEqual(await alone(lines));
  const changed = lines.map((l, i) => (i === at ? other : l));
  await p.shown(script(changed));
  expect(p.picture).toEqual(await alone(changed));
  // shorter, then whole again
  await p.shown(script(lines.slice(0, -1)));
  expect(p.picture).toEqual(await alone(lines.slice(0, -1)));
  await p.shown(script(lines));
  expect(p.picture).toEqual(await alone(lines));
}

describe('a script written line by line, then one line changed, is the scene of its text', () => {
  it.each(Few)('%s', (...c) => check(c));
  it.each(More)('%s', { tags: ['medium'] }, (...c) => check(c));
});

it('a page closed leaves nothing of its script', async () => {
  const p = page();
  await p.shown(pymol('fetch 1cbs\nas cartoon', { words: [{ name: 'mine', about: 'Mine', select: 'resn REA' }] }));
  expect(Scripts.is(pymol(''))).toBe(true);
  await p.close();
  const [last] = pages.splice(0);
  expect((await last.scene.show([pymol('as sticks')], {}).catch((e) => ({ ok: false, e }))).ok).toBe(false);
});
