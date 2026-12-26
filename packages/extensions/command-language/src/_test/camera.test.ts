/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { chimerax, pymol, run, type Script } from '../struct/scripts.js';
import { example, ScriptPage } from './page.js';

// The camera of a page's script (_spec §12): where the text says when what it comes to is another, else a person's.

const pages: ScriptPage[] = [];
afterEach(async () => {
  for (const p of pages.splice(0)) await p.close();
  vi.unstubAllGlobals();
});
async function page(first: Script, isDrawn = false) {
  const p = new ScriptPage({ isDrawn });
  pages.push(p);
  await p.shown(first);
  return p;
}
const cameraOf = (p: ScriptPage) => {
  const { position, target, up } = p.plugin.models.camera.view().value;
  return [position, target, up].flatMap((v) => v.map((x) => Math.round(x * 100) / 100 + 0));
};
const text = (...lines: string[]) => pymol(['fetch 1cbs', ...lines].join('\n'));
const Mine = { position: [50, 60, 70], target: [1, 2, 3], up: [0, 0, 1] };

describe('an update goes where a fresh mount does', () => {
  it.each([
    ['a name that is other atoms', ['select site, resi 5', 'zoom site'], ['select site, resi 100', 'zoom site']],
    ['a margin', ['zoom resi 5, 8'], ['zoom resi 5, 20']],
    ['a turn, which does not add up', ['zoom resi 5', 'turn y, 30'], ['zoom resi 5', 'turn y, 60']],
    ['a line in the midst', ['zoom resi 5', 'turn y, 30', 'turn x, 20'], ['zoom resi 9', 'turn y, 30', 'turn x, 20']],
    ['one line fewer', ['zoom resi 5', 'turn y, 30'], ['zoom resi 5']],
    ['no line left', ['as cartoon', 'zoom resi 5'], ['as cartoon']],
    ['a selection of which there is more', ['zoom all, 2'], ['fetch 2ocj', 'zoom all, 2']],
  ])('%s', async (_, before, after) => {
    const fresh = cameraOf(await page(text(...after)));
    const p = await page(text(...before));
    await p.shown(text(...after));
    expect(cameraOf(p)).toEqual(fresh);
    // from where a person turned it, too, and with all of it run anew
    await p.shown(text(...before));
    await p.person('camera.set', { camera: Mine });
    await p.shown(pymol(['bg_color black', 'fetch 1cbs', ...after].join('\n')));
    expect(cameraOf(p)).toEqual(fresh);
  });

  it.each([
    ['something before the load', 'bg_color white\nfetch 1cbs\nturn y, 30', 'bg_color black\nfetch 1cbs\nturn y, 60'],
    ['another entry', 'fetch 1cbs\nturn y, 30', 'fetch 2ocj\nturn y, 30'],
    ['two loads', 'fetch 1cbs\nfetch 2ocj\nturn y, 30', 'fetch 1cbs\nfetch 2ocj\nturn y, 60'],
    [
      'a line passed, of a scene that is another since',
      'fetch 1cbs\nzoom\nhide everything, polymer\nturn y, 30',
      'fetch 1cbs\nzoom\nhide everything, polymer\nturn y, 60',
    ],
    [
      'a line passed, of what is gone since',
      'fetch 1cbs\nfetch 2ocj\nzoom 1cbs\ndelete 1cbs\nturn y, 30',
      'fetch 1cbs\nfetch 2ocj\nzoom 1cbs\ndelete 1cbs\nturn y, 60',
    ],
  ])('%s', async (_, before, after) => {
    const fresh = cameraOf(await page(pymol(after)));
    // (the molecule, not the origin the page began at)
    expect(Math.hypot(...fresh.slice(3, 6))).toBeGreaterThan(5);
    const p = await page(pymol(before));
    await p.shown(pymol(after));
    expect(cameraOf(p)).toEqual(fresh);
  });

  it('another file of the same name', async () => {
    const of = (name: string) => pymol('load m.bcif\nturn y, 30', { files: [{ name: 'm.bcif', data: example(name) }] });
    const fresh = cameraOf(await page(of('2ocj.bcif')));
    const p = await page(of('1cbs_full.bcif'));
    const first = cameraOf(p);
    await p.person('camera.set', { camera: Mine });
    const mine = cameraOf(p);
    // the same file, given again
    await p.shown(
      pymol('load m.bcif\nturn y, 30\ncolor red', { files: [{ name: 'm.bcif', data: example('1cbs_full.bcif') }] }),
    );
    expect(cameraOf(p)).toEqual(mine);
    await p.shown(of('2ocj.bcif'));
    expect(cameraOf(p)).toEqual(fresh);
    expect(fresh).not.toEqual(first);
  });

  it('an undo and a redo, which add no turn up', async () => {
    const [before, after] = [text('zoom resi 5'), text('zoom resi 5', 'turn y, 30')];
    const fresh = cameraOf(await page(after));
    const p = await page(before);
    await p.person('representation.color', { target: 'ligand', color: 'lime' });
    await p.shown(after);
    for (const id of ['history.undo', 'history.redo', 'history.undo']) {
      await p.person(id);
      await p.show(after);
      expect(cameraOf(p), id).toEqual(fresh);
    }
  });

  it('ChimeraX’s', async () => {
    const [a, b] = ['/A:5', '/A:100'].map((s) => chimerax(`open 1cbs; view ${s}`));
    const fresh = cameraOf(await page(b));
    const p = await page(a);
    await p.shown(b);
    expect(cameraOf(p)).toEqual(fresh);
  });
});

describe('a person’s turn', () => {
  it('stays while the text comes to the same', async () => {
    const p = await page(text('select site, resi 5', 'zoom site', 'turn y, 30'));
    await p.person('camera.set', { camera: Mine });
    const mine = cameraOf(p);
    // written otherwise, the same atoms
    await p.shown(text('as sticks', 'select site, chain A and resi 5', 'zoom site', 'turn y, 30'));
    expect(cameraOf(p)).toEqual(mine);
    await p.shown(text('as sticks', 'select site, chain A and resi 5', 'zoom site', 'turn y, 30', 'color red'));
    expect(cameraOf(p)).toEqual(mine);
  });

  it('is no place the text goes on from', async () => {
    const [moved, both] = [text('zoom resi 5', 'move z, 10'), text('fetch 2ocj')];
    const fresh = [cameraOf(await page(moved)), cameraOf(await page(both))];
    const p = await page(text('zoom resi 5'));
    await p.person('camera.set', { camera: Mine });
    await p.shown(moved);
    expect(cameraOf(p)).toEqual(fresh[0]);
    // a load at the end, and what is changed after it
    await p.shown(text());
    await p.person('camera.set', { camera: Mine });
    await p.shown(both);
    expect(cameraOf(p)).toEqual(fresh[1]);
    await p.person('camera.set', { camera: Mine });
    const last = text('fetch 2ocj', 'turn y, 30');
    await p.shown(last);
    expect(cameraOf(p)).toEqual(cameraOf(await page(last)));
  });
});

it('a camera line that would fail is refused, and the picture stays', async () => {
  const p = await page(text('select site, resi 5', 'show sticks, site', 'zoom site'));
  const [picture, camera] = [p.picture, cameraOf(p)];
  const wrong = text('select site, resi 9999', 'as cartoon', 'zoom site');
  const fresh = new ScriptPage();
  pages.push(fresh);
  const said = await fresh.show(wrong);
  expect(said.ok).toBe(false);
  expect(await p.show(wrong)).toEqual(said);
  expect([p.picture, cameraOf(p)]).toEqual([picture, camera]);
});

describe('on a canvas, whose camera moves at its next frame', () => {
  const drawnOf = (p: ScriptPage) => {
    for (let t = 0; t < 3; t++) p.canvas.canvas3d.tick((t * 1000) as never);
    const { position, target, up } = p.canvas.canvas3d.camera.getSettledSnapshot();
    return [position, target, up].flatMap((v) => [...v].map((x) => Math.round(x * 100) / 100 + 0));
  };

  it('each move goes on from the one before', async () => {
    const [zoomed, turned] = [
      await page(text('zoom resi 5, 6'), true),
      await page(text('zoom resi 5, 6', 'turn y, 60'), true),
    ].map(drawnOf);
    expect(turned.slice(3, 6)).toEqual(zoomed.slice(3, 6));
    expect(turned.slice(0, 3)).not.toEqual(zoomed.slice(0, 3));
  });

  it('a text is where it says with no frame drawn, `run`’s too', async () => {
    const now = (p: ScriptPage) => {
      const { position, target } = p.canvas.canvas3d.camera.state;
      return [...position, ...target].map((x) => Math.round(x * 100) / 100 + 0);
    };
    const p = await page(text('fetch 2ocj', 'turn y, 60'), true);
    const fresh = cameraOf(await page(text('fetch 2ocj', 'turn y, 60')));
    expect(now(p).slice(3)).toEqual(fresh.slice(3, 6));
    expect((await run(p.view, pymol('zoom 1cbs and resi 5'))).issues).toEqual([]);
    expect(now(p).slice(3)).toEqual(cameraOf(await page(text('zoom resi 5'))).slice(3, 6));
    // and a canvas attached later has it
    const late = await page(text('zoom resi 5'));
    await late.plugin.attachCanvas(late.canvas.host as never);
    expect(drawnOf(late).slice(3, 6)).toEqual(now(p).slice(3));
  });

  it('an update goes where a fresh mount does', async () => {
    for (const zoom of ['zoom resi 5, 6', 'zoom resi 5', 'orient']) {
      const last = text(zoom, 'turn y, 60');
      const fresh = drawnOf(await page(last, true));
      const p = await page(text('zoom resi 100'), true);
      drawnOf(p);
      for (const s of [text(zoom, 'turn x, 200'), last]) await p.shown(s);
      expect(drawnOf(p)).toEqual(fresh);
    }
  });
});
