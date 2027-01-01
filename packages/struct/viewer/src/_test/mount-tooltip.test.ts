// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import type { StructPlugin, StructPluginInternals } from '@molstar/struct-plugin';
import { toLoci } from '@molstar/struct-plugin/loci';
import { MolViewSpec } from '@molstar/struct-plugin/mvs';
import { standInCanvasHost } from '@molstar/struct-plugin/testing-canvas';
import * as dom from '../dom-canvas-host.js';
import { createMount, createMVSBuilder, type MountOptions, type TooltipEvent, type View } from '../mount.js';

// What a page's picture says beside the pointer, and what of it a page can read as rows.

const Cif = readFileSync(resolve(process.cwd(), 'data/examples/1crn.cif'), 'utf8');
const Here = `data:text/plain;base64,${Buffer.from(Cif).toString('base64')}`;
let el: HTMLElement;
const views: View[] = [];
beforeEach(() => {
  document.body.innerHTML = '<div id="view"></div>';
  el = document.getElementById('view')!;
  vi.spyOn(dom.domCanvasHost, 'request').mockImplementation(() => {});
});
afterEach(async () => {
  for (const v of views.splice(0)) await v.dispose();
});
const mountIt = createMount([MolViewSpec], { canvasHost: () => standInCanvasHost().host });

function scene() {
  const b = createMVSBuilder();
  const s = b.download({ url: Here }).parse({ format: 'mmcif' }).modelStructure();
  s.component({ selector: 'polymer' }).representation({ type: 'cartoon' });
  s.component({ selector: { auth_seq_id: 5 } }).tooltip({ text: 'The <b>fifth</b> & last' });
  return b;
}
async function open(options: MountOptions = {}) {
  const v = mountIt(el, scene(), options);
  views.push(v);
  expect(await v.ready).toMatchObject({ ok: true });
  return { v, p: (await v.plugin) as StructPlugin & StructPluginInternals };
}
async function hover(p: StructPluginInternals, residue?: number) {
  const ref = p.models.scene.roots.value[0].id;
  const loci =
    residue === undefined
      ? { kind: 'empty-loci' }
      : toLoci(p, p.targets.resolve(p.targets.place({ residue, atom: 'CA' }))).get(ref);
  const modifiers = { shift: false, alt: false, control: false, meta: false };
  p.host.engine.behaviors.interaction.hover.next({ current: { loci }, buttons: 0, button: 0, modifiers } as never);
  await p.settle();
}
function point(type: string, init: { pointerType?: string; buttons?: number } = {}) {
  const e = new MouseEvent(type, { bubbles: true, clientX: 40, clientY: 30, buttons: init.buttons ?? 0 });
  Object.defineProperty(e, 'pointerType', { value: init.pointerType ?? 'mouse' });
  el.dispatchEvent(e);
}
const box = () => el.querySelector<HTMLElement>('[data-molstar-tooltip]');
const said = () => {
  const b = box();
  return !b || b.style.display === 'none' ? undefined : [...b.children].map((c) => c.textContent);
};

describe('the tooltip', () => {
  it('says what is under the pointer, and is away with it, in a press, from a finger', async () => {
    const { v, p } = await open();
    point('pointermove');
    await hover(p, 5);
    // (the document's own before the entry's name; a file's text is never markup)
    expect(said()).toEqual(['PRO 5', expect.stringMatching(/^Chain A/), 'The fifth & last', '1CRN · Model 1']);
    expect(box()!.querySelector('b')?.textContent).toBe('PRO 5');
    expect(box()!.style.left).not.toBe('');
    point('pointermove', { buttons: 1 });
    expect(said()).toBeUndefined();
    point('pointerup');
    expect(said()?.[0]).toBe('PRO 5');
    point('pointerleave');
    expect(said()).toBeUndefined();
    point('pointermove', { pointerType: 'touch' });
    expect(said()).toBeUndefined();
    point('pointermove');
    await hover(p);
    expect(said()).toBeUndefined();
    await v.dispose();
    expect(box()).toBeNull();
  }, 30_000);

  it('says what the page says: a text, an element, nothing; its fault stops nothing', async () => {
    const report = vi.fn();
    vi.stubGlobal('reportError', report);
    const own = document.createElement('p');
    own.textContent = 'mine';
    const seen: TooltipEvent[] = [];
    const { p } = await open({
      tooltip: (e) => {
        seen.push(e);
        const n = e.at?.residue;
        if (n === 1) throw new Error('page');
        return n === 2 ? 'Title\n<i>two</i>' : n === 3 ? own : undefined;
      },
    });
    point('pointermove');
    await hover(p, 2);
    expect(said()).toEqual(['Title', '<i>two</i>']);
    await hover(p, 3);
    expect(box()!.firstElementChild).toBe(own);
    await hover(p, 4);
    expect(said()).toBeUndefined();
    await hover(p, 1);
    expect(said()).toBeUndefined();
    expect(report).toHaveBeenCalledOnce();
    expect(seen[0].at).toMatchObject({ chain: 'A', residue: 2, name: 'THR' });
    expect(seen[0].label).toMatch(/^THR 2\n/);
  }, 30_000);

  it('is left out, and refused where it is no such thing', async () => {
    const { p } = await open({ tooltip: false });
    point('pointermove');
    await hover(p, 2);
    expect(box()).toBeNull();
    const other = document.createElement('div');
    expect(() => mountIt(other, scene(), { tooltip: 'Hi' as never })).toThrow(/tooltip: \(e\) =>/);
  }, 30_000);
});

it('reads residues and atoms as rows, whose places go back in', async () => {
  const { v, p } = await open();
  const all = await v.residues();
  expect(all).toHaveLength(46);
  expect(all[0]).toEqual({
    at: { chain: 'A', residue: 1, name: 'THR', structure: '1CRN' },
    name: 'THR',
    code: 'T',
    kind: 'polymer',
    atoms: 7,
  });
  expect(all.map((r) => r.code).join('')).toBe('TTCCPSIVARSNFNVCRLPGTPEAICATYTGCIIIPGATCPGDYAN');
  const atoms = await v.atoms({ residue: 3, atom: 'CA' });
  expect(atoms).toEqual([
    {
      at: { chain: 'A', residue: 3, name: 'CYS', atom: 'CA', structure: '1CRN' },
      element: 'C',
      position: [expect.any(Number), expect.any(Number), expect.any(Number)],
      b: expect.any(Number),
      occupancy: 1,
    },
  ]);
  expect(p.targets.resolve(atoms[0].at).count).toMatchObject({ atoms: 1 });
  expect(await v.residues([{ residue: 5 }, { residue: 7 }])).toHaveLength(2);
  expect(await v.residues({ name: 'XYZ' })).toEqual([]);
  await expect(v.residues('A:(')).rejects.toThrow();
  await v.dispose();
  expect(await v.atoms()).toEqual([]);
}, 30_000);
