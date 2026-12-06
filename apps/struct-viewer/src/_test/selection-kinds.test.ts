// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { ccp4Map, fixtureAssets, manualClock } from '@molstar/struct-plugin/testing';
import { flush } from '@molstar/ui/dom';
import { composeApp } from '../compose.js';

let app: Awaited<ReturnType<typeof composeApp>>;
let el: HTMLElement;
let map: string;
beforeAll(async () => {
  el = document.createElement('div');
  document.body.append(el);
  app = await composeApp(el, '', {
    ports: { assets: fixtureAssets(), clock: manualClock(), persistKey: 'struct-viewer-kinds' },
    canvasHost: null,
  });
  const cif = readFileSync(resolve(import.meta.dirname, '../../../../data/examples/1cbs_updated.cif'), 'utf8');
  const s = await app.plugin.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' });
  if (!s.ok) throw new Error(s.message);
  const r = await app.plugin.api.data.loadVolume({ file: ccp4Map('blob.ccp4') });
  if (!r.ok) throw new Error(r.message);
  map = r.value!.made.find((m) => m.kind === 'volume')!.ref;
  await app.viewer.settle();
});
afterAll(async () => {
  await app.viewer.dispose();
  await app.plugin.dispose();
  el.remove();
});

const settle = async () => {
  await app.viewer.settle();
  await new Promise((r) => setTimeout(r, 0));
  flush();
};
// a bar's action by its words (ui's `SelectionBar`: a labelled button, its name its words, what it acts on its
// accessible description: GATE 2, question 2)
const barButton = (label: string) =>
  [...el.querySelectorAll<HTMLButtonElement>('[data-selection-bar] button')].find(
    (b) => b.textContent?.trim() === label,
  )!;
const section = (id: string) => el.querySelector<HTMLElement>(`[data-section="${id}"]`)!;
const apply = (id: string) =>
  [...section(id).querySelectorAll<HTMLButtonElement>('button')].find((b) => b.textContent?.trim() === 'Apply');
async function openPanel() {
  const { loadSelectionPanel } = await import('@molstar/struct-viewer/views/selection/selection-tab');
  await loadSelectionPanel();
  await app.viewer.run('view.open', { view: 'selection' });
  await settle();
}

// The app's composition (apps/struct-viewer's specs, jsdom): what reads atoms over a selection of other kinds
// (plugin › Selection › A selection of any kind, Consumers); 1CBS and a CCP4 blob.
describe('the app: a selection of volume cells', () => {
  it('cells only: the bar’s Color, Show as and Hide greyed with why, running nothing; Color’s Apply too', async () => {
    await app.plugin.api.selection.set({ part: { node: map, cells: [0] } });
    await openPanel();
    const why = 'Select atoms first (the selection is 1 volume cell)';
    for (const label of ['Color', 'Show as', 'Hide']) {
      const b = barButton(label);
      expect(b.getAttribute('aria-disabled'), label).toBe('true');
      expect(b.dataset.tip ?? b.getAttribute('title') ?? b.getAttribute('aria-description'), label).toContain(why);
    }
    expect(apply('color')?.getAttribute('aria-disabled')).toBe('true');
    expect(section('color').textContent).toContain(why);
    const ran: string[] = [];
    const sub = app.plugin.events.command.subscribe((e) => ran.push(e.id));
    const steps = app.plugin.models.history.steps.value.length;
    const before = app.plugin.models.selection.summary.value.label;
    for (const label of ['Color', 'Show as', 'Hide']) barButton(label).click();
    await settle();
    sub.unsubscribe();
    // a click on a greyed button is a no-op: no command (no Color, no Hide), no step, the selection as it was
    expect(ran).not.toContain('representation.color');
    expect(ran).not.toContain('representation.hide');
    expect(ran).toEqual([]);
    expect(app.plugin.models.history.steps.value.length).toBe(steps);
    expect(app.plugin.models.selection.summary.value.label).toBe(before);
  });

  it('a residue and cells: the bar’s Color says what it colors; the Color section too', async () => {
    await app.plugin.api.selection.set({ target: 'A:12' });
    await app.plugin.api.selection.add({ part: { node: map, cells: [0] } });
    await openPanel();
    const b = barButton('Color');
    expect(b.getAttribute('aria-disabled')).not.toBe('true');
    // its name the word, its sentence the description
    expect(b.getAttribute('aria-label') ?? b.textContent?.trim()).toBe('Color');
    expect(b.getAttribute('aria-description')).toMatch(/^Color the 1 residue .*; leaves 1 volume cell as is$/);
    expect(section('color').querySelector('[data-uses]')?.textContent).toMatch(/1 volume cell: not colored/);
  });

  it('cells only: Expand to and Around work from them; Expand’s atom levels greyed with why', async () => {
    await app.plugin.api.selection.set({ part: { node: map, cells: [[0, 728]] } });
    await openPanel();
    const actions = el.querySelector<HTMLElement>('[aria-label="Selection actions"]')!;
    const button = (text: string) =>
      // the actions toolbar names each button by its verb (its shown label may be shorter: Expand to's "Expand")
      [...actions.querySelectorAll<HTMLButtonElement>('button')].find((b) => b.getAttribute('aria-label') === text)!;
    const rows = () => [...document.querySelectorAll<HTMLElement>('[role="menu"] [role^="menuitem"]')];
    expect(button('Expand to').getAttribute('aria-disabled')).not.toBe('true');
    button('Expand to').click();
    await settle();
    const residues = rows().find((r) => r.textContent?.trim() === 'Whole residues')!;
    expect(residues.getAttribute('aria-disabled')).toBe('true');
    expect(residues.dataset.tip ?? residues.getAttribute('aria-description') ?? residues.title).toContain(
      'No residues in 1 volume',
    );
    document.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    await settle();
    button('Around').click();
    await settle();
    rows()
      .find((r) => r.textContent?.trim() === 'Within 8 Å')!
      .click();
    await settle();
    expect(app.plugin.models.selection.summary.value.kinds).toEqual(['structure', 'volume']);
  });
});
