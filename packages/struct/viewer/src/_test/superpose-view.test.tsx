// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Superpose's view over a real plugin and two copies of 1CBS (viewer › Selection › Panel, Superpose): a chain picked in each
// structure's select, the reference a select, the atom picks as pairs with the reason while they differ, the method
// greyed with its reason; each Apply through its command.

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { flush } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import { until } from '@molstar/test-harness/wait';
import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { defaultPlugin, fakeFont, microtasks, mountViewer } from './fixture.js';

let plugin: StructPlugin;
let realFont: () => void;
let a: string;
let b: string;
beforeAll(async () => {
  realFont = fakeFont();
  plugin = await defaultPlugin();
  const cif = readFileSync(resolve(import.meta.dirname, '../../../../../data/examples/1cbs_updated.cif'), 'utf8');
  for (let i = 0; i < 2; i++)
    await plugin.api.data.loadData({ data: cif, format: 'mmcif', copy: true } as never, { origin: 'host' });
  await plugin.settle();
  [a, b] = plugin.models.scene.roots.value.filter((n) => n.kind === 'structure').map((n) => n.id);
});
afterAll(async () => {
  await plugin?.dispose();
  realFont();
});

type Mounted = Awaited<ReturnType<typeof mountViewer>>;
let m: Mounted | undefined;
let ran: { id: string; args: unknown }[] = [];
let stop: (() => void) | undefined;
afterEach(async () => {
  stop?.();
  await m?.close();
  m = undefined;
  ran = [];
  await plugin.api.selection.clear();
  await plugin.api.superposition.remove({});
  await plugin.settle();
});

const settle = async () => {
  await (m ? m.viewer.settle() : plugin.settle());
  await microtasks();
};

async function open() {
  m = await mountViewer(plugin);
  const sub = plugin.events.command.subscribe((e) => {
    if (!(e.id === 'settings.set' && (e.args as { area?: string }).area === 'layout'))
      ran.push({ id: e.id, args: e.args });
  });
  stop = () => sub.unsubscribe();
  await m.viewer.run('view.open', { view: 'selection' });
  await m.viewer.run('view.show-section', { view: 'core.tab.selection', section: 'superpose' });
  await settle();
  // the section's chunk loads on the first open
  await until(async () => {
    await settle();
    return !!m!.el.querySelector('[data-section="superpose"] [data-superpose]');
  });
}

const section = () => m!.el.querySelector<HTMLElement>('[data-section="superpose"]')!;
const apply = () => section().querySelector<HTMLButtonElement>('.msui-action-footer-apply')!;
/** The structures' rows (a row each, then the pick under it), as text. */
const structures = () => [...section().querySelectorAll('[data-superpose]')].map((e) => e.textContent).join(' ');
const select = (name: string) => section().querySelector<HTMLButtonElement>(`button[aria-label="${name}"]`)!;
/** A select's option picked by its text: opened, then clicked. */
async function pickOption(name: string, text: string) {
  select(name).click();
  flush();
  const option = [...document.querySelectorAll<HTMLButtonElement>('[role=option]')].find(
    (o) => o.textContent?.trim() === text,
  )!;
  option.click();
  await settle();
}

describe('Superpose (viewer › Selection › Panel, Superpose)', () => {
  it('by chains: each structure’s select lists its chains; picking one in each brings both in; Apply runs with their nodes', async () => {
    await open();
    // nothing selected: both left out, Apply greyed with the reason
    expect(apply().getAttribute('aria-disabled')).toBe('true');
    expect(section().textContent).toContain('Needs 2 structures with a selection or a chain picked, 0 has one');
    expect(select('What 1CBS contributes').textContent).toContain('Selection (nothing selected)');
    await pickOption('What 1CBS contributes', 'A');
    await pickOption('What 1CBS (2) contributes', 'A');
    expect(apply().hasAttribute('aria-disabled')).toBe(false);
    expect(structures()).toContain('reference · chain A');
    expect(section().textContent).toContain('moves onto it · chain A');
    // the reference a select: the second leads
    await pickOption('Reference', '1CBS (2)');
    expect(structures().indexOf('1CBS (2)')).toBeLessThan(structures().indexOf('moves onto it'));
    apply().click();
    await settle();
    const call = ran.find((r) => r.id === 'superposition.by-chains')!;
    expect(call.args).toMatchObject({ reference: b, structures: [b, a], traceOnly: true, alignSequences: true });
    expect(Object.keys((call.args as { targets: object }).targets).sort()).toEqual([a, b].sort());
  });

  it('a superposed structure whose reference was moved since says so in place of its RMSD, and is put back', async () => {
    const move = (structure: string, x: number) =>
      plugin.api.structure.transform({
        structure,
        matrix: Mat4.fromTranslation(Mat4(), Vec3.create(x, 0, 0)) as never,
      });
    await move(b, 30);
    const r = await plugin.commands.run('superposition.by-chains', { reference: b });
    expect(r.ok, r.message).toBe(true);
    await open();
    const results = () => section().querySelector('[data-superposed]')?.textContent;
    await until(async () => (await settle(), !!results()));
    expect(results()).toMatch(/RMSD 0\.0\d Å/);
    await move(b, 40);
    await settle();
    expect(results()).toContain('Moved since: no longer on 1CBS (2)');
    expect(results()).not.toContain('RMSD');
    section().querySelector<HTMLButtonElement>('[data-superposed] button')!.click();
    await until(async () => (await settle(), !results()));
    await plugin.api.structure.resetTransform({ structure: b });
  });

  it('a selection with no polymer: the chain used instead is said under the result and on the status line, until the next step', async () => {
    await plugin.api.selection.set({ target: { structures: [a, b], select: { keyword: 'ligand' } } });
    await open();
    expect(apply().hasAttribute('aria-disabled')).toBe(false);
    await pickOption('What 1CBS contributes', 'A');
    apply().click();
    await settle();
    const said = () => section().querySelector('[data-superpose-warnings]')?.textContent;
    const warning = 'The selection in #2 1CBS has no polymer: its polymer was used';
    expect(said()).toBe(warning);
    expect(m!.viewer.status.current.value?.text).toContain(warning);
    await plugin.api.structure.transform({
      structure: b,
      matrix: Mat4.fromTranslation(Mat4(), Vec3.create(9, 0, 0)) as never,
    });
    await settle();
    expect(said()).toBeUndefined();
    await plugin.api.structure.resetTransform({ structure: b });
  });

  it('by atoms: the picks paired in order, the reason while the counts differ, Apply with each structure’s atoms', async () => {
    const atom = (ref: string, n: number) => ({
      target: { structures: [ref], select: { address: `A:${n}.CA` } },
      granularity: 'element' as const,
    });
    await plugin.api.selection.set(atom(a, 10));
    await plugin.api.selection.add(atom(a, 12));
    await plugin.api.selection.add(atom(a, 14));
    await plugin.api.selection.add(atom(b, 10));
    await plugin.api.selection.add(atom(b, 12));
    await open();
    await pickOption('Method', 'Atoms');
    expect(
      section().querySelector('[data-pairs]')!.querySelectorAll('.msui-row, [data-point-number]').length,
    ).toBeGreaterThan(2);
    expect(section().textContent).toContain('3 atoms in 1CBS, 2 in 1CBS (2)');
    expect(apply().getAttribute('aria-disabled')).toBe('true');
    await plugin.api.selection.add(atom(b, 14));
    await settle();
    expect(apply().hasAttribute('aria-disabled')).toBe(false);
    apply().click();
    await settle();
    const call = ran.find((r) => r.id === 'superposition.by-atoms')!;
    expect(Object.keys((call.args as { atoms: object }).atoms)).toEqual([a, b]);
  });

  it('the method is one select under one label: no strip of wrapping segments, no repeat of the value', async () => {
    await open();
    expect(section().querySelectorAll('[role=radio]').length).toBe(0);
    const method = select('Method');
    expect(method.getAttribute('aria-haspopup')).toBe('listbox');
    expect(method.textContent).toContain('Chains (sequence alignment)');
    // the label once, the value once (in the select), nothing of either beside them
    const row = method.closest('[data-field]')!;
    expect(row.firstElementChild!.textContent).toBe('Method');
    expect(section().textContent!.split('Chains (sequence alignment)').length).toBe(2);
    await pickOption('Method', 'Atoms');
    expect(select('Method').textContent).toContain('Atoms');
  });

  it('every select is labelled on the form’s label column: the reference, and what a structure contributes', async () => {
    await open();
    await pickOption('What 1CBS contributes', 'A');
    await pickOption('What 1CBS (2) contributes', 'A');
    for (const name of ['Method', 'Reference', 'What 1CBS contributes']) {
      const row = select(name).closest('[data-field]')!;
      expect(row, name).toBeTruthy();
      const label = row.firstElementChild!.textContent!;
      expect(label.length, name).toBeGreaterThan(0);
      expect(row.lastElementChild!.contains(select(name)), name).toBe(true);
    }
    expect(select('Reference').closest('[data-field]')!.firstElementChild!.textContent).toBe('Reference');
  });

  it('the options are folded under Options, closed, after the structures', async () => {
    await open();
    const fold = [...section().querySelectorAll<HTMLButtonElement>('button[aria-expanded]')].find((b) =>
      b.textContent?.includes('Options'),
    )!;
    expect(fold.getAttribute('aria-expanded')).toBe('false');
    expect(section().querySelector('button[aria-label="Pair residues by"]')).toBeNull();
    expect(section().querySelector('button[aria-label="Atoms"]')).toBeNull();
    expect(section().textContent).not.toContain('C-alpha trace');
    fold.click();
    await settle();
    expect(fold.getAttribute('aria-expanded')).toBe('true');
    expect(select('Pair residues by').textContent).toContain('Sequence alignment');
    expect(select('Atoms').textContent).toContain('C-alpha trace');
    // the structures come first, Options after them, the Superpose button last
    const order = (el: Element) => {
      const all = [...section().querySelectorAll('*')];
      return all.indexOf(el);
    };
    expect(order(section().querySelector('[data-superpose]')!)).toBeLessThan(order(fold));
    expect(order(fold)).toBeLessThan(order(apply()));
    // set through the selects
    await pickOption('Pair residues by', 'Residue order');
    await pickOption('Atoms', 'All atoms');
    await pickOption('What 1CBS contributes', 'A');
    await pickOption('What 1CBS (2) contributes', 'A');
    apply().click();
    await settle();
    expect(ran.find((r) => r.id === 'superposition.by-chains')!.args).toMatchObject({
      traceOnly: false,
      alignSequences: false,
    });
  });

  it('nothing of the body shows while the section is closed, nor its foot alone while the body loads', async () => {
    m = await mountViewer(plugin);
    await m.viewer.run('view.open', { view: 'selection' });
    await settle();
    const header = () => section().querySelector<HTMLButtonElement>('button[aria-expanded]')!;
    const visible = () =>
      [...section().querySelectorAll('button, [role=region] *')].filter(
        (e) => e !== header() && !e.closest('[hidden]') && !e.closest('.msui-expandable-head'),
      );
    // never opened: nothing of the body is made
    expect(visible()).toEqual([]);
    expect(apply()).toBeNull();
    // pressed: the body loads in its own chunk; its foot is not there before it
    header().click();
    flush();
    expect(apply()).toBeNull();
    await until(async () => {
      await settle();
      return !!apply();
    });
    expect(apply()).not.toBeNull();
    expect(section().querySelector('button[aria-label="Method"]')).not.toBeNull();
    // closed again: all of it is hidden
    header().click();
    await settle();
    expect(visible()).toEqual([]);
  });

  it('Apply’s Type and Add’s Show as are labelled selects (five long names are no strip), Name labelled', async () => {
    await open();
    await m!.viewer.run('view.show-section', { view: 'core.tab.selection', section: 'show-as' });
    await settle();
    const body = (id: string) => m!.el.querySelector<HTMLElement>(`[data-section="${id}"]`)!;
    expect(body('show-as').querySelector('[role=radiogroup]')).toBeNull();
    for (const name of ['Type', 'Action']) {
      const field = body('show-as').querySelector(`[aria-label="${name}"]`)!;
      expect(field.closest('[data-field]')!.firstElementChild!.textContent, name).toBe(name);
    }
    const type = body('show-as').querySelector<HTMLElement>('button[aria-label="Type"]')!;
    expect(type.textContent).toContain('Ball & Stick');
    // Action a select (three choices read whole), no strip and no switch (ui styles §5, when a strip fits)
    expect(body('show-as').querySelectorAll('[role=radio]').length).toBe(0);
    expect(body('show-as').querySelector('[role=switch]')).toBeNull();
  });

  it('a method that cannot be used is listed greyed with its reason', async () => {
    await open();
    select('Method').click();
    flush();
    const options = [...document.querySelectorAll<HTMLElement>('[role=option]')];
    expect(options.length).toBe(5);
    // two structures are loaded: only by ligands (no ligand in either 1CBS copy's list yet) may be out
    for (const o of options) {
      if (o.getAttribute('aria-disabled') === 'true') expect(o.getAttribute('data-tip')).toBeTruthy();
    }
  });
});
