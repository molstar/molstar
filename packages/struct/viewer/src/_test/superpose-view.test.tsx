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
import { flush } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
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
  await microtasks(8);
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
  for (let i = 0; i < 50 && !m.el.querySelector('[data-section="superpose"] [data-superpose]'); i++) {
    await new Promise((r) => setTimeout(r, 20));
    await settle();
  }
}

const section = () => m!.el.querySelector<HTMLElement>('[data-section="superpose"]')!;
const apply = () => section().querySelector<HTMLButtonElement>('.msui-action-footer-apply')!;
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
    expect(section().querySelector('[data-superpose]')!.textContent).toContain('reference · chain A');
    expect(section().textContent).toContain('moves onto it · chain A');
    // the reference a select: the second leads
    await pickOption('Reference', '1CBS (2)');
    expect(section().querySelector('[data-superpose]')!.textContent!.indexOf('1CBS (2)')).toBeLessThan(
      section().querySelector('[data-superpose]')!.textContent!.indexOf('moves onto it'),
    );
    apply().click();
    await settle();
    const call = ran.find((r) => r.id === 'superposition.by-chains')!;
    expect(call.args).toMatchObject({ reference: b, structures: [b, a], traceOnly: true, alignSequences: true });
    expect(Object.keys((call.args as { targets: object }).targets).sort()).toEqual([a, b].sort());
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
    const method = [...section().querySelectorAll<HTMLElement>('[role=radio]')].find((r) =>
      r.textContent?.includes('Atoms'),
    )!;
    method.click();
    await settle();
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
});
