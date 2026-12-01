// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { hemeCif, testStructPlugin } from '@molstar/struct-plugin/testing';
import { createStructViewer, DefaultStructViewerSpec, type StructViewer } from '@molstar/struct-viewer';
import { flush } from '@molstar/ui/dom';
import { afterEach, describe, expect, it } from 'vitest';
import { type ChargeSet, SbNcbr } from '../struct-plugin.js';
import { SbNcbrViews } from '../struct-viewer.js';
import { chargesCif } from './struct-fixtures.js';

// SB NCBR's inspector section (the package's `_spec`, Viewer part) in jsdom: a real plugin and the real shell, both
// parts lazy as the app composes them; the section by the structure's facts, nothing loaded to ask.

let plugin: StructPlugin | undefined;
let viewer: StructViewer | undefined;
let el: HTMLElement | undefined;
afterEach(async () => {
  await viewer?.dispose();
  await plugin?.dispose();
  el?.remove();
  plugin = viewer = el = undefined;
});

const microtasks = async (n: number) => {
  for (let i = 0; i < n; i++) await Promise.resolve();
};
const settle = async () => {
  for (let i = 0; i < 3; i++) {
    await viewer!.settle();
    await microtasks(8);
    flush();
  }
};

/** What `find` gives once the chunk and the part have loaded (a dynamic import each: a few turns). */
async function until<T>(find: () => T | null | undefined): Promise<T> {
  for (let i = 0; i < 50; i++) {
    const t = find();
    if (t) return t;
    await new Promise((r) => setTimeout(r, 0));
    await settle();
  }
  throw new Error('never shown');
}

async function open(cif: string) {
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [SbNcbr],
  });
  el = document.createElement('div');
  document.body.append(el);
  viewer = await createStructViewer(plugin, el, { ...DefaultStructViewerSpec(), extensions: [SbNcbrViews] });
  const r = await plugin.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  await viewer.run('view.open', { view: 'scene' });
  await settle();
  const structure = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
  const row = el.querySelector(`[data-scene-key="${structure}"]`)?.closest<HTMLElement>('[role="treeitem"]');
  row!.click();
  await settle();
  return structure;
}

const inspector = () => el!.querySelector('[data-scene-inspector]') as HTMLElement;
const state = () => plugin!.extensions.list.value.find((e) => e.id === 'sb-ncbr')?.state;

describe("SB NCBR's Charges section (Struct* viewer)", () => {
  it('a structure whose file carries charges: the section, its sets by method; a pick sets the one read', async () => {
    const structure = await open(chargesCif());
    expect(inspector().textContent).toContain('Charges');
    // opened, the view lists the file's sets (the part loads to read them)
    const header = inspector().querySelector<HTMLElement>(
      '[data-section="sb-ncbr.inspector.charges"] .msui-expandable-header',
    );
    header!.click();
    // the section's text now (a step may draw the inspector again)
    const section = () => inspector().querySelector<HTMLElement>('[data-sb-ncbr-charges]')?.textContent ?? '';
    await until(() => section().includes('SQE+qp/Schindler 2021 (CCD_gen)'));
    // a set from elsewhere (the palette), then its undo: the choice follows the one read
    expect((await viewer!.run('sb-ncbr.set-charge-set', { structure, set: 2 })).ok).toBe(true);
    await until(() => section().includes('EEM/Racek 2016 (ccd2016_npa)'));
    expect(section()).not.toContain('SQE+qp');
    const sets = await viewer!.run('sb-ncbr.charge-sets', { structure });
    expect((sets as { value: readonly ChargeSet[] }).value.find((s) => s.current)?.id).toBe(2);
    await viewer!.run('history.undo', {});
    await until(() => section().includes('SQE+qp/Schindler 2021 (CCD_gen)'));
  });

  it('a structure whose file carries none: no section, nothing loaded', async () => {
    await open(hemeCif());
    expect(inspector().textContent).not.toContain('Charges');
    expect(state()).toBe('stub');
  });
});
