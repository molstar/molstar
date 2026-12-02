// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { until as waitUntil } from '@molstar/test-harness/wait';
import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { flush } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import { picksStar } from '@molstar/struct-plugin/testing';
import { defaultPlugin, microtasks, mountViewer } from './fixture.js';

// A particle list as Scene draws it (viewer › Particles), over a real plugin and the real shell, on 200 picks made in
// code: its row, its inspector from its chunk (the facts as plain rows, Targets with the picked target's source field,
// the source form), a target's source set from the field as one step; its failed target's mark (EC-373). Named apart
// from the particle suites (their memory rule).

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
});
afterAll(async () => {
  await plugin?.dispose();
});

type Mounted = Awaited<ReturnType<typeof mountViewer>>;
let m: Mounted | undefined;
afterEach(async () => {
  await m?.close();
  m = undefined;
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.settle();
});

const settle = async () => {
  await (m ? m.viewer.settle() : plugin.settle());
  // turns, not a condition: this helper settles whatever the test did (no one thing to wait on); the lazy chunks are
  // preloaded by the fixture, so these only let the mount and the reads follow
  for (let i = 0; i < 4; i++) {
    await new Promise((r) => setTimeout(r, 0));
    await microtasks();
  }
};
const scene = () => m!.el.querySelector('[data-msui-view="core.tab.scene"]') as HTMLElement;
const rows = () => [...scene().querySelectorAll<HTMLElement>('[role="treeitem"]')];
const inspector = () => scene().querySelector('[data-scene-inspector]') as HTMLElement;
async function until(found: () => unknown) {
  // waited on, a busy machine's budget (a wait is a generous budget: CI is slower than a laptop), not 3 s
  await waitUntil(
    () => {
      flush();
      expect(found()).toBeTruthy();
    },
    { timeout: 60_000, interval: 5 },
  );
}

describe('a particle list in Scene', () => {
  it('its row; its inspector: facts, Targets and the source field, the source form; Set is one step', async () => {
    // as data: jsdom's `File` is not one the engine reads (the fixture's note)
    const r = await plugin.api.data.loadData(
      { data: picksStar(200), format: 'relion_star_particles' },
      { origin: 'host' },
    );
    if (!r.ok) throw new Error(r.message);
    const ref = r.value!.made.find((x) => x.kind === 'particles')!.ref;
    m = await mountViewer(plugin);
    await m.viewer.run('view.open', { view: 'scene' });
    await settle();
    const label = plugin.models.scene.get(ref)!.label;
    await until(() => rows().some((x) => x.textContent?.includes('200 particles')));
    const list = rows().find((x) => x.textContent?.startsWith(label))!;
    expect(list.textContent).toContain('200 particles · 1 target');
    list.click();
    flush();
    await until(() => inspector().querySelector('[data-particle-facts]'));
    const text = inspector().textContent ?? '';
    expect(text).toContain('Particles');
    expect(text).toContain('RELION STAR');
    expect(text).toContain('Targets');
    await until(() => inspector().querySelector('[data-particle-section="source"]'));
    // one target: only its field (named by its source once set)
    const field = inspector().querySelector<HTMLInputElement>('input[aria-label^="Target source"]')!;
    expect(field.placeholder).toBe('PDB id or URL');
    field.value = 'fixture:gone.cif';
    field.dispatchEvent(new Event('input', { bubbles: true }));
    const steps = plugin.models.history.steps.value.length;
    const set = [...inspector().querySelectorAll<HTMLButtonElement>('button')].find((b) => b.textContent === 'Set')!;
    set.click();
    await settle();
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    // the source not read: its line says so, the list's row carries the mark with why (EC-373)
    await until(() => inspector().textContent?.includes('Not read from'));
    const failed = inspector().querySelector<HTMLElement>('[data-target="0"]')!;
    // its line says why (its source not read), not "failed"
    expect(failed.textContent).toContain('Not read from fixture:gone.cif');
    expect(failed.textContent).not.toContain('failed');
    expect(failed.dataset.tip).toMatch(/not read from fixture:/);
    const mark = rows()
      .find((x) => x.textContent?.startsWith(label))!
      .querySelector<HTMLElement>('[data-tip*="not read"]');
    expect(mark).not.toBeNull();
  });
});
