// @vitest-environment jsdom
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { flush } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import { loadGroupInspectors } from '../views/sequence/sequence-band.js';
import { defaultPlugin, microtasks, mountViewer } from './fixture.js';

// The frames in the viewer (viewer › Trajectory): the frame row in Scene (the frames' row in its text column), its
// inspector (Mode, Seconds per pass), and over the canvas the playing frames' chip while their row is on screen, the
// full bar (the row's actions: the playback options' menu) when not.

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
  await loadGroupInspectors();
});
afterAll(async () => {
  await plugin?.dispose();
});

type Mounted = Awaited<ReturnType<typeof mountViewer>>;
let m: Mounted | undefined;
afterEach(async () => {
  await plugin.commands.run('trajectory.stop');
  await m?.close();
  m = undefined;
  document.querySelectorAll('[role="menu"]').forEach((e) => e.remove());
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.settle();
});

const file = (name: string) => ({
  name: name.split('/').pop()!,
  bytes: new Uint8Array(readFileSync(resolve(import.meta.dirname, '../../../../../data/examples', name))),
});

async function open() {
  const r = await plugin.api.data.loadTrajectory({
    model: { file: file('trajectory/protein.pdb') },
    coordinates: { file: file('trajectory/protein.dcd') },
  });
  if (!r.ok) throw new Error(r.message);
  await plugin.settle();
  m = await mountViewer(plugin);
  await m.viewer.run('view.open', { view: 'scene' });
  await settle();
  return r.value.structures[0];
}

const settle = async () => {
  await (m ? m.viewer.settle() : plugin.settle({ frames: false }));
  await microtasks(8);
};
const scene = () => m!.el.querySelector('[data-msui-view="core.tab.scene"]') as HTMLElement;
const frameRow = () =>
  [...scene().querySelectorAll<HTMLElement>('[role="treeitem"]')].find((r) =>
    r.querySelector('[role="group"] input[type="range"]'),
  );
const chip = () => m!.el.querySelector('[data-frames-chip]');
const bar = () =>
  [...m!.el.querySelectorAll<HTMLElement>('section [role="group"] button')].find(
    (b) => b.title === 'Playback options' || b.getAttribute('aria-label') === 'Playback options',
  ) ?? null;

describe('the frames in the viewer', () => {
  it("the frame row: the frames' row in Scene; a pick, its inspector with Mode and Seconds per pass", async () => {
    await open();
    const row = frameRow()!;
    expect(row).toBeDefined();
    expect(row.querySelector('[role="group"]')?.textContent).toMatch(/1 \/ \d+/);
    row.click();
    flush();
    await settle();
    const i = scene().querySelector('[data-scene-inspector]') as HTMLElement;
    expect(i.textContent).toContain('Model 1 of');
    expect(i.textContent).toContain('Mode');
    expect(i.textContent).toContain('Seconds per pass');
  });

  it('playing: a chip while Scene shows its row; the full bar in the corner when not, its options a menu', async () => {
    const s = await open();
    await m!.viewer.run('trajectory.play', { structure: s });
    await settle();
    expect(chip()?.textContent).toMatch(/Model \d+ of \d+/);
    expect(bar()).toBeNull();
    // another panel: the row is off screen, the bar takes the corner, the chip goes
    await m!.viewer.run('view.open', { view: 'home' });
    await settle();
    expect(m!.viewer.stage.row.value.includes('trajectory')).toBe(false);
    const options = bar() as HTMLElement;
    expect(options).not.toBeNull();
    options.click();
    flush();
    const menu = document.querySelector('[role="menu"]')!;
    expect([...menu.querySelectorAll('[role="menuitemradio"]')].map((e) => e.textContent?.trim())).toEqual([
      'Loop',
      'Palindrome',
      'Once',
    ]);
    // stopped: no chip, no bar
    await m!.viewer.run('trajectory.stop');
    await settle();
    expect(bar()).toBeNull();
    expect(m!.viewer.stage.row.value.includes('trajectory')).toBe(false);
  });
});
