// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { flush } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import { framesSimularium } from '@molstar/struct-plugin/testing';
import { defaultPlugin, microtasks, mountViewer } from './fixture.js';

// A particle list's frames in the viewer (viewer › Particles › Frames), as a structure's (viewer › Trajectory): the
// frame row in Scene (the frames' row, "Frame"), and over the canvas the playing list's chip while its row is on
// screen, the full bar in the corner when not (its mode a menu: `particles.set-options`). A 30-sphere trajectory made
// in code; named apart from the particle suites (their memory rule).

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
});
afterAll(async () => {
  await plugin?.dispose();
});

type Mounted = Awaited<ReturnType<typeof mountViewer>>;
let m: Mounted | undefined;
let list = '';
afterEach(async () => {
  if (list) await plugin.commands.run('particles.stop', { ref: list });
  await m?.close();
  m = undefined;
  document.querySelectorAll('[role="menu"]').forEach((e) => e.remove());
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.settle();
});

const settle = async () => {
  await (m ? m.viewer.settle() : plugin.settle({ frames: false }));
  for (let i = 0; i < 3; i++) {
    await new Promise((r) => setTimeout(r, 0));
    await microtasks();
  }
};
async function until(found: () => unknown) {
  await vi.waitFor(
    () => {
      if (!found()) throw new Error('not yet');
    },
    { timeout: 10_000, interval: 0 },
  );
  flush();
  expect(found()).toBeTruthy();
}

async function open() {
  const r = await plugin.api.data.loadData(
    { data: new Uint8Array(Buffer.from(framesSimularium(30, 4))), format: 'simularium_particles' },
    { origin: 'host' },
  );
  if (!r.ok) throw new Error(r.message);
  list = r.value!.made.find((x) => x.kind === 'particles')!.ref;
  await plugin.settle();
  m = await mountViewer(plugin);
  await m.viewer.run('view.open', { view: 'scene' });
  await settle();
}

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

describe("a particle list's frames in the viewer", () => {
  it("the frame row: the frames' row in Scene, its frames called Frame", async () => {
    await open();
    await until(frameRow);
    expect(frameRow()!.querySelector('[role="group"]')?.textContent).toMatch(/1 \/ 4/);
  });

  it('playing: a chip while Scene shows its row; the full bar in the corner when not, its mode a menu', async () => {
    await open();
    await m!.viewer.run('particles.play', { ref: list });
    await settle();
    await until(chip);
    expect(chip()?.textContent).toMatch(/Frame \d+ of 4/);
    expect(bar()).toBeNull();
    // another panel: the row is off screen, the bar takes the corner, the chip goes
    await m!.viewer.run('view.open', { view: 'home' });
    await settle();
    expect(m!.viewer.stage.row.value.includes('trajectory')).toBe(false);
    await until(bar);
    (bar() as HTMLElement).click();
    flush();
    await until(() => document.querySelector('[role="menu"]'));
    const menu = document.querySelector('[role="menu"]')!;
    const items = [...menu.querySelectorAll<HTMLElement>('[role="menuitemradio"]')];
    expect(items.map((e) => e.textContent?.trim())).toEqual(['Loop', 'Palindrome', 'Once']);
    expect(items[0].getAttribute('aria-checked')).toBe('true');
    // stopped: no chip, no bar
    await m!.viewer.run('particles.stop', { ref: list });
    await settle();
    expect(bar()).toBeNull();
    expect(m!.viewer.stage.row.value.includes('trajectory')).toBe(false);
  });
});
