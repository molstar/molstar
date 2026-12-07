// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { until as waitUntil } from '@molstar/test-harness/wait';
import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { flush, flushFrame } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import { ccp4Map } from '@molstar/struct-plugin/testing';
import { defaultPlugin, load1cbs, microtasks, mountViewer } from './fixture.js';

// The volume rows and inspectors as Scene draws them (viewer › Volume), over a real plugin and the real shell: the
// rows' type, level and color mark; a representation's inspector (Show as, the swatches, Opacity, the level over the
// histogram with its row, the full form), loaded from its chunk on the first open; a map's facts; the Density form.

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
  expect(document.body.querySelectorAll('[role="dialog"]')).toHaveLength(0);
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.settle();
});

const settle = async () => {
  await (m ? m.viewer.settle() : plugin.settle());
  // the chunk's import, the node's read
  // turns, not a condition: this helper settles whatever the test did (no one thing to wait on); the lazy chunks are
  // preloaded by the fixture, so these only let the mount and the reads follow
  for (let i = 0; i < 4; i++) {
    await new Promise((r) => setTimeout(r, 0));
    await microtasks();
  }
};
const scene = () => m!.el.querySelector('[data-msui-view="core.tab.scene"]') as HTMLElement;
const rows = () => [...scene().querySelectorAll<HTMLElement>('[role="treeitem"]')];
const row = (text: string) => rows().find((r) => (r.textContent ?? '').startsWith(text))!;
const inspector = () => scene().querySelector('[data-scene-inspector]') as HTMLElement;
const click = async (el: HTMLElement) => {
  el.click();
  flush();
  await settle();
};

/** The chunk loaded (its first import compiles it: a while in the test's module runner). */
async function until(found: () => unknown) {
  // waited on, a busy machine's budget (a wait is a generous budget: CI is slower than a laptop), not 2 s
  await waitUntil(
    () => {
      flush();
      expect(found()).toBeTruthy();
    },
    { timeout: 60_000, interval: 5 },
  );
}

async function open() {
  m = await mountViewer(plugin);
  await m.viewer.run('view.open', { view: 'scene' });
  await settle();
}

describe('volume rows and inspectors', () => {
  it("a representation's row: its type, level and color mark; its inspector from the chunk: Show as, the level", async () => {
    const r = await plugin.api.data.loadVolume({ file: ccp4Map('blob.ccp4') }, { origin: 'host' });
    if (!r.ok) throw new Error(r.message);
    await open();
    // the rows' chunk loaded: a representation is named by its type
    // and its level once the volume's levels are read (a row's label comes first; the level follows a tick later)
    await until(() => row('Isosurface')?.textContent?.includes('1.50 σ'));
    const repr = row('Isosurface');
    expect(repr.textContent).toContain('1.50 σ');
    expect(repr.querySelector('[role="img"][aria-label="Color of Isosurface"]')).not.toBeNull();
    await click(repr);
    await until(() => inspector().querySelector('[data-volume-level]'));
    const text = inspector().textContent!;
    // the title is its type; its kind muted
    expect(text.startsWith('Isosurface')).toBe(true);
    expect(text).toContain('Representation');
    expect(text).toContain('Show as');
    expect(inspector().querySelector('[role="radio"][aria-label="Direct Volume"]')).not.toBeNull();
    expect(text).toContain('Opacity');
    // the level: the histogram with its marker (a slider), its row with the color tile and the field
    expect(inspector().querySelector('[role="slider"]')).not.toBeNull();
    const level = inspector().querySelector<HTMLElement>('[data-volume-level]')!;
    expect(level.querySelector('button[aria-haspopup="dialog"]')).not.toBeNull();
    expect(level.querySelector<HTMLInputElement>('input[aria-label="Level"]')!.value).toBe('1.5');
    // then the full form
    expect(text).toContain('Color theme');
    // the tile opens the color picker in place
    await click(level.querySelector<HTMLElement>('button[aria-haspopup="dialog"]')!);
    expect(document.body.querySelector('[role="dialog"][aria-label="Color"]')).not.toBeNull();
    document.body
      .querySelector<HTMLElement>('[role="dialog"][aria-label="Color"]')!
      .dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    flush();
    await settle();
    // the map's row: its facts in its inspector
    await click(row('blob.ccp4'));
    await until(() => inspector().querySelector('[data-volume-facts]'));
    expect(inspector().querySelector('[data-volume-facts]')!.textContent).toMatch(/^9 × 9 × 9 · 1\.78 Å · σ /);
  });

  it("a structure's Density: offered under Extras; picked, its streaming form says it is off, with Stream density", async () => {
    await load1cbs(plugin);
    await open();
    // Extras, open by default (viewer › Scene › Extras)
    await until(() => row('Extras'));
    await until(() => row('Density'));
    const density = row('Density');
    expect(density.textContent).toContain('off');
    await click(density);
    await until(() => inspector().textContent?.includes('Streaming is off.'));
    const text = inspector().textContent!;
    expect(text).toContain('Density streaming');
    expect(text).toContain('Streaming is off.');
    // the header's eye: Scene's, named by its thing, not pressed while off
    const eye = inspector().querySelector<HTMLButtonElement>('[data-eye]')!;
    expect(eye.getAttribute('aria-label')).toBe('Visibility of Density');
    expect(eye.getAttribute('aria-pressed')).toBe('false');
    expect([...inspector().querySelectorAll('button')].some((b) => b.textContent?.trim() === 'Stream density')).toBe(
      true,
    );
  });
});

describe('scrubbing a level (viewer › Volume › Inspector)', () => {
  it("a map's level: the marker dragged on the histogram moves the level live, one step at the release", async () => {
    const r = await plugin.api.data.loadVolume({ file: ccp4Map('blob.ccp4') }, { origin: 'host' });
    if (!r.ok) throw new Error(r.message);
    await open();
    await until(() => row('Isosurface')?.textContent?.includes('1.50 σ'));
    await click(row('Isosurface'));
    await until(() => inspector().querySelector('[data-volume-level]'));
    const field = () => inspector().querySelector<HTMLInputElement>('[data-volume-level] input[aria-label="Level"]')!;
    const slider = () => inspector().querySelector<HTMLElement>('[role="slider"]')!;
    const plot = inspector().querySelector<HTMLElement>('[role="slider"]')!.closest('section')!
      .children[1] as HTMLElement;
    plot.getBoundingClientRect = () => ({ left: 0, top: 0, width: 200, height: 48 }) as DOMRect;
    const at = (type: string, x: number) =>
      plot.dispatchEvent(
        new PointerEvent(type, {
          bubbles: true,
          cancelable: true,
          clientX: x,
          clientY: 10,
          button: 0,
          buttons: 1,
          pointerId: 1,
        }),
      );
    const steps = plugin.models.history.steps.value.length;
    at('pointerdown', 150);
    await settle();
    const first = field().value;
    at('pointermove', 160);
    flushFrame();
    // a transaction on the node's level (`cell:<ref>/type:isosurface/isoValue`): every reader of the node's params
    // (Scene's full form, an agent's `scene.read-node`) has the dragged value in this flush
    const held = [...plugin.commands.transactions.optimistic.keys()].find((k) =>
      k.endsWith('/type:isosurface/isoValue'),
    );
    expect(held).toBeDefined();
    const ref = held!.slice('cell:'.length, held!.indexOf('/'));
    const read = (await plugin.commands.run('scene.read-node', { node: ref })) as unknown as {
      value: { params: { type: { params: { isoValue: { relativeValue: number } } } } };
    };
    expect(read.value.params.type.params.isoValue).toEqual(plugin.commands.transactions.optimistic.get(held!));
    await settle();
    // the same control, still dragging: the field moved with the marker
    expect(plot.isConnected).toBe(true);
    const second = field().value;
    expect(second).not.toBe(first);
    expect(Number(second)).toBeCloseTo(Number(slider().getAttribute('aria-valuenow')), 1);
    at('pointermove', 170);
    flushFrame();
    await settle();
    expect(field().value).not.toBe(second);
    at('pointerup', 170);
    await plugin.commands.transactions.idle();
    await settle();
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    expect(plugin.commands.transactions.pending.value).toBe(0);
  });

  it("a map's level typed in its row: one step, the marker with it; read in the unit chosen", async () => {
    const r = await plugin.api.data.loadVolume({ file: ccp4Map('blob.ccp4') }, { origin: 'host' });
    if (!r.ok) throw new Error(r.message);
    await open();
    await until(() => row('Isosurface')?.textContent?.includes('1.50 σ'));
    await click(row('Isosurface'));
    await until(() => inspector().querySelector('[data-volume-level]'));
    const level = () => inspector().querySelector<HTMLElement>('[data-volume-level]')!;
    const field = () => level().querySelector<HTMLInputElement>('input[aria-label="Level"]')!;
    const slider = () => inspector().querySelector<HTMLElement>('[role="slider"]')!;
    const steps = plugin.models.history.steps.value.length;
    field().focus();
    field().value = '2';
    field().dispatchEvent(new Event('input', { bubbles: true }));
    field().dispatchEvent(new KeyboardEvent('keydown', { key: 'Enter', bubbles: true, cancelable: true }));
    flush();
    await settle();
    await until(() => slider().getAttribute('aria-valuenow') === '2');
    expect(field().value).toBe('2');
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    // in map units: the field in them, σ in the row's description
    inspector().querySelector<HTMLElement>('[role="radio"][aria-label="Absolute values"]')!.click();
    flush();
    expect(field().value).not.toBe('2');
    expect(level().textContent).toContain('2.00 σ');
  });

  it('a release a control stops still ends the gesture: the next edit is a step of its own', async () => {
    const r = await plugin.api.data.loadVolume({ file: ccp4Map('blob.ccp4') }, { origin: 'host' });
    if (!r.ok) throw new Error(r.message);
    await open();
    await until(() => row('Isosurface')?.textContent?.includes('1.50 σ'));
    await click(row('Isosurface'));
    await until(() => inspector().querySelector('[data-volume-level]'));
    const field = () => inspector().querySelector<HTMLInputElement>('[data-volume-level] input[aria-label="Level"]')!;
    const plot = inspector().querySelector<HTMLElement>('[role="slider"]')!.closest('section')!
      .children[1] as HTMLElement;
    plot.getBoundingClientRect = () => ({ left: 0, top: 0, width: 200, height: 48 }) as DOMRect;
    // a control that keeps its release to itself
    plot.addEventListener('pointerup', (e) => e.stopPropagation());
    const at = (type: string, x: number) =>
      plot.dispatchEvent(
        new PointerEvent(type, { bubbles: true, cancelable: true, clientX: x, clientY: 10, buttons: 1, pointerId: 1 }),
      );
    const steps = plugin.models.history.steps.value.length;
    at('pointerdown', 150);
    at('pointermove', 160);
    flushFrame();
    at('pointerup', 170);
    await settle();
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    // a typed level after it: its own step, not the drag's
    field().focus();
    field().value = '0.5';
    field().dispatchEvent(new Event('input', { bubbles: true }));
    field().dispatchEvent(new KeyboardEvent('keydown', { key: 'Enter', bubbles: true, cancelable: true }));
    flush();
    await settle();
    expect(plugin.models.history.steps.value.length).toBe(steps + 2);
  });
});
