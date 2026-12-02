// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Selection's Clipping section over a real plugin and the real shell (viewer › Selection › Clipping): its kinds (the
// core tasks), a cut's row and editor (F-CLIP-2), and the handles living with the section (F-CLIP-3); each entry
// through its command.

import { derive } from '@molstar/core/reactive';
import { flushFrame } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { loadSelectionPanel } from '../views/selection/selection-tab.js';
import { defaultPlugin, fakeFont, load1cbs, microtasks, mountViewer } from './fixture.js';

let plugin: StructPlugin;
let realFont: () => void;
beforeAll(async () => {
  // a measurement's label is made, not looked at
  realFont = fakeFont();
  plugin = await defaultPlugin();
  await load1cbs(plugin);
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
  await plugin.api.tool.clear();
  await plugin.api.selection.clear();
  await plugin.api.selection.setMode({ mode: 'interact' });
  await plugin.settle();
});

// the viewer's settle: the plugin's, and the kept layout's pending write written now (viewer › Layout), never later
// from its timer inside another test
const settle = async () => {
  await (m ? m.viewer.settle() : plugin.settle());
  await microtasks();
};

async function open(options?: Parameters<typeof mountViewer>[2]) {
  // one subscription at a time (a test that opens several viewers leaves none behind)
  stop?.();
  m = await mountViewer(plugin, undefined, options);
  // the views' runs; not the kept layout's write (`settings.set` a debounce after a layout change, landing inside a
  // later test when the machine is slow)
  const sub = plugin.events.command.subscribe((e) => {
    if (!(e.id === 'settings.set' && (e.args as { area?: string }).area === 'layout'))
      ran.push({ id: e.id, args: e.args });
  });
  stop = () => sub.unsubscribe();
  // the panel is a chunk (viewer › Selection): loaded ahead, so it mounts at the open
  await loadSelectionPanel();
  await m.viewer.run('view.open', { view: 'selection' });
  await settle();
  return m;
}

const panel = () => m!.el.querySelector('[data-msui-view="core.tab.selection"]') as HTMLElement;
const section = (id: string) => panel().querySelector(`[data-section="${id}"]`) as HTMLElement;
const buttons = (root: Element) => [...root.querySelectorAll<HTMLButtonElement>('button')];
const button = (root: Element, text: string) =>
  buttons(root).find(
    (b) => b.textContent?.trim() === text || b.getAttribute('aria-label') === text || b.dataset.tip === text,
  )!;

/** Cut's action (Through the middle, Around the selection, Draw), and its shape strip's option by name. */
const kind = (id: string) =>
  section('clipping').querySelector<HTMLElement>(`[role=toolbar][aria-label="Cut"] [data-action="${id}"]`)!;
const shape = (name: string) =>
  section('clipping')
    .querySelector<HTMLElement>(`[role=radiogroup][aria-label="Shape"] [role=radio][aria-label="${name}"]`)!
    .click();

describe('the Clipping section (F-CLIP-2, viewer › Selection › Clipping)', () => {
  it('Front away: a plane through the selection, kept whole, active (its editor open, the clip tool’s chip), its row’s toggles', async () => {
    await plugin.api.selection.set({ target: 'ligand' });
    await open();
    await m!.viewer.run('view.show-section', { view: 'core.tab.selection', section: 'clipping' });
    await settle();
    // Cut: the shape strip once, then where it goes as actions; no Apply
    expect(
      [...section('clipping').querySelectorAll<HTMLElement>('[role=toolbar][aria-label="Cut"] [data-action]')].map(
        (k) => k.dataset.action,
      ),
    ).toEqual(['middle', 'around', 'draw']);
    expect(
      [...section('clipping').querySelectorAll('[role=radiogroup][aria-label="Shape"] [role=radio]')].map((o) =>
        o.getAttribute('aria-label'),
      ),
    ).toEqual(['Plane', 'Sphere', 'Box', 'Cylinder', 'Cone']);
    expect(button(section('clipping'), 'Apply')).toBeUndefined();
    kind('middle').click();
    await settle();
    await settle();
    expect(ran.find((r) => r.id === 'clipping.add')?.args).toEqual({ target: 'selection', keepWhole: true });
    const row = section('clipping').querySelector('[data-cut]') as HTMLElement;
    expect(row.textContent).toContain('Plane 1');
    // active: its editor (the flip, the folds; no shape switch: an added cut keeps its shape), the clip tool's chip
    expect(section('clipping').querySelectorAll('[aria-label="Shape"]')).toHaveLength(1);
    expect(row.parentElement!.querySelector('[aria-label="Shape"]')).toBeNull();
    expect(section('clipping').textContent).toContain('Cut away the other side');
    expect(section('clipping').textContent).toContain('Position and size');
    const chip = m!.el.querySelector('[data-tool-chip]') as HTMLElement;
    expect(chip.querySelector('strong')?.textContent).toBe('Clip');
    // drawn in the scene: a labelled switch in its options, not a row icon (the row: Options and Remove), then removed
    expect(
      [...row.querySelector('.msui-row')!.querySelectorAll('button')].map((b) => b.getAttribute('aria-label')),
    ).toEqual(['Options', 'Remove the cut']);
    const show = row.querySelector<HTMLElement>('[role=switch][aria-label="Show the plane"]')!;
    expect(show.getAttribute('aria-checked')).toBe('false');
    show.click();
    await settle();
    await settle();
    expect(ran.some((r) => r.id === 'clipping.show-cut')).toBe(true);
    expect(
      section('clipping').querySelector('[role=switch][aria-label="Show the plane"]')?.getAttribute('aria-checked'),
    ).toBe('true');
    expect(section('clipping').textContent).toContain('Settings');
    const again = section('clipping').querySelector('[data-cut]') as HTMLElement;
    button(again, 'Remove the cut').click();
    await settle();
    await settle();
    expect(section('clipping').querySelector('[data-cut]')).toBeNull();
    // a press on a row's button never opens or closes its editor
    expect(ran.map((r) => r.id).filter((id) => id.startsWith('tool') || id === 'clipping.remove')).toEqual([
      'tool.set',
      'tool.clear',
      'clipping.remove',
    ]);
    expect(plugin.models.tool.value).toBeUndefined();
  });
});

describe('the Clipping section’s core tasks (F-CLIP-2, viewer › Selection › Clipping)', () => {
  afterEach(async () => {
    await plugin.api.tool.clear();
    await plugin.api.clipping.clear();
  });

  it('a slab through everything: one press, a box keeping its inside, its depth unfolded; flip', async () => {
    await open();
    await m!.viewer.run('view.show-section', { view: 'core.tab.selection', section: 'clipping' });
    await settle();
    // Around the selection needs a selection: greyed, saying so
    expect(kind('around').getAttribute('aria-disabled')).toBe('true');
    expect(kind('around').getAttribute('aria-description')).toContain('needs a selection');
    kind('around').click();
    await settle();
    expect(ran.some((r) => r.id === 'clipping.add')).toBe(false);
    // a box through the middle: the slab
    shape('Box');
    kind('middle').click();
    await settle();
    await settle();
    expect(ran.find((r) => r.id === 'clipping.add')?.args).toEqual({
      everything: true,
      place: 'slab',
      params: { shape: 'cube' },
    });
    const row = section('clipping').querySelector('[data-cut]') as HTMLElement;
    expect(row.textContent).toContain('Box 1');
    expect(section('clipping').textContent).toContain('Depth (Å)');
    expect(plugin.models.clipping.active.value).toBeDefined();
    // flip: the box cuts its inside away instead
    button(section('clipping'), 'Cut away the outside instead').click();
    await settle();
    await settle();
    expect((await plugin.api.clipping.list()).value![0].invert).toBe(false);
  });

  it('Depth scrubbed: the same slider through every move, every reader of the cut sees each value, one step', async () => {
    await open();
    await m!.viewer.run('view.show-section', { view: 'core.tab.selection', section: 'clipping' });
    await settle();
    shape('Box');
    kind('middle').click();
    await settle();
    await settle();
    const row = section('clipping').querySelector('[data-cut]') as HTMLElement;
    const depth = () => section('clipping').querySelector<HTMLInputElement>('input[type=range]')!;
    const range = depth();
    const ref = row.dataset.cut!;
    // a second reader of the cut's depth (the handles, an agent read `models.clipping.cuts`)
    const seen: number[] = [];
    const stop = derive(plugin.models.clipping.cuts, (cs) => cs.find((c) => c.ref === ref)?.scale[1]).listen(
      (v) => v !== undefined && seen.push(+v.toFixed(1)),
    );
    const steps = plugin.models.history.steps.value.length;
    range.dispatchEvent(new Event('pointerdown', { bubbles: true }));
    for (const v of ['20', '30', '40']) {
      range.value = v;
      range.dispatchEvent(new Event('input', { bubbles: true }));
      // the slider sets on its frame: in that flush every reader has it, before any run ended
      flushFrame();
      expect(seen.at(-1)).toBe(+v);
      await settle();
      // the row and its slider kept
      expect(depth()).toBe(range);
      expect(section('clipping').querySelector('[data-cut]')).toBe(row);
    }
    range.dispatchEvent(new Event('pointerup', { bubbles: true }));
    range.dispatchEvent(new Event('change', { bubbles: true }));
    await plugin.commands.transactions.idle();
    await settle();
    expect(depth()).toBe(range);
    expect(range.value).toBe('40');
    expect((await plugin.api.clipping.list()).value![0].scale[1]).toBeCloseTo(40, 4);
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    stop();
  });

  it('Representations: None mid-choice shown, refused at close with its reason beside the field; no step', async () => {
    await open();
    await m!.viewer.run('view.show-section', { view: 'core.tab.selection', section: 'clipping' });
    await settle();
    shape('Box');
    kind('middle').click();
    await settle();
    await settle();
    const before = (await plugin.api.clipping.list()).value![0].representations;
    const steps = plugin.models.history.steps.value.length;
    const field = section('clipping').querySelector<HTMLButtonElement>('[aria-haspopup=dialog]')!;
    field.click();
    // the checklist's dialog is a dynamic import at its first open (ui's multi-select-dialog)
    await vi.waitFor(
      async () => {
        await settle();
        if (!document.querySelector('[role=dialog] [role=option]')) throw new Error('not yet');
      },
      { timeout: 10_000, interval: 0 },
    );
    const checked = () => [...document.querySelectorAll<HTMLElement>('[role=option][aria-selected=true]')];
    for (const o of checked()) o.click();
    await settle();
    expect(checked()).toEqual([]);
    field.click();
    await plugin.commands.transactions.idle();
    await settle();
    expect(section('clipping').textContent).toContain('That is all the cut is on: remove the cut instead');
    expect((await plugin.api.clipping.list()).value![0].representations).toEqual(before);
    expect(plugin.models.history.steps.value.length).toBe(steps);
  });

  it('around the selection: a sphere keeping the ligand’s pocket', async () => {
    await plugin.api.selection.set({ target: 'ligand' });
    await open();
    await m!.viewer.run('view.show-section', { view: 'core.tab.selection', section: 'clipping' });
    await settle();
    // a plane has no inside: around greyed until a closed shape is picked
    expect(kind('around').getAttribute('aria-disabled')).toBe('true');
    shape('Sphere');
    await settle();
    expect(kind('around').getAttribute('aria-disabled')).not.toBe('true');
    kind('around').click();
    await settle();
    await settle();
    // around keeps its inside already: never kept whole on top
    expect(ran.find((r) => r.id === 'clipping.add')?.args).toEqual({
      target: 'selection',
      place: 'around',
      params: { shape: 'sphere' },
    });
    expect((await plugin.api.clipping.list()).value![0]).toMatchObject({ shape: 'sphere', invert: true });
    expect(section('clipping').textContent).toContain('Diameter (Å)');
  });
});

describe('the handles end with the section (F-CLIP-3, viewer › Selection › Clipping)', () => {
  // a cut through the ligand, active with the section shown: its handles on (the clip tool, `models.clipping.active`)
  const cutShown = async () => {
    await plugin.api.selection.set({ target: 'ligand' });
    await open();
    await m!.viewer.run('view.show-section', { view: 'core.tab.selection', section: 'clipping' });
    await settle();
    const ref = (await plugin.api.clipping.add({ target: 'selection' })).value!.ref;
    await plugin.api.tool.set({ tool: 'clip', args: { ref } });
    await settle();
    await settle();
    expect(plugin.models.clipping.active.value).toBe(ref);
    return ref;
  };
  const handles = () => plugin.models.clipping.active.value;
  // the cut stays applied whichever way the handles went
  const applied = async (ref: string) =>
    expect((await plugin.api.clipping.list()).value!.map((c) => c.ref)).toContain(ref);
  afterEach(async () => {
    await plugin.api.tool.clear();
    await plugin.api.clipping.clear();
  });

  it('folded: the handles go, the cut stays; opened again, they come back', async () => {
    const ref = await cutShown();
    section('clipping').querySelector<HTMLButtonElement>('button[aria-expanded]')!.click();
    await settle();
    await settle();
    expect(handles()).toBeUndefined();
    expect(plugin.models.tool.value).toBeUndefined();
    await applied(ref);
    section('clipping').querySelector<HTMLButtonElement>('button[aria-expanded]')!.click();
    await settle();
    await settle();
    expect(handles()).toBe(ref);
  });

  it('another section opened (one at a time) ends them', async () => {
    const ref = await cutShown();
    await m!.viewer.run('view.show-section', { view: 'core.tab.selection', section: 'color' });
    await settle();
    await settle();
    expect(handles()).toBeUndefined();
    await applied(ref);
  });

  it('another tab ends them; back on Selection they come back', async () => {
    const ref = await cutShown();
    await m!.viewer.run('view.open', { view: 'scene' });
    await settle();
    await settle();
    expect(handles()).toBeUndefined();
    await applied(ref);
    await m!.viewer.run('view.open', { view: 'selection' });
    await settle();
    await settle();
    expect(handles()).toBe(ref);
  });

  it('the panel closed (Expand) ends them', async () => {
    const ref = await cutShown();
    await m!.viewer.run('view.expand', { on: true });
    await settle();
    await settle();
    expect(handles()).toBeUndefined();
    await applied(ref);
    await m!.viewer.run('view.expand', { on: false });
    await settle();
  });

  it('another tool, Esc or Done end them for good: shown again, none come back', async () => {
    for (const end of [
      () => plugin.api.tool.set({ tool: 'measure' }),
      () => plugin.api.tool.escape(),
      () => plugin.api.tool.clear(),
    ]) {
      const ref = await cutShown();
      await end();
      await settle();
      expect(plugin.models.tool.value?.id).not.toBe('clip');
      await applied(ref);
      await plugin.api.tool.clear();
      await m!.viewer.run('view.open', { view: 'scene' });
      await settle();
      await m!.viewer.run('view.open', { view: 'selection' });
      await settle();
      await settle();
      expect(handles()).toBeUndefined();
      await plugin.api.clipping.clear();
      await m!.close();
      m = undefined;
    }
  });

  it('the clip tool turned on while the section is hidden opens it', async () => {
    await open();
    const ref = (await plugin.api.clipping.add({ everything: true })).value!.ref;
    await m!.viewer.run('view.open', { view: 'scene' });
    await settle();
    await plugin.api.tool.set({ tool: 'clip', args: { ref } });
    await settle();
    await settle();
    expect(m!.el.querySelector('[data-msui-view="core.tab.selection"]')).not.toBeNull();
    expect(section('clipping').querySelector('[data-cut]')).not.toBeNull();
    expect(handles()).toBe(ref);
  });
});
