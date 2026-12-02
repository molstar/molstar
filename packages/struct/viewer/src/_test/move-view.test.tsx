// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Selection panel's Move section over a real plugin and the real shell (viewer › Selection › Panel, Move); each
// entry through its command.

import { derive } from '@molstar/core/reactive';
import type { StructPlugin } from '@molstar/struct-plugin';
import { flushFrame } from '@molstar/ui/dom';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { defaultPlugin, load1cbs, microtasks, mountViewer } from './fixture.js';

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
  await load1cbs(plugin);
});
afterAll(async () => {
  await plugin?.dispose();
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
  await plugin.settle();
});

// the viewer's settle: the plugin's, and the kept layout's pending write written now (viewer › Layout)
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

describe('the Move section (viewer › Selection › Panel, Move)', () => {
  it('the model shown with Move by hand (the move tool, pressed), its numbers, Reset and Done; Scene’s Move… opens it', async () => {
    await open();
    await m!.viewer.run('view.show-section', { view: 'core.tab.selection', section: 'move' });
    // its model and view load the first time it opens (their own chunk)
    await vi.waitFor(
      async () => {
        await settle();
        if (!section('move').querySelector('[data-move-form]')) throw new Error('not yet');
      },
      { timeout: 10_000, interval: 0 },
    );
    const ref = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
    // one structure and its components: one compact picker (a select, its value the model shown), its numbers
    const picker = section('move').querySelector('[data-move-models]')!;
    expect(picker.querySelectorAll('button')).toHaveLength(1);
    expect(picker.textContent).toContain(plugin.models.scene.get(ref)!.label);
    expect(section('move').querySelector('[data-move-form]')!.textContent).toContain('Position');
    const byHand = button(section('move'), 'Move it by hand: drag its arrows and rings on the canvas · Esc stops');
    expect(byHand.getAttribute('aria-pressed')).toBe('false');
    byHand.click();
    await settle();
    expect(ran.filter((r) => r.id === 'tool.set').map((r) => r.args)).toEqual([{ tool: 'move', args: { ref } }]);
    expect(plugin.models.move.active.value?.ref).toBe(ref);
    expect(byHand.getAttribute('aria-pressed')).toBe('true');
    // Done from the keyboard: it goes with the mode, the focus to Move by hand first (never the body)
    const done = button(section('move'), 'Done');
    done.focus();
    done.click();
    await settle();
    expect(document.activeElement).toBe(byHand);
    expect(plugin.models.tool.value).toBeUndefined();
    expect(plugin.models.move.active.value).toBeUndefined();
    button(section('move'), 'Reset').click();
    await settle();
    expect(ran.some((r) => r.id === 'move.reset')).toBe(true);
    // Scene's Move…: the tool on and this section asked for
    await m!.viewer.run('view.show-section', { view: 'core.tab.selection', section: 'color' });
    await m!.viewer.run('tool.set', { tool: 'move', args: { ref } });
    await m!.viewer.run('view.show-section', { view: 'core.tab.selection', section: 'move' });
    await settle();
    expect(section('move').querySelector('[aria-expanded]')!.getAttribute('aria-expanded')).toBe('true');
    expect(byHand.getAttribute('aria-pressed')).toBe('true');
  });
});

describe('Move’s Turn scrubbed (viewer › Selection › Panel, Move; ui commands §4.8)', () => {
  it('the same slider through every move, every reader of the pose sees each value, one step at the release', async () => {
    await open();
    await m!.viewer.run('view.show-section', { view: 'core.tab.selection', section: 'move' });
    await vi.waitFor(
      async () => {
        await settle();
        if (!section('move').querySelector('[data-move-form]')) throw new Error('not yet');
      },
      { timeout: 10_000, interval: 0 },
    );
    const ref = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
    const turn = () => section('move').querySelector<HTMLInputElement>('[data-move-form] input[type=range]')!;
    const range = turn();
    const form = section('move').querySelector('[data-move-form]');
    // a second reader of the turn (the handles, an agent read `models.move.poses`)
    const seen: number[] = [];
    const stop = derive(plugin.models.move.poses, (ps) => ps.find((p) => p.ref === ref)?.pose.rotation.angle).listen(
      (v) => v !== undefined && seen.push(Math.round(v)),
    );
    const steps = plugin.models.history.steps.value.length;
    range.dispatchEvent(new Event('pointerdown', { bubbles: true }));
    for (const v of ['10', '20', '30']) {
      range.value = v;
      range.dispatchEvent(new Event('input', { bubbles: true }));
      flushFrame();
      expect(seen.at(-1)).toBe(+v);
      await settle();
      expect(turn()).toBe(range);
      expect(section('move').querySelector('[data-move-form]')).toBe(form);
    }
    range.dispatchEvent(new Event('pointerup', { bubbles: true }));
    range.dispatchEvent(new Event('change', { bubbles: true }));
    await plugin.commands.transactions.idle();
    await settle();
    expect(turn()).toBe(range);
    expect(range.value).toBe('30');
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    stop();
    await plugin.api.move.reset({ ref });
  });
});
