// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Selection panel's Move section over a real plugin and the real shell (viewer › Selection › Panel, Move); each
// entry through its command.

import type { StructPlugin } from '@molstar/struct-plugin';
import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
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
    for (let i = 0; i < 20 && !section('move').querySelector('[data-move-form]'); i++) await settle();
    const ref = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
    // one model: no list, its row and its numbers
    expect(section('move').querySelector('[data-move-models]')).toBeNull();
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
