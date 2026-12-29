// @vitest-environment jsdom
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Where a key of the viewer goes (viewer › Command menu, Keys): the focus in it, in a text field, in the open menu, on
// the page's body after a press on the chrome, on the canvas or outside; one viewer of two. Escape's order is
// `escape-order.test.tsx`'s and `overlay-dismiss.test.tsx`'s; here, a field's edit before it.

import { Slider } from '@molstar/ui/components/field/slider';
import { flush, render } from '@molstar/ui/dom';
import { State } from '@molstar/core/reactive';
import type { StructPlugin } from '@molstar/struct-plugin';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { loadCommandMenu } from '../views/menu/menu-view.js';
import { loadSnapshotsPanel } from '../views/snapshots/snapshots-tab.js';
import { defaultPlugin, key, load1cbs, microtasks, mountViewer } from './fixture.js';

type Mounted = Awaited<ReturnType<typeof mountViewer>>;
let plugin: StructPlugin;
let m: Mounted;
const ran: string[] = [];
beforeAll(async () => {
  await Promise.all([loadCommandMenu(), loadSnapshotsPanel()]);
  plugin = await defaultPlugin();
  await load1cbs(plugin);
  m = await mountViewer(plugin);
  plugin.events.command.subscribe((e) => void ran.push(e.id));
});
afterAll(async () => {
  await m.close();
  await plugin.dispose();
});
afterEach(async () => {
  m.viewer.menu.close();
  await plugin.api.tool.clear();
  press(document.body);
  (document.activeElement as HTMLElement | null)?.blur();
  await settle();
  ran.length = 0;
});

const settle = async () => {
  await m.viewer.settle();
  await microtasks();
};
const Mod = { ctrlKey: true };
const menuOpen = () => !!m.viewer.menu.opened.value;
const press = (t: Element) =>
  t.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true, cancelable: true, composed: true }));
const chrome = () => m.el.querySelector<HTMLElement>('[data-msui-region]')!;
const canvas = () => m.el.querySelector<HTMLElement>('[data-msui-stage-canvas]')!;
/** A plain button. */
const buttonOf = (el: Element) =>
  [...el.querySelectorAll<HTMLElement>('button')].find(
    (b) => (b.getAttribute('aria-label') ?? b.dataset.tip) === 'Reset camera',
  )!;
const button = () => buttonOf(m.el);
const text = () => {
  const field = document.createElement('input');
  m.viewer.root.append(field);
  field.focus();
  return field;
};

describe('the focus inside the viewer', () => {
  it('a key of the keymap runs once and is prevented; one of no command goes on', async () => {
    button().focus();
    expect(key(button(), '?').defaultPrevented).toBe(true);
    await settle();
    expect(ran.filter((id) => id === 'help.show')).toHaveLength(1);
    expect(key(button(), 'j').defaultPrevented).toBe(false);
  });

  it('a text field keeps what types and its editing chords; mod+K is the viewer’s', async () => {
    const field = text();
    for (const k of ['?', 'm', 'f']) expect(key(field, k).defaultPrevented, k).toBe(false);
    for (const k of ['z', 'a', 'v']) expect(key(field, k, Mod).defaultPrevented, `mod+${k}`).toBe(false);
    await settle();
    expect(ran).toEqual([]);
    expect(key(field, 'k', Mod).defaultPrevented).toBe(true);
    await settle();
    expect(menuOpen()).toBe(true);
    field.remove();
  });

  it('with the menu open its keys are its own, wherever the focus is; its own key closes it', async () => {
    m.viewer.menu.open();
    flush();
    button().focus();
    expect(key(button(), '?').defaultPrevented).toBe(false);
    expect(key(button(), 's', Mod).defaultPrevented).toBe(false);
    await settle();
    expect(ran).toEqual([]);
    expect(key(button(), 'k', Mod).defaultPrevented).toBe(true);
    expect(menuOpen()).toBe(false);
  });

  it('a key something inside took is left', async () => {
    const field = text();
    field.addEventListener('keydown', (e) => e.preventDefault());
    key(field, 'k', Mod);
    await settle();
    expect(menuOpen()).toBe(false);
    field.remove();
  });
});

describe('M', () => {
  const measuring = () => plugin.models.tool.value?.id;

  it('turns the measure tool on from a scene row and a tab too; the arrows stay theirs', async () => {
    await m.viewer.run('view.open', { view: 'scene' });
    await settle();
    for (const at of ['[role="treeitem"]', '[role="tab"]']) {
      const part = m.el.querySelector<HTMLElement>(at)!;
      part.focus();
      expect(key(part, 'm').defaultPrevented, at).toBe(true);
      await settle();
      expect(measuring(), at).toBe('measure');
      await plugin.api.tool.clear();
    }
  });

  it('with nothing loaded says why, as its button does, and is not taken', async () => {
    const empty = await defaultPlugin();
    const other = await mountViewer(empty);
    const said: (string | undefined)[] = [];
    const sub = empty.commands.outcomes.subscribe((o) => void (o.kind === 'blocked' && said.push(o.message)));
    try {
      const at = other.el.querySelector<HTMLElement>('nav button')!;
      at.focus();
      expect(key(at, 'm').defaultPrevented).toBe(false);
      key(at, 'm', { repeat: true });
      await settle();
      const byKey = said.splice(0);
      expect(byKey).toHaveLength(1);
      await empty.commands.run('measurement.tool', {}, { origin: 'person' });
      expect(said).toEqual(byKey);
    } finally {
      sub.unsubscribe();
      await other.close();
      await empty.dispose();
    }
  });
});

describe('← →', () => {
  const snaps = () => plugin.models.snapshots;
  /** A button of no toolbar (a toolbar's arrows go between its buttons). */
  const plain = () => {
    const el = document.createElement('button');
    m.viewer.root.append(el);
    el.focus();
    return el;
  };
  const story = async () => {
    for (const title of ['one', 'two', 'three']) await plugin.commands.run('snapshot.add', { title });
    await snaps().apply(snaps().steps.value[0].key);
    await settle();
    ran.length = 0;
  };
  afterEach(async () => {
    await plugin.commands.run('snapshot.clear', { confirm: true });
  });
  const at = () => snaps().steps.value.findIndex((s) => s.key === snaps().current.value);

  it('step the story wherever the focus is: after a press on a panel, on a button, on a step’s row', async () => {
    await story();
    press(chrome());
    expect(key(document.body, 'ArrowRight').defaultPrevented).toBe(true);
    await settle();
    expect(at()).toBe(1);
    const el = plain();
    expect(key(el, 'ArrowRight').defaultPrevented).toBe(true);
    el.remove();
    await settle();
    expect(at()).toBe(2);
    await m.viewer.run('view.open', { view: 'core.tab.snapshots' });
    // (its chunk, which the open view waits for)
    await loadSnapshotsPanel();
    await settle();
    const row = m.el.querySelector<HTMLElement>('[data-snapshots-panel] [role="option"]')!;
    row.focus();
    expect(key(row, 'ArrowLeft').defaultPrevented).toBe(true);
    await settle();
    expect(at()).toBe(1);
  });

  it('stay a tab’s, a tree row’s and a field’s', async () => {
    await story();
    await m.viewer.run('view.open', { view: 'scene' });
    await settle();
    const field = text();
    for (const el of [m.el.querySelector('[role="treeitem"]')!, m.el.querySelector('[role="tab"]')!, field]) {
      (el as HTMLElement).focus();
      key(el, 'ArrowRight');
      await settle();
      expect(at()).toBe(0);
    }
    field.remove();
  });

  it('with no story are the page’s, and nothing is said', async () => {
    const said = vi.fn();
    const sub = plugin.commands.outcomes.subscribe((o) => void (o.kind === 'blocked' && said(o)));
    const el = plain();
    expect(key(el, 'ArrowRight').defaultPrevented).toBe(false);
    el.remove();
    await settle();
    expect(said).not.toHaveBeenCalled();
    sub.unsubscribe();
  });
});

describe('the focus on the page’s body', () => {
  it('after a press on the chrome the keys are the viewer’s, taken before the window hears them; until a focus elsewhere', async () => {
    const heard = vi.fn();
    window.addEventListener('keydown', heard);
    try {
      press(chrome());
      expect(key(document.body, '?').defaultPrevented).toBe(true);
      expect(heard).not.toHaveBeenCalled();
      await settle();
      expect(ran).toEqual(expect.arrayContaining(['help.show']));
      expect(key(document.body, 'j').defaultPrevented).toBe(false);
      expect(heard).toHaveBeenCalledTimes(1);
      const outside = document.createElement('button');
      document.body.append(outside);
      outside.focus();
      outside.blur();
      expect(key(document.body, '?').defaultPrevented).toBe(false);
      outside.remove();
    } finally {
      window.removeEventListener('keydown', heard);
    }
  });

  it('after a press on the canvas, or outside, they are not: the canvas reads its own', () => {
    press(chrome());
    press(canvas());
    expect(key(document.body, '?').defaultPrevented).toBe(false);
    press(chrome());
    press(document.body);
    expect(key(document.body, '?').defaultPrevented).toBe(false);
  });

  it('nor while the pointer is over the canvas', () => {
    press(chrome());
    const box = canvas();
    const matches = box.matches.bind(box);
    box.matches = ((s: string) => s === ':hover' || matches(s)) as typeof box.matches;
    try {
      expect(key(document.body, '?').defaultPrevented).toBe(false);
    } finally {
      box.matches = matches;
    }
    expect(key(document.body, '?').defaultPrevented).toBe(true);
  });
});

describe('Escape while a field is edited', () => {
  it('is the field’s, wherever the key goes; the tool goes on the next', async () => {
    const value = new State(3);
    const host = document.createElement('div');
    m.viewer.root.append(host);
    const dispose = render(
      () => <Slider aria-label="Size" value={value} min={0} max={10} step={1} onChange={(v) => value.set(v)} />,
      host,
    );
    try {
      await plugin.api.tool.set({ tool: 'measure' });
      const range = host.querySelector<HTMLInputElement>('input[type="range"]')!;
      for (const target of [() => range, () => document.body]) {
        range.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true, pointerId: 1, button: 0, buttons: 1 }));
        expect(key(target(), 'Escape').defaultPrevented).toBe(true);
        await settle();
        expect(plugin.models.tool.value?.id).toBe('measure');
        range.dispatchEvent(new PointerEvent('pointerup', { bubbles: true, pointerId: 1, button: 0 }));
      }
      range.focus();
      expect(key(range, 'Escape').defaultPrevented).toBe(true);
      await settle();
      expect(plugin.models.tool.value).toBeUndefined();
    } finally {
      dispose();
      host.remove();
    }
  });
});

describe('Escape in the open menu', () => {
  it('closes the menu alone, the tool stays; the next ends the tool', async () => {
    await plugin.api.tool.set({ tool: 'measure' });
    button().focus();
    m.viewer.menu.open();
    await settle();
    const field = m.el.querySelector<HTMLElement>('[role="dialog"] [role="combobox"]')!;
    expect(document.activeElement).toBe(field);
    expect(key(field, 'Escape').defaultPrevented).toBe(true);
    await settle();
    expect([menuOpen(), plugin.models.tool.value?.id]).toEqual([false, 'measure']);
    key(document.activeElement!, 'Escape');
    await settle();
    expect(plugin.models.tool.value).toBeUndefined();
  });
});

describe('two viewers on a page', () => {
  it('only the one in use takes a key', async () => {
    const other = await defaultPlugin();
    const two = await mountViewer(other);
    const open = () => [menuOpen(), !!two.viewer.menu.opened.value];
    try {
      const at = two.el.querySelector<HTMLElement>('nav button')!;
      at.focus();
      key(at, 'k', Mod);
      await two.viewer.settle();
      await settle();
      expect(open()).toEqual([false, true]);
    } finally {
      await two.close();
      await other.dispose();
    }
  });
});
