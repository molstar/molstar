// @vitest-environment jsdom
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ModifiersKeys } from '@molstar/core/util/input/input-observer';
import { flush } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import type { StructViewer } from '../index.js';
import { loadCommandMenu } from '../views/menu/menu-view.js';
import { defaultPlugin, key, load1cbs, microtasks, mountViewer } from './fixture.js';

// The command menu closes however the focus moved (viewer › Command menu, Escape's one order; the author, 2026-11-26): Escape wherever the focus
// is in the viewer, or on nothing (a press on the canvas leaves it on the page); a press outside it closes it and does
// nothing else; a drag on the canvas turns the camera and leaves it.
let plugin: StructPlugin;
let viewer: StructViewer;
let el: HTMLElement;
let close: () => Promise<void>;
const ran: string[] = [];
beforeAll(async () => {
  await loadCommandMenu();
  plugin = await defaultPlugin();
  ({ viewer, el, close } = await mountViewer(plugin));
  await load1cbs(plugin);
  plugin.events.command.subscribe((e) => ran.push(e.id));
});
afterAll(async () => {
  await close();
  await plugin.dispose();
});
afterEach(() => {
  viewer.menu.close();
  flush();
  ran.length = 0;
});

const dialog = () => el.querySelector<HTMLElement>('[role="dialog"][aria-label="Commands"]');
const openMenu = () => {
  viewer.menu.open();
  flush();
  expect(dialog()).toBeTruthy();
};
const canvasBox = () => el.querySelector<HTMLElement>('[data-msui-stage-canvas]')!;

describe('Escape closes the menu wherever the focus is', () => {
  it('on the canvas, in a panel, on the page', () => {
    for (const target of [
      () => canvasBox(),
      () => el.querySelector<HTMLElement>('nav button[aria-label]')!,
      () => document.body,
    ]) {
      openMenu();
      const t = target();
      t.focus?.();
      expect(key(t, 'Escape').defaultPrevented).toBe(true);
      flush();
      expect(dialog()).toBeNull();
    }
  });
});

describe('Escape on the page with a tool on and the menu open', () => {
  it('one press one rung: the tool first, then the menu; the engine’s window listener never sees them', async () => {
    let reached = 0;
    const onWindow = (e: KeyboardEvent) => {
      if (e.key === 'Escape') reached++;
    };
    window.addEventListener('keydown', onWindow);
    try {
      await plugin.api.tool.set({ tool: 'measure' });
      await plugin.settle();
      openMenu();
      document.body.focus();
      key(document.body, 'Escape');
      await plugin.settle();
      flush();
      expect(plugin.models.tool.value).toBeUndefined();
      expect(dialog()).toBeTruthy();
      key(document.body, 'Escape');
      flush();
      expect(dialog()).toBeNull();
      expect(reached).toBe(0);
    } finally {
      window.removeEventListener('keydown', onWindow);
      await plugin.api.tool.clear();
    }
  });
});

describe('Escape on the page after a press on the canvas, a tool on and a view over the content', () => {
  it('is the canvas’s (the tool first): the shell’s ladder leaves the view over the content', async () => {
    const { shell } = viewer;
    const saved = shell.save();
    const placed = shell.place('core.tab.scene', 'over');
    flush();
    expect(placed).toMatchObject({ ok: true });
    expect(shell.placements.over.value).toBe('core.tab.scene');
    try {
      await plugin.api.tool.set({ tool: 'measure' });
      await plugin.settle();
      canvasBox().dispatchEvent(new PointerEvent('pointerdown', { bubbles: true, cancelable: true, composed: true }));
      (document.activeElement as HTMLElement | null)?.blur();
      expect(document.activeElement).toBe(document.body);
      key(document.body, 'Escape');
      await plugin.settle();
      flush();
      expect(shell.placements.over.value).toBe('core.tab.scene');
    } finally {
      await plugin.api.tool.clear();
      shell.placements.escape();
      shell.restore(saved);
      flush();
    }
  });
});

describe('the menu is not modal (viewer › Command menu)', () => {
  it('after a canvas drag Tab or its key goes back into it; closing gives the focus back to what opened it', async () => {
    const opener = el.querySelector<HTMLElement>('nav button[aria-label]')!;
    opener.focus();
    openMenu();
    await microtasks();
    expect(dialog()!.hasAttribute('aria-modal')).toBe(false);
    const combobox = () => dialog()!.querySelector('[role="combobox"]');
    expect(document.activeElement).toBe(combobox());
    const box = canvasBox();
    const drag = () => {
      const at = (type: string, x: number) =>
        box.dispatchEvent(new PointerEvent(type, { bubbles: true, cancelable: true, clientX: x, clientY: 10 }));
      at('pointerdown', 10);
      at('pointermove', 30);
      at('pointermove', 60);
      at('pointerup', 60);
      // a press on the canvas leaves the focus on the page's body
      (document.activeElement as HTMLElement).blur();
      flush();
      expect(dialog()).toBeTruthy();
      expect(document.activeElement).toBe(document.body);
    };
    drag();
    expect(key(document.body, 'Tab').defaultPrevented).toBe(true);
    expect(document.activeElement).toBe(combobox());
    drag();
    expect(key(document.body, 'k', { ctrlKey: true }).defaultPrevented).toBe(true);
    expect(dialog()).toBeTruthy();
    expect(document.activeElement).toBe(combobox());
    drag();
    key(document.body, 'Escape');
    expect(dialog()).toBeNull();
    expect(document.activeElement).toBe(opener);
  });
});

describe("the viewer's keys after a press on its chrome where nothing takes the focus", () => {
  it("a panel's text leaves the focus on the body: mod+K still opens the menu; a press outside the viewer, not", async () => {
    const text = el.querySelector<HTMLElement>('nav')!.parentElement!;
    const press = (t: Element) => t.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true, cancelable: true }));
    press(text);
    (document.activeElement as HTMLElement | null)?.blur();
    expect(document.activeElement).toBe(document.body);
    expect(key(document.body, 'k', { ctrlKey: true }).defaultPrevented).toBe(true);
    await microtasks();
    expect(dialog()).toBeTruthy();
    viewer.menu.close();
    flush();
    // a press outside the viewer: the page's keys are the page's
    press(document.body);
    (document.activeElement as HTMLElement | null)?.blur();
    expect(key(document.body, 'k', { ctrlKey: true }).defaultPrevented).toBe(false);
    await microtasks();
    expect(dialog()).toBeNull();
  });
});

describe('a press outside the menu', () => {
  it('on a panel’s button closes it and does nothing else', async () => {
    openMenu();
    const scene = el.querySelector<HTMLButtonElement>('nav button[aria-label="Scene"]')!;
    const shown = viewer.shell.layout.value;
    scene.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true, cancelable: true }));
    scene.dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true }));
    await microtasks();
    flush();
    expect(dialog()).toBeNull();
    expect(ran).not.toContain('view.open');
    expect(viewer.shell.layout.value).toEqual(shown);
  });

  it('a click on the canvas closes it and runs nothing; a drag on the canvas leaves it', async () => {
    openMenu();
    // a drag (press, moves, release) reaches the canvas (the camera turns); the menu stays
    const box = canvasBox();
    for (const [type, x] of [
      ['pointerdown', 10],
      ['pointermove', 30],
      ['pointermove', 60],
      ['pointerup', 60],
    ] as const) {
      const e = new PointerEvent(type, { bubbles: true, cancelable: true, clientX: x, clientY: 10 });
      box.dispatchEvent(e);
      expect(e.defaultPrevented).toBe(false);
    }
    await microtasks();
    flush();
    expect(dialog()).toBeTruthy();
    // a click on nothing would reset the camera; on an atom focus it: the canvas's click while the menu is open is
    // taken by the menu's closing
    const engine = (
      plugin as unknown as { host: { engine: { behaviors: { interaction: { click: { next(e: object): void } } } } } }
    ).host.engine;
    engine.behaviors.interaction.click.next({
      current: { loci: { kind: 'empty-loci' } },
      buttons: 1,
      button: 1,
      modifiers: ModifiersKeys.None,
    });
    await plugin.settle();
    flush();
    expect(dialog()).toBeNull();
    expect(ran).not.toContain('camera.reset');
    // closed, a click acts again
    expect(viewer.menu.opened.value).toBeFalsy();
  });
});
