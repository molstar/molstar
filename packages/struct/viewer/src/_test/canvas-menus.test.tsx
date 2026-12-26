// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canvas's menus on an element (viewer › Selection › Menus): the last press wins, the release of a held one is no
// click, what a menu is about stays lit; a row is there only with what it runs; over a canvas alone, the minimal plugin.

import type { StructPlugin, StructPluginInternals, StructResult, Target } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import type { MenuItem } from '@molstar/ui/components/context-menu/context-menu';
import { openRouteMenu } from '@molstar/ui/components/context-menu/menu-routes';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { mountCanvasMenus } from '../ui.js';
import { attachCanvasMenus, type CanvasMenus, menuAbout } from '../views/selection/canvas-menus.js';
import { SelectionBarModel } from '../views/selection/selection-bar.js';
import { StageMenuRows, type StageMenuHost, stageMenus } from '../views/selection/stage-menus.js';
import { defaultPlugin, load1cbs, microtasks, mountViewer, nowOf } from './fixture.js';

type Untyped = { run(id: string, args?: object, o?: object): Promise<StructResult> };
const None = { shift: false, alt: false, control: false, meta: false };
interface Clicks {
  readonly input: { click(e: object): void };
}
const hostOf = (plugin: StructPlugin): StageMenuHost => ({
  plugin,
  run: (id, args) => (plugin.commands as unknown as Untyped).run(id, args),
});

let plugin: StructPlugin;
let el: HTMLElement;
let menus: CanvasMenus | undefined;
beforeAll(async () => {
  plugin = await defaultPlugin();
  await load1cbs(plugin);
  el = document.createElement('div');
  document.body.append(el);
});
afterAll(async () => {
  el.remove();
  await plugin.dispose();
});
afterEach(async () => {
  escape();
  menus?.dispose();
  menus = undefined;
  vi.useRealTimers();
  vi.restoreAllMocks();
  await plugin.commands.run('selection.clear');
  await plugin.commands.run('focus.clear');
});

const open = () => [...document.querySelectorAll('[role="menu"]')].map((m) => m.getAttribute('aria-label'));
const escape = () =>
  (document.querySelector('[role="menu"]') ?? document.body).dispatchEvent(
    new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }),
  );
const pointer = (type: string, x: number, o: PointerEventInit = {}) =>
  el.dispatchEvent(new PointerEvent(type, { clientX: x, clientY: 5, bubbles: true, pointerType: 'mouse', ...o }));
const rightClick = (x: number) => {
  pointer('pointerdown', x, { button: 2 });
  pointer('pointerup', x, { button: 2 });
  el.dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: x, clientY: 5 }));
};
/** `scene.pick` answered when `answer(x)` says: the residue `x` of chain A. */
function slowPick() {
  const waiting: { x: number; go: () => void }[] = [];
  vi.spyOn(plugin.views, 'value', 'get').mockReturnValue([{}] as never);
  const run = plugin.commands.run.bind(plugin.commands) as (...a: unknown[]) => unknown;
  vi.spyOn(plugin.commands, 'run').mockImplementation(((id: string, a: { point: number[] }, ...rest: unknown[]) => {
    if (id !== 'scene.pick') return run(id, a, ...rest);
    const x = a.point[0];
    return new Promise((ok) =>
      waiting.push({
        x,
        go: () =>
          ok({
            ok: true,
            value: { target: { select: { address: `A:${x}` } }, label: 'joined | A', position: [0, 0, 0] },
          }),
      }),
    );
  }) as never);
  return async (x: number) => {
    // the thing, then its atom
    for (let i = 0; i < 3; i++) {
      for (const w of waiting) if (w.x === x) w.go();
      await microtasks();
    }
  };
}

describe('the last press wins', () => {
  it('an older press answered later opens nothing', async () => {
    menus = attachCanvasMenus(el, hostOf(plugin));
    const answer = slowPick();
    rightClick(12);
    rightClick(30);
    await answer(30);
    expect(open()).toEqual([`${nameAt(30)} · Chain A`]);
    await answer(12);
    expect(open()).toEqual([`${nameAt(30)} · Chain A`]);
  });

  it.each([
    ['a press', () => pointer('pointerdown', 50, { button: 0 })],
    ['Escape', escape],
    ['the wheel', () => el.dispatchEvent(new WheelEvent('wheel', { bubbles: true }))],
    ['its end', () => menus!.dispose()],
  ])('%s drops one that waits', async (_, act) => {
    menus = attachCanvasMenus(el, hostOf(plugin));
    const answer = slowPick();
    rightClick(12);
    act();
    await answer(12);
    expect(open()).toEqual([]);
  });
});

const nameAt = (n: number) => plugin.targets.nameOf(`A:${n}`).split(' · ')[0];

describe('a press held for a menu', () => {
  const hold = () => {
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    const touch = { pointerType: 'touch', isPrimary: true, pointerId: 3 };
    pointer('pointerdown', 9, touch);
    vi.advanceTimersByTime(700);
    vi.useRealTimers();
    return touch;
  };

  it('its release is no click, once: a click with no press before it (a headset’s) is one', () => {
    menus = attachCanvasMenus(el, hostOf(plugin));
    expect(menus.takeClick()).toBe(false);
    const touch = hold();
    pointer('pointerup', 9, touch);
    // the canvas tells its click after the release
    expect(menus.takeClick()).toBe(true);
    expect(menus.takeClick()).toBe(false);
  });

  it('dragged on it ends in no click: the next one is one, and its menu does not open', async () => {
    menus = attachCanvasMenus(el, hostOf(plugin));
    const answer = slowPick();
    const touch = hold();
    pointer('pointermove', 90, touch);
    pointer('pointerup', 90, touch);
    expect(menus.takeClick()).toBe(false);
    await answer(9);
    expect(open()).toEqual([]);
  });
});

it('what a menu is about stays lit while it is open, over the hover, in the band too', async () => {
  menus = attachCanvasMenus(el, hostOf(plugin));
  const answer = slowPick();
  const lit = () => plugin.models.highlight.own.get('menu')?.select;
  const told: unknown[] = [];
  const sub = plugin.events.command.subscribe((e) => {
    if (e.id.startsWith('highlight.')) told.push(e.by);
  });
  rightClick(12);
  await answer(12);
  expect(open()).toHaveLength(1);
  expect(lit()).toMatchObject({ address: 'A:12' });
  // another menu in its place: that one's
  rightClick(20);
  await answer(20);
  await plugin.settle();
  expect(lit()).toMatchObject({ address: 'A:20' });
  escape();
  await plugin.settle();
  expect(lit()).toBeUndefined();
  // the plugin's own doing: no person's, no app's
  sub.unsubscribe();
  expect(told.length).toBeGreaterThan(2);
  expect(new Set(told)).toEqual(new Set(['behavior']));
});

describe('a press outside a menu closes it and does nothing else', () => {
  /** A click on nothing, as the canvas tells it at the release. */
  const clickNothing = (p: StructPlugin) => {
    (p as unknown as Clicks).input.click({
      current: { loci: { kind: 'empty-loci' } },
      button: 1,
      buttons: 1,
      modifiers: None,
    });
    return p.settle();
  };
  const press = (o: PointerEventInit = {}) => {
    pointer('pointerdown', 40, { button: 0, ...o });
    pointer('pointerup', 40, { button: 0, ...o });
  };

  it.each(['mouse', 'touch'])('over a viewer’s canvas, by a %s: the next one is a click', async (pointerType) => {
    const m = await mountViewer(plugin);
    menus = attachCanvasMenus(el, hostOf(plugin));
    const answer = slowPick();
    await plugin.commands.run('focus.set', { target: 'A:30' });
    const focused = () => plugin.models.focus.current.value !== undefined;
    rightClick(12);
    await answer(12);
    expect(open()).toHaveLength(1);
    press({ pointerType });
    await clickNothing(plugin);
    expect(open()).toEqual([]);
    expect(focused()).toBe(true);
    press({ pointerType });
    await clickNothing(plugin);
    expect(focused()).toBe(false);
    await m.close();
  });

  it('over a canvas alone', async () => {
    const p = (await testStructPlugin()) as StructPluginInternals;
    await load1cbs(p);
    const m = mountCanvasMenus(p, el);
    await vi.waitFor(() => expect(p.extensions.list.value.some((e) => e.id === 'canvas-menus')).toBe(true));
    const clicks: unknown[] = [];
    p.on('click', (e) => clicks.push(e));
    rightClick(4);
    await microtasks();
    expect(open()).toHaveLength(1);
    press();
    await clickNothing(p);
    expect([open(), clicks]).toEqual([[], []]);
    press();
    await clickNothing(p);
    expect(clicks).toHaveLength(1);
    m.dispose();
    await p.dispose();
  });
});

describe('what a menu is about goes: the menu too', () => {
  const opened = async () => {
    const id = plugin.models.scene.roots.value[0].id;
    menus = attachCanvasMenus(el, hostOf(plugin));
    const answer = slowPick();
    rightClick(12);
    await answer(12);
    expect(open()).toHaveLength(1);
    return id;
  };
  it('its structure removed by an app, and by an undo', async () => {
    const id = await opened();
    await plugin.commands.run('structure.remove', { structure: id });
    await plugin.settle();
    expect(open()).toEqual([]);
    expect(plugin.models.highlight.own.get('menu')).toBeUndefined();
    await plugin.commands.run('history.undo');
    expect(plugin.models.scene.roots.value).toHaveLength(1);
    menus?.dispose();
    await load1cbs(plugin);
    const second = plugin.models.scene.roots.value[1].id;
    vi.restoreAllMocks();
    openRouteMenu(
      stageMenus(hostOf(plugin)),
      { kind: 'atom', target: { structures: [second], select: { address: 'A:12' } } as Target, label: 'x' },
      { x: 5, y: 5 },
      menuAbout(plugin),
    );
    expect(open()).toHaveLength(1);
    await plugin.commands.run('structure.remove', { structure: second });
    await plugin.settle();
    expect(open()).toEqual([]);
  });

  it('what else is loaded, a change to its look and a removed neighbor leave it', async () => {
    await load1cbs(plugin);
    const id = plugin.models.scene.roots.value[1].id;
    openRouteMenu(
      stageMenus(hostOf(plugin)),
      {
        kind: 'atom',
        target: { structures: [plugin.models.scene.roots.value[0].id], select: { address: 'A:12' } } as Target,
        label: 'x',
      },
      { x: 5, y: 5 },
      menuAbout(plugin),
    );
    await plugin.commands.run('look.color', { target: 'all', color: '#ff0000' } as never);
    await plugin.commands.run('structure.remove', { structure: id });
    await plugin.settle();
    expect(open()).toHaveLength(1);
  });

  it('the selection’s, as it is cleared', async () => {
    await plugin.commands.run('selection.set', { target: 'A:12' });
    openRouteMenu(stageMenus(hostOf(plugin)), { kind: 'selection' }, { x: 5, y: 5 }, menuAbout(plugin));
    expect(open()).toHaveLength(1);
    await plugin.commands.run('selection.clear');
    expect(open()).toEqual([]);
  });
});

describe('a row is there only with what it runs', () => {
  const labels = (p: StructPlugin, rows: readonly MenuItem[]) => rows.map((r) => nowOf(p, r).label);

  it('without the focus feature nothing says Focus, the bar and its words among it', async () => {
    const p = await testStructPlugin({
      features: DefaultStructPluginSpec().features!.filter((f) => f.id !== 'focus' && f.id !== 'sequence'),
      replace: true,
    });
    await load1cbs(p);
    await p.commands.run('selection.set', { target: 'A:12' });
    const host = hostOf(p);
    const rows = new StageMenuRows(host);
    const thing = { kind: 'atom', target: { select: { address: 'A:20' } } as Target, label: 'x' } as const;
    const bar = new SelectionBarModel(host);
    const all = [rows.atom(thing), rows.selection(), rows.canvas(), bar.menu()].flatMap((r) => labels(p, r));
    expect(all.filter((l) => /focus|surroundings/i.test(l!))).toEqual([]);
    expect(all).toContain('Select');
    expect(bar.focusRow()).toBeUndefined();
    expect(bar.wordsPress).toBeUndefined();
    // what a click does is said only where it does it
    const r = await p.commands.run('selection.set-mode', { mode: 'select' });
    expect(r.ok && r.result.message).toBe('Select mode: a click adds or removes');
    const back = await p.commands.run('selection.set-mode', { mode: 'interact' });
    expect(back.ok && back.result.message).toBe('Interact mode');
    bar.dispose();
    await p.dispose();
  });

  it('without the representation feature the bar has no Hide', async () => {
    const get = plugin.commands.offers.bind(plugin.commands);
    vi.spyOn(plugin.commands, 'offers').mockImplementation(
      ((id: string, v?: object) => id !== 'representation.hide' && get(id, v as never)) as never,
    );
    const bar = new SelectionBarModel(hostOf(plugin));
    expect(bar.buttons().map((b) => b.id)).not.toContain('hide');
    bar.dispose();
  });
});

describe('over a canvas alone', () => {
  it('the minimal plugin’s: the menus once their code is there, its own rows, gone with dispose', async () => {
    const p = (await testStructPlugin()) as StructPluginInternals;
    await load1cbs(p);
    const m = mountCanvasMenus(p, el);
    await vi.waitFor(() => expect(p.extensions.list.value.some((e) => e.id === 'canvas-menus')).toBe(true));
    rightClick(4);
    await microtasks();
    const rows = [...document.querySelectorAll('[role="menu"] [data-menu-row]')].map((r) => r.textContent);
    // nothing of a selection, a focus or a panel, which it has not
    expect(rows.join()).toMatch(/Reset camera/);
    expect(rows.join()).not.toMatch(/Select|focus|Export/i);
    // in a UI root of its own, themed: without one the menu drew as the browser's buttons
    const root = document.querySelector('[role="menu"]')!.closest('.msui-root')!;
    expect(root.getAttribute('data-msui-theme')).toBeTruthy();
    escape();
    // on atoms: what can be done to them there
    const atom = new StageMenuRows(hostOf(p)).atom({
      kind: 'atom',
      target: { select: { address: 'A:12' } } as Target,
      label: 'x',
    });
    expect(atom.map((r) => nowOf(p, r).label)).toEqual(
      expect.arrayContaining(['Color…', 'Show as…', 'Make a component', 'Copy address']),
    );
    m.dispose();
    rightClick(4);
    await microtasks();
    expect(open()).toEqual([]);
    expect(root.isConnected).toBe(false);
    expect(p.extensions.list.value.some((e) => e.id === 'canvas-menus')).toBe(false);
    await p.dispose();
  });
});
