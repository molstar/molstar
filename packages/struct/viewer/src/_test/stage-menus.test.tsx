// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canvas's menus as the person meets them (viewer › Selection › Menus): a right-click on the stage's canvas asks
// `scene.pick` at the point; on something, the atom menu titled by its label, on nothing the canvas menu. Their rows, in
// order, their words, the greyed ones with their reason, where they open (the pointer's point; the menu key and
// Shift+F10, which the browser sends as a `contextmenu` with no press), recorded before the menus moved onto ui's
// routes, so the move keeps them. On a thing in the selection, the selection's menu (the authors' GATE 2 report: Color…
// and Show as… on a selected range colored the one residue); nine rows at most, the rest under More….

import { ModifiersKeys } from '@molstar/core/util/input/input-observer';
import type { ScenePick, StructPlugin, Target } from '@molstar/struct-plugin';
import { MoreRowId } from '@molstar/ui/components/context-menu/routes';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { stageMenus } from '../views/selection/stage-menus.js';
import { defaultPlugin, load1cbs, microtasks, mountViewer } from './fixture.js';

let plugin: StructPlugin;
type Mounted = Awaited<ReturnType<typeof mountViewer>>;
let m: Mounted;
beforeAll(async () => {
  plugin = await defaultPlugin();
  await load1cbs(plugin);
  m = await mountViewer(plugin);
});
afterAll(async () => {
  await m.close();
  await plugin.dispose();
});
afterEach(async () => {
  closeMenus();
  vi.restoreAllMocks();
  await plugin.api.selection.clear();
  await plugin.commands.run('focus.clear');
  await m.viewer.settle();
  await microtasks();
});

const settle = async () => {
  await m.viewer.settle();
  await microtasks();
};
const canvas = () => m.el.querySelector('[data-struct-canvas]') as HTMLElement;
const menus = () => [...document.querySelectorAll<HTMLElement>('[role="menu"]')];
/** Why the camera's rows are greyed: no engine draws here. */
const NoView = 'No view is attached';
/** The atom menu's own rows before what More… may hold. */
const AtomRows = ['Focus', 'Show surroundings', 'Color…', 'Show as…', 'Hide', 'Select', 'Measure from here'];
/** A row's words, without its key's hint (its command's: `Reset camera`, `R`). */
const wordsOf = (row: Element) =>
  [...row.childNodes]
    .filter((n) => (n as Element).tagName !== 'KBD')
    .map((n) => n.textContent)
    .join('')
    .trim();
const rowsOf = (menu: HTMLElement) =>
  [...menu.querySelectorAll<HTMLElement>('[data-menu-row]')].map((r) => ({
    label: wordsOf(r),
    ...(r.getAttribute('aria-disabled') === 'true' ? { disabled: r.getAttribute('aria-description') } : {}),
  }));
const titleOf = (menu: HTMLElement) => menu.getAttribute('aria-label');
/** Where the menu was placed (client px). */
const placeOf = (menu: HTMLElement) => menu.style.transform;
/** The rows a separator comes before, by label. */
const separatedOf = (menu: HTMLElement) =>
  [...menu.querySelectorAll<HTMLElement>('[role="separator"] + [data-menu-row]')].map(wordsOf);
function closeMenus() {
  for (const menu of menus()) menu.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
}

/** A right click on the canvas (`contextmenu` at the release, as Windows and Linux send it). */
const rightClick = (x: number, y: number) => {
  const el = canvas();
  const p = (type: string) =>
    el.dispatchEvent(
      new PointerEvent(type, { button: 2, buttons: 2, clientX: x, clientY: y, pointerType: 'mouse', bubbles: true }),
    );
  p('pointerdown');
  p('pointerup');
  return el.dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: x, clientY: y }));
};

/** The menu key or Shift+F10 on the focused canvas: the browser sends a `contextmenu` with no press before it. */
const menuKey = (x: number, y: number) =>
  canvas().dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: x, clientY: y }));

/** A residue and one of its atoms (its CA by default) as targets (as a pick has them: exact atoms of one structure). */
function residueTargets(address: string, atomName = 'CA'): { residue: Target; atom: Target } {
  const [ref, part] = [...plugin.targets.resolve(address).byStructure][0];
  const residue = { structures: [ref], select: { bundle: part.bundle } } as Target;
  const [, atomPart] = [...plugin.targets.resolve(`${address}.${atomName}`).byStructure][0];
  const atom = { structures: [ref], select: { bundle: atomPart.bundle } } as Target;
  return { residue, atom };
}

/**
 * `scene.pick` answers as over a residue (default A 12, its CA at `element`, or the atom named), as a view would: the stand-in for the
 * engine. Every other command run, or pressed as a row's, is recorded in `runs`.
 */
let runs: { id: string; args?: object }[] = [];
function overResidue(address = 'A:12', label = 'GLU 12 | A', atomName = 'CA') {
  const { residue, atom } = residueTargets(address, atomName);
  const picks: { point: unknown; granularity?: string }[] = [];
  runs = [];
  vi.spyOn(plugin.views, 'value', 'get').mockReturnValue([{}] as never);
  const run = plugin.commands.run.bind(plugin.commands) as (id: string, args?: object, o?: object) => Promise<unknown>;
  const press = plugin.commands.press.bind(plugin.commands);
  vi.spyOn(plugin.commands, 'press').mockImplementation((id, values) => {
    runs.push({ id, ...(values ? { args: values } : {}) });
    press(id, values);
  });
  vi.spyOn(plugin.commands, 'run').mockImplementation(((id: string, args?: object, o?: object) => {
    if (id !== 'scene.pick') {
      runs.push({ id, ...(args ? { args } : {}) });
      return run(id, args, o);
    }
    const a = args as { point: unknown; granularity?: string };
    picks.push({ point: a.point, ...(a.granularity ? { granularity: a.granularity } : {}) });
    const value: ScenePick = {
      target: a.granularity === 'element' ? atom : residue,
      label: a.granularity === 'element' ? `CA | ${label}` : label,
      position: [0, 0, 0],
    };
    return Promise.resolve({ ok: true, value });
  }) as never);
  return picks;
}

describe('the canvas menu, on nothing', () => {
  it('a right click opens it at the pointer: its rows in order, none on a selection there is not', async () => {
    expect(rightClick(40, 30)).toBe(false);
    await settle();
    const [menu] = menus();
    expect(menus()).toHaveLength(1);
    expect(titleOf(menu)).toBeNull();
    expect(rowsOf(menu)).toEqual([
      // no engine here, so the camera's commands say so (each row its command's reason)
      { label: 'Select mode' },
      { label: 'Select all' },
      { label: 'Reset camera', disabled: NoView },
      { label: 'Previous view', disabled: NoView },
      { label: 'Show legends' },
      { label: 'Export image…' },
    ]);
    expect(separatedOf(menu)).toEqual(['Reset camera', 'Show legends', 'Export image…']);
    expect(placeOf(menu)).toBe('translate(40px, 30px)');
  });

  it('with something selected, Clear selection is there and runs `selection.clear`', async () => {
    await plugin.api.selection.set({ target: 'ligand' });
    rightClick(10, 10);
    await settle();
    const [menu] = menus();
    expect(
      rowsOf(menu)
        .slice(0, 4)
        .map((r) => r.label),
    ).toEqual(['Focus the selection', 'Clear selection', 'Select mode', 'Select all']);
    menu.querySelectorAll<HTMLElement>('[data-menu-row]')[1].click();
    await settle();
    expect(plugin.models.selection.summary.value.empty).toBe(true);
    expect(menus()).toHaveLength(0);
  });

  it('the menu key (and Shift+F10: the same `contextmenu`, no press) opens it where the browser says', async () => {
    expect(menuKey(7, 9)).toBe(false);
    await settle();
    const [menu] = menus();
    expect(rowsOf(menu).map((r) => r.label)).toEqual([
      'Select mode',
      'Select all',
      'Reset camera',
      'Previous view',
      'Show legends',
      'Export image…',
    ]);
    expect(placeOf(menu)).toBe('translate(7px, 9px)');
  });

  it('a right drag opens nothing; a second menu replaces the first', async () => {
    const el = canvas();
    const p = (type: string, x: number) =>
      el.dispatchEvent(new PointerEvent(type, { button: 2, buttons: 2, clientX: x, clientY: 5, bubbles: true }));
    p('pointerdown', 5);
    p('pointermove', 90);
    p('pointerup', 90);
    el.dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 90, clientY: 5 }));
    await settle();
    expect(menus()).toHaveLength(0);
    rightClick(5, 5);
    await settle();
    rightClick(50, 5);
    await settle();
    expect(menus()).toHaveLength(1);
    expect(placeOf(menus()[0])).toBe('translate(50px, 5px)');
  });
});

describe('the atom menu, on something', () => {
  it('titled by the pick’s label: its rows in order, Color… and Show as… submenus, Copy address apart', async () => {
    const picks = overResidue();
    rightClick(120, 80);
    await settle();
    const [menu] = menus();
    expect(menus()).toHaveLength(1);
    expect(titleOf(menu)).toBe('SER 12 · Chain A');
    expect(rowsOf(menu).map((r) => r.label)).toEqual([...AtomRows, 'Make a component', 'Copy address', 'Select mode']);
    // the title's line, then the selection's, the measurement's and the rest
    expect(separatedOf(menu)).toEqual(['Focus', 'Select', 'Measure from here', 'Make a component', 'Select mode']);
    const subs = [...menu.querySelectorAll<HTMLElement>('[aria-haspopup="menu"]')].map((r) => r.textContent?.trim());
    expect(subs).toEqual(['Color…', 'Show as…']);
    expect(placeOf(menu)).toBe('translate(120px, 80px)');
    // asked at the point in the canvas's px (no rect in jsdom: the client point), then at `element` for Measure
    expect(picks).toEqual([{ point: [120, 80] }, { point: [120, 80], granularity: 'element' }]);
  });

  it('Select runs `selection.set` on the pick', async () => {
    overResidue();
    rightClick(1, 1);
    await settle();
    const select = [...menus()[0].querySelectorAll<HTMLElement>('[role^="menuitem"]')].find(
      (r) => wordsOf(r) === 'Select',
    )!;
    select.click();
    await settle();
    expect(plugin.models.selection.summary.value.label).toBe('SER 12 A (6 atoms)');
  });

  it('the menu key opens it on what is under the browser’s point too', async () => {
    overResidue();
    menuKey(13, 14);
    await settle();
    expect(titleOf(menus()[0])).toBe('SER 12 · Chain A');
    expect(placeOf(menus()[0])).toBe('translate(13px, 14px)');
  });

  it('on a thing outside the selection it is still the atom menu', async () => {
    await plugin.api.selection.set({ target: 'A:10-14' });
    await settle();
    overResidue('A:30', 'ALA 30 | A');
    rightClick(1, 1);
    await settle();
    expect(titleOf(menus()[0])).toBe(plugin.targets.nameOf('A:30'));
    expect(rowsOf(menus()[0])[1].label).toBe('Show surroundings');
  });
});

// The authors, with GATE 2's answer: "when i select something (e.g. range) and right click and then choose color, it
// will only color the single residue. same problem with "show as"." A menu on a thing in the selection is the
// selection's (menus and selection, M1): this replaces "on a selected atom it is still the atom menu".
describe('the selection’s menu, on a thing in the selection', () => {
  /** The submenu a row opens (a click on it), then its row at `index` clicked. */
  const pickIn = async (menu: HTMLElement, label: string, index = 0) => {
    const row = [...menu.querySelectorAll<HTMLElement>('[data-menu-row]')].find(
      (r) => r.textContent?.trim() === label,
    )!;
    row.click();
    await settle();
    const sub = menus().find((x) => x !== menu)!;
    expect(sub).toBeDefined();
    sub.querySelectorAll<HTMLElement>('[role^="menuitem"]')[index].click();
    await settle();
  };

  it('a right-click on a residue of a selected range opens it: titled in the bar’s words, its rows on the set', async () => {
    await plugin.api.selection.set({ target: 'A:10-14' });
    await settle();
    overResidue();
    rightClick(1, 1);
    await settle();
    const [menu] = menus();
    expect(menus()).toHaveLength(1);
    expect(titleOf(menu)).toBe(plugin.models.selection.summary.value.label);
    expect(titleOf(menu)).toBe('A 10–14 · 5 residues');
    expect(rowsOf(menu).map((r) => r.label)).toEqual([
      'Focus',
      'Color…',
      'Show as…',
      'Hide',
      'Remove this from the selection',
      'Clear selection',
      'Select mode',
      'Make a component…',
      'Measure…',
      'More…',
    ]);
  });

  it('Color… colors the selection, not the residue under the pointer', async () => {
    await plugin.api.selection.set({ target: 'A:10-14' });
    await settle();
    overResidue();
    rightClick(1, 1);
    await settle();
    await pickIn(menus()[0], 'Color…');
    const color = runs.filter((r) => r.id === 'representation.color');
    expect(color).toHaveLength(1);
    expect(color[0].args).toMatchObject({ target: 'selection' });
  });

  it('Show as… sets the selection’s representation, not the residue’s', async () => {
    await plugin.api.selection.set({ target: 'A:10-14' });
    await settle();
    overResidue();
    rightClick(1, 1);
    await settle();
    await pickIn(menus()[0], 'Show as…');
    const set = runs.filter((r) => r.id === 'representation.set');
    expect(set).toHaveLength(1);
    expect(set[0].args).toMatchObject({ target: 'selection' });
  });

  /** A right-click at a residue, then the row `label` of the menu it opens. */
  const runRow = async (label: string) => {
    rightClick(1, 1);
    await settle();
    const row = [...menus()[0].querySelectorAll<HTMLElement>('[data-menu-row]')].find(
      (r) => r.textContent?.trim() === label,
    )!;
    row.click();
    await settle();
  };

  // the authors: "the same thing with focus: if there is a selection, i would expect the selection gets focused"
  it('Focus focuses the selection, not the residue under the pointer', async () => {
    await plugin.api.selection.set({ target: 'A:10-14' });
    await settle();
    overResidue();
    await runRow('Focus');
    const focus = runs.filter((r) => r.id === 'focus.set');
    expect(focus).toHaveLength(1);
    expect(focus[0].args).toEqual({ target: 'selection' });
  });

  it('outside the selection, the atom menu’s Focus focuses the thing under the pointer', async () => {
    await plugin.api.selection.set({ target: 'A:10-14' });
    await settle();
    overResidue('A:30', 'ALA 30 | A');
    const { residue } = residueTargets('A:30');
    await runRow('Focus');
    const focus = runs.filter((r) => r.id === 'focus.set');
    expect(focus).toHaveLength(1);
    expect(focus[0].args).toEqual({ target: residue });
  });

  it('Hide hides the selection', async () => {
    await plugin.api.selection.set({ target: 'A:10-14' });
    await settle();
    overResidue();
    await runRow('Hide');
    expect(runs.find((r) => r.id === 'representation.hide')?.args).toEqual({ target: 'selection' });
  });
});

// "In the selection" is the atom under the pointer, never the whole pick: a residue sharing one selected atom would
// otherwise color more than what was pointed at.
describe('in the selection: the atom under the pointer', () => {
  it('a residue partly selected: on an unselected atom the atom menu, on a selected one the selection’s', async () => {
    await plugin.api.selection.set({ target: 'A:12.CA', granularity: 'element' });
    await settle();
    overResidue('A:12', 'GLU 12 | A', 'CB');
    rightClick(1, 1);
    await settle();
    expect(titleOf(menus()[0])).toBe('SER 12 · Chain A');
    expect(rowsOf(menus()[0])[1].label).toBe('Show surroundings');
    closeMenus();
    await settle();
    vi.restoreAllMocks();
    overResidue('A:12', 'GLU 12 | A', 'CA');
    rightClick(1, 1);
    await settle();
    expect(titleOf(menus()[0])).toBe(plugin.models.selection.summary.value.label);
    expect(plugin.models.selection.summary.value.count.atoms).toBe(1);
    expect(
      rowsOf(menus()[0])
        .slice(0, 2)
        .map((r) => r.label),
    ).toEqual(['Focus', 'Color…']);
  });
});

describe('the selection’s menu from the keyboard, and its first focus', () => {
  const focused = () => {
    const row = (document.activeElement as HTMLElement | null)?.closest('[role^="menuitem"]');
    return row ? wordsOf(row) : undefined;
  };

  it('the menu key (and Shift+F10) on a selected thing opens the selection’s menu where the browser says', async () => {
    await plugin.api.selection.set({ target: 'A:10-14' });
    await settle();
    overResidue();
    expect(menuKey(6, 8)).toBe(false);
    await settle();
    const [menu] = menus();
    expect(menus()).toHaveLength(1);
    expect(titleOf(menu)).toBe('A 10–14 · 5 residues');
    expect(placeOf(menu)).toBe('translate(6px, 8px)');
  });

  it('rings its first row, Focus: right-click and the menu key', async () => {
    await plugin.api.selection.set({ target: 'A:10-14' });
    await settle();
    overResidue();
    for (const open of [() => rightClick(10, 10), () => menuKey(10, 10)]) {
      open();
      await settle();
      expect(menus()).toHaveLength(1);
      expect(focused()).toBe('Focus');
      closeMenus();
      await settle();
    }
  });
});

describe('nine rows at most', () => {
  it('past nine rows on the atom menu, an extension’s counted, the rest goes under More…', () => {
    const ext = { id: 'ext.ping', label: 'Ping', run() {} };
    const menus = stageMenus({
      plugin,
      run: async () => ({ ok: true, value: undefined }) as never,
      rows: (place) => (place === 'atom-menu' ? [ext, { ...ext, id: 'ext.pong', label: 'Pong' }] : []),
    });
    const { residue, atom } = residueTargets('A:12');
    const menu = menus.resolve({ kind: 'atom', target: residue, label: 'GLU 12 | A', atom })!;
    expect(menu.rows.map((r) => r.label)).toEqual([...AtomRows, 'Ping', 'Pong', 'More…']);
    const more = menu.rows.at(-1)!;
    expect(more.id).toBe(MoreRowId);
    expect(more.items?.map((r) => r.id)).toEqual(['component', 'copy', 'mode']);
  });
});

describe('the menus’ first focus', () => {
  /** The focused element's words: the menu row that has the focus. */
  const focused = () => {
    const row = (document.activeElement as HTMLElement | null)?.closest('[role^="menuitem"]');
    return row ? wordsOf(row) : undefined;
  };
  /** A press held on touch (`longPress`), its wait run on fake timers. */
  const hold = (x: number, y: number) => {
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    try {
      canvas().dispatchEvent(
        new PointerEvent('pointerdown', {
          clientX: x,
          clientY: y,
          pointerType: 'touch',
          isPrimary: true,
          bubbles: true,
        }),
      );
      vi.advanceTimersByTime(600);
    } finally {
      vi.useRealTimers();
    }
  };

  it('the canvas menu rings its first row that can run: right-click, the menu key, a long press', async () => {
    for (const open of [() => rightClick(10, 10), () => menuKey(10, 10), () => hold(10, 10)]) {
      open();
      await settle();
      expect(menus()).toHaveLength(1);
      expect(focused()).toBe('Select mode');
      closeMenus();
      await settle();
    }
  });

  it('a press held for the menu is no click when it is let go; the next press is', async () => {
    const heard: unknown[] = [];
    const sub = plugin.events.click.subscribe((e) => void heard.push(e));
    const { engine } = (
      plugin as unknown as { host: { engine: { behaviors: { interaction: { click: { next(e: object): void } } } } } }
    ).host;
    const click = () =>
      engine.behaviors.interaction.click.next({
        current: { loci: { kind: 'empty-loci' } },
        buttons: 1,
        button: 1,
        modifiers: ModifiersKeys.None,
      });
    hold(10, 10);
    click();
    await settle();
    closeMenus();
    expect(heard).toHaveLength(0);
    canvas().dispatchEvent(new PointerEvent('pointerdown', { pointerType: 'touch', isPrimary: true, bubbles: true }));
    canvas().dispatchEvent(new PointerEvent('pointerup', { pointerType: 'touch', isPrimary: true, bubbles: true }));
    click();
    await settle();
    expect(heard).toHaveLength(1);
    sub.unsubscribe();
  });

  it('the atom menu rings its first row: right-click, the menu key, a long press', async () => {
    overResidue();
    for (const open of [() => rightClick(10, 10), () => menuKey(10, 10), () => hold(10, 10)]) {
      open();
      await settle();
      expect(menus()).toHaveLength(1);
      expect(focused()).toBe('Focus');
      closeMenus();
      await settle();
    }
  });
});
