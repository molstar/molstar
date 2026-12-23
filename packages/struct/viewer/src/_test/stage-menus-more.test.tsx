// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection's menu on the canvas past its first cut (viewer › Selection › Menus): the thing's own rows a narrow
// away (Alt+↓) and back (Alt+↑); the bar's summary menu uncut while the canvas's are cut at nine; the atom under the
// pointer is what is "in the selection" (a selection in another structure, a selection of volume cells only: not);
// a check that fails is said, a row whose selection was cleared while it was open says so. Two 1CBS and a CCP4 blob, a
// viewer whose places add an atom-menu row and five summary rows.

import type { ScenePick, StructPlugin, Target } from '@molstar/struct-plugin';
import { ccp4Map } from '@molstar/struct-plugin/testing';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { DefaultStructViewerSpec, type StructViewerSpec } from '../index.js';
import { SelectionBarModel } from '../views/selection/selection-bar.js';
import { stageMenus } from '../views/selection/selection-bar-view.js';
import { defaultPlugin, load1cbs, microtasks, mountViewer, labelsOf } from './fixture.js';

let plugin: StructPlugin;
type Mounted = Awaited<ReturnType<typeof mountViewer>>;
let m: Mounted;
let map: string;
/** The two structures, in load order. */
let refs: string[];

const summaryRows = [1, 2, 3, 4, 5].map(
  (i) => ({ place: 'summary-menu', id: `ext.summary-menu.${i}`, label: `Ext ${i}`, command: 'camera.reset' }) as const,
);

beforeAll(async () => {
  plugin = await defaultPlugin();
  await load1cbs(plugin);
  await load1cbs(plugin);
  const r = await plugin.api.data.loadVolume({ file: ccp4Map('blob.ccp4') }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  map = r.value!.made.find((x) => x.kind === 'volume')!.ref;
  await plugin.settle();
  refs = [...plugin.targets.resolve('A:12').byStructure.keys()];
  const d = DefaultStructViewerSpec();
  const spec: StructViewerSpec = {
    ...d,
    places: [
      ...d.places,
      { place: 'atom-menu', id: 'ext.atom-menu.ping', label: 'Ping', command: 'camera.reset' },
      ...summaryRows,
    ],
  };
  m = await mountViewer(plugin, spec);
});
afterAll(async () => {
  await m.close();
  await plugin.dispose();
});
afterEach(async () => {
  closeMenus();
  vi.restoreAllMocks();
  await plugin.api.selection.clear();
  await settle();
});

const settle = async () => {
  await m.viewer.settle();
  await microtasks();
};
const canvas = () => m.el.querySelector('[data-struct-canvas]') as HTMLElement;
const menus = () => [...document.querySelectorAll<HTMLElement>('[role="menu"]')];
const rowEls = (menu: HTMLElement) => [...menu.querySelectorAll<HTMLElement>(':scope > [role^="menuitem"]')];
const labelsOf = (menu: HTMLElement) => rowEls(menu).map((r) => r.textContent?.trim());
const titleOf = (menu: HTMLElement) => menu.getAttribute('aria-label');
function closeMenus() {
  for (const menu of menus()) menu.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
}
const rightClick = (x: number, y: number) => {
  const el = canvas();
  const p = (type: string) =>
    el.dispatchEvent(
      new PointerEvent(type, { button: 2, buttons: 2, clientX: x, clientY: y, pointerType: 'mouse', bubbles: true }),
    );
  p('pointerdown');
  p('pointerup');
  el.dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: x, clientY: y }));
};

/** Exact atoms of one structure, as a pick has them. */
const exact = (ref: string, address: string): Target => {
  const part = plugin.targets.resolve({ structures: [ref], select: { address } }).byStructure.get(ref)!;
  return { structures: [ref], select: { bundle: part.bundle } } as Target;
};

/** Every command run but `scene.pick`. */
let runs: { id: string; args?: object }[] = [];
/** `scene.pick` answers as over residue A 12 of the first structure (its CA at `element`). */
function overResidue() {
  const residue = exact(refs[0], 'A:12');
  const atom = exact(refs[0], 'A:12.CA');
  runs = [];
  vi.spyOn(plugin.views, 'value', 'get').mockReturnValue([{}] as never);
  const run = plugin.commands.run.bind(plugin.commands) as (id: string, args?: object, o?: object) => Promise<unknown>;
  vi.spyOn(plugin.commands, 'run').mockImplementation(((id: string, args?: object, o?: object) => {
    if (id !== 'scene.pick') {
      runs.push({ id, ...(args ? { args } : {}) });
      return run(id, args, o);
    }
    const a = args as { granularity?: string };
    const value: ScenePick = {
      target: a.granularity === 'element' ? atom : residue,
      label: a.granularity === 'element' ? 'CA | GLU 12 | A' : 'GLU 12 | A',
      position: [0, 0, 0],
    };
    return Promise.resolve({ ok: true, value });
  }) as never);
}

const selectRange = async () => {
  await plugin.api.selection.set({ target: { structures: [refs[0]], select: { address: 'A:10-14' } } });
  await settle();
};

describe('the thing’s own rows, a narrow away', () => {
  it('narrow (its button) opens the thing’s atom menu at the same point: Measure from here, the extension’s row; widen returns', async () => {
    await selectRange();
    overResidue();
    rightClick(30, 20);
    await settle();
    const [menu] = menus();
    expect(titleOf(menu)).toBe('A 10–14 · 5 residues');
    const narrow = menu.querySelector<HTMLElement>('[data-step="narrow"]')!;
    expect(narrow.getAttribute('aria-label')).toMatch(/^Narrow to GLU 12 \(/);
    expect(narrow.getAttribute('aria-disabled')).toBeNull();
    narrow.click();
    await settle();
    expect(menus()).toHaveLength(1);
    const own = menus()[0];
    expect(titleOf(own)).toBe('GLU 12 | A');
    expect(own.style.transform).toBe('translate(30px, 20px)');
    const labels = labelsOf(own);
    expect(labels).toContain('Measure from here');
    expect(labels).toContain('Copy address');
    // the tenth row, the extension's, under More…
    expect(labels.at(-1)).toBe('More…');
    rowEls(own).at(-1)!.click();
    await settle();
    expect(menus().some((x) => labelsOf(x).includes('Ping'))).toBe(true);
    closeMenus();
    await settle();
    // and back: the widen button re-opens the selection's menu
    rightClick(30, 20);
    await settle();
    menus()[0].querySelector<HTMLElement>('[data-step="narrow"]')!.click();
    await settle();
    menus()[0].querySelector<HTMLElement>('[data-step="widen"]')!.click();
    await settle();
    expect(titleOf(menus()[0])).toBe('A 10–14 · 5 residues');
    expect(labelsOf(menus()[0]).slice(0, 4)).toEqual(['Focus', 'Color…', 'Show as…', 'Hide']);
  });

  it('Alt+↓ and Alt+↑ do the same from the keyboard; Measure from here runs on the atom picked', async () => {
    await selectRange();
    overResidue();
    rightClick(30, 20);
    await settle();
    const alt = (key: string) =>
      menus()[0].dispatchEvent(new KeyboardEvent('keydown', { key, altKey: true, bubbles: true, cancelable: true }));
    alt('ArrowDown');
    await settle();
    expect(titleOf(menus()[0])).toBe('GLU 12 | A');
    alt('ArrowUp');
    await settle();
    expect(titleOf(menus()[0])).toBe('A 10–14 · 5 residues');
    alt('ArrowDown');
    await settle();
    rowEls(menus()[0])
      .find((r) => r.textContent?.trim() === 'Measure from here')!
      .click();
    await settle();
    expect(runs.find((r) => r.id === 'tool.pick')?.args).toEqual({ target: exact(refs[0], 'A:12.CA') });
    await plugin.api.tool.clear();
  });
});

describe('the bar’s summary menu, uncut', () => {
  it('its ten rows all show, More in Selection last (the canvas’s selection menu cuts at nine)', async () => {
    await selectRange();
    const button = m.el.querySelector<HTMLButtonElement>('[data-selection-bar] button[aria-haspopup="menu"]')!;
    button.click();
    await settle();
    const rows = [...document.querySelectorAll<HTMLElement>('[role="menu"] [role^="menuitem"]')].map((r) =>
      r.textContent?.trim(),
    );
    expect(rows).toEqual([
      'Focus',
      'Make a component…',
      'Measure…',
      'Clip…',
      'Ext 1',
      'Ext 2',
      'Ext 3',
      'Ext 4',
      'Ext 5',
      'More in Selection',
    ]);
    closeMenus();
    await settle();
    overResidue();
    rightClick(5, 5);
    await settle();
    const canvasRows = labelsOf(menus()[0]);
    expect(canvasRows).toHaveLength(10);
    expect(canvasRows.at(-1)).toBe('More…');
  });
});

describe('in the selection: the atom under the pointer', () => {
  const model = () => new SelectionBarModel({ plugin, run: async () => ({ ok: true }) as never });
  const thing = (ref: string) => ({
    kind: 'atom' as const,
    target: exact(ref, 'A:12'),
    label: 'GLU 12 | A',
    atom: exact(ref, 'A:12.CA'),
  });

  it('a selection in another structure: the atom menu; in the same structure: the selection’s', async () => {
    await plugin.api.selection.set({ target: { structures: [refs[1]], select: { address: 'A:12' } } });
    await settle();
    const bar = model();
    const menus = stageMenus(bar);
    expect(bar.holds(exact(refs[0], 'A:12.CA'))).toBe(false);
    expect(menus.resolve(thing(refs[0]))?.kind).toBe('atom');
    expect(bar.holds(exact(refs[1], 'A:12.CA'))).toBe(true);
    expect(menus.resolve(thing(refs[1]))?.kind).toBe('selection');
    bar.dispose();
  });

  it('a selection of volume cells only: the atom menu, nothing said', async () => {
    await plugin.api.selection.set({ part: { node: map, cells: [[0, 2] as const] } });
    await settle();
    expect(plugin.models.selection.summary.value.empty).toBe(false);
    const bar = model();
    const before = plugin.models.log.entries.value.length;
    expect(bar.holds(exact(refs[0], 'A:12.CA'))).toBe(false);
    expect(stageMenus(bar).resolve(thing(refs[0]))?.kind).toBe('atom');
    plugin.models.log.flush();
    expect(plugin.models.log.entries.value.length).toBe(before);
    bar.dispose();
  });
});

describe('failures said, not hidden', () => {
  const warnings = (code: string) => {
    plugin.models.log.flush();
    return plugin.models.log.entries.value.filter((e) => e.code === code);
  };

  it('a check that fails is false and a warning in the log; a pick of no structure is a plain false', async () => {
    await selectRange();
    const bar = new SelectionBarModel({ plugin, run: async () => ({ ok: true }) as never });
    const before = warnings('struct.viewer.selection-check-failed').length;
    const atom = exact(refs[0], 'A:12.CA');
    const spy = vi.spyOn(plugin.targets, 'resolve').mockImplementation(() => {
      throw new Error('boom');
    });
    expect(bar.holds(atom)).toBe(false);
    const said = warnings('struct.viewer.selection-check-failed');
    expect(said).toHaveLength(before + 1);
    expect(said.at(-1)).toMatchObject({ kind: 'warning', text: expect.stringContaining('boom') });
    spy.mockImplementation(() => {
      throw Object.assign(new Error('No structure to apply it to'), { code: 'struct.target.no-structure' });
    });
    expect(bar.holds(atom)).toBe(false);
    spy.mockRestore();
    expect(warnings('struct.viewer.selection-check-failed')).toHaveLength(before + 1);
    bar.dispose();
  });

  it('the selection cleared while its menu is open: Focus runs nothing and says the selection is empty', async () => {
    await selectRange();
    overResidue();
    rightClick(5, 5);
    await settle();
    const [menu] = menus();
    expect(titleOf(menu)).toBe('A 10–14 · 5 residues');
    const before = warnings('struct.selection.empty').length;
    await plugin.api.selection.clear();
    await settle();
    runs = [];
    rowEls(menu)
      .find((r) => r.textContent?.trim() === 'Focus')!
      .click();
    await settle();
    expect(runs.filter((r) => r.id === 'focus.set')).toEqual([]);
    const said = warnings('struct.selection.empty');
    expect(said).toHaveLength(before + 1);
    expect(said.at(-1)).toMatchObject({ kind: 'warning', text: expect.stringMatching(/empty|Select/) });
  });
});
