// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Selection's views over a real plugin and the real shell (viewer › Selection): the panel's summary, hint and sections
// (F-SEL-11, F-REPR-5, F-MEAS-1, F-SUP-1, F-CLIP-2), the selection bar and Restore (F-SEL-10), the tool's hint and the
// Measure button (F-MEAS-4), the atom and canvas menus (A5); each entry through its command.

import { flush } from '@molstar/ui/dom';
import { Icon } from '@molstar/ui/components/icon/icon';
import type { MenuItem } from '@molstar/ui/components/context-menu/context-menu';
import type { StructPlugin, Target } from '@molstar/struct-plugin';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { SelectionBarModel } from '../views/selection/selection-bar.js';
import { selectionChrome } from '../views/selection/selection-bar-view.js';
import { loadSelectionPanel } from '../views/selection/selection-tab.js';
import { loadCommandMenu } from '../views/menu/menu-view.js';
import {
  defaultPlugin,
  fakeFont,
  holdStyles,
  key,
  load1cbs,
  microtasks,
  mountViewer,
  labelsOf,
  nowOf,
} from './fixture.js';

holdStyles();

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
const bar = () => m!.el.querySelector('[data-selection-bar]') as HTMLElement | null;
const menuRows = () => [...document.querySelectorAll<HTMLElement>('[role="menu"] [role^="menuitem"]')];
const closeMenus = () =>
  document
    .querySelector('[role="menu"]')
    ?.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));

describe('the Selection panel (F-SEL-11)', () => {
  it('its header’s Queries opens the command menu at Select: v5’s queries by category, the shared Mode', async () => {
    // the menu's view a chunk: loaded here, so the open draws at once
    await loadCommandMenu();
    await open();
    const queries = m!.el.querySelector<HTMLButtonElement>('[data-selection-queries]')!;
    expect(queries.textContent?.trim()).toBe('Queries');
    // in the tab's header, beside its title (ui shell's `actions`)
    expect(queries.closest('header, [class*="header"]')?.textContent).toContain('Selection');
    queries.click();
    await settle();
    flush();
    expect(ran.find((r) => r.id === 'view.open-commands')).toMatchObject({ args: { group: 'select' } });
    const dialog = document.querySelector<HTMLElement>('[role="dialog"][aria-label="Commands"]')!;
    expect(dialog.querySelector('input')?.getAttribute('placeholder')).toBe('Search in Select');
    const rows = [...dialog.querySelectorAll<HTMLElement>('[role=option]')].map((r) => r.textContent ?? '');
    for (const group of ['Type', 'Structure', 'Amino acid', 'Element', 'Manipulate'])
      expect(rows.some((r) => r.includes(group))).toBe(true);
    // the menu holds the focus while open (its field)
    expect(dialog.contains(document.activeElement)).toBe(true);
    m!.viewer.menu.close();
    flush();
  });

  it('empty in Interact: the hint, Switch to Select switches the mode and the hint', async () => {
    await open();
    expect(panel().textContent).toContain('Clicks on the canvas focus now');
    button(panel(), 'Switch to Select').click();
    await settle();
    expect(plugin.models.selection.mode.value).toBe('select');
    expect(panel().textContent).toContain('Click to add, click again to remove, Shift+click a range');
  });

  it('the sections in order; nothing selected, each Apply greyed with its reason (EC-70)', async () => {
    await open();
    const ids = [...panel().querySelectorAll<HTMLElement>('[data-section]')].map((s) => s.dataset.section);
    // Make a component is Show as's New component (one card); no Focus card (the header's Focus, Scene's Focus row)
    expect(ids).toEqual(['color', 'show-as', 'measure', 'clipping', 'move', 'superpose']);
    const apply = button(section('color'), 'Apply');
    expect(apply.getAttribute('aria-disabled')).toBe('true');
    expect(apply.dataset.tip).toBe('Select something first');
  });

  it("no Focus card (decided): the header's Focus is the way in; Scene's Focus row keeps it", async () => {
    await plugin.api.selection.set({ target: 'A:10-17' });
    await open();
    expect(panel().querySelector('[data-section="focus"]')).toBeNull();
    const focus = panel().querySelector<HTMLButtonElement>('[aria-label="Selection actions"] [data-action="focus"]')!;
    expect(focus).not.toBeNull();
    focus.click();
    await settle();
    expect(ran.at(-1)).toMatchObject({ id: 'focus.set', args: { target: 'selection' } });
    await plugin.commands.run('focus.clear');
    await settle();
  });

  it('F-REPR-5 selected: the summary, and Color applies `representation.color` on the selection, listed', async () => {
    await plugin.api.representation.clearLayers({});
    await plugin.api.selection.set({ target: 'A:10-17' });
    await open();
    expect(panel().querySelector('[data-selection-summary]')?.textContent).toContain('8 residues');
    button(section('color'), 'Apply').click();
    await settle();
    expect(ran.find((r) => r.id === 'representation.color')?.args).toMatchObject({ target: 'selection' });
    expect(section('color').querySelectorAll('[data-layers] .msui-row').length).toBe(1);
    // the status names what was colored, with Undo; the mark the look's as set (the adaptive mark is off by default:
    // plugin › Selection › Marks)
    const status = m!.viewer.status.current.value;
    expect(status?.text).toBe('Colored A 10–17 · 8 residues');
    expect(labelsOf(plugin, status?.actions)).toContain('Undo');
    expect(plugin.models.canvas.shownMark.value).toBeUndefined();
    await plugin.api.representation.clearLayers({});
  });

  it('the Color section’s Custom tile: a first press picks it, a second opens its picker; picks and Apply, one step', async () => {
    await plugin.api.representation.clearLayers({});
    await plugin.api.selection.set({ target: 'A:10-17' });
    await open();
    const custom = button(section('color'), 'Custom');
    custom.click();
    await settle();
    expect(custom.getAttribute('aria-checked')).toBe('true');
    expect(custom.getAttribute('aria-expanded')).toBe('false');
    expect(document.querySelector('[role=dialog]')).toBeNull();
    custom.click();
    await settle();
    expect(custom.getAttribute('aria-expanded')).toBe('true');
    const picker = document.querySelector<HTMLElement>('[role=dialog]')!;
    expect(picker.getAttribute('aria-label')).toBe('Custom');
    const steps = plugin.models.history.steps.value.length;
    // picks set the color to apply (the tile follows), never a step of their own
    picker.querySelector<HTMLButtonElement>('[aria-label="229, 72, 77"]')!.click();
    await settle();
    expect(custom.getAttribute('style')).toMatch(/#e5484d/);
    expect(plugin.models.history.steps.value.length).toBe(steps);
    document.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    await settle();
    button(section('color'), 'Apply').click();
    await settle();
    expect(ran.filter((r) => r.id === 'representation.color').map((r) => r.args)).toEqual([
      expect.objectContaining({ target: 'selection', color: 0xe5484d }),
    ]);
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    // the custom color stays picked: a press on its tile opens the picker again
    expect(custom.getAttribute('aria-checked')).toBe('true');
    await plugin.api.representation.clearLayers({});
  });

  it('an applied layer is a row: its target as the label, its color drawn as a swatch that opens a picker', async () => {
    await plugin.api.representation.clearLayers({});
    await plugin.api.selection.set({ target: 'A:10-17' });
    await open();
    button(section('color'), 'Apply').click();
    await settle();
    const row = section('color').querySelector<HTMLElement>('[data-layers] [data-id]')!;
    expect(row.textContent).toContain('1CBS');
    // the swatch is a drawn tile (a button), not a bare `data-swatch` span
    expect(row.querySelector('[data-swatch]')).toBeNull();
    const tile = row.querySelector<HTMLButtonElement>('button[aria-haspopup=dialog]')!;
    expect(tile.getAttribute('style')).toMatch(/--msui-tile-paint: #[0-9a-f]{6}/);
    expect(row.querySelector('button[aria-label=Remove]')).not.toBeNull();
    await plugin.api.representation.clearLayers({});
  });

  it('a pick in the row’s picker runs `representation.update-layer` with the color: one undo step, the row follows', async () => {
    await plugin.api.representation.clearLayers({});
    await plugin.api.selection.set({ target: 'A:10-17' });
    await open();
    button(section('color'), 'Apply').click();
    await settle();
    const rowOf = () => section('color').querySelector<HTMLElement>('[data-layers] [data-id]')!;
    const steps = plugin.models.history.steps.value.length;
    rowOf().querySelector<HTMLButtonElement>('button[aria-haspopup=dialog]')!.click();
    await settle();
    document.querySelector<HTMLElement>('[role=dialog] [aria-label="229, 72, 77"]')!.click();
    await settle();
    const update = ran.filter((r) => r.id === 'representation.update-layer');
    expect(update.map((r) => r.args)).toEqual([expect.objectContaining({ value: 0xe5484d })]);
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    expect(rowOf().textContent).toContain('#e5484d');
    expect(rowOf().querySelector('button[aria-haspopup=dialog]')!.getAttribute('style')).toMatch(/#e5484d/);
    await plugin.api.representation.clearLayers({});
  });

  it('a transparency layer’s slider: a drag is one undo step (`update-layer` coalesced by the gesture)', async () => {
    await plugin.api.representation.clearLayers({});
    await plugin.api.selection.set({ target: 'A:10-17' });
    await plugin.api.representation.addLayer({ target: 'selection', kind: 'transparency', value: 0.4 });
    await open();
    await settle();
    const range = section('color').querySelector<HTMLInputElement>('[data-layers] input[type=range]')!;
    expect(range.value).toBe('40');
    const steps = plugin.models.history.steps.value.length;
    range.dispatchEvent(new Event('pointerdown', { bubbles: true }));
    for (const v of ['50', '60', '70']) {
      range.value = v;
      range.dispatchEvent(new Event('input', { bubbles: true }));
      await new Promise((r) => requestAnimationFrame(() => r(undefined)));
      await settle();
    }
    window.dispatchEvent(new Event('pointerup'));
    expect(
      ran.filter((r) => r.id === 'representation.update-layer').map((r) => (r.args as { value: number }).value),
    ).toEqual([0.5, 0.6, 0.7]);
    // the next command ends the gesture's step: the three updates and the clear are two steps
    await plugin.api.representation.clearLayers({});
    expect(plugin.models.history.steps.value.length).toBe(steps + 2);
  });

  it('reorder runs `representation.move-layer` (the arrows on the grip); remove and Clear all are commands', async () => {
    await plugin.api.representation.clearLayers({});
    await plugin.api.selection.set({ target: 'A:10-17' });
    await plugin.api.representation.addLayer({ target: 'selection', kind: 'color', value: 0xe5484d });
    await plugin.api.selection.set({ target: 'A:20-25' });
    await plugin.api.representation.addLayer({ target: 'selection', kind: 'transparency', value: 0.4 });
    await plugin.api.selection.set({ target: 'A:10-25' });
    await open();
    await settle();
    const rows = () => [...section('color').querySelectorAll<HTMLElement>('[data-layers] [data-id]')];
    const [first, second] = rows().map((r) => r.dataset.id);
    key(rows()[1].querySelector('[data-grip]')!, 'ArrowUp');
    await settle();
    expect(ran.filter((r) => r.id === 'representation.move-layer').map((r) => r.args)).toEqual([
      { ref: second, to: 0 },
    ]);
    expect(rows().map((r) => r.dataset.id)).toEqual([second, first]);
    rows()[0].querySelector<HTMLButtonElement>('button[aria-label=Remove]')!.click();
    await settle();
    expect(ran.filter((r) => r.id === 'representation.remove-layer').map((r) => r.args)).toEqual([{ ref: second }]);
    expect(rows().length).toBe(1);
    await plugin.api.representation.clearLayers({});
  });

  it("Color: no Reset; each entry its ✕, Clear all at the footer's start (one step), the erase on the selection its own named action", async () => {
    await plugin.api.representation.clearLayers({});
    await plugin.api.selection.set({ target: 'A:10-17' });
    await plugin.api.representation.addLayer({ target: 'selection', kind: 'color', value: 0xe5484d });
    await plugin.api.representation.addLayer({ target: 'selection', kind: 'transparency', value: 0.4 });
    await open();
    await settle();
    const body = section('color');
    const buttons = () => [...body.querySelectorAll<HTMLButtonElement>('button')].map((b) => b.textContent?.trim());
    expect(buttons()).not.toContain('Reset');
    // one Clear all: the footer's, at its start (before Apply), none under the list
    expect(buttons().filter((t) => t === 'Clear all')).toHaveLength(1);
    const footer = [...body.querySelectorAll<HTMLButtonElement>('button')].find(
      (b) => b.textContent?.trim() === 'Clear all',
    )!;
    expect(body.querySelector('[data-layers] [role="toolbar"]')).toBeNull();
    expect(footer.nextElementSibling?.textContent).toContain('Apply');
    // each entry its ✕
    expect(body.querySelectorAll('[data-layers] [data-id] button[aria-label=Remove]')).toHaveLength(2);
    // v5's erase on the selection: named for the kind
    const erase = body.querySelector<HTMLButtonElement>('[data-action="erase"]')!;
    expect(erase.getAttribute('aria-label')).toBe('Clear color on the selection');
    const steps = plugin.models.history.steps.value.length;
    footer.click();
    await settle();
    expect(body.querySelectorAll('[data-layers] [data-id]')).toHaveLength(0);
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
  });

  it("Color: the kind a strip of icons (its name in the heading and each tooltip, as Scene's Type); the swatches one line of nine columns", async () => {
    await open();
    const body = section('color');
    const groups = [...body.querySelectorAll<HTMLElement>('[role="radiogroup"]')];
    expect(groups).toHaveLength(2);
    // the kind: four icons, no names on them (they would wrap: ui styles §5), each named for its tooltip
    const kind = groups[0];
    const kinds = [...kind.querySelectorAll<HTMLElement>('[role="radio"]')];
    expect(kinds.map((k) => k.getAttribute('aria-label'))).toEqual(['Color', 'Transparency', 'Glow', 'Material']);
    expect(kinds.every((k) => k.querySelector('svg'))).toBe(true);
    expect(body.textContent).toContain('Kind');
    // the swatches (tiles, no names)
    const swatches = groups[1];
    expect(swatches.querySelectorAll('[role="radio"]')).toHaveLength(9);
    expect(swatches.textContent).toBe('');
    expect(swatches.style.getPropertyValue('--msui-swatches-columns')).toBe('9');
    kinds[1].click();
    await settle();
    expect(m!.viewer.root.querySelector('[data-section="color"]')!.textContent).toContain('Transparency');
    // the amount's form in the swatches' place
    expect(section('color').querySelectorAll('[role="radiogroup"]')).toHaveLength(1);
    expect(section('color').querySelector('input[type="range"]')).not.toBeNull();
  });

  it("Show as, one card: Type and Action selects; Replace names its Apply; New component its Name (the selection's words) and None", async () => {
    await plugin.api.selection.set({ target: 'A:10-17' });
    await open();
    await m!.viewer.run('view.show-section', { view: 'core.tab.selection', section: 'show-as' });
    await settle();
    const body = section('show-as');
    expect(body.querySelector('[role="radiogroup"]')).toBeNull();
    const pick = async (field: string, option: string) => {
      body.querySelector<HTMLElement>(`button[aria-label="${field}"]`)!.click();
      await settle();
      [...document.querySelectorAll<HTMLElement>('[role="option"]')].find((o) => o.textContent === option)!.click();
      await settle();
    };
    // the hint: a removal is Scene's
    expect(body.querySelector('[data-show-as-hint]')!.textContent).toContain('Scene');
    await pick('Action', 'New component');
    const name = body.querySelector<HTMLInputElement>('input[aria-label="Name"]')!;
    // the selection's words as its placeholder (the name at Apply), the field itself the person's
    expect(name.value).toBe('');
    expect(name.placeholder).not.toBe('');
    expect(name.placeholder).not.toMatch(/Nothing selected/);
    expect(button(body, 'Make component')).toBeDefined();
    body.querySelector<HTMLElement>('button[aria-label="Type"]')!.click();
    await settle();
    expect([...document.querySelectorAll('[role="option"]')].map((o) => o.textContent)).toContain('None');
    document.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    await settle();
    await pick('Action', 'Replace');
    expect(body.querySelector('input[aria-label="Name"]')).toBeNull();
    // the footer's Apply, named Replace (the Action field shows the word too)
    [...body.querySelectorAll<HTMLButtonElement>('button')]
      .filter((b) => b.textContent?.trim() === 'Replace')
      .at(-1)!
      .click();
    await settle();
    expect(ran.find((r) => r.id === 'representation.set')?.args).toMatchObject({ target: 'selection', replace: true });
    await plugin.commands.run('history.undo');
    await settle();
  });

  it('one icon-strip size (ui styles §10): Color’s Kind, Measure’s kinds and Clipping’s Cut drawn as large strips', async () => {
    await open();
    const strips: string[] = [];
    for (const id of ['color', 'measure', 'clipping'] as const) {
      await m!.viewer.run('view.show-section', { view: 'core.tab.selection', section: id });
      await settle();
      // every icon-only choice strip is lg, every icon-only action strip a strip
      for (const well of section(id).querySelectorAll('[data-icons]'))
        strips.push(`${id}:${well.closest('[data-size]')?.getAttribute('data-size')}`);
      for (const bar of section(id).querySelectorAll('[role="toolbar"][data-strip]')) strips.push(`${id}:strip`);
    }
    expect(strips).toEqual(['color:lg', 'measure:strip', 'clipping:lg']);
  });

  it('F-MEAS-1 a section asked for opens (`view.show-section`); the others fold', async () => {
    await open();
    await m!.viewer.run('view.show-section', { view: 'core.tab.selection', section: 'measure' });
    await settle();
    const header = (id: string) => section(id).querySelector('[aria-expanded]') as HTMLElement;
    expect(header('measure').getAttribute('aria-expanded')).toBe('true');
    expect(header('color').getAttribute('aria-expanded')).toBe('false');
    expect(section('measure').textContent).toContain('none picked');
  });

  it('Measure: the points numbered with their names (grip, remove); each kind a row saying what it takes; no Add', async () => {
    await plugin.api.selection.set({ target: 'A:10', granularity: 'residue' });
    await open();
    await m!.viewer.run('view.show-section', { view: 'core.tab.selection', section: 'measure' });
    await settle();
    const rows = () => [...section('measure').querySelectorAll<HTMLElement>('[data-picks] > [data-id]')];
    expect(rows()).toHaveLength(1);
    expect(rows()[0].querySelector('[data-point-number]')?.textContent).toBe('1');
    expect(rows()[0].textContent).toMatch(/[A-Z]{3} 10 · A/);
    expect(rows()[0].textContent).toContain('1CBS');
    // the section has no Apply: a kind's row adds it
    expect(section('measure').querySelector('footer, [data-action-footer]')).toBeNull();
    expect(buttons(section('measure')).some((b) => b.textContent?.trim() === 'Add')).toBe(false);
    // the kinds are actions: a toolbar of buttons, each named by its kind, what it takes in its tooltip
    const kind = (k: string) => section('measure').querySelector<HTMLElement>(`[data-kinds] [data-action="${k}"]`)!;
    expect(kind('distance').tagName).toBe('BUTTON');
    expect(kind('distance').closest('[role="toolbar"]')?.getAttribute('aria-label')).toBe('Measure');
    expect(kind('distance').getAttribute('aria-label')).toBe('Distance');
    expect(kind('distance').getAttribute('aria-disabled')).toBe('true');
    expect(kind('distance').dataset.tip).toBe('A distance needs 2 points, 1 picked');
    expect(kind('label').dataset.tip).toContain('of the selection');
    // greyed: a press runs nothing
    kind('distance').click();
    await settle();
    expect(ran.some((r) => r.id === 'measurement.add')).toBe(false);
    await plugin.api.selection.add({ target: 'A:20', granularity: 'residue' });
    await plugin.api.selection.add({ target: 'A:30', granularity: 'residue' });
    await settle();
    expect(rows().map((r) => r.querySelector('[data-point-number]')?.textContent)).toEqual(['1', '2', '3']);
    expect(kind('distance').hasAttribute('aria-disabled')).toBe(false);
    expect(kind('distance').dataset.tip).toContain('points 2–3');
    expect(kind('angle').dataset.tip).toContain('points 1–3');
    const atoms = plugin.models.selection.summary.value.count.atoms;
    button(rows()[0], 'Remove').click();
    await settle();
    expect(ran.some((r) => r.id === 'selection.remove-addition')).toBe(true);
    expect(rows()).toHaveLength(2);
    expect(plugin.models.selection.summary.value.count.atoms).toBe(atoms);
    // the first cannot go up: nothing runs
    rows()[0]
      .querySelector('[data-grip]')!
      .dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowUp', bubbles: true, cancelable: true }));
    await settle();
    expect(ran.some((r) => r.id === 'selection.move-addition')).toBe(false);
  });

  it('a click on a kind adds it at once (one step); Added lists it with its value and points', async () => {
    await plugin.api.selection.set({ target: 'A:1.CA', granularity: 'element' });
    await plugin.api.selection.add({ target: 'A:2.CA', granularity: 'element' });
    await open();
    await m!.viewer.run('view.show-section', { view: 'core.tab.selection', section: 'measure' });
    await settle();
    const steps = plugin.models.history.steps.value.length;
    const distance = section('measure').querySelector<HTMLElement>('[data-kinds] [data-action="distance"]')!;
    distance.click();
    await settle();
    expect(ran.filter((r) => r.id === 'measurement.add').map((r) => r.args)).toEqual([{ kind: 'distance' }]);
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    const added = () => [...section('measure').querySelectorAll<HTMLElement>('[data-measurements] [data-measurement]')];
    expect(added()).toHaveLength(1);
    expect(added()[0].textContent).toMatch(/Distance \d+\.\d\d \u212B/);
    expect(added()[0].textContent).toContain('CA · PRO 1 · A – CA · ASN 2 · A');
    await plugin.api.measurement.remove({
      ref: plugin.models.scene.roots.value.find((n) => n.kind === 'measurement')!.id,
    });
    await settle();
    expect(added()).toHaveLength(0);
  });

  it('Measure’s picks are dragged by their grips (viewer › Visual language, a list that can be reordered is dragged)', async () => {
    await plugin.api.selection.set({ target: 'A:10', granularity: 'residue' });
    await plugin.api.selection.add({ target: 'A:20', granularity: 'residue' });
    await plugin.api.selection.add({ target: 'A:30', granularity: 'residue' });
    await open();
    await m!.viewer.run('view.show-section', { view: 'core.tab.selection', section: 'measure' });
    await settle();
    const list = section('measure').querySelector<HTMLElement>('[data-picks]')!;
    const rows = () => [...list.querySelectorAll<HTMLElement>(':scope > [data-id]')];
    expect(rows().map((r) => r.dataset.id)).toEqual(['0', '1', '2']);
    // rows 20 px tall (jsdom lays nothing out)
    rows().forEach((r, i) => {
      r.getBoundingClientRect = () => ({ top: i * 20, height: 20, bottom: i * 20 + 20 }) as DOMRect;
    });
    const at = (type: string, y: number) =>
      new PointerEvent(type, {
        bubbles: true,
        cancelable: true,
        clientX: 0,
        clientY: y,
        button: 0,
        buttons: type === 'pointerup' ? 0 : 1,
        pointerId: 1,
      });
    const before = plugin.models.selection.additions.value;
    // the first pick dragged below the last
    rows()[0].querySelector('[data-grip]')!.dispatchEvent(at('pointerdown', 5));
    list.dispatchEvent(at('pointermove', 55));
    expect(rows()[2].getAttribute('data-drop')).toBe('after');
    list.dispatchEvent(at('pointerup', 55));
    await settle();
    expect(ran.filter((r) => r.id === 'selection.move-addition').map((r) => r.args)).toEqual([{ index: 0, to: 2 }]);
    expect(plugin.models.selection.additions.value).toEqual([before[1], before[2], before[0]]);
    expect(rows().some((r) => r.hasAttribute('data-drop') || r.hasAttribute('data-dragging'))).toBe(false);
  });

  it('a measurement’s row: its options toggle opens them under it in a well (each field one `set-options { ref }`); its "…": Hide, Focus, Remove', async () => {
    await plugin.api.selection.set({ target: 'A:1.CA', granularity: 'element' });
    await plugin.api.selection.add({ target: 'A:2.CA', granularity: 'element' });
    await plugin.api.selection.add({ target: 'A:3.CA', granularity: 'element' });
    await open();
    await m!.viewer.run('view.show-section', { view: 'core.tab.selection', section: 'measure' });
    await settle();
    section('measure').querySelector<HTMLElement>('[data-kinds] [data-action="angle"]')!.click();
    await settle();
    const row = () => section('measure').querySelector<HTMLElement>('[data-measurement]')!;
    expect(row().textContent).toMatch(/Angle \d+\.\d\d°/);
    const ref = row().dataset.measurement!;
    // the row's menu button, by its role: it names what the menu holds; Options is the row's own toggle
    const more = row().querySelector<HTMLButtonElement>('button[aria-haspopup="menu"]')!;
    expect(more.getAttribute('aria-label')).toBe('More: hide, focus, select, remove');
    more.click();
    flush();
    expect(menuRows().map((r) => r.textContent?.trim())).toEqual(['Hide', 'Focus', 'Select its points', 'Remove']);
    closeMenus();
    const toggle = button(row(), 'Options');
    // a disclosure: aria-expanded and aria-controls (the well's id), never aria-pressed too
    expect(toggle.hasAttribute('aria-pressed')).toBe(false);
    expect(toggle.getAttribute('aria-expanded')).toBe('false');
    toggle.click();
    await settle();
    expect(button(row(), 'Options').getAttribute('aria-expanded')).toBe('true');
    const well = row().querySelector('[data-row-options]')!;
    expect(button(row(), 'Options').getAttribute('aria-controls')).toBe(well.id);
    // shown while open: it says the row's state
    expect(button(row(), 'Options').dataset.rowState).toBe('');
    expect(row().querySelector('[data-row-options] [data-measure-form]')).not.toBeNull();
    // its own options, the angle's: under its row
    const form = () => row().querySelector<HTMLElement>('[data-measure-form]')!;
    expect(form().textContent).toContain('Label');
    expect(form().textContent).toContain('Text size');
    expect(form().textContent).toContain('Line width');
    const input = form().querySelector<HTMLInputElement>('input')!;
    input.value = 'Backbone';
    input.dispatchEvent(new Event('change', { bubbles: true }));
    await settle();
    expect(ran.filter((r) => r.id === 'measurement.set-options').map((r) => r.args)).toEqual([
      { ref, values: { customText: 'Backbone' } },
    ]);
    // the eye: one name, pressed while shown; hidden, not pressed and shown while idle
    const eye = () => row().querySelector<HTMLButtonElement>('button[data-eye]')!;
    expect(eye().getAttribute('aria-label')).toMatch(/^Visibility of /);
    expect(eye().getAttribute('aria-pressed')).toBe('true');
    const name = eye().getAttribute('aria-label');
    eye().click();
    await settle();
    expect(ran.filter((r) => r.id === 'measurement.set-visibility').map((r) => r.args)).toEqual([
      { ref, visible: false },
    ]);
    expect(eye().getAttribute('aria-label')).toBe(name);
    expect(eye().getAttribute('aria-pressed')).toBe('false');
    expect(eye().dataset.rowState).toBe('');
    row().querySelector<HTMLButtonElement>('button[aria-haspopup="menu"]')!.click();
    flush();
    menuRows()
      .find((r) => r.textContent?.trim() === 'Focus')!
      .click();
    await settle();
    expect(ran.some((r) => r.id === 'camera.frame')).toBe(true);
    row().querySelector<HTMLButtonElement>('button[aria-haspopup="menu"]')!.click();
    flush();
    menuRows()
      .find((r) => r.textContent?.trim() === 'Remove')!
      .click();
    await settle();
    expect(section('measure').querySelector('[data-measurement]')).toBeNull();
  });

  it('the Points header’s toggle: the measure tool (pressed while on, its tooltip says how it stops), the toolbar’s same tool', async () => {
    await open();
    await m!.viewer.run('view.show-section', { view: 'core.tab.selection', section: 'measure' });
    await settle();
    const toggle = button(section('measure'), 'Pick points on the canvas · Esc stops');
    expect(toggle.getAttribute('aria-pressed')).toBe('false');
    toggle.focus();
    toggle.click();
    await settle();
    expect(ran.filter((r) => r.id === 'tool.set').map((r) => r.args)).toEqual([{ tool: 'measure' }]);
    expect(plugin.models.tool.value?.id).toBe('measure');
    // the same element, pressed, still focused
    expect(button(section('measure'), 'Pick points on the canvas · Esc stops')).toBe(toggle);
    expect(toggle.getAttribute('aria-pressed')).toBe('true');
    expect(document.activeElement).toBe(toggle);
    toggle.click();
    await settle();
    expect(plugin.models.tool.value).toBeUndefined();
    expect(toggle.getAttribute('aria-pressed')).toBe('false');
  });

  it('the summary menu (…): its rows; Save as… opens the name row', async () => {
    await plugin.api.selection.set({ target: 'ligand' });
    await open();
    const more = button(panel().querySelector('[data-selection-summary]')!, 'More');
    expect(more.getAttribute('aria-haspopup')).toBe('menu');
    more.click();
    flush();
    expect(menuRows().map((r) => r.textContent?.trim())).toEqual(
      expect.arrayContaining(['Previous selection', 'Named selections', 'Save as…', 'Subtract from every component']),
    );
    expect(menuRows().some((r) => r.textContent?.includes('Invert'))).toBe(false);
    menuRows()
      .find((r) => r.textContent?.includes('Save as'))!
      .click();
    await settle();
    expect(button(panel(), 'Save')).toBeDefined();
  });

  it('the summary’s actions: one toolbar, Focus, Clear, Select all, Invert as icon buttons, Expand to and Around as menus', async () => {
    await open();
    const row = () => panel().querySelector<HTMLElement>('[data-selection-summary] [role="toolbar"]')!;
    expect(row().getAttribute('aria-label')).toBe('Selection actions');
    expect(buttons(row()).map((b) => b.getAttribute('aria-label'))).toEqual([
      'Focus',
      'Clear',
      'Select all',
      'Invert',
      'Expand to',
      'Around',
    ]);
    // the plain ones are icon buttons (their label only where the toolbar is wide); the menus keep a short label
    expect(buttons(row()).map((b) => b.hasAttribute('data-icon-tool'))).toEqual([true, true, true, true, false, false]);
    // Clear's glyph a dashed outline crossed out (`square-dashed-x`; a close stays `x`), as the bar's and the command's
    const glyph = (name: 'square-dashed-x') => Icon({ name }).innerHTML;
    expect(button(row(), 'Clear').querySelector('svg')?.innerHTML).toBe(glyph('square-dashed-x'));
    expect(plugin.commands.get('selection.clear')?.icon).toBe('square-dashed-x');
    expect(button(row(), 'Expand to').textContent?.trim()).toBe('Expand');
    // nothing selected: the ones that need a selection greyed with the reason, still focusable
    const blocked = () => buttons(row()).map((b) => b.getAttribute('aria-disabled') === 'true');
    expect(blocked()).toEqual([true, true, false, false, true, true]);
    expect(buttons(row()).every((b) => !b.disabled)).toBe(true);
    expect(button(row(), 'Around').dataset.tip).toBe('Select something first');
    button(row(), 'Select all').click();
    await settle();
    expect(ran.some((r) => r.id === 'selection.all')).toBe(true);
    expect(blocked()).toEqual([false, false, false, false, false, false]);
    const around = button(row(), 'Around');
    expect(around.getAttribute('aria-haspopup')).toBe('menu');
    around.click();
    flush();
    expect(menuRows().map((r) => r.textContent?.trim())).toEqual(['Within 3 Å', 'Within 5 Å', 'Within 8 Å']);
    closeMenus();
    await plugin.api.selection.set({ target: 'ligand' });
    await settle();
    button(row(), 'Expand to').click();
    flush();
    menuRows()
      .find((r) => r.textContent?.includes('Whole chains'))!
      .click();
    await settle();
    expect(ran.filter((r) => r.id === 'selection.expand').map((r) => r.args)).toEqual([{ by: 'chain' }]);
  });
});

describe('the selection bar (F-SEL-10)', () => {
  it('shown while something is selected: its actions run their commands; Clear leaves Restore', async () => {
    await open();
    expect(bar()).toBeNull();
    await plugin.api.selection.set({ target: 'ligand' });
    await settle();
    expect(bar()).not.toBeNull();
    // the selection's words: where, then how many (one residue by its name)
    const what = plugin.models.selection.summary.value.label;
    button(bar()!, 'Hide').click();
    await settle();
    expect(ran.some((r) => r.id === 'representation.hide')).toBe(true);
    // the status toast says what was done, with Undo (as Move's "Placed")
    const toast = m!.viewer.status.current.value;
    expect(toast?.text).toBe(`Hidden: ${what}, transparency 100 %`);
    expect(what).toBe('REA 200 A');
    expect(labelsOf(plugin, toast?.actions)).toEqual(['Undo']);
    expect(plugin.models.history.steps.value[0].label).toBe(`Hide ${what}`);
    button(bar()!, 'Color').click();
    await settle();
    expect(ran.at(-1)).toMatchObject({ id: 'view.show-section', args: { section: 'color' } });
    const x = button(bar()!, 'Clear the selection');
    expect(x.querySelector('svg')?.innerHTML).toBe(Icon({ name: 'square-dashed-x' }).innerHTML);
    x.click();
    await settle();
    // a toast (ui's StatusPill): the words, Restore a button with its icon (never text after a dot), its time a ring around Restore
    expect(bar()?.textContent).toContain('Selection cleared');
    expect(bar()?.textContent).not.toContain('·');
    expect(bar()!.querySelector('.msui-status-status-line-timed .msui-status-status-line-ring')).not.toBeNull();
    const restore = [...bar()!.querySelectorAll('button')].find((b) => b.textContent === 'Restore')!;
    expect(restore.querySelector('svg')).not.toBeNull();
    restore.click();
    await settle();
    expect(plugin.models.selection.summary.value.count.atoms).toBeGreaterThan(0);
    await plugin.api.representation.show({ target: 'ligand' });
  });

  it("Select mode's canvas clicks add and toggle (v5's): the bar and the panel's summary follow", async () => {
    await open();
    await plugin.api.selection.setMode({ mode: 'select' });
    const ref = plugin.models.scene.roots.value[0].id;
    // each a first click (`count: 1`): the same residue again is a toggle, not a double click
    const clickAt = async (address: string, shift = false) => {
      plugin.input.gesture({
        surface: 'canvas',
        gesture: 'click',
        count: 1,
        target: { structures: [ref], select: { address } },
        ...(shift ? { modifiers: { shift: true, alt: false, control: false, meta: false } } : {}),
      });
      await settle();
    };
    const summary = () => panel().querySelector('[data-selection-summary]')?.textContent ?? '';
    await clickAt('A:10');
    await clickAt('A:20');
    await clickAt('A:30');
    expect(bar()?.textContent).toContain('3 residues');
    expect(summary()).toContain('3 residues');
    await clickAt('A:20');
    expect(bar()?.textContent).toContain('2 residues');
    expect(summary()).toContain('2 residues');
    // Shift: the range from the last pick (A 20) to A 25, added
    await clickAt('A:25', true);
    expect(bar()?.textContent).toContain('8 residues');
    expect(summary()).toContain('8 residues');
  });

  it('Restore goes after `restoreMs`', async () => {
    const timers: (() => void)[] = [];
    const model = new SelectionBarModel({
      plugin,
      run: (id, args) => (plugin.commands as never as { run: (i: string, a?: object) => never }).run(id, args),
      restoreMs: 10,
      timers: { setTimeout: (fn) => timers.push(fn), clearTimeout() {} },
    });
    await plugin.api.selection.set({ target: 'ligand' });
    await plugin.api.selection.clear();
    expect(model.state.value).toEqual({ kind: 'restore' });
    timers.shift()?.();
    expect(model.state.value).toBeUndefined();
    model.dispose();
  });

  it("Restore's toast held on hover and focus: its time stops, and the rest runs on leaving", async () => {
    const timers = new Map<number, { fn: () => void; ms: number }>();
    let n = 0;
    let clock = 0;
    const model = new SelectionBarModel({
      plugin,
      run: (id, args) => (plugin.commands as never as { run: (i: string, a?: object) => never }).run(id, args),
      restoreMs: 5000,
      timers: {
        setTimeout: (fn, ms) => (timers.set(++n, { fn, ms }), n),
        clearTimeout: (id) => timers.delete(id as number),
        now: () => clock,
      },
    });
    await plugin.api.selection.set({ target: 'ligand' });
    await plugin.api.selection.clear();
    expect(model.restoreMs).toBe(5000);
    expect([...timers.values()].map((t) => t.ms)).toEqual([5000]);
    // 2 s pass, then the pointer holds it for 10 s: the 3 s left run on leaving, not 5 s again nor 0
    clock = 2000;
    model.holdRestore(true);
    expect(timers.size).toBe(0);
    clock = 12000;
    expect(model.state.value).toEqual({ kind: 'restore' });
    model.holdRestore(false);
    const [rest] = [...timers.values()];
    expect(rest.ms).toBe(3000);
    rest.fn();
    expect(model.state.value).toBeUndefined();
    model.dispose();
  });
});

describe('the measure tool on the stage (F-MEAS-4)', () => {
  it('the toolbar’s Measure turns the tool on (pressed), its chip shows with the picks; Done ends it', async () => {
    await open();
    await m!.viewer.run('tool.set', { tool: 'measure', args: { kind: 'distance' } });
    await settle();
    const hint = m!.el.querySelector('[data-stage-hint]') as HTMLElement;
    // over the canvas (the stage's overlays), not in the bottom row; its text whole
    expect(hint.closest('[data-msui-stage-row]')).toBeNull();
    expect(hint.querySelector('strong')?.textContent).toBe('Measure');
    expect(hint.textContent).toContain('Click two atoms for a distance');
    expect(hint.querySelector('kbd')?.textContent).toBe('Esc');
    await plugin.api.tool.pick({ target: 'A:1.CA' });
    await settle();
    expect(hint.textContent).toContain('1 of 2 picked');
    // its kinds on the chip: Angle turns the tool on again at that kind, the picks counting to three
    const angle = [...hint.querySelectorAll<HTMLElement>('[role=radio]')].find((r) => r.textContent === 'Angle')!;
    angle.click();
    await settle();
    expect(plugin.models.tool.value?.args).toMatchObject({ kind: 'angle' });
    const chip = m!.el.querySelector('[data-stage-hint]') as HTMLElement;
    expect(chip.textContent).toContain('Click three atoms for an angle');
    button(chip, 'Done').click();
    await settle();
    // the toolbar's Measure menu: its kinds, each the tool on at it
    const place = m!.viewer.spec.places.find((p) => p.id === 'core.toolbar.measure') as unknown as {
      menu(v: unknown): MenuItem[];
    };
    const items = place.menu(m!.viewer);
    expect(items.map((i) => i.id)).toEqual(['measure:distance', 'measure:angle', 'measure:dihedral', 'measure:label']);
    nowOf(plugin, items[2]).run!();
    await settle();
    expect(plugin.models.tool.value?.args).toMatchObject({ kind: 'dihedral' });
    await m!.viewer.run('tool.clear');
    await settle();
    expect(plugin.models.tool.value).toBeUndefined();
    expect(m!.el.querySelector('[data-stage-hint]')).toBeNull();
    await plugin.api.measurement.cancel().catch(() => undefined);
  });
});

const thing = (target: Target) => ({ kind: 'atom' as const, target, label: '' });

describe('the atom and canvas menus (A5)', () => {
  const model = () =>
    new SelectionBarModel({
      plugin,
      run: (id, args) => (plugin.commands as never as { run: (i: string, a?: object) => never }).run(id, args),
    });
  const target: Target = { select: { address: 'A:12' } } as Target;

  it('the atom menu: its rows in the matrix’s order, each its command; Color… a picture per color', async () => {
    const b = model();
    const items = b.menus.atom({ ...thing(target), atom: { select: { address: 'A:12.CA' } } as Target });
    expect(items.map((i) => i.label)).toEqual([
      'Focus',
      'Show surroundings',
      'Color…',
      'Show as…',
      'Hide',
      'Select',
      'Measure from here',
      'Make a component',
      'Copy address',
      'Select mode',
    ]);
    expect(items[2].items?.[0].picture).toEqual({ color: '#e15759' });
    // nothing selected: Add would be Select, so there is none
    const add = () => b.menus.atom(thing(target)).find((i) => i.id === 'add');
    expect(add()).toBeUndefined();
    nowOf(plugin, items[5]).run!();
    await settle();
    expect(add()).toMatchObject({ command: 'selection.add', values: { target } });
    expect(plugin.models.selection.summary.value.label).toBe('SER 12 A (6 atoms)');
    items[6].run!();
    await settle();
    expect(plugin.models.tool.value?.id).toBe('measure');
    expect(plugin.models.measureTool.value?.picks).toHaveLength(1);
    b.dispose();
  });

  // what `scene.pick` gives the atom menu: the picked atoms exactly (a bundle), never an address
  const picked = (address: string): Target => {
    const [ref, part] = [...plugin.targets.resolve(address).byStructure][0];
    return { structures: [ref], select: { bundle: part.bundle } } as Target;
  };
  const rowsOf = (b: SelectionBarModel, t: Target) => b.menus.atom({ ...thing(t), atom: t });

  it('the atom menu on a picked residue: Color… › Orange colors it (a query, never atoms), one undo step', async () => {
    await plugin.api.representation.clearLayers({});
    const b = model();
    const steps = plugin.models.history.steps.value.length;
    const color = rowsOf(b, picked('A:12')).find((i) => i.id === 'color')!;
    color.items!.find((i) => i.label === 'Orange')!.run!();
    await settle();
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    const structure = plugin.models.scene.roots.value[0].id;
    const layers = plugin.models.looks.layers(structure).value;
    expect(layers).toMatchObject([
      { kind: 'color', value: 0xf28e2b, target: { select: { expression: expect.anything() } } },
    ]);
    expect(plugin.targets.resolve({ structures: [structure], select: layers[0].target.select }).count.atoms).toBe(
      plugin.targets.resolve('A:12').count.atoms,
    );
    await plugin.commands.run('history.undo');
    await settle();
    expect(plugin.models.looks.layers(structure).value).toEqual([]);
    b.dispose();
  });

  it('the picked residue hidden (`representation.hide` on the atom menu’s target), Show as… and Make a component: one step each', async () => {
    await plugin.api.representation.clearLayers({});
    const b = model();
    const structure = plugin.models.scene.roots.value[0].id;
    let steps = plugin.models.history.steps.value.length;
    const hide = await plugin.commands.run('representation.hide', { target: picked('A:12') });
    expect(hide.ok).toBe(true);
    expect(plugin.models.history.steps.value.length).toBe(++steps);
    expect(plugin.models.looks.layers(structure).value).toMatchObject([{ kind: 'transparency', value: 1 }]);
    await plugin.commands.run('history.undo');
    steps--;
    const rows = rowsOf(b, picked('A:12'));
    rows.find((i) => i.id === 'show-as')!.items!.find((i) => i.id === 'spacefill')!.run!();
    await settle();
    expect(plugin.models.history.steps.value.length).toBe(++steps);
    // a residue no earlier test made a component of
    nowOf(
      plugin,
      rowsOf(b, picked('A:77')).find((i) => i.id === 'component'),
    ).run!();
    await settle();
    expect(plugin.models.history.steps.value.length).toBe(++steps);
    await plugin.commands.run('history.undo');
    await plugin.commands.run('history.undo');
    await settle();
    b.dispose();
  });

  it('the canvas menu: the mode, Select all, Reset camera, Previous view, Export; Clear selection with one', async () => {
    // the viewer's `view.open` takes Screenshot to the export card
    await open();
    const b = model();
    const items = b.menus.canvas();
    expect(items.map((i) => i.label)).toEqual([
      'Select mode',
      'Select all',
      'Reset camera',
      'Previous view',
      'Export image…',
    ]);
    await plugin.api.selection.set({ target: 'A:12' });
    expect(b.menus.canvas().find((i) => i.id === 'clear-selection')?.icon).toBe('square-dashed-x');
    await plugin.api.selection.clear();
    b.dispose();
  });

  it('a right-click on the canvas with no view opens the canvas menu', async () => {
    await open();
    const canvas = m!.el.querySelector('[data-struct-canvas]') as HTMLElement;
    canvas.dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 5, clientY: 5 }));
    await settle();
    expect(menuRows().map((r) => r.textContent?.trim())).toContain('Reset cameraR');
    closeMenus();
  });
});

describe('the fix round: keys, focus, menus once', () => {
  const keydown = (target: EventTarget, key: string) => {
    const e = new KeyboardEvent('keydown', { key, bubbles: true, cancelable: true, composed: true });
    target.dispatchEvent(e);
    return e;
  };

  it('“Measure from here” keeps the running kind: an angle in progress takes the atom as its next pick', async () => {
    await open();
    await plugin.api.tool.set({ tool: 'measure', args: { kind: 'angle' } });
    await plugin.api.tool.pick({ target: 'A:1.CA' });
    const b = new SelectionBarModel({
      plugin,
      run: (id, args) => (plugin.commands as never as { run: (i: string, a?: object) => never }).run(id, args),
    });
    const row = b.menus
      .atom({
        ...thing({ select: { address: 'A:12' } } as Target),
        atom: { select: { address: 'A:12.CA' } } as Target,
      })
      .find((i) => i.id === 'measure')!;
    row.run();
    await settle();
    expect(plugin.models.measureTool.value).toMatchObject({
      kind: 'angle',
      picks: [expect.anything(), expect.anything()],
    });
    b.dispose();
  });

  it('M turns the measure tool on at its last kind; not in a text field', async () => {
    await open();
    await plugin.api.tool.set({ tool: 'measure', args: { kind: 'dihedral' } });
    await plugin.api.tool.clear();
    const field = document.createElement('input');
    m!.viewer.root.append(field);
    keydown(field, 'm');
    await settle();
    expect(plugin.models.tool.value).toBeUndefined();
    field.remove();
    expect(keydown(panel(), 'm').defaultPrevented).toBe(true);
    await settle();
    expect(plugin.models.tool.value).toMatchObject({ id: 'measure', args: { kind: 'dihedral' } });
  });

  it('EC-345: Escape ends the tool wherever the focus is (on the toolbar’s button)', async () => {
    await open();
    await plugin.api.tool.set({ tool: 'measure' });
    await settle();
    // Measure is under More (the minimal pill): a pill button of the toolbar holds the focus
    const reset = button(m!.el, 'Reset camera');
    reset.focus();
    expect(keydown(reset, 'Escape').defaultPrevented).toBe(true);
    await settle();
    expect(plugin.models.tool.value).toBeUndefined();
  });

  it('the bar keeps the keyboard focus across a new pick (made once, its caption followed)', async () => {
    await plugin.api.selection.set({ target: 'ligand' });
    await open();
    const color = button(bar()!, 'Color');
    color.focus();
    await plugin.api.selection.set({ target: 'A:10-17' });
    await settle();
    expect(button(bar()!, 'Color')).toBe(color);
    expect(document.activeElement).toBe(color);
    expect(bar()!.textContent).toContain('8 residues');
  });

  it('a canvas attached again listens once: one right-click, one menu', async () => {
    await open();
    const chrome = selectionChrome(m!.viewer);
    const canvas = document.createElement('div');
    m!.el.append(canvas);
    chrome.attach(canvas);
    chrome.attach(canvas);
    canvas.dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 5, clientY: 5 }));
    await settle();
    expect(document.querySelectorAll('[role="menu"]')).toHaveLength(1);
    closeMenus();
    chrome.dispose();
  });

  it('a right drag on the canvas pans and opens no menu; a touch long press opens it', async () => {
    await open();
    const chrome = selectionChrome(m!.viewer);
    const canvas = document.createElement('div');
    m!.el.append(canvas);
    chrome.attach(canvas);
    const press = (type: string, x: number, pointerType = 'mouse') =>
      canvas.dispatchEvent(
        new PointerEvent(type, { button: 2, buttons: 2, clientX: x, clientY: 5, pointerType, bubbles: true }),
      );
    press('pointerdown', 5);
    press('pointermove', 80);
    press('pointerup', 80);
    const browserMenu = canvas.dispatchEvent(
      new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 80, clientY: 5 }),
    );
    await settle();
    expect(browserMenu).toBe(false);
    expect(document.querySelectorAll('[role="menu"]')).toHaveLength(0);
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    try {
      canvas.dispatchEvent(
        new PointerEvent('pointerdown', {
          clientX: 5,
          clientY: 5,
          pointerType: 'touch',
          isPrimary: true,
          bubbles: true,
        }),
      );
      vi.advanceTimersByTime(600);
    } finally {
      vi.useRealTimers();
    }
    await settle();
    expect(document.querySelectorAll('[role="menu"]')).toHaveLength(1);
    closeMenus();
    chrome.dispose();
  });
});
