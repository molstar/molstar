// @vitest-environment jsdom
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { flush, flushFrame } from '@molstar/ui/dom';
import { pointer } from '@molstar/ui/testing/gestures';
import { key, microtasks } from './fixture.js';
import { sceneView } from './scene-view-fixture.js';
import { hemeCif } from '@molstar/struct-plugin/testing';

// Scene's view (viewer › Scene) over a real plugin and the real shell, the tree and the inspector: F-SCENE-1, F-SCENE-5,
// F-SCENE-6 (the tree, the inspector, the picked row), F-REPR-1…3 (the quick section), the fixed split. The rows'
// actions, menus, toolbar and keys are scene-view-actions.test.tsx.

const S = sceneView();
const {
  open,
  popover,
  newest,
  settle,
  scene,
  rows,
  rowText,
  row,
  inspector,
  button,
  click,
  rowOfNode,
  pick,
  nodeOf,
  hostEl,
} = S;

describe('Scene', () => {
  it('the tree’s keys as a single pick: Escape unpicks (the view’s, stopped), Mod+A goes on untouched', async () => {
    await open();
    const node = nodeOf('component');
    await click(rowOfNode(node.id));
    expect(scene().querySelector('[role="tree"]')!.hasAttribute('aria-multiselectable')).toBe(false);
    const seen: KeyboardEvent[] = [];
    const listen = (e: KeyboardEvent) => seen.push(e);
    document.addEventListener('keydown', listen);
    try {
      const all = new KeyboardEvent('keydown', { key: 'a', ctrlKey: true, bubbles: true, cancelable: true });
      rowOfNode(node.id).dispatchEvent(all);
      flush();
      expect(all.defaultPrevented).toBe(false);
      expect(seen).toContain(all);
      expect(rowOfNode(node.id).getAttribute('aria-selected')).toBe('true');
      const esc = new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true });
      rowOfNode(node.id).dispatchEvent(esc);
      flush();
      await settle();
      expect(esc.defaultPrevented).toBe(false);
      expect(seen).not.toContain(esc);
      expect(rowOfNode(node.id).getAttribute('aria-selected')).not.toBe('true');
    } finally {
      document.removeEventListener('keydown', listen);
    }
  });

  it('a part’s own color over a representation is said under Color, with Clear', async () => {
    await open();
    const { plugin } = S;
    const node = nodeOf('representation');
    await click(rowOfNode(node.id));
    await settle();
    const note = () => inspector().querySelector('[role="status"]');
    expect(note()).toBeNull();
    await plugin.commands.run('representation.color', { target: `@${node.parent}`, color: 'red' });
    await settle();
    expect(note()!.textContent).toContain('A part’s color lies over it');
    await click(note()!.querySelector('button')!);
    await settle();
    expect(note()).toBeNull();
    expect(plugin.models.looks.colorsOver(`@${node.parent}`)).toBe(0);
  });

  it('a click only picks: a second one and a double-click keep the row and its inspector; a click beside the rows unpicks', async () => {
    await open();
    const node = nodeOf('component');
    const picked = () => rowOfNode(node.id).getAttribute('aria-selected') === 'true';
    await click(rowOfNode(node.id));
    expect(picked()).toBe(true);
    const shown = inspector().firstElementChild;
    await click(rowOfNode(node.id));
    expect(picked()).toBe(true);
    for (const detail of [1, 2]) rowOfNode(node.id).dispatchEvent(new MouseEvent('click', { bubbles: true, detail }));
    await settle();
    expect(picked()).toBe(true);
    // never torn down and made again
    expect(inspector().firstElementChild).toBe(shown);
    await click(scene().querySelector<HTMLElement>('[role="tree"]')!);
    expect(picked()).toBe(false);
    expect(inspector().textContent).toContain('Pick a row to see it here.');
  });

  it('F-SCENE-1: nothing loaded says so, with Open Home', async () => {
    await open(false);
    expect(scene().textContent).toContain('Nothing loaded. Open Home or drop a file here.');
    expect(button(scene(), 'Open Home')).toBeDefined();
  });

  it('F-SCENE-1: while the first load is on its way it is named, never "Nothing loaded"', async () => {
    await open(false);
    const { plugin } = S;
    // held as the view draws it: the load waits for the lane
    let free = () => {};
    const until = new Promise<void>((r) => (free = r));
    const held = plugin.commands.group('Held', () => until);
    const load = plugin.commands.run('data.load-entry', { ids: '1tqn' });
    try {
      // the tree's one pass for a burst of changes is a microtask: before anything is painted
      await microtasks();
      const [row] = rows();
      expect(rowText(row)).toContain('1TQN');
      expect(rowText(row)).toContain('loading');
      expect(button(row, 'Cancel loading 1TQN')).toBeDefined();
      expect(scene().textContent).not.toContain('Nothing loaded');
      const canvas = S.m!.el.querySelector('[aria-roledescription="3D view"]')!;
      expect(canvas.getAttribute('aria-label')).toBe('Loading 1TQN…');
    } finally {
      free();
    }
    await Promise.allSettled([held, load]);
    await settle();
    // it failed (nothing is served here): its row stays, with why
    expect(scene().textContent).not.toContain('Nothing loaded');
    expect(button(rows()[0], 'Retry loading 1TQN')).toBeDefined();
    await click(button(rows()[0], 'Dismiss 1TQN')!);
    expect(scene().textContent).toContain('Nothing loaded');
  });

  it('F-SCENE-1: the tree: the structure with its facts, Entities, Sequence, Components and their representations; the inspector under it, a divider between', async () => {
    await open();
    // the tree fills its part of the split (it scrolls inside it), the inspector the part under it
    const tree = scene().querySelector('[role="tree"]')!.closest('[data-view-part]')!;
    expect(tree.getAttribute('data-view-part')).toBe('fill');
    // the divider between the tree and the inspector (ui's ViewSplit), the inspector after it
    const divider = scene().querySelector<HTMLElement>('[role="separator"][aria-label="Resize the inspector"]')!;
    expect(divider).not.toBeNull();
    expect(divider.nextElementSibling!.contains(inspector())).toBe(true);
    expect(divider.previousElementSibling!.querySelector('[role="tree"]')).not.toBeNull();
    const labels = rows().map(rowText);
    expect(labels[0]).toMatch(/^1CBS/);
    expect(labels.some((l) => l.startsWith('Entities'))).toBe(true);
    expect(labels.some((l) => l.startsWith('Components'))).toBe(true);
    expect(rows().filter((r) => r.getAttribute('aria-level') === '3').length).toBeGreaterThan(0);
    // the toolbar: Preset, Styles, Search, Component options
    for (const t of ['Preset', 'Styles', 'Search the scene', 'Component options'])
      expect(button(scene(), t)).toBeDefined();
    expect(inspector().textContent).toContain('Pick a row to see it here.');
  });

  it('the tree and the inspector keep one ratio of the pane: folding Components keeps the divider where it is (viewer › Scene › Inspector)', async () => {
    await open();
    const divider = scene().querySelector<HTMLElement>('[role="separator"][aria-label="Resize the inspector"]')!;
    const parts = [divider.previousElementSibling as HTMLElement, divider.nextElementSibling as HTMLElement];
    // the parts' shares are their grow factors over a zero basis (ui's ViewSplit): the divider's place is the share
    // alone, never the rows' (jsdom lays nothing out; the browser's layout check measures the offset itself)
    expect(parts.map((p) => p.style.flexGrow)).toEqual(['0.5', '0.5']);
    // nothing writes the parts' sizes while rows fold and open, or a row is picked: no style mutation at all
    const writes: MutationRecord[] = [];
    const observer = new MutationObserver((records) => writes.push(...records));
    for (const p of parts) observer.observe(p, { attributes: true, attributeFilter: ['style', 'class'] });
    try {
      const shown = rows().length;
      await click(row('Components').querySelector<HTMLElement>('[data-tree-toggle]')!);
      expect(row('Components').getAttribute('aria-expanded')).toBe('false');
      const folded = rows().length;
      expect(folded).toBeLessThan(shown);
      await click(row('Components').querySelector<HTMLElement>('[data-tree-toggle]')!);
      expect(rows().length).toBe(shown);
      await pick(nodeOf('representation').id);
      expect(inspector().textContent).not.toContain('Pick a row to see it here.');
      observer.takeRecords().forEach((r) => writes.push(r));
      expect(writes).toEqual([]);
    } finally {
      observer.disconnect();
    }
    expect(parts.map((p) => p.style.flexGrow)).toEqual(['0.5', '0.5']);
    expect(divider.getAttribute('aria-valuenow')).toBe('50');
    // a person's move is kept as a share of the pane (the layout store's `splits.scene`)
    divider.dispatchEvent(new KeyboardEvent('keydown', { key: 'End', bubbles: true, cancelable: true }));
    await settle();
    const kept = (S.plugin.models.settings.group('layout').value.splits as Record<string, number>).scene;
    expect(kept).toBeGreaterThan(0.5);
    expect(kept).toBeLessThanOrEqual(1);
    await S.m!.viewer.run('settings.set', { area: 'layout', values: { splits: {} } });
  });

  it('F-SCENE-6, F-SCENE-5: a row picked is inspected: its header, kind, the type strip, the swatches, the full form', async () => {
    await open();
    const repr = nodeOf('representation');
    const label = S.plugin.models.scene.get(repr.id)!.label;
    await click(rows().find((x) => Number(x.getAttribute('aria-level')) >= 3 && rowText(x).startsWith(label))!);
    // the view's own state: nothing S.ran but the read of the node's params
    // (a read again, when an earlier file's engine update lands meanwhile, is still a read)
    expect([...new Set(S.ran.filter((x) => x.id.startsWith('scene.')).map((x) => x.id))]).toEqual(['scene.read-node']);
    expect(rows().find((x) => x.getAttribute('aria-selected') === 'true')).toBeDefined();
    const text = inspector().textContent!;
    expect(text).toContain('Representation');
    expect(inspector().querySelector('[role="radiogroup"], [role="group"]')).not.toBeNull();
    expect(text).toContain('Type');
    expect(text).toContain('Opacity');
    expect(text).toContain('Color theme');
    // the title names the component the representation is of
    expect(text.startsWith(S.plugin.models.scene.get(repr.parent!)!.label)).toBe(true);
  });

  it("the inspector's header stays while its body scrolls: outside the scrolling element (ui's PinnedHeader)", async () => {
    await open();
    const repr = nodeOf('representation');
    await pick(repr.id);
    const pinned = inspector().querySelector<HTMLElement>('[data-msui-pinned]')!;
    const header = pinned.querySelector<HTMLElement>('[data-msui-pinned-header]')!;
    expect(header.textContent).toContain(S.plugin.models.scene.get(repr.parent!)!.label);
    const viewport = pinned.querySelector<HTMLElement>('.msui-scroll-area-viewport')!;
    expect(viewport.contains(header)).toBe(false);
    // the body is the scrolling element's: the type strip, the swatches, the form
    expect(viewport.textContent).toContain('Opacity');
    expect(header.textContent).not.toContain('Opacity');
  });

  it('the quick section: Type, the color swatches, Opacity; no theme help, legend or canvas toggle', async () => {
    await open();
    const repr = nodeOf('representation');
    await pick(repr.id);
    await click(inspector().querySelector<HTMLButtonElement>('[role="radio"][aria-label="Element Symbol"]')!);
    await settle();
    const swatches = inspector().querySelector<HTMLElement>('[role="radio"][aria-label="Element Symbol"]')!;
    const quick = swatches.closest('.msui-block') as HTMLElement;
    expect(quick.querySelector('[data-struct-theme-help], [role=group][aria-label="Legend"]')).toBeNull();
    expect(quick.textContent).not.toMatch(/on canvas/);
    expect(inspector().querySelector('[data-struct-theme-help]')).toBeNull();
    expect(inspector().textContent).toContain('Opacity');
  });

  it("the full form's Color theme help: the theme's description, its legend over what is drawn, Show and Hide on canvas", async () => {
    // legends are off until asked for (the spec's default): the toggle says Show first
    await open();
    await S.plugin.commands.run('view.legends', { show: false });
    const repr = nodeOf('representation');
    await pick(repr.id);
    await click(inspector().querySelector<HTMLButtonElement>('[role="radio"][aria-label="Element Symbol"]')!);
    await settle();
    // the label's own text (the row's label holds it and the ?)
    const label = [...inspector().querySelectorAll<HTMLElement>('span[data-tip-overflow]')].find(
      (e) => e.textContent === 'Color theme',
    )!;
    expect(label.hasAttribute('data-help')).toBe(true);
    await click(label);
    // the inspector's only legend: the help's (the quick section has none)
    const field = inspector();
    const legend = field.querySelector<HTMLElement>('[role=group][aria-label="Legend"]')!;
    // the cartoon's elements (1CBS's polymer), never the periodic table
    expect([...legend.querySelectorAll('[data-words]')].map((e) => e.textContent).filter((t) => t)).toEqual([
      'C',
      'N',
      'O',
      'S',
    ]);
    expect(field.textContent).toMatch(/element/i);
    const toggle = field.querySelector<HTMLButtonElement>('[data-struct-legend-toggle] button')!;
    expect(toggle.textContent).toBe('Show on canvas');
    await click(toggle);
    expect(S.ran.at(-1)).toMatchObject({ id: 'representation.set-legend', args: { ref: repr.id, show: true } });
    expect(toggle.textContent).toBe('Hide on canvas');
    await click(toggle);
    expect(S.ran.at(-1)).toMatchObject({ id: 'representation.set-legend', args: { ref: repr.id, show: false } });
    expect(toggle.textContent).toBe('Show on canvas');
    await click(toggle);
    expect(S.plugin.models.lookMenu.hiddenLegends.value.has(repr.id)).toBe(false);
    // Uniform: its description, no legend and no toggle
    await click(inspector().querySelector<HTMLButtonElement>('[role="radio"][aria-label="Uniform"]')!);
    await settle();
    expect(field.querySelector('[role=group][aria-label="Legend"]')).toBeNull();
    expect(field.querySelector('[data-struct-legend-toggle]')).toBeNull();
  });

  it("the Color theme help follows the data with it open: the component edited, the legend's entries with it", async () => {
    await open(false);
    const r = await S.plugin.api.data.loadData({ data: hemeCif(), format: 'mmcif' }, { origin: 'host' });
    expect(r.ok).toBe(true);
    await S.plugin.commands.run('structure.apply-preset', { preset: 'polymer-and-ligand', mode: 'replace' });
    await S.plugin.commands.run('representation.color-by', { target: 'polymer', theme: 'element-symbol' });
    await settle();
    const legend = S.plugin.models.lookMenu.legends.value.find((l) => l.theme === 'element-symbol')!;
    const repr = legend.representations[0];
    await pick(repr);
    const label = [...inspector().querySelectorAll<HTMLElement>('span[data-tip-overflow]')].find(
      (e) => e.textContent === 'Color theme',
    )!;
    await click(label);
    const entries = () =>
      [...inspector().querySelectorAll('[role=group][aria-label="Legend"] [data-words]')]
        .map((e) => e.textContent)
        .filter((t) => t);
    expect(entries()).toEqual(['C', 'N', 'O', 'S']);
    // the polymer takes in the heme: its iron is drawn by this representation now, the open help says so
    const component = S.plugin.models.scene.get(repr)!.parent!;
    await S.plugin.commands.run('selection.set', { target: 'ligand' });
    const modified = await S.plugin.commands.run('component.modify', {
      ref: component,
      by: 'union',
      target: 'selection',
    });
    expect(modified.ok).toBe(true);
    await settle();
    expect(entries()).toEqual(['C', 'N', 'O', 'S', 'FE']);
  });

  it('L1: a theme from the swatches shows in the full form at once: one state, the focus on the swatch', async () => {
    await open();
    const repr = nodeOf('representation');
    await pick(repr.id);
    const uniform = inspector().querySelector<HTMLButtonElement>('[role="radio"][aria-label="Uniform"]')!;
    // as a browser presses it: the focus moves to the tile first
    uniform.focus();
    uniform.dispatchEvent(new FocusEvent('focusin', { bubbles: true }));
    await click(uniform);
    await settle();
    // the full form's Color Theme select: its value's label
    const label = [...inspector().querySelectorAll<HTMLElement>('span')].find((e) => e.textContent === 'Color theme')!;
    const value = label.closest('[data-field]')!.querySelector<HTMLElement>('.msui-select-label');
    expect(value?.textContent).toBe('Uniform');
  });

  it('the Uniform tile: painted with its color; the first press picks Uniform, the second opens its picker; a pick is one step', async () => {
    await open();
    const repr = nodeOf('representation');
    await pick(repr.id);
    const uniform = () => inspector().querySelector<HTMLButtonElement>('[role="radio"][aria-label="Uniform"]')!;
    const dialog = () => popover();
    await click(uniform());
    expect(S.ran.filter((x) => x.id === 'representation.update').at(-1)).toMatchObject({
      id: 'representation.update',
      args: { path: 'colorTheme.name', value: 'uniform' },
    });
    expect(dialog()).toBeNull();
    // the theme's own value (204, 204, 204), never an empty tile
    expect(uniform().getAttribute('style')).toMatch(/#cccccc/);
    const steps = S.plugin.models.history.steps.value.length;
    await click(uniform());
    expect(uniform().getAttribute('aria-expanded')).toBe('true');
    expect(dialog()?.getAttribute('aria-label')).toBe('Uniform');
    await click(dialog()!.querySelector<HTMLButtonElement>('[aria-label="229, 72, 77"]')!);
    expect(S.ran.filter((x) => x.id === 'representation.update').at(-1)).toMatchObject({
      id: 'representation.update',
      args: { path: 'colorTheme.params.value', value: 0xe5484d },
    });
    expect(S.plugin.models.history.steps.value).toHaveLength(steps + 1);
    expect(uniform().getAttribute('style')).toMatch(/#e5484d/);
  });

  it('a drag across the Uniform picker is one step on the history; Escape in it puts the color back, no step', async () => {
    await open();
    await pick(nodeOf('representation').id);
    const uniform = () => inspector().querySelector<HTMLButtonElement>('[role="radio"][aria-label="Uniform"]')!;
    await click(uniform());
    await click(uniform());
    const steps = () => S.plugin.models.history.steps.value.length;
    const strip = popover()!.querySelector<HTMLElement>('[aria-hidden=true]:has(> span)')!;
    strip.getBoundingClientRect = () => ({ left: 0, top: 0, width: 100, height: 100 }) as DOMRect;
    const drag = async () => {
      strip.dispatchEvent(pointer('pointerdown', { x: 10, y: 50 }));
      await settle();
      for (const x of [20, 30, 40]) {
        strip.dispatchEvent(pointer('pointermove', { x, y: 50 }));
        flushFrame();
        await settle();
      }
    };
    const first = steps();
    await drag();
    strip.dispatchEvent(pointer('pointerup', { x: 40, y: 50 }));
    await S.plugin.commands.transactions.idle();
    await settle();
    expect(steps()).toBe(first + 1);
    const color = uniform().getAttribute('style');
    expect(color).not.toMatch(/#cccccc/);

    await drag();
    expect(uniform().getAttribute('style')).toBe(color); // it ends where the first one did
    strip.dispatchEvent(pointer('pointermove', { x: 70, y: 50 }));
    flushFrame();
    await settle();
    expect(uniform().getAttribute('style')).not.toBe(color);
    strip.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    strip.dispatchEvent(pointer('pointermove', { x: 80, y: 50 }));
    flushFrame();
    strip.dispatchEvent(pointer('pointerup', { x: 80, y: 50 }));
    await S.plugin.commands.transactions.idle();
    await settle();
    expect(uniform().getAttribute('style')).toBe(color);
    expect(steps()).toBe(first + 1);
    // the key was the drag's: the picker stays open
    expect(popover()).not.toBeNull();
  });

  it('F-REPR-1, EC-38: a type from the strip runs representation.update at type.name, in place', async () => {
    await open();
    const repr = nodeOf('representation');
    await pick(repr.id);
    const spacefill = [...inspector().querySelectorAll<HTMLElement>('[role="radio"], button')].find(
      (b) => b.getAttribute('aria-label') === 'Spacefill' || b.title === 'Spacefill',
    )!;
    await click(spacefill);
    // the last edit's run (the kept layout's own write, a timer after a shell change, and a read of the node may land
    // after it: neither is an edit)
    expect(S.ran.filter((x) => x.id !== 'settings.set' && x.id !== 'scene.read-node').at(-1)).toMatchObject({
      id: 'representation.update',
      args: { ref: repr.id, path: 'type', value: { name: 'spacefill' } },
    });
    expect(inspector().textContent).toContain('Spacefill');
  });

  it("the header's reset: before the eye, only while a param differs; a press puts them back (type and theme kept), one step", async () => {
    await open();
    const repr = nodeOf('representation');
    await pick(repr.id);
    const reset = () =>
      [...inspector().querySelectorAll<HTMLElement>('button')].find((b) =>
        (b.title || b.getAttribute('aria-label') || '').startsWith('Reset to the defaults'),
      ) ?? null;
    const read = () => S.plugin.models.scene.get(repr.id)!;
    const type = () =>
      (
        S.plugin.commands as never as {
          run: (
            ...a: unknown[]
          ) => Promise<{ value?: { params?: Record<string, { name: string; params: Record<string, unknown> }> } }>;
        }
      )
        .run('scene.read-node', { node: repr.id })
        .then((r) => r.value?.params?.type);
    expect(reset()).toBeNull();
    await S.plugin.commands.run('representation.update', { ref: repr.id, path: 'type.params.alpha', value: 0.5 });
    // a second top-level param changed too (the size theme's first number): the reset is several runs, one step
    const node = (
      await (S.plugin.commands as never as { run: (...a: unknown[]) => Promise<any> }).run('scene.read-node', {
        node: repr.id,
      })
    ).value;
    const size = node.params.sizeTheme as { name: string; params: Record<string, unknown> };
    const sizeCase = node.definition.sizeTheme.map(size.name).params as Record<
      string,
      { type: string; defaultValue: number }
    >;
    const key = Object.keys(sizeCase).find((k) => sizeCase[k].type === 'number')!;
    expect(key).toBeDefined();
    await S.plugin.commands.run('representation.update', {
      ref: repr.id,
      path: `sizeTheme.params.${key}`,
      value: sizeCase[key].defaultValue + 0.5,
    });
    await settle();
    const button = reset()!;
    expect(button).not.toBeNull();
    // before the eye, in the header's trailing
    expect(
      button.nextElementSibling?.getAttribute('aria-label') ?? button.nextElementSibling?.getAttribute('title'),
    ).toMatch(/^Visibility of /);
    const name = (await type())?.name;
    const steps = S.plugin.models.history.steps.value.length;
    const before = S.ran.length;
    // pressed from the keyboard: the focus on it goes to the eye before it goes (never the body)
    button.focus();
    await click(button);
    await settle();
    expect(S.ran.slice(before).filter((x) => x.id === 'representation.update').length).toBeGreaterThanOrEqual(2);
    expect((await type())?.params.alpha).toBe(1);
    expect((await type())?.name).toBe(name);
    expect(read()).toBeDefined();
    expect(S.plugin.models.history.steps.value).toHaveLength(steps + 1);
    expect(reset()).toBeNull();
    expect(document.activeElement?.getAttribute('aria-label') ?? '').toMatch(/^Visibility of /);
  });
});
