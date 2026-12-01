// @vitest-environment jsdom
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { DoubleClickMs } from '../views/scene/scene-pick.js';
import { DomProbe, flush } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { render } from '@molstar/ui/dom';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { loadCommandMenu } from '../views/menu/menu-view.js';
import { whereItLives } from '../views/scene/scene-view.js';
import { crowdedCif, defaultPlugin, key, load1cbs, microtasks, mountViewer } from './fixture.js';
import { entitiesCif, hemeCif } from '@molstar/struct-plugin/testing';

// Scene's view (viewer › Scene) over a real plugin and the real shell, a test per row: F-SCENE-1…6 (the tree, eyes,
// lazy rows, search, the inspector, the picked row), F-LOOK-1 (Component options), F-REPR-1…3 (the quick section),
// EC-37, and the inspector's representative (a representation's full form in one frame; an edit re-renders its field).

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
});
afterAll(async () => {
  await plugin?.dispose();
});

type Mounted = Awaited<ReturnType<typeof mountViewer>>;
let m: Mounted | undefined;
let ran: { id: string; args: unknown }[] = [];
let stop: (() => void) | undefined;
/** Hosts a test mounted beside the viewer: removed after it, whatever it did. */
const hosts: HTMLElement[] = [];
const hostEl = () => {
  const h = document.createElement('div');
  document.body.append(h);
  hosts.push(h);
  return h;
};
afterEach(async () => {
  stop?.();
  await m?.close();
  m = undefined;
  for (const h of hosts.splice(0)) h.remove();
  // popovers are portaled to `body`: none outlives its test's viewer (the file shares its document: `isolate: false`)
  expect(document.body.querySelectorAll('[role="dialog"]')).toHaveLength(0);
  ran = [];
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.settle();
});

async function open(loaded = true) {
  if (loaded) await load1cbs(plugin);
  m = await mountViewer(plugin);
  // the views' runs; not the kept layout's write (`settings.set` a debounce after a layout change, landing inside a
  // later test when the machine is slow)
  const sub = plugin.events.command.subscribe((e) => {
    if (!(e.id === 'settings.set' && (e.args as { area?: string }).area === 'layout'))
      ran.push({ id: e.id, args: e.args });
  });
  stop = () => sub.unsubscribe();
  await m.viewer.run('view.open', { view: 'scene' });
  await settle();
  return m;
}

/** The newest popover (portaled to `body`), optionally by its label: this test's, as none outlives its own. */
const popover = (label?: string) => {
  const all = document.querySelectorAll<HTMLElement>(
    label ? `[role="dialog"][aria-label="${label}"]` : '[role="dialog"]',
  );
  return all.length ? all[all.length - 1] : null;
};
/** The newest element matching `selector` in the document (a field in a portaled popover). */
const newest = <E extends Element = HTMLElement>(selector: string) => {
  const all = document.querySelectorAll<E>(selector);
  return all.length ? all[all.length - 1] : null;
};

// the viewer's settle: the plugin's, and the kept layout's pending write written now (viewer › Layout), never later
// from its timer inside another test
const settle = async () => {
  await (m ? m.viewer.settle() : plugin.settle());
  await microtasks(8);
};

const scene = () => m!.el.querySelector('[data-msui-view="core.tab.scene"]') as HTMLElement;
const rows = () => [...scene().querySelectorAll<HTMLElement>('[role="treeitem"]')];
const rowText = (r: HTMLElement) => r.textContent ?? '';
const row = (text: string | RegExp) =>
  rows().find((r) => (typeof text === 'string' ? rowText(r).startsWith(text) : text.test(rowText(r))))!;
const inspector = () => scene().querySelector('[data-scene-inspector]') as HTMLElement;
const button = (root: HTMLElement, title: string) =>
  [...root.querySelectorAll<HTMLButtonElement>('button')].find(
    (b) => b.title === title || b.getAttribute('aria-label') === title || b.textContent?.trim() === title,
  )!;
const click = async (el: HTMLElement) => {
  el.click();
  flush();
  await settle();
};
/** The row of a node (by the key the view marks it with). */
const rowOfNode = (id: string) =>
  scene().querySelector(`[data-scene-key="${id}"]`)?.closest<HTMLElement>('[role="treeitem"]') as HTMLElement;
/** A node picked as the person picks it: a click on its row. */
const pick = async (id: string) => {
  await click(rowOfNode(id));
  await settle();
};
const nodeOf = (kind: string) =>
  [
    ...(function* () {
      const s = plugin.models.scene;
      const visit = function* (id: string): Generator<{ id: string; kind: string; parent?: string }> {
        for (const c of [...s.children(id).value, ...s.children(id, 'components').value]) {
          yield c;
          yield* visit(c.id);
        }
      };
      for (const r of s.roots.value) {
        yield r;
        yield* visit(r.id);
      }
    })(),
  ].find((n) => n.kind === kind)!;

describe('Scene', () => {
  it('a second click on the picked row unpicks it (the inspector back to "Pick a row"); a double-click keeps it picked', async () => {
    await open();
    const node = nodeOf('component');
    const r = rowOfNode(node.id);
    await click(r);
    expect(r.getAttribute('aria-selected')).toBe('true');
    expect(inspector().textContent).not.toContain('Pick a row to see it here.');
    await click(rowOfNode(node.id));
    expect(rowOfNode(node.id).getAttribute('aria-selected')).not.toBe('true');
    expect(inspector().textContent).toContain('Pick a row to see it here.');
    // a double-click: its first click picks, its second (detail 2) is the activation's
    const again = rowOfNode(node.id);
    again.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
    again.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 2 }));
    await settle();
    expect(rowOfNode(node.id).getAttribute('aria-selected')).toBe('true');
    // a double-click on the picked row keeps it picked and its inspector (never torn down and made again)
    const shown = inspector().firstElementChild;
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    try {
      again.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
      again.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 2 }));
      vi.advanceTimersByTime(DoubleClickMs + 1);
      flush();
      expect(rowOfNode(node.id).getAttribute('aria-selected')).toBe('true');
      expect(inspector().firstElementChild).toBe(shown);
      // a pointer's single click on it: unpicked once no second click follows
      rowOfNode(node.id).dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
      flush();
      expect(rowOfNode(node.id).getAttribute('aria-selected')).toBe('true');
      vi.advanceTimersByTime(DoubleClickMs + 1);
      flush();
      expect(rowOfNode(node.id).getAttribute('aria-selected')).not.toBe('true');
    } finally {
      vi.useRealTimers();
    }
  });

  it('F-SCENE-1: nothing loaded says so, with Open Home', async () => {
    await open(false);
    expect(scene().textContent).toContain('Nothing loaded. Open Home or drop a file here.');
    expect(button(scene(), 'Open Home')).toBeDefined();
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
    const parts = () => [divider.previousElementSibling as HTMLElement, divider.nextElementSibling as HTMLElement];
    /** Where the divider is: the parts' shares (their grow factors over a zero basis) and what it says. */
    const offset = () => [...parts().map((p) => p.style.flexGrow), divider.getAttribute('aria-valuenow')];
    // half the pane each by default
    expect(offset()).toEqual(['0.5', '0.5', '50']);
    const before = offset();
    const components = row('Components');
    expect(components.getAttribute('aria-expanded')).toBe('true');
    const shown = rows().length;
    await click(components.querySelector<HTMLElement>('[data-tree-toggle]')!);
    expect(row('Components').getAttribute('aria-expanded')).toBe('false');
    expect(rows().length).toBeLessThan(shown);
    expect(offset()).toEqual(before);
    // opened again, and a row picked (the inspector filled): the same
    await click(row('Components').querySelector<HTMLElement>('[data-tree-toggle]')!);
    await click(row('Components'));
    expect(offset()).toEqual(before);
    // a person's move is kept as a share of the pane (the layout store's `splits.scene`)
    divider.dispatchEvent(new KeyboardEvent('keydown', { key: 'End', bubbles: true, cancelable: true }));
    await settle();
    const kept = (plugin.models.settings.group('layout').value.splits as Record<string, number>).scene;
    expect(kept).toBeGreaterThan(0.5);
    expect(kept).toBeLessThanOrEqual(1);
    await m!.viewer.run('settings.set', { area: 'layout', values: { splits: {} } });
  });

  it('F-SCENE-6, F-SCENE-5: a row picked is inspected: its header, kind, the type strip, the swatches, the full form', async () => {
    await open();
    const repr = nodeOf('representation');
    const label = plugin.models.scene.get(repr.id)!.label;
    await click(rows().find((x) => Number(x.getAttribute('aria-level')) >= 3 && rowText(x).startsWith(label))!);
    // the view's own state: nothing ran but the read of the node's params
    // (a read again, when an earlier file's engine update lands meanwhile, is still a read)
    expect([...new Set(ran.filter((x) => x.id.startsWith('scene.')).map((x) => x.id))]).toEqual(['scene.read-node']);
    expect(rows().find((x) => x.getAttribute('aria-selected') === 'true')).toBeDefined();
    const text = inspector().textContent!;
    expect(text).toContain('Representation');
    expect(inspector().querySelector('[role="radiogroup"], [role="group"]')).not.toBeNull();
    expect(text).toContain('Type');
    expect(text).toContain('Opacity');
    expect(text).toContain('Color theme');
    // the title names the component the representation is of
    expect(text.startsWith(plugin.models.scene.get(repr.parent!)!.label)).toBe(true);
  });

  it("the inspector's header stays while its body scrolls: outside the scrolling element (ui's PinnedHeader)", async () => {
    await open();
    const repr = nodeOf('representation');
    await pick(repr.id);
    const pinned = inspector().querySelector<HTMLElement>('[data-msui-pinned]')!;
    const header = pinned.querySelector<HTMLElement>('[data-msui-pinned-header]')!;
    expect(header.textContent).toContain(plugin.models.scene.get(repr.parent!)!.label);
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
    await plugin.commands.run('view.legends', { show: false });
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
    expect([...legend.querySelectorAll('span')].map((e) => e.textContent).filter((t) => t)).toEqual([
      'C',
      'N',
      'O',
      'S',
    ]);
    expect(field.textContent).toMatch(/element/i);
    const toggle = field.querySelector<HTMLButtonElement>('[data-struct-legend-toggle] button')!;
    expect(toggle.textContent).toBe('Show on canvas');
    await click(toggle);
    expect(ran.slice(-2).map((r) => r.id)).toEqual(['representation.set-legend', 'view.legends']);
    expect(toggle.textContent).toBe('Hide on canvas');
    await click(toggle);
    expect(ran.at(-1)).toMatchObject({ id: 'representation.set-legend', args: { ref: repr.id, show: false } });
    expect(toggle.textContent).toBe('Show on canvas');
    await click(toggle);
    expect(plugin.models.lookMenu.hiddenLegends.value.has(repr.id)).toBe(false);
    // Uniform: its description, no legend and no toggle
    await click(inspector().querySelector<HTMLButtonElement>('[role="radio"][aria-label="Uniform"]')!);
    await settle();
    expect(field.querySelector('[role=group][aria-label="Legend"]')).toBeNull();
    expect(field.querySelector('[data-struct-legend-toggle]')).toBeNull();
  });

  it("the Color theme help follows the data with it open: the component edited, the legend's entries with it", async () => {
    await open(false);
    const r = await plugin.api.data.loadData({ data: hemeCif(), format: 'mmcif' }, { origin: 'host' });
    expect(r.ok).toBe(true);
    await plugin.commands.run('structure.apply-preset', { preset: 'polymer-and-ligand', mode: 'replace' });
    await plugin.commands.run('representation.color-by', { target: 'polymer', theme: 'element-symbol' });
    await settle();
    const legend = plugin.models.lookMenu.legends.value.find((l) => l.theme === 'element-symbol')!;
    const repr = legend.representations[0];
    await pick(repr);
    const label = [...inspector().querySelectorAll<HTMLElement>('span[data-tip-overflow]')].find(
      (e) => e.textContent === 'Color theme',
    )!;
    await click(label);
    const entries = () =>
      [...inspector().querySelectorAll('[role=group][aria-label="Legend"] span')]
        .map((e) => e.textContent)
        .filter((t) => t);
    expect(entries()).toEqual(['C', 'N', 'O', 'S']);
    // the polymer takes in the heme: its iron is drawn by this representation now, the open help says so
    const component = plugin.models.scene.get(repr)!.parent!;
    await plugin.commands.run('selection.set', { target: 'ligand' });
    const modified = await plugin.commands.run('component.modify', {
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
    expect(ran.filter((x) => x.id === 'representation.update').at(-1)).toMatchObject({
      id: 'representation.update',
      args: { path: 'colorTheme.name', value: 'uniform' },
    });
    expect(dialog()).toBeNull();
    // the theme's own value (204, 204, 204), never an empty tile
    expect(uniform().getAttribute('style')).toMatch(/#cccccc/);
    const steps = plugin.models.history.steps.value.length;
    await click(uniform());
    expect(uniform().getAttribute('aria-expanded')).toBe('true');
    expect(dialog()?.getAttribute('aria-label')).toBe('Uniform');
    await click(dialog()!.querySelector<HTMLButtonElement>('[aria-label="229, 72, 77"]')!);
    expect(ran.filter((x) => x.id === 'representation.update').at(-1)).toMatchObject({
      id: 'representation.update',
      args: { path: 'colorTheme.params.value', value: 0xe5484d },
    });
    expect(plugin.models.history.steps.value).toHaveLength(steps + 1);
    expect(uniform().getAttribute('style')).toMatch(/#e5484d/);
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
    expect(ran.filter((x) => x.id !== 'settings.set' && x.id !== 'scene.read-node').at(-1)).toMatchObject({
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
    const read = () => plugin.models.scene.get(repr.id)!;
    const type = () =>
      (
        plugin.commands as never as {
          run: (
            ...a: unknown[]
          ) => Promise<{ value?: { params?: Record<string, { name: string; params: Record<string, unknown> }> } }>;
        }
      )
        .run('scene.read-node', { node: repr.id })
        .then((r) => r.value?.params?.type);
    expect(reset()).toBeNull();
    await plugin.commands.run('representation.update', { ref: repr.id, path: 'type.params.alpha', value: 0.5 });
    // a second top-level param changed too (the size theme's first number): the reset is several runs, one step
    const node = (
      await (plugin.commands as never as { run: (...a: unknown[]) => Promise<any> }).run('scene.read-node', {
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
    await plugin.commands.run('representation.update', {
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
    ).toMatch(/Show or hide/);
    const name = (await type())?.name;
    const steps = plugin.models.history.steps.value.length;
    const before = ran.length;
    // pressed from the keyboard: the focus on it goes to the eye before it goes (never the body)
    button.focus();
    await click(button);
    await settle();
    expect(ran.slice(before).filter((x) => x.id === 'representation.update').length).toBeGreaterThanOrEqual(2);
    expect((await type())?.params.alpha).toBe(1);
    expect((await type())?.name).toBe(name);
    expect(read()).toBeDefined();
    expect(plugin.models.history.steps.value).toHaveLength(steps + 1);
    expect(reset()).toBeNull();
    expect(document.activeElement?.getAttribute('aria-label') ?? '').toMatch(/Show or hide/);
  });

  it('F-SCENE-2: the eye on a row hides its node; EC-37: a removed node closes its inspector', async () => {
    await open();
    const comp = nodeOf('component');
    const r = row(plugin.models.scene.get(comp.id)!.label);
    await click(button(r, `Show or hide ${plugin.models.scene.get(comp.id)!.label}`));
    expect(ran.at(-1)).toMatchObject({ id: 'scene.set-visibility', args: { node: comp.id, visible: false } });
    expect(plugin.models.scene.get(comp.id)!.visible).toBe(false);
    await pick(comp.id);
    expect(inspector().textContent).toContain('Component');
    await plugin.commands.run('component.remove', { ref: comp.id });
    await settle();
    expect(inspector().textContent).toContain('Pick a row to see it here.');
  });

  it('the "…" of a component opens its menu: Focus, Rename, Remove; F-COMP: Rename in place', async () => {
    // the viewer's own container only: a menu left in the shared document by another file is not this one's
    await open();
    const comp = nodeOf('component');
    const label = plugin.models.scene.get(comp.id)!.label;
    await click(button(row(label), `More for ${label}`));
    const items = [...m!.el.querySelectorAll('[role="menuitem"]')].map((e) => e.textContent?.trim());
    expect(items).toEqual(expect.arrayContaining(['Focus', 'Rename', 'Remove']));
    // Rename: a field over the row; Enter runs component.rename
    await click(
      [...m!.el.querySelectorAll<HTMLElement>('[role="menuitem"]')].find((e) => e.textContent?.trim() === 'Rename')!,
    );
    const input = m!.el.querySelector<HTMLInputElement>('[aria-label="Component name"]')!;
    input.value = 'Protein';
    input.dispatchEvent(new Event('input', { bubbles: true }));
    input.dispatchEvent(new KeyboardEvent('keydown', { key: 'Enter', bubbles: true }));
    await settle();
    expect(ran.at(-1)).toMatchObject({ id: 'component.rename', args: { ref: comp.id, label: 'Protein' } });
    expect(row('Protein')).toBeDefined();
  });

  it('the "…" of a representation: Show legend, unchecked until asked for; on, the corner shown too; off and on again', async () => {
    await open();
    await plugin.commands.run('view.legends', { show: false });
    await plugin.commands.run('representation.color-by', { target: 'all', theme: 'element-symbol' });
    await settle();
    const repr = nodeOf('representation');
    const label = plugin.models.scene.get(repr.id)!.label;
    const legend = async () => {
      await click(button(rowOfNode(repr.id), `More for ${label}`));
      return m!.el.querySelector<HTMLElement>('[role="menuitemcheckbox"]')!;
    };
    const item = await legend();
    expect(item.textContent).toContain('Show legend');
    // legends are off by default (the corner): the row is unchecked, a press shows this one and the corner
    expect(item.getAttribute('aria-checked')).toBe('false');
    await click(item);
    await settle();
    expect(ran.slice(-2).map((r) => r.id)).toEqual(['representation.set-legend', 'view.legends']);
    expect(plugin.models.settings.group('layout').value).toMatchObject({ legends: true });
    expect(plugin.models.lookMenu.hiddenLegends.value.has(repr.id)).toBe(false);
    expect((await legend()).getAttribute('aria-checked')).toBe('true');
    await click(m!.el.querySelector<HTMLElement>('[role="menuitemcheckbox"]')!);
    expect(ran.at(-1)).toMatchObject({ id: 'representation.set-legend', args: { ref: repr.id, show: false } });
    expect((await legend()).getAttribute('aria-checked')).toBe('false');
    await click(m!.el.querySelector<HTMLElement>('[role="menuitemcheckbox"]')!);
    await settle();
    expect(plugin.models.lookMenu.hiddenLegends.value.has(repr.id)).toBe(false);
  });

  it("F-SCENE-4: Search takes the toolbar's place; typing lists the matches; none says so", async () => {
    await open();
    await click(button(scene(), 'Search the scene'));
    const input = scene().querySelector<HTMLInputElement>('input[aria-label="Search the scene"]')!;
    expect(input).not.toBeNull();
    input.value = 'nothing-like-this';
    input.dispatchEvent(new Event('input', { bubbles: true }));
    flush();
    await settle();
    expect(scene().textContent).toContain("Nothing matches 'nothing-like-this'.");
    await click(button(scene(), 'Close the search'));
    expect(button(scene(), 'Preset')).toBeDefined();
  });

  it('Preset and Styles open the command menu at their group (view.open-commands)', async () => {
    // the menu's view is a chunk loaded at the first open
    await loadCommandMenu();
    await open();
    await click(button(scene(), 'Preset'));
    expect(ran.find((x) => x.id === 'view.open-commands')).toMatchObject({ args: { group: 'preset' } });
    expect(m!.viewer.menu.opened.value).toMatchObject({ group: 'preset' });
    const menu = m!.el.querySelector<HTMLElement>('[role="dialog"][aria-label="Commands"]')!;
    expect(menu.querySelector('input')!.getAttribute('placeholder')).toBe('Search in Preset');
    m!.viewer.menu.close();
    await click(button(scene(), 'Styles'));
    expect(m!.viewer.menu.opened.value).toMatchObject({ group: 'styles' });
    m!.viewer.menu.close();
  });

  it('F-LOOK-1: Component options is the look as a form in a popover; a change runs look.set with its key', async () => {
    await open();
    await click(button(scene(), 'Component options'));
    const pop = popover('Component options')!;
    expect(pop).not.toBeNull();
    const toggle = pop.querySelector<HTMLInputElement>('input[type="checkbox"], [role="switch"]')!;
    toggle.click();
    flush();
    await settle();
    const set = ran.find((x) => x.id === 'look.set');
    expect(Object.keys((set?.args as { values: object }).values)).toHaveLength(1);
  });

  it('the pointer over a row lights it (hover.set on the scene surface)', async () => {
    await open();
    rows()[0].dispatchEvent(new Event('pointerover', { bubbles: true }));
    await settle();
    expect(ran.find((x) => x.id === 'hover.set')).toMatchObject({ args: { surface: 'scene' } });
    rows()[0].closest('[data-scene-panel] [data-view-part]')!.dispatchEvent(new Event('pointerleave'));
    await settle();
    expect(ran.at(-1)).toMatchObject({ id: 'hover.clear' });
  });

  it("the inspector's representative: a representation's full form in one frame; an edit re-renders its field only", async () => {
    await open();
    const repr = nodeOf('representation');
    let rendered = 0;
    let written = 0;
    DomProbe.on = (kind) => {
      if (kind === 'render') rendered++;
      else written++;
    };
    try {
      rowOfNode(repr.id).click();
      flush();
      await settle();
      // in one frame: the header, the quick section and the full form's first level
      expect(inspector().querySelectorAll('input, [role="combobox"], button').length).toBeGreaterThan(10);
      await settle();
      // every fold open, level by level (the type's params, Advanced, a group in it)
      for (let k = 0; k < 4; k++) {
        const folds = [
          ...inspector().querySelectorAll<HTMLButtonElement>(
            'button[aria-expanded="false"]:not([aria-haspopup]):not([role="combobox"])',
          ),
        ];
        if (!folds.length) break;
        for (const d of folds) d.click();
        flush();
      }
      // quiet before the baseline: a render the folds started late is not the edit's
      await settle();
      const fields = inspector().querySelectorAll('input, [role="combobox"], button').length;
      expect(fields).toBeGreaterThan(100);
      // an edit driven through the form: the field typed in, its command run, the node read back and loaded
      const label = [...inspector().querySelectorAll<HTMLElement>('[id^=msui-field]')].find(
        (e) => e.textContent === 'Aspect ratio',
      )!;
      const input = inspector().querySelector<HTMLInputElement>(`input[type="text"][aria-labelledby~="${label.id}"]`)!;
      const before = [rendered, written];
      input.value = '7';
      input.dispatchEvent(new Event('change', { bubbles: true }));
      flush();
      await settle();
      expect(ran.filter((x) => x.id === 'representation.update').at(-1)).toMatchObject({
        args: { path: 'type.params.aspectRatio', value: 7 },
      });
      // the changed field's row, and nothing of the other rows; its few writes (the value, the status line's, the
      // header's reset shown: the first param that differs)
      expect(rendered - before[0]).toBe(1);
      expect(written - before[1]).toBeLessThanOrEqual(3);
    } finally {
      DomProbe.on = undefined;
    }
  });

  it("L1: the status line says a type switch in the person's terms, never a param path", async () => {
    await open();
    const repr = nodeOf('representation');
    await pick(repr.id);
    const ball = [...inspector().querySelectorAll<HTMLElement>('[role="radio"], button')].find(
      (b) => b.getAttribute('aria-label') === 'Ball & Stick' || b.title === 'Ball & Stick',
    )!;
    await click(ball);
    const text = m!.viewer.status.current.value?.text ?? '';
    expect(text).toBe(`${plugin.models.scene.get(repr.parent!)!.label} shown as Ball & Stick`);
    expect(text).not.toMatch(/type\.name|'/);
  });

  it("the keys: Escape unpicks; F2 renames the picked component; a double-click focuses the row's target", async () => {
    await open();
    const comp = nodeOf('component');
    await pick(comp.id);
    key(rowOfNode(comp.id), 'F2');
    await settle();
    expect(newest('[aria-label="Component name"]')).not.toBeNull();
    key(newest('[aria-label="Component name"]')!, 'Escape');
    await settle();
    key(rowOfNode(comp.id), 'Escape');
    await settle();
    expect(rows().find((x) => x.getAttribute('aria-selected') === 'true')).toBeUndefined();
    expect(inspector().textContent).toContain('Pick a row to see it here.');
    rowOfNode(comp.id).dispatchEvent(new MouseEvent('dblclick', { bubbles: true }));
    await settle();
    expect(ran.filter((x) => x.id === 'focus.set').at(-1)).toMatchObject({ args: { target: `@${comp.id}` } });
  });

  it('Preset acts on the picked structure: the menu at its group, a sentence opened from it has the target', async () => {
    await open();
    await pick(nodeOf('component').id);
    await click(button(scene(), 'Preset'));
    const target = `@${nodeOf('structure').id}`;
    expect(ran.find((x) => x.id === 'view.open-commands')).toMatchObject({
      args: { group: 'preset', values: { target } },
    });
    expect(m!.viewer.menu.opened.value).toMatchObject({ group: 'preset' });
    plugin.commands.open('structure.apply-preset');
    expect(plugin.commands.active.value?.state.value.values.target).toBe(target);
    m!.viewer.menu.close();
  });

  it('Component options follows an undo while open', async () => {
    await open();
    await click(button(scene(), 'Component options'));
    const pop = () => popover('Component options')!;
    const toggle = () => pop().querySelector<HTMLInputElement>('input[type="checkbox"], [role="switch"]')!;
    const before = toggle().checked ?? toggle().getAttribute('aria-checked');
    toggle().click();
    flush();
    await settle();
    await plugin.commands.run('history.undo');
    await settle();
    expect(toggle().checked ?? toggle().getAttribute('aria-checked')).toBe(before);
  });

  it('EC-31: a long name: the row and the inspector carry it whole; the eye and "…" titles follow a rename', async () => {
    await open();
    const comp = nodeOf('component');
    const long = 'Cellular retinoic acid-binding protein type II, the whole polymer chain';
    await plugin.commands.run('component.rename', { ref: comp.id, label: long });
    await settle();
    await pick(comp.id);
    expect(rowText(rowOfNode(comp.id))).toContain(long);
    expect(inspector().textContent).toContain(long);
    expect(button(rowOfNode(comp.id), `More for ${long}`)).toBeDefined();
    expect(button(rowOfNode(comp.id), `Show or hide ${long}`)).toBeDefined();
  });

  it('EC-248: a param the form draws no control for opens where it lives (the state tree at the node)', async () => {
    await open();
    const form = new ParamsFormModel({
      source: { type: 'node-ref', defaultValue: 'x', label: 'Source' } as unknown as PD.Any,
    });
    const host = hostEl();
    const dispose = render(
      () => <ParamsForm form={form} elsewhere={whereItLives({ plugin, viewer: m!.viewer } as never)('node-1')} />,
      host,
    );
    [...host.querySelectorAll('button')].find((b) => b.textContent === 'Open where it lives')!.click();
    await settle();
    expect(ran.at(-1)).toMatchObject({
      id: 'view.open',
      args: { view: 'state-tree', context: { node: 'node-1', path: 'source' } },
    });
    dispose();
  });

  it('EC-35: 2,000 chains shown in full: a one-node change renders a bounded few, one pointer listener for the rows', async () => {
    const r = await plugin.api.data.loadData({ data: crowdedCif(2000), format: 'mmcif' }, { origin: 'host' });
    expect(r.ok, r.message).toBe(true);
    await open(false);
    await click(row('Entities'));
    rowOfNode(nodeOf('structure').id);
    const entitiesRow = row('Entities');
    entitiesRow.querySelector<HTMLElement>('[data-tree-toggle]')!.click();
    flush();
    await settle();
    const entity = rows().find((x) => x.getAttribute('aria-level') === '3')!;
    entity.querySelector<HTMLElement>('[data-tree-toggle]')!.click();
    flush();
    await settle();
    await click(row(/^Show all \(2,000\)/));
    let rendered = 0;
    DomProbe.on = (kind) => {
      if (kind === 'render') rendered++;
    };
    try {
      const comp = nodeOf('component');
      await plugin.commands.run('scene.set-visibility', { node: comp.id, visible: false });
      await settle();
      expect(rendered).toBeLessThanOrEqual(10);
    } finally {
      DomProbe.on = undefined;
    }
  });

  it('F-FOCUS: focused from Entities (a double-click), the Focus group its row with Keep this view and Unfocus, its options in the inspector', async () => {
    await open();
    const focusKey = (k: string) =>
      scene().querySelector(`[data-scene-key="${k}"]`)?.closest<HTMLElement>('[role="treeitem"]') as HTMLElement;
    // nothing focused: no Focus group, nothing offered there (focusing is Entities' and the canvas')
    expect(rows().some((r) => rowText(r).startsWith('Focus'))).toBe(false);
    await click(row('Entities').querySelector<HTMLElement>('[data-tree-toggle]')!);
    await settle();
    await click(row('RETINOIC ACID').querySelector<HTMLElement>('[data-tree-toggle]')!);
    await settle();
    const rea = row('REA 200 | B [auth A]');
    rea.dispatchEvent(new MouseEvent('dblclick', { bubbles: true }));
    flush();
    await settle();
    expect(ran.filter((x) => x.id === 'focus.set').at(-1)).toBeDefined();
    const focused = focusKey('focus:current');
    expect(focused).toBeDefined();
    expect(rowText(focused)).toMatch(/^REA 200 \| B \[auth A\]/);
    expect(button(focused, 'Keep this view')).toBeDefined();
    expect(button(focused, 'Unfocus')).toBeDefined();
    // picked: its options in the inspector, the radius among them
    await click(focused);
    expect(inspector().textContent).toContain('Surroundings');
    const label = [...inspector().querySelectorAll<HTMLElement>('[id^=msui-field]')].find(
      (e) => e.textContent === 'Surroundings',
    )!;
    const input = inspector().querySelector<HTMLInputElement>(`input[type="text"][aria-labelledby~="${label.id}"]`)!;
    input.value = '9';
    input.dispatchEvent(new Event('change', { bubbles: true }));
    flush();
    await settle();
    expect(plugin.models.focus.current.value?.options.surroundings).toBe(9);
    // the surroundings' drawing: on with its params; off said, Turn on through the generic behavior command
    const surroundings = () => inspector().querySelector<HTMLElement>('section[aria-label="Surroundings"]')!;
    // the switch is the section's first row, on or off
    const first = () => surroundings().querySelector<HTMLElement>('[role="listitem"], .msui-row')!;
    expect(first().textContent).toContain('drawn');
    expect(button(first(), 'Turn off')).toBeDefined();
    await settle();
    expect(surroundings().textContent).toContain('Ignore light');
    await click(button(first(), 'Turn off'));
    expect(first().textContent).toContain('off: not drawn');
    expect(surroundings().textContent).not.toContain('Ignore light');
    await click(button(first(), 'Turn on'));
    expect(ran.filter((x) => x.id === 'behavior.set-enabled').map((x) => (x.args as { on: boolean }).on)).toEqual([
      false,
      true,
    ]);
    expect(button(first(), 'Turn off')).toBeDefined();
    // the person's layer forgotten: the next test starts from the composition's
    await plugin.commands.run('behavior.reset', { id: 'focus.behavior.surroundings' });
    await settle();
    await click(button(focusKey('focus:current'), 'Unfocus'));
    expect(plugin.models.focus.current.value).toBeUndefined();
    expect(focusKey('focus:current')).toBeFalsy();
    expect(inspector().textContent).toContain('Pick a row to see it here.');
  });
});

describe("Scene's Entities and the inspector apart", () => {
  it("a glycan's saccharides: each row's icon its SNFG symbol (shape, colors), its name in the tooltip", async () => {
    const r = await plugin.api.data.loadData({ data: entitiesCif(), format: 'mmcif' } as never, { origin: 'host' });
    expect(r.ok).toBe(true);
    await open(false);
    await click(row('Entities').querySelector<HTMLElement>('[data-tree-toggle]')!);
    await settle();
    await click(row('Man3GlcNAc2').querySelector<HTMLElement>('[data-tree-toggle]')!);
    await settle();
    const glyph = (text: string) => row(text).querySelector<SVGSVGElement>('svg[data-snfg]')!;
    // SNFG's GlcNAc a blue cube, Man a green sphere (the engine's colors: the plugin's tests hold them to its map)
    const nag = glyph('NAG 701 | D [auth A]');
    expect(nag.dataset.snfg).toBe('cube');
    expect(nag.querySelector('polygon')!.getAttribute('fill')).toBe('#0090bc');
    const man = glyph('MAN 704 | D [auth A]');
    expect(man.dataset.snfg).toBe('sphere');
    expect(man.querySelector('circle')!.getAttribute('fill')).toBe('#00a651');
    expect(man.closest('[data-tip]')!.getAttribute('data-tip')).toMatch(/\(MAN\)$/);
    expect(man.getAttribute('aria-label')).toMatch(/\(MAN\)$/);
    // a ligand's row keeps its kind icon
    expect(row('PROTOPORPHYRIN').querySelector('svg[data-snfg]')).toBeNull();
  });

  it('a focus from Entities keeps every row open as it was (the Focus group added below)', async () => {
    const r = await plugin.api.data.loadData({ data: entitiesCif(), format: 'mmcif' } as never, { origin: 'host' });
    expect(r.ok).toBe(true);
    await open(false);
    await click(row('Entities').querySelector<HTMLElement>('[data-tree-toggle]')!);
    await settle();
    await click(row('PROTOPORPHYRIN').querySelector<HTMLElement>('[data-tree-toggle]')!);
    await settle();
    const hem = row('HEM 508 | B [auth A]');
    hem.click();
    hem.click();
    hem.dispatchEvent(new MouseEvent('dblclick', { bubbles: true }));
    flush();
    await settle();
    expect(plugin.models.focus.current.value).toBeDefined();
    expect(row('Entities').getAttribute('aria-expanded')).toBe('true');
    expect(row('PROTOPORPHYRIN').getAttribute('aria-expanded')).toBe('true');
    expect(row('HEM 508 | B [auth A]')).toBeDefined();
  });

  it('Scene shown again (another tab, then Scene): its rows open and shown in full as the person left them', async () => {
    await open();
    await click(row('Entities').querySelector<HTMLElement>('[data-tree-toggle]')!);
    await settle();
    expect(row('Entities').getAttribute('aria-expanded')).toBe('true');
    await m!.viewer.run('view.open', { view: 'home' });
    await settle();
    await m!.viewer.run('view.open', { view: 'scene' });
    await settle();
    expect(row('Entities').getAttribute('aria-expanded')).toBe('true');
  });
});
