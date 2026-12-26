/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';
import { until as waitUntil } from '@molstar/test-harness/wait';
import { flush } from '@molstar/ui/dom';
import { findView, viewOpen } from '@molstar/ui/shell/layout';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import type { StructViewerSpec } from '../index.js';
import { RootRef } from '../views/state-tree/state-tree-model.js';
import { loadStateTreePage } from '../views/state-tree/state-tree-view.js';
import { defaultPlugin, load1cbs, microtasks, mountViewer } from './fixture.js';
import { Holder, manyCells } from './state-tree-fixture.js';

// the rows the trees are asked to scroll to: jsdom lays out nothing, so the list's own answer says nothing here
const revealed = vi.hoisted(() => [] as string[]);
vi.mock('../views/reveal-row.js', async (original) => {
  const real = await original<typeof import('../views/reveal-row.js')>();
  const revealRow: typeof real.revealRow = (reveal, keys) => {
    const ref = real.revealRow(reveal, keys);
    return (tree) => ref({ ...tree, scrollToIndex: (i) => void revealed.push(keys()[i]) });
  };
  return { ...real, revealRow };
});

// The state tree as a toggle of Scene (viewer › State tree): in the rows' place, off at each start; the pick goes both
// ways, Back to the row; its edits outlive a closed Scene; a host leaves it out; the names and layouts of the tab it was.

let plugin: StructPlugin;
let m: Awaited<ReturnType<typeof mountViewer>> | undefined;
beforeAll(async () => {
  plugin = await defaultPlugin();
  await loadStateTreePage();
  await load1cbs(plugin);
});
afterAll(async () => {
  await plugin?.dispose();
});
afterEach(async () => {
  await m?.close();
  m = undefined;
  plugin.models.log.clear();
  await plugin.commands.run('storage.clear', { confirm: true });
  await plugin.settle();
});

const settle = async () => {
  await m!.viewer.settle();
  await microtasks();
  flush();
};
const open = async (spec?: Partial<StructViewerSpec>) => {
  m = await mountViewer(plugin, spec as StructViewerSpec);
  await m.viewer.run('view.open', { view: 'scene' });
  await settle();
  return m.viewer;
};
const at = <T extends HTMLElement>(selector: string) => m!.el.querySelector<T>(selector);
const toggle = () => at<HTMLButtonElement>('[data-state-tree-toggle]')!;
const back = () => at<HTMLButtonElement>('[data-state-tree-back]');
const rowsShown = () => at('[data-scene-rows]')!.style.display !== 'none';
const press = async (el: HTMLElement) => {
  el.focus();
  el.click();
  flush();
  await settle();
};
const sceneRow = (key: string) => at(`[data-scene-key="${key}"]`)?.closest<HTMLElement>('[role="treeitem"]');
const treeRow = (ref: string) => at(`[data-state-tree-ref="${ref}"]`)?.closest<HTMLElement>('[role="treeitem"]');
const picked = () => at('[data-scene-rows] [role="treeitem"][aria-selected="true"] [data-scene-key]')?.dataset.sceneKey;
/** A node's ref off the scene, no node list made. */
const sceneNode = (kind: string) =>
  plugin.models.scene.children(plugin.models.scene.roots.value[0].id, 'components').value.find((n) => n.kind === kind)!
    .id;
const tipOf = (el: HTMLElement) => el.title || el.dataset.tip;
const frame = () => new Promise((r) => setTimeout(r, 60));
const nodeOf = (kind: string) => plugin.models.stateTree.nodes.find((n) => n.kind === kind)!;
const shown = () => waitUntil(() => !!at('[data-state-tree-page]'));

describe('the toggle', () => {
  it('off at the start; pressed, the tree is in the rows’ place, never beside them; the focus stays on it', async () => {
    await open();
    expect(toggle().getAttribute('aria-pressed')).toBe('false');
    expect(rowsShown()).toBe(true);
    expect(at('[data-state-tree-page]')).toBeNull();
    const button = toggle();
    await press(button);
    await shown();
    expect(toggle()).toBe(button);
    expect(document.activeElement).toBe(button);
    expect(button.getAttribute('aria-pressed')).toBe('true');
    expect(rowsShown()).toBe(false);
    expect(at('[role="toolbar"][aria-label="State tree"]')!.contains(button)).toBe(true);
    await press(button);
    expect(rowsShown()).toBe(true);
    expect(at('[data-state-tree-page]')).toBeNull();
    expect(document.activeElement).toBe(button);
  });

  it('the pick goes both ways; not moved, Scene’s own row stays', async () => {
    await open();
    const cartoon = nodeOf('representation');
    await press(sceneRow(cartoon.ref)!);
    await press(toggle());
    await shown();
    expect(treeRow(cartoon.ref)!.getAttribute('aria-selected')).toBe('true');
    const component = nodeOf('component');
    await press(treeRow(component.ref)!);
    await press(toggle());
    expect(picked()).toBe(component.ref);
    // a group's row is its structure's cell: back unmoved it is the group still
    const group = m!.el.querySelector<HTMLElement>('[data-scene-key$="/components"]');
    const key = group!.dataset.sceneKey!;
    await press(group!.closest<HTMLElement>('[role="treeitem"]')!);
    await press(toggle());
    await shown();
    expect(treeRow(nodeOf('structure').ref)!.getAttribute('aria-selected')).toBe('true');
    await press(toggle());
    expect(picked()).toBe(key);
  });

  it('a cell with no row of Scene’s takes the nearest above it; a folded one is opened to', async () => {
    await open();
    const structure = nodeOf('structure');
    const cartoon = nodeOf('representation');
    sceneRow(structure.ref)!.querySelector<HTMLElement>('[data-tree-toggle]')!.click();
    flush();
    await settle();
    expect(sceneRow(cartoon.ref)).toBeUndefined();
    await press(toggle());
    await shown();
    await press(treeRow(cartoon.ref)!);
    await press(toggle());
    expect(picked()).toBe(cartoon.ref);
  });

  it('an extension’s: a cell of no kind of Scene’s, one of a kind it adds, and one its own row stands for', async () => {
    const viewer = await open();
    const off = plugin.models.scene.registerKind({
      kind: 'ext:test.holder',
      group: 'other',
      match: (c) => c.transformer === Holder.id,
      parent: () => nodeOf('structure').ref,
      label: () => 'A holder',
    });
    const r = await viewer.run('state.apply', { parent: RootRef, transformer: Holder.id, params: { n: 1 } });
    const ref = (r as { value?: { ref: string } }).value!.ref;
    try {
      await settle();
      await press(sceneRow(ref)!);
      await press(toggle());
      await shown();
      expect(treeRow(ref)!.getAttribute('aria-selected')).toBe('true');
      await press(treeRow(nodeOf('structure').ref)!);
      await press(toggle());
      await press(toggle());
      await press(treeRow(ref)!);
      await press(toggle());
      expect(picked()).toBe(ref);
      // the unit cell's shape: its row in Extras stands for it
      await viewer.run('structure.show-unit-cell', { structure: nodeOf('structure').ref, visible: true });
      await settle();
      const cell = plugin.models.scene.roots.value.find((n) => n.kind === 'shape')!.id;
      await press(toggle());
      await press(treeRow(cell)!);
      await press(toggle());
      expect(at('[data-scene-inspector]')!.textContent).toContain('Unit cell');
      expect(at('[data-scene-rows] [role="treeitem"][aria-selected="true"]')!.textContent).toContain('Unit cell');
    } finally {
      off();
      await viewer.run('structure.show-unit-cell', { structure: nodeOf('structure').ref, visible: false });
      await viewer.run('state.remove', { ref });
    }
  });

  it('a row picked from elsewhere is brought into view once, in each tree; a pressed one and a resumed tree keep the scroll', async () => {
    const viewer = await open();
    const cartoon = nodeOf('representation').ref;
    const component = nodeOf('component').ref;
    const structure = nodeOf('structure').ref;
    revealed.length = 0;
    await press(sceneRow(cartoon)!);
    await frame();
    expect(revealed).toEqual([]);
    await press(toggle());
    await shown();
    await waitUntil(() => revealed.length > 0);
    expect(revealed).toEqual([cartoon]);
    await press(treeRow(component)!);
    await press(toggle());
    await waitUntil(() => revealed.length > 1);
    expect(revealed).toEqual([cartoon, component]);
    // the person's own press after it, then on and Back: only the state tree's row
    await press(sceneRow(structure)!);
    await press(toggle());
    await frame();
    await press(back()!);
    await frame();
    expect(revealed).toEqual([cartoon, component, structure]);
    // another tab and back
    await viewer.run('view.open', { view: 'history' });
    await settle();
    await viewer.run('view.open', { view: 'scene' });
    await settle();
    await frame();
    expect(revealed).toHaveLength(3);
  });

  it('the pick is carried only if it moved while the tree showed: after Escape in Scene, and on a double press', async () => {
    await open();
    const cartoon = nodeOf('representation').ref;
    const component = nodeOf('component').ref;
    await press(toggle());
    await shown();
    await press(treeRow(component)!);
    await press(toggle());
    expect(picked()).toBe(component);
    sceneRow(component)!.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    flush();
    expect(picked()).toBeUndefined();
    await press(toggle());
    await shown();
    await press(toggle());
    expect(picked()).toBeUndefined();
    // a fold above the cell it opens at: pressed again before it is open
    await press(sceneRow(cartoon)!);
    await plugin.commands.run('state.set-collapsed', { ref: component, collapsed: true });
    await settle();
    toggle().click();
    flush();
    toggle().click();
    flush();
    await settle();
    expect(picked()).toBe(cartoon);
    await plugin.commands.run('state.set-collapsed', { ref: component, collapsed: false });
  });

  it('a component past the first few of its list is found: the list shown in full', async () => {
    const viewer = await open();
    for (let i = 0; i < 9; i++) await viewer.run('component.add', { target: `residue ${10 + i}`, label: `Part ${i}` });
    try {
      await settle();
      const last = plugin.models.stateTree.nodes.filter((n) => n.kind === 'component').at(-1)!.ref;
      expect(sceneRow(last)).toBeUndefined();
      await viewer.run('view.state-tree', { node: last });
      await shown();
      await press(toggle());
      expect(picked()).toBe(last);
    } finally {
      for (let i = 0; i < 9; i++) await viewer.run('history.undo', {});
      await settle();
    }
  });

  it('Back follows its row: the row gone, it is Back alone', async () => {
    const viewer = await open();
    await viewer.run('component.add', { target: 'water', label: 'My water' });
    await settle();
    const { ref } = plugin.models.stateTree.nodes.find((n) => n.label === 'My water')!;
    await press(sceneRow(ref)!);
    await press(toggle());
    await shown();
    expect(tipOf(back()!)).toBe('Back to My water');
    await viewer.run('state.remove', { ref });
    await settle();
    expect(tipOf(back()!)).toBe('Back');
    await press(back()!);
    expect(rowsShown()).toBe(true);
    expect(picked()).toBeUndefined();
  });

  it('in a shadow root the focus goes with Back', async () => {
    await open();
    const host = document.createElement('div');
    document.body.append(host);
    host.attachShadow({ mode: 'open' }).append(m!.el);
    try {
      const component = nodeOf('component').ref;
      await press(sceneRow(component)!);
      await press(toggle());
      await shown();
      const focus = vi.spyOn(HTMLElement.prototype, 'focus');
      await press(back()!);
      // Scene's scroll stays the person's (scene › Between the two trees)
      expect(focus.mock.calls.map(([o]) => o)).toContainEqual({ preventScroll: true });
      focus.mockRestore();
      expect(host.shadowRoot!.activeElement).toBe(sceneRow(component));
    } finally {
      host.remove();
    }
  });

  it('hidden with an edit it makes no list and reads no cell; the edited cell removed takes the draft and the model', async () => {
    const viewer = await open();
    const r = await viewer.run('state.apply', { parent: RootRef, transformer: Holder.id, params: { n: 1 } });
    const ref = (r as { value?: { ref: string } }).value!.ref;
    await viewer.run('view.state-tree', { node: ref });
    await shown();
    const page = viewer.stateTree.page.value!;
    await waitUntil(() => !!page.draft.value?.form.value);
    page.draft.value!.form.value!.set('n', 5 as never);
    const nodes = vi.spyOn(plugin.models.stateTree, 'nodes', 'get');
    const runs = vi.spyOn(plugin.commands, 'run');
    const quiet = async () => {
      await settle();
      nodes.mockClear();
      runs.mockClear();
      for (const visible of [false, true])
        await plugin.commands.run('scene.set-visibility', { node: sceneNode('component'), visible } as never);
      await settle();
      expect(nodes).not.toHaveBeenCalled();
      expect(runs.mock.calls.filter(([id]) => (id as string) === 'state.read-params')).toEqual([]);
    };
    try {
      await viewer.run('view.open', { view: 'history' }); // on, under another tab
      await quiet();
      await viewer.run('view.open', { view: 'scene' });
      await settle();
      await press(toggle());
      await quiet();
      expect(viewer.stateTree.page.value).toBe(page);
      // a change meanwhile is read as it shows again
      await plugin.commands.run('state.update', { ref, params: { n: 3 } } as never);
      await press(toggle());
      await waitUntil(() => page.draft.value!.stale.value);
      await press(toggle());
      await plugin.commands.run('state.remove', { ref } as never);
      await settle();
      expect(viewer.stateTree.page.value).toBeUndefined();
    } finally {
      nodes.mockRestore();
      runs.mockRestore();
    }
  });

  it('a cell with nothing to set has no Parameters', async () => {
    const viewer = await open();
    await viewer.run('view.state-tree', { node: nodeOf('component').ref });
    await shown();
    await waitUntil(() => !!viewer.stateTree.page.value!.draft.value?.form.value);
    flush();
    const cell = at('[data-state-tree-cell]')!.textContent;
    expect(cell).toContain('Details');
    expect(cell).not.toContain('arameters');
    expect(cell).not.toContain('Update');
  });

  it('a tree of thousands: opened at a cell far down it draws the rows in view alone, the pick carried back', async () => {
    const viewer = await open();
    const many = await manyCells(plugin, 3000);
    try {
      await settle();
      await press(toggle());
      await shown();
      const page = viewer.stateTree.page.value!;
      expect(page.rows.value.length).toBeGreaterThan(3000);
      expect(m!.el.querySelectorAll('[data-state-tree-ref]').length).toBeLessThan(100);
      await viewer.run('view.state-tree', { node: many.refs[2500] });
      await settle();
      expect(page.picked.value).toBe(many.refs[2500]);
      await waitUntil(() => revealed.at(-1) === many.refs[2500]);
      await press(toggle()); // a cell with no row of Scene's: nothing to pick there
      expect(rowsShown()).toBe(true);
      expect(picked()).toBeUndefined();
    } finally {
      await many.remove();
    }
  });

  it('a cell gone while the tree was off is not picked again: nothing fails', async () => {
    const viewer = await open();
    const r = await viewer.run('state.apply', { parent: RootRef, transformer: Holder.id, params: { n: 1 } });
    const ref = (r as { value?: { ref: string } }).value!.ref;
    await viewer.run('view.state-tree', { node: ref });
    await shown();
    viewer.stateTree.back();
    await settle();
    await viewer.run('state.remove', { ref });
    const asked = vi.spyOn(plugin.commands, 'run');
    await press(toggle());
    await shown();
    expect(viewer.stateTree.page.value!.picked.value).toBeUndefined();
    expect(asked.mock.calls.filter(([id]) => (id as string) === 'state.read-params')).toEqual([]);
    asked.mockRestore();
  });

  it('Back returns to the row it was opened from, wherever the pick went, and the focus with it', async () => {
    await open();
    const cartoon = nodeOf('representation');
    await press(toggle());
    await shown();
    expect(tipOf(back()!)).toBe('Back'); // nothing picked: no row to name
    await press(toggle());
    await press(sceneRow(cartoon.ref)!);
    await press(toggle());
    await shown();
    expect(tipOf(back()!)).toBe('Back to Cartoon');
    await press(treeRow(nodeOf('structure').ref)!);
    await press(back()!);
    expect(rowsShown()).toBe(true);
    expect(picked()).toBe(cartoon.ref);
    expect(document.activeElement).toBe(sceneRow(cartoon.ref));
  });

  it('an edit not updated outlives a closed Scene; without one its model is let go of', async () => {
    const viewer = await open();
    const r = await viewer.run('state.apply', { parent: RootRef, transformer: Holder.id, params: { n: 1 } });
    const ref = (r as { value?: { ref: string } }).value!.ref;
    try {
      await viewer.run('view.state-tree', { node: ref });
      await shown();
      await viewer.run('view.close', { pane: 'state-tree' });
      await settle();
      expect(viewer.stateTree.on.value).toBe(false);
      expect(viewer.stateTree.page.value).toBeUndefined();
      await viewer.run('view.state-tree', { node: ref });
      await shown();
      const model = viewer.stateTree.page.value!;
      await waitUntil(() => !!model.draft.value?.form.value);
      model.draft.value!.form.value!.set('n', 5 as never);
      await viewer.run('view.close', { pane: 'scene' });
      await settle();
      await viewer.run('view.open', { view: 'scene' });
      await settle();
      expect(viewer.stateTree.page.value).toBe(model);
      expect(model.edited.value.has(ref)).toBe(true);
      expect(at('[data-state-tree-page]')).not.toBeNull(); // the view as the person left it
      await model.draft.value!.reset();
    } finally {
      await viewer.run('state.remove', { ref });
    }
  });

  it('a section of Scene’s rows, opened by a command, shows them', async () => {
    const viewer = await open();
    await press(toggle());
    await viewer.run('view.open', { view: 'scene', section: 'sequence' });
    await settle();
    expect(rowsShown()).toBe(true);
  });
});

describe('left out, renamed, retired', () => {
  const gone = async (spec: object) => {
    const viewer = await open(spec as Partial<StructViewerSpec>);
    expect(toggle()).toBeNull();
    expect(plugin.commands.get('view.state-tree' as never)).toBeUndefined();
    expect(plugin.commands.offers('view.open', { view: 'state-tree' })).toBe(false);
    await viewer.run('view.open', { view: 'scene', section: 'state-tree' });
    await settle();
    expect(rowsShown()).toBe(true);
  };

  it('left out by its id: no button, no command, nothing leads to it', () =>
    gone({ overrides: { 'core.scene-toolbar.state-tree': null } }));

  it('a host that left out the tab it was has none, and is told the id', async () => {
    await gone({ overrides: { 'core.tab.state-tree': null } });
    const said = plugin.models.log.entries.value.find((e) => e.code === 'struct.viewer.retired-part');
    expect(said?.text).toContain('core.scene-toolbar.state-tree');
  });

  it('a host’s own words, condition and press', async () => {
    const run = vi.fn();
    await open({ overrides: { 'core.scene-toolbar.state-tree': { label: 'Cells', run } } } as never);
    expect(toggle().getAttribute('aria-label')).toBe('Cells');
    expect(toggle().hasAttribute('aria-pressed')).toBe(false);
    await press(toggle());
    expect(run).toHaveBeenCalledOnce();
    expect(rowsShown()).toBe(true);
  });

  it('the tab’s id, the page’s and the name open it', async () => {
    const viewer = await open();
    for (const view of ['core.tab.state-tree', 'core.page.state-tree', 'state-tree']) {
      viewer.stateTree.back();
      expect((await viewer.run('view.open', { view })).ok, view).toBe(true);
      expect(viewer.stateTree.on.value, view).toBe(true);
    }
  });

  it.each(['core.tab.state-tree', 'state-tree'])(
    'a part added next to the tab it was (%s) is next to Scene, with a warning',
    async (after) => {
      const mine = { place: 'rail-tab', id: 'my.tab', label: 'Mine', icon: 'box', view: { mount: () => () => {} } };
      await open({ add: [{ ...mine, after }] } as never);
      const rail = [...m!.el.querySelectorAll('nav button[aria-label]')].map((b) => b.getAttribute('aria-label'));
      expect(rail.indexOf('Mine')).toBe(rail.indexOf('Scene') + 1);
      expect(plugin.models.log.entries.value.filter((e) => e.source === after).map((e) => e.code)).toEqual([
        'struct.viewer.retired-part',
      ]);
    },
  );

  it('a layout kept with the tab open: Scene is there in its place, its rows, the tab gone', async () => {
    const first = await open();
    const { shell } = first;
    const saved = JSON.parse(JSON.stringify(shell.save())) as object;
    const group = findView(shell.layout.value, 'core.tab.scene')!.group.id;
    await m!.close();
    const old = JSON.parse(JSON.stringify(saved), (_, v) =>
      v?.id === group && v.views
        ? { ...v, views: [...v.views, 'core.tab.state-tree'], active: 'core.tab.state-tree' }
        : v,
    );
    await plugin.commands.run('settings.set', { area: 'layout', values: { shell: old } });
    m = await mountViewer(plugin);
    await settle();
    const layout = m.viewer.shell.layout.value;
    expect(findView(layout, 'core.tab.state-tree')).toBeUndefined();
    expect(viewOpen(layout, 'core.tab.scene')).toBe(true);
    expect(m.viewer.stateTree.on.value).toBe(false);
  });
});
