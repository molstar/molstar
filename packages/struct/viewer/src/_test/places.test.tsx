// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Every place with the stand-in extension in it (viewer › Places): the rail's tab, a card, a stage pane, the toolbar's
// pill and More, a corner's overlays, the three menus' rows, each view's sections, the plugin's label line and palette
// prefix; then each place's cases once: a conditional tab giving way (EC-209), overlays stacked past the cap, a row
// whose `when` throws left out with one warning (EC-123's rule for every place), a `when` asked again (EC-40,
// EC-222), order and overrides by id.

import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { flush } from '@molstar/ui/dom';
import type { MenuItem } from '@molstar/ui/components/context-menu/context-menu';
import type { SceneNode, StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { domView } from '@molstar/ui/dom';
import {
  DefaultStructViewerSpec,
  type PlaceContribution,
  type SectionPart,
  type StructViewContext,
  type StructViewerSpec,
  type ToolbarPart,
  type MenuRowContext,
  type MenuRowPlace,
} from '../index.js';
import { resolvePlaces } from '../testing.js';
import { loadPaneChrome } from '../panes.js';
import { menuRows } from '../menu-rows.js';
import { lazyView } from '@molstar/ui/shell/view-host';
import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { railGroup, viewOpen } from '@molstar/ui/shell/layout';
import { ShellModel } from '@molstar/ui/shell/shell-model';
import { toolbarGroups } from '../stage.js';
import { loadExportPanel } from '../views/export/export-view.js';
import { rowKind } from '../views/scene/row-actions.js';
import { SceneTreeModel } from '../views/scene/scene-tree.js';
import { sequenceMenu } from '../views/sequence/sequence-menu.js';
import { SelectionBarModel } from '../views/selection/selection-bar.js';
import { loadSelectionPanel } from '../views/selection/selection-tab.js';
import { loadSettingsPanel } from '../views/settings/settings-tab.js';
import { load1cbs, microtasks, mountViewer } from './fixture.js';
import { type StandInLog, standInExtension, standInPlaces, standInSwitches } from './stand-in.js';
import { standardParts } from '@molstar/ui/shell/standard-parts';

const log: StandInLog = { pings: [] };
let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [standInExtension(log)],
  });
  await load1cbs(plugin);
  await Promise.all([loadPaneChrome(), loadSelectionPanel(), loadSettingsPanel(), loadExportPanel()]);
});
afterAll(async () => {
  await plugin?.dispose();
});
let close: (() => Promise<void>) | undefined;
afterEach(async () => {
  await close?.();
  close = undefined;
  log.pings.length = 0;
  await plugin.commands.run('storage.clear', { confirm: true });
  await plugin.settle();
});

const timers = { setTimeout: () => 0, clearTimeout: () => {} };

async function mount(extra: Partial<StructViewerSpec> = {}) {
  const on = standInSwitches();
  const d = DefaultStructViewerSpec();
  const spec: StructViewerSpec = {
    ...d,
    ...extra,
    places: [...d.places, ...standInPlaces(on), ...(extra.places ?? [])],
  };
  const m = await mountViewer(plugin, spec, { timers });
  close = m.close;
  m.viewer.shell.setArea(1000, 700);
  const open = async (view: string) => {
    await m.viewer.run('view.open', { view });
    await m.viewer.settle();
    await microtasks();
  };
  return { ...m, on, open };
}

const text = (el: Element | null | undefined) => el?.textContent ?? '';
const drawnNothing = domView(() => null);
const flipEl = () => {
  const el = document.createElement('span');
  el.setAttribute('data-flip', '');
  return el;
};

describe('the stand-in in every place', () => {
  it("the rail's tab, a card, a stage pane, the toolbar's pill and More, the plugin's label line and prefix", async () => {
    const m = await mount();
    const { shell } = m.viewer;
    expect(m.el.querySelector('nav button[aria-label="Stand-in"]')).toBeTruthy();
    await m.open('stand.tab.main');
    expect(m.el.querySelector('[data-stand="stand.tab.main"]')).toBeTruthy();
    await m.open('stand.card.main');
    expect(viewOpen(shell.layout.value, 'stand.card.main')).toBe(true);
    expect(m.el.querySelector('[data-stand="stand.card.main"]')).toBeTruthy();
    await m.open('stand.pane.main');
    expect(viewOpen(shell.layout.value, 'stand.pane.main')).toBe(true);
    expect(m.el.querySelector('[data-stand="stand.pane.main"]')).toBeTruthy();
    const groups = toolbarGroups(m.viewer, m.viewer.places.toolbar as ToolbarPart[]);
    expect(groups.find((g) => g.id === 'stand')?.items.map((i) => i.id)).toEqual(['stand.toolbar.pill']);
    // the More menu follows its parts' states (a state of its rows)
    const more = (groups.find((g) => g.id === 'more')!.items[0].menu as ReadonlyState<readonly MenuItem[]>).value;
    expect(more.map((r) => r.label)).toContain('Stand-in more');
    await plugin.commands.run('hover.set', { target: 'A:10' });
    expect(plugin.models.hover.current.value?.lines.map((l) => l.text)).toContain('Stand-in line');
    await plugin.commands.run('hover.clear');
    expect(m.viewer.menu.prefixes.some((p) => p.char === '!' && p.title === 'Stand-in')).toBe(true);
  });

  it('each view its section: Home, Selection, Settings (its canvas part too), Export, the inspector', async () => {
    const m = await mount();
    const has = (view: string, label: string) => text(m.el.querySelector(`[data-msui-view="${view}"]`)).includes(label);
    await m.open('core.tab.home');
    expect(has('core.tab.home', 'Stand-in home-import')).toBe(true);
    await m.open('core.tab.selection');
    expect(has('core.tab.selection', 'Stand-in selection-section')).toBe(true);
    await m.open('core.tab.settings');
    expect(has('core.tab.settings', 'Stand-in settings-section')).toBe(true);
    // the canvas's sections are Settings' first part (viewer › Settings)
    expect(has('core.tab.settings', 'Stand-in canvas-section')).toBe(true);
    await m.open('core.tab.export');
    expect(has('core.tab.export', 'Stand-in export-section')).toBe(true);
    await m.open('core.tab.scene');
    const structure = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!;
    const row = m.el
      .querySelector(`[data-scene-key="${structure.id}"]`)
      ?.closest<HTMLElement>('[role="treeitem"]') as HTMLElement;
    row.click();
    flush();
    await m.viewer.settle();
    await microtasks();
    expect(text(m.el.querySelector('[data-scene-inspector]'))).toContain('Stand-in inspector-section');
  });

  it("an inspector section's `when`: asked with the picked node, a state answer followed, a throw left out", async () => {
    const flag = new State(false);
    const part = (id: string, when: SectionPart['when']): SectionPart => ({
      place: 'inspector-section',
      id,
      label: `Stand-in ${id}`,
      view: domView(() => null),
      when,
    });
    const m = await mount({
      places: [
        part('stand.when.structure', (on) => (on.subject as SceneNode | undefined)?.kind === 'structure'),
        part('stand.when.flag', () => flag),
        part('stand.when.throws', () => {
          throw new Error('no');
        }),
      ],
    });
    await m.open('core.tab.scene');
    const inspector = () => text(m.el.querySelector('[data-scene-inspector]'));
    const pick = async (id: string) => {
      const row = m.el.querySelector(`[data-scene-key="${id}"]`)?.closest<HTMLElement>('[role="treeitem"]');
      row!.click();
      flush();
      await m.viewer.settle();
      await microtasks();
    };
    const structure = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!;
    await pick(structure.id);
    expect(inspector()).toContain('Stand-in stand.when.structure');
    expect(inspector()).not.toContain('Stand-in stand.when.flag');
    expect(inspector()).not.toContain('Stand-in stand.when.throws');
    flag.set(true);
    flush();
    await microtasks();
    expect(inspector()).toContain('Stand-in stand.when.flag');
    // a component: the structure's section goes, the flag's stays
    const component = plugin.models.scene.children(structure.id).value.find((n) => n.kind === 'component')!;
    await pick(component.id);
    expect(inspector()).not.toContain('Stand-in stand.when.structure');
    expect(inspector()).toContain('Stand-in stand.when.flag');
    plugin.models.log.flush();
    expect(
      plugin.models.log.entries.value.filter(
        (e) => e.code === 'struct.place.when-threw' && e.source === 'stand.when.throws',
      ),
    ).toHaveLength(1);
  });

  it("a corner's overlays stacked, the cap's rest behind N more; one whose `when` turns false goes (EC-40)", async () => {
    const m = await mount();
    const corner = () => m.el.querySelector('[data-msui-corner-stack][data-corner="top-left"]')!;
    const shown = () =>
      [...corner().querySelectorAll('[data-stack-part]')].map((e) => e.getAttribute('data-stack-part'));
    const button = () => [...corner().querySelectorAll('button')].find((b) => /more|Fewer/.test(b.textContent ?? ''));
    expect(shown()).toEqual(['stand.overlay.1', 'stand.overlay.2']);
    expect(button()?.textContent?.trim()).toBe('1 more');
    button()!.click();
    flush();
    expect(shown()).toEqual(['stand.overlay.1', 'stand.overlay.2', 'stand.overlay.3']);
    button()!.click();
    flush();
    m.on.overlay.set(false);
    flush();
    expect(shown()).toEqual(['stand.overlay.2', 'stand.overlay.3']);
    expect(button()).toBeUndefined();
  });

  it('a corner shows maxPerCorner, one on a narrow stage', async () => {
    const m = await mount({ overlay: { maxPerCorner: 3 } });
    const shown = () =>
      m.el.querySelectorAll('[data-msui-corner-stack][data-corner="top-left"] [data-stack-part]').length;
    expect(shown()).toBe(3);
    m.viewer.stage.setSize(400, 600);
    flush();
    expect(shown()).toBe(1);
  });

  it('the atom menu after its few, the summary before More, a node menu after its own: each runs its command', async () => {
    const m = await mount();
    const rows = (place: MenuRowPlace, on: MenuRowContext) => menuRows(m.viewer, place, on);
    const bar = new SelectionBarModel({ plugin, run: m.viewer.run, rows });
    const atom = bar.menus.atom({ kind: 'atom', target: { select: { address: 'A:1' } } as never, label: '' });
    const ids = atom.map((r) => r.id);
    expect(ids.slice(ids.indexOf('select') + 1)).toEqual(['stand.atom-menu.ping', 'component', 'copy', 'mode']);
    const summary = bar.menu();
    expect(summary.map((i) => i.id).slice(-2)).toEqual(['stand.summary-menu.ping', 'more']);
    summary.at(-2)!.run();
    const tree = new SceneTreeModel({
      plugin,
      run: m.viewer.run,
      rows: (row, node) =>
        menuRows(m.viewer, 'node-menu', { row: { kind: rowKind(row)!, key: row.key }, ...(node ? { node } : {}) }),
    });
    const node = tree.menu(tree.rows.value[0]);
    expect(node.at(-1)?.id).toBe('stand.node-menu.ping');
    node.at(-1)!.run();
    await plugin.settle();
    expect(log.pings).toEqual([{ on: 'summary-menu' }, { on: 'node-menu:structure' }]);
    tree.dispose();
    bar.dispose?.();
  });

  it('a Scene row on a group by `kinds`, in the bar by `common`; the same bar while nothing changes', async () => {
    const m = await mount({
      places: [
        {
          place: 'node-menu',
          id: 'stand.group',
          label: 'Ping the group',
          command: 'stand.ping',
          kinds: ['group:components'],
          common: 1,
          args: (o) => ({ on: `${o.row!.kind}:${o.row!.structure === undefined ? 'none' : 'structure'}` }),
        },
      ],
    });
    await m.open('scene');
    const row = [...m.el.querySelectorAll<HTMLElement>('[role="treeitem"]')].find((r) => /^Components/.test(text(r)))!;
    row.click();
    await m.viewer.settle();
    await microtasks();
    const bar = () => [...m.el.querySelectorAll<HTMLButtonElement>('[data-scene-actions] button')];
    const ping = bar().find((b) => text(b).includes('Ping the group'))!;
    expect(text(bar()[0])).toContain('Make a component');
    ping.click();
    await plugin.settle();
    await microtasks();
    expect(log.pings).toEqual([{ on: 'group:components:structure' }]);
    expect(bar()).toContain(ping);
  });

  it('a row whose `when` is false is left out, asked again each time (EC-222); one that throws, left out with one warning', async () => {
    const m = await mount();
    const rows = () => menuRows(m.viewer, 'atom-menu', { target: 'A:1' });
    m.on.rows.set(false);
    expect(rows()).toEqual([]);
    m.on.rows.set(true);
    expect(rows().map((r) => r.id)).toEqual(['stand.atom-menu.ping']);
    m.on.rows.set('throw');
    const warnings = () =>
      plugin.models.log.entries.value.filter(
        (e) => e.code === 'struct.place.when-threw' && e.source === 'stand.atom-menu.ping',
      );
    expect(rows()).toEqual([]);
    expect(rows()).toEqual([]);
    plugin.models.log.flush();
    expect(warnings()).toHaveLength(1);
    expect(warnings()[0].kind).toBe('warning');
  });

  it('EC-209: a conditional tab whose `when` turns false while open gives way to the tab before it', async () => {
    const m = await mount();
    const { shell } = m.viewer;
    await m.open('core.tab.scene');
    await m.open('stand.tab.main');
    expect(m.el.querySelector('[data-stand="stand.tab.main"]')).toBeTruthy();
    m.on.tab.set(false);
    flush();
    await microtasks();
    expect(m.el.querySelector('nav button[aria-label="Stand-in"]')).toBeNull();
    expect(shell.view('core.tab.scene') && m.el.querySelector('[data-msui-view="core.tab.scene"]')).toBeTruthy();
  });

  it('order and overrides by id: `null` removes a part, a patch keeps its place; an order list orders the cards', () => {
    const on = standInSwitches();
    const d = DefaultStructViewerSpec();
    const r = resolvePlaces({
      ...d,
      places: [...d.places, ...standInPlaces(on)],
      cards: ['stand.card.main', '...'],
      overrides: {
        'stand.overlay.2': null,
        'stand.atom-menu.ping': { label: 'Ping it' },
        'stand.home-import.main': { place: 'card' },
      },
    });
    expect(r.cards[0].id).toBe('stand.card.main');
    expect(r.overlays.map((o) => o.id)).toEqual(['stand.overlay.1', 'stand.overlay.3']);
    const row = r.owned.find(([, x]) => x.id === 'stand.atom-menu.ping')!;
    expect(row[0]).toBe('viewer');
    expect(row[1]).toMatchObject({ label: 'Ping it', place: 'atom-menu' });
    expect(r.sections.find((s) => s.id === 'stand.home-import.main')?.place).toBe('home-import');
  });
});

describe('the scene places and the editors', () => {
  it("a node row's parts: on each row `when` holds for, before its eye", async () => {
    const m = await mount();
    await m.open('core.tab.scene');
    const structure = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!;
    const row = m.el.querySelector(`[data-scene-key="${structure.id}"]`)!;
    expect(row.querySelector('[data-struct-row-part="stand.row-part.badge"] [data-stand]')).toBeTruthy();
    expect(m.el.querySelectorAll('[data-struct-row-part]')).toHaveLength(1);
  });

  it('EC-40: a row part and a menu row whose `when` is a state: the row part follows it, the menu at its next opening', async () => {
    const shown = new State(false);
    const m = await mount({
      places: [
        {
          place: 'scene-row-part',
          id: 'flip.row-part.badge',
          label: 'Flip',
          when: (n) => (n.kind === 'structure' ? shown : false),
          view: domView(flipEl),
        },
        { place: 'atom-menu', id: 'flip.atom-menu.ping', label: 'Flip', command: 'stand.ping', when: () => shown },
      ],
    });
    await m.open('core.tab.scene');
    const structure = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!;
    const row = () => m.el.querySelector(`[data-scene-key="${structure.id}"]`)!;
    const atom = () => menuRows(m.viewer, 'atom-menu', { target: 'A:1' }).map((r) => r.id);
    expect(row().querySelector('[data-flip]')).toBeNull();
    expect(atom()).not.toContain('flip.atom-menu.ping');
    shown.set(true);
    flush();
    expect(row().querySelector('[data-flip]')).toBeTruthy();
    expect(atom()).toContain('flip.atom-menu.ping');
    shown.set(false);
    flush();
    expect(row().querySelector('[data-flip]')).toBeNull();
  });

  it("an editor in the viewer's one registry (the inspector's and the state tree's forms draw with it); one that throws gives the row back", async () => {
    const m = await mount({
      places: [
        {
          place: 'editor',
          id: 'bad.editor',
          key: { provider: 'color-theme:bad' },
          editor: () => {
            throw new Error('boom');
          },
        },
      ],
    });
    const draw = (provider: string) =>
      m.viewer.editors.find({ type: 'select', provider })?.({ label: 'Color' } as never) as Element | null;
    expect(draw('color-theme:uniform')?.textContent).toBe('Stand-in Color');
    expect(draw('color-theme:bad')).toBeNull();
    expect(draw('color-theme:bad')).toBeNull();
    plugin.models.log.flush();
    expect(plugin.models.log.entries.value.filter((e) => e.source === 'bad.editor')).toHaveLength(1);
  });
});

describe('the sequence track', () => {
  it("the stand-in's track in the Sequence row's Add track and the inspector's list; added, it is drawn", async () => {
    const m = await mount();
    const structure = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
    const add = sequenceMenu(plugin, m.viewer.run, structure).find((i) => i.id === 'add-track')!;
    const item = add.items!.find((i) => i.id === 'track:stand.track')!;
    expect(item.label).toBe('Stand-in track');
    item.run();
    await m.viewer.settle();
    expect(plugin.models.sequence.band(structure).tracks).toContain('stand.track');
    await m.viewer.run('sequence.remove-track', { structure, track: 'stand.track' });
  });
});

describe('the places, their edges', () => {
  it('"Fewer" goes once the corner holds no more than its cap', async () => {
    const m = await mount();
    const corner = () => m.el.querySelector('[data-msui-corner-stack][data-corner="top-left"]')!;
    const button = () => [...corner().querySelectorAll('button')].find((b) => /more|Fewer/.test(b.textContent ?? ''));
    button()!.click();
    flush();
    expect(button()?.textContent?.trim()).toBe('Fewer');
    m.on.overlay.set(false);
    flush();
    expect(corner().querySelectorAll('[data-stack-part]')).toHaveLength(2);
    expect(button()).toBeUndefined();
  });

  it('EC-209 on a folded rail: the tab before it is picked, the rail stays folded', async () => {
    const m = await mount();
    const { shell } = m.viewer;
    await m.open('core.tab.scene');
    await m.open('stand.tab.main');
    const rail = () => railGroup(shell.layout.value)!;
    shell.fold(rail().id);
    m.on.tab.set(false);
    flush();
    expect(rail().active).toBe('core.tab.scene');
    expect(rail().fold?.by).toBe('person');
  });

  it("EC-209 with no tab recorded before it: the rail's first present tab", () => {
    const shell = new ShellModel({ parts: standardParts() });
    const on = new State(true);
    const tab = (id: string) => ({
      id,
      title: id,
      icon: 'layout-grid' as const,
      place: 'strip',
      render: domView(() => null),
    });
    shell.registerViews([tab('a'), { ...tab('b'), visible: on }]);
    shell.show('b');
    // the shell's own giving way (ui shell §2, Visible flags): nothing of the viewer's
    on.set(false);
    expect(railGroup(shell.layout.value)?.active).toBe('a');
  });

  it("never in the image export: the request names only the engine's overlays, the preview none of the corners'", async () => {
    const m = await mount();
    await m.open('core.tab.export');
    const request = plugin.models.export.request.value;
    expect(Object.keys(request.overlays ?? {}).filter((k) => !['axes', 'scale', 'legend'].includes(k))).toEqual([]);
    const preview = m.el.querySelector('[data-msui-view="core.tab.export"]')!;
    expect(preview.querySelector('[data-stack-part]')).toBeNull();
    expect(m.el.querySelectorAll('[data-msui-corner-stack] [data-stack-part]').length).toBeGreaterThan(0);
  });

  it("a chunk that fails to load leaves one line in its place, the shell's Retry beside it (lazyView)", async () => {
    // a view's context as the shell gives it: the line's words are the shell's labels
    const ctx = { shell: new ShellModel({ parts: standardParts() }) } as unknown as StructViewContext;
    const host = document.createElement('div');
    let fail = true;
    const panel = { mount: (el: HTMLElement) => (el.replaceChildren('the panel'), () => {}) };
    const view = lazyView<StructViewContext>(
      () => (fail ? Promise.reject(new Error('gone')) : Promise.resolve(panel)),
      { what: 'The Selection panel' },
    );
    const stop = view.mount(host, ctx, undefined as never);
    await microtasks();
    expect(host.querySelector('[role="status"]')?.textContent).toBe('The Selection panel could not loadRetry');
    // Retry asks again: loaded now, the view in its place
    fail = false;
    host.querySelector('button')!.click();
    await microtasks();
    expect(host.textContent).toBe('the panel');
    stop();
    // a chunk that loads but whose mount throws: the same line
    const throwing = lazyView<StructViewContext>(
      async () => ({
        mount: () => {
          throw new Error('broken');
        },
      }),
      { what: 'The History panel' },
    );
    const other = document.createElement('div');
    const off = throwing.mount(other, ctx, undefined as never);
    await microtasks();
    expect(other.querySelector('[role="status"] span')?.textContent).toBe('The History panel could not load');
    expect(other.querySelector('button')?.textContent).toBe('Retry');
    off();
  });
});

describe('an extension that throws never breaks the shell', () => {
  const boom = () => {
    throw new Error('boom');
  };
  const broken = { mount: boom } as never;
  const failing: PlaceContribution[] = [
    { place: 'rail-tab', id: 'bad.tab.when', label: 'Bad tab', icon: 'layout-grid', when: boom, view: drawnNothing },
    {
      place: 'stage-pane',
      id: 'bad.pane.when',
      label: 'Bad pane',
      icon: 'layout-grid',
      when: boom,
      view: drawnNothing,
    },
    { place: 'stage-pane', id: 'bad.pane.view', label: 'Bad view', icon: 'layout-grid', view: broken },
    {
      place: 'canvas-overlay',
      id: 'bad.overlay.when',
      label: 'Bad',
      corner: 'bottom-left',
      when: boom,
      view: drawnNothing,
    },
    { place: 'canvas-overlay', id: 'bad.overlay.view', label: 'Bad', corner: 'bottom-left', view: broken },
    { place: 'atom-menu', id: 'bad.atom-menu.args', label: 'Bad args', command: 'stand.ping', args: boom },
  ];
  const warned = (code: string, id: string) => {
    plugin.models.log.flush();
    return plugin.models.log.entries.value.filter((e) => e.code === code && e.source === id).length;
  };

  it('a `when` factory that throws leaves its tab, pane and overlay out, said once each', async () => {
    const m = await mount({ places: failing });
    expect(m.el.querySelector('nav button[aria-label="Bad tab"]')).toBeNull();
    const r = await m.viewer.run('view.open', { view: 'bad.pane.when' });
    expect(r).toMatchObject({ ok: false, detail: { code: 'struct.viewer.view-unavailable' } });
    expect(m.el.querySelector('[data-stack-part="bad.overlay.when"]')).toBeNull();
    for (const id of ['bad.tab.when', 'bad.pane.when', 'bad.overlay.when'])
      expect(warned('struct.place.when-threw', id)).toBe(1);
  });

  it('a `when` said once, or a state, in every place; one whose state throws, then or later, is left out', async () => {
    const on = new State(true);
    const later = new State(false);
    const breaks = derive([later], (v) => {
      if (v) throw new Error('later');
      return true;
    });
    const tab = (id: string, when: unknown) => ({
      place: 'rail-tab',
      id: `my.tab.${id}`,
      label: id,
      icon: 'layout-grid',
      view: drawnNothing,
      when,
    });
    const overlay = { place: 'canvas-overlay', id: 'my.over', label: 'O', corner: 'bottom-left', view: drawnNothing };
    const m = await mount({
      places: [
        tab('no', false),
        tab('fn', () => false),
        tab('yes', true),
        tab('state', on),
        tab('now', derive([on], boom)),
        tab('later', breaks),
        { ...overlay, when: () => false },
        { ...overlay, id: 'my.over2', when: on },
      ] as never,
    });
    const tabs = () =>
      ['no', 'fn', 'yes', 'state', 'now', 'later'].filter((l) => m.el.querySelector(`nav button[aria-label="${l}"]`));
    expect(tabs()).toEqual(['yes', 'state', 'later']);
    expect(m.el.querySelector('[data-stack-part="my.over"]')).toBeNull();
    expect(m.el.querySelector('[data-stack-part="my.over2"]')).toBeTruthy();
    on.set(false);
    later.set(true);
    flush();
    expect(tabs()).toEqual(['yes']);
    expect(m.el.querySelector('[data-stack-part="my.over2"]')).toBeNull();
    expect(warned('struct.place.when-threw', 'my.tab.now')).toBe(1);
    expect(warned('struct.place.when-threw', 'my.tab.later')).toBe(1);
  });

  it('a view that throws draws nothing, said once a viewer: an overlay, a pane (its chrome kept)', async () => {
    const before = warned('struct.place.view-threw', 'bad.overlay.view');
    const m = await mount({ places: failing });
    const el = m.el.querySelector('[data-stack-part="bad.overlay.view"]');
    expect(el).toBeTruthy();
    expect(el!.firstElementChild!.childNodes.length).toBe(0);
    await m.open('bad.pane.view');
    expect(viewOpen(m.viewer.shell.layout.value, 'bad.pane.view')).toBe(true);
    expect(
      m.el.querySelector('[data-msui-view="bad.pane.view"] button[aria-label="Pop out over the canvas"]'),
    ).toBeTruthy();
    expect(warned('struct.place.view-threw', 'bad.overlay.view') - before).toBe(1);
    expect(warned('struct.place.view-threw', 'bad.pane.view')).toBe(1);
  });

  it('a tab, a card, a page and a band whose view throws are blank and said once each; a heading too: its label', async () => {
    const part = { label: 'Bad', icon: 'layout-grid', view: broken };
    const m = await mount({
      places: [
        { ...part, place: 'rail-tab', id: 'bad.tab.view', heading: boom, actions: boom },
        { ...part, place: 'card', id: 'bad.card.view', heading: boom },
        { ...part, place: 'page', id: 'bad.page.view' },
        { ...part, place: 'stage-top', id: 'bad.top.view', shown: () => new State(true) },
      ] as never,
    });
    for (const id of ['bad.tab.view', 'bad.card.view', 'bad.page.view']) {
      await m.open(id);
      if (id !== 'bad.page.view') expect(viewOpen(m.viewer.shell.layout.value, id), id).toBe(true);
      await m.open('core.tab.scene');
      await m.open(id);
    }
    const told = (id: string) => {
      plugin.models.log.flush();
      return plugin.models.log.entries.value.filter((e) => e.source === id).map((e) => e.text);
    };
    const nothing = (id: string) => `The place entry "${id}" draws nothing: its view failed: boom`;
    for (const id of ['bad.page.view', 'bad.top.view']) expect(told(id)).toEqual([nothing(id)]);
    const without = (id: string, what: string) =>
      `The place entry "${id}" is drawn without its \`${what}\`: it failed: boom`;
    expect(new Set(told('bad.tab.view'))).toEqual(
      new Set([nothing('bad.tab.view'), without('bad.tab.view', 'heading'), without('bad.tab.view', 'actions')]),
    );
    expect(new Set(told('bad.card.view'))).toEqual(
      new Set([nothing('bad.card.view'), without('bad.card.view', 'heading')]),
    );
    expect(told('bad.tab.view').length + told('bad.card.view').length).toBe(5);
  });

  it("a menu row's arguments that throw run nothing, said once", async () => {
    const m = await mount({ places: failing });
    const rows = menuRows(m.viewer, 'atom-menu', { target: 'A:1' });
    const bad = rows.find((r) => r.id === 'bad.atom-menu.args')!;
    bad.run();
    bad.run();
    await plugin.settle();
    expect(log.pings).toEqual([]);
    expect(warned('struct.place.args-threw', 'bad.atom-menu.args')).toBe(1);
  });
});
