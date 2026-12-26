// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import type { StructPlugin } from '@molstar/struct-plugin';
import { flush } from '@molstar/ui/dom';
import type { StructPieceId, StructViewer, StructViewerSpec } from '../index.js';
import type { ActionPart } from '../pieces.js';
import { Pieces } from '../pieces.js';
import { toolbarGroups } from '../stage.js';
import { SceneTreeModel } from '../views/scene/scene-tree.js';
import { SelectionBarModel } from '../views/selection/selection-bar.js';
import { defaultPlugin, holdStyles, load1cbs, microtasks, mountViewer } from './fixture.js';

// A host's own code in the pieces and the parts (viewer › Composition, Pieces; Places, Failures): what throws is said
// and takes nothing with it, a press of the host's own stands without the built-in's command.

holdStyles();
let plugin: StructPlugin;
let m: Awaited<ReturnType<typeof mountViewer>> | undefined;
beforeAll(async () => {
  plugin = await defaultPlugin();
  await load1cbs(plugin);
  await plugin.commands.run('selection.set', { target: 'resi 10' } as never);
  return () => plugin.dispose();
});
afterEach(async () => {
  vi.restoreAllMocks();
  await m?.close();
  m = undefined;
  plugin.models.log.clear();
});
const open = async (spec: StructViewerSpec) => {
  m = await mountViewer(plugin, spec);
  await microtasks();
  return m.viewer;
};
const boom = () => {
  throw new Error('boom');
};
const said = (code: string) => plugin.models.log.entries.value.filter((e) => e.code === code).map((e) => e.source);

/** The rows of every menu that offers an action, by id, as `overrides` leave them. */
function rows(v: Pick<StructViewer, 'run'>, overrides: Partial<Record<StructPieceId, Partial<ActionPart> | null>>) {
  const pieces = new Pieces(overrides);
  const bar = new SelectionBarModel({ plugin, run: v.run, pieces });
  const tree = new SceneTreeModel({ plugin, run: v.run, pieces });
  const component = tree.rows.value.find((r) => r.kind === 'component')!;
  const out = {
    scene: tree.menu(component),
    buttons: bar.buttons(),
    menu: bar.menu(),
    canvas: bar.menus.canvas(),
    selection: bar.menus.selection(),
  };
  bar.dispose();
  tree.dispose();
  return out;
}

describe('a host’s code that throws', () => {
  it('a `when`: its action is left out of Scene and every menu, said once', async () => {
    const overrides = { 'core.node.focus': { when: boom }, 'core.canvas.export': { when: boom } };
    const v = await open({ overrides, layout: { start: 'scene' } });
    await microtasks();
    expect(v.root.querySelectorAll('[role="treeitem"]').length).toBeGreaterThan(2);
    for (let i = 0; i < 2; i++) {
      const { scene, canvas } = rows(v, overrides);
      expect(scene.map((r) => r.id)).not.toContain('core.node.focus');
      expect(scene.map((r) => r.id)).toContain('core.node.select');
      expect(canvas.map((r) => r.id)).toContain('reset-camera');
      expect(canvas.map((r) => r.id)).not.toContain('export');
    }
    await microtasks();
    expect(said('struct.place.when-threw').sort()).toEqual(['core.canvas.export', 'core.node.focus']);
  });

  it('a press, at once or later: said, nothing thrown', async () => {
    const run = vi.fn(boom);
    const later = vi.fn(async () => boom());
    const v = await open({
      overrides: { 'core.toolbar.camera': { run } },
      add: [{ place: 'canvas-menu', id: 'my.row', label: 'Mine', run: later as never }],
    });
    const { scene } = rows(v, { 'core.node.focus': { run } });
    expect(() => scene.find((r) => r.id === 'core.node.focus')!.run!()).not.toThrow();
    const camera = toolbarGroups(v, v.places.toolbar)
      .flatMap((g) => g.items)
      .find((i) => i.id === 'core.toolbar.camera')!;
    expect(() => camera.run!()).not.toThrow();
    const { menuRows } = await import('../menu-rows.js');
    menuRows(v, 'canvas-menu', {})[0].run!();
    await microtasks();
    expect([run, later].map((f) => f.mock.calls.length)).toEqual([2, 1]);
    expect(said('struct.place.run-threw')).toEqual(['core.node.focus', 'core.toolbar.camera', 'my.row']);
  });

  it('a part’s other callbacks: the viewer is made without what they say', async () => {
    const v = await open({
      overrides: {
        'core.toolbar.spin': { visible: boom },
        'core.toolbar.expand': { badge: boom },
        'core.top.sequence': { shown: boom },
      },
    });
    const items = toolbarGroups(v, v.places.toolbar).flatMap((g) => g.items);
    expect(items.map((i) => i.id)).toContain('core.toolbar.expand');
    const [more] = items.filter((i) => i.id === 'core.toolbar.more');
    const list = (more.menu as State<{ id: string }[]>).value ?? more.menu;
    expect(list.map((r) => r.id)).not.toContain('core.toolbar.spin');
    expect(said('struct.place.when-threw').sort()).toEqual(['core.toolbar.spin', 'core.top.sequence']);
    expect(said('struct.place.view-threw')).toEqual(['core.toolbar.expand']);
  });
});

describe('a host’s own press', () => {
  it('the other names nothing has: a command needed, its values, a behavior, the menu’s places and forms', async () => {
    const button = { place: 'canvas-toolbar', label: 'M', icon: 'pencil', run() {} } as const;
    await open({
      overrides: { 'core.toolbar.camera': { values: { nope: 1 } } },
      add: [{ ...button, id: 'm', needs: 'camera.rset' }],
      settings: { behaviorsFirst: ['focus.behavior.suroundings'] },
      menu: {
        places: {
          'export.imge': { view: 'export', title: 'E' },
          'export.image': { view: 'exprt', title: 'E' },
        },
        forms: { 'nope.nope': {} as never },
      },
    });
    expect(said('struct.viewer.unknown-command').sort()).toEqual(['export.imge', 'm', 'nope.nope']);
    expect(said('struct.viewer.invalid-value')).toEqual(['core.toolbar.camera']);
    expect(said('struct.viewer.unknown-behavior')).toEqual(['focus.behavior.suroundings']);
    expect(said('struct.viewer.unknown-view')).toEqual(['export.image']);
  });

  it('a command there is none of is said, with the nearest; the viewer’s own are not judged', async () => {
    await open({
      overrides: { 'core.toolbar.camera': { command: 'camera.rset' } },
      add: [{ place: 'canvas-toolbar', id: 'm', label: 'M', icon: 'pencil', command: 'view.opne' }],
    });
    expect(said('struct.viewer.unknown-command').sort()).toEqual(['core.toolbar.camera', 'm']);
    const text = plugin.models.log.entries.value.map((e) => e.text).join();
    expect(text).toContain("did you mean 'camera.reset'?");
    expect(text).toContain("did you mean 'view.open'?");
  });

  it('stands with the built-in’s view left out: the toolbar, the menus, the bar, Scene', async () => {
    const run = vi.fn();
    const v = await open({
      overrides: {
        'core.tab.export': null,
        'core.tab.selection': null,
        'core.toolbar.export': { run, where: 'pill' },
      },
    });
    const button = toolbarGroups(v, v.places.toolbar)
      .flatMap((g) => g.items)
      .find((i) => i.id === 'core.toolbar.export');
    button?.run?.();
    expect(run).toHaveBeenCalledTimes(1);
    const mine = { run };
    const all = rows(v, {
      'core.canvas.export': mine,
      'core.selection.color': mine,
      'core.selection.measure': mine,
      'core.node.clip': mine,
    });
    const press = (list: readonly { id: string; run?: () => unknown }[], id: string) =>
      list.find((r) => r.id === id)?.run?.();
    press(all.canvas, 'export');
    press(all.buttons, 'color');
    press(all.menu, 'measure');
    press(all.scene, 'core.node.clip');
    expect(run).toHaveBeenCalledTimes(5);
    // the built-ins' own beside them lead nowhere still
    expect(all.buttons.map((r) => r.id)).toEqual(['color', 'hide', 'mode']);
    expect(all.scene.map((r) => r.id)).not.toContain('core.node.slab');
  });

  it('a command in place of a press is the command’s, state, key and menu with it', async () => {
    const v = await open({
      overrides: { 'core.toolbar.measure': { command: 'camera.reset', label: 'Fit', where: 'pill' } },
    });
    const item = toolbarGroups(v, v.places.toolbar)
      .flatMap((g) => g.items)
      .find((i) => i.id === 'core.toolbar.measure')!;
    expect(item).toMatchObject({ command: 'camera.reset', label: 'Fit' });
    expect([item.run, item.on, item.menu]).toEqual([undefined, undefined, undefined]);
  });

  it('the bar’s words press it, its `when` followed', async () => {
    const run = vi.fn();
    const show = new State(true);
    const v = await open({
      overrides: { 'core.selection.focus': { run }, 'core.selection.hide': { label: 'Put away', when: () => show } },
    });
    const bar = () => [...v.root.querySelectorAll<HTMLElement>('[data-selection-bar] button')];
    const commands = vi.spyOn(plugin.commands, 'run');
    bar()
      .find((b) => b.textContent?.includes('ILE 10'))!
      .click();
    expect(run).toHaveBeenCalledTimes(1);
    expect(commands).not.toHaveBeenCalled();
    expect(bar().some((b) => b.textContent === 'Put away')).toBe(true);
    show.set(false);
    await microtasks();
    expect(bar().some((b) => b.textContent === 'Put away')).toBe(false);
    show.set(true);
    await microtasks();
    expect(bar().some((b) => b.textContent === 'Put away')).toBe(true);
  });
});

describe('a host’s view in the frame', () => {
  /** A view that says its id and what `read` makes of its model. */
  const mine = (id: string, read: (model: never) => unknown = () => '') => ({
    view: {
      mount(el: HTMLElement, { model }: { model: unknown }) {
        el.textContent = `${id} ${String(read(model as never))}`;
        return () => {};
      },
    },
  });

  it('the legends, the scale and a story’s playback', async () => {
    await plugin.commands.run('representation.color-by', { target: 'all', theme: 'chain-id' } as never);
    for (const title of ['One', 'Two']) plugin.models.snapshots.add({ title });
    const v = await open({
      legends: { show: true },
      overrides: {
        'core.frame.legends': mine('legends', (s: State<unknown[]>) => s.value.length),
        'core.frame.scale': mine('scale', (s: { maxWidth: number }) => s.maxWidth),
        'core.frame.playback': mine('playback', (s: { variant: string }) => s.variant),
      } as StructViewerSpec['overrides'],
    });
    const text = (id: string) => v.root.querySelector(`[data-struct-frame="${id}"]`)?.textContent;
    expect(text('core.frame.legends')).toMatch(/^legends [1-9]/);
    expect(text('core.frame.scale')).toBe('scale 120');
    expect(text('core.frame.playback')).toBe('playback floating');
  });

  it('the empty canvas’s mark, with the glass one turned off too', async () => {
    const empty = await defaultPlugin();
    const overrides = { 'core.frame.empty-mark': mine('mark') } as StructViewerSpec['overrides'];
    const e = await mountViewer(empty, { splash: false, overrides });
    try {
      await vi.waitFor(() => {
        flush();
        expect(e.el.querySelector('[data-struct-frame="core.frame.empty-mark"]')?.textContent).toBe('mark ');
      }, 3000);
    } finally {
      await e.close();
      await empty.dispose();
    }
  });
});
