/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Animation in Scene's lower half (viewer › Animation): its button, the inspector given back by it and by Escape, a
// pick over it, what plays said on it, the state tree's lower half; the tab it was, by its id, name, override and kept
// layout; a tab of an app's own.

import { State } from '@molstar/core/reactive';
import type { StructPlugin } from '@molstar/struct-plugin';
import { flush } from '@molstar/ui/dom';
import { findView, viewOpen } from '@molstar/ui/shell/layout';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import type { StructViewerSpec } from '../index.js';
import { AnimationView } from '../index.js';
import { stoppable } from '../views/animation/playing.js';
import { loadAnimationPanel } from '../views/animation/animation-tab.js';
import { loadStateTreePage } from '../views/state-tree/state-tree-view.js';
import { defaultPlugin, load1cbs, microtasks, mountViewer } from './fixture.js';

let plugin: StructPlugin;
let m: Awaited<ReturnType<typeof mountViewer>> | undefined;
beforeAll(async () => {
  plugin = await defaultPlugin();
  await load1cbs(plugin);
  await Promise.all([loadAnimationPanel(), loadStateTreePage()]);
});
afterAll(() => plugin.dispose());
afterEach(async () => {
  await plugin.commands.run('camera.spin', { on: false });
  await m?.close();
  m = undefined;
});

const settle = async () => {
  await m!.viewer.settle();
  await microtasks();
  flush();
};
const open = async (spec: Partial<StructViewerSpec> = {}, scene = true) => {
  m = await mountViewer(plugin, spec as never);
  if (scene) await m.viewer.run('view.open', { view: 'scene' });
  await settle();
  return m.viewer;
};
const at = <T extends HTMLElement>(selector: string) => m!.el.querySelector<T>(selector);
const toggle = () => at<HTMLButtonElement>('[data-animation-toggle]')!;
const part = () => at('[data-scene-animation]');
const press = async (el: HTMLElement) => {
  el.focus();
  el.click();
  flush();
  await settle();
};
const rows = () => [...m!.el.querySelectorAll<HTMLElement>('[data-scene-rows] [role="treeitem"]')];
const rowOf = (text: string) => rows().find((r) => r.textContent?.includes(text))!;
const inspector = () => at('[data-scene-inspector]')!;
const inspectorShown = () => inspector().parentElement!.style.display !== 'none';
const buttonOf = (el: HTMLElement, name: string) =>
  [...el.querySelectorAll('button')].find((b) => b.textContent?.trim() === name)!;
const key = (el: Element, k: string) => {
  const e = new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true });
  el.dispatchEvent(e);
  flush();
  return e;
};

describe('the button', () => {
  it('no tab of the rail; off at the start; pressed, Animation is in the inspector’s place, the rows above it', async () => {
    await open();
    expect(at('nav button[aria-label="Animation"]')).toBeNull();
    expect(part()).toBeNull();
    const button = toggle();
    expect(button.getAttribute('aria-pressed')).toBe('false');
    await press(button);
    expect(button.getAttribute('aria-pressed')).toBe('true');
    expect(document.activeElement).toBe(button);
    expect(rows().length).toBeGreaterThan(3);
    expect(inspectorShown()).toBe(false);
    for (const n of ['Play', 'Stop']) expect(buttonOf(part()!, n)).toBeDefined();
    expect(part()!.textContent).not.toContain('Wiggle');
  });

  it('pressed again, or Escape in the tree or on it, gives back what the inspector showed', async () => {
    const viewer = await open();
    await press(rowOf('Cartoon'));
    const shown = inspector().textContent;
    for (const back of [
      () => press(toggle()),
      async () => void key(toggle(), 'Escape'),
      async () => void key(rowOf('Cartoon'), 'Escape'),
      async () => void key(buttonOf(part()!, 'Play'), 'Escape'),
    ]) {
      await press(toggle());
      expect(inspectorShown()).toBe(false);
      await back();
      expect(viewer.animation.on.value).toBe(false);
      expect(inspectorShown()).toBe(true);
      expect(inspector().textContent).toBe(shown);
      expect(rowOf('Cartoon').getAttribute('aria-selected')).toBe('true');
    }
    // the next Escape is the tree's own
    key(rowOf('Cartoon'), 'Escape');
    expect(rowOf('Cartoon').getAttribute('aria-selected')).not.toBe('true');
  });

  it('the focus in it goes to its button as it closes', async () => {
    await open();
    await press(toggle());
    const play = buttonOf(part()!, 'Play');
    play.focus();
    key(play, 'Escape');
    expect(document.activeElement).toBe(toggle());
  });

  it('a row picked, the picked one too, shows its inspector; what was set is kept', async () => {
    const viewer = await open();
    await press(toggle());
    viewer.animation.model(() => undefined as never).picked.set('rock');
    await press(rowOf('Polymer'));
    expect(part()).toBeNull();
    expect(inspectorShown()).toBe(true);
    await press(toggle());
    expect(part()!.textContent).toContain('Camera rock');
    await press(rowOf('Polymer'));
    expect(part()).toBeNull();
    expect(rowOf('Polymer').getAttribute('aria-selected')).toBe('true');
  });
});

describe('while something plays', () => {
  it('its button says what; pressed, it is at that one, with Stop; a row picked stops nothing', async () => {
    await open();
    await plugin.commands.run('camera.spin', { on: true });
    flush();
    expect(toggle().getAttribute('aria-label')).toBe('Animation, playing: Camera spin');
    expect(toggle().hasAttribute('data-changed')).toBe(true);
    await press(toggle());
    expect(part()!.textContent).toContain('Playing: Camera spin');
    await press(rowOf('Polymer'));
    expect(toggle().hasAttribute('data-changed')).toBe(true);
    await press(toggle());
    await press(buttonOf(part()!, 'Stop'));
    expect(toggle().getAttribute('aria-label')).toBe('Animation');
    expect(toggle().hasAttribute('data-changed')).toBe(false);
  });
});

describe('Stop on the canvas', () => {
  const stop = () => at('[data-toolbar-button][aria-label^="Stop"]');
  const shown = () => (stop() && !stop()!.hidden ? stop()!.getAttribute('aria-label') : undefined);
  it('Scene closed: there while something plays, saying what; before every other button; stops it', async () => {
    await open({}, false);
    expect(shown()).toBeUndefined();
    await plugin.commands.run('camera.spin', { on: true });
    await settle();
    expect(shown()).toBe('Stop: Camera spin');
    expect(stop()!.getAttribute('data-tip')).toBe('Stop: Camera spin');
    expect(at('[data-msui-stage-toolbar] [data-toolbar-button]')).toBe(stop());
    stop()!.click();
    await settle();
    expect(shown()).toBeUndefined();
    expect((plugin.models.settings.device.value.animate as { name: string }).name).toBe('off');
  });

  it('not for frames or a story’s snapshots: their own bar has Pause', () => {
    const on = (models: object) =>
      stoppable({ models: { settings: plugin.models.settings, ...models } } as never).value;
    expect(on({ trajectory: new State({ playing: 'x' }), snapshots: { playing: new State(true) } })).toEqual([]);
    expect(on({ animation: { playing: new State('explode') } })).toEqual(['explode']);
  });

  it('folded: the button’s icon and name tell it, its first row stops it', async () => {
    const viewer = await open({}, false);
    viewer.stage.setSize(390, 600);
    await settle();
    const button = () => at('[data-msui-stage-toolbar] [aria-label^="Toolbar"][aria-haspopup]')!;
    expect(button().getAttribute('aria-label')).toBe('Toolbar');
    const icon = () => button().querySelector('svg')!.innerHTML;
    const tools = icon();
    // the Select mode shows without opening it
    await plugin.commands.run('selection.set-mode', { mode: 'select' });
    await settle();
    const select = icon();
    expect(select).not.toBe(tools);
    await plugin.commands.run('camera.spin', { on: true });
    await settle();
    expect(button().getAttribute('aria-label')).toBe('Toolbar, playing: Camera spin');
    expect([tools, select]).not.toContain(icon());
    await plugin.commands.run('selection.set-mode', { mode: 'interact' });
    await plugin.commands.run('camera.spin', { on: false });
    await settle();
    expect(icon()).toBe(tools);
    await plugin.commands.run('camera.spin', { on: true });
    await settle();
    await press(button());
    expect(document.querySelector('[role="menu"] [role^="menuitem"]')!.textContent).toContain('Stop: Camera spin');
  });

  it('an app leaves it out', async () => {
    await open({ overrides: { 'core.toolbar.stop': null } }, false);
    await plugin.commands.run('camera.spin', { on: true });
    await settle();
    expect(stop()).toBeNull();
  });
});

describe('with the state tree', () => {
  const cell = () => at('[data-state-tree-cell]')!;
  it('the same lower half under it; a cell picked shows; off, its pick carried, Animation stays', async () => {
    const viewer = await open();
    await press(at('[data-state-tree-toggle]')!);
    await vi.waitFor(() => expect(at('[data-state-tree-page]')).not.toBeNull());
    const page = viewer.stateTree.page.value!;
    const refs = plugin.models.stateTree.nodes.filter((n) => n.kind === 'representation').map((n) => n.ref);
    await press(toggle());
    expect(at('[data-state-tree-page] [data-scene-animation]')).not.toBeNull();
    expect(cell().parentElement!.style.display).toBe('none');
    page.pick(refs[0]);
    await settle();
    expect(part()).toBeNull();
    expect(cell().parentElement!.style.display).not.toBe('none');
    // Escape in its tree gives the cell back, the pick as it was
    await press(toggle());
    key(cell().closest('[data-state-tree-page]')!.querySelector('[role="treeitem"][aria-selected="true"]')!, 'Escape');
    expect(viewer.animation.on.value).toBe(false);
    expect(page.picked.value).toBe(refs[0]);
    await press(toggle());
    await press(at('[data-state-tree-toggle]')!);
    expect(at('[data-scene-rows] [data-scene-animation]')).not.toBeNull();
    // a cell named by a command is to be seen
    await viewer.run('view.state-tree', { node: refs[1] });
    await settle();
    expect(viewer.animation.on.value).toBe(false);
  });
});

describe('the tab it was', () => {
  it('its id and its name open it, Scene closed or on another tab; closed by them too', async () => {
    const viewer = await open({}, false);
    for (const view of ['core.tab.animation', 'animation']) {
      await viewer.run('view.open', { view: 'export' });
      expect((await viewer.run('view.open', { view })).ok, view).toBe(true);
      await settle();
      expect(viewOpen(viewer.shell.layout.value, 'core.tab.scene')).toBe(true);
      expect(part(), view).not.toBeNull();
      viewer.animation.hide();
    }
  });

  it('a section of Scene’s rows shows its inspector', async () => {
    const viewer = await open();
    await press(toggle());
    await viewer.run('view.open', { view: 'scene', section: 'sequence' });
    await settle();
    expect(part()).toBeNull();
  });

  const gone = async (spec: object) => {
    await open(spec as never);
    expect(toggle()).toBeNull();
    expect(plugin.commands.offers('view.open', { view: 'animation' })).toBe(false);
  };
  it('left out by its button’s id', () => gone({ overrides: { 'core.scene-toolbar.animation': null } }));
  it('left out by the tab’s id, and told the button’s', async () => {
    await gone({ overrides: { 'core.tab.animation': null } });
    const said = plugin.models.log.entries.value.findLast((e) => e.code === 'struct.viewer.retired-part');
    expect(said?.text).toContain('core.scene-toolbar.animation');
  });

  it('named in `tabs` and as a neighbor: left out of the order, the added part next to Scene', async () => {
    const mine = { place: 'rail-tab', id: 'my.tab', label: 'Mine', icon: 'box', view: { mount: () => () => {} } };
    const viewer = await open({
      tabs: ['core.tab.animation', 'core.tab.scene', '...'],
      add: [{ ...mine, after: 'animation' }],
    } as never);
    // (the rail itself follows the order the person kept)
    expect(viewer.places.tabs.slice(0, 2).map((p) => p.id)).toEqual(['core.tab.scene', 'my.tab']);
    expect(toggle()).not.toBeNull();
  });

  it('a kept layout with the tab open: Scene there in its place', async () => {
    const first = await open();
    const saved = JSON.parse(JSON.stringify(first.shell.save())) as object;
    const group = findView(first.shell.layout.value, 'core.tab.scene')!.group.id;
    await m!.close();
    const old = JSON.parse(JSON.stringify(saved), (_, v) =>
      v?.id === group && v.views
        ? { ...v, views: [...v.views, 'core.tab.animation'], active: 'core.tab.animation' }
        : v,
    );
    await plugin.commands.run('settings.set', { area: 'layout', values: { shell: old } });
    m = await mountViewer(plugin);
    await settle();
    const layout = m.viewer.shell.layout.value;
    expect(findView(layout, 'core.tab.animation')).toBeUndefined();
    expect(viewOpen(layout, 'core.tab.scene')).toBe(true);
  });
});

describe('an app’s own', () => {
  const tab = {
    place: 'rail-tab',
    id: 'my.tab.animation',
    label: 'Animation',
    icon: 'clapperboard',
    view: AnimationView,
  };
  it('a tab with one part, the button left out; its name opens the tab', async () => {
    const viewer = await open({ add: [tab], overrides: { 'core.scene-toolbar.animation': null } } as never);
    expect(toggle()).toBeNull();
    expect((await viewer.run('view.open', { view: 'animation' })).ok).toBe(true);
    await settle();
    const view = at('[data-msui-view="my.tab.animation"]')!;
    for (const n of ['Play', 'Stop']) expect(buttonOf(view, n)).toBeDefined();
  });

  it('without Scene nothing leads to it, unless the app adds the tab', async () => {
    const viewer = await open({ overrides: { 'core.tab.scene': null } } as never, false);
    expect(viewer.animation.there).toBe(false);
    expect(plugin.commands.offers('view.open', { view: 'animation' })).toBe(false);
    await m!.close();
    await open({ overrides: { 'core.tab.scene': null }, add: [tab] } as never, false);
    expect(plugin.commands.offers('view.open', { view: 'animation' })).toBe(true);
  });
});
