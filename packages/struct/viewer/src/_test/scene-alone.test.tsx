/** @jsxImportSource @molstar/ui/dom */
// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene in a page's elements, whole and in two (viewer › Hosts › Panels alone, Scene in two).

import { domView, flush } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import { MinimalStructPluginSpec } from '@molstar/struct-plugin';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { LoadOnce } from '@molstar/ui/load-once';
import { ViewerCss } from '../theme.js';
import { createStructUi, type StructUi, type StructUiPartId, type StructUiSpec } from '../ui.js';
import { AnimationCode } from '../views/animation/animation-tab.js';
import { StateTreeCode } from '../views/state-tree/state-tree-view.js';
import { defaultPlugin, holdStyles, key, load1cbs, microtasks, viewerChunks } from './fixture.js';

holdStyles();
const scrolls = Element.prototype.scrollIntoView;
let plugin: StructPlugin;
let ui: StructUi | undefined;
beforeAll(async () => {
  Element.prototype.scrollIntoView = () => {};
  // jsdom paints nothing (`mountViewer`)
  Object.defineProperty(document, 'hidden', { configurable: true, value: true });
  await Promise.all([
    viewerChunks(),
    import('../views/scene/scene-view.js'),
    import('../views/scene/scene-lower.js'),
    import('../panels/page-menu.js'),
    AnimationCode.load(),
    StateTreeCode.load(),
  ]);
  plugin = await defaultPlugin();
  await load1cbs(plugin);
});
afterEach(() => {
  ui?.dispose();
  ui = undefined;
  document.body.replaceChildren();
});
afterAll(async () => {
  Element.prototype.scrollIntoView = scrolls;
  await plugin.dispose();
});

const settle = async () => {
  await plugin.settle();
  await microtasks();
  await microtasks();
};
const at = async (id: StructUiPartId) => {
  const el = document.body.appendChild(document.createElement('div'));
  const panel = ui!.mount(id, el);
  await settle();
  return { el, panel };
};
const start = (spec?: StructUiSpec) => (ui = createStructUi(plugin, spec));
const at0 = () => {
  start();
  return at('core.tab.scene');
};
const rowsIn = (el: ParentNode) => [...el.querySelectorAll<HTMLElement>('[role="treeitem"]')];
const button = (el: ParentNode, name: RegExp) =>
  [...el.querySelectorAll('button')].find((b) =>
    name.test(b.getAttribute('aria-label') ?? b.title ?? b.textContent ?? ''),
  );
const byWord = (el: ParentNode, word: string) =>
  [...el.querySelectorAll('button')].find((b) => b.textContent?.trim() === word);
const click = async (el: HTMLElement | undefined) => {
  el!.dispatchEvent(new Event('pointerdown', { bubbles: true, composed: true }));
  el!.focus();
  el!.click();
  flush();
  await settle();
};
const title = (el: ParentNode) => el.querySelector('[data-scene-inspector]')?.getAttribute('data-scene-inspector');
const pickRow = (el: ParentNode, text: RegExp) => click(rowsIn(el).find((r) => text.test(r.textContent ?? '')));
const menuOf = () => document.querySelector('[data-msui-command-menu]');

describe('whole', () => {
  it('its rows and what is picked, in one element; nothing in it leads nowhere', async () => {
    start();
    const { el } = await at('core.tab.scene');
    expect(rowsIn(el).length).toBeGreaterThan(2);
    await pickRow(el, /Polymer/);
    expect(el.querySelector('[data-scene-half]')).toBeNull();
    expect(el.querySelector('[data-alone]')).toBeNull();
    expect(el.textContent).toMatch(/Color/);
    // no Home, no files dropped
    expect(el.textContent).not.toMatch(/Open Home|drop/i);
  });

  it('Preset and Styles open under their buttons, in the panel; a press outside, a second press and the panel’s end close it', async () => {
    start();
    const { el, panel } = await at('core.tab.scene');
    for (const word of ['Preset', 'Styles']) {
      await click(byWord(el, word));
      expect(menuOf(), word).not.toBeNull();
      expect(el.contains(menuOf())).toBe(true);
      await click(byWord(el, word));
      expect(menuOf(), word).toBeNull();
    }
    await click(byWord(el, 'Preset'));
    document.body.dispatchEvent(new Event('pointerdown', { bubbles: true, composed: true }));
    flush();
    expect(menuOf()).toBeNull();
    await click(byWord(el, 'Preset'));
    panel.dispose();
    flush();
    expect(menuOf()).toBeNull();
  });

  it('the menu’s code did not load: said on the panel’s line, its Retry opens it under the button', async () => {
    const { el } = await at0();
    const load = vi.spyOn(LoadOnce.prototype, 'load').mockRejectedValueOnce(new Error('offline'));
    await click(byWord(el, 'Preset'));
    load.mockRestore();
    expect(menuOf()).toBeNull();
    expect(ui!.status.value).toMatchObject({
      text: 'The command menu could not load',
      kind: 'error',
      code: 'struct.viewer.menu-failed',
    });
    const line = el.querySelector('[data-panel-status]')!;
    expect(line.textContent).toContain('The command menu could not load');
    await click(button(line, /^Retry/));
    expect(menuOf()).not.toBeNull();
    // under Preset still: a second press closes it
    await click(byWord(el, 'Preset'));
    expect(menuOf()).toBeNull();
  });

  it('a cell the page itself named wrong is the page’s answer; a person’s is told on the line', async () => {
    const { el } = await at0();
    const line = () => el.querySelector('[data-panel-status]')?.textContent ?? '';
    const show = (origin: 'host' | 'person') => plugin.commands.run('view.state-tree', { node: 'no-such' }, { origin });
    expect(await show('host')).toMatchObject({ ok: false });
    await settle();
    expect([line(), ui!.status.value]).toEqual(['', undefined]);
    const r = await show('person');
    await settle();
    expect(line()).toContain((r as { message: string }).message);
  });

  it('Undo takes back a person’s step', async () => {
    start();
    const { el } = await at('core.tab.scene');
    const steps = plugin.models.history.steps.value.length;
    await click(button(rowsIn(el).find((r) => /Polymer/.test(r.textContent ?? ''))!, /^Visibility/));
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    await click(el.querySelector<HTMLElement>('[data-scene-undo]')!);
    expect(plugin.models.history.steps.value.length).toBe(steps);
  });

  it('on a narrow page its toolbar goes on a second line, none of it cut', () => {
    expect(ViewerCss).toMatch(/\[data-scene-panel\] \[role='toolbar'\]\[data-compact\] \{\s*flex-wrap: wrap/);
  });

  it('an override leaves out a button, a page’s section is in the inspector', async () => {
    const view = domView(() => (<p>of the page</p>) as HTMLElement);
    start({
      overrides: { 'core.scene-toolbar.undo': null, 'core.scene-toolbar.animation': null },
      add: [{ place: 'inspector-section', id: 'mine', label: 'Notes', view }],
    });
    const { el, panel } = await at('core.tab.scene');
    expect(el.querySelector('[data-scene-undo], [data-animation-toggle]')).toBeNull();
    expect(panel.show({ section: 'animation' })).toMatchObject({ ok: false, code: 'not-found' });
    const no = panel.show({ section: 'zzz' });
    expect(no).toMatchObject({ ok: false, code: 'not-found' });
    expect(!no.ok && no.message).toMatch(/state-tree.*sequence.*mine/);
    expect(panel.show({ section: 'mine' }).ok).toBe(true);
    await pickRow(el, /Polymer/);
    expect(el.textContent).toMatch(/Notes/);
  });
});

describe('in two', () => {
  const both = async (first: 'rows' | 'half') => {
    start();
    const ids = ['core.tab.scene', 'core.scene.inspector'] as const;
    const made = [];
    for (const id of first === 'rows' ? ids : [...ids].reverse()) made.push(await at(id));
    const [rows, half] = first === 'rows' ? made : [...made].reverse();
    return { rows, half };
  };

  it.each(['rows', 'half'] as const)('what is picked in one shows in the other, %s first', async (first) => {
    const { rows, half } = await both(first);
    await pickRow(rows.el, /Polymer/);
    expect(rows.el.querySelector('[data-alone]')).not.toBeNull();
    expect(half.el.textContent).toMatch(/Polymer/);
    expect(rows.el.querySelector('input[type="range"]')).toBeNull();
    // its own element gone, it is under the rows again, at the same row; and apart again
    half.panel.dispose();
    await settle();
    expect(rows.el.querySelector('[data-alone]')).toBeNull();
    expect(rows.el.textContent).toMatch(/Color/);
    const again = await at('core.scene.inspector');
    expect(again.el.textContent).toMatch(/Polymer/);
    // the rows gone, it stays; mounted again they are at what was picked
    rows.panel.dispose();
    await settle();
    expect(again.el.textContent).toMatch(/Polymer/);
    const back = await at('core.tab.scene');
    expect(back.el.querySelector('[role="treeitem"][aria-selected="true"]')?.textContent).toMatch(/Polymer/);
  });

  it('Animation opens in the inspector’s element from its button by the rows; Escape there closes it, the focus back', async () => {
    const { rows, half } = await both('rows');
    await pickRow(rows.el, /Polymer/);
    const toggle = rows.el.querySelector<HTMLElement>('[data-animation-toggle]')!;
    await click(toggle);
    expect(rows.el.querySelector('[data-scene-animation]')).toBeNull();
    const shown = half.el.querySelector<HTMLElement>('[data-scene-animation]')!;
    expect(shown).not.toBeNull();
    const inside = shown.querySelector<HTMLElement>('button')!;
    inside.focus();
    key(inside, 'Escape');
    await settle();
    expect(half.el.querySelector('[data-scene-animation]')).toBeNull();
    expect(document.activeElement).toBe(toggle);
    expect(half.el.textContent).toMatch(/Polymer/);
  });

  it('the State tree is in the rows’ place, its cell in the inspector’s; back, the row’s is there', async () => {
    const { rows, half } = await both('half');
    await pickRow(rows.el, /Polymer/);
    await click(rows.el.querySelector<HTMLElement>('[data-state-tree-toggle]')!);
    expect(rows.el.querySelector('[data-scene-state-tree]')).not.toBeNull();
    expect(rows.el.querySelector('[data-state-tree-cell]')?.closest('[data-alone]') ?? null).toBe(null);
    expect(half.el.querySelector('[data-state-tree-cell]')).not.toBeNull();
    await click(rows.el.querySelector<HTMLElement>('[data-state-tree-toggle]')!);
    expect(half.el.querySelector('[data-state-tree-cell]')).toBeNull();
    expect(half.el.textContent).toMatch(/Polymer/);
  });

  it('an edit open under the rows as the inspector is mounted ends as it was going, one step; then it moves', async () => {
    start();
    const rows = await at('core.tab.scene');
    await pickRow(rows.el, /Cartoon/);
    const slider = () => rows.el.querySelector<HTMLInputElement>('input[type="range"]')!;
    await vi.waitFor(() => expect(slider()).not.toBeNull());
    const own = slider();
    const steps = plugin.models.history.steps.value.length;
    const from = own.value;
    const to = async (v: string) => {
      own.value = v;
      own.dispatchEvent(new Event('input', { bubbles: true }));
      await settle();
    };
    own.dispatchEvent(new Event('pointerdown', { bubbles: true }));
    const next = String(Number(from) === Number(own.min) ? Number(own.max) : Number(own.min));
    await to(next);
    const el = document.body.appendChild(document.createElement('div'));
    ui!.mount('core.scene.inspector', el);
    await microtasks();
    expect(own.isConnected).toBe(true);
    own.dispatchEvent(new Event('pointerup', { bubbles: true }));
    own.dispatchEvent(new Event('change', { bubbles: true }));
    await settle();
    await vi.waitFor(() => expect(own.isConnected).toBe(false));
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    await vi.waitFor(() => expect(el.querySelector<HTMLInputElement>('input[type="range"]')?.value).toBe(next));
  });

  it('`view.open` finds each: the State tree with Scene alone, and none without', async () => {
    start();
    expect(plugin.commands.offers('view.state-tree' as never, {})).toBe(false);
    const half = await at('core.scene.inspector');
    expect(plugin.commands.offers('view.state-tree' as never, {})).toBe(false);
    expect(half.el.textContent).toMatch(/pick|select/i);
    await at('core.tab.scene');
    expect(plugin.commands.offers('view.state-tree' as never, {})).toBe(true);
  });
});

describe('what a person opens comes into view', () => {
  // the window 600 high, the inspector's element where a test puts it
  const lay = (el: HTMLElement, top: number, height: number) => {
    const root = el.querySelector<HTMLElement>('[data-scene-half]')!;
    root.getBoundingClientRect = () => new DOMRect(0, top, 300, height);
    const calls = vi.fn();
    root.scrollIntoView = calls;
    return calls;
  };
  // the press is read a frame later, the scroll is the next one's
  const frame = async () => {
    for (let i = 0; i < 3; i++) await new Promise((r) => requestAnimationFrame(r));
  };
  const two = async () => {
    vi.stubGlobal('innerHeight', 600);
    start();
    await pickedNone();
    const rows = await at('core.tab.scene');
    const half = await at('core.scene.inspector');
    return { rows, half };
  };
  const pickedNone = async () => {
    const { el, panel } = await at('core.tab.scene');
    const on = el.querySelector<HTMLElement>('[role="treeitem"][aria-selected="true"]');
    if (on) await click(on);
    panel.dispose();
  };

  it('a row and Animation, below the window: by the least scroll; once it shows, nothing moves', async () => {
    const { rows, half } = await two();
    const calls = lay(half.el, 900, 200);
    await pickRow(rows.el, /Polymer/);
    await frame();
    expect(calls).toHaveBeenCalledWith({ block: 'nearest', inline: 'nearest' });
    calls.mockClear();
    await click(rows.el.querySelector<HTMLElement>('[data-animation-toggle]')!);
    await frame();
    expect(calls).toHaveBeenCalled();
    const shown = lay(half.el, 300, 200);
    await pickRow(rows.el, /Ligand/);
    await frame();
    expect(shown).not.toHaveBeenCalled();
  });

  it('not a pick of the page’s, not one in a drawer the page keeps out of sight', async () => {
    const { rows, half } = await two();
    const calls = lay(half.el, 900, 200);
    await pickRow(rows.el, /Polymer/);
    await frame();
    calls.mockClear();
    // the page fixes it in place
    half.el.style.position = 'fixed';
    await pickRow(rows.el, /Ligand/);
    await frame();
    expect(calls).not.toHaveBeenCalled();
  });
});

describe('a small plugin', () => {
  it('Entities says what its rows do here', async () => {
    const small = await testStructPlugin({ features: MinimalStructPluginSpec().features, replace: true });
    try {
      await load1cbs(small);
      ui = createStructUi(small);
      const el = document.body.appendChild(document.createElement('div'));
      ui.mount('core.tab.scene', el);
      await vi.waitFor(() => expect(rowsIn(el).length).toBeGreaterThan(2));
      rowsIn(el)
        .find((r) => /^Entities/.test(r.textContent ?? ''))!
        .click();
      await vi.waitFor(() => expect(el.textContent).toMatch(/Pick an entity, a chain or a residue to hide it\./));
      ui.dispose();
      ui = undefined;
    } finally {
      await small.dispose();
    }
  });

  it('has no button for what it has not; nothing loaded is said, with the page’s Home where it has one', async () => {
    const small = await testStructPlugin({ features: MinimalStructPluginSpec().features, replace: true });
    try {
      const open = vi.fn();
      ui = createStructUi(small, { open });
      const el = document.body.appendChild(document.createElement('div'));
      ui.mount('core.tab.scene', el);
      await microtasks();
      await microtasks();
      expect(el.textContent).toMatch(/Nothing loaded yet/);
      for (const b of el.querySelectorAll('button'))
        expect(b.textContent + (b.title ?? '')).not.toMatch(/Preset|Styles/);
      await click(byWord(el, 'Open a file'));
      expect(open).toHaveBeenCalledWith('core.tab.home', expect.anything());
      ui.dispose();
      ui = undefined;
    } finally {
      await small.dispose();
    }
  });
});
