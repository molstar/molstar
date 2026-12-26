/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructOrigin, StructPlugin } from '@molstar/struct-plugin';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { fakeImagePass, standInCanvasHost, withImagePass } from '@molstar/struct-plugin/testing-canvas';
import { domView } from '@molstar/ui/dom';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { createStructViewer, type PanelSectionPart, type StructPanelContext } from '../index.js';
import { createStructUi, type StructUi, type StructUiSpec, structUiOf } from '../ui.js';
import { sharedModels } from '../shared-models.js';
import { loadExportPanel } from '../views/export/export-view.js';
import { key, load1cbs, microtasks } from './fixture.js';

// Panels alone (viewer › Hosts › Panels alone): Export in a page's own element, with no viewer.

const plugins: StructPlugin[] = [];
afterEach(async () => {
  for (const p of plugins.splice(0)) await p.dispose();
  await microtasks();
  document.body.replaceChildren();
});

async function make(spec?: StructUiSpec) {
  await loadExportPanel();
  const plugin = await testStructPlugin();
  plugins.push(plugin);
  return { plugin, ui: createStructUi(plugin, spec) };
}
const box = (parent: Node = document.body) => parent.appendChild(document.createElement('div'));
async function shown(ui: StructUi, el = box()) {
  const panel = ui.mount('core.tab.export', el);
  await microtasks();
  return { el, panel };
}
const line = (el: ParentNode) => el.querySelector('[data-panel-status]')?.textContent ?? '';
const run = (p: StructPlugin, id: string, args: object, origin: StructOrigin) =>
  (p.commands as unknown as { run(id: string, a: object, o: object): Promise<unknown> }).run(id, args, { origin });
const section = (el: ParentNode, id: string) => el.querySelector<HTMLElement>(`[data-section="${id}"]`);
const isOpen = (el: ParentNode, id: string) =>
  section(el, id)?.querySelector('[aria-expanded]')?.getAttribute('aria-expanded');

describe('a panel in an element of the page', () => {
  it('Export without a viewer or a canvas: its sections and why it cannot, the rest of the page as it was', async () => {
    const { plugin, ui } = await make();
    const el = box();
    el.id = 'picture';
    el.innerHTML = '<h2>Picture</h2>';
    const panel = ui.mount('core.tab.export', 'picture');
    await microtasks();
    expect(el.firstElementChild?.tagName).toBe('H2');
    const root = el.querySelector('[role="region"]')!;
    expect([root.getAttribute('aria-label'), root.getAttribute('data-msui-theme')]).toEqual(['Export', 'light']);
    expect([...root.querySelectorAll('[data-section]')].map((s) => s.getAttribute('data-section'))).toEqual([
      'image',
      'camera',
      'session',
      'models',
    ]);
    const download = [...root.querySelectorAll('button')].find((b) => b.textContent?.includes('Export image'))!;
    expect(download.getAttribute('aria-disabled') ?? String(download.disabled)).toBe('true');
    panel.dispose();
    panel.dispose();
    expect(el.innerHTML).toBe('<h2>Picture</h2>');
  });

  it('opens a section it is shown at, again when folded; the theme the page says', async () => {
    const { ui } = await make({ theme: 'light' });
    const { el, panel } = await shown(ui);
    expect(isOpen(el, 'camera')).toBe('false');
    for (let i = 0; i < 2; i++) {
      panel.show({ section: 'camera' });
      await microtasks();
      expect(isOpen(el, 'camera')).toBe('true');
      section(el, 'camera')!.querySelector<HTMLElement>('[aria-expanded]')!.click();
      await microtasks();
    }
    const theme = () => el.querySelector('[role="region"]')!.getAttribute('data-msui-theme');
    ui.setTheme('dark');
    expect(theme()).toBe('dark');
    ui.setTheme(undefined);
    expect(theme()).toBe('light');
  });

  it('takes sections of the page’s, leaves out and orders its own', async () => {
    const seen: StructPanelContext[] = [];
    const own: PanelSectionPart<'export-section'> = {
      place: 'export-section',
      id: 'page.cite',
      label: 'Cite',
      open: true,
      view: domView<StructPanelContext>(({ ctx }) => {
        seen.push(ctx);
        return <p>How to cite</p>;
      }),
    };
    const { plugin, ui } = await make({
      add: [own],
      overrides: { 'core.export-section.geometry': null, 'core.export-section.models': { order: 1 } },
    });
    const { el } = await shown(ui);
    expect([...el.querySelectorAll('[data-section]')].map((s) => s.getAttribute('data-section'))).toEqual([
      'models',
      'image',
      'camera',
      'session',
      'page.cite',
    ]);
    expect(section(el, 'page.cite')!.textContent).toContain('How to cite');
    expect(seen[0].plugin).toBe(plugin);
    expect(await seen[0].viewer.run('session.nothing')).toMatchObject({ ok: false });
  });

  it('starts at the image the page asks for, its own section of a negative order first; a wrong size by name', async () => {
    const size = { width: 180, height: 120, unit: 'mm', dpi: 300 } as const;
    const { ui } = await make({
      export: { image: { size, autoCrop: false, format: 'webp', name: 'figure-2' } },
      add: [{ place: 'export-section', id: 'page.first', label: 'First', order: -1, view: { mount() {} } }],
    });
    const { el } = await shown(ui);
    expect(el.querySelector('[data-section]')!.getAttribute('data-section')).toBe('page.first');
    expect(section(el, 'image')!.textContent).toContain('2126 × 1417');
    expect([...section(el, 'image')!.querySelectorAll('input')].map((i) => i.value)).toContain('figure-2');
    const plugin = await testStructPlugin();
    plugins.push(plugin);
    expect(() => createStructUi(plugin, { export: { image: { size: '5k' } } } as never)).toThrow(/size/);
  });

  it('a section whose view throws draws nothing, the rest stays', async () => {
    const error = vi.spyOn(console, 'error').mockImplementation(() => {});
    const view = {
      mount() {
        throw new Error('no');
      },
    };
    const { ui } = await make({ add: [{ place: 'export-section', id: 'page.bad', label: 'Bad', open: true, view }] });
    const { el } = await shown(ui);
    expect(section(el, 'page.bad')).not.toBeNull();
    expect(section(el, 'image')).not.toBeNull();
    expect(error).toHaveBeenCalled();
  });
});

describe('refused by name', () => {
  it('a second ui says what to do; a viewer beside it, and it beside a viewer', async () => {
    const { plugin, ui } = await make();
    expect(structUiOf(plugin)).toBe(ui);
    expect(() => createStructUi(plugin)).toThrow('structUiOf(plugin)');
    await expect(createStructViewer(plugin, box())).rejects.toThrow('createStructUi');
    ui.dispose();
    expect(structUiOf(plugin)).toBeUndefined();
    const viewer = await createStructViewer(plugin, box());
    expect(() => createStructUi(plugin)).toThrow('has a viewer');
    await viewer.dispose();
    createStructUi(plugin).dispose();
  });

  it('a part mounted twice, one that is none, an element that is not there, a field or a part of the stage', async () => {
    const { plugin, ui } = await make();
    await shown(ui);
    expect(() => ui.mount('core.tab.export', box())).toThrow('mounted already');
    expect(() => ui.mount('core.tab.exprot' as never, box())).toThrow("'core.tab.export'");
    expect(() => ui.mount('core.frame.status', 'nowhere')).toThrow('nowhere');
    ui.dispose();
    expect(() => ui.mount('core.tab.export', box())).toThrow('disposed');
    const refused = (spec: object, why: string) => expect(() => createStructUi(plugin, spec)).toThrow(why);
    refused({ layout: {} }, "no field 'layout'");
    refused({ overrides: { 'core.tab.home': null } }, "'core.tab.home' names no part of a panel alone");
    const view = { mount: () => () => {} };
    refused({ add: [{ place: 'card', id: 'x', label: 'X', view }] }, "'card', which no panel alone has");
    refused({ extensions: [{ id: 'not-there', places: [] }] }, "compose 'not-there'");
    // nothing refused holds the plugin
    expect(structUiOf(plugin)).toBeUndefined();
  });
});

describe('answers', () => {
  it('a press’s end, and what the plugin did itself and failed; a page’s own run, undo and hide answer the page', async () => {
    const { plugin, ui } = await make();
    const { el } = await shown(ui);
    const untold = async (work: () => Promise<unknown>) => {
      const [before, said] = [line(el), ui.status.value];
      await work();
      await microtasks();
      expect([line(el), ui.status.value]).toEqual([before, said]);
    };
    const own = (id: string, args: object, o?: object) => () =>
      (plugin.commands as unknown as { run(id: string, a: object, o?: object): Promise<unknown> }).run(id, args, o);
    await untold(() => load1cbs(plugin));
    await untold(own('representation.hide', { target: 'water' }));
    await untold(() => plugin.api.history.undo());
    await untold(own('data.load-url', { url: 'ftp://a.example/x.cif' }));
    await untold(own('data.load-url', { url: 'ftp://a.example/x.cif' }, { origin: 'url' }));
    // a press, whatever its rights; what it composes is part of it
    await run(plugin, 'structure.apply-preset', { preset: 'auto' }, 'person');
    await microtasks();
    expect(ui.status.value).toMatchObject({ origin: 'person', command: 'structure.apply-preset', kind: 'success' });
    expect(line(el)).toContain(ui.status.value!.text);
    await own('data.load-url', { url: 'ftp://b.example/x.cif' }, { origin: 'link', pressed: true })();
    await microtasks();
    expect(ui.status.value).toMatchObject({ origin: 'link', kind: 'error', code: expect.any(String) });
    expect(line(el)).toContain(ui.status.value!.text);
    // a behavior's run that fails
    await own('data.load-url', { url: 'ftp://c.example/x.cif' }, { scope: { origin: 'host', depth: 1 } })();
    await microtasks();
    expect(ui.status.value).toMatchObject({ origin: 'host', kind: 'error' });
    expect(Object.keys(ui.status.value!)).not.toContain('result');
  });

  it('a group a press made is told once, by its title; one of its runs that fails, as the group’s end', async () => {
    const { plugin, ui } = await make();
    const { el } = await shown(ui);
    await load1cbs(plugin);
    const told: (string | undefined)[] = [];
    ui.status.listen((a) => told.push(`${a?.command} ${a?.kind} ${a?.text}`));
    const group = (label: string, runs: [string, object][], o: object) =>
      plugin.commands.group(
        label,
        async (g) => {
          for (const [id, args] of runs) await (g.run as (id: string, a: object) => Promise<unknown>)(id, args);
        },
        undefined,
        o,
      );
    const two: [string, object][] = [
      ['representation.hide', { target: 'water' }],
      ['representation.hide', { target: 'ligand' }],
    ];
    await group('Clear the view', two, { origin: 'person' });
    await microtasks();
    expect(told.splice(0)).toEqual(['group success Clear the view']);
    expect(line(el)).toContain('Clear the view');
    await group('Load it', [['data.load-url', { url: 'ftp://a.example/x.cif' }]], { origin: 'person' });
    await microtasks();
    expect(told).toEqual([expect.stringMatching(/^group error /)]);
    // a page's own answers the page
    await group('Show it', [['representation.show', { target: 'water' }]], {});
    await microtasks();
    expect(told).toHaveLength(1);
  });

  it('one line: in its own element when that is mounted, back in the panel’s foot when it goes', async () => {
    const { plugin, ui } = await make();
    const { el } = await shown(ui);
    const at = box();
    const own = ui.mount('core.frame.status', at);
    await run(plugin, 'data.load-url', { url: 'ftp://a.example/x.cif' }, 'person');
    await microtasks();
    expect([document.querySelectorAll('[data-panel-status]').length, line(el)]).toEqual([1, '']);
    expect(line(at)).toContain(ui.status.value!.text);
    own.dispose();
    await microtasks();
    expect(at.childElementCount).toBe(0);
    expect(line(el)).toContain(ui.status.value!.text);
  });

  it('a file’s question shows where the line is; the panel gone, the answer is no', async () => {
    const { plugin, ui } = await make();
    const { hostsPrompt } = plugin.models;
    const hosts = [{ host: 'models.example.org', reads: [{ what: 'structure', count: 1 }] }];
    expect(await hostsPrompt.ask(hosts)).toEqual({ cancelled: true, unasked: true });
    const { el, panel } = await shown(ui);
    const allowed = hostsPrompt.ask(hosts);
    // what draws it loads with the first question
    await vi.waitFor(() => expect(line(el)).toContain('models.example.org'));
    [...el.querySelectorAll('button')].find((b) => b.textContent?.includes('Allow once'))!.click();
    expect(await allowed).toMatchObject({ allowed: new Set(['models.example.org']) });
    // it moves with the line, still asked
    const waits = hostsPrompt.ask(hosts);
    const own = ui.mount('core.frame.status', box());
    await microtasks();
    expect(line(own && document.body)).toContain('models.example.org');
    panel.dispose();
    own.dispose();
    expect(await waits).toEqual({ cancelled: true, unasked: true });
  });

  it('a question nobody can see is answered no; a page that follows `question` asks it itself', async () => {
    const { plugin, ui } = await make();
    const { hostsPrompt } = plugin.models;
    const hosts = [{ host: 'models.example.org', reads: [{ what: 'structure', count: 1 }] }];
    const { el } = await shown(ui);
    Object.assign(el.querySelector('[data-panel-status]')!, { checkVisibility: () => false });
    expect(await hostsPrompt.ask(hosts)).toEqual({ cancelled: true, unasked: true });
    const seen: (string | undefined)[] = [];
    const off = ui.question.listen((q) => void seen.push(q?.summary));
    const answer = hostsPrompt.ask(hosts);
    await microtasks();
    expect(line(el)).toBe('');
    ui.question.value!.allow();
    expect(await answer).toMatchObject({ allowed: new Set(['models.example.org']) });
    expect(seen).toEqual(['models.example.org: 1 structure', undefined]);
    // it stops while one waits: the panel, on the screen again, takes it over
    delete (el.querySelector('[data-panel-status]') as { checkVisibility?: unknown }).checkVisibility;
    const last = ui.question.listen(() => {});
    off();
    const over = hostsPrompt.ask(hosts);
    last();
    await vi.waitFor(() => expect(line(el)).toContain('models.example.org'));
    [...el.querySelectorAll('button')].find((b) => b.textContent?.includes('Cancel'))!.click();
    expect(await over).toEqual({ cancelled: true });
  });
});

describe('keys', () => {
  const undone = async (p: StructPlugin, press: () => KeyboardEvent) => {
    const undo = vi.spyOn(p.commands, 'handleKey');
    const e = press();
    await p.settle();
    await microtasks();
    const heard = undo.mock.calls.length > 0;
    undo.mockRestore();
    return [heard, e.defaultPrevented];
  };
  const chord = { ctrlKey: true, metaKey: false };

  it('undo inside the panel only: never in a field, never the page’s, never with nothing to undo', async () => {
    const { plugin, ui } = await make();
    const { el } = await shown(ui);
    const button = el.querySelector('button')!;
    expect(await undone(plugin, () => key(button, 'z', chord))).toEqual([false, false]);
    expect(await undone(plugin, () => key(button, 'Escape'))).toEqual([false, false]);
    await load1cbs(plugin);
    // what the page loaded is no step of the person's
    expect(await undone(plugin, () => key(button, 'z', chord))).toEqual([false, false]);
    await plugin.commands.run('representation.color', { target: 'A', color: 0xff }, { origin: 'person' });
    const input = el.querySelector('[data-struct-panel]')!.appendChild(document.createElement('input'));
    expect(await undone(plugin, () => key(input, 'z', chord))).toEqual([false, false]);
    expect(await undone(plugin, () => key(document.body, 'z', chord))).toEqual([false, false]);
    expect(await undone(plugin, () => key(button, 'k', chord))).toEqual([false, false]);
    expect(await undone(plugin, () => key(button, 'z', chord))).toEqual([true, true]);
    expect(plugin.models.history.steps.value).toEqual([]);
    expect(plugin.models.scene.roots.value.length).toBe(1);
  });

  it('`keys: false`: none', async () => {
    const { plugin, ui } = await make({ keys: false });
    const { el } = await shown(ui);
    await load1cbs(plugin);
    expect(await undone(plugin, () => key(el.querySelector('button')!, 'z', chord))).toEqual([false, false]);
  });
});

describe('its look (Look, The page behind)', () => {
  const look = (el: ParentNode) => {
    const root = el.querySelector<HTMLElement>('[data-struct-panel]')!;
    return [
      root.dataset.msuiTheme,
      root.hasAttribute('data-panel-behind') && root.style.getPropertyValue('--panel-behind'),
    ];
  };
  const frame = () => new Promise((r) => requestAnimationFrame(() => r(undefined)));

  it('light or dark by the color behind each panel, followed; a theme said wins, and ends with its ui', async () => {
    const { plugin, ui } = await make();
    const el = box();
    el.style.background = '#fff';
    await shown(ui, el);
    const dark = box();
    dark.style.background = '#101614';
    ui.mount('core.frame.status', dark);
    expect([look(el), look(dark)]).toEqual([
      ['light', '#ffffff'],
      ['dark', '#101614'],
    ]);
    el.style.background = '#18211e';
    await microtasks();
    await frame();
    expect(look(el)).toEqual(['dark', '#18211e']);
    ui.setTheme('contrast');
    expect([look(el), look(dark)]).toEqual([
      ['contrast', false],
      ['contrast', false],
    ]);
    ui.setTheme(undefined);
    expect(look(el)).toEqual(['dark', '#18211e']);
    expect(() => ui.setTheme('beige' as never)).toThrow('theme');
    ui.setTheme('dark');
    ui.dispose();
    expect(() => ui.setTheme('dark')).toThrow('disposed');
    const next = createStructUi(plugin, { theme: 'light' });
    await shown(next, el);
    expect(look(el)).toEqual(['light', false]);
  });
});

describe('what a control leads to', () => {
  const offers = (p: StructPlugin, view: string, section?: string) =>
    p.commands.offers('view.open', { view, ...(section ? { section } : {}) });

  it('there as `createStructUi` returns, and gone as the ui is', async () => {
    const plugin = await testStructPlugin();
    plugins.push(plugin);
    for (let i = 0; i < 2; i++) {
      const ui = createStructUi(plugin, { open: () => {} });
      expect(offers(plugin, 'home')).toBe(true);
      ui.dispose();
      expect(plugin.commands.get('view.open')).toBeUndefined();
    }
  });

  it('a mounted panel by its sections, the rest the page’s `open`, else nowhere; taken off with the ui', async () => {
    const { plugin, ui } = await make();
    await microtasks();
    expect([offers(plugin, 'export'), offers(plugin, 'core.tab.home')]).toEqual([false, false]);
    const { el } = await shown(ui);
    expect([offers(plugin, 'export', 'camera'), offers(plugin, 'export', 'camra')]).toEqual([true, false]);
    expect(await run(plugin, 'view.show-section', { view: 'export', section: 'camera' }, 'person')).toMatchObject({
      ok: true,
    });
    await microtasks();
    expect(isOpen(el, 'camera')).toBe('true');
    expect(await run(plugin, 'view.open', { view: 'export', section: 'camra' }, 'person')).toMatchObject({ ok: false });
    ui.dispose();
    const open = vi.fn();
    const next = createStructUi(plugin, { open });
    await microtasks();
    await plugin.settle();
    await microtasks();
    expect(offers(plugin, 'home')).toBe(true);
    await run(plugin, 'view.open', { view: 'state-tree', context: { node: 'a' } }, 'person');
    await run(plugin, 'view.export', {}, 'person');
    expect(open.mock.calls).toEqual([
      ['core.tab.scene', { section: 'state-tree', context: { node: 'a' } }],
      ['core.tab.export', {}],
    ]);
    next.dispose();
    await microtasks();
    expect(plugin.commands.get('view.open')).toBeUndefined();
    // a viewer after it has its own
    const viewer = await createStructViewer(plugin, box());
    expect(offers(plugin, 'home')).toBe(true);
    await viewer.dispose();
  });

  it('`show` answers: a section by its name, the nearest one it has; a panel disposed', async () => {
    const { ui } = await make();
    const { el, panel } = await shown(ui);
    expect(panel.show({ section: 'camera' })).toMatchObject({ ok: true });
    expect(panel.show({ section: 'camra' })).toMatchObject({
      ok: false,
      code: 'not-found',
      field: 'section',
      message: expect.stringContaining("did you mean 'camera'?"),
    });
    // the geometry exporters are not in this plugin
    expect(panel.show({ section: 'geometry' })).toMatchObject({ ok: false });
    const button = el.querySelector('button')!;
    button.focus();
    panel.dispose();
    expect(panel.show({ section: 'camera' })).toMatchObject({ ok: false, code: 'blocked' });
    // the focus was in it: it stays at the panel's place
    expect([document.activeElement, el.hasAttribute('tabindex')]).toEqual([el, true]);
    el.blur();
    expect(el.hasAttribute('tabindex')).toBe(false);
  });

  it('a disposed plugin has none', async () => {
    const { plugin } = await make();
    await plugin.dispose();
    expect(() => createStructUi(plugin)).toThrow('disposed');
  });
});

describe('what panels share', () => {
  it('one model an id, made at its first use, gone with the host', () => {
    const shared = sharedModels();
    const dispose = vi.fn();
    const make = vi.fn(() => ({ picked: 'a', dispose }));
    expect(shared.of('scene', make)).toBe(shared.of('scene', make));
    expect(make).toHaveBeenCalledTimes(1);
    shared.dispose();
    shared.dispose();
    expect(dispose).toHaveBeenCalledTimes(1);
  });
});

describe('disposed in any order', () => {
  type Part = 'panel' | 'ui' | 'canvas' | 'plugin';
  const orders: Part[][] = [
    ['panel', 'ui', 'canvas', 'plugin'],
    ['ui', 'panel', 'plugin'],
    ['canvas', 'plugin', 'ui', 'panel'],
    ['plugin', 'panel', 'ui'],
    ['canvas', 'panel', 'canvas', 'ui', 'plugin'],
  ];
  it.each(orders.map((o) => [o.join(', '), o] as const))('%s', async (_, order) => {
    const errors = vi.spyOn(console, 'error');
    const { plugin, ui } = await make();
    await plugin.attachCanvas(withImagePass(standInCanvasHost(), fakeImagePass()).host);
    const { el, panel } = await shown(ui);
    const end: Record<Part, () => unknown> = {
      panel: () => panel.dispose(),
      ui: () => ui.dispose(),
      canvas: () => plugin.detachCanvas(plugin.config.views.defaultId),
      plugin: () => plugin.dispose(),
    };
    for (const part of order) {
      await end[part]();
      await microtasks();
      // without its canvas the panel stays
      if (part === 'canvas' && order[0] === 'canvas' && el.childElementCount)
        expect(section(el, 'image')).not.toBeNull();
    }
    ui.dispose();
    expect(el.childElementCount).toBe(0);
    expect(structUiOf(plugin)).toBeUndefined();
    expect(errors).not.toHaveBeenCalled();
  });

  it('a panel gone while its code is on its way draws nothing; another in its place', async () => {
    const { ui } = await make();
    const el = box();
    ui.mount('core.tab.export', el).dispose();
    const { panel } = await shown(ui, el);
    expect([el.childElementCount, el.querySelectorAll('[data-section="image"]').length]).toEqual([1, 1]);
    panel.dispose();
  });
});

describe('where it is', () => {
  it('two plugins on one page, a ui each: each its own answers, keys and end', async () => {
    const [a, b] = [await make(), await make({ theme: 'dark' })];
    const [pa, pb] = [await shown(a.ui), await shown(b.ui)];
    await run(a.plugin, 'data.load-url', { url: 'ftp://a.example/x.cif' }, 'person');
    await microtasks();
    expect(line(pa.el)).not.toBe('');
    expect([line(pb.el), b.ui.status.value]).toEqual(['', undefined]);
    pa.panel.show({ section: 'camera' });
    await microtasks();
    expect([isOpen(pa.el, 'camera'), isOpen(pb.el, 'camera')]).toEqual(['true', 'false']);
    await a.plugin.dispose();
    await microtasks();
    expect([pa.el.childElementCount, section(pb.el, 'image') !== null]).toEqual([0, true]);
  });

  it('in a shadow root its styles are there, and go with it', async () => {
    const { ui } = await make();
    const root = box().attachShadow({ mode: 'open' });
    const styled = () => root.querySelectorAll('style').length + (root.adoptedStyleSheets?.length ?? 0);
    const { panel, el } = await shown(ui, box(root) as HTMLDivElement);
    expect(section(el, 'image')).not.toBeNull();
    expect(styled()).toBeGreaterThan(0);
    panel.dispose();
    await microtasks();
    expect(styled()).toBe(0);
  });
});
