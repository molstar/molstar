/** @jsxImportSource @molstar/ui/dom */
// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The record of a panel and the one resolver, read by the viewer and by panels alone (viewer › Hosts › Panels alone, A
// record).

import { existsSync, readFileSync } from 'node:fs';
import { dirname, join, relative, sep } from 'node:path';
import { fileURLToPath } from 'node:url';
import { MinimalStructPluginSpec, type StructPlugin } from '@molstar/struct-plugin';
import {
  Clipping,
  DefaultStructPluginSpec,
  Measurement,
  Move,
  Selection,
  Shape,
  Superposition,
  Tools,
} from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { State } from '@molstar/core/reactive';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import {
  createStructViewer,
  DefaultStructViewerSpec,
  type LazyStructViewerExtension,
  type StructViewerSpec,
} from '../index.js';
import { hasSection, checkNeeds, isComposed, sectionNames, sectionWhy } from '../panels/panel.js';
import { ExportPanel } from '../panels/export.js';
import { ScenePanel } from '../panels/scene.js';
import { SelectionPanel } from '../panels/selection.js';
import { StatusPart } from '../panels/status.js';
import { PiecePlaces } from '../pieces.js';
import { composePlaces } from '../places.js';
import { createStructUi, type StructUi, type StructUiPartId, type StructUiSpec } from '../ui.js';
import { SceneAnimation } from '../views/scene/scene-animation.js';
import { SceneStateTree } from '../views/scene/scene-state-tree.js';
import { loadExportPanel } from '../views/export/export-view.js';
import { loadSelectionPanel } from '../views/selection/selection-tab.js';
import { defaultPlugin, load1cbs, microtasks } from './fixture.js';

// jsdom lays nothing out
const scrolls = Element.prototype.scrollIntoView;
beforeAll(() => void (Element.prototype.scrollIntoView = () => {}));
afterAll(() => void (Element.prototype.scrollIntoView = scrolls));

type StructFeatureLike = NonNullable<ReturnType<typeof MinimalStructPluginSpec>['features']>[number];
const plugins: StructPlugin[] = [];
afterEach(async () => {
  for (const p of plugins.splice(0)) await p.dispose();
  await microtasks();
  document.body.replaceChildren();
});
async function make(...args: Parameters<typeof testStructPlugin>) {
  const plugin = await testStructPlugin(...args);
  plugins.push(plugin);
  return plugin;
}
const box = () => document.body.appendChild(document.createElement('div'));
const view = { mount: () => () => {} };
const sectionsIn = (el: ParentNode) =>
  [...el.querySelectorAll('[data-section]')].map((s) => s.getAttribute('data-section'));

describe('one record, one resolver', () => {
  it('Export’s sections are the same in a viewer and alone, by the same overrides and neighbors', async () => {
    await loadExportPanel();
    const spec = {
      add: [
        { place: 'export-section', id: 'page.two', label: 'Two', view },
        { place: 'export-section', id: 'page.one', label: 'One', view, before: 'page.two' },
      ],
      overrides: { 'core.export-section.camera': null, 'core.export-section.models': { order: 1 } },
    } as unknown as StructUiSpec & StructViewerSpec;
    const alone = await make();
    const el = box();
    const ui = createStructUi(alone, spec);
    const panel = ui.mount('core.tab.export', el);
    expect(panel.show({ section: 'page.one' })).toMatchObject({ ok: true });
    expect(panel.show({ section: 'camera' })).toMatchObject({ ok: false, code: 'not-found' });
    const viewer = await createStructViewer(await make(), box(), spec);
    await viewer.run('view.open', { view: 'core.tab.export' });
    await microtasks();
    const own = sectionsIn(el);
    expect(own).toEqual(['models', 'image', 'session', 'page.one', 'page.two']);
    // a page has no section for what it has not composed; a viewer says whose it is
    expect(sectionsIn(viewer.root).filter((s) => s !== 'geometry')).toEqual(own);
    await viewer.dispose();
  });

  it('refuses the same, in the same words', async () => {
    const plugin = await make();
    const wrong: StructUiSpec[] = [
      { overrides: { 'core.export-section.camrea': null } } as never,
      { overrides: { 'core.export-section.camera': { icon: 'x' } } } as never,
      { add: [{ place: 'export-section', id: 'a', label: 'A' }] } as never,
      { add: [1, 2].map(() => ({ place: 'export-section', id: 'a', label: 'A', view })) } as never,
      { add: [{ place: 'export-section', id: 'a', label: 'A', view, after: 'b' }] } as never,
    ];
    const why = (make: () => unknown) => {
      try {
        make();
      } catch (e) {
        return (e as Error).message.replace(' of a panel alone', '');
      }
      return 'nothing';
    };
    for (const spec of wrong) {
      const said = why(() => createStructUi(plugin, spec));
      expect(said).not.toBe('nothing');
      const nearest = (s: string) => s.split(':')[0];
      expect(nearest(said)).toBe(nearest(why(() => composePlaces(plugin, spec as StructViewerSpec))));
    }
  });

  it('a part for any of a page’s panels, mounted or not; one of an extension for another place is left, its code too', async () => {
    const plugin = await make({ features: DefaultStructPluginSpec().features, replace: true });
    const load = vi.fn();
    const lazy: LazyStructViewerExtension = {
      id: 'theirs',
      stub: {
        places: [
          { place: 'scene-other-row', id: 'theirs.row', label: 'Row' },
          { place: 'selection-section', id: 'theirs.section', label: 'Section', view },
        ],
      },
      load,
    };
    vi.spyOn(plugin.extensions.list, 'value', 'get').mockReturnValue([
      { id: 'theirs', state: 'loaded' } as (typeof plugin.extensions.list.value)[number],
    ]);
    const panels = [ExportPanel, SelectionPanel];
    const { places, follow } = composePlaces(
      plugin,
      { places: [], extensions: [lazy], overrides: { 'core.selection-section.move': null } },
      panels,
    );
    follow()();
    expect(places.owned.map(([, p]) => p.id)).toEqual(['theirs.section']);
    expect(load).not.toHaveBeenCalled();
    expect(sectionNames(SelectionPanel, places)).toEqual([
      'color',
      'show-as',
      'measure',
      'clipping',
      'superpose',
      'theirs.section',
    ]);
    // Selection is not one of these: its pieces are not a page's to override
    expect(() => composePlaces(plugin, { overrides: { 'core.selection-section.move': null } }, [ExportPanel])).toThrow(
      'names no part of a panel alone',
    );
  });

  it('a record’s sections and pieces are the pieces there are', async () => {
    for (const p of [ExportPanel, SelectionPanel, ScenePanel, StatusPart]) {
      for (const piece of Object.values(p.sections)) if (piece) expect(PiecePlaces).toHaveProperty([piece]);
      for (const head of p.pieces)
        expect(
          Object.keys(PiecePlaces).some((id) => id.startsWith(head)),
          head,
        ).toBe(true);
    }
    const listed = [ExportPanel, SelectionPanel].flatMap((p) => Object.values(p.sections));
    expect(listed.sort()).toEqual(
      Object.keys(PiecePlaces)
        .filter((id) => /-section\./.test(id))
        .sort(),
    );
    const { places } = composePlaces(await make(), { overrides: { 'core.scene-toolbar.animation': null } });
    expect(hasSection(ScenePanel, 'animation', places.pieces)).toBe(false);
    expect(hasSection(ScenePanel, 'state-tree', places.pieces)).toBe(true);
    expect(sectionWhy(ScenePanel, 'state-tre', places)).toContain("'state-tree'");
    expect(sectionWhy(ScenePanel, 'sequence', places)).toBeUndefined();
    expect(sectionWhy(ExportPanel, 'camrea', places)).toContain("'camera'");
  });
});

describe('what a panel needs', () => {
  it('a feature the page has not composed, by its name and where it goes', async () => {
    const plugin = await make({ features: MinimalStructPluginSpec().features, replace: true });
    expect(isComposed(SelectionPanel, plugin)).toBe(false);
    expect(() => checkNeeds(SelectionPanel, plugin)).toThrow(
      /import \{ Selection \} from '@molstar\/struct-plugin\/default'.*features: \[\.\.\.MinimalStructPluginSpec\(\)\.features, Selection\]/,
    );
    expect(() => checkNeeds(ExportPanel, plugin)).not.toThrow();
  });

  it('a section of Selection is there with the feature it runs, in a page and in a viewer, and opens', async () => {
    await loadSelectionPanel();
    const { features } = MinimalStructPluginSpec();
    const cases: [readonly StructFeatureLike[], string[]][] = [
      [[], ['color', 'show-as']],
      [
        [Shape, Tools, Move],
        ['color', 'show-as', 'move'],
      ],
      [
        [Tools, Clipping, Superposition, Measurement],
        ['color', 'show-as', 'measure', 'clipping', 'superpose'],
      ],
    ];
    const error = vi.spyOn(console, 'error').mockImplementation(() => {});
    for (const [more, sections] of cases) {
      const plugin = await make({ features: [...features!, Selection, ...more] as never, replace: true });
      const { places } = composePlaces(plugin, { places: [] }, [SelectionPanel]);
      expect(sectionNames(SelectionPanel, places)).toEqual(sections);
      for (const gone of ['move', 'clipping', 'superpose', 'measure'].filter((n) => !sections.includes(n)))
        expect(sectionWhy(SelectionPanel, gone, places)).toContain(`no section '${gone}'`);
      const viewer = await createStructViewer(plugin, box());
      for (const section of sections) {
        await viewer.run('view.open', { view: 'core.tab.selection', section });
        await vi.waitFor(() => {
          const el = viewer.root.querySelector(`[data-section="${section}"]`)!;
          expect(el.querySelector('[aria-expanded]')?.getAttribute('aria-expanded'), section).toBe('true');
          // its form or its rows: more than its title
          expect(el.querySelectorAll('button, input, [role]').length, section).toBeGreaterThan(2);
        });
      }
      expect(sectionsIn(viewer.root)).toEqual(sections);
      expect(plugin.commands.offers('view.open', { view: 'core.tab.selection', section: 'move' })).toBe(
        sections.includes('move'),
      );
      await viewer.dispose();
    }
    expect(error.mock.calls).toEqual([]);
  });

  it('a tab whose feature is not composed is not in the rail; Scene fills its place, Selection scrolls in it', async () => {
    const { features } = MinimalStructPluginSpec();
    const tabs = async (more: readonly StructFeatureLike[]) => {
      const viewer = await createStructViewer(
        await make({ features: [...features!, ...more] as never, replace: true }),
        box(),
      );
      const views = viewer.shell.views.value;
      const there = ['core.tab.scene', 'core.tab.selection'].map((id) => [
        !!viewer.root.querySelector(`[data-rail-button][data-ref="${id}"]`),
        (views.get(id) as { fill?: boolean } | undefined)?.fill === true,
      ]);
      const offered = viewer.plugin.commands.offers('view.open', { view: 'selection' });
      await viewer.dispose();
      return [...there, offered];
    };
    expect([await tabs([]), await tabs([Selection])]).toEqual([
      [[true, true], [false, false], false],
      [[true, true], [true, false], true],
    ]);
  });

  it('what an override removed is not offered, by any of its names', async () => {
    const viewer = await createStructViewer(await make(), box(), {
      overrides: { 'core.export-section.camera': null, 'core.scene-toolbar.animation': null },
    });
    const offers = (view: string, section?: string) =>
      viewer.plugin.commands.offers('view.open', { view, ...(section ? { section } : {}) });
    expect(offers('export', 'image')).toBe(true);
    expect(offers('export', 'camera')).toBe(false);
    expect(offers('core.tab.export', 'camera')).toBe(false);
    expect(offers('animation')).toBe(false);
    await viewer.dispose();
  });

  it('Animation and the State tree where Scene is a panel, a tab or not', async () => {
    const plugin = await make({ features: DefaultStructPluginSpec().features, replace: true });
    const { places } = composePlaces(plugin, { places: [] });
    for (const scene of [true, false]) {
      const host = { plugin, places, isPanel: (id: string) => scene && id === 'core.tab.scene' };
      const tree = new SceneStateTree(host);
      expect(new SceneAnimation(host).there).toBe(scene);
      expect(tree.there).toBe(scene);
      tree.dispose();
    }
  });
});

describe('Selection in a page', () => {
  const alone = async (spec?: StructUiSpec, load = true) => {
    await Promise.all([loadSelectionPanel(), import('../views/selection/pick-view.js')]);
    const plugin = await defaultPlugin();
    plugins.push(plugin);
    if (load) await load1cbs(plugin);
    return { plugin, ui: createStructUi(plugin, spec) };
  };
  const at = async (ui: StructUi, id: StructUiPartId, found: string) => {
    const el = box();
    const panel = ui.mount(id, el);
    await vi.waitFor(() => expect(el.querySelector(found)).not.toBeNull());
    return { el, panel };
  };
  const type = (el: ParentNode, text: string) => {
    const field = el.querySelector<HTMLInputElement>('[data-selection-field] input')!;
    field.value = text;
    field.dispatchEvent(new Event('input', { bubbles: true }));
    return field;
  };
  const press = (el: ParentNode, name: string) =>
    [...el.querySelectorAll('button')]
      .find((b) => b.textContent?.trim() === name || b.getAttribute('aria-label') === name)!
      .click();
  const openIn = (el: ParentNode) =>
    [...el.querySelectorAll('[data-section]')]
      .filter((s) => s.querySelector('[aria-expanded]')?.getAttribute('aria-expanded') === 'true')
      .map((s) => s.getAttribute('data-section'));

  it('its field selects what is typed, adds and takes out; what it cannot read is said under it, not in the line', async () => {
    const { plugin, ui } = await alone();
    const { el } = await at(ui, 'core.tab.selection', '[data-selection-field]');
    const residues = () => plugin.models.selection.summary.value.count.residues;
    const field = type(el, 'A:10-20');
    field.dispatchEvent(new KeyboardEvent('keydown', { key: 'Enter', bubbles: true }));
    await vi.waitFor(() => expect(residues()).toBe(11));
    type(el, 'A:21-22');
    press(el, 'Add');
    await vi.waitFor(() => expect(residues()).toBe(13));
    press(el, 'Subtract');
    await vi.waitFor(() => expect(residues()).toBe(11));
    type(el, 'resn (HEM');
    press(el, 'Go');
    await vi.waitFor(() => expect(el.querySelector('[data-selection-field] [role="alert"]')?.textContent).toBeTruthy());
    expect(residues()).toBe(11);
    expect(field.value).toBe('resn (HEM');
    expect(ui.status.value).toBeUndefined();
    // typed again, it is no longer about that text
    type(el, 'resn');
    await microtasks();
    expect(el.querySelector('[data-selection-field] [role="alert"]')).toBeNull();
  });

  it('mounted again it is as it was: the open section, the text', async () => {
    const { ui } = await alone(undefined, false);
    const first = await at(ui, 'core.tab.selection', '[data-section="move"]');
    expect(openIn(first.el)).toEqual(['color']);
    expect(first.panel.show({ section: 'show-as' })).toMatchObject({ ok: true });
    type(first.el, 'A:1');
    await microtasks();
    first.panel.dispose();
    const { el } = await at(ui, 'core.tab.selection', '[data-section="move"]');
    expect(openIn(el)).toEqual(['show-as']);
    expect(el.querySelector<HTMLInputElement>('[data-selection-field] input')!.value).toBe('A:1');
  });

  it('the field in an element of its own is not in the panel too, until it goes', async () => {
    const { ui } = await alone(undefined, false);
    const { el } = await at(ui, 'core.tab.selection', '[data-selection-field]');
    const field = await at(ui, 'core.selection.field', '[data-selection-field]');
    await microtasks();
    expect(el.querySelector('[data-selection-field]')).toBeNull();
    field.panel.dispose();
    await microtasks();
    expect(el.querySelector('[data-selection-field]')).not.toBeNull();
  });

  it('the bar offers Color once the panel is on the page, a page’s words on its buttons', async () => {
    const { plugin, ui } = await alone({ overrides: { 'core.selection.hide': { label: 'Out of sight' } } });
    await plugin.commands.run('selection.set', { target: 'A:10-20' });
    const { el } = await at(ui, 'core.frame.selection-bar', '[data-selection-bar] button');
    const names = () => [...el.querySelectorAll('button')].map((b) => b.getAttribute('aria-label') ?? b.textContent);
    expect(names().join()).toContain('Out of sight');
    expect(names().join()).not.toContain('Color');
    await at(ui, 'core.tab.selection', '[data-section="color"]');
    await vi.waitFor(() => expect(names().join()).toContain('Color'));
  });

  it('undo ends at what the page made: its structure stays, a person’s own step goes', async () => {
    const { plugin, ui } = await alone(undefined, false);
    await load1cbs(plugin);
    const { el } = await at(ui, 'core.tab.selection', '[data-selection-field]');
    const undo = async () => {
      const e = new KeyboardEvent('keydown', {
        key: 'z',
        code: 'KeyZ',
        ctrlKey: true,
        bubbles: true,
        cancelable: true,
      });
      el.querySelector('[data-section] button')!.dispatchEvent(e);
      await plugin.settle();
    };
    const roots = () => plugin.models.scene.roots.value.length;
    // the page's own code, however it says so
    await plugin.commands.run('representation.color', { target: 'A:1-5', color: 0xff0000 });
    await plugin.commands.run('selection.set', { target: 'A:10-20' });
    await plugin.commands.run('selection.invert', {}, { origin: 'person', pressed: true } as never);
    expect(plugin.models.history.undoBlocked.value?.code).toBe('nothing-to-undo');
    await undo();
    expect(roots()).toBe(1);
    await plugin.commands.run('representation.color', { target: 'A:8', color: 0xff }, {
      origin: 'person',
      pressed: true,
    } as never);
    expect(plugin.models.history.steps.value).toHaveLength(1);
    // what the page does after it is undone as any
    await plugin.commands.run('representation.color', { target: 'A:9', color: 0xff });
    await undo();
    await undo();
    await undo();
    expect(plugin.models.history.steps.value).toHaveLength(0);
    expect(roots()).toBe(1);
  });

  it('Escape clears the selection, with Tools, Focus and Keys composed or not', async () => {
    await loadSelectionPanel();
    const { features } = MinimalStructPluginSpec();
    for (const more of [[Selection], DefaultStructPluginSpec().features!]) {
      const plugin = await make({
        features: more.length === 1 ? ([...features!, ...more] as never) : more,
        replace: true,
      } as never);
      await load1cbs(plugin);
      const ui = createStructUi(plugin);
      const { el } = await at(ui, 'core.tab.selection', '[data-section]');
      await plugin.commands.run('selection.set', { target: 'A:10-20' });
      const e = new KeyboardEvent('keydown', { key: 'Escape', code: 'Escape', bubbles: true, cancelable: true });
      el.querySelector('[data-section] button')!.dispatchEvent(e);
      await vi.waitFor(() => expect(plugin.models.selection.summary.value.empty).toBe(true));
      expect(e.defaultPrevented).toBe(true);
      ui.dispose();
    }
  });

  it('with nothing selected it says what works there: a click that picks, the switch to it, or only the text', async () => {
    const { plugin, ui } = await alone(undefined, false);
    const canvas = new State({ status: 'none' });
    vi.spyOn(plugin, 'canvas', 'get').mockReturnValue(canvas.asReadonly as never);
    const { el } = await at(ui, 'core.tab.selection', '[data-selection-summary]');
    const said = () => el.querySelector('[data-selection-summary]')!.textContent;
    expect(said()).toContain('Type what to select.');
    canvas.set({ status: 'ready' });
    await vi.waitFor(() => expect(said()).toContain('Choose Select'));
    await plugin.commands.run('selection.set-mode', { mode: 'select' });
    await vi.waitFor(() => expect(said()).toContain('Click the structure to pick'));
  });

  it('its example is of the structure there, and is read', async () => {
    const { plugin, ui } = await alone();
    const { el } = await at(ui, 'core.tab.selection', '[data-selection-field]');
    const { placeholder } = el.querySelector<HTMLInputElement>('[data-selection-field] input')!;
    // of the structure there: each selects something
    expect(placeholder).toMatch(/^A:\d+-\d+, or REA$/);
    const examples = placeholder.split(', or ');
    for (const target of [...examples, examples.join(', ')])
      expect(await plugin.commands.run('selection.set', { target }), target).toMatchObject({ ok: true });
  });

  it('its answer goes as the selection changes; an error is the reader’s, a part with nothing named', async () => {
    const { plugin, ui } = await alone();
    const { el } = await at(ui, 'core.tab.selection', '[data-selection-field]');
    const answer = () => el.querySelector('[data-selection-answer]')!;
    type(el, 'A:10, A:9999');
    press(el, 'Go');
    await vi.waitFor(() => expect(answer().textContent).toMatch(/A:9999 selects nothing/));
    await plugin.commands.run('selection.set', { target: 'A:12' });
    await vi.waitFor(() => expect(answer().textContent).toBe(''));
    type(el, 'pocket');
    press(el, 'Go');
    await vi.waitFor(() => expect(answer().textContent).toMatch(/pocket/));
    expect(el.textContent).not.toMatch(/await|addWords|plugin\./);
    const r = await plugin.commands.run('selection.set', { target: 'pocket' });
    expect(r).toMatchObject({ ok: false, hint: expect.stringContaining('addWords') });
  });

  it('for a finger: compact, its rows and fields as tall as one needs', async () => {
    vi.stubGlobal('matchMedia', (q: string) => ({
      matches: /coarse/.test(q),
      addEventListener() {},
      removeEventListener() {},
    }));
    const { ui } = await alone(undefined, false);
    const { el } = await at(ui, 'core.tab.selection', '[data-selection-field]');
    expect(el.querySelector('[data-struct-panel]')!.hasAttribute('data-panel-touch')).toBe(true);
  });

  it('a viewer’s has its field and its mode elsewhere', async () => {
    const plugin = await make({ features: DefaultStructPluginSpec().features, replace: true });
    const viewer = await createStructViewer(plugin, box());
    await viewer.run('view.open', { view: 'core.tab.selection' });
    await vi.waitFor(() => expect(viewer.root.querySelector('[data-section="color"]')).not.toBeNull());
    expect(viewer.root.querySelector('[data-selection-field]')).toBeNull();
    await viewer.dispose();
  });
});

describe('names of views', () => {
  it('a page’s `open` is told the ids there are, a retired name’s too', async () => {
    const opened: [string, object][] = [];
    const plugin = await make();
    createStructUi(plugin, { open: (view, at) => void opened.push([view, at]) });
    const run = (args: object) => plugin.commands.run('view.open', args as never);
    for (const view of ['scene', 'log', 'story', 'canvas', 'animation', 'core.page.state-tree', 'sequence', 'mine'])
      await run({ view });
    await run({ view: 'state-tree', section: 'x' });
    expect(opened).toEqual([
      ['core.tab.scene', {}],
      ['core.tab.history', {}],
      ['core.card.story', {}],
      ['core.tab.settings', {}],
      ['core.tab.scene', { section: 'animation' }],
      ['core.tab.scene', { section: 'state-tree' }],
      ['core.top.sequence', {}],
      ['mine', {}],
      ['core.tab.scene', { section: 'x' }],
    ]);
  });

  it('a retired part’s id in a page’s overrides is refused by name; a viewer’s spec, written before, leaves it', async () => {
    const plugin = await make();
    for (const id of ['core.tab.animation', 'core.card.log', 'core.page.state-tree']) {
      const overrides = { [id]: null } as StructUiSpec['overrides'];
      expect(() => createStructUi(plugin, { overrides }), id).toThrow(`'${id}' names no part of a panel alone`);
      expect(composePlaces(plugin, { places: [], overrides } as never).places.retired).toEqual([id]);
    }
  });

  it('the ids are the viewer’s own views', async () => {
    const { ViewIds } = await import('../retired.js');
    const { places } = composePlaces(await make(), DefaultStructViewerSpec());
    expect([...ViewIds].sort()).toEqual([...places.tabs, ...places.cards, ...places.tops].map((p) => p.id).sort());
  });
});

describe('the entry', () => {
  it('imports no list of the viewer’s parts, no view, no shell before a panel asks for its code', () => {
    const src = join(dirname(fileURLToPath(import.meta.url)), '..');
    const loads = (entry: string) => {
      const seen = new Set<string>();
      const visit = (file: string) => {
        if (seen.has(file)) return;
        seen.add(file);
        const code = readFileSync(file, 'utf8');
        // what loads with it: not a type's, not an `import()`
        for (const [, what, from] of code.matchAll(
          /^(?:import|export)\s+(?!type\b)([^;'"]*?\bfrom\s+)?'(\.[^']+)'/gm,
        )) {
          const names = what
            ?.match(/\{([^}]*)\}/)?.[1]
            .split(',')
            .map((n) => n.trim());
          if (names?.filter(Boolean).every((n) => n.startsWith('type ')) && names.some(Boolean)) continue;
          const base = join(dirname(file), from.replace(/\.js$/, ''));
          const next = [`${base}.ts`, `${base}.tsx`].find((f) => existsSync(f));
          expect(next, `${from} of ${file}`).toBeDefined();
          visit(next!);
        }
      };
      visit(join(src, entry));
      return [...seen].map((f) => relative(src, f).split(sep).join('/'));
    };
    // it finds them where they are
    expect(loads('host.ts')).toEqual(expect.arrayContaining(['views.tsx', 'spec.ts', 'views/scene/scene-view.tsx']));
    const files = loads('ui.tsx');
    expect(files).toContain('places.ts');
    expect(files).toContain('panels/export.ts');
    for (const not of ['views.tsx', 'spec.ts', 'spec-check.ts', 'viewer.tsx', 'stage.tsx', 'panels/viewer-panels.ts'])
      expect(files).not.toContain(not);
    expect(
      files.filter(
        (f) =>
          /views\/(scene|home|settings|export\/export-panel|selection\/selection-view)/.test(f) &&
          // a part with no view: a page's Scene has it too
          f !== 'views/scene/scene-unit-cell.ts',
      ),
    ).toEqual([]);
  });
});
