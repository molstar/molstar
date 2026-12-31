// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';
import { MinimalStructPluginSpec } from '@molstar/struct-plugin';
import { fixtureAssets, manualClock } from '@molstar/struct-plugin/testing';
import { describe, expect, it } from 'vitest';
import { createStructCanvas } from '../canvas.js';
import { CanvasOptionsShape } from '../canvas-shapes.js';
import { createStructViewerHost } from '../host.js';
import { HostParamNames, queryParams, readHostParams } from '../host-params.js';
import {
  ElementOptionsShape,
  ElementSpecShape,
  InitShape,
  LoadsShape,
  OptionShapes,
  ShowShape,
  ViewerOptionsShape,
} from '../host-shapes.js';
import { createStructViewer, DefaultParts, type StructViewerSpec } from '../index.js';
import { PartShapes, type Place, pieceShape } from '../part-shapes.js';
import { PiecePlaces, type StructPieceId } from '../pieces.js';
import { problemOf, type Shape } from '../shape.js';
import { wholeSpec } from '../spec-check.js';
import { SpecShape } from '../spec-shapes.js';
import { resolvePlaces } from '../testing.js';
import { PanelChangeShape } from '../values.js';
import { viewerChunks } from './fixture.js';

// What an app passes, swept (viewer › Composition, What an app passes): every field of every shape given a wrong name
// and a wrong value, by the call that takes it; each is said, by its name.

interface Mistake {
  /** The field, by its path. */
  readonly at: string;
  readonly given: any;
}

const Wrong: Readonly<Record<string, readonly unknown[]>> = {
  boolean: ['yes', 1],
  string: [7],
  function: [7],
  object: [7, []],
  number: ['7', Number.NaN],
  choice: ['nope', 7],
  list: [7, 'x'],
  map: [7],
  fields: [7, null],
  by: [7],
  either: [true],
  own: [7],
  idle: [1],
};
/** Every mistake a shape can be given: a name near each it has, a value none of its. */
function mistakes(shape: Shape<any>, at = '', wrap: (v: unknown) => unknown = (v) => v): Mistake[] {
  const s = shape as any;
  const out: Mistake[] = [];
  const name = (k: string) => (at ? `${at}.${k}` : k);
  if (at) for (const v of Wrong[s.is] ?? []) out.push({ at, given: wrap(v) });
  if (s.is === 'number' && s.min > Number.NEGATIVE_INFINITY) out.push({ at, given: wrap(s.min - 1) });
  if (s.is === 'number' && s.whole) out.push({ at, given: wrap(s.min + 0.5) });
  if (s.is === 'fields')
    for (const [k, of] of Object.entries<Shape<any>>(s.fields)) {
      out.push({ at: name(`${k}zz`), given: wrap({ [`${k}zz`]: 1 }) });
      out.push(...mistakes(of, name(k), (v) => wrap({ [k]: v })));
    }
  // the first that is missing is said
  if (s.is === 'fields' && at && s.need.length) out.push({ at: name(s.need[0]), given: wrap({}) });
  if (s.is === 'list') out.push(...mistakes(s.of, name('0'), (v) => wrap([v])));
  if (s.is === 'list' && s.min) out.push({ at, given: wrap([]) });
  if (s.is === 'map') out.push(...mistakes(s.of, name('some'), (v) => wrap({ some: v })));
  if (s.is === 'either')
    for (const o of s.of) if (o.is === 'fields') out.push(...mistakes(o, at, wrap).filter((m) => m.at !== at));
  if (s.is === 'by') {
    out.push({ at: name(s.key), given: wrap({ [s.key]: 'nope' }) }, { at: name(s.key), given: wrap({}) });
    for (const [word, of] of Object.entries<Shape<any>>(s.of))
      out.push(...mistakes(of, at, (v) => wrap({ [s.key]: word, ...(v as object) })).filter((m) => m.at !== at));
  }
  return out;
}

/** What a call says of each mistake that does not name the field: none is right. */
async function silent(list: readonly Mistake[], call: (given: any) => unknown): Promise<string[]> {
  const out: string[] = [];
  for (const { at, given } of list) {
    let said = 'accepted';
    try {
      await call(given);
    } catch (e) {
      said = `${(e as { code?: string }).code}: ${(e as Error).message}`;
    }
    // the least the message says: a code of ours, and the field
    const field = at
      .replace(/\.\d+$/, '')
      .split('.')
      .pop()!;
    if (!said.startsWith('struct.viewer.') || !said.includes(field))
      out.push(`${at} = ${JSON.stringify(given)}: ${said}`);
  }
  expect(list.length).toBeGreaterThan(0);
  return out;
}

const view = { mount: () => () => {} };
const resolve = (spec: object) => resolvePlaces(wholeSpec(spec as StructViewerSpec));

it('the viewer’s spec', async () => {
  expect(await silent(mistakes(SpecShape), resolve)).toEqual([]);
  expect(() => resolve({})).not.toThrow();
});

describe('a part', () => {
  const fieldsOf = (place: Place) => mistakes({ is: 'fields', fields: PartShapes[place], need: [], idle: [] } as never);

  it.each(Object.keys(PartShapes) as Place[])('added to %s', async (place) => {
    const press = /menu$|^canvas-toolbar$|^rail-item$/.test(place) ? { run() {} } : { view };
    const more =
      place === 'stage-top' ? { shown: () => true } : place === 'editor' ? { key: { type: 'x' }, editor() {} } : {};
    const whole = { id: 'm', place, ...(place === 'editor' ? {} : { label: 'Mine', ...press }), ...more };
    expect(() => resolve({ add: [whole] })).not.toThrow();
    expect(await silent(fieldsOf(place), (o) => resolve({ add: [{ ...whole, ...o }] }))).toEqual([]);
  });

  it('of the viewer’s, by an override', async () => {
    const seen = new Set<string>();
    for (const p of DefaultParts()) {
      if (seen.has(p.place)) continue;
      seen.add(p.place);
      expect(await silent(fieldsOf(p.place), (o) => resolve({ overrides: { [p.id]: o } })), p.id).toEqual([]);
    }
  });

  it('a piece, by an override', async () => {
    const seen = new Set<Shape<any>>();
    for (const [id, place] of Object.entries(PiecePlaces)) {
      const shape = pieceShape(id as StructPieceId, place);
      if (seen.has(shape)) continue;
      seen.add(shape);
      expect(await silent(mistakes(shape), (o) => resolve({ overrides: { [id]: o } })), id).toEqual([]);
    }
    expect(seen.size).toBe(5);
  });
});

describe('a host', () => {
  const el = () => document.body.appendChild(document.createElement('div'));

  it('its init, options and loads; the viewer’s own options; the canvas alone’s', async () => {
    expect(await silent(mistakes(InitShape), (init) => createStructViewerHost(el(), init))).toEqual([]);
    expect(
      await silent(mistakes(ViewerOptionsShape), (o) => createStructViewer({} as StructPlugin, el(), {}, o)),
    ).toEqual([]);
    expect(await silent(mistakes(CanvasOptionsShape), (o) => createStructCanvas(el(), o))).toEqual([]);
  });

  it('its methods', async () => {
    await viewerChunks();
    const host = await createStructViewerHost(el(), {
      pluginSpec: MinimalStructPluginSpec(),
      ports: { assets: fixtureAssets(), clock: manualClock() },
      canvasHost: null,
    });
    expect(await silent(mistakes(PanelChangeShape), (c) => host.setPanel(c))).toEqual([]);
    expect(await silent(mistakes(ShowShape), (o) => host.show('scene', o))).toEqual([]);
    const loads = mistakes(LoadsShape).filter((m) => Array.isArray(m.given));
    expect(await silent(loads, (l) => host.load(...l))).toEqual([]);
    await expect(host.loadAs('nope' as never)).rejects.toThrow('not one of url, host');
    await expect(host.setTheme('drak' as never)).rejects.toThrow("did you mean 'dark'?");
    await host.dispose();
    for (const call of [host.load(), host.setPanel({ panel: 'full' }), host.show('scene'), host.setTheme('dark')])
      await expect(call).rejects.toThrow('disposed');
  });

  it('an attribute, a parameter of the URL: each of its option’s words and range', () => {
    const free =
      /^(snapshot-(id|url)|structure-url(-format|-is-binary)?|mvs-(url|data)|pdb(-ihm|-dev)?|emdb|afdb|model-archive|url(-format|-is-binary)?|assembly|view)$/;
    const said = (name: string, value: string) => readHostParams(queryParams(`?${name}=${value}`)).problems.join();
    // the button is always there: v5's name is read and does nothing
    for (const name of HostParamNames)
      if (!free.test(name) && name !== 'show-toggle-fullscreen')
        expect(said(name, 'nope'), name).toMatch(new RegExp(`^${name}: 'nope' is`));
    expect(said('pixel-scale', '9')).toBe("pixel-scale: '9' is not a number from 0.1 to 2");
    for (const word of (OptionShapes.transparency as unknown as { words: string[] }).words)
      expect(said('transparency', word)).toBe('');
  });
});

describe('the shapes themselves: the sweep makes its mistakes from them, so what one lets through is said here', () => {
  /** Every field of a shape that takes anything, by its path. */
  const open = (shape: Shape<any>, at = ''): string[] => {
    const s = shape as any;
    const under = (k: string) => (at ? `${at}.${k}` : k);
    if (s.is === 'any') return [at];
    if (s.is === 'fields') return Object.entries<Shape<any>>(s.fields).flatMap(([k, of]) => open(of, under(k)));
    if (s.is === 'list' || s.is === 'map') return open(s.of, under('*'));
    if (s.is === 'either') return s.of.flatMap((o: Shape<any>) => open(o, at));
    if (s.is === 'by') return Object.entries<Shape<any>>(s.of).flatMap(([k, of]) => open(of, under(k)));
    return [];
  };
  const parts = Object.fromEntries(
    Object.entries(PartShapes).map(([place, fields]) => [place, { is: 'fields', fields, need: [], idle: [] }]),
  );
  const pieces = Object.fromEntries(
    Object.entries(PiecePlaces).map(([id, place]) => [id, pieceShape(id as StructPieceId, place)]),
  );
  const all = {
    spec: SpecShape,
    init: InitShape,
    viewer: ViewerOptionsShape,
    canvas: CanvasOptionsShape,
    panel: PanelChangeShape,
    show: ShowShape,
    elementSpec: ElementSpecShape,
    element: ElementOptionsShape,
  };

  it('take anything in these fields only, each checked elsewhere or its command’s', () => {
    expect(Object.entries(all).flatMap(([name, s]) => open(s, name))).toEqual([
      // by the part or the piece it names
      'spec.overrides.*',
      // on its element
      'canvas.background',
      // (by `checkTooltip`)
      'canvas.tooltip',
    ]);
    // a command's own arguments
    expect(Object.entries(parts).flatMap(([place, s]) => open(s as never, place))).toEqual([
      'canvas-toolbar.values.*',
      'rail-item.values.*',
    ]);
    expect(Object.entries(pieces).flatMap(([id, s]) => open(s, id))).toEqual([]);
  });

  it('refuse, by hand, what is out of each range and no word of each list', () => {
    const by = (shape: unknown, bad: Record<string, readonly unknown[]>) =>
      Object.entries(bad).flatMap(([path, values]) =>
        values.flatMap((v) => {
          const given = path.split('.').reduceRight<unknown>((x, k) => (k === '0' ? [x] : { [k]: x }), v);
          const p = problemOf(shape as Shape<any>, given);
          return p?.at === path ? [] : [`${path} = ${JSON.stringify(v)}: ${JSON.stringify(p)}`];
        }),
      );
    const spec = {
      'layout.mode': ['wide'],
      'layout.compactBelowPx': [-1],
      'layout.cornerRowBelowPx': [-1],
      theme: ['drak'],
      background: [-1, 1.5, 0x1000000, true],
      'playback.place': ['nope'],
      'menu.groupMin': [-1, 0.5],
      'menu.placement': ['center'],
      'selection.summary.namedStructures': [-1, 0.5],
      'selection.superposeReference': ['last'],
      restoreMs: [-1],
      'markdown.maxImageHeight': [0],
      'legends.max': [-3, 0.5],
      hoverLabel: ['left'],
      'export.frame.maxWaitMs': [-1],
      'busy.showAfterMs': [-1],
      'overlay.maxPerCorner': [-1, 0.5],
      'stagePane.open': ['nope'],
      'stagePane.floating.width': [0],
      'stagePane.floating.height': [0],
      'stagePane.floating.inset': [-1],
      splash: ['yes'],
      autofocus: [1],
      badge: [1],
      'tabs.0': [1],
      'canvas.effects': [['nope'], {}],
      'extensions.0': [{}, { id: 'x' }],
    };
    expect(by(SpecShape, spec)).toEqual([]);
    const options = {
      panel: ['open'],
      panelWidth: [179, 1201],
      controls: ['full'],
      theme: ['drak'],
      pdbProvider: ['nope'],
      emdbProvider: ['pdbj'],
      volumeStreamingServer: [1],
      pixelScale: [0.09, 2.1],
      pickScale: [0.09, 1.1],
      pickPadding: [-1, 11],
      transparency: ['nope'],
      resolutionMode: ['nope'],
      graphicsBackend: ['nope'],
      powerPreference: ['nope'],
    };
    const inInit = Object.fromEntries(Object.entries(options).map(([k, v]) => [`options.${k}`, v]));
    expect(by(InitShape, inInit)).toEqual([]);
    expect(by(PanelChangeShape, { panel: ['open'], width: [179, 1201] })).toEqual([]);
    const part = (place: Place, bad: Record<string, readonly unknown[]>) => by(parts[place], bad);
    expect([
      ...part('rail-tab', { dock: ['left'], when: ['yes'], view: [{}] }),
      ...part('canvas-toolbar', { where: ['left'] }),
      ...part('canvas-overlay', { corner: ['left'] }),
      ...part('stage-top', { heightPx: [0], maxShare: [-0.1, 1.1], endInset: [-1] }),
      ...part('node-menu', { kinds: [[]], 'kinds.0': ['nope'] }),
      ...part('editor', { key: [{}, 1] }),
      ...by(pieceShape('core.node.focus', 'action'), { common: [true] }),
      ...by(pieceShape('core.inspector.form', 'inspector-form'), { kinds: [[]] }),
    ]).toEqual([]);
    const load = (o: object) => problemOf(LoadsShape, [o])?.at;
    expect(load({ kind: 'nope' })).toBe('0.kind');
    expect(load({ kind: 'url', url: 'x', hierarchy: 'nope' })).toBe('0.hierarchy');
    expect(load({ kind: 'mvs', url: 'x', format: 'nope' })).toBe('0.format');
    expect(load({ kind: 'mvs-data', data: 1 })).toBe('0.data');
    expect(load({ kind: 'emdb', id: 'x', detail: -1 })).toBe('0.detail');
    expect(load({ kind: 'entry', source: 'pdb', ids: [] })).toBe('0.ids');
  });
});

describe('what is right', () => {
  it('`undefined` is left out, a name there is none of too', () => {
    expect(() =>
      resolve({ extra: undefined, overrides: { 'core.tab.home': { label: undefined, lable: undefined } } }),
    ).not.toThrow();
    const { places } = { places: resolve({ overrides: { 'core.tab.home': { label: undefined } } }) };
    expect(places.tabs.find((t) => t.id === 'core.tab.home')!.label).toBe('Home');
    const layout = wholeSpec({ layout: { mode: undefined, start: 'scene' } } as never).layout!;
    expect(layout).toEqual({ ...wholeSpec({}).layout, start: 'scene' });
  });

  it('an instance of a class is read by the names there are: its private fields, its getters, its methods its own', () => {
    class Tab {
      private readonly kept = 'mine';
      readonly place = 'rail-tab';
      get id() {
        return 'mine';
      }
      get label() {
        return 'Mine';
      }
      readonly view = view;
      heading() {
        return this.kept;
      }
    }
    class Layout {
      readonly mode = 'desktop';
    }
    const { tabs } = resolve({
      add: [new Tab()],
      overrides: {
        'core.tab.home': new (class {
          label = 'Start';
          #a = 1;
        })(),
      },
    });
    const mine = tabs.find((t) => t.id === 'mine') as unknown as { label: string; heading(): string };
    expect([mine.label, mine.heading()]).toEqual(['Mine', 'mine']);
    expect(tabs.find((t) => t.id === 'core.tab.home')!.label).toBe('Start');
    expect(wholeSpec({ layout: new Layout() } as never).layout).toEqual({ ...wholeSpec({}).layout, mode: 'desktop' });
    // one that holds names of the page's cannot be read by ours
    expect(() => resolve({ overrides: new Map() })).toThrow('an instance of a class is not a plain object');
  });

  it('embedded with controls: auto, which says nothing', () => {
    expect(problemOf(InitShape, { options: { embedded: true, controls: 'auto' } })).toBeUndefined();
  });
});

describe('a field that does nothing beside another', () => {
  const why = (call: () => unknown) => {
    try {
      call();
    } catch (e) {
      return (e as Error).message;
    }
    return undefined;
  };
  const measure = (o: object) => why(() => resolve({ overrides: { 'core.toolbar.camera': o } }));

  it('is refused, with why; what an override takes away with a press is not', () => {
    const run = () => {};
    expect(measure({ on: () => true })).toContain("'on': does nothing beside 'command'");
    expect(measure({ keys: () => 'x' })).toContain("'keys': does nothing beside 'command'");
    expect(measure({ run, command: 'camera.reset' })).toContain("'command': does nothing beside 'run'");
    expect(measure({ run, values: {} })).toContain("'values': does nothing without 'command'");
    expect(measure({ run, on: () => true, keys: () => 'x' })).toBeUndefined();
    expect(measure({ values: {} })).toBeUndefined();
    expect(measure({ pane: 'core.tab.scene' })).toContain('is a rail-tab');
    expect(measure({ pane: 'nope' })).toContain("'nope', which no place contributes");
    const kinds = why(() => resolve({ overrides: { 'core.canvas.reset-camera': { common: 1 } } }));
    expect(kinds).toContain("'common': does nothing here");
  });

  it('of the host’s: controls with embedded, loadsLater with loads', async () => {
    const make = (init: object) => createStructViewerHost(document.body, init as never);
    await expect(make({ options: { embedded: true, controls: 'compact' } })).rejects.toThrow("beside 'embedded'");
    const loads = [{ kind: 'url', url: 'x' }];
    await expect(make({ loads, loadsLater: true })).rejects.toThrow("beside 'loads'");
  });
});
