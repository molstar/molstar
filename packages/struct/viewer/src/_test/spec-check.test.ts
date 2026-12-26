// @vitest-environment jsdom
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import {
  type AddedPart,
  createStructViewer,
  DefaultParts,
  type PlaceContribution,
  type StructViewerSpec,
} from '../index.js';
import { resolvePlaces } from '../testing.js';
import { BuiltInPlaces } from './api-types.js';
import { nearest } from '@molstar/core/util/nearest';
import { wholeSpec } from '../spec-check.js';
import { testStructPlugin } from '@molstar/struct-plugin/testing';

// A host's spec (viewer › Composition): typed by the parts' ids, made whole, refused by name.

const view = { mount: () => () => {} };
const tab = (id: string, o: object = {}): AddedPart => ({
  place: 'rail-tab',
  id,
  label: 'Mine',
  icon: 'box',
  view,
  ...o,
});
const resolve = (spec: StructViewerSpec) => resolvePlaces(wholeSpec(spec));
const tabs = (spec: StructViewerSpec) => resolve(spec).tabs.map((t) => t.id);
const refused = (spec: object) => {
  try {
    resolve(spec as StructViewerSpec);
  } catch (e) {
    return `${(e as { code: string }).code}: ${(e as Error).message}`;
  }
  return undefined;
};

it('StructParts names every built-in part under its own place (`api-types.ts`)', () => {
  expect(Object.fromEntries(DefaultParts().map((p) => [p.id, p.place]))).toEqual(BuiltInPlaces);
});

describe('a spec with fields left out', () => {
  it('takes the default’s: the places, the order lists, a group’s own fields', () => {
    expect(tabs({ overrides: { 'core.tab.export': null } })).toEqual(tabs({}).filter((id) => id !== 'core.tab.export'));
    expect(tabs({})[0]).toBe('core.tab.home');
    expect(wholeSpec({ layout: { mode: 'compact' } }).layout).toEqual({
      mode: 'compact',
      compactBelowPx: 720,
      cornerRowBelowPx: 560,
    });
    // a host's own places: its own order, no default list naming what it lacks
    expect(tabs({ places: [tab('my.tab') as PlaceContribution] })).toEqual(['my.tab']);
  });

  it('a viewer is made of one', async () => {
    const plugin = await testStructPlugin();
    const viewer = await createStructViewer(plugin, document.body, { overrides: { 'core.tab.export': null } });
    expect(viewer.places.tabs.map((t) => t.id)).not.toContain('core.tab.export');
    expect(viewer.places.tabs.map((t) => t.id)).toContain('core.tab.scene');
    await viewer.dispose();
    await plugin.dispose();
  });
});

describe('add', () => {
  it('puts a part where it says: after, before, else the rest; one after another', () => {
    const at = (spec: StructViewerSpec, id: string) => tabs(spec)[tabs(spec).indexOf(id) - 1];
    expect(at({ add: [tab('my.tab', { after: 'core.tab.scene' })] }, 'my.tab')).toBe('core.tab.scene');
    expect(at({ add: [tab('my.tab', { before: 'core.tab.scene' })] }, 'core.tab.scene')).toBe('my.tab');
    expect(at({ add: [tab('my.tab')] }, 'my.tab')).toBe('core.tab.export');
    expect(at({ tabs: ['core.tab.home'], add: [tab('my.tab')] }, 'my.tab')).toBe('core.tab.home');
    // next to one that is left out: where it was
    const gone = { overrides: { 'core.tab.scene': null }, add: [tab('my.tab', { after: 'core.tab.scene' })] } as const;
    expect(at(gone, 'my.tab')).toBe('core.tab.home');
    const two = { add: [tab('probe.tab.one', { after: 'core.tab.home' }), tab('b', { after: 'probe.tab.one' })] };
    expect(tabs(two).slice(0, 3)).toEqual(['core.tab.home', 'probe.tab.one', 'b']);
  });

  it('several next to one keep their order; one may name a later one, or an extension’s', () => {
    const x = { id: 'x', places: [tab('x.a'), tab('x.b')] };
    const at = (add: AddedPart[], extensions = [x] as never) => {
      const ids = tabs({ add, extensions });
      return ids.slice(ids.indexOf('core.tab.export') + 1, ids.indexOf('core.tab.history'));
    };
    expect(at([tab('mine', { after: 'x.a' })])).toEqual(['x.a', 'mine', 'x.b']);
    expect(at([tab('mine', { before: 'x.a' }), tab('b', { after: 'x.b' })])).toEqual(['mine', 'x.a', 'x.b', 'b']);
    const home = { after: 'core.tab.home' };
    expect(tabs({ add: [tab('a', home), tab('b', home), tab('c', { before: 'core.tab.home' })] }).slice(0, 4)).toEqual([
      'c',
      'core.tab.home',
      'a',
      'b',
    ]);
    expect(tabs({ add: [tab('b', { after: 'a' }), tab('a', home)] }).slice(0, 3)).toEqual(['core.tab.home', 'a', 'b']);
    expect(refused({ add: [tab('a', { after: 'b' }), tab('b', { after: 'a' })] })).toContain("'a'");
    // a section's own order is its neighbor's, where it says none
    const section = (id: string, o: object): AddedPart => ({ place: 'export-section', id, label: 'S', view, ...o });
    const s = resolve({ add: [section('s.b', { after: 's.a' }), section('s.a', { order: 7 })] }).sections;
    expect(s.map((p) => [p.id, p.order])).toEqual([
      ['s.a', 7],
      ['s.b', 7],
    ]);
  });

  it('next to a retired part whose heir is of another place: next to none, never refused', () => {
    const card = { ...tab('my.card', { after: 'core.tab.state-tree' }), place: 'card' };
    expect(refused({ add: [card] })).toBeUndefined();
    expect(resolve({ add: [card] } as never).cards.map((c) => c.id)).toContain('my.card');
  });

  it('is refused next to a part of another place, of none, or of two', () => {
    expect(refused({ add: [tab('m', { after: 'core.toolbar.camera' })] })).toContain("'m' is a rail-tab");
    expect(refused({ add: [tab('m', { after: 'core.tab.scnee' })] })).toContain("did you mean 'core.tab.scene'?");
    expect(refused({ add: [tab('m', { after: 'core.tab.home', before: 'core.tab.help' })] })).toContain('name one');
  });

  it('is refused with an id there is, wherever it goes: next to itself, before a later one, twice', () => {
    const taken = 'struct.compose.duplicate-id';
    expect(refused({ add: [tab('core.tab.scene', { after: 'core.tab.scene' })] })).toContain(taken);
    expect(refused({ add: [tab('core.tab.scene', { before: 'core.tab.help' })] })).toContain(taken);
    expect(refused({ add: [tab('m', { after: 'core.tab.home' }), tab('m')] })).toContain(taken);
    expect(refused({ add: [tab('m', { after: 'm' })] })).toMatch(/^struct\.viewer\./);
  });
});

describe('refused by name', () => {
  it('an unknown id, with the nearest one', () => {
    expect(refused({ overrides: { 'core.tab.exprot': null } })).toBe(
      "struct.viewer.unknown-override: The override 'core.tab.exprot' names no part; did you mean 'core.tab.export'?",
    );
    expect(refused({ tabs: ['core.tab.hlep'] })).toContain("did you mean 'core.tab.help'?");
    expect(refused({ overrides: { zzz: null } })).not.toContain('did you mean');
    expect(nearest('lable', ['view', 'label'])).toBe('label');
  });

  it('a field no part of that place has', () => {
    expect(refused({ overrides: { 'core.tab.scene': { lable: 'x' } } })).toBe(
      "struct.viewer.unknown-field: The override 'core.tab.scene' has no field 'lable'; did you mean 'label'?",
    );
    expect(refused({ add: [tab('m', { group: 'x' })] })).toContain("The part 'm' has no field 'group'");
  });

  it('a field the spec, or a group of it, has not; a group that is none; a value that is none', () => {
    const at = 'struct.viewer.unknown-field: ';
    expect(refused({ overides: {} })).toBe(`${at}The viewer's spec has no field 'overides'; did you mean 'overrides'?`);
    expect(refused({ layout: { mod: 'compact' } })).toBe(
      `${at}The viewer's spec has no field 'layout.mod'; did you mean 'layout.mode'?`,
    );
    expect(refused({ stagePane: { floating: { widht: 1 } } })).toContain("did you mean 'stagePane.floating.width'?");
    expect(refused({ layout: null })).toContain("'layout'");
    expect(refused({ layout: { mode: 'compct' } })).toContain(
      "'compct' is not one of auto, desktop, compact, embedded",
    );
    expect(refused({ theme: 'drak' })).toContain("did you mean 'dark'?");
  });

  it('a kind of row or node there is none of; a form for some kinds with no form', () => {
    const row = { place: 'node-menu', id: 'm', label: 'Mine', run() {} };
    expect(refused({ add: [{ ...row, kinds: ['componnet'] }] })).toContain("did you mean 'component'?");
    expect(refused({ add: [{ ...row, kinds: ['component', 'group:other', 'ext:mine'] }] })).toBeUndefined();
    const form = (o: object) => refused({ overrides: { 'core.inspector.form': o } });
    expect(form({ view, kinds: ['representaton'] })).toContain("did you mean 'representation'?");
    expect(form({ kinds: ['component'] })).toContain("'kinds': does nothing without 'view'");
    expect(form({ view, kinds: ['component'] })).toBeUndefined();
  });

  it('a part with no label, view, place or press; a patch that takes one away', () => {
    const bad = 'struct.viewer.invalid-part: ';
    expect(refused({ add: [tab('m', { label: undefined })] })).toBe(`${bad}The part 'm' has no label`);
    expect(refused({ add: [tab('m', { view: undefined })] })).toBe(`${bad}The part 'm' has no view`);
    expect(refused({ add: [tab('m', { view: () => null })] })).toContain("'mount'");
    expect(refused({ add: [tab('m', { place: 'rail-tba' })] })).toContain("did you mean 'rail-tab'?");
    // `undefined` is left out: nothing is taken away
    expect(refused({ overrides: { 'core.tab.scene': { view: undefined } } })).toBeUndefined();
    expect(refused({ overrides: { 'core.tab.scene': { view: null } } })).toContain("has no 'mount'");
    const button = { place: 'canvas-toolbar', id: 'm', label: 'Mine', icon: 'box', group: 'view' };
    expect(refused({ add: [button] })).toBe(`${bad}The part 'm' has no command or run or menu or pane`);
    expect(refused({ extensions: [{ id: 'x', places: [{ ...tab('m'), label: '' }] }] })).toContain('has no label');
  });
});
