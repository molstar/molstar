/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `headers` behavior (_spec/behaviors.md "Behaviors", Headers) in Node: each built-in through its slot, its menu item
// and its command alike (one patch, one undo); a host's entry added and removed with its undo, a conflict refused
// whole; a disabled entry says why; the menu's data; the secondary click under each `contextClick` and the menu key
// once per ask (EC-156); the cursor onto a header and back, and off a hidden track; the geometry published on change
// only (a hover publishes nothing); the parts' items the menu's; the export alike under both renderings.

import type { SelectField } from '@molstar/ui/commands/fields';
import type { Node } from '@molstar/core/repr/tree';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { SeqCoreConfig } from '@molstar/seq-core/context';
import { createSeqSpec } from '@molstar/seq-core/lang';
import { recordDrawLists } from '@molstar/seq-core/render';
import { actionsShown } from '@molstar/seq-core/render/headers-draw';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import type { HeadersBehavior } from '../behaviors/headers.js';
import { HeadersProvider } from '../behaviors/headers.js';
import { DefaultSeqViewerSpec } from '../default-spec.js';
import {
  type HeaderEntry,
  type HeaderMenuItem,
  type HeadersParams,
  headerMenu,
  headerParts,
} from '../header-entries.js';
import { type UiHistory, uiHistory } from '../ui-history.js';
import { createSeqViewer, type SeqViewer } from '../viewer.js';
import { type Frames, installFrames } from './frames.js';

const Section = '/views/main/protein';
const Letters = `${Section}/letters`;
const Domains = `${Section}/domains`;
const More = `${Section}/more`;

/** A protein with three tracks: letters, domains (two layers, colored by id) and more letters. */
function spec(edit?: (b: ReturnType<typeof createSeqSpec>) => void): Node {
  const b = createSeqSpec({ title: 'headers' });
  const p = b.data.sequence('p', { alphabet: 'protein', letters: 'MEEPQSDPSVEPPLSQETFSDLWKLLPENN' });
  const d = b.data.ranges('domains', {
    target: p,
    rows: { start: new Int32Array([0, 15]), end: new Int32Array([10, 25]), id: ['A', 'B'] },
  });
  b.views.view('main', (v) => {
    const s = v.section('protein', { of: p });
    s.track('letters', { label: 'Letters' }).layer('l', { type: 'letters' });
    const t = s.track('domains', { label: 'Domains' });
    t.layer('d', { type: 'ranges', data: d });
    t.layer('e', { type: 'ranges', data: d });
    s.track('more', { label: 'More' }).layer('l', { type: 'letters' });
  });
  edit?.(b);
  return b.build();
}

let frames: Frames;
const viewers: SeqViewer[] = [];
beforeEach(() => {
  frames = installFrames();
});
afterEach(() => {
  for (const v of viewers.splice(0)) v.retire();
  frames.restore();
});

async function make(
  params?: HeadersParams,
  root = spec(),
  host?: { behaviors: readonly unknown[]; entries: readonly unknown[] },
): Promise<SeqViewer> {
  const base = DefaultSeqViewerSpec();
  const v = createSeqViewer({
    ...base,
    ui: undefined,
    registry: [...(base.registry ?? []), ...((host?.entries ?? []) as NonNullable<typeof base.registry>)],
    history: uiHistory(),
    // a label column of 140 px: two slots and the "⋯"
    config: [[SeqCoreConfig.render, { labelWidth: 140 }]],
    behaviors: [
      ...base.behaviors.map((b) => (b.provider === HeadersProvider ? { provider: HeadersProvider, params } : b)),
      ...((host?.behaviors ?? []) as typeof base.behaviors),
    ],
  });
  viewers.push(v);
  await v.load(root);
  v.resize(600);
  // the headers' late parts (a lazy chunk): `settle` waits for them
  await v.settle();
  frames.flush();
  return v;
}

const headers = (v: SeqViewer) => v.behaviors.get('headers') as HeadersBehavior;
const stack = (v: SeqViewer) => (v.spec.history as UiHistory).stack;
const geo = (v: SeqViewer, track: string | undefined) =>
  v.headers!.value.find((g) => g.target.track === track && (track !== undefined || g.target.section === Section))!;
const mid = (b: { x: number; y: number; width: number; height: number }) => [b.x + b.width / 2, b.y + b.height / 2];
/** The pointer onto a track's label (its actions show), then onto a part of it, and a click there. */
function clickPart(v: SeqViewer, track: string | undefined, name: string, kind: 'slots' | 'states' = 'slots') {
  const g = geo(v, track);
  v.input.move(g.label.x + 2, g.label.y + g.label.height / 2);
  frames.flush();
  const box = geo(v, track)[kind].find((s) => s.name === name)!.box;
  const [x, y] = mid(box);
  v.input.move(x, y);
  frames.flush();
  return v.input.click(x, y);
}
const items = (v: SeqViewer, track?: string): HeaderMenuItem[] =>
  headerMenu(v, { section: Section, ...(track ? { track } : {}) })!.groups.flat();
const item = (v: SeqViewer, track: string | undefined, name: string) => items(v, track).find((i) => i.name === name)!;
const tracks = (v: SeqViewer) => v.view.resolved.value!.sections[0].tracks.map((t) => t.address);
/** A run's patch landed (the history runs it in turn) and its frame drawn. */
const settled = async (r: unknown) => {
  await r;
  await new Promise((done) => setTimeout(done, 0));
  frames.flush();
};

describe('a host command’s choices as a submenu', () => {
  const host = (scheme: object) => {
    const command = {
      id: 'host.scheme',
      title: 'Scheme',
      category: 'Host',
      params: () => ({ scheme }),
      run: () => ({}),
    };
    const entry = { name: 'host:scheme', on: 'track', label: 'Scheme', command: 'host.scheme' } satisfies HeaderEntry;
    return {
      behaviors: [{ provider: { name: 'host', create: () => ({ commands: [command] }) }, params: undefined }],
      entries: [{ kind: 'header-action', entry }],
    };
  };

  it('are its one select’s options; of a definition that is no field, none, and the error is said once', async () => {
    const said = vi.spyOn(console, 'error').mockImplementation(() => {});
    const options = [{ value: 'a', label: 'A' }];
    const plain = await make(undefined, spec(), host({ kind: 'select', defaultValue: 'a', options }));
    expect(item(plain, Letters, 'host:scheme').items!.map((s) => s.label)).toEqual(['A']);
    expect(said).not.toHaveBeenCalled();
    const own = await make(undefined, spec(), host(PD.Select('a', [['a', 'A']])));
    expect(item(own, Letters, 'host:scheme').items).toBeUndefined();
    expect(item(own, Letters, 'host:scheme').label).toBe('Scheme');
    expect(said.mock.calls.map((c) => String(c[0]))).toEqual([
      expect.stringMatching(/^Command "host\.scheme": "scheme" is not a field/),
    ]);
  });
});

describe('the built-in entries: a slot, a menu item and the command alike', () => {
  it('seq:hide: the slot, the menu item and track.hide each one patch, one undo', async () => {
    const v = await make();
    const root = v.spec.revision.value;
    const ways: (() => unknown)[] = [
      () => clickPart(v, Domains, 'seq:hide'),
      () => headers(v).runItem(item(v, Domains, 'seq:hide')),
      () => v.execute('track.hide', { address: Domains }),
    ];
    let hidden: string | undefined;
    for (const way of ways) {
      const steps = stack(v).steps.value.length;
      await settled(way());
      expect(tracks(v)).toEqual([Letters, More]);
      expect(stack(v).steps.value.length).toBe(steps + 1);
      hidden ??= v.spec.revision.value;
      expect(v.spec.revision.value).toBe(hidden);
      await settled(stack(v).undo());
      expect(v.spec.revision.value).toBe(root);
    }
  });

  it('seq:color: one place, the menu (no slot); its submenu is the schemes, a scheme item runs layer.channel (one patch), previewed while hovered', async () => {
    const v = await make();
    expect(item(v, Letters, 'seq:color').slot).toBeFalsy();
    expect(geo(v, Letters).slots.map((s) => s.name)).not.toContain('seq:color');
    const schemes = item(v, Letters, 'seq:color').items!;
    expect(schemes.length).toBeGreaterThan(1);
    expect(schemes.every((s) => s.command === 'layer.channel')).toBe(true);
    // hovered: previewed, no step; closed without a choice: nothing
    expect(headers(v).preview(schemes[1])).toBe(true);
    expect(v.spec.preview.value).toBeDefined();
    headers(v).cancelPreview();
    expect(v.spec.preview.value).toBeUndefined();
    const steps = stack(v).steps.value.length;
    await settled(headers(v).runItem(schemes[1]));
    expect(stack(v).steps.value.length).toBe(steps + 1);
    const color = v.spec.root.value.children!.find((c) => c.kind === 'views')!.children![0].children![0].children![0]
      .children![0].params?.color as { params: { name: string } };
    expect(color.params.name).toBe(schemes[1].args!.scheme);
    // the full menu's "Color ▸" holds the same items, the scheme now checked
    const sub = item(v, Letters, 'seq:color').items!;
    expect(sub.map((s) => s.label)).toEqual(schemes.map((s) => s.label));
    expect(sub[1].checked).toBe(true);
  });

  it('seq:color: the submenu is the command’s choices: `layer.channel`’s one select param, read alike by a palette or an agent', async () => {
    const v = await make();
    const channel = v.commands.find((c) => c.id === 'layer.channel')!;
    const ctx = item(v, Letters, 'seq:color').args!;
    const params = channel.params!(ctx as never, {});
    expect(Object.keys(params)).toEqual(['scheme']);
    const scheme = params.scheme as SelectField;
    expect(scheme.kind).toBe('select');
    const sub = item(v, Letters, 'seq:color').items!;
    expect(sub.map((s) => s.label)).toEqual(scheme.options.map((o) => o.label));
    expect(sub.map((s) => s.args!.scheme)).toEqual(scheme.options.map((o) => o.value));
    // a palette runs it with the param's value (its args), as the menu's item does through its context
    const name = scheme.options[2].value;
    await settled(channel.run({ scheme: name }, ctx as never, new AbortController().signal) as never);
    expect(item(v, Letters, 'seq:color').items!.find((s) => s.checked)?.args!.scheme).toBe(name);
    // several layers, or a channel other than color: no choices (the command's value is the context's)
    expect(channel.params!({ ...ctx, channel: 'opacity' } as never, {})).toEqual({});
  });

  it('seq:layers: a checked item a layer, hidden and shown by layer.hide and layer.show; the chip shows all (one patch)', async () => {
    const v = await make();
    const layers = item(v, Domains, 'seq:layers').items!;
    // the layers, then a separator and the two closing entries (legend-menu.test.ts)
    expect(layers.map((l) => [l.label, l.checked])).toEqual([
      ['d', true],
      ['e', true],
      ['Show all', undefined],
      ['Hide all', undefined],
    ]);
    await settled(headers(v).runItem(layers[1]));
    await settled(v.execute('layer.hide', { address: `${Domains}/d` }));
    expect(
      item(v, Domains, 'seq:layers')
        .items!.slice(0, 2)
        .map((l) => l.checked),
    ).toEqual([false, false]);
    // the state chip "2 layers hidden": its click shows both in one patch
    expect(geo(v, Domains).states.map((s) => s.text)).toEqual(['2 layers hidden']);
    const steps = stack(v).steps.value.length;
    expect(clickPart(v, Domains, 'seq:hidden-layers', 'states')).toBe(true);
    await settled(undefined);
    expect(stack(v).steps.value.length).toBe(steps + 1);
    expect(geo(v, Domains).states).toEqual([]);
  });

  it('seq:move-up and seq:move-down: track.move among the siblings, absent at the ends (EC-237)', async () => {
    const v = await make();
    expect(items(v, Letters).map((i) => i.name)).not.toContain('seq:move-up');
    expect(items(v, More).map((i) => i.name)).not.toContain('seq:move-down');
    await settled(headers(v).runItem(item(v, More, 'seq:move-up')));
    expect(tracks(v)).toEqual([Letters, More, Domains]);
    await settled(headers(v).runItem(item(v, More, 'seq:move-up')));
    expect(tracks(v)).toEqual([More, Letters, Domains]);
    await settled(headers(v).runItem(item(v, More, 'seq:move-down')));
    expect(tracks(v)).toEqual([Letters, More, Domains]);
  });

  it('seq:hidden-tracks: a menu-only section entry, "Show hidden ▸": each hidden track, then Show all in one patch (EC-237)', async () => {
    const v = await make();
    expect(items(v).map((i) => i.name)).not.toContain('seq:hidden-tracks');
    await settled(v.execute('track.hide', { address: Domains }));
    await settled(v.execute('track.hide', { address: More }));
    // nothing in the view: no line, no chip
    expect(v.frame!.layout.sections[0].header).toBeUndefined();
    expect(v.headers!.value.find((g) => g.target.track === undefined)).toBeUndefined();
    const it = item(v, undefined, 'seq:hidden-tracks');
    expect(it).toMatchObject({ label: 'Show hidden', kind: 'action', enabled: true });
    expect(it.items!.map((i) => i.label)).toEqual(['Domains', 'More', 'Show all']);
    // one shows one
    await settled(headers(v).runItem(it.items![1]));
    expect(tracks(v)).toEqual([Letters, More]);
    await settled(v.execute('track.hide', { address: Letters }));
    // all, one patch, one undo step
    const steps = stack(v).steps.value.length;
    const again = item(v, undefined, 'seq:hidden-tracks');
    expect(again.items!.map((i) => i.label)).toEqual(['Letters', 'Domains', 'Show all']);
    await settled(headers(v).runItem(again.items![2]));
    expect(stack(v).steps.value.length).toBe(steps + 1);
    expect(tracks(v)).toEqual([Letters, Domains, More]);
    await settled(stack(v).undo());
    expect(tracks(v)).toEqual([More]);
  });

  it('seq:filtered: the chip clears the filter as layer.filter does', async () => {
    const v = await make();
    await settled(
      v.execute('layer.channel', { address: `${Domains}/d`, value: { kind: 'field', params: { name: 'id' } } }),
    );
    await settled(v.execute('layer.filter', { address: `${Domains}/d`, entry: 'B' }));
    expect(geo(v, Domains).states.map((s) => s.name)).toContain('seq:filtered');
    expect(item(v, Domains, 'seq:filtered').text).toBe('1 filtered');
    expect(clickPart(v, Domains, 'seq:filtered', 'states')).toBe(true);
    await settled(undefined);
    expect(geo(v, Domains).states.map((s) => s.name)).not.toContain('seq:filtered');
  });

  it('seq:reverse and seq:collapse: the section’s menu, section.reverse and section.collapse', async () => {
    const v = await make();
    const section = items(v).map((i) => i.name);
    expect(section).toEqual(expect.arrayContaining(['seq:reverse', 'seq:collapse']));
    await settled(headers(v).runItem(item(v, undefined, 'seq:reverse')));
    expect(v.view.resolved.value!.sections[0].axis.dir).toBe(-1);
  });
});

describe('a host’s entries', () => {
  const host: HeaderEntry = {
    name: 'myapp:pin',
    on: 'track',
    icon: 'pin',
    label: 'Pin',
    command: 'track.move',
    args: (f) => ({ address: f.address, after: null }),
    order: 0,
  };

  it('registered at run time: a slot and a menu item; its undo takes both away', async () => {
    const v = await make();
    const layouts = v.counts.layouts;
    const undo = headers(v).register(host);
    frames.flush();
    expect(v.counts.layouts).toBe(layouts + 1);
    expect(item(v, More, 'myapp:pin').slot).toBe(true);
    expect(geo(v, More).slots.map((s) => s.name)).toEqual(['myapp:pin', 'seq:hide', 'seq:menu']);
    expect(clickPart(v, More, 'myapp:pin')).toBe(true);
    await settled(undefined);
    expect(tracks(v)[0]).toBe(More);
    undo();
    frames.flush();
    expect(items(v, More).map((i) => i.name)).not.toContain('myapp:pin');
    expect(geo(v, More).slots.map((s) => s.name)).toEqual(['seq:hide', 'seq:menu']);
  });

  it('a conflict is refused whole: a name twice, no namespace, a command the viewer lacks', async () => {
    const v = await make();
    const before = headers(v).entries;
    expect(() => headers(v).register(host, { ...host, label: 'Again' })).toThrow(/myapp:pin: registered twice/);
    expect(() => headers(v).register({ ...host, name: 'pin' })).toThrow(/not namespaced/);
    expect(() => headers(v).register({ ...host, name: 'myapp:x', command: 'no.such' })).toThrow(
      /seq.viewer.header.command/,
    );
    expect(headers(v).entries).toBe(before);
    // in the spec's registry: the viewer is not made
    expect(() =>
      createSeqViewer({
        ...DefaultSeqViewerSpec(),
        ui: undefined,
        registry: [
          ...DefaultSeqViewerSpec().registry!,
          { kind: 'header-action', entry: { ...host, name: 'seq:hide' } },
        ],
      }),
    ).toThrow(/seq:hide: registered twice/);
  });

  it('a built-in left out of the registry is gone; a disabled entry is drawn muted and says why', async () => {
    const base = DefaultSeqViewerSpec();
    const v = createSeqViewer({
      ...base,
      ui: undefined,
      config: [[SeqCoreConfig.render, { labelWidth: 140 }]],
      registry: base.registry!.filter((e) => !(e.kind === 'header-action' && e.entry.name === 'seq:hide')),
    });
    viewers.push(v);
    await v.load(spec());
    v.resize(600);
    await v.settle();
    frames.flush();
    expect(items(v, More).map((i) => i.name)).not.toContain('seq:hide');
    // block.form has no block here: its own `when` says why
    headers(v).register({
      name: 'myapp:form',
      on: 'track',
      icon: 'box',
      label: 'As blocks',
      command: 'block.form',
      order: 0,
    });
    frames.flush();
    const it = item(v, More, 'myapp:form');
    expect([it.enabled, it.why]).toEqual([false, 'No block or form given']);
    const slot = v.frame!.layout.sections[0].tracks.find((t) => t.track.address === More)!.header!.slots[0];
    expect([slot.part.name, slot.part.enabled]).toEqual(['myapp:form', false]);
  });
});

describe('the menu', () => {
  it('its data: the element’s entries, the track’s, the section’s; each item’s key, enabled or why', async () => {
    const v = await make();
    headers(v).register({
      name: 'myapp:show-in-3d',
      on: 'element',
      label: 'Show in 3D',
      command: 'address.focus',
      args: (f) => ({ address: `${f.element!.layer}` }),
    });
    const m = headerMenu(v, { section: Section, track: Domains, element: { layer: `${Domains}/d`, key: 'A' } })!;
    expect(m.groups.map((g) => g.map((i) => i.name))).toEqual([
      ['myapp:show-in-3d'],
      ['seq:hide', 'seq:color', 'seq:layers', 'seq:move-up', 'seq:move-down'],
      ['seq:reverse', 'seq:collapse', 'seq:fold'],
    ]);
    expect(item(v, undefined, 'seq:reverse')).toMatchObject({ key: expect.stringMatching(/R/), enabled: true });
  });

  it('its title: what it is about, as its header reads: the element’s, the track’s, a nameless one’s type, the section’s', async () => {
    const v = await make();
    const title = (t: object) => headerMenu(v, { section: Section, ...t })!.title;
    expect(title({})).toBe('p');
    expect(title({ track: Domains })).toBe('Domains');
    const element = { layer: `${Domains}/d`, key: 'A' };
    expect(title({ track: Domains, element })).toBe('Domains');
    headers(v).register({
      name: 'myapp:stem',
      on: 'element',
      alone: true,
      label: 'Stem things',
      title: (f) => `Stem ${f.element!.key}`,
      command: 'address.focus',
      args: (f) => ({ address: `${f.element!.layer}` }),
    });
    expect(title({ track: Domains, element })).toBe('Stem A');
    // a submenu opened from a slot: its header's too
    headers(v).openMenu({ section: Section, track: Domains }, { x: 0, y: 0 }, 'seq:layers');
    expect(headers(v).menu.value!.menu.title).toBe('Domains');
    // a header that draws no name (a ruler's): its layer's type, as the list of hidden tracks says it
    const b = createSeqSpec({ title: 'ruler' });
    const p = b.data.sequence('p', { alphabet: 'protein', letters: 'MEEPQSDPSV' });
    b.views.view('main', (m) => {
      m.section('protein', { of: p }).track('r', { label: '' }).layer('r', { type: 'ruler' });
    });
    expect(headerMenu(await make(undefined, b.build()), { section: Section, track: `${Section}/r` })!.title).toBe(
      'Ruler',
    );
  });

  it('an element entry `alone`: the element’s entries are its menu, the track’s and the section’s in their headers', async () => {
    const v = await make();
    headers(v).register({
      name: 'myapp:stem',
      on: 'element',
      alone: true,
      label: 'Stem things',
      command: 'address.focus',
      args: (f) => ({ address: `${f.element!.layer}` }),
    });
    const m = headerMenu(v, { section: Section, track: Domains, element: { layer: `${Domains}/d`, key: 'A' } })!;
    expect(m.groups.map((g) => g.map((i) => i.name))).toEqual([['myapp:stem']]);
    expect(
      headerMenu(v, { section: Section, track: Domains })!
        .groups.flat()
        .map((i) => i.name),
    ).toContain('seq:hide');
  });

  it('a secondary click opens it under each contextClick; Shift+secondary click is never taken', async () => {
    for (const contextClick of ['everywhere', 'header', 'none'] as const) {
      const v = await make({ contextClick });
      const g = geo(v, Domains);
      const data = [v.dataX + 40, g.line.y + g.line.height / 2] as const;
      const label = [g.label.x + 2, g.line.y + g.line.height / 2] as const;
      expect(headers(v).context(...label, { shiftKey: true })).toBe(false);
      expect(headers(v).context(...data), contextClick).toBe(contextClick === 'everywhere');
      headers(v).closeMenu();
      expect(headers(v).context(...label), contextClick).toBe(contextClick !== 'none');
      if (contextClick !== 'none') expect(headers(v).menu.value!.menu.target.track).toBe(Domains);
      headers(v).closeMenu();
    }
  });

  it('the menu key once per ask: the browser’s secondary click after it opens nothing again (EC-156)', async () => {
    const v = await make();
    const shows: unknown[] = [];
    headers(v).menu.listen((m) => m && shows.push(m));
    v.input.key({ key: 'ArrowRight' });
    expect(v.input.key({ key: 'ContextMenu' })).toBe(true);
    expect(shows).toHaveLength(1);
    expect(headers(v).menu.value!.menu.target).toEqual({ section: Section, track: Letters });
    // the platform's own `contextmenu` that follows the key: taken (the browser's menu prevented), no second menu
    expect(headers(v).context(10, 10)).toBe(true);
    expect(shows).toHaveLength(1);
    // the next ask opens again
    headers(v).closeMenu();
    expect(v.input.key({ key: 'F10', shiftKey: true })).toBe(true);
    expect(shows).toHaveLength(2);
  });
});

describe('the cursor on headers', () => {
  it('← at the first position onto the track’s header, ↑ ↓ across headers, → back; Enter opens its menu', async () => {
    const v = await make();
    const key = (k: string) => v.input.key({ key: k });
    key('ArrowRight');
    key('ArrowLeft');
    expect(v.selection.cursor.value).toMatchObject({ part: 'header', track: Letters });
    // its actions drawn while it is there (the emphasis's cursor names the track)
    frames.flush();
    expect(v.emphasis.cursor?.track).toBe(Letters);
    key('ArrowDown');
    expect(v.selection.cursor.value?.track).toBe(Domains);
    key('ArrowDown');
    expect(v.selection.cursor.value?.track).toBe(More);
    key('ArrowUp');
    expect(v.selection.cursor.value?.track).toBe(Domains);
    expect(key('Enter')).toBe(true);
    expect(headers(v).menu.value!.menu.target.track).toBe(Domains);
    headers(v).closeMenu();
    // its words: the label, its states, the key
    expect(v.behaviors.get('hoverCard')).toBeDefined();
    key('ArrowRight');
    expect(v.selection.cursor.value).toEqual({ section: Section, system: '/data/p', position: 0, keyboard: true });
  });

  it('a hide by the keyboard moves the cursor to the next track’s header, else the previous one’s', async () => {
    const v = await make();
    v.selection.setCursor({
      section: Section,
      system: '/data/p',
      position: 0,
      part: 'header',
      track: Domains,
      keyboard: true,
    });
    frames.flush();
    await settled(v.execute('track.hide', { address: Domains }));
    expect(v.selection.cursor.value?.track).toBe(More);
    await settled(v.execute('track.hide', { address: More }));
    expect(v.selection.cursor.value?.track).toBe(Letters);
  });
});

describe('the geometry and the parts', () => {
  it('published only on change: a hover publishes nothing, a layout that moves a header does', async () => {
    const v = await make();
    const sets: unknown[] = [];
    v.headers!.listen((g) => sets.push(g));
    const g = geo(v, Domains);
    for (let i = 0; i < 4; i++) {
      v.input.move(g.label.x + 2 + i, g.label.y + 4);
      frames.flush();
    }
    // the header hovered lights none of the track's items (EC-146: refused by default)
    expect([v.hover.current.target, v.hover.current.element, v.hover.current.extent]).toEqual([
      'header-label',
      undefined,
      undefined,
    ]);
    expect(sets).toEqual([]);
    await settled(v.execute('track.hide', { address: Letters }));
    expect(sets).toHaveLength(1);
  });

  it('headerParts gives each shown header the items headerMenu gives it; actions only where they show', async () => {
    const v = await make();
    const parts = headerParts(v)!;
    expect(parts.headers.map((h) => h.geometry.target.track)).toEqual([Letters, Domains, More]);
    for (const h of parts.headers)
      expect(h.items).toEqual(headerMenu(v, h.geometry.target)!.groups.at(h.geometry.target.track ? 0 : -1));
    expect(parts.headers.map((h) => h.actions)).toEqual([false, false, false]);
    const g = geo(v, Domains);
    v.input.move(g.label.x + 2, g.label.y + 4);
    frames.flush();
    expect(headerParts(v)!.headers.map((h) => h.actions)).toEqual([false, true, false]);
  });

  it('the export draws the states alike whether the parts are drawn or a host’s DOM', async () => {
    const root = spec((b) => void b);
    const a = await make(undefined, root);
    await settled(a.execute('track.hide', { address: More }));
    const b = await make({ parts: () => ({ update() {} }) }, root);
    await settled(b.execute('track.hide', { address: More }));
    // with DOM parts the same boxes are laid out (the parts are placed over them)
    expect(b.frame!.layout.sections[0].tracks[0].header!.slots.map((s) => s.x)).toEqual(
      a.frame!.layout.sections[0].tracks[0].header!.slots.map((s) => s.x),
    );
    expect((await b.renderSvg()).svg).toBe((await a.renderSvg()).svg);
  });

  it('the words: a slot its label and key, a chip its text and what a click does, a header its states', async () => {
    const v = await make();
    await settled(v.execute('track.hide', { address: More }));
    const card = v.behaviors.get('hoverCard') as { shown: { value: unknown } };
    expect(card).toBeDefined();
    const d = (await import('../describe.js')).describerFor({ ...v, layout: () => v.frame?.layout });
    expect(
      d.text({
        section: Section,
        layer: Domains,
        system: undefined,
        position: Number.NaN,
        target: 'header-slot',
        state: 'seq:hide',
      }),
    ).toBe('Hide track');
    expect(
      d.text({ cursor: { section: Section, system: '/data/p', position: 0, part: 'header', track: Domains } }),
    ).toBe('Domains, Enter for actions');
  });
});

describe('the "n filtered" chip’s card (F14)', () => {
  const filtered = (hidden: string[][] | string, columns?: unknown): Node => {
    const b = createSeqSpec({ title: 'filtered' });
    const p = b.data.sequence('p', { alphabet: 'protein', letters: 'MEEPQSDPSVEPPLSQETFSDLWKLLPENN' });
    const d = b.data.ranges('domains', {
      target: p,
      rows: {
        start: new Int32Array([0, 12, 20]),
        end: new Int32Array([10, 18, 26]),
        id: ['A', 'B', 'C'],
        category: ['Human', 'Mouse', 'Human'],
      },
    });
    b.views.view('main', (v) => {
      const t = v.section('protein', { of: p }).track('domains', { label: 'Domains' });
      const forms =
        typeof hidden === 'string'
          ? [hidden]
          : hidden.map((h) => `(except :of (item :category ${h.length === 1 ? h[0] : `[${h.join(' ')}]`}))`);
      forms.forEach((form, i) => {
        t.layer(`l${i}`, { type: 'ranges', data: `${d}/${form}`, ...(columns ? { columns } : {}) } as never);
      });
    });
    return b.build();
  };
  const words = async (root: Node) => {
    const v = await make(undefined, root);
    const d = (await import('../describe.js')).describerFor({ ...v, layout: () => v.frame?.layout });
    return d.text({
      section: Section,
      layer: Domains,
      system: undefined,
      position: Number.NaN,
      target: 'header-state',
      state: 'seq:filtered',
    });
  };

  it('names the filter and says a click clears it', async () => {
    expect(await words(filtered([['Human']]))).toBe('2 filtered: category ≠ Human, click to clear');
  });

  it('names the column as the reader knows it: its title when the layer declares one, else the key', async () => {
    expect(await words(filtered([['Human']], [{ field: 'category', title: 'Species' }]))).toBe(
      '2 filtered: Species ≠ Human, click to clear',
    );
    expect(await words(filtered([['Human']], [{ field: 'other', title: 'Other' }]))).toBe(
      '2 filtered: category ≠ Human, click to clear',
    );
  });

  it('a filter in another form is named by its printed form, never left out', async () => {
    const form = '(except :of (intersect :of [(item :category Human) (item :id A)]))';
    const said = await words(filtered(form));
    expect(said).toMatch(/^\d+ filtered: \(intersect.*, click to clear$/);
  });

  it('two filters: each named once, in layer order', async () => {
    expect(await words(filtered([['Human'], ['Mouse']]))).toBe(
      '3 filtered: category ≠ Human; category ≠ Mouse, click to clear',
    );
  });
});

describe('the hover path (the quick representative; the allocation case is the storybook tier’s)', () => {
  it('a pointer down the label column of 200 tracks lays nothing out and publishes nothing', async () => {
    const b = createSeqSpec({ title: '200 tracks' });
    const p = b.data.sequence('p', { alphabet: 'protein', letters: 'MEEPQSDPSVEPPLSQETFSDLWKLLPENN' });
    b.views.view('main', (v) => {
      const s = v.section('protein', { of: p });
      for (let i = 0; i < 200; i++) s.track(`t${i}`, { label: `Track ${i}` }).layer('l', { type: 'letters' });
    });
    const v = await make(undefined, b.build());
    const layouts = v.counts.layouts;
    const sets: unknown[] = [];
    v.headers!.listen((g) => sets.push(g));
    // the section past its cap shows the headers of the tracks in its box (the rest scroll in)
    const lines = v.headers!.value.filter((g) => g.target.track !== undefined);
    expect(lines.length).toBeGreaterThan(10);
    for (const g of lines) {
      v.input.move(g.label.x + 2, g.line.y + g.line.height / 2);
      v.draw();
    }
    expect(v.counts.layouts).toBe(layouts);
    expect(sets).toEqual([]);
  });
});

describe('actions show on header hover only (seq-core _spec "Render", Track headers)', () => {
  const shown = (v: SeqViewer) => {
    const sec = v.frame!.layout.sections[0];
    return actionsShown(Letters, sec.id, v.emphasis, v.context.renderConfig);
  };

  it('data hover shows none and the label stays whole; the header shows them; a leave and a touch leaving clear them', async () => {
    const v = await make();
    const sec = v.frame!.layout.sections[0];
    const t = sec.tracks.find((x) => x.track.address === Letters)!;
    v.input.move(t.box.x + 40, t.box.y + t.box.height / 2);
    v.draw();
    expect(shown(v)).toBe(false);
    // the labels pass is the one of a pointer elsewhere: the label is not cut by a backdrop
    const labels = () => recordDrawLists(v.frame!.lists, ['labels']);
    const withData = labels();
    v.input.leave();
    v.draw();
    expect(labels()).toBe(withData);
    // the header: shown
    const g = geo(v, Letters);
    v.input.move(g.label.x + 2, g.label.y + g.label.height / 2);
    v.draw();
    expect(shown(v)).toBe(true);
    // leaving the canvas clears them
    v.input.leave();
    v.draw();
    expect(shown(v)).toBe(false);
    // a tap (touch) on the header shows them, a touch leaving clears them
    v.input.move(g.label.x + 2, g.label.y + g.label.height / 2, { pointerType: 'touch' });
    v.draw();
    expect(shown(v)).toBe(true);
    v.input.leave();
    v.draw();
    expect(shown(v)).toBe(false);
  });
});
