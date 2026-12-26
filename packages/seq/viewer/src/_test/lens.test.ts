/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The lenses (_spec/models.md "Lenses"), headless: one follows the pointer of the first viewer, pins stay; the window's
// size, its place at the ends, over a circle's origin, reversed and in a block; one hover, lit at the residue.

import { createSeqSpec } from '@molstar/seq-core/lang';
import { location } from '@molstar/seq-core/query';
import type { LensPicture } from '@molstar/seq-core/render';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { viewerItem } from '../config.js';
import { DefaultSeqViewerSpec } from '../default-spec.js';
import { describerFor } from '../describe.js';
import { createLenses, type LensOptions, type Lenses, type LensPlace } from '../lens.js';
import type { SeqViewerSpec } from '../viewer-spec.js';
import { Nothing } from '../models/selection.js';
import { createSeqViewer, type SeqViewer } from '../viewer.js';
import { type Frames, installFrames } from './frames.js';

const P = '/data/p';
const C = '/data/c';
const Prot = '/views/main/prot';
const Rev = '/views/main/rev';
const Circle = '/views/main/circle';
const Chains = '/views/main/chains';

/** `author`: `p` numbered from -100, with no 0. */
function spec(helixEnd = 380, author = false) {
  const b = createSeqSpec({ title: 'lenses' });
  const segments = { start: [0, 100], end: [100, 400], first: [-100, 1] };
  const p = b.data.sequence('p', { alphabet: 'protein', letters: 'ACDEFGHIKLMNPQRSTVWY'.repeat(20) }, (s) => {
    if (author) s.numbering('author', { method: 'segments', segments } as never);
  });
  const q = b.data.sequence('q', { alphabet: 'protein', letters: 'YWVTSRQPNM'.repeat(30) });
  const c = b.data.sequence('c', { alphabet: 'dna', letters: 'ACGT'.repeat(750), cyclic: true });
  const helix = b.data.ranges('helix', { target: p, rows: { start: [20], end: [helixEnd], id: ['H1'] } } as never);
  const values = b.data.values('exposure', {
    target: p,
    values: Array.from({ length: 400 }, (_, i) => i % 10),
  } as never);
  b.views.view('main', (v) => {
    const s = v.section('prot', { of: p });
    s.track('ruler').layer('r', { type: 'ruler' });
    s.track('letters').layer('l', { type: 'letters' });
    s.track('helix').layer('h', { type: 'ranges', data: helix } as never);
    s.track('exposure').layer('v', { type: 'values', data: values } as never);
    v.section('rev', { of: p, direction: 'reversed' } as never)
      .track('letters')
      .layer('l', { type: 'letters' });
    v.section('circle', { of: c }).track('letters').layer('l', { type: 'letters' });
    const chains = v.section('chains', {});
    chains.block('a', { of: p, label: 'A' });
    chains.block('b', { of: q, label: 'B' });
    chains.track('letters').layer('l', { type: 'letters' });
  });
  return b.build();
}

let frames: Frames | undefined;
let viewer: SeqViewer | undefined;
let lenses: Lenses | undefined;

afterEach(() => {
  lenses?.dispose();
  viewer?.retire();
  lenses = viewer = undefined;
  frames?.restore();
  frames = undefined;
});

type Config = NonNullable<SeqViewerSpec['config']>;

async function make(options: LensOptions = {}, config: Config = [], over: Partial<SeqViewerSpec> = {}, author = false) {
  frames = installFrames();
  const v = createSeqViewer({ ...DefaultSeqViewerSpec(), ui: undefined, config, ...over });
  viewer = v;
  await v.load(spec(380, author));
  v.resize(1000);
  await v.settle();
  frames.flush();
  const l = createLenses(v, options);
  lenses = l;
  const owner = v.behaviors.get('hover').owner;
  /** The first viewer's pointer on a position (NaN: a gap; undefined: gone). */
  const point = (position: number | undefined, at: { section?: string; system?: string; track?: string } = {}) => {
    const { section = Prot, system = P, track } = at;
    if (position === undefined) v.hover.clear(owner);
    else
      v.hover.set(
        { section, system, position, ...(track ? { layer: `${section}/${track}/x` } : { layer: undefined }) } as never,
        owner,
      );
  };
  const range = () => {
    const s = l.follower.value.shown.value;
    return s && [s.start, s.end];
  };
  return { v, l, point, range, at: () => l.follower.value };
}

const page = (mount: LensPlace['mount'] = () => () => {}): LensPlace => ({ kind: 'page', mount });
const lit = (v: SeqViewer) => v.emphasis.projected?.hover?.parts.map((p) => [p.system, ...p.ranges]);

describe('a lens that follows', () => {
  it('shows after a wait the first time, then at once, and goes a while after the pointer left', async () => {
    const { l, point, range } = await make();
    expect(range()).toBeUndefined();
    point(100);
    expect(range()).toBeUndefined();
    frames!.timers.fire(150);
    expect(range()).toEqual([85, 116]);
    point(200);
    expect(range()).toEqual([185, 216]);
    point(undefined);
    expect(range()).toEqual([185, 216]);
    frames!.timers.fire(150);
    expect(range()).toBeUndefined();
    // back in the section it showed over: at once
    point(210);
    expect(range()).toEqual([195, 226]);
    expect(l.follower.value.viewer.view.resolved.value?.sections).toHaveLength(1);
  });

  it('stays on the axis at its ends, and centres on the cell pointed at', async () => {
    const { l, point, range } = await make();
    l.follower.value.show({ section: Prot, system: P, position: 2 });
    expect(range()).toEqual([0, 31]);
    point(399);
    expect(range()).toEqual([369, 400]);
  });

  it('is on a block’s own system, a reversed section’s way round, and over a circle’s origin', async () => {
    const { l, range, at } = await make();
    at().show({ section: Chains, system: '/data/q', position: 50 });
    expect(l.follower.value.shown.value).toMatchObject({ section: Chains, system: '/data/q', start: 35, end: 66 });
    at().show({ section: Rev, system: P, position: 50 });
    expect(range()).toEqual([35, 66]);
    expect(at().viewer.view.resolved.value!.sections[0].axis.dir).toBe(-1);
    at().show({ section: Circle, system: C, position: 5 });
    expect(range()).toEqual([2990, 21]);
    at().show({ section: Circle, system: C, position: 2995 });
    expect(range()).toEqual([2980, 11]);
    const frame = at().viewer.draw()!;
    const letters = frame.layout.sections[0].placement.strips.axes[0];
    expect(letters.elementAtUnit(at().viewer.view.get(at().picture.value!.section.address)!.start)).toBe(2980);
  });

  it('is not shown where the view draws its letters, and returns only under the threshold by the hysteresis', async () => {
    const { v, point, range } = await make({}, [
      [viewerItem('lens.belowPx'), 10],
      [viewerItem('lens.showMs'), 0],
      [viewerItem('lens.graceMs'), 0],
    ]);
    const width = v.view.get(Prot)!.width;
    const zoom = (px: number) => {
      v.view.setRange(Prot, 100, 100 + width / px);
      frames!.flush();
    };
    zoom(12);
    point(110);
    expect(range()).toBeUndefined();
    zoom(9);
    point(111);
    expect(range()).toBeUndefined();
    zoom(7);
    point(112);
    expect(range()).toBeDefined();
    zoom(9);
    expect(range()).toBeUndefined();
    point(113);
    expect(range()).toBeDefined();
  });

  it('follows the pointer alone, unless set to follow a host’s hover too', async () => {
    const host = {};
    const told = location({ parts: [{ system: P, ranges: [70, 72] }] });
    const a = await make({}, [[viewerItem('lens.showMs'), 0]]);
    a.v.hover.setLocation(told, host);
    expect(a.range()).toBeUndefined();
    lenses!.dispose();
    viewer!.retire();
    frames!.restore();
    const b = await make({}, [
      [viewerItem('lens.showMs'), 0],
      [viewerItem('lens.follows'), 'hover'],
    ]);
    b.v.hover.setLocation(told, host);
    expect(b.range()).toEqual([55, 86]);
  });

  it('is off and on', async () => {
    const { l, point, range } = await make({}, [[viewerItem('lens.showMs'), 0]]);
    point(100);
    l.enabled.set(false);
    expect(range()).toBeUndefined();
    point(120);
    expect(range()).toBeUndefined();
    l.enabled.set(true);
    expect(range()).toEqual([105, 136]);
  });
});

describe('its size', () => {
  it('at the pointer: with the values beside it, no wider than a narrow view', async () => {
    const { v, l, at } = await make();
    v.resize(400);
    l.values.set(true);
    at().show({ section: Prot, system: P, position: 200 });
    expect(at().width.value! + l.valuesWidth).toBeLessThanOrEqual(400);
    l.values.set(false);
    at().show({ section: Prot, system: P, position: 210 });
    expect(at().width.value).toBe(320);
  });

  it('at the pointer: the width follows the positions, at most 80 % of the view', async () => {
    const { l, at, range } = await make();
    at().show({ section: Prot, system: P, position: 200 });
    expect(at().width.value).toBe(31 * 12 + 12);
    expect(at().viewer.width).toBe(384);
    l.positions.set(21);
    expect(at().width.value).toBe(21 * 12 + 12);
    expect(range()).toEqual([190, 211]);
    // 80 % of the view holds fewer than asked: no more than letters fit in
    l.positions.set(200);
    expect(at().width.value).toBe(800);
    const [s, e] = range()!;
    expect(e - s).toBeGreaterThanOrEqual(78);
    expect(e - s).toBeLessThanOrEqual(80);
  });

  it('in the page: the cells take the element’s width, before the first pointer its first letters', async () => {
    const { l, at, range } = await make({ place: page() });
    at().viewer.resize(612);
    expect(at().width.value).toBeUndefined();
    expect(range()).toEqual([0, 50]);
    l.positions.set(20);
    expect(range()).toEqual([0, 20]);
    at().viewer.resize(412);
    expect(range()).toEqual([0, 20]);
  });

  it('has none where the view has no room for twelve cells; switched on again in the page it is where it was', async () => {
    const a = await make();
    a.v.resize(180);
    a.at().show({ section: Prot, system: P, position: 100 });
    expect(a.range()).toBeUndefined();
    lenses!.dispose();
    viewer!.retire();
    frames!.restore();
    const { l, at, range } = await make({ place: page() });
    at().viewer.resize(612);
    at().show({ section: Prot, system: P, position: 100 });
    l.enabled.set(false);
    expect(range()).toBeUndefined();
    l.enabled.set(true);
    expect(range()).toEqual([75, 126]);
  });

  it('keeps `steadyPx` px of the view in it on a long one', async () => {
    const { at } = await make({}, [[viewerItem('lens.steadyPx'), 40]]);
    at().show({ section: Circle, system: C, position: 1500 });
    const s = at().shown.value!;
    expect(s.end - s.start).toBeGreaterThan(110);
  });
});

describe('pins', () => {
  it('a pin is the follower as it stands; the next one waits for the pointer; a pin keeps its size and its place', async () => {
    const { l, point, range } = await make({}, [[viewerItem('lens.showMs'), 0]]);
    expect(l.pin()).toBeUndefined();
    point(100);
    const was = l.follower.value.viewer;
    const pin = l.pin()!;
    expect(pin.viewer).toBe(was);
    expect(pin.pinned.value).toBe(true);
    expect(l.pins.value).toEqual([pin]);
    expect(range()).toBeUndefined();
    l.positions.set(15);
    point(300);
    expect(range()).toEqual([293, 308]);
    expect([pin.shown.value!.start, pin.shown.value!.end]).toEqual([85, 116]);
    pin.show({ section: Prot, system: P, position: 5 });
    expect(pin.shown.value!.start).toBe(85);
    // it is a viewer: a hand moves it
    pin.viewer.view.pan(pin.picture.value!.section.address, 10);
    expect(pin.shown.value!.start).toBe(95);
    pin.dispose();
    expect(l.pins.value).toEqual([]);
    expect(pin.viewer.retired).toBe(true);
    expect(range()).toEqual([293, 308]);
  });

  it('is closed when what it is on leaves the view, and lives through an edit that keeps it', async () => {
    const { v, l, at } = await make();
    at().show({ section: Prot, system: P, position: 100 });
    const pin = l.pin()!;
    at().show({ section: Prot, system: P, position: 200 });
    await v.load(spec(300));
    expect(l.pins.value).toEqual([pin]);
    expect(pin.shown.value!.start).toBe(85);
    const b = createSeqSpec();
    const q = b.data.sequence('q', { alphabet: 'protein', letters: 'ACDE'.repeat(40) });
    b.views.view('main', (w) => w.section('other', { of: q }));
    await v.load(b.build());
    expect(l.pins.value).toEqual([]);
    expect(at().shown.value).toBeUndefined();
  });

  it('in the page the next one takes its place', async () => {
    const { l, at, range } = await make({ place: page() });
    at().viewer.resize(612);
    at().show({ section: Prot, system: P, position: 100 });
    l.pin();
    at().viewer.resize(612);
    expect(range()).toEqual([75, 126]);
  });

  it('goes to its window in the first view, and back', async () => {
    const { v, at } = await make();
    at().show({ section: Chains, system: '/data/q', position: 50 });
    expect(at().zoomTo()).toBe('moved');
    expect(v.view.get(Chains)).toMatchObject({ start: 435, end: 466 });
    expect(v.view.back()).toBe(true);
    expect(v.view.get(Chains)).toMatchObject({ start: 0, end: 700 });
  });
});

describe('one hover', () => {
  it('a lens is lit at the residue at every move, never at the item; the first shows a lens’s item whole', async () => {
    const { v, l, at } = await make({}, [[viewerItem('lens.showMs'), 0]]);
    const owner = v.behaviors.get('hover').owner;
    const helix = location({ parts: [{ system: P, ranges: [20, 380] }] });
    const element = { owner: '/data/helix', key: 'H1' };
    const hit = (position: number) =>
      ({ layer: `${Prot}/helix/h`, section: Prot, system: P, position, element, extent: helix }) as never;
    v.hover.set(hit(100), owner);
    at().viewer.draw();
    expect(lit(at().viewer)).toEqual([[P, 100, 101]]);
    v.hover.set(hit(101), owner);
    at().viewer.draw();
    expect(lit(at().viewer)).toEqual([[P, 101, 102]]);
    expect(at().current.value).toBe(101);
    const pin = l.pin()!;
    v.hover.clear(owner);
    // the person points at the item in the pin
    const mine = pin.viewer.behaviors.get('hover').owner;
    const address = pin.picture.value!.section.address;
    pin.viewer.hover.set({ ...(hit(105) as object), section: address, layer: `${address}/t2/h` } as never, mine);
    pin.viewer.draw();
    expect(lit(pin.viewer)).toEqual([[P, 105, 106]]);
    expect(pin.viewer.emphasis.hover).toBeUndefined();
    v.draw();
    expect(lit(v)).toEqual([[P, 20, 380]]);
    // an echo opens no follower
    expect(at().shown.value).toBeUndefined();
    pin.viewer.hover.clear(mine);
    expect(v.hover.active).toBe(false);
  });

  it('into a pin from the view: the follower going after it takes nothing of the pin’s', async () => {
    const { v, l, at, point } = await make({}, [[viewerItem('lens.showMs'), 0]]);
    point(100);
    const pin = l.pin()!;
    point(200);
    expect(at().shown.value).toBeDefined();
    point(undefined);
    const address = pin.picture.value!.section.address;
    pin.viewer.hover.set({ section: address, system: P, position: 105 } as never, {});
    frames!.timers.fire(1000);
    expect(at().shown.value).toBeUndefined();
    expect([v.hover.active, pin.current.value]).toEqual([true, 105]);
  });

  it('with no pointer the place it reads is marked; a hover that covers the window lights nothing in it', async () => {
    const { v, l, at, point } = await make({}, [[viewerItem('lens.showMs'), 0]]);
    point(100);
    const pin = l.pin()!;
    point(undefined);
    expect(pin.current.value).toBe(100);
    pin.viewer.draw();
    expect(lit(pin.viewer)).toEqual([[P, 100, 101]]);
    expect(v.hover.active).toBe(false);
    const host = {};
    v.hover.setLocation(location({ parts: [{ system: P, ranges: [0, 400] }] }), host);
    pin.viewer.draw();
    expect(lit(pin.viewer)).toEqual([[P, 100, 101]]);
    v.hover.setLocation(location({ parts: [{ system: P, ranges: [90, 95] }] }), host);
    pin.viewer.draw();
    expect(lit(pin.viewer)).toEqual([[P, 90, 95]]);
    // a hover on what it does not reach: its own place again
    point(50, { section: Chains, system: '/data/q' });
    pin.viewer.draw();
    expect(lit(pin.viewer)).toEqual([[P, 100, 101]]);
    expect(pin.current.value).toBe(100);
    expect(at().shown.value!.system).toBe('/data/q');
  });
});

describe('its picture', () => {
  it('is the ruler, the letters and the section’s tracks, each the spec’s; one only, or those named', async () => {
    const { l, at, point } = await make({}, [[viewerItem('lens.showMs'), 0]]);
    point(100);
    const names = () => [...at().picture.value!.tracks.values()].map((t) => t.slice(Prot.length + 1));
    expect(names()).toEqual(['ruler', 'letters', 'helix', 'exposure']);
    l.tracks.set(['exposure']);
    expect(names()).toEqual(['ruler', 'letters', 'exposure']);
    l.tracks.set('hovered');
    expect(names()).toEqual(['ruler', 'letters', 'helix']);
    point(101, { track: 'exposure' });
    expect(names()).toEqual(['ruler', 'letters', 'exposure']);
    const kept = at().picture.value;
    // the letters keep it
    point(102, { track: 'letters' });
    expect(at().picture.value).toBe(kept);
  });

  it('is resolved only when what it is of changes', async () => {
    const { at, point } = await make({}, [[viewerItem('lens.showMs'), 0]]);
    point(100);
    const kept = at().picture.value;
    point(180);
    expect(at().picture.value).toBe(kept);
    point(20, { section: Chains, system: P });
    expect(at().picture.value).not.toBe(kept);
  });

  it('an application’s picture comes first where it answers, and may say there is none', async () => {
    const own: LensPicture = {
      name: 'lab:letters',
      picture: (ctx) =>
        ctx.section.address === Rev
          ? null
          : ctx.section.address === Prot
            ? {
                tracks: [
                  {
                    kind: 'track',
                    id: 'l',
                    params: {},
                    children: [{ kind: 'layer', id: 'l', params: { type: 'letters' } }],
                  },
                ],
              }
            : undefined,
    };
    const base = DefaultSeqViewerSpec();
    const { at } = await make({}, [], { registry: [...(base.registry ?? []), { kind: 'lens-picture', picture: own }] });
    at().show({ section: Prot, system: P, position: 100 });
    expect(at().shown.value!.picture).toBe('lab:letters');
    expect(at().viewer.view.resolved.value!.sections[0].tracks).toHaveLength(1);
    at().show({ section: Rev, system: P, position: 100 });
    expect(at().shown.value).toBeUndefined();
    at().show({ section: Circle, system: C, position: 100 });
    expect(at().shown.value!.picture).toBe('tracks');
  });

  it('fills no page of its own', async () => {
    const { v, at } = await make();
    at().show({ section: Prot, system: P, position: 100 });
    const page = (w: SeqViewer) => {
      const f = w.draw()!;
      const r = f.lists.passes.background.rects;
      return r.n > 0 && r.w[0] === w.width && r.h[0] === f.layout.height;
    };
    expect(page(v)).toBe(true);
    expect(page(at().viewer)).toBe(false);
  });
});

describe('a place', () => {
  it('is mounted once, when the lens first shows, and unmounted at its end', async () => {
    const off = vi.fn();
    const mount = vi.fn(() => off);
    const { l, at, point } = await make({ place: { kind: 'pointer', mount } }, [[viewerItem('lens.showMs'), 0]]);
    expect(mount).not.toHaveBeenCalled();
    point(100);
    point(120);
    expect(mount).toHaveBeenCalledTimes(1);
    expect(mount).toHaveBeenCalledWith(at());
    const pin = l.pin()!;
    expect(off).not.toHaveBeenCalled();
    pin.dispose();
    expect(off).toHaveBeenCalledTimes(1);
  });
});

describe('what a lens says of its tracks', () => {
  const said = (l: Lenses) => l.follower.value.values.value.map((v) => [v.track, v.cell?.text]);

  it('says each track’s reading with nothing composed, level with the track', async () => {
    const { l, at } = await make({ values: {} });
    at().show({ section: Prot, system: P, position: 25 });
    frames!.flush();
    expect(said(l)).toEqual([
      ['ruler', '26'],
      ['letters', 'G'],
      ['helix', 'H1'],
      ['exposure', '5'],
    ]);
    const { layout } = at().viewer.frame!;
    expect(at().values.value.map((v) => v.top)).toEqual(layout.sections[0].tracks.map((t) => t.well.y));
    // off a track’s items it says nothing, in its place all the same
    at().show({ section: Prot, system: P, position: 5 });
    frames!.flush();
    expect(said(l)[2]).toEqual(['helix', undefined]);
    l.values.set(false);
    expect(said(l)).toEqual([]);
  });

  it('the host’s ruler numbering: the view, the lens, its range and its value at once; off again as at once', async () => {
    const { v, l, point, at } = await make({ values: {} }, [], {}, true);
    l.enabled.set(true);
    point(100);
    frames!.timers.fire(150);
    frames!.flush();
    const ticks = (w: SeqViewer) => {
      const lay = w.frame!.layout.sections[0].tracks[0].layers[0].lay as { n: number; labels: string[] };
      return lay.labels.slice(0, lay.n);
    };
    const said = () => at().values.value.find((x) => x.track === 'ruler')?.cell?.text;
    expect(at().rangeText()).toBe('86–116');
    expect(said()).toBe('101');
    expect(ticks(at().viewer)).toContain('90');
    v.setRulerNumbering('author');
    frames!.flush();
    expect(at().rangeText()).toBe('-15–16');
    expect(said()).toBe('1');
    expect(ticks(at().viewer)).toContain('-10');
    expect(ticks(v)).toContain('250');
    // no edit of the document: nothing to undo, nothing to save
    v.setRulerNumbering(undefined);
    frames!.flush();
    expect(at().rangeText()).toBe('86–116');
    expect(ticks(at().viewer)).toContain('90');
  });

  it('says an application’s cells by the tracks’ names', async () => {
    const { l, at } = await make({
      values: {
        cells: {
          helix: (r) =>
            r.item && { text: 'Helix', note: `${r.position - r.item.start + 1}/${r.item.end - r.item.start}` },
          exposure: (r) => `${r.value} of 9`,
        },
      },
    });
    at().show({ section: Prot, system: P, position: 25 });
    frames!.flush();
    expect(at().values.value[2].cell).toEqual({ text: 'Helix', note: '6/360' });
    expect(said(l)[3]).toEqual(['exposure', '5 of 9']);
  });

  it('reads across a circle’s origin, by the position and never by where it is drawn', async () => {
    const { l, at } = await make({ values: {} });
    for (const [position, letter] of [
      [2998, 'G'],
      [1, 'C'],
    ] as const) {
      at().show({ section: Circle, system: C, position });
      frames!.flush();
      await at().viewer.settle();
      frames!.flush();
      expect(said(l)).toEqual([
        ['ruler', String(position + 1)],
        ['letters', letter],
      ]);
    }
  });

  it('is read at the pointer in it, at a hover its window shows, else at the place it was put on', async () => {
    const { l, point, at } = await make({ values: {} });
    at().show({ section: Prot, system: P, position: 100 });
    const pin = l.pin()!;
    expect(pin.current.value).toBe(100);
    point(110);
    expect(pin.current.value).toBe(110);
    // out of its window: what nobody sees says nothing
    point(300);
    expect(pin.current.value).toBe(100);
    expect(pin.viewer.hover.current.position).toBe(100);
  });

  it('is the same in the hover card’s row of the track', async () => {
    const { v, point } = await make({ values: { cells: { exposure: (r) => ({ text: `${r.value}`, note: 'of 9' }) } } });
    point(25, { track: 'exposure' });
    const card = describerFor({
      spec: v.spec,
      store: v.store,
      addresses: v.addresses,
      view: v.view,
      layout: () => v.frame?.layout,
    }).describe(v.hover.current)!;
    expect(card.rows).toContainEqual({ label: 'exposure', value: '5, of 9' });
  });
});

describe('what is done with lenses', () => {
  it('runs as commands of the first viewer’s, gone with them', async () => {
    const { v, l, point } = await make();
    expect(v.runCommand('lens.pin', {})).toBe('No lens is shown');
    l.follower.value.show({ section: Prot, system: P, position: 100 });
    expect(v.input.key({ key: 'p' })).toBe(true);
    l.follower.value.show({ section: Prot, system: P, position: 200 });
    v.runCommand('lens.pin', {});
    expect(l.pins.value.map((p) => p.number.value)).toEqual([1, 2]);
    // the numbers of those closed are taken again
    l.pins.value[0].dispose();
    l.follower.value.show({ section: Prot, system: P, position: 300 });
    expect(l.pin()!.number.value).toBe(1);
    v.runCommand('lens.zoom', {});
    expect(v.view.get(Prot)).toMatchObject({ start: 285, end: 316 });
    // Esc closes the last, before it clears the selection under it
    const selected = location({ parts: [{ system: P, ranges: [3, 5] }] });
    v.selection.set({ ...Nothing, location: selected, shown: selected });
    expect(v.input.key({ key: 'Escape' })).toBe(true);
    expect(l.pins.value.map((p) => p.number.value)).toEqual([2]);
    expect(v.selection.value.value.location.parts).toHaveLength(1);
    v.runCommand('lens.close-all', {});
    expect(l.pins.value).toEqual([]);
    v.runCommand('lens.toggle', {});
    point(100);
    frames!.timers.fire(150);
    expect(l.follower.value.shown.value).toBeUndefined();
    l.dispose();
    expect(v.commands.some((c) => c.id.startsWith('lens.'))).toBe(false);
  });

  it('goes at a press, the wheel and Esc, and waits again', async () => {
    const { v, l, point, range } = await make();
    l.follower.value.show({ section: Prot, system: P, position: 100 });
    v.input.key({ key: 'Escape' });
    expect(range()).toBeUndefined();
    point(120);
    expect(range()).toBeUndefined();
    frames!.timers.fire(150);
    expect(range()).toEqual([105, 136]);
  });

  it('is on the keyboard cursor’s cell once it moved', async () => {
    const { v, range } = await make();
    v.selection.setCursor({ section: Prot, system: P, position: 150 });
    v.runCommand('cursor.next', {});
    v.schedule();
    frames!.flush();
    expect(range()).toEqual([136, 167]);
  });

  it('is at a finger held still and stays when it lifts: no click, nothing selected', async () => {
    const { v, range } = await make();
    const s = v.frame!.layout.sections[0];
    const y = s.tracks[1].box.y + 4;
    const touch = { pointerType: 'touch' };
    v.input.down(500, y, touch);
    frames!.timers.fire(400);
    expect(range()?.[1]).toBeGreaterThan(150);
    const was = range()!;
    v.input.move(600, y, touch);
    expect(range()![0]).toBeGreaterThan(was[0]);
    v.input.up();
    expect(v.input.click(600, y, touch)).toBe(false);
    frames!.timers.fire(150);
    // it stays where the finger left it, to be pinned; the next press anywhere is its end
    expect([range() !== undefined, lenses!.left.value]).toEqual([true, true]);
    expect(v.selection.value.value.location.parts).toEqual([]);
    v.input.down(100, y, touch);
    expect([range(), lenses!.left.value]).toEqual([undefined, false]);
    v.input.up();
  });

  it('pins one of the page as wide as one at the pointer, about what was read', async () => {
    const { l, at } = await make({ place: page() });
    at().viewer.resize(800);
    at().show({ section: Prot, system: P, position: 200 });
    expect(at().width.value).toBeUndefined();
    const pin = l.pin()!;
    expect(pin.width.value).toBe(384);
    expect(pin.shown.value).toMatchObject({ start: 185, end: 216, label: expect.any(String) });
    expect(pin.rangeText()).toBe('186–216');
  });
});
