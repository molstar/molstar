/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The way back from a host's focus (_spec/models.md "ViewModel", Home and Fitted; commands.md "Host link"), headless:
// two focuses then a clear give the first range and nothing is focused again; a hand's move between is kept, a resize
// is none; a focus lost moves nothing; `focus.cleared`; whether a section shows all it can.

import type { Node } from '@molstar/core/repr/tree';
import { createSeqSpec } from '@molstar/seq-core/lang';
import { type Location, location } from '@molstar/seq-core/query';
import { afterEach, describe, expect, it } from 'vitest';
import { DefaultViewerConfig, viewerItem } from '../config.js';
import { DefaultSeqViewerSpec } from '../default-spec.js';
import { type HostMap, linkHost, type LinkHostOptions } from '../link-host.js';
import { SpecModel } from '../models/spec.js';
import { ViewModel } from '../models/view.js';
import { createSeqViewer, type SeqViewer } from '../viewer.js';
import { type Frames, installFrames } from './frames.js';

const P = '/data/p';
const S = '/views/main/p';

function spec(): Node {
  const b = createSeqSpec({ title: 'home' });
  const p = b.data.sequence('p', { alphabet: 'protein', letters: 'MEEPQSDPSV'.repeat(40) });
  b.views.view('main', (v) => v.section('p', { of: p }).track('letters').layer('l', { type: 'letters' }));
  return b.build();
}

type Span = readonly [number, number];
const map: HostMap<Span> = {
  toHost: (loc: Location) => {
    const r = loc.parts.find((p) => p.system === P)?.ranges;
    return { target: r?.length ? [r[0], r[1]] : null };
  },
  fromHost: (t) => location({ parts: [{ system: P, ranges: [t[0], t[1]] }] }),
  same: (a, b) => a[0] === b[0] && a[1] === b[1],
};

let frames: Frames | undefined;
let viewer: SeqViewer | undefined;

afterEach(() => {
  viewer?.retire();
  viewer = undefined;
  frames?.restore();
  frames = undefined;
});

async function make(config: [unknown, unknown][] = []) {
  frames = installFrames();
  viewer = createSeqViewer({ ...DefaultSeqViewerSpec(), ui: undefined, config: config as never[] });
  await viewer.load(spec());
  viewer.resize(1000);
  await viewer.settle();
  frames.flush();
  return viewer;
}

/** A host that focuses what it is told, as a structure viewer does (its focus comes back at once). */
function host(v: SeqViewer) {
  const told: Span[] = [];
  const fns = new Set<(t: Span | null, lost?: boolean) => void>();
  const focus = (t: Span | null, lost?: boolean) => {
    for (const f of fns) f(t, lost);
  };
  const link = (options: LinkHostOptions = {}) =>
    linkHost<Span>(
      v,
      {
        highlight() {},
        select() {},
        focus(t) {
          told.push(t);
          focus(t);
        },
        onFocus(fn) {
          fns.add(fn);
          return () => void fns.delete(fn);
        },
      },
      map,
      options,
    );
  return { told, focus, link };
}

const range = (v: SeqViewer) => {
  const r = v.view.get(S)!;
  return [r.start, r.end];
};

describe('a host’s focus cleared', () => {
  it('two focuses, then a clear: the first range, and Back focuses nothing again', async () => {
    const v = await make();
    v.view.setRange(S, 100, 300);
    const h = host(v);
    h.link();
    h.focus([150, 151]);
    h.focus([350, 351]);
    expect(range(v)).not.toEqual([100, 300]);
    h.focus(null);
    expect(range(v)).toEqual([100, 300]);
    expect(v.view.history.value).toEqual({ back: 0, forward: 0 });
    expect(v.view.lastJump).toMatchObject({ kind: 'back', location: undefined });
    v.view.back();
    v.view.forward();
    expect(range(v)).toEqual([100, 300]);
    expect(h.told).toEqual([]);
  });

  it('a hand’s move between the focus and its clear is kept; one between two focuses is what the clear returns to', async () => {
    const v = await make();
    const h = host(v);
    h.link();
    h.focus([150, 151]);
    v.view.pan(S, 5);
    const moved = range(v);
    h.focus(null);
    expect(range(v)).toEqual(moved);
    h.focus([350, 351]);
    h.focus(null);
    expect(range(v)).toEqual(moved);
    // the whole asked for since is a hand's too
    h.focus([350, 351]);
    v.view.setRange(S, 0, 50);
    v.runCommand('view.fit', { section: S });
    h.focus(null);
    expect(range(v)).toEqual([0, 400]);
  });

  it('a resize, a reveal of the host’s and a pan that moves nothing are no hand', async () => {
    const v = await make();
    v.view.setRange(S, 0, 200);
    const h = host(v);
    h.link();
    h.focus([1, 2]);
    v.view.pan(S, -50);
    v.resize(700);
    v.view.automatic(() => v.addresses.revealLocation(map.fromHost([390, 391])));
    h.focus(null);
    expect(range(v)).toEqual([0, 200]);
    // the reveal's step goes with the focus's
    expect(v.view.history.value.back).toBe(0);
  });

  it('a zoom at its limit, off by a rounding, is no hand', async () => {
    const v = await make();
    const h = host(v);
    h.link();
    h.focus([150, 151]);
    const [a, b] = range(v);
    v.view.setRange(S, a, b - 1e-9);
    h.focus(null);
    expect(range(v)).toEqual([0, 400]);
  });

  it('a focus lost moves nothing, then or at the next clear', async () => {
    const v = await make();
    const h = host(v);
    h.link();
    h.focus([150, 151]);
    const at = range(v);
    h.focus(null, true);
    h.focus(null);
    expect(range(v)).toEqual(at);
  });

  it('a focus made here and told to the host returns to the view before it', async () => {
    const v = await make();
    v.view.setRange(S, 100, 300);
    const h = host(v);
    h.link();
    v.addresses.focusLocation(map.fromHost([150, 160]));
    expect(h.told).toEqual([[150, 160]]);
    h.focus(null);
    expect(range(v)).toEqual([100, 300]);
    expect(h.told.length).toBe(1);
  });

  it('two links: the clear of the one the focus left does nothing; a link made again still returns', async () => {
    const v = await make();
    const a = host(v);
    const b = host(v);
    // each told of its own focuses alone, as two structures' links are
    const offA = a.link({ focus: 'in' });
    b.link({ focus: 'in' });
    a.focus([150, 151]);
    b.focus([350, 351]);
    const at = range(v);
    a.focus(null);
    expect(range(v)).toEqual(at);
    b.focus(null);
    expect(range(v)).toEqual([0, 400]);
    a.focus([150, 151]);
    offA();
    expect(range(v)).not.toEqual([0, 400]);
    a.link();
    a.focus(null);
    expect(range(v)).toEqual([0, 400]);
  });

  it('`focus.cleared`: `fit` the whole with Back to the view before, `keep` nothing', async () => {
    let v = await make([[viewerItem('focus.cleared'), 'fit']]);
    v.view.setRange(S, 100, 300);
    let h = host(v);
    h.link();
    h.focus([150, 151]);
    h.focus(null);
    expect(range(v)).toEqual([0, 400]);
    v.view.back();
    expect(range(v)).toEqual([100, 300]);
    expect(h.told).toEqual([]);
    v.retire();
    frames!.restore();
    v = await make([[viewerItem('focus.cleared'), 'keep']]);
    h = host(v);
    h.link();
    h.focus([150, 151]);
    const at = range(v);
    h.focus(null);
    expect(range(v)).toEqual(at);
  });

  it('a full history: the focuses’ steps go, the older ones stay', async () => {
    const v = await make([[viewerItem('view.historyLimit'), 3]]);
    for (const s of [0, 50, 100, 150]) v.view.jump(() => v.view.setRange(S, s, s + 100));
    const h = host(v);
    h.link();
    h.focus([350, 351]);
    h.focus(null);
    expect(range(v)).toEqual([150, 250]);
    v.view.back();
    expect(range(v)).toEqual([100, 200]);
  });
});

describe('whether a section shows all it can', () => {
  it('follows zooms and fits, not resizes', async () => {
    const v = await make();
    const fitted = v.view.fitted(S);
    const seen: (boolean | undefined)[] = [];
    fitted.listen((f) => seen.push(f));
    expect(fitted.value).toBe(true);
    v.resize(700);
    v.view.zoom(S, 2);
    v.view.zoom(S, 0.1);
    v.view.setRange(S, 10, 60);
    v.runCommand('view.fit', { section: S });
    expect(seen).toEqual([false, true, false, true]);
    expect(v.view.fitted('/views/main/none').value).toBeUndefined();
  });

  it('a follower’s is its leader’s; detached it is not fitted', () => {
    const b = createSeqSpec();
    const p = b.data.sequence('p', { alphabet: 'protein', letters: 'MEEPQSDPSV'.repeat(10) });
    const q = b.data.sequence('q', { alphabet: 'protein', letters: 'MEEPQSDPSV'.repeat(10) });
    b.data.map('m', { from: p, to: q, segments: [{ from: [0, 100], to: [0, 100] }] } as never);
    b.views.view('main', (v) => {
      const a = v.section('a', { of: p });
      a.track('l').layer('l', { type: 'letters' });
      v.section('b', { of: q, follow: a } as never)
        .track('l')
        .layer('l', { type: 'letters' });
    });
    const m = new SpecModel(b.build());
    const view = new ViewModel(m, { ...DefaultViewerConfig, follow: { followerMoves: 'detach', cyclicArc: 'wrap' } });
    const [A, B] = view.resolved.value!.sections.map((s) => s.address);
    for (const s of [A, B]) view.setWidth(s, 500);
    expect(view.isFollowing(B)).toBe(true);
    expect([view.fitted(A).value, view.fitted(B).value]).toEqual([true, true]);
    view.setRange(A, 10, 40);
    expect([view.fitted(A).value, view.fitted(B).value]).toEqual([false, false]);
    view.fit(A);
    view.pan(B, 5);
    expect([view.fitted(A).value, view.fitted(B).value]).toEqual([true, false]);
    view.fit(B);
    expect(view.fitted(B).value).toBe(true);
  });
});
