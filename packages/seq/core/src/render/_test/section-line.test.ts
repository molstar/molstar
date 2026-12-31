/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A section folded to one line (_spec/render-tracks.md "Render", Track groups, A folded section; EC-103's form for a whole
// section): F1, one row of `section.line` px whose header (the chevron, the name, the range in view, the lit item) is drawn
// inline over its data, its band its first summarized track in one lane (a values track as a strip); F2, its height fixed
// (two folded sections `2 × 24` px). Text folds as tracks do; a ring is drawn open and says so once; an export draws no
// chevron.

import type { Node } from '@molstar/core/repr/tree';
import { createSeqSpec } from '@molstar/seq-core/lang';
import { describe, expect, it } from 'vitest';
import { DefaultRenderConfig } from '../config.js';
import type { DrawLists } from '../draw-lists.js';
import { exportSvg } from '../export.js';
import { hitView } from '../index.js';
import { loadGroups } from '../groups-hooks.js';
import { lanesHeight } from '../sizing.js';
import { settle } from './helpers.js';

const Letters = 'MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWF';
const Size = { width: 640, height: 400 };
const config = DefaultRenderConfig;

/** Three sections of one protein: `features` (letters, then domains), `signal` (values), `more` (letters, domains). */
function spec(folded: Partial<Record<'features' | 'signal' | 'more', boolean>> = {}, more = 'tracks'): Node {
  const b = createSeqSpec({ title: 'lines' });
  const p = b.data.sequence('p', { alphabet: 'protein', letters: Letters, name: 'Alpha' });
  const domains = b.data.ranges('domains', {
    target: p,
    rows: { start: new Int32Array([0, 10, 30]), end: new Int32Array([8, 28, 50]), label: ['TAD', 'PRD', 'DBD'] },
  });
  const values = b.data.values('values', {
    target: p,
    values: Float32Array.from({ length: Letters.length }, (_, i) => 0.5 + 0.5 * Math.sin(i / 4)),
  });
  const at = (id: 'features' | 'signal' | 'more') => (folded[id] !== undefined ? { folded: folded[id] } : {});
  b.views.view('v', (v) => {
    const f = v.section('features', { of: p, ...at('features') });
    f.track('letters', {}, (t) => t.layer('l', { type: 'letters' }));
    f.track('domains', { label: 'Domains' }, (t) => t.layer('l', { type: 'ranges', data: domains }));
    const s = v.section('signal', { of: p, ...at('signal') });
    s.track('values', { label: 'Signal' }, (t) => t.layer('l', { type: 'values', data: values }));
    const m = v.section('more', { of: p, layout: more, ...at('more') } as never);
    m.track('letters', {}, (t) => t.layer('l', { type: 'letters' }));
    m.track('domains', { label: 'Domains' }, (t) => t.layer('l', { type: 'ranges', data: domains }));
  });
  return b.build();
}

const texts = (lists: DrawLists) => {
  const t = lists.passes.labels.texts;
  return Array.from({ length: t.n }, (_, i) => lists.string(t.str[i]));
};

describe('a section folded to one line', () => {
  it('F1: one row of `section.line` px, its header inline over the data (chevron, name, range, lit item), its first summarized track in one lane', async () => {
    const s = await settle(spec({ features: true }));
    const f = await s.frame({ size: Size, lit: { '/views/v/features': 'PRD' } });
    const [features, signal] = f.layout.sections;
    // one band: the domains' layer in its summary form (the letters have none), centred in the line
    expect(features.tracks.map((t) => t.track.address)).toEqual(['/views/v/features#line']);
    expect(features.tracks[0].track.layers.map((l) => [l.address, l.params.lanes])).toEqual([
      ['/views/v/features/domains/l#summary', 'one'],
    ]);
    expect(features.tracks[0].well.height).toBe(config.section.line);
    expect(features.tracks[0].box.height).toBe(lanesHeight(1, config));
    expect(features.height).toBe(24);
    // no section header line, no track label, no direction mark: the line's header is over the data
    expect(features.header).toBeUndefined();
    expect(features.tracks[0].labelText).toBe('');
    const line = features.line!;
    expect(line.box.x).toBe(features.tracks[0].box.x);
    expect([line.name, line.rest]).toEqual(['Alpha', ' · 1–54 · PRD']);
    expect(line.chevron).toBe(true);
    const drawn = texts(f.lists);
    expect(drawn).toEqual(expect.arrayContaining(['Alpha', ' · 1–54 · PRD']));
    // the hit: the chevron folds, the rest is the section's header (its menu, its keys); past the text the data's
    const y = line.box.y + 12;
    const hit = (x: number) => hitView(f.layout, x, y);
    // (the chevron after the name)
    expect(line.cx).toBe(line.x + line.nameWidth);
    expect(hit(line.cx + 6)).toMatchObject({ target: 'section-fold', layer: '/views/v/features' });
    expect(hit(line.x + 2)?.target).toBe('section-header');
    expect(hit(line.backdrop.x + line.backdrop.width + 40)?.target ?? 'data').not.toMatch(/^section/);
    // the open section after it keeps its gap
    expect(signal.y - (features.y + features.height)).toBe(config.sectionGap);
  });

  it('F2: its height fixed while folded: two folded sections stack in `2 × 24` px; a values track as a strip', async () => {
    const s = await settle(spec({ features: true, signal: true }));
    const f = await s.frame({ size: Size });
    const [features, signal] = f.layout.sections;
    expect(signal.y + signal.height - features.y).toBe(48);
    expect(signal.tracks[0].track.layers.map((l) => l.address)).toEqual(['/views/v/signal/values/l#summary']);
    expect(signal.tracks[0].box.height).toBe(config.group.summary.stripPx);
    expect(signal.tracks[0].well.height).toBe(24);
    // the range follows the window
    const g = await s.frame({ size: Size, viewports: { '/views/v/signal': { start: 10, end: 20 } } });
    expect(g.layout.sections[1].line!.rest).toBe(' · 11–20');
  });

  it('the fold is the viewport’s (session state) over the spec’s `folded`; text folds as tracks, a ring is drawn open and says so once', async () => {
    await loadGroups();
    const s = await settle(spec({ more: true }, 'text'));
    const open = await s.frame({ size: Size, viewports: { '/views/v/more': { start: 0, end: 54, folded: false } } });
    expect(open.layout.sections[2].line).toBeUndefined();
    const f = await s.frame({ size: Size });
    expect(f.layout.sections[2].layout.name).toBe('tracks');
    expect(f.layout.sections[2].height).toBe(24);
    const viewports = { '/views/v/features': { start: 0, end: 54, folded: true } };
    expect((await s.frame({ size: Size, viewports })).layout.sections[0].height).toBe(24);
    const r = await settle(spec({ more: true }, 'rings'));
    const ring = await r.frame({ size: Size });
    expect(ring.layout.sections[2].line).toBeUndefined();
    expect(ring.layout.issues.filter((i) => i.code === 'seq.render.section.fold').length).toBe(1);
  });

  it('an export draws its line with no chevron', async () => {
    const out = await exportSvg(spec({ features: true }), { size: { width: 640, height: 'auto' } });
    expect(out.svg).toContain('Alpha');
    expect(out.svg).not.toContain('▸');
    expect(out.svg).not.toContain('TAD');
  });
});

describe('the track a folded section’s line draws: its `summary`', () => {
  /** A folded section: a looks band first, then a values track, a group's ranges track, its letters. */
  function named(summary?: string): Node {
    const b = createSeqSpec({ title: 'summary' });
    const p = b.data.sequence('p', { alphabet: 'protein', letters: Letters, name: 'Alpha' });
    const looks = b.data.ranges('looks', { target: p, rows: { start: new Int32Array([4]), end: new Int32Array([5]) } });
    const domains = b.data.ranges('domains', {
      target: p,
      rows: { start: new Int32Array([0, 10]), end: new Int32Array([8, 28]) },
    });
    const values = b.data.values('values', { target: p, values: Float32Array.from(Letters, (_, i) => i) });
    b.views.view('v', (v) => {
      const s = v.section('res', { of: p, folded: true, ...(summary ? { summary } : {}) });
      s.track('looks', {}, (t) => t.layer('l', { type: 'ranges', data: looks }));
      s.track('conf', {}, (t) => t.layer('l', { type: 'values', data: values }));
      s.group('g', {}).track('dom', {}, (t) => t.layer('l', { type: 'ranges', data: domains }));
      s.track('letters', {}, (t) => t.layer('l', { type: 'letters' }));
    });
    return b.build();
  }
  const band = async (summary?: string) => {
    const f = await (await settle(named(summary))).frame({ size: Size });
    const res = f.layout.sections[0];
    expect(res.height).toBe(config.section.line);
    return res.tracks[0].track.layers.map((l) => l.address);
  };

  it('absent or `auto`: the first shown track with a summary form; else the track it names, a group’s too', async () => {
    expect(await band()).toEqual(['/views/v/res/looks/l#summary']);
    expect(await band('auto')).toEqual(['/views/v/res/looks/l#summary']);
    expect(await band('conf')).toEqual(['/views/v/res/conf/l#summary']);
    expect(await band('g/dom')).toEqual(['/views/v/res/g/dom/l#summary']);
  });

  it('a named track with no summary form: an empty row, not another track', async () => {
    expect(await band('letters')).toEqual([]);
  });
});

describe('an open section a reader can fold: its header line, ▾ and its name', () => {
  it('beside a folded section an open one draws its line, ▾ and the name its folded line shows; its chevron folds it', async () => {
    const s = await settle(spec({ features: true }));
    const f = await s.frame({ size: Size });
    const [, signal, more] = f.layout.sections;
    for (const open of [signal, more]) {
      const h = open.header!;
      expect(h.fold).toMatchObject({ chevron: true, name: 'Alpha' });
      // the tracks below it
      expect(open.tracks[0].well.y).toBeGreaterThanOrEqual(h.line.y + config.header.sectionPx);
    }
    expect(texts(f.lists).filter((t) => t === 'Alpha').length).toBe(3);
    const h = signal.header!;
    const y = h.line.y + h.line.height / 2;
    expect(hitView(f.layout, h.fold!.cx + 4, y)).toMatchObject({ target: 'section-fold', layer: '/views/v/signal' });
    expect(hitView(f.layout, h.fold!.x + 2, y)).toMatchObject({ target: 'section-header', layer: '/views/v/signal' });
  });

  it('a view with no fold and no `folded` draws none; `section.header: none` wins; its own `folded` makes it foldable, text too', async () => {
    const none = await (await settle(spec())).frame({ size: Size });
    expect(none.layout.sections.map((x) => x.header)).toEqual([undefined, undefined, undefined]);
    const off = await (await settle(spec({ features: true }), [], { section: { header: 'none' } })).frame({
      size: Size,
    });
    expect(off.layout.sections.map((x) => x.header)).toEqual([undefined, undefined, undefined]);
    // `folded: false`: open, foldable (a text section draws the line over its lines)
    const t = await (await settle(spec({ more: false }, 'text'))).frame({ size: Size });
    const [features, , more] = t.layout.sections;
    expect(features.header).toBeUndefined();
    expect(more.layout.name).toBe('text');
    expect(more.header?.fold?.name).toBe('Alpha');
    expect(more.header?.fold?.chevron).toBe(true);
    const y = more.header!.line.y + more.header!.line.height / 2;
    expect(hitView(t.layout, more.header!.fold!.cx + 4, y)).toMatchObject({
      target: 'section-fold',
      layer: '/views/v/more',
    });
  });

  it('an export draws no ▾ and keeps the name', async () => {
    const out = await exportSvg(spec({ features: true }), { size: { width: 640, height: 'auto' } });
    expect(out.svg).not.toContain('▾');
    expect(out.svg.split('>Alpha<').length - 1).toBe(3);
  });
});
