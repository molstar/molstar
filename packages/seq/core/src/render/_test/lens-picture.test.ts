/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A lens's picture (_spec/render-layout.md "Render", Lens): the section's own tracks on the place's axis, those with a
// second axis or an end elsewhere left out, its layers named as the view under it names them.

import { createSeqSpec } from '@molstar/seq-core/lang';
import { resolveSpec } from '@molstar/seq-core/resolve';
import { resolveViews } from '@molstar/seq-core/view';
import { describe, expect, it } from 'vitest';
import { DefaultRenderConfig } from '../config.js';
import { type LensPicture, lensTracks, resolveLensPicture, TracksLensPicture } from '../lens-picture.js';
import { nodeAt } from '../navigator-parts.js';

const S = '/views/v/s';

function make(letters: boolean) {
  const b = createSeqSpec();
  const p = b.data.sequence('p', { alphabet: 'protein', letters: 'ACDE'.repeat(25) });
  const helix = b.data.ranges('helix', { target: p, rows: { start: [10], end: [60] } } as never);
  const contacts = b.data.pairs('contacts', {
    a: p,
    rows: { a_start: [3], a_end: [4], b_start: [80], b_end: [81] },
  } as never);
  b.views.view('v', (v) => {
    const s = v.section('s', { of: p, range: [5, 90], direction: 'reversed' } as never);
    s.track('ruler').layer('r', { type: 'ruler' });
    if (letters) s.track('letters').layer('l', { type: 'letters' });
    s.track('contacts').layer('c', { type: 'pairs', data: contacts } as never);
    if (letters) s.track('helix').layer('h', { type: 'ranges', data: helix } as never);
  });
  const model = resolveSpec(b.build());
  const view = resolveViews(model)[0];
  const section = view.sections[0];
  const ctx = {
    model,
    view,
    section,
    sectionNode: nodeAt(model.spec, S),
    system: '/data/p',
    tracks: lensTracks(model, section),
    hasLetters: letters,
    config: DefaultRenderConfig,
  };
  return { ctx, section };
}

describe('a lens’s picture', () => {
  it('is the ruler, the letters and the tracks a line can hold, on the section’s axis', () => {
    const { ctx, section } = make(true);
    expect(ctx.tracks.map((t) => t.address)).toEqual([`${S}/helix`]);
    const r = resolveLensPicture([TracksLensPicture], ctx, '/views/v/lens')!;
    expect([...r.tracks.values()]).toEqual([`${S}/ruler`, `${S}/letters`, `${S}/helix`]);
    expect(r.section.axis).toBe(section.axis);
    expect(r.section.layout).toBe('tracks');
    expect(r.viewKey(`${r.section.address}/t2/h`)).toBe(`${S}/helix/h`);
    expect(r.viewKey('/elsewhere')).toBe('/elsewhere');
  });

  it('is none where there is neither a letter nor a track, or where a picture says so', () => {
    const { ctx } = make(false);
    expect(ctx.tracks).toEqual([]);
    expect(resolveLensPicture([TracksLensPicture], ctx, '/views/v/lens')).toBeUndefined();
    const none: LensPicture = { name: 'lab:none', picture: () => null };
    expect(resolveLensPicture([none, TracksLensPicture], make(true).ctx, '/views/v/lens')).toBeUndefined();
  });
});
