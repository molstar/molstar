/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { SeqViewer } from '@molstar/seq-viewer/viewer';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { openExample } from '../../../examples/_test/draw-checks.js';
import { FoldedBandConfig, FoldedSectionsView } from '../view.js';

// Features › Folded sections, headless on a fake clock, composed as its story composes it (the view, the band's
// config): the band of 92 px holding two lines and the open section under its header line, a fold and an opening by the commands the menu
// and the chevron run, and the export drawing the lines and the header line without chevrons. The layout's own tests are
// `core/src/render/_test/section-line.test.ts`; the viewer's `viewer/src/_test/section-fold.test.ts`.

let viewer: SeqViewer | undefined;

afterEach(() => {
  viewer?.retire();
  viewer = undefined;
  vi.useRealTimers();
});

async function open(): Promise<SeqViewer> {
  viewer = await openExample(FoldedSectionsView, { delayMs: 0, config: FoldedBandConfig });
  viewer.resize(720);
  await vi.advanceTimersByTimeAsync(100);
  viewer.draw();
  return viewer;
}

const lines = (v: SeqViewer) =>
  v.frame!.layout.sections.map((s) => [s.section.address.split('/').pop(), s.y, s.height, s.line?.name ?? 'open']);

describe('Features › Folded sections', () => {
  it('Short band: Alpha and Gamma one line each, Beta open under its header line in a line’s height: 92 px in all', async () => {
    const v = await open();
    expect(v.frame!.layout.issues.filter((i) => i.severity === 'error')).toEqual([]);
    expect(lines(v)).toEqual([
      ['alpha', 0, 24, 'Alpha'],
      ['beta', 24, 44, 'open'],
      ['gamma', 68, 24, 'Gamma'],
    ]);
    expect(v.frame!.layout.height).toBe(92);
    // Beta open under its header line: ▾ and its name, the one its folded line would show
    const beta = v.frame!.layout.sections[1];
    expect(beta.header?.fold).toMatchObject({ chevron: true, name: 'Beta' });
    const alpha = v.frame!.layout.sections[0];
    // its line: the domains in one lane under the header
    expect(alpha.tracks.map((t) => t.track.layers.map((l) => l.params.lanes))).toEqual([['one']]);
    expect(alpha.line!.rest).toBe(' · 1–120');
  });

  it('a fold and an opening by the commands the menu and the chevron run: the open one under its header line', async () => {
    const v = await open();
    await v.execute('section.fold', { section: '/views/band/beta', folded: true });
    await v.execute('section.fold', { section: '/views/band/gamma', folded: false });
    await vi.advanceTimersByTimeAsync(100);
    v.draw();
    expect(lines(v).map((l) => l[3])).toEqual(['Alpha', 'Beta', 'open']);
    expect(lines(v).map((l) => l[2])).toEqual([24, 24, 44]);
  });

  it('the export draws the lines as the viewer shows them, without their chevrons', async () => {
    const v = await open();
    const svg = (await v.renderSvg({ size: { width: 720, height: 'auto' } })).svg;
    expect(svg).toContain('Alpha');
    expect(svg).toContain('Gamma');
    expect(svg).not.toContain('▸');
    // Beta's header line: its name, no ▾
    expect(svg).toContain('>Beta<');
    expect(svg).not.toContain('▾');
  });
});
