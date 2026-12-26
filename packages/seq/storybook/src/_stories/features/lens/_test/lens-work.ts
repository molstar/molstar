/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { createSeqSpec } from '@molstar/seq-core/lang';
import { viewerItem } from '@molstar/seq-viewer/config';
import { DefaultSeqViewerSpec } from '@molstar/seq-viewer/default-spec';
import { createLenses, type Lenses } from '@molstar/seq-viewer/lens';
import { createSeqViewer, type SeqViewer } from '@molstar/seq-viewer/viewer';
import { cellPoint } from '../../selection/compose.js';

// A chain with a lens under its pointer, headless, for the allocation and the timing cases (the viewer's _spec, Lenses).

const Aa = 'ACDEFGHIKLMNPQRSTVWY';

export interface LensBench {
  readonly viewer: SeqViewer;
  readonly lenses: Lenses;
  /** Every viewer drawn once: the first, the follower, the pins. */
  draw(): void;
  end(): void;
}

/** A chain of `n` residues with a ruler, letters, helices and an exposure, its lens on, and `pins` pinned. */
export async function openLens(n: number, pins = 0, values = false): Promise<LensBench> {
  const b = createSeqSpec({ title: 'a lens' });
  const p = b.data.sequence('p', {
    alphabet: 'protein',
    letters: Array.from({ length: n }, (_, i) => Aa[(i * 7) % 20]).join(''),
  });
  const helices = Math.floor(n / 25);
  const helix = b.data.ranges('helix', {
    target: p,
    rows: {
      start: Array.from({ length: helices }, (_, i) => i * 25 + 3),
      end: Array.from({ length: helices }, (_, i) => i * 25 + 18),
    },
  } as never);
  const exposure = b.data.values('exposure', {
    target: p,
    values: Array.from({ length: n }, (_, i) => (i * 13) % 100),
  } as never);
  b.views.view('main', (v) => {
    const s = v.section('p', { of: p });
    s.track('ruler').layer('l', { type: 'ruler' });
    s.track('letters').layer('l', { type: 'letters' });
    s.track('helix').layer('l', { type: 'ranges', data: helix } as never);
    s.track('exposure').layer('l', { type: 'values', data: exposure } as never);
  });
  const viewer = createSeqViewer({
    ...DefaultSeqViewerSpec(),
    ui: undefined,
    config: [
      [viewerItem('lens.showMs'), 0],
      [viewerItem('hover.card'), false],
    ],
  });
  await viewer.load(b.build());
  viewer.resize(1200);
  await viewer.settle();
  const lenses = createLenses(viewer, values ? { values: {} } : {});
  const draw = () => {
    viewer.draw();
    lenses.follower.value.viewer.draw();
    for (const l of lenses.pins.value) l.viewer.draw();
  };
  for (let i = 0; i < pins; i++) {
    lenses.follower.value.show({
      section: '/views/main/p',
      system: '/data/p',
      position: Math.floor((n * (i + 1)) / 6),
    });
    await lenses.follower.value.viewer.settle();
    lenses.pin();
  }
  viewer.input.move(...cellPoint(viewer, 0, 3, n >> 1));
  await lenses.follower.value.viewer.settle();
  draw();
  return {
    viewer,
    lenses,
    draw,
    end() {
      lenses.dispose();
      viewer.retire();
    },
  };
}
