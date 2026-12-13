/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { SeqCoreConfig } from '@molstar/seq-core/context';
import { createSeqSpec } from '@molstar/seq-core/lang';
import type { ExampleView } from '@molstar/seq-examples';
import { viewerItem } from '@molstar/seq-viewer/config';
import type { SeqViewerSpec } from '@molstar/seq-viewer/viewer-spec';

// Features › Folded sections (core's _spec "Render", Track groups, A folded section): three proteins, a section each,
// in a band of 92 px, as a host with a short band shows them: each section a line's height, two folded to their line
// and one open (its header line, ▾ and its name, then its tracks scrolled inside the line's height). Generic proteins: domains, a signal and letters each.

/** The band: 92 px (two lines, an open section's header line and its line's height), the sections stacked with no inset, gap or ruler rail (the host's compact band). */
export const FoldedBandConfig: NonNullable<SeqViewerSpec['config']> = [
  [viewerItem('canvas.height'), 92],
  [viewerItem('navigator.form'), 'none'],
  [SeqCoreConfig.render, { inset: 0, sectionGap: 0 }],
];

const Residues = 'ACDEFGHIKLMNPQRSTVWY';

/** A protein's letters, the same each run (a step through the residues by `seed`). */
function letters(n: number, seed: number): string {
  let s = '';
  let k = seed;
  for (let i = 0; i < n; i++) {
    k = (k * 1103515245 + 12345) % 2147483648;
    s += Residues[k % Residues.length];
  }
  return s;
}

const Proteins = [
  {
    id: 'alpha',
    name: 'Alpha',
    n: 120,
    folded: true,
    domains: [
      [4, 30, 'N-term'],
      [40, 88, 'Core'],
      [96, 116, 'Tail'],
    ],
  },
  {
    id: 'beta',
    name: 'Beta',
    n: 160,
    folded: false,
    domains: [
      [10, 70, 'Binding'],
      [90, 150, 'Catalytic'],
    ],
  },
  {
    id: 'gamma',
    name: 'Gamma',
    n: 90,
    folded: true,
    domains: [
      [0, 24, 'Signal'],
      [30, 84, 'Repeat'],
    ],
  },
] as const;

export const FoldedSectionsView: ExampleView = {
  dataset: 'features',
  id: 'folded-sections',
  title: 'Folded sections',
  summary:
    'Three proteins in a band of 92 px: Alpha and Gamma folded to one line (the name, the range in view and the item lit, then the domains in one lane), Beta open under its header line (▾ and its name). Press a ▸, or Enter on a line, to open a section; its ▾ or its menu’s Fold folds it.',
  build() {
    const b = createSeqSpec({ title: 'Folded sections' });
    const data = Proteins.map((p, k) => {
      const seq = b.data.sequence(p.id, { alphabet: 'protein', letters: letters(p.n, k + 1), name: p.name });
      const domains = b.data.ranges(`${p.id}-domains`, {
        target: seq,
        rows: {
          start: new Int32Array(p.domains.map((d) => d[0])),
          end: new Int32Array(p.domains.map((d) => d[1])),
          label: p.domains.map((d) => d[2]),
        },
      });
      const signal = b.data.values(`${p.id}-signal`, {
        target: seq,
        values: Float32Array.from({ length: p.n }, (_, i) => 0.5 + 0.45 * Math.sin((i + 7 * k) / 6)),
      });
      return { seq, domains, signal };
    });
    b.views.view('band', (v) =>
      Proteins.forEach((p, k) => {
        // a line's height whatever the fold: folded, the line; open, its tracks scroll inside it
        const s = v.section(p.id, { of: data[k].seq, height: 24, ...(p.folded ? { folded: true } : {}) });
        s.track('domains', { label: 'Domains' }, (t) => t.layer('l', { type: 'ranges', data: data[k].domains }));
        s.track('signal', { label: 'Signal' }, (t) => t.layer('l', { type: 'values', data: data[k].signal }));
        s.track('letters', {}, (t) => t.layer('l', { type: 'letters' }));
      }),
    );
    return b.build();
  },
};
