/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Node } from '@molstar/core/repr/tree';
import { SeqCoreConfig } from '@molstar/seq-core/context';
import { assembly, createSeqSpec, genome } from '@molstar/seq-core/lang';
import type { ExampleView } from '@molstar/seq-examples';
import { viewerItem } from '@molstar/seq-viewer/config';
import type { SeqViewer } from '@molstar/seq-viewer/viewer';
import type { SeqViewerSpec } from '@molstar/seq-viewer/viewer-spec';

// Features › Ring beside its region (core's _spec "Render", Section layouts, Beside): a whole genome's ring and the
// region it looks at in one short band, as a host with a short band shows them: a fake genome of 24 blocks as a small
// ring at the band's height (72 px), at the start of the linear section of three tracks that follows its window (its
// header line, a ruler, genes and repeats: 72 px in all).

/** The band: 72 px, no inset, no gap, no ruler rail (the host's compact band). */
export const BesideBandConfig: NonNullable<SeqViewerSpec['config']> = [
  [viewerItem('canvas.height'), 72],
  [viewerItem('navigator.form'), 'none'],
  [SeqCoreConfig.render, { inset: 0, sectionGap: 0 }],
];

export const BesideRing = '/views/band/genome';
export const BesideRegion = '/views/band/region';

/** The fake genome: 24 blocks from 240 Mb down to 32 Mb, by a fixed step. */
export const BesideBlocks = Array.from({ length: 24 }, (_, i) => ({
  name: `chr${i + 1}`,
  length: (240 - i * 9) * 1e6,
}));

/** Six items a block, the same each run (a step by `seed`): starts, ends, labels and their blocks' names. */
function items(n: number, size: number, seed: number) {
  const target: string[] = [];
  const start: number[] = [];
  const end: number[] = [];
  const label: string[] = [];
  let k = seed;
  for (const b of BesideBlocks)
    for (let i = 0; i < n; i++) {
      k = (k * 1103515245 + 12345) % 2147483648;
      const s = Math.floor(((i + (k % 1000) / 1000) / n) * (b.length - size));
      target.push(b.name);
      start.push(s);
      end.push(s + size);
      label.push(`${b.name}.${i + 1}`);
    }
  return { target, start, end, label };
}

/** A section's `follow` and `beside` set (the builder's `genome()` writes neither). */
function setParams(spec: Node, section: string, params: Record<string, unknown>): void {
  const view = spec.children!.find((c) => c.kind === 'views')!.children![0];
  const s = view.children!.find((c) => c.id === section)! as { params?: Node['params'] };
  s.params = { ...s.params, ...(params as Node['params']) };
}

/** The story's opening: the ring's window over the start of the third block (40 Mb of it). */
export function openRegion(viewer: SeqViewer): void {
  const at = BesideBlocks[0].length + BesideBlocks[1].length;
  viewer.view.setRange(BesideRing, at, at + 40e6);
}

export const RingBesideView: ExampleView = {
  dataset: 'features',
  id: 'ring-beside',
  title: 'Ring beside its region',
  summary:
    'A fake genome of 24 blocks as a small ring at the start of a band of 72 px, the region its window shows in three tracks after it. Press on the ring to move the region there, drag its arc to pan it, its ends to resize it.',
  build() {
    const b = createSeqSpec({ title: 'Ring beside its region' });
    const g = b.data.assembly('fake', assembly('Fake1', BesideBlocks));
    const genes = b.data.ranges('genes', { target: g, rows: items(6, 2e6, 1) } as never);
    const repeats = b.data.ranges('repeats', { target: g, rows: items(4, 6e6, 2) } as never);
    b.views.view('band', (v) => {
      genome(v, 'genome', g, { layout: 'rings' });
      genome(v, 'region', g, {}, (s) => {
        s.track('genes', { label: 'Genes', height: 13 }).layer('genes', { type: 'ranges', data: genes } as never);
        s.track('repeats', { label: 'Repeats', height: 13 }).layer('r', { type: 'ranges', data: repeats } as never);
      });
    });
    const spec = b.build();
    setParams(spec, 'genome', { beside: 'start' });
    setParams(spec, 'region', { follow: BesideRing });
    return spec;
  },
};
