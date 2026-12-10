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
import type { FormatRuntime, RegionAnswer, RegionRequest } from '@molstar/seq-core/data';
import type { SeqViewerSpec } from '@molstar/seq-viewer/viewer-spec';

// Features › Ring beside its region (core's _spec "Render", Section layouts, Beside): a whole genome's ring and the
// region it looks at in one short band, as a host with a short band shows them: a fake genome of 24 blocks as a small
// ring at the band's height (72 px), at the start of the linear section of three tracks that follows its window (its
// header line, a ruler, genes and a density: 72 px in all).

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

/** The density's source format: generated on each read (no file), its runtime listed by the view's `registry`. */
const DensityFormat = 'seq-beside-density';

/** The density's level at `x` of block `j`, 0 to 1: two waves, the same each run. */
const level = (j: number, x: number) => 0.5 + 0.32 * Math.sin(x / 2.1e7 + j) + 0.12 * Math.sin(x / 3.7e6 + 2 * j);

/** Its bin widths: 1 and the powers of 4 to 4^13 (67 Mb). */
const DensityLevels = Array.from({ length: 14 }, (_, i) => 4 ** i);

/** The density's runtime: a block's values by region, a bin's the level at its middle. */
const DensityRuntime: FormatRuntime = {
  name: DensityFormat,
  formats: [DensityFormat],
  async open() {
    return {
      coverage: {
        systems: BesideBlocks.map((b) => ({ name: b.name, length: b.length })),
        shapes: BesideBlocks.map((b) => ({ system: b.name, shape: 'values' as const })),
        levels: DensityLevels,
      },
      async read(r: RegionRequest): Promise<RegionAnswer> {
        const j = BesideBlocks.findIndex((b) => b.name === r.system);
        const length = j < 0 ? 0 : BesideBlocks[j].length;
        const from = Math.floor(Math.max(0, r.start) / r.level) * r.level;
        const n = Math.max(0, Math.ceil(Math.min(r.end, length) / r.level) - from / r.level);
        if (r.level === 1) {
          const value = new Float32Array(n);
          for (let i = 0; i < n; i++) value[i] = level(j, from + i);
          return { ok: true, tables: { values: { form: 'positions', start: from, value } } };
        }
        const mean = new Float32Array(n);
        const count = new Float32Array(n);
        for (let i = 0; i < n; i++) {
          const a = from + i * r.level;
          const b = Math.min(length, a + r.level);
          mean[i] = level(j, (a + b) / 2);
          count[i] = b - a;
        }
        return { ok: true, tables: { values: { form: 'bins', start: from, min: mean, max: mean, mean, count } } };
      },
      dispose() {},
    };
  },
};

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
    const source = b.data.source('density-source', { format: DensityFormat, uri: 'generated:density' } as never);
    const density = b.data.values('density', { target: g, source });
    b.views.view('band', (v) => {
      genome(v, 'genome', g, { layout: 'rings' });
      genome(v, 'region', g, {}, (s) => {
        s.track('genes', { label: 'Genes', height: 13 }).layer('genes', { type: 'ranges', data: genes } as never);
        s.track('density', { label: 'Density', height: 13 }).layer('d', { type: 'values', data: density } as never);
      });
    });
    const spec = b.build();
    setParams(spec, 'genome', { beside: 'start' });
    setParams(spec, 'region', { follow: BesideRing });
    return spec;
  },
  registry: () => [{ kind: 'format-runtime', runtime: DensityRuntime }],
};
