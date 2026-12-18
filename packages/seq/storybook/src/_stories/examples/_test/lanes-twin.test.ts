/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canvas and the SVG of one spec lay their lanes out alike (core _spec/README.md "Render", Lanes and Hits): every
// view of the examples (the stories' specs), opened as its story composes it and settled on the fake clock, its every
// item in the lane its SVG export puts it in. The canvas lays out as the data arrives (its lanes sticky), the export
// once it has all of it: at rest an item packed first (a canonical transcript) arrived late takes the packing order's
// lane, as the export's. The quick lane holds TP53's GFF3 transcripts, read a page at a time (its canonical transcript
// first in its gene's stack in both). Each story answers after its own delays (`'staggered'`).

import { loadBridges } from '@molstar/seq-core/render/bridge-load';
import { loadGenome } from '@molstar/seq-core/resolve';
import {
  AcrossViews,
  type ExampleView,
  ExampleViews,
  GenomeFormatsViews,
  RegionReadsViews,
} from '@molstar/seq-examples';
import type { RangesLay } from '@molstar/seq-core/render';
import type { SeqViewer } from '@molstar/seq-viewer/viewer';
import { afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { GenomeViews } from '../../features/genome/views.js';
import { everyLane } from '../../features/genome-formats/names.js';
import { openExample } from './draw-checks.js';
import { lanesTwin } from './lanes-twin.js';

/** The views the sweep leaves out, each with why. */
const Skipped: ReadonlyMap<string, string> = new Map([
  ['vcf-zoom-in', 'its variants come after a zoom in (the story’s point): until then its band says so, no lane'],
]);

/** The views whose export lays out another window of a layer's section than the canvas shows, each with why. */
const Vacuous: ReadonlyMap<string, string> = new Map([
  ...['genomes/by-name', 'genomes/names', 'genomes/liftover', 'genome/bed-over-rows', 'across/across-liftover'].map(
    (id) =>
      [id, 'the export shows another window of the section than the canvas: no item in both (a followup)'] as const,
  ),
  [
    'genome/dense-readout',
    'a ring over a genome holds a lay a chromosome under one layer key, the canvas’s chr1 and the export’s the last ' +
      'chromosome: no item in both; its layers are dense strips besides (no lane drawn)',
  ],
]);

const Views: readonly ExampleView[] = [...ExampleViews, ...GenomeViews, ...RegionReadsViews, ...AcrossViews].filter(
  (v) => !Skipped.has(v.id),
);

let viewer: SeqViewer | undefined;

beforeAll(async () => {
  await loadGenome();
  await loadBridges();
  await import('@molstar/seq-viewer/bridge-view');
});

afterEach(() => {
  viewer?.retire();
  viewer = undefined;
  vi.useRealTimers();
});

describe('the canvas and the SVG of a settled view: each item in one lane', () => {
  it('GFF3 TP53: its transcripts, read a page at a time, in the SVG’s lanes; TP53-201 first in its gene’s stack', async () => {
    const view = GenomeFormatsViews.find((v) => v.id === 'gff-tp53')!;
    viewer = await openExample(view, { fixtures: true, delayMs: 150, wait: 5000, awaitOpens: 'opens' });
    const r = await lanesTwin(viewer, view.id);
    expect(r.wrong).toEqual([]);
    expect(r.compared).toBeGreaterThan(20);
    const tx = viewer.frame!.layout.sections[0].tracks.find((t) => t.track.label === 'Transcripts')!.layers[0]
      .lay as RangesLay;
    const at = Array.from(tx.keys).indexOf('transcript:ENST00000269305');
    // the first lane: the canonical transcript is packed first (the gene line's `marked`)
    expect(tx.lanes[at]).toBe(0);
  });

  // the Find By Name stories (their names lead to a transcript among the lanes): every lane drawn, none in an inner scroll
  for (const id of ['gff-tp53', 'gtf-tp53'])
    it(`${id}: the Find By Name story shows every lane, the canvas as its SVG twin`, async () => {
      const view = everyLane(GenomeFormatsViews.find((v) => v.id === id)!);
      viewer = await openExample(view, { fixtures: true, delayMs: 150, wait: 5000, awaitOpens: 'opens' });
      const r = await lanesTwin(viewer, id);
      expect(r.wrong).toEqual([]);
      expect(r.compared).toBeGreaterThan(20);
      const t = viewer.frame!.layout.sections[0].tracks.find((x) => x.track.label === 'Transcripts')!;
      const lay = t.layers[0].lay as RangesLay;
      // the band holds every lane its transcripts take
      expect(t.box.height).toBeGreaterThanOrEqual(lay.laneCount * lay.laneHeight);
      expect(lay.laneCount).toBeGreaterThan(3);
    });

  for (const view of Views)
    it(`${view.dataset}/${view.id}`, { tags: ['medium'] }, async () => {
      viewer = await openExample(view, {
        fixtures: true,
        gene: '',
        delayMs: 'staggered',
        wait: 5000,
        awaitOpens: 'opens',
      });
      const r = await lanesTwin(viewer, `${view.dataset}/${view.id}`);
      expect(r.wrong).toEqual([]);
      // every layer with its items in lanes had them compared: a view that loses its lanes fails; the listed ones'
      // export may show another window of the section than the canvas (no item in both), so nothing need be compared
      // there: whether the windows meet follows the text's widths, the platform's fonts (they do on CI's Linux, not on
      // macOS), and the items both show are checked by `wrong` above
      if (!Vacuous.has(`${view.dataset}/${view.id}`))
        expect(r.uncompared, 'layers with their items in lanes, none compared').toEqual([]);
    });
});
