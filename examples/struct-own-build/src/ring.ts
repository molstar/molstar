/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { printJson } from '@molstar/core/repr/codecs/json';
import { createSeqSpec } from '@molstar/seq-core/lang';

/** The genes of a table on a ring of the chromosomes, as a SeqViewSpec: no data in it, only where its files are. */
export function genomeRing(files: { genes: string; chromosomes: string }): string {
  const b = createSeqSpec({ title: 'Genes p53 switches on' });
  const sizes = b.data.source('sizes', { uri: files.chromosomes, format: 'chrom-sizes' });
  const genome = b.data.assembly('grch38', { name: 'GRCh38', source: sizes });
  const table = b.data.source('table', {
    uri: files.genes,
    format: 'tsv',
    // the file's own columns, by what they are here
    fields: { target: 'chromosome', start: 'start', end: 'end', id: 'gene', label: 'gene' },
  });
  const genes = b.data.ranges('genes', { target: genome, source: table });
  b.views.view('main', (view) => {
    const ring = view.section('ring', { of: genome, layout: 'rings' });
    ring.track('genes', { label: 'Genes', height: 36 }).layer('genes', { type: 'ranges', data: genes });
  });
  return printJson(b.build());
}
