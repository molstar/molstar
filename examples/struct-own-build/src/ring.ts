/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { printJson } from '@molstar/core/repr/codecs/json';
import { createSeqSpec, theme } from '@molstar/seq-core/lang';

/** What a gene does for the cell, and its color: on the ring and in the page. */
export const Effects = { p53: '#1c2433', stop: '#d9480f', repair: '#1971c2', end: '#9c36b5', 'switch off': '#5c940d' };

/** The ring as a SeqViewSpec: where its files are, what their columns mean, how they are drawn. No data in it. */
export function genomeRing(files: { genes: string; chromosomes: string }): string {
  const b = createSeqSpec({ title: 'Genes p53 switches on' });

  // #region sources
  const sizes = b.data.source('sizes', { uri: files.chromosomes, format: 'chrom-sizes' });
  const genome = b.data.assembly('grch38', { name: 'GRCh38', source: sizes });
  const table = b.data.source('table', {
    uri: files.genes,
    format: 'tsv',
    // the file's own columns, by what they are here; the others (`effect`, `about`) come along
    fields: { target: 'chromosome', start: 'start', end: 'end', id: 'gene', label: 'gene' },
  });
  const genes = b.data.ranges('genes', { target: genome, source: table });
  // #endregion
  // #region links
  const linked = b.data.source('linked', { uri: files.genes, format: 'target-links' });
  const links = b.data.pairs('links', { a: genome, source: linked });
  // #endregion

  // #region view
  const color = theme.field('effect', {
    palette: theme.categorical({ colors: Object.values(Effects), values: Object.keys(Effects) }),
  });
  b.views.view('main', (view) => {
    const ring = view.section('ring', { of: genome, layout: 'rings' });
    ring.track('genes', { label: 'Genes', height: 36 }).layer('genes', { type: 'ranges', data: genes, color });
    ring.track('links', { label: 'Switches on' }).layer('links', { type: 'pairs', data: links, legend: 'none' });
  });
  // #endregion
  return printJson(b.build());
}
