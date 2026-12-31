# @molstar/seq-core

Sequence views as data: describe tracks and alignments, read FASTA, GFF3, BED, VCF, bigWig, GenBank, write SVG.

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

```ts
import { createSeqSpec, theme } from '@molstar/seq-core/lang';
import { renderSvg } from '@molstar/seq-core/render/render-svg';

const b = createSeqSpec({ title: 'Hemoglobin' });
// the data: sequences, and what is known of them, each on the sequence it speaks of
const alpha = b.data.sequence('alpha', {
  alphabet: 'protein',
  letters: 'VLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHF',
});
const beta = b.data.sequence('beta', { alphabet: 'protein', letters: 'VHLTPEEKSAVTALWGKVNVDEVGGEALGRLLVVYPWTQRFFESF' });
const helices = b.data.ranges('helices', { target: beta, rows: { start: [4, 19], end: [18, 34], label: ['A', 'B'] } });
// two chains on one axis: a complex, its units one after another
const dimer = b.data.complex('dimer', {}, (complex) => {
  complex.unit('A', { of: alpha, label: 'Alpha' });
  complex.unit('B', { of: beta, label: 'Beta' });
});
// another sequence is on that axis too once a map says where, and with it all that is placed on it
const sickle = b.data.sequence('sickle', {
  alphabet: 'protein',
  letters: 'VHLTPVEKSAVTALWGKVNVDEVGGEALGRLLVVYPWTQRFFESF',
});
b.data.map('sickle-on-beta', { from: sickle, to: beta, method: 'offset', by: 0 });
const changed = b.data.ranges('changed', { target: sickle, rows: { start: [5], end: [6] } });

b.views.view('main', (view) => {
  const section = view.section('dimer', { of: dimer });
  section.track('letters', { label: 'Hemoglobin' }).layer('letters', { type: 'letters' });
  section.track('helices', { label: 'Helices' }).layer('helices', { type: 'ranges', data: helices });
  const variants = section.group('variants', { label: 'Variants' });
  // colored by where: the letters that are in a ranges node
  const color = theme.rules([theme.rule([theme.in(changed)], '#f28e2b')], '#eef1f5');
  variants.track('sickle', { label: 'Sickle cell' }).layer('letters', { type: 'letters', data: sickle, color });
});

export const spec = b.build(); // what `mountSequence('app', spec)` of `@molstar/seq-viewer` shows
export const { svg, issues } = await renderSvg(spec, { size: { width: 900, height: 'auto' } });
```

What is not drawn as you meant is in `issues`, each with a `hint`: read them, you see no picture. The words of a node, a
layer or a theme are in the types of `@molstar/seq-core/lang`, with what each does. More specs to start from:
[`packages/seq/examples`](https://github.com/molstar/molstar/tree/master/packages/seq/examples/src) (`complex/` chains
on one axis and contacts, `globins/` an alignment, `antibody/` numberings, `p53/` a protein and its gene, `plasmid/` a
ring).

## You need this, use that

| You need                                                                        | Use                                                                                                                                                                                                                           |
| ------------------------------------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| letters, features, a signal, variants of one sequence                           | `b.data.sequence`, `.ranges`, `.values`; a track each, of a layer `letters`, `ranges`, `values`, `variants`, `secondary`, `ruler`                                                                                             |
| several chains, domains or proteins side by side on one axis                    | a section `of` a `b.data.complex`: a block a unit, no switch between them; `section.block` for pieces with no complex                                                                                                         |
| the same molecule's copies as one, or a block each; the chains under each other | the section's `copies: 'merge'` or `'each'`; `arrange: 'stack'`                                                                                                                                                               |
| another sequence, or what is said of it, on this one's axis                     | `b.data.map` between the two (`offset`, `segments`, `codon`, `structure`): the data stays on its own sequence and is shown on both; never renumber it yourself                                                                |
| a protein on its gene, introns closed                                           | a map of the method `codon`; the section's `pieces`, or `follow` and a section each                                                                                                                                           |
| an alignment: rows, a consensus or conservation logo, a tree beside it          | `b.data.alignment` (`reference`), a section `of` it with layers `rows` and `logo`; `b.data.tree`; columns with `columns`. Its columns are an axis of its own: over the chains of a complex, a track a sequence and a map each |
| only what differs from a reference                                              | the theme `measure.matchesReference` of an alignment's rows; else a `ranges` node of the places and `theme.in`                                                                                                                |
| color by where a residue is: in a domain, in a site                             | `theme.rules([theme.rule([theme.in(ranges)], color)], otherwise)` on `letters`, `ranges`, `rows`; `theme.within` for the whole item                                                                                           |
| color by a field, a value, the kind of residue                                  | `theme` of `/lang`: a field through a palette or a scale, a scheme's name; `b.views.scale` for a scale several layers share                                                                                                   |
| many tracks: named, grouped, folded                                             | `section.group(id, { label, collapsed, summary })`, `track.label`; a track's `height`                                                                                                                                         |
| contacts, base pairs, disulfides, links between two places                      | `b.data.pairs` and a layer `pairs`: arcs over a track, chords on a ring, dots on a grid                                                                                                                                       |
| a value for each pair of residues: PAE, a contact map, a dot plot, Hi-C         | `b.data.grid`, a section with `layout: 'grid'`, a layer `grid`                                                                                                                                                                |
| a plasmid, a circular genome, chromosomes on a ring                             | `layout: 'rings'` of a section; a cyclic sequence; `b.data.assembly` for a genome                                                                                                                                             |
| a sequence as lines of text                                                     | `layout: 'text'`                                                                                                                                                                                                              |
| two views that move together, an overview of the whole                          | a section's `follow`; `view.navigator` with `stripNavigator`, `ideogramNavigator`, `overviewNavigator`                                                                                                                        |
| the author's, Kabat's, IMGT's or UniProt's numbers                              | a `numbering` child of a sequence or a unit; the `ruler` layer's `numbering`; `(range :from 95 :to 102 :numbering kabat)` in an address                                                                                       |
| FASTA, Stockholm, GFF3, BED, VCF, GenBank, bigWig, bigBed, CSV, mmCIF           | `b.data.source({ uri, format })` and the data's `source`: read by region where the file has an index; no parser to write                                                                                                      |
| words in the tooltip                                                            | `b.views.tooltip`, `view.tooltip`                                                                                                                                                                                             |
| a story in steps                                                                | `b.snapshots.snapshot`                                                                                                                                                                                                        |
| a picture as SVG, in Node too                                                   | `renderSvg` of `/render/render-svg`                                                                                                                                                                                           |
| shown in a page, clicked, zoomed; linked with a structure                       | [`@molstar/seq-viewer`](https://www.npmjs.com/package/@molstar/seq-viewer); in Struct\*, `data.load-svs`                                                                                                                      |

The sequence viewer's core, free of any DOM: the SeqViewSpec language and builder, the coordinate model, the source
protocol and data store, queries, the resolve passes and draw lists, and the SVG and recording backends. Entries include
`@molstar/seq-core/lang`, `@molstar/seq-core/resolve` and `@molstar/seq-core/query`. Used by anything that reads or
renders a Seq* spec.

## Install

```sh
npm install @molstar/seq-core@dev
```

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/seq/core>
- Licence: MIT
