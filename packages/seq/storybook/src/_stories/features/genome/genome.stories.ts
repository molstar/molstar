/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { exampleStory } from '../../examples/example-root.js';
import { GenomeViews, OneAtATime, openSquare } from './views.js';

// Genome coordinates (Design › Genome coordinates): chromosomes as blocks of one section, a direction and a scale per
// block, gaps by a share and small blocks in runs, two assemblies as groups. Toy assemblies generated in the story;
// each story the canvas and the SVG of one view, in the theme the toolbar picks (light or dark).

const meta: Meta = { title: 'Features/Genome Coordinates' };
export default meta;

const view = (id: string) => GenomeViews.find((v) => v.id === id)!;

/**
 * One assembly in a row: its 25 sequences end to end, each block its own ruler in Mb and its label at its start; the
 * gaps share at most a quarter of the width, 12 px each at most (chrM, under a pixel at the fit, appears as you zoom in).
 * Wheel to zoom into a chromosome: the pan carries across the gap into the next.
 */
export const OneAssemblyInARow: StoryObj = { render: () => exampleStory(view('row'), { stacked: true }) };

/**
 * The assembly as a ring, arcs clockwise from the top, labels outside, its name and length in the hole; the linear
 * detail under it has the same blocks, so it follows the ring's window (drag the rim's window, or pan the detail).
 */
export const OneAssemblyOnARing: StoryObj = { render: () => exampleStory(view('ring'), { stacked: true }) };

/** Two assemblies on one ring (peach and grape): a group each, a wider gap between them, an arc and a name outside. */
export const TwoAssembliesOnOneRing: StoryObj = {
  render: () => exampleStory(view('two-on-a-ring'), { stacked: true }),
};

/**
 * B's chromosomes in A's order: chr2 cut at an inversion's edges, its middle block reversed (`chr2 inv ←`, its ruler
 * counting down); chr4 scaled four times (`chr4 ×4`, its ruler at its own density).
 */
export const BInAsOrder: StoryObj = {
  name: 'B In A’s Order',
  render: () => exampleStory(view('b-in-a-order'), { stacked: true }),
};

/**
 * A draft of 24 chromosomes and 2,976 contigs, on a ring and in a row: the contigs narrower than 2 px are one run (a
 * band, its count where it has room); zoom into the run and its contigs part again.
 */
export const ThreeThousandContigs: StoryObj = {
  name: '3,000 Contigs',
  render: () => exampleStory(view('contigs'), { stacked: true }),
};

/**
 * A chromosome at a time: a navigator over the genome's blocks above the view. Click a chromosome to jump there (Alt+Left
 * goes back), double-click one to fit it (again: the whole genome); zoomed in, the zoom strip under the genome shows the
 * chromosome holding the window. The readout names the chromosome and the position; PageDown on the slider (or
 * Alt+PageDown on the view) goes to the next chromosome. A pan stops at the chromosome's end
 * (`navigate.acrossBlocks: stop`); right-click a chromosome for Reverse.
 */
export const AChromosomeAtATime: StoryObj = {
  name: 'A Chromosome At A Time',
  render: () =>
    exampleStory(view('chromosome-at-a-time'), { stacked: true, navigators: 'include', config: OneAtATime }),
};

/**
 * The square over blocks × blocks: one section on both axes, its navigator the twelve chromosomes' pairs as a lattice
 * sized by length and named on both axes, the window on the diagonal (it opens on chr3). Click a cell to centre there,
 * double-click one to fit its two chromosomes, again the whole; what the cells hold
 * (pairs by block, a contact map's tiles by block pair) comes with region reads.
 */
export const TheSquare: StoryObj = {
  name: 'The Square Over Blocks × Blocks',
  render: () => exampleStory(view('square'), { stacked: true, navigators: 'include', opening: openSquare }),
};

/**
 * A ring that switches (`navigator.switch: include`): click a chromosome on the navigator and the ring shows it alone
 * (one undo step); Home on the navigator (or right-click › Show all on the ring) shows every one again.
 */
export const ARingThatSwitches: StoryObj = {
  name: 'A Ring That Switches',
  render: () => exampleStory(view('ring-switch'), { stacked: true, navigators: 'include' }),
};

/**
 * A BED over the assembly: one file over every chromosome (its names `1` to `22`, `X`, `Y`; the assembly's `chr1` …:
 * the names rule maps them), read by region a chromosome at a time; each block draws its own features. Zoom into a
 * chromosome and its features part.
 */
export const ABedOverTheAssembly: StoryObj = {
  name: 'A BED Over The Assembly',
  render: () => exampleStory(view('bed-over-rows'), { stacked: true }),
};

/**
 * hg38's cytobands over GRCh38's 25 primary sequences (UCSC's cytoBandIdeo, the recorded file), read by sequence: a
 * bands track on every chromosome, and the ideogram navigator over the genome showing the window. The file's 686
 * other contigs (alternates, unplaced) are no sequence of the assembly: said once, as an info.
 */
export const CytobandsOverTheGenome: StoryObj = {
  render: () => exampleStory(view('cytobands'), { stacked: true, navigators: 'include' }),
};

/**
 * Links written in the spec over the toy assembly: each row names its two chromosomes (`a_name`, `b_name`; some
 * without `chr`, the names rule maps them; each block labelled by the assembly's name), held, each end on its
 * chromosome, so past `pairs.maxArcs` they bin by the pairs level as a BEDPE's would. A link between two chromosomes is
 * a chord between their arcs.
 */
export const LinksWrittenInTheSpec: StoryObj = {
  render: () => exampleStory(view('inline-links-ring'), { stacked: true }),
};

/**
 * A matrix written in the spec over two short chromosomes: four samples, `name` each item's chromosome (`I` is `chrI`),
 * a chromosome's items its positions in order, each block drawing its own.
 */
export const AMatrixWrittenInTheSpec: StoryObj = {
  render: () => exampleStory(view('inline-matrix'), { stacked: true }),
};

/**
 * Values written in the spec over a small genome: a signal a position, `name` each value's chromosome (`II` is
 * `chrII`), each block drawing its own; and chrII's GC on chrII alone, its target the derived sequence's form
 * (`/data/small/(sequence :name chrII)`), drawn on its block.
 */
export const ValuesWrittenInTheSpec: StoryObj = {
  render: () => exampleStory(view('inline-values'), { stacked: true }),
};

/**
 * A readout a gene a row over the whole genome's ring: 20,000 genes, far more than the ring's pixels. Each ring is a
 * strip in its own colours, a column a colour: Expression the mean of its genes' values on viridis, Region the region
 * most of its genes are in; each keyed in the legend. Zoom into a chromosome and the genes part into items.
 */
export const AReadoutAGeneARow: StoryObj = {
  name: 'A Readout A Gene A Row',
  render: () => exampleStory(view('dense-readout'), { stacked: true }),
};
