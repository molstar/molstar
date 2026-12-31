/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The guide "Your own data beside a structure": how the page of `examples/p53-genome` is made of Struct*, Seq* and
// its own HTML, and the ways its data gets in. The code is the example's.

import genes from '../../../data/examples/p53-targets.tsv?raw';
import { Code, Prompt, Source } from './code.js';
import type { OwnDataSlide } from './own-data-page.js';
import { GuideLink, Page } from './words.js';

/** The first rows of the page's table, its columns side by side. */
const rows = genes
  .trim()
  .split('\n')
  .slice(0, 5)
  .map((line) => line.split('\t').slice(0, 4));
const table = rows
  .map((r) =>
    r
      .map((cell, i) => cell.padEnd(Math.max(...rows.map((x) => x[i].length)) + 2))
      .join('')
      .trimEnd(),
  )
  .join('\n');

export const OwnDataSlides: readonly OwnDataSlide[] = [
  {
    id: 'cover',
    layout: 'cover',
    title: 'Your own data beside a structure',
    body: () => <p class="gt-lead">One page made of Struct*, Seq* and a table of genes</p>,
    notes:
      'The page is a small example in the repository, examples/p53-genome. The guide goes through all of its code.',
  },
  {
    id: 'the-page',
    layout: 'app',
    title: 'The page',
    gene: 'CDKN1A',
    body: () => <p>Press a gene: where it is in the genome, and the protein it makes.</p>,
    notes:
      'p53 stops a damaged cell from dividing. TP53 is its own gene, and shows it on DNA. The ring is the human genome, a sector a chromosome, with a line from the gene of p53 to each gene it switches on. Press a gene in the list or on the ring: the other one follows, and so does the molecule. Press it again to go back to p53.',
  },
  {
    id: 'who',
    layout: 'text',
    title: 'Who does what',
    body: () => (
      <div class="gt-stack">
        <table class="gt-table">
          <thead>
            <tr>
              <th scope="col">Piece</th>
              <th scope="col">What it does here</th>
              <th scope="col">What it knows of the others</th>
            </tr>
          </thead>
          <tbody>
            <tr>
              <th scope="row">
                Struct* plugin <br />
                <code>@molstar/struct-plugin</code>
              </th>
              <td>Loads the structure and draws it, runs commands, keeps the history</td>
              <td>Nothing of a page. Sequence is one of its features</td>
            </tr>
            <tr>
              <th scope="row">
                Struct* viewer <br />
                <code>@molstar/struct-viewer</code>
              </th>
              <td>Puts the molecule in one element of the page, and the ring in another. Its panels are not used</td>
              <td>The plugin</td>
            </tr>
            <tr>
              <th scope="row">
                Seq* <br />
                <code>@molstar/seq-core</code>
              </th>
              <td>Reads the table and draws the ring</td>
              <td>Nothing of structures</td>
            </tr>
            <tr>
              <th scope="row">The page</th>
              <td>The layout, the list of genes, the words, and what happens on a press</td>
              <td>The models of the plugin and of Seq*</td>
            </tr>
          </tbody>
        </table>
        <p>Each can be used without the ones below it. The page is where they meet.</p>
      </div>
    ),
    notes:
      'The ring needs no structure, and the structure needs no ring: remove either and the other still works. That is also why the ring can show things the structure knows nothing of.',
  },
  {
    id: 'compose',
    layout: 'side',
    title: 'Name what the page uses',
    body: () => (
      <>
        <Source of="features" />
        <p>
          Mol* has the features in this list. Sequence draws letters and tracks by itself. Rings, links and the reading
          of files are parts of it that a page asks for.
        </p>
        <p>
          What is not in the list is not in the page’s file. <Page to="docs/struct-viewer-docs-size--docs">Size</Page>{' '}
          has what each piece weighs.
        </p>
      </>
    ),
    notes:
      'A scene that needs a part the page did not name says which one, in the log and in what the command returns. If you do not want to choose, take the ready-made viewer: everything is in it, and most of it loads when first used.',
  },
  {
    id: 'place',
    layout: 'side',
    title: 'Give each its place',
    gene: 'DDB2',
    body: () => (
      <>
        <Source of="place" />
        <p>
          The page is an ordinary grid: a list, a ring and a molecule. Mol* fills two of its elements and brings no
          toolbar and no panels, so all the room goes to the pictures.
        </p>
        <p>The list is also the legend. On a narrow screen the molecule moves under the ring, by the page’s own CSS.</p>
      </>
    ),
    notes:
      'The ready-made viewer has its panels because it does not know what you need. A page about one thing does: here a list of genes and one button. With fit, the ring is as large as its element, and follows it.',
  },
  {
    id: 'files',
    layout: 'side',
    title: 'Keep the data out of the code',
    gene: 'TP53I3',
    body: () => (
      <>
        <Code>{table}</Code>
        <Source of="files" />
        <p>
          For a demo you show once, a few values typed into the script are fine. A page that stays should read them:
          from a file beside it, or from a service. Then somebody who does not write code can correct a gene, and the
          same page works for another protein.
        </p>
      </>
    ),
    notes:
      'Our own first version had the genes and the lengths of the chromosomes inside a script. It looked the same. Agents like to do that too, so ask for files. The positions are from Ensembl (GRCh38), and the table can be opened in a spreadsheet.',
  },
  {
    id: 'columns',
    layout: 'side',
    title: 'Say what the columns mean',
    gene: 'XPC',
    body: () => (
      <>
        <Source of="sources" />
        <p>
          A <em>source</em> is an address, a format, and which column is what. Seq* fetches and reads the file. The
          columns you do not mention come along under their own names, and the colors use one of them.
        </p>
      </>
    ),
    notes:
      'CSV, JSON and GFF3 work in the same way, and for JSON a column can be a path such as location.start.value. The genome is a source too: the plain list of chromosome lengths that many tools use.',
  },
  {
    id: 'draw',
    layout: 'side',
    title: 'Say how it is drawn',
    gene: 'FAS',
    body: () => (
      <>
        <Source of="view" />
        <p>
          This is a description, with no drawing code. Leave out <code>layout: 'rings'</code> and the same tracks are
          laid out along a line.
        </p>
      </>
    ),
    notes:
      'The description is a SeqViewSpec: data and views, as plain JSON in the end. It can be saved, sent, checked for errors, or written by a server. The ring is as large as its element, so there is no size in it.',
  },
  {
    id: 'format',
    layout: 'side',
    title: 'A file it cannot read? Translate it',
    gene: 'BAX',
    body: () => (
      <>
        <p>
          The lines need pairs of places, and the table has none. So the page adds a format of its own: a function turns
          the table into BEDPE, which Seq* knows, and its reader does the rest.
        </p>
        <Source of="translate" />
        <Source of="format" />
      </>
    ),
    notes:
      'The same few lines work for the output of your own tool. Only the translation is yours; reading by region, errors and large files stay with Seq*. In the description the file is a source like any other, with format target-links.',
  },
  {
    id: 'together',
    layout: 'side',
    title: 'Let them answer each other',
    gene: 'MDM2',
    body: () => (
      <>
        <Source of="choose" />
        <Source of="clicks" />
        <p>
          The list is plain HTML, made from the same file. It selects a place on the ring by its address. A press
          anywhere on a chromosome chooses the gene nearest to it.
        </p>
      </>
    ),
    notes:
      'One function, choose, is called from both sides, so they cannot disagree. The structure has the same kind of models: plugin.models.selection, plugin.models.focus and the others.',
  },
  {
    id: 'protein',
    layout: 'side',
    title: 'Let a row bring its structure',
    gene: 'TNFRSF10B',
    body: () => (
      <>
        <Source of="gene-protein" />
        <p>
          The table says which PDB entry has the protein of a gene, and in which chains. It is loaded when the gene is
          first pressed, and takes the color that the gene has on the ring. What it holds on to is grey.
        </p>
      </>
    ),
    notes:
      'All but the first come from the PDB while you read, so this slide needs a network. One gene, CCNG1, has no entry there: its row names a model of AlphaFold DB, and the page says that it is predicted. A row that cannot be loaded says so in the picture.',
  },
  {
    id: 'ways-in',
    layout: 'text',
    title: 'Which way in for your data',
    body: () => (
      <div class="gt-stack">
        <table class="gt-table">
          <thead>
            <tr>
              <th scope="col">You have</th>
              <th scope="col">You write</th>
            </tr>
          </thead>
          <tbody>
            <tr>
              <th scope="row">A table: TSV, CSV or JSON</th>
              <td>
                A source with <code>fields</code>
              </td>
            </tr>
            <tr>
              <th scope="row">A known format: BED, GFF3, VCF, bigWig, FASTA, GenBank</th>
              <td>
                A source with its <code>format</code>
              </td>
            </tr>
            <tr>
              <th scope="row">A service that answers with one of these</th>
              <td>The same, with its address</td>
            </tr>
            <tr>
              <th scope="row">Something else</th>
              <td>A format of your own that translates it</td>
            </tr>
            <tr>
              <th scope="row">A few values, for a demo</th>
              <td>
                The values themselves, as <code>rows</code>
              </td>
            </tr>
          </tbody>
        </table>
        <Prompt who="You could ask">
          Show our hits on a genome ring beside the structure, with a list of our own and no toolbars. Read them from
          hits.csv, do not copy them into the code. A click on a hit should show its row in the list.
        </Prompt>
      </div>
    ),
    notes: 'Data about the residues of the structure itself is simpler: see the guide about an app around a molecule.',
  },
  {
    id: 'next',
    layout: 'text',
    title: 'Where to go from here',
    body: () => (
      <ul class="gt-steps">
        <li>
          <a href="https://github.com/molstar/molstar/tree/master/examples/p53-genome" target="_blank" rel="noreferrer">
            All the code of the page
          </a>
          : <code>examples/p53-genome</code>
        </li>
        <li>
          <Page to="docs/struct-viewer-docs-size--docs">Size</Page>: what a viewer weighs, ready-made or your own
        </li>
        <li>
          <GuideLink>An app of your own around a molecule</GuideLink>: data on the residues, with much less code
        </li>
        <li>
          <GuideLink>A page that opens fast</GuideLink>: a still first, and Mol* when somebody asks for it
        </li>
      </ul>
    ),
    notes: 'Copy the example’s folder to begin with: change the two files and the columns, and it is about your data.',
  },
];
