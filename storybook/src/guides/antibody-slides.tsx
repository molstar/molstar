/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The guide "Comparing six antibody formats": how the page of `examples/antibody-formats` draws, aligns and superposes
// its molecules from one table, and what was asked for on the way. The code is the example's.

import all from '../../../data/examples/antibody/formats.json' with { type: 'json' };
import type { AntibodySlide } from './antibody-page.js';
import { Code, Prompt, Source } from './code.js';
import { GuideLink, Page } from './words.js';

/** An entry of the page's table, its long sequence cut. */
const entry = (() => {
  const { name, entry, file, what, chains } = all.formats.find((f) => f.id === 'diabody')!;
  const [{ id, sequence, domains }] = chains;
  const lines = domains.map(
    ({ kind, of, from, to, at }) =>
      `    { "kind": "${kind}", "of": "${of}",\n      "from": ${from}, "to": ${to}, "at": [${at.join(', ')}] }`,
  );
  return [
    `"name": "${name}", "entry": "${entry}",`,
    `"file": "${file}",`,
    `"what": "${what}",`,
    `"chains": [{`,
    `  "id": "${id}",`,
    `  "sequence": "${sequence.slice(0, 18)}…",`,
    `  "domains": [`,
    lines.join(',\n'),
    '  ]',
    '}, …]',
  ].join('\n');
})();

export const AntibodySlides: readonly AntibodySlide[] = [
  {
    id: 'cover',
    layout: 'cover',
    title: 'Comparing six antibody formats',
    format: 'Fab',
    body: () => <p class="gt-lead">One binding site, drawn, aligned and superposed in one page</p>,
    notes:
      'The page is an example in the repository, examples/antibody-formats. The way it is made works for any family of molecules that share a part.',
  },
  {
    id: 'the-page',
    layout: 'app',
    title: 'The page',
    format: 'Masked Fab',
    body: () => <p>Choose a format. Point at a domain or a letter: it lights up in the molecule.</p>,
    notes:
      'Trastuzumab binds HER2, a receptor that many breast cancers have too much of. The same binding site has been built into other molecules: smaller ones, ones with two sites, one that is covered until it is needed. Each is an entry of the PDB.',
  },
  {
    id: 'asked',
    layout: 'text',
    title: 'It took several rounds',
    body: () => (
      <div class="gt-stack">
        <Prompt who="It began with">
          Maybe an example of antibody analysis, with structure alignment, indels, and the antibody drawn as a diagram?
          Maybe multiple forms of the same CDR: VHH, bispecific, and the more complex forms too?
        </Prompt>
        <table class="gt-table">
          <thead>
            <tr>
              <th scope="col">Then we saw</th>
              <th scope="col">And it became</th>
            </tr>
          </thead>
          <tbody>
            <tr>
              <th scope="row">“The diagrams should look nicer”</th>
              <td>Shaded domains with their loops, all at one scale</td>
            </tr>
            <tr>
              <th scope="row">“Why do we have the switch between the domains?”</th>
              <td>Both domains on one axis, no switch</td>
            </tr>
            <tr>
              <th scope="row">“This seems quite boring”</th>
              <td>What HER2 covers, and how far each format moves the site</td>
            </tr>
          </tbody>
        </table>
      </div>
    ),
    notes:
      'None of these could be known from the first request. They are what somebody sees who looks at the page and knows the subject. Plan for a few such rounds.',
  },
  {
    id: 'table',
    layout: 'side',
    part: 'drawing',
    title: 'Begin with a table',
    format: 'Diabody',
    body: () => (
      <>
        <Code>{entry}</Code>
        <p>
          Which chain has which domain, from where to where: the drawing, the alignment and the colors of the molecule
          are all made from this. A format added to the file appears in all three.
        </p>
        <p>
          <code>at</code> is where the drawing has the domain. That is a choice, so it is in the file too.
        </p>
      </>
    ),
    notes:
      'The file is data/examples/antibody/formats.json. Sequences and modelled residues are from the PDB entries. The words about each format are ours. Somebody who does not write code can correct them there.',
  },
  {
    id: 'drawing',
    layout: 'side',
    part: 'drawing',
    title: 'Draw what Mol* does not',
    format: 'Bispecific IgG',
    body: () => (
      <>
        <Source of="antibody-drawing" />
        <p>
          The drawing is plain SVG, about a hundred lines of the page’s own. Mol* has no such picture, and need not: the
          page says what to do when a domain is pointed at or pressed.
        </p>
        <p>An outline is a domain that the antibody has and the model lacks. A picture should not hide that.</p>
      </>
    ),
    notes:
      'The bispecific is a cryo-EM model at 7.5 Å with much of the antibody missing, among it the light domain of trastuzumab. Its drawing says so, and its row in the alignment has no values there.',
  },
  {
    id: 'superpose',
    layout: 'side',
    part: 'drawing',
    title: 'Lay them on each other',
    format: 'scFv on a Fab',
    body: () => (
      <>
        <Source of="antibody-superpose" />
        <p>
          Whole antibodies do not superpose: their arms point elsewhere. So only the heavy domain of the site is
          compared, in whichever chain it is, and the rest follows it.
        </p>
        <p>
          Now one camera serves all six, and the Fab’s HER2 can be shown with every format that has none of its own. The
          command returns how well they fit, and the page shows that number under the text.
        </p>
      </>
    ),
    notes:
      'pruned leaves out residues that lie far apart, such as a loop that moved, so that they do not pull the rest. The table of the page says from where to where the domain goes.',
  },
  {
    id: 'colors',
    layout: 'side',
    part: 'drawing',
    title: 'One set of colors',
    format: 'Fv',
    body: () => (
      <>
        <Source of="antibody-features" />
        <Source of="antibody-colors" />
        <p>
          The drawing and the molecule ask the same function for a domain’s color. Blue is the site, pink its loops,
          green a second site, gray the rest.
        </p>
        <p>With that, the drawing is the legend of the molecule.</p>
      </>
    ),
    notes:
      'The first lines are all that this page uses of Mol*. Superposition and Sequence are two of its features; no panels are among them.',
  },
  {
    id: 'axis',
    layout: 'side',
    part: 'letters',
    title: 'Two chains on one axis',
    format: 'Fab',
    body: () => (
      <>
        <Source of="antibody-axis" />
        <p>
          The site is made of two domains. A <em>complex</em> puts them side by side on one axis, so nobody has to
          switch between them.
        </p>
        <Source of="antibody-map" />
        <p>
          A <em>map</em> says where another antibody’s domain lies on that axis, gaps and all. Whatever is known of
          pertuzumab then lands in the right column.
        </p>
      </>
    ),
    notes:
      'Pertuzumab is the other site of the bispecific: a different antibody on the same kind of frame. The runs of the map come from an alignment by the function that Mol* has for it, align of @molstar/model.',
  },
  {
    id: 'tracks',
    layout: 'side',
    part: 'letters',
    title: 'Say more than the letters',
    format: 'Masked Fab',
    body: () => (
      <>
        <Source of="antibody-covered" />
        <Source of="antibody-differs" />
        <p>
          Letters that differ are only a start. HER2 covers the residues with brown bars. The rows below say how far
          each format moves a residue from its place in the Fab.
        </p>
        <p>
          Look at the masked Fab: its third heavy loop has moved by up to 5 Å, and the rest of the site has hardly
          moved.
        </p>
      </>
    ),
    notes:
      'Ask what a specialist would want to know next, and whether the structures can answer it. Here they can: both rows are computed from the coordinates.',
  },
  {
    id: 'point',
    layout: 'side',
    part: 'letters',
    title: 'Let them answer each other',
    format: 'Diabody',
    body: () => (
      <>
        <Source of="antibody-hover" />
        <Source of="antibody-point" />
        <p>
          Point at a letter: the residue lights up in the format shown. Its number differs from format to format, and
          the table knows by how much.
        </p>
        <p>The drawing calls the same function. Click in the row of a format, and that format is shown.</p>
      </>
    ),
    notes:
      'On a phone nothing can be pointed at, so a tap does it: it selects the residue. The page looks at what is under the tap itself.',
  },
  {
    id: 'check',
    layout: 'text',
    title: 'Where each statement is from',
    body: () => (
      <div class="gt-stack">
        <table class="gt-table">
          <thead>
            <tr>
              <th scope="col">The page says</th>
              <th scope="col">It is from</th>
            </tr>
          </thead>
          <tbody>
            <tr>
              <th scope="row">The sequences, and what is missing</th>
              <td>The PDB entries</td>
            </tr>
            <tr>
              <th scope="row">Where the loops begin and end</th>
              <td>The IMGT definition. Others, such as Kabat’s, differ by some residues</td>
            </tr>
            <tr>
              <th scope="row">What HER2 covers</th>
              <td>The surface of each residue in 1N8Z, with HER2 and without</td>
            </tr>
            <tr>
              <th scope="row">How far a residue moved</th>
              <td>Its Cα atoms, after the heavy domains are superposed</td>
            </tr>
            <tr>
              <th scope="row">The bispecific</th>
              <td>A model at 7.5 Å: good for where domains are, not for residues</td>
            </tr>
          </tbody>
        </table>
        <Prompt who="You could ask">
          For every number and every sentence on the page, say which file it is from and how you got it. Compute it
          again from the file. Take out what you cannot support.
        </Prompt>
      </div>
    ),
    notes:
      'Agents know a lot about well-known antibodies, and some of it is wrong. A page like this looks right either way. The values and their methods are in data/examples/README.md.',
  },
  {
    id: 'next',
    layout: 'text',
    title: 'Make it yours',
    body: () => (
      <div class="gt-stack">
        <Prompt who="You could ask">
          Make a page like examples/antibody-formats for our four binders. Read the domains from formats.json, lay them
          on the parent by its heavy domain, and mark our mutations in the alignment.
        </Prompt>
        <ul class="gt-steps">
          <li>
            <a
              href="https://github.com/molstar/molstar/tree/master/examples/antibody-formats"
              target="_blank"
              rel="noreferrer"
            >
              All the code of the page
            </a>
            : <code>examples/antibody-formats</code>
          </li>
          <li>
            <GuideLink>Your own data beside a structure</GuideLink>: the same pieces, with a genome
          </li>
          <li>
            <Page to="docs/struct-viewer-docs-embedding--docs">Embedding</Page>: the ways to put Mol* in a page
          </li>
          <li>
            <GuideLink>Send it, or put it on the web</GuideLink>: when it is ready for others
          </li>
        </ul>
      </div>
    ),
    notes:
      'It need not be antibodies. Kinases with different inhibitors, or variants of an enzyme, have the same form: a shared part to lay them on, and a table of what differs.',
  },
];
