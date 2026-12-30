/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The guide "An app of your own around a molecule": a page of a lab's own, whose picture is one part of it. Read alone; the
// code on a slide is a region of the app (`examples/p53-variants`), the app beside it the package made of it.

import type { Child } from '@molstar/ui/dom';
import { Code, Prompt, Source } from './code.js';
import type { PageSlide } from './packed-page.js';
import type { VariantsState } from './variants-page.js';

const Link = (props: { to: string; children: string }): Child => (
  <a href={props.to} target="_blank" rel="noreferrer">
    {props.children}
  </a>
);

export const VariantsSlides: readonly PageSlide<VariantsState>[] = [
  {
    id: 'cover',
    layout: 'cover',
    title: 'An app of your own around a molecule',
    app: { made: 'picture', bare: true },
    body: () => <p class="gt-lead">A lab’s table, a plot and a structure that answer to each other</p>,
    notes:
      'For anyone who has data about a protein and wants others to explore it. The first guide put a picture into a lesson; here the page is a small program, and the picture is one of its three views.',
  },
  {
    id: 'the-app',
    layout: 'app',
    title: 'What we will build',
    app: { made: 'all' },
    body: () => (
      <p>Pick a row, a dot or a residue: the other two follow. It took many rounds, and we show some of them.</p>
    ),
    notes:
      'Everything beside the structure is plain HTML, CSS and JavaScript, about 300 lines an agent wrote. Not from one request: each slide has one of the requests, and between them were rounds of looking and saying what to change. Nothing of it comes from Mol*, and Mol* does not have to know about it.',
  },
  {
    id: 'data',
    layout: 'side',
    title: 'It starts with the data',
    app: { made: 'picture' },
    body: () => (
      <>
        <Prompt>
          Take the p53 variants from UniProt. For each position in 1TUP, add how far it is from the DNA. Keep the
          script.
        </Prompt>
        <Code>{`{ "n": 273, "name": "ARG", "dna": 2.5,
  "seen": "CGHLNPQSY", "families": "CGHL" }`}</Code>
        <p>
          One row for each of 194 positions: which amino acids were seen there, and which of them in families with
          Li-Fraumeni syndrome, who inherit a broken p53.
        </p>
        <p>The script stays with the app, so the numbers can be made again, or checked.</p>
      </>
    ),
    notes:
      'Your own table works the same way: a spreadsheet saved as CSV, and an agent to turn it into this. The distance is between the nearest two atoms of the residue and the DNA, in chain B, the copy of p53 that holds its DNA site best in this crystal.',
  },
  {
    id: 'structure',
    layout: 'side',
    title: 'The structure, colored by the data',
    app: { made: 'picture' },
    body: () => (
      <>
        <Prompt>
          Show one p53 on its DNA. Red where families have a change, blue where only others do, and the same colors in
          everything we add later.
        </Prompt>
        <Source of="picture" />
        <p>
          The picture is a function of what the page knows. When something changes, the page says the whole picture
          again, and Mol* draws only what is different.
        </p>
      </>
    ),
    notes:
      'The colors are variables of the page’s own style sheet, so the structure, the plot and the table cannot drift apart, and dark mode changes all three.',
  },
  {
    id: 'selection',
    layout: 'side',
    title: 'One selection, everywhere',
    app: { made: 'table', position: 273 },
    body: () => (
      <>
        <Prompt>Add a table. A click on a row shows the residue, a click on a residue finds its row.</Prompt>
        <Source of="one-selection" />
        <p>
          A click in the picture arrives as a place: chain B, residue 273. Whoever was clicked, the same function runs.
          Try both.
        </p>
      </>
    ),
    notes:
      'There is one variable for what is selected, and every view is drawn from it. That is what to ask for when an agent starts to wire each view to each other one.',
  },
  {
    id: 'point',
    layout: 'side',
    title: 'Pointing is not selecting',
    app: { made: 'table' },
    body: () => (
      <>
        <Prompt>When I move over a row, light the residue up, but leave the camera alone.</Prompt>
        <Source of="point" />
        <p>
          No part says this, because it is not of the picture: it is gone when the pointer leaves. So the page asks Mol*
          for it with a command, one of those its own viewer uses.
        </p>
      </>
    ),
    notes:
      'Parts say what is shown; commands do something once. An agent finds the commands, with their arguments, in the file beside Mol*’s script.',
  },
  {
    id: 'plot',
    layout: 'side',
    title: 'A plot that Mol* knows nothing about',
    app: { made: 'all', position: 245 },
    body: () => (
      <>
        <Prompt>
          Is it worse close to the DNA? Plot the number of changes against the distance, and tell me what the plot does
          not show.
        </Prompt>
        <p>
          The answer is not a simple yes. The most changed position, Gly 245, is close to the DNA without touching it.
          But far from it there are many as well: they can loosen the fold instead.
        </p>
        <p>
          The plot is 100 lines of the page’s own. A chart library would do too. It needs only the function that
          selects, and hands it the dot that was clicked.
        </p>
      </>
    ),
    notes:
      'The counts are of different amino acids, not of patients: UniProt lists what was seen, once. The app says so under the plot, because the picture alone would suggest otherwise. That mutations either remove a contact with the DNA or weaken the structure is the finding of Cho and coworkers, 1994.',
  },
  {
    id: 'filter',
    layout: 'side',
    title: 'A question becomes a button',
    app: { made: 'all', filter: 'families' },
    body: () => (
      <>
        <Prompt>Let me see only those in families, those at the DNA, and those that hold the zinc.</Prompt>
        <Source of="filters" />
        <p>
          The filter is a line of code each. The table gets shorter; the plot and the structure turn gray where it does
          not hold. To ask something else, add a line.
        </p>
      </>
    ),
    notes: 'The counts on the buttons are made from the same line, so they cannot be wrong on their own.',
  },
  {
    id: 'checked',
    layout: 'side',
    title: 'The first version is where it starts',
    app: { made: 'all', position: 176, filter: 'zinc' },
    body: () => (
      <>
        <p>It worked, and three things in it were not right:</p>
        <ul class="gt-list">
          <li>
            <strong>A label said too much.</strong> Blue was “in tumors only”. For 26 of those changes the data says
            they were in every cell of the person, not only in a tumor. So now it says “mostly in tumors”.
          </li>
          <li>
            <strong>The close view had colors of its own.</strong> Magenta means nothing here. Now the picked residue
            has its color of the plot, and what is around it is gray.
          </li>
          <li>
            <strong>One button broke the picture.</strong> With no blue position left, the page handed Mol* a 0. The
            console named it.
          </li>
        </ul>
        <Prompt>
          Press every button, and check every sentence against the data. Tell me what was wrong before you change it.
        </Prompt>
      </>
    ),
    notes:
      'These are from the making of this very app. An agent can do the first and the last by itself when asked to. The second takes somebody who looks at it.',
  },
  {
    id: 'tried',
    layout: 'side',
    title: 'Then somebody else tries it',
    app: { made: 'all', position: 248 },
    body: () => (
      <>
        <p>
          We thought it was done. The first person to use it clicked a residue, and could not find the way back. There
          was one: a small × on the card.
        </p>
        <Prompt>After I click a residue it is hard to get back to the whole. Make that easy to find.</Prompt>
        <Source of="back" />
        <p>Now a button says it, and Escape does it too. Try it: “Show all of it”, over the picture.</p>
      </>
    ),
    notes:
      'This happened, with this app. Whoever made a page knows where everything is, and so does the agent. Give it to one person who does not, say nothing, and watch. What they stumble over is the next request.',
  },
  {
    id: 'sources',
    layout: 'text',
    title: 'Where it is all from',
    body: () => (
      <div class="gt-stack">
        <ul class="gt-sources">
          <li>
            <Link to="https://www.uniprot.org/uniprotkb/P04637/entry">UniProt P04637</Link> The changes, which of them
            were seen in Li-Fraumeni families, and the residues that hold the zinc.
            <small>CC BY 4.0; the version is on the app’s page.</small>
          </li>
          <li>
            <Link to="https://www.rcsb.org/structure/1TUP">PDB 1TUP</Link> The structure; every distance is measured in
            it.
            <small>Protein Data Bank.</small>
          </li>
          <li>
            <Link to="https://doi.org/10.1126/science.8023157">Cho et al. 1994</Link> Changes in tumors remove a contact
            with the DNA or weaken the structure.
            <small>
              Crystal structure of a p53 tumor suppressor-DNA complex: understanding tumorigenic mutations. Science 265,
              346–355.
            </small>
          </li>
          <li>
            <Link to="https://github.com/molstar/molstar/tree/master/examples/p53-variants">The app itself</Link> The
            page, its script and what made its data.
            <small>examples/p53-variants, there with version 6.</small>
          </li>
        </ul>
        <p class="gt-lead">
          It works on your computer now. How others get it is the next guide, Send it, or put it on the web.
        </p>
      </div>
    ),
    notes: 'The app names its sources on its own page as well: it will be opened without this guide.',
  },
];
