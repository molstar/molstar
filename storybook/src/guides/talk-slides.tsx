/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The guide "A presentation with live molecules": a talk in HTML with Mol* on the slides that need it. Read alone; the
// code on a slide is a region of the talk (`examples/imatinib-talk`), the talk beside it the package made of it.

import talk from 'virtual:packed-app/imatinib-talk';
import { Prompt, Source } from './code.js';
import type { PageSlide } from './packed-page.js';
import type { TalkState } from './talk-page.js';
import { GuideLink, Link, mb } from './words.js';

export const TalkSlides: readonly PageSlide<TalkState>[] = [
  {
    id: 'cover',
    layout: 'cover',
    title: 'A presentation with live molecules',
    app: { slide: 'title', bare: true },
    body: () => <p class="gt-lead">Slides, drawings and charts, and Mol* on those that need it</p>,
    notes:
      'For a lecture, a seminar or a meeting. The talk here is about a drug for leukemia: ten slides, of which six have a molecule. It is a page of plain HTML, made with an agent.',
  },
  {
    id: 'the-talk',
    layout: 'app',
    title: 'The talk',
    app: { slide: 'title' },
    body: () => <p>Click into it, then go through it with the arrow keys.</p>,
    notes:
      'N shows what the speaker says, F fills the screen. Every number is from a paper that the slide names, and the lengths of the bonds are measured in the structures.',
  },
  {
    id: 'story-first',
    layout: 'side',
    title: 'First the story, then the pictures',
    app: { slide: 'swap-slide' },
    body: () => (
      <>
        <Prompt>
          Ten slides for students, about imatinib and the mutation T315I: the disease, what the drug changed, how it
          binds, why it stops working, what came after. One thought on a slide, and its source at the bottom.
        </Prompt>
        <p>
          A slide is a section of the page, and its title says the thought. Read the titles alone: they should tell the
          story.
        </p>
        <p>Four slides have no molecule. Two chromosomes that swap their ends are better drawn.</p>
      </>
    ),
    notes:
      'Ask for the list of titles first, and change it before anything is drawn. That is the cheapest moment. The drawing is SVG, to scale: the agent took the lengths of the chromosomes and the places of the two genes from the human genome.',
  },
  {
    id: 'numbers',
    layout: 'side',
    title: 'Keep the numbers apart',
    app: { slide: 'survival-slide' },
    body: () => (
      <>
        <Source of="survival" />
        <p>
          The charts draw what is in this file. Next year you change a row, not a drawing, and anybody can compare the
          rows with the paper.
        </p>
        <p>Open the paper yourself. A number that sounds right is easily made up, by people too.</p>
      </>
    ),
    notes:
      'For our first idea, a figure everybody quotes, the sources did not agree. We took one registry instead, with the same measure over all the years.',
  },
  {
    id: 'one-picture',
    layout: 'side',
    title: 'One picture for the whole talk',
    app: { slide: 'kinase' },
    body: () => (
      <>
        <Source of="one-picture" />
        <p>
          The picture lies over the slides, and each says what it wants to see. So a structure is loaded once, and the
          camera moves on from where it was: people keep their bearings.
        </p>
      </>
    ),
    notes:
      'A viewer on every slide would be six viewers, each with its own memory on the graphics card. Where a slide has no molecule the picture is only hidden.',
  },
  {
    id: 'six-bonds',
    layout: 'side',
    title: 'Each slide says what it shows',
    app: { slide: 'pocket' },
    body: () => (
      <>
        <Source of="six-bonds" />
        <p>
          The rest of the protein steps back, and the residue of the story has a color that it keeps to the end. A
          question from the audience? Turn it, there and then.
        </p>
      </>
    ),
    notes:
      'The bonds are a list of atoms in the code, each with the atom of the drug it meets. The agent found them by measuring in the file, and the paper names the same ones.',
  },
  {
    id: 'same-side',
    layout: 'side',
    title: 'Look from the same side',
    app: { slide: 'past' },
    body: () => (
      <>
        <Prompt>
          On three slides I compare the same place. Show it from the same side each time, one where all the bonds can be
          seen, and lay the second structure on the first.
        </Prompt>
        <p>
          Go back a slide in the talk, and forth again. The purple residue stays where it is, and the drug is another.
          The first try had three different views, and nobody could have seen it.
        </p>
      </>
    ),
    notes:
      'The agent computed which directions leave every bond visible, made pictures of eight, and picked one by looking. Ask it to look at its own slides: it can open the page and take screenshots.',
  },
  {
    id: 'both-ways',
    layout: 'side',
    title: 'Let the chart and the molecule speak',
    app: { slide: 'mutants' },
    body: () => (
      <>
        <Source of="both-ways" />
        <p>
          Point at a row, and its residue lights up. Point at a blue residue, and its rows do. The chart says how much,
          the molecule says where.
        </p>
      </>
    ),
    notes: 'More about this, with tables and genomes of your own, is in the guide "Your own data beside a structure".',
  },
  {
    id: 'stills',
    layout: 'side',
    title: 'Have a still for every picture',
    app: { slide: 'clash' },
    body: () => (
      <>
        <Source of="stills" />
        <p>
          The title is there at once, and Mol* loads behind it. If you go on faster than it loads, or the computer in
          the room cannot draw in 3D, the slide has its still.
        </p>
        <p>
          Print the talk, and the stills are on paper: <b>Save as PDF</b> gives you a handout, a slide a page.
        </p>
      </>
    ),
    notes:
      'A small script takes the stills out of the talk itself, so they show the same (examples/imatinib-talk/scripts/stills.mjs). Run it again when a picture changes.',
  },
  {
    id: 'the-room',
    layout: 'text',
    title: 'In the room',
    body: () => (
      <div class="gt-stack">
        <ul class="gt-list">
          <li>
            Take it as one file, {mb(talk.page.size)}, with the structures in it:{' '}
            <code>molstar-app pack talk -o talk.html</code>. It opens by a double click, with no network.{' '}
            <a href={talk.page.address}>Try this one.</a>
          </li>
          <li>Open it on the computer you will use, and go through it once. Let every picture load.</li>
          <li>A presenter’s remote works: it sends the keys that the talk listens to.</li>
          <li>Type is as large as the screen allows. Look at it from the last row.</li>
          <li>Have the PDF with you all the same.</li>
        </ul>
        <p>
          To put it on the web for those who missed it: <GuideLink>Send it, or put it on the web</GuideLink>.
        </p>
      </div>
    ),
    notes:
      'The talk follows the size of its window. On a phone the picture is above the words, so the same address is fine for reading later.',
  },
  {
    id: 'which',
    layout: 'text',
    title: 'Is this how you should make your slides?',
    body: () => (
      <div class="gt-cols">
        <div>
          <h3>Yes</h3>
          <p>
            when people should see a structure turn, compare or answer a question, and you can go over the pages with an
            agent.
          </p>
        </div>
        <div>
          <h3>PowerPoint, with a link</h3>
          <p>
            when the slides exist, or colleagues work on them too. Pack one picture as a page, and open it when you get
            there. A still on the slide is often enough.
          </p>
        </div>
        <div>
          <h3>A MolViewSpec story</h3>
          <p>
            when it is all about one scene, step by step, and needs no charts:{' '}
            <code>molstar-app new --template story</code>, or the{' '}
            <Link to="https://molstar.org/mol-view-stories/">stories editor</Link>.
          </p>
        </div>
      </div>
    ),
    notes: 'For something people read by themselves, the lesson about vitamin A is the nearer example.',
  },
];
