/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The guide "From the viewer to an app": a scene with steps made by hand, exported as a web page, then made a page of one's
// own. The viewer, the exported page and the app are the real ones, made as this Storybook is (`examples/gramicidin-tour`).

import tour from 'virtual:packed-app/gramicidin-tour';
import { Code, Prompt, Source } from './code.js';
import type { PageSlide } from './packed-page.js';
import type { TourState } from './tour-page.js';
import { GuideLink, kb, Link, mb, Output } from './words.js';

/** What the presses did, from a disk; from a server it says the same. */
const checkedWords = () => {
  const lines = tour.checked?.replace(/\nOK: opened from a server[\s\S]*/, '').split('\n');
  if (!lines) return `${tour.uncheckable}\n(No browser was there as this guide was built.)`;
  const [first, second] = lines.flatMap((l, i) => (/^ {2}pressed/.test(l) ? [i] : []));
  const bonds = lines.slice(second).filter((l) => /\+ distance/.test(l));
  return [...lines.slice(0, 2), '    …', ...lines.slice(first, second + 1), '    …', ...bonds].join('\n');
};
/** The body of the exported page, to the story's end. */
const body = (/<header>[\s\S]*<\/mvs-story>/.exec(tour.html)?.[0] ?? '').replaceAll('\n    ', '\n');

export const ExportSlides: readonly PageSlide<TourState>[] = [
  {
    id: 'cover',
    layout: 'cover',
    title: 'From the viewer to an app',
    app: { page: 'app', step: 0, bare: true },
    body: () => <p class="gt-lead">Make the picture by hand. Then let it become a page of your own.</p>,
    notes:
      'For anyone who would rather click than describe. The other guides begin with a request to an agent; this one begins in the viewer, and the agent comes in when the picture is right.',
  },
  {
    id: 'the-app',
    layout: 'app',
    title: 'What comes out',
    app: { page: 'app', step: 0 },
    body: () => (
      <p>Four steps, made in the viewer. The buttons, the layout and the letters at the side are the page’s own.</p>
    ),
    notes:
      'The molecule is gramicidin A, an antibiotic: two of it make a tunnel through a membrane. The sources are at the foot of the page. Press the steps, point at the letters, turn the picture.',
  },
  {
    id: 'by-hand',
    layout: 'side',
    title: 'It starts by hand',
    app: { page: 'viewer', isExport: false },
    body: () => (
      <>
        <p>This is the Mol* viewer, live, with the scene in it. How it was made:</p>
        <ol class="gt-steps">
          <li>
            Load <code>1grm</code>.
          </li>
          <li>Choose how it is drawn and in what colors, and turn it until it shows what you mean.</li>
          <li>In Snapshots, keep that as a step. Give it a title and two sentences: what is there to see?</li>
          <li>Change the picture for the next step, and keep that one too.</li>
        </ol>
        <p>Go through the four with the arrows, above the words.</p>
      </>
    ),
    notes:
      'For this guide a script pressed the buttons, by the same commands, so that the scene can be made again. Save the session as well: it is what you come back to when a step has to change.',
  },
  {
    id: 'export',
    layout: 'side',
    title: 'Export › Web page',
    app: { page: 'viewer', isExport: true },
    body: () => (
      <>
        <p>In Export, open Web page and press Make the page. The viewer says what is in it before you save it:</p>
        <ul class="gt-files">
          {tour.items.map(({ name, size }) => (
            <li>
              {name} <span>{size < 1e6 ? kb(size) : mb(size)}</span>
            </li>
          ))}
        </ul>
        <p>
          The zip has {mb(tour.exportedSize)}. The structure is inside, so the page needs no network, and it opens by a
          double click. The button beside this works: try it.
        </p>
      </>
    ),
    notes:
      'The viewer tries the page before it offers it. What could not be packed, a file that is gone for example, is listed as not in the page. Everybody who has the page can take out what is in it.',
  },
  {
    id: 'as-it-is',
    layout: 'side',
    title: 'As it is, it tells the story',
    app: { page: 'exported' },
    body: () => (
      <>
        <p>
          This is the exported page, unchanged. Each step has the title and the words that were written in the viewer.
        </p>
        <p>If that is all you need, stop here and send the zip.</p>
        <p>
          But it looks like any other. The four steps are behind arrows, not in sight, and nothing says where the facts
          are from.
        </p>
      </>
    ),
    notes: 'A scene without steps gets a page, too: the picture, and a button for each saved view, if there are any.',
  },
  {
    id: 'inside',
    layout: 'side',
    title: 'What an agent finds in it',
    app: { page: 'exported' },
    body: () => (
      <>
        <ul class="gt-files">
          <li>
            index.html <span>the page: a heading and the story</span>
          </li>
          <li>
            style.css <span>its look</span>
          </li>
          <li>
            data/files.js <span>the scene and the structure, as saved</span>
          </li>
          <li>
            mvs-story/ <span>Mol*, with the story’s own buttons</span>
          </li>
          <li>
            HOW-TO-CHANGE.md <span>what may be changed, and how to check it</span>
          </li>
        </ul>
        <Code>{body}</Code>
        <Prompt>
          Unzip this and read HOW-TO-CHANGE.md. I want a page of our own around the scene. Do not change the scene.
        </Prompt>
      </>
    ),
    notes:
      'Any agent that can read and write files will do. The scene and the page are kept apart on purpose: what is drawn is changed in the viewer, what is around it in the page.',
  },
  {
    id: 'steps',
    layout: 'side',
    title: 'The steps, by buttons of our own',
    app: { page: 'app', step: 1 },
    body: () => (
      <>
        <Prompt>Show all four steps by name, in one row under the picture, and the words of the step beside it.</Prompt>
        <Source of="tour-steps" />
        <p>
          The story’s element brings its own buttons. To have others, the agent opened the scene with Mol* itself and
          asked it for the steps. No title or sentence was typed again.
        </p>
      </>
    ),
    notes:
      'The scene is mounted with SavedSession, the part for what was saved from the viewer. Mol*’s own file came with one line: npx @molstar/app-cli runtime molstar. The colors and the type of the page are the agent’s proposal and our corrections.',
  },
  {
    id: 'chain',
    layout: 'side',
    title: 'Something the viewer does not have',
    app: { page: 'app', step: 2 },
    body: () => (
      <>
        <Prompt>
          Lay the two chains over the picture, letter by letter, the right-handed ones in the same pink. When I point at
          a letter, light it in the tunnel.
        </Prompt>
        <Source of="tour-chain" />
        <p>
          The letters are plain buttons of the page. They stand in the order of the tunnel, from one end to the other,
          so each is about as high as its amino acid. On a phone they lie under it.
        </p>
      </>
    ),
    notes:
      'A letter runs one command, hover.set, with the place: a chain and a number. Parts such as show or label cannot be laid over a saved scene; what you add to it is either HTML of your own or a command.',
  },
  {
    id: 'numbers',
    layout: 'side',
    title: 'A correction in the scene',
    app: { page: 'app', step: 3 },
    body: () => (
      <>
        <p>
          In the first version each of the six bonds had its length written on it. On a phone, in the dark, that was
          black on black, and too small anyway.
        </p>
        <Prompt who="We say">The numbers cannot be read. Keep the lines, make them gray, drop the numbers.</Prompt>
        <p>That is in the scene, so it is changed there:</p>
        <ol class="gt-steps">
          <li>Open the saved session in the viewer, correct the step, save it again.</li>
          <li>Export the page again.</li>
          <li>
            From the new zip take only <code>data/files.js</code>, and put it over the old one.
          </li>
        </ol>
        <p>The page around it stays as it is.</p>
      </>
    ),
    notes:
      'Expect a few such rounds. Look at the page on a phone, in light and in dark, before you show it to anybody: these mistakes are easy to see and hard to foresee.',
  },
  {
    id: 'back',
    layout: 'side',
    title: 'A correction in the page',
    app: { page: 'app', step: 2 },
    body: () => (
      <>
        <Prompt who="We say">I turned the molecule and now I am lost. How do I get back?</Prompt>
        <Source of="tour-back" />
        <p>
          As soon as somebody touches the picture, a button offers the way back, and Escape does the same. It only shows
          the step again, just as it was saved.
        </p>
        <p>Try it: turn the picture, then press “Back to how it was”.</p>
      </>
    ),
    notes:
      'Every page with a molecule that can be turned needs this. Ask for it in the first request, and it is there.',
  },
  {
    id: 'check',
    layout: 'side',
    title: 'Let it press the buttons',
    app: { page: 'app', step: 0 },
    body: () => (
      <>
        <Output command="npx @molstar/app-cli check gramicidin-tour --press 'A hole right through' --press 'Six bonds in the middle'">
          {checkedWords()}
        </Output>
        <p>
          It opens the page with no network, presses what you name, and says what changed in the picture. So an agent
          knows that its buttons work. Whether the page is good, only somebody who looks at it can say.
        </p>
        <p>
          <a class="gt-download" href={tour.zip.address} download="gramicidin-tour.zip">
            Download the app, {mb(tour.zip.size)}
          </a>
        </p>
      </>
    ),
    notes: 'The zip was packed by molstar-app pack from the changed page. Unzip it, then open index.html.',
  },
  {
    id: 'sources',
    layout: 'text',
    title: 'Where it is from, and where it goes',
    body: () => (
      <div class="gt-stack">
        <ul class="gt-sources">
          <li>
            <Link to="https://www.rcsb.org/structure/1GRM">PDB 1GRM</Link> The structure, the first of five models; the
            six bonds were found by measuring in it.
            <small>Protein Data Bank.</small>
          </li>
          <li>
            <Link to="https://doi.org/10.1016/0014-5793(85)80702-X">Arseniev et al. 1985</Link> Two molecules, head to
            head.
            <small>FEBS Letters 186.</small>
          </li>
          <li>
            <Link to="https://doi.org/10.1073/pnas.68.3.672">Urry 1971</Link> The coil that a chain of alternating hands
            makes, as a channel.
            <small>PNAS 68, 672.</small>
          </li>
          <li>
            <Link to="https://doi.org/10.1007/BF01875422">Finkelstein and Andersen 1981</Link> Ions pass in single file,
            with water.
            <small>Journal of Membrane Biology 59.</small>
          </li>
          <li>
            <Link to="https://doi.org/10.1126/science.1700867">O’Connell et al. 1990</Link> The two meet and part in the
            membrane.
            <small>Science 250.</small>
          </li>
          <li>
            <Link to="https://github.com/molstar/molstar/tree/master/examples/gramicidin-tour">The app itself</Link> The
            scene, the page and the scripts that made them.
            <small>examples/gramicidin-tour, there with version 6.</small>
          </li>
        </ul>
        <p>
          To send it or to publish it: <GuideLink>Send it, or put it on the web</GuideLink>. To make it load faster:{' '}
          <GuideLink>Only what the app needs</GuideLink>.
        </p>
      </div>
    ),
    notes: 'The app names its sources on its own page as well: it will be opened without this guide.',
  },
];
