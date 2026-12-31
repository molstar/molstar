/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The guide "The standard viewer": the whole Struct* viewer used as it ships, by an address, a tag or a call, and what
// a page says to it. The code is `examples/struct-practical`'s.

import { Code, Prompt, Source } from './code.js';
import type { ViewerSlide } from './viewer-page.js';
import { GuideLink, Link, Page } from './words.js';

const Viewer = 'https://molstar.org/struct-viewer/beta/';

export const ViewerSlides: readonly ViewerSlide[] = [
  {
    id: 'cover',
    layout: 'cover',
    title: 'The standard viewer',
    task: 0,
    body: () => <p class="gt-lead">The whole Struct* viewer, in a link or in your page, with nothing to build</p>,
    notes:
      'Start here if people should explore a structure themselves. The viewer has the tools already; the guide shows how to open it, put it in a page, and tell it what to do.',
  },
  {
    id: 'the-page',
    layout: 'app',
    title: 'A page around it',
    task: 0,
    body: () => <p>A practical for students: questions at the side, and the viewer to find the answers in.</p>,
    notes:
      'They click, select, measure, undo and save. None of that was made for this page: it is what the viewer does. The page adds three questions, and buttons that open the next structure and show the answer.',
  },
  {
    id: 'link',
    layout: 'text',
    title: 'No page at all: a link',
    body: () => (
      <div class="gt-stack">
        <p>What is after the question mark says what is open. Send it, or put it in a text.</p>
        <Code>{`${Viewer}?pdb=1hew`}</Code>
        <table class="gt-table">
          <thead>
            <tr>
              <th scope="col">To open</th>
              <th scope="col">Write</th>
            </tr>
          </thead>
          <tbody>
            <tr>
              <th scope="row">an entry of the PDB, a prediction, a map</th>
              <td>
                <code>pdb=1hew</code>, <code>afdb=P04637</code>, <code>emdb=EMD-30210</code>
              </td>
            </tr>
            <tr>
              <th scope="row">a file on the web</th>
              <td>
                <code>structure-url=https://…</code>
              </td>
            </tr>
            <tr>
              <th scope="row">a scene you saved in the viewer</th>
              <td>
                <code>snapshot-url=https://…</code>
              </td>
            </tr>
            <tr>
              <th scope="row">a scene in MolViewSpec</th>
              <td>
                <code>mvs-url=https://…</code>
              </td>
            </tr>
            <tr>
              <th scope="row">less around the picture</th>
              <td>
                <code>embedded=1</code>, <code>hide-controls=1</code>, <code>theme=dark</code>
              </td>
            </tr>
          </tbody>
        </table>
        <p>
          <Link to={`${Viewer}?pdb=1hew`}>Try the first one</Link>. Links made for Mol*’s viewer of version 5 open as
          well.
        </p>
      </div>
    ),
    notes:
      'A file on the web has to allow other sites to read it: its server sends the header Access-Control-Allow-Origin. The archives do; for your own server it is a setting.',
  },
  {
    id: 'tag',
    layout: 'text',
    title: 'In your page: a tag',
    body: () => (
      <div class="gt-stack">
        <p>A page or a wiki that only takes HTML can frame the same address:</p>
        <Code>{`<iframe src="${Viewer}?pdb=1hew&embedded=1"
  title="Lysozyme with a sugar" style="width: 100%; height: 480px; border: 0"></iframe>`}</Code>
        <p>With npm, the viewer is an element of your page. Its attributes are the words of the address.</p>
        <Code>{`import { defineStructViewerElement } from '@molstar/struct-viewer/element';

defineStructViewerElement();`}</Code>
        <Code>{`<struct-viewer pdb="1hew" theme="light" hide-controls style="height: 480px"></struct-viewer>`}</Code>
        <p>Give it a height. Change an attribute, and the viewer follows.</p>
      </div>
    ),
    notes:
      'In a frame the viewer is a page of its own, and your scripts cannot talk to it. The element can be talked to, and so can the viewer made by a call, on the next slide.',
  },
  {
    id: 'call',
    layout: 'side',
    title: 'In your page: a call',
    task: 0,
    body: () => (
      <>
        <Source of="practical-viewer" />
        <p>
          <code>viewer</code> is the id of an element with a height. Here only the tabs are open at first, because the
          questions need the room.
        </p>
        <p>
          Several viewers can be in one page. Nothing is kept in the browser unless you ask for it, and no key is taken
          from your page until somebody clicks the viewer.
        </p>
      </>
    ),
    notes:
      'npm install @molstar/struct-viewer@dev. Version 6 is in development, and names may still change. The structures here are files beside the page; an entry of the PDB is a load of the kind entry.',
  },
  {
    id: 'another',
    layout: 'side',
    title: 'Another structure',
    task: 1,
    body: () => (
      <>
        <Source of="practical-open" />
        <p>
          Everything a button of the viewer does is a command with a name, and your page can run it.{' '}
          <code>session.clear</code> empties the scene. A load goes the way the first one did.
        </p>
        <p>
          <code>AsPage</code> says who did it: History, near the foot of the tabs, tells the steps of your page from
          those of the person.
        </p>
      </>
    ),
    notes:
      'Hemoglobin with oxygen, PDB 2DN1. To find the command for something, do it by hand once and look at History, or type a word in the palette: Ctrl or Cmd with K.',
  },
  {
    id: 'answer',
    layout: 'side',
    title: 'Show them where to look',
    task: 2,
    answered: true,
    body: () => (
      <>
        <Source of="practical-answer" />
        <p>
          Places are said as a paper says them: <code>B:280</code> is residue 280 of chain B, and <code>B:280.NH1</code>{' '}
          an atom of it. The viewer looks there and draws what is around it.
        </p>
        <p>What your page draws is like the person’s own: they can turn it, change it and undo it.</p>
      </>
    ),
    notes:
      'p53 on DNA, PDB 1TUP: arginine 280 holds a guanine with two bonds. Each answer of the practical was measured in the file before it was written down. Do the same with what an agent tells you.',
  },
  {
    id: 'take-out',
    layout: 'side',
    title: 'What people can take with them',
    task: 0,
    tab: 'export',
    body: () => (
      <>
        <p>Open the parts of Export, and look at what they save.</p>
        <ul class="gt-steps">
          <li>
            <b>Image</b>: a picture for a slide or a paper
          </li>
          <li>
            <b>Session &amp; state</b>: the scene, to go on with later. Here it is what a student hands in
          </li>
          <li>
            <b>Models</b>, <b>Geometry</b>: the atoms as a file, or shapes for a 3D program
          </li>
        </ul>
        <p>
          The viewer on the web also has <b>Web page</b>: the scene as a page that needs no network. That is the start
          of <GuideLink>From the viewer to an app</GuideLink>.
        </p>
      </>
    ),
    notes:
      'A saved scene opens by dropping the file on any Struct* viewer. Put it on a server, and the address with snapshot-url opens it for everybody.',
  },
  {
    id: 'enough',
    layout: 'text',
    title: 'When it is not what you need',
    body: () => (
      <div class="gt-stack">
        <table class="gt-table">
          <thead>
            <tr>
              <th scope="col">You want</th>
              <th scope="col">Go to</th>
            </tr>
          </thead>
          <tbody>
            <tr>
              <th scope="row">fewer tabs, one of your own, your colors</th>
              <td>
                <Page to="docs/struct-viewer-docs-embedding--docs">Embedding</Page>: the same viewer, told what to leave
                out and what to add
              </td>
            </tr>
            <tr>
              <th scope="row">to know what it weighs, and to have less</th>
              <td>
                <Page to="docs/struct-viewer-docs-size--docs">Size</Page>: most of the viewer loads only when somebody
                uses it
              </td>
            </tr>
            <tr>
              <th scope="row">one picture that says one thing, with your own controls</th>
              <td>
                <GuideLink>An app of your own around a molecule</GuideLink>
              </td>
            </tr>
            <tr>
              <th scope="row">your data beside the structure</th>
              <td>
                <GuideLink>Your own data beside a structure</GuideLink>
              </td>
            </tr>
          </tbody>
        </table>
        <Prompt who="You could ask">
          Make a page for our course with the standard Struct* viewer at the right and our four questions at the left.
          Each question opens its own structure. Add a button that shows where the answer is, and check each answer in
          the structure itself.
        </Prompt>
        <p>
          All of the page:{' '}
          <Link to="https://github.com/molstar/molstar/tree/master/examples/struct-practical">
            examples/struct-practical
          </Link>
        </p>
      </div>
    ),
    notes:
      'The first version will not be the last. Try the questions yourself, as a student would, and tell the agent what was in the way.',
  },
];
