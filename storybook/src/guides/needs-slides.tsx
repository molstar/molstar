/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The guide "A page that opens fast": a still in front of the picture, then the three ways to put Mol* in a page, chosen
// by how one works (their sizes are close). The sizes are of the pages as they were packed for this Storybook, the code is theirs.

import helix from 'virtual:packed-app/double-helix';
import { Prompt, Source } from './code.js';
import type { HelixState } from './helix-page.js';
import type { PageSlide } from './packed-page.js';
import { GuideLink, kb, Link, mb, Output } from './words.js';

const { ways, html, full, first } = helix;
const size = (way: keyof typeof ways) => mb(ways[way].gzipped);

/** What is packed; the advice after it is another guide's. */
const words = (packed: string) => packed.replace(/\n\nIt opens [\s\S]*/, '');

export const NeedsSlides: readonly PageSlide<HelixState>[] = [
  {
    id: 'cover',
    layout: 'cover',
    title: 'A page that opens fast',
    app: { way: 'still', bare: true },
    body: () => <p class="gt-lead">A small picture of a molecule, in a page that has to be quick</p>,
    notes:
      'A viewer for molecules is large next to an article. A visitor should not have to wait for it before reading. This guide shows what helps most, and then the ways to put Mol* in a page.',
  },
  {
    id: 'the-page',
    layout: 'app',
    title: 'The page',
    app: { way: 'still' },
    body: () => (
      <p>People come to read, many on a phone. The picture is one small part, and it should not hold them up.</p>
    ),
    notes:
      'An article for an encyclopedia or a course. Press “Turn it in 3D”, turn the molecule, then point at a pair of letters. The structure is PDB 1BNA, twelve pairs of DNA; the sources are at the foot of the page.',
  },
  {
    id: 'still',
    layout: 'side',
    title: 'Show a still, and load Mol* when it is asked for',
    app: { way: 'still' },
    body: () => (
      <>
        <Prompt>Most readers will never turn it. Show them an image, and bring Mol* when they press it.</Prompt>
        <Source of="still" />
        <p>
          The page opens with {kb(first)}. With Mol* from the start it would be {size('ready-made')}. The rest comes for
          those who press. Try it.
        </p>
        <p>
          Pack it with <code>--layout modules</code>, for a server. As a folder to open by a double click, Mol* is a
          script of the page and is loaded with it.
        </p>
      </>
    ),
    notes:
      'The image is made of the live picture itself, by a small script that runs its export.image command, so the two match. For most pages molstar-app check with --still does it. It has no background of its own, so it stands on a light page and on a dark one. Make it again when the picture changes.',
  },
  {
    id: 'looked',
    layout: 'side',
    title: 'Then we looked at it',
    app: { way: 'still' },
    body: () => (
      <>
        <p>The first version worked. Two things were wrong with it all the same.</p>
        <Prompt>The button covers the foot of the helix. Put it in a corner.</Prompt>
        <Prompt>I press a pair of letters before the molecule is there, and nothing happens.</Prompt>
        <p>
          The letters now bring the picture as well, and the pair is lit in it once it is there. Try C and G at the
          start.
        </p>
      </>
    ),
    notes:
      'Neither is an error that a program finds. Whatever loads late needs an answer to one question: what if somebody is quicker? Ask your agent to press everything before the picture is there.',
  },
  {
    id: 'ready-made',
    layout: 'side',
    title: 'Then, how Mol* gets in: the ready-made file',
    app: { way: 'ready-made' },
    body: () => (
      <>
        <Prompt>Put this DNA into my article: one chain blue, the other orange, standing upright.</Prompt>
        <Source of="ready-made" />
        <p>
          Everything comes from <code>molstar</code>, one file that is made already. There is nothing to install and
          nothing to build. When the page is drawn again with another color, only the color changes.
        </p>
      </>
    ),
    notes:
      'This is how the apps in the other guides are made, too. The structure is a file beside the page; rotate stands the helix up, and focus looks at it from the side.',
  },
  {
    id: 'light',
    layout: 'side',
    title: 'The command picks the file',
    app: { way: 'ready-made' },
    body: () => (
      <>
        <Output command="npx @molstar/app-cli pack double-helix -o double-helix">
          {words(ways['ready-made'].packed)}
        </Output>
        <p>
          It read the code. Nothing there needs the sequence viewer, particles or WebGPU, so it took the light file:{' '}
          {size('ready-made')} for a visitor to load. With <code>--full</code> it would be {mb(full.gzipped)}.
        </p>
        <p>
          As <a href={html.address}>one HTML file</a> it is {mb(html.size)}, with Mol* and the structure in it: its long
          scripts are compressed, and the page unpacks them by itself.
        </p>
      </>
    ),
    notes:
      'Should the app need something that the light file lacks, a line in the picture says so as it runs. If the code names one of the three, or a saved scene uses one, the command takes the full file by itself.',
  },
  {
    id: 'parts',
    layout: 'side',
    title: 'Or import the parts',
    app: { way: 'parts' },
    body: () => (
      <>
        <Prompt>Our site is built with npm. Import only what the picture uses.</Prompt>
        <Source of="parts" />
        <p>
          The rest of the code stays as it was, and so does the size: {size('parts')}. A picture of a molecule needs
          most of what is in the light file.
        </p>
        <p>
          Do it when the site has a build anyway, when you write TypeScript, or when you want to choose what Mol*
          consists of.
        </p>
      </>
    ),
    notes:
      'Whatever is not imported is not there: a scene saved from the viewer, for example, needs SavedSession next to Parts.',
  },
  {
    id: 'canvas',
    layout: 'side',
    title: 'Or a canvas, and commands',
    app: { way: 'canvas-first' },
    body: () => (
      <>
        <Prompt>We make the page ourselves. We only need the molecule, and commands for it.</Prompt>
        <Source of="canvas" />
        <p>
          It draws the structure in Mol*’s own look and takes commands. There is no <code>show</code>, no{' '}
          <code>color</code>, no <code>label</code>.
        </p>
        <p>
          You decide everything after that. This first picture has the helix seen from its end, with the water of the
          crystal around it, in Mol*’s colors.
        </p>
      </>
    ),
    notes: 'The picture beside this is that first version, live. Turn it, and the helix appears.',
  },
  {
    id: 'canvas-look',
    layout: 'side',
    title: 'What parts say in a line, a canvas is told',
    app: { way: 'canvas' },
    body: () => (
      <>
        <Prompt>I look at it from its end. Same view and same colors as before, and no water.</Prompt>
        <Source of="canvas-look" />
        <p>
          Now it looks the same. But each command does something once: to change the picture later, your code has to
          know what is there already. And it had to find the angle by looking.
        </p>
      </>
    ),
    notes:
      'The number 62 is a distance in ångström, tried until the helix filled its place as in the other two. With parts, focus works that out, on a phone as well.',
  },
  {
    id: 'three',
    layout: 'text',
    title: 'Choose by how you work',
    body: () => (
      <div class="gt-stack">
        <table class="gt-table">
          <thead>
            <tr>
              <th scope="col">You take</th>
              <th scope="col">Take it when</th>
              <th scope="col">You need</th>
              <th scope="col">It cannot</th>
            </tr>
          </thead>
          <tbody>
            <tr>
              <th scope="row">
                The ready-made file <br />
                <code>molstar</code>
              </th>
              <td data-says="Take it when">you want a page, soon</td>
              <td data-says="You need:">Nothing</td>
              <td data-says="It cannot:">
                show sequences or particles, or draw with WebGPU, unless it is the full file, {mb(full.gzipped)}
              </td>
            </tr>
            <tr>
              <th scope="row">
                The parts <br />
                <code>@molstar/parts-extension</code>
              </th>
              <td data-says="Take it when">your site has a build, and you describe pictures</td>
              <td data-says="You need:">npm and a build</td>
              <td data-says="It cannot:">do what you did not import</td>
            </tr>
            <tr>
              <th scope="row">
                A canvas <br />
                <code>@molstar/struct-viewer/canvas</code>
              </th>
              <td data-says="Take it when">you make an app of your own around it</td>
              <td data-says="You need:">npm and a build</td>
              <td data-says="It cannot:">
                be described as a picture: no parts, no labels or measurements unless you add them, everything by
                commands
              </td>
            </tr>
          </tbody>
        </table>
        <p>
          Size does not decide it. For this picture a visitor loads {size('ready-made')}, {size('parts')} or{' '}
          {size('canvas')}: whatever a page does with a molecule, it has to read, build and draw it. The still in front
          saves nearly all of that, for everybody who does not press.
        </p>
      </div>
    ),
    notes:
      'Each size is all that a browser takes to show the page: Mol*, the page and the structure, compressed as servers send it. They were measured as this guide was built. The structure is the least of it.',
  },
  {
    id: 'which',
    layout: 'text',
    title: 'What we would do',
    body: () => (
      <div class="gt-stack">
        <ol class="gt-steps">
          <li>If the picture is beside the point, put a still in front of it. This is what readers notice.</li>
          <li>Take the ready-made file. The command picks the light one when it is enough.</li>
          <li>Look at the data: a large structure can weigh more than Mol*. Keep the part you show.</li>
          <li>Import the parts, or take a canvas, when that suits the way you make the page.</li>
        </ol>
        <p>
          How the page gets to others: <GuideLink>Send it, or put it on the web</GuideLink>. The page of this guide,
          with its three ways:{' '}
          <Link to="https://github.com/molstar/molstar/tree/master/examples/double-helix">examples/double-helix</Link>.
        </p>
      </div>
    ),
    notes:
      'For this page a small script kept the atoms and the few tables that drawing needs. An agent can do that for your structure; ask it to keep the script. The example is at its address once version 6 is there.',
  },
];
