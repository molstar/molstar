/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The guide "Send it, or put it on the web": what goes with a page that uses Mol*, who can open it how, and where to put it.
// The package, its sizes and the command's words are of the app as it was packed for this Storybook.

import packed from 'virtual:packed-app/hemoglobin-exhibit';
import type { Child } from '@molstar/ui/dom';
import { Prompt } from './code.js';
import type { PageSlide } from './packed-page.js';
import type { ExhibitState } from './exhibit-page.js';

const mb = (bytes: number) => `${(bytes / 1e6).toFixed(1)} MB`;

/** What the command printed. */
const Output = (props: { command: string; children: string }): Child => (
  <pre class="gt-output" tabIndex={0}>
    <b>{props.command}</b>
    {`\n${props.children.trimEnd()}`}
  </pre>
);

/** What is packed, and how it opens; the advice after it is the next slides'. */
const packedWords = packed.packed.replace(/(\nIt opens [^\n]*)[\s\S]*/, '$1\n…');
/** The first lines of what is in the picture; from a server it says the same. */
const firstOf = (checked: string | undefined) => {
  const lines = checked?.split('\n');
  const server = lines?.findIndex((l) => /^\w.* opened from a server/.test(l)) ?? -1;
  if (!lines || server < 1) return checked;
  return [...lines.slice(0, Math.min(server, 7)), '    …', lines[server], '    …'].join('\n');
};

const Link = (props: { to: string; children: string }): Child => (
  <a href={props.to} target="_blank" rel="noreferrer">
    {props.children}
  </a>
);

export const PublishSlides: readonly PageSlide<ExhibitState>[] = [
  {
    id: 'cover',
    layout: 'cover',
    title: 'Send it, or put it on the web',
    app: { place: 'lungs', view: 'whole', bare: true },
    body: () => <p class="gt-lead">From a folder on your computer to a page that anyone can open</p>,
    notes:
      'The app is made for a screen at a school’s open day: how the blood takes oxygen in the lungs and gives it to the muscles. Any page that uses Mol* goes the same way, those of the other two guides too.',
  },
  {
    id: 'missing',
    layout: 'side',
    title: 'The folder is not all of it',
    app: { place: 'lungs', view: 'whole' },
    body: () => (
      <>
        <ul class="gt-files">
          <li>
            index.html <span>the page</span>
          </li>
          <li>
            style.css <span>its look</span>
          </li>
          <li>
            app.js <span>its script</span>
          </li>
          <li>
            shapes.json <span>its numbers</span>
          </li>
        </ul>
        <p>
          Two things the page needs are not in it: Mol* itself, and the two structures, 2DN1 and 2DN2. They come over
          the network.
        </p>
        <p>
          A school hall often has no network. And opened by a double click, a browser refuses it even the files that are
          there: a page from a disk may not read its neighbors.
        </p>
        <Prompt>Pack the app so that it runs on the screen in the hall, with no network.</Prompt>
      </>
    ),
    notes:
      'That a page “works here” often means that a small server runs in the background. The agent started it; the computer in the hall has none.',
  },
  {
    id: 'pack',
    layout: 'side',
    title: 'One command puts everything in',
    app: { place: 'muscle', view: 'whole' },
    body: () => (
      <>
        <Output command="npx @molstar/app-cli pack hemoglobin-exhibit -o hemoglobin-exhibit.zip">{packedWords}</Output>
        <p>
          It read the script, found that it asks for 2DN1, 2DN2 and shapes.json, and packed all three under the
          addresses the code uses. The code did not change, and neither did your folder.
        </p>
        <p>The app beside this is that package.</p>
      </>
    ),
    notes:
      'The command does what an agent would otherwise have to work out each time. An app that needs something else can use its steps one by one: runtime, data, inline, zip. It is on npm once version 6 is.',
  },
  {
    id: 'check',
    layout: 'side',
    title: 'Try it with no network, before others do',
    app: { place: 'muscle', view: 'iron' },
    body: () => (
      <>
        <p>An agent cannot see whether a page works on another computer. This opens it with the network cut off:</p>
        <Output command="npx @molstar/app-cli check hemoglobin-exhibit">
          {firstOf(packed.checked) ?? `${packed.uncheckable}\n(No browser was there as this guide was built.)`}
        </Output>
        <p>
          It tells in words what is in the picture. Had something been left out, it would name it, and the line that
          packs it.
        </p>
      </>
    ),
    notes:
      'It opens the page twice, from a disk and from a server, because browsers treat the two differently. It presses no buttons: so press each of yours once. A structure whose name your code puts together from pieces is not found when it is packed: name it, with --data.',
  },
  {
    id: 'send',
    layout: 'side',
    title: 'Send it',
    app: { place: 'muscle', view: 'gap' },
    body: () => (
      <>
        <p>
          <a class="gt-download" href={packed.zip.address} download="hemoglobin-exhibit.zip">
            Download hemoglobin-exhibit.zip, {mb(packed.zip.size)}
          </a>
        </p>
        <p>Write this with it:</p>
        <Prompt who="You write">Unzip it first, then open index.html in the folder. It needs no internet.</Prompt>
        <p>
          “Unzip it first” matters: Windows shows what is inside a zip as if it were a folder, but a page opened there
          finds none of its files.
        </p>
        <p>Try it yourself: turn the network off, then open it.</p>
      </>
    ),
    notes:
      'A shared drive or the course system is better than mail for this: many mail systems refuse attachments with scripts in them, some even inside a zip.',
  },
  {
    id: 'forms',
    layout: 'text',
    title: 'Three forms of the same app',
    body: () => (
      <table class="gt-table">
        <thead>
          <tr>
            <th scope="col">You make</th>
            <th scope="col">A visitor loads</th>
            <th scope="col">Opens by a double click</th>
            <th scope="col">Good for</th>
          </tr>
        </thead>
        <tbody>
          <tr>
            <th scope="row">
              A folder or its zip <br />
              <code>-o hemoglobin-exhibit.zip</code>
            </th>
            <td data-says="A visitor loads">{mb(packed.folder.gzipped)}</td>
            <td data-says="Opens by a double click:">Yes</td>
            <td>Sending it, and most web pages. The app’s source is inside, for whoever goes on with it.</td>
          </tr>
          <tr>
            <th scope="row">
              One HTML file <br />
              <code>-o hemoglobin-exhibit.html</code>
            </th>
            <td data-says="A visitor loads">{mb(packed.page.gzipped)}</td>
            <td data-says="Opens by a double click:">Yes</td>
            <td>
              Where only a single file can go. <a href={packed.page.address}>Open it</a>
            </td>
          </tr>
          <tr>
            <th scope="row">
              Modules <br />
              <code>-o site --layout modules</code>
            </th>
            <td>{mb(packed.modules.gzipped)} at most, about half of it before the first picture</td>
            <td data-says="Opens by a double click:">No, from a server only</td>
            <td>
              A web page many people visit: the picture is there sooner. <a href={packed.modules.address}>Open it</a>
            </td>
          </tr>
        </tbody>
      </table>
    ),
    notes:
      'Most of it is Mol* with everything it can do. An app that imports only the parts it uses is about a third smaller. If you do not know which form to take, take the first.',
  },
  {
    id: 'pages',
    layout: 'side',
    title: 'Put it on the web with GitHub Pages',
    app: { place: 'lungs', view: 'iron' },
    body: () => (
      <>
        <p>Free, and it stays. All of it works in the browser:</p>
        <ol class="gt-steps">
          <li>
            Unzip the package. On <Link to="https://github.com/new">github.com/new</Link>, make a public repository, for
            example <code>hemoglobin-exhibit</code>.
          </li>
          <li>
            Choose “uploading an existing file” and drop in what is <em>inside</em> the folder, so that{' '}
            <code>index.html</code> is at the top. Commit.
          </li>
          <li>
            Under Settings, Pages, choose “Deploy from a branch”, then <code>main</code> and <code>/ (root)</code>.
            Save.
          </li>
          <li>
            After a minute or two it is at <code>https://your-name.github.io/hemoglobin-exhibit/</code>.
          </li>
        </ol>
        <p>An agent with access to your GitHub can do the same. It should ask you first: a public page is public.</p>
      </>
    ),
    notes:
      'To change the page, change the app, pack it again and upload it over the old one: the history keeps every version. GitHub’s page takes files of up to 25 MB; the command warns of a larger one.',
  },
  {
    id: 'where',
    layout: 'text',
    title: 'Where we would put it',
    body: () => (
      <table class="gt-table">
        <thead>
          <tr>
            <th scope="col">You want</th>
            <th scope="col">We would take</th>
            <th scope="col">Because</th>
          </tr>
        </thead>
        <tbody>
          <tr>
            <th scope="row">To show a few people, today</th>
            <td>
              <Link to="https://app.netlify.com/drop">Netlify Drop</Link>
            </td>
            <td>Drop the folder on the page, get a link. Whoever has the link sees it.</td>
          </tr>
          <tr>
            <th scope="row">A page for a class or a lab</th>
            <td>
              <Link to="https://docs.github.com/pages">GitHub Pages</Link>
            </td>
            <td>Free, keeps every version, and others can improve it.</td>
          </tr>
          <tr>
            <th scope="row">Students on a slow network</th>
            <td>The zip, in the course system</td>
            <td>Loaded once, then it needs no network. Try it on a computer of the classroom.</td>
          </tr>
          <tr>
            <th scope="row">To go with a paper</th>
            <td>
              GitHub Pages, and a copy on <Link to="https://zenodo.org">Zenodo</Link>
            </td>
            <td>Links die; a DOI stays. Put the DOI on the page.</td>
          </tr>
          <tr>
            <th scope="row">Something not published yet</th>
            <td>The zip, or your institution’s own server</td>
            <td>An address that nobody was told is still public.</td>
          </tr>
        </tbody>
      </table>
    ),
    notes:
      'These are our own picks; any place that serves files will do, for the app needs no server of its own. Limits and prices change, so look at the host’s page.',
  },
  {
    id: 'before',
    layout: 'side',
    title: 'Before you give out the address',
    app: { place: 'lungs', view: 'gap' },
    body: () => (
      <>
        <ul class="gt-list">
          <li>Open it on another computer, and on a phone.</li>
          <li>Let somebody use it who has not seen it, and watch. Change what they stumble over, then pack again.</li>
          <li>Is every source named on the page itself, with its license?</li>
          <li>May the data be public? All of it can be downloaded, the numbers and the structures too.</li>
          <li>
            The package has the app’s source, in <code>source/</code>. To leave it out: <code>--no-source</code>.
          </li>
          <li>Keep your folder. The next version is packed from it again, not mended in the package.</li>
        </ul>
        <Prompt>Check the packed page once more, then tell me what in it others will be able to read.</Prompt>
      </>
    ),
    notes:
      'The package holds the exact version of Mol* it was made with. It will look the same next year, and it will not get newer by itself either.',
  },
];
