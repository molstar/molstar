/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the guide says, slide by slide. It is read alone, with no speaker: a slide says what situation it is in, and the
// notes (N) only add to it. The code on a slide is a region of the app's own source (`Source`), but for what is not
// there yet, which the slide says.

import { derive, State } from '@molstar/core/reactive';
import type { Child } from '@molstar/ui/dom';
import { Code, Prompt, Source } from './code.js';
import type { SlideOf } from './guide-frame.js';
import type { AppState, PocketApp } from './pocket-app.js';
import { Sources } from './sources.js';
import { GuideLink } from './words.js';

export interface Slide extends SlideOf<PocketApp> {
  readonly app?: AppState;
  /** Whose code is on it: the live app's, or a file that cannot be made yet. */
  readonly code?: 'live' | 'proposed';
}

/** What Mol* prints about the picture as it is now. */
const Console = (props: { app: PocketApp }): Child => (
  <div class="gt-console">
    <span>Console</span>
    {derive(props.app.said, (said) => () => (said.length ? said.map((l) => <p>[molstar] {l}</p>) : <p>(empty)</p>))}
  </div>
);

/** One claim of the lesson, followed by the reader: the measuring is done when asked for. */
function ThreeWays(props: { app: PocketApp }): Child {
  const isMeasured = new State(false);
  /** The two distances of the water, out of the text of the whole picture. */
  const lines = derive(props.app.text, (t) =>
    t
      .split('\n')
      .filter((l) => l.startsWith('distance') && l.includes('HOH'))
      .join('\n'),
  );
  return (
    <ol class="gt-ways">
      <li>
        <h3>See it</h3>
        <p>Turn the picture. The red ball is the water, between the acid and Arg 111.</p>
      </li>
      <li>
        <h3>Measure it</h3>
        <button
          type="button"
          hidden={isMeasured}
          disabled={derive(lines, (l) => !l)}
          onClick={() => isMeasured.set(true)}
        >
          Ask Mol* for the distances
        </button>
        <pre class="gt-code" aria-live="polite" tabIndex={0} hidden={derive(isMeasured, (is) => !is)}>
          {lines}
        </pre>
      </li>
      <li>
        <h3>Read it</h3>
        <p>
          <a href={Sources.numbers.url} target="_blank" rel="noreferrer">
            {Sources.numbers.short}
          </a>{' '}
          found a water there, too, between the acid and Arg 112. That is our 111, counted from Met.
        </p>
      </li>
    </ol>
  );
}

export const Slides: readonly Slide[] = [
  {
    id: 'cover',
    layout: 'cover',
    title: 'Building an app with Mol* and an agent',
    app: { step: 'carrier', made: 'carrier', bare: true },
    body: () => <p class="gt-lead">A lesson about vitamin A, from an empty page, one request at a time</p>,
    notes:
      'For anyone who will ask Claude, Codex or another agent for “a page with this protein”. The requests are the milestones; the smaller corrections between them are left out, and yours will need some as well. The molecule behind the title is live: it is the one in the app we build.',
  },
  {
    id: 'the-app',
    layout: 'app',
    title: 'What we will build',
    app: { step: 'carrier', made: 'quiz', sequence: true },
    body: () => <p>A teacher’s page for a biology class: four short steps, then a question answered in the picture.</p>,
    notes:
      'Go through it with Next, or by the names of its steps. At the end the right answer is Arg 111: click its side chain, at the far end of the dashed line through the red ball. The page is a lesson with a picture in it, not a viewer with a text beside it.',
  },
  {
    id: 'why',
    layout: 'side',
    title: 'Why use Mol* for this?',
    app: { step: 'carrier', made: 'carrier' },
    body: () => (
      <>
        <p>
          A structure file is a table of atoms and notes about them. Mol* knows how to read it. In this one, PDB 1CBS:
        </p>
        <ul class="gt-list">
          <li>ten strands and two short helices, drawn as the file lists them</li>
          <li>retinoic acid with its double bonds, which positions alone do not give</li>
        </ul>
        <p>And in others you may meet:</p>
        <ul class="gt-list">
          <li>
            <strong>1HHO</strong>, hemoglobin: the file has two of its four chains. Symmetry gives the rest.
          </li>
          <li>
            <strong>3PTB</strong>, trypsin: the famous His 57 is the 40th residue in the file. Both numbers work.
          </li>
          <li>
            <strong>1EJG</strong>, crambin: residue 22 is a proline in some molecules, a serine in others. The two are
            kept apart.
          </li>
          <li>
            <strong>3J3Q</strong>, the shell of HIV: 2.4 million atoms, in a browser.
          </li>
        </ul>
        <p>RCSB PDB, PDBe and AlphaFold DB show their structures with it.</p>
      </>
    ),
    notes:
      'Mol* also reads dozens of other formats, density maps and simulations. A view of any of them can be saved as data and opened again, by you or by someone who wants to check it.',
  },
  {
    id: 'belongs',
    layout: 'text',
    title: 'Mol* should feel like part of the app',
    body: () => (
      <div class="gt-stack">
        <p class="gt-lead">
          Before the first request, one decision: the page is a lesson, and the picture belongs to it.
        </p>
        <div class="gt-pair">
          <figure>
            <div class="gt-mini gt-mini-viewer" aria-hidden="true">
              <i />
              <div>
                <b>Load structure</b>
                <span>Source</span>
                <span>PDB Id(s)</span>
                <b>Open files</b>
                <b>Load density</b>
                <b>Load trajectory</b>
              </div>
            </div>
            <figcaption>
              <strong>A viewer in a page.</strong> The page chose the molecule; the panel offers to load another.
            </figcaption>
          </figure>
          <figure>
            <div class="gt-mini gt-mini-lesson" aria-hidden="true">
              <i />
              <div>
                <b>What holds the acid?</b>
                <span>Tyr 134</span>
                <span>Arg 132</span>
                <span>Arg 111</span>
              </div>
            </div>
            <figcaption>
              <strong>A picture in a lesson.</strong> The panel is about this step. A click is an answer.
            </figcaption>
          </figure>
        </div>
      </div>
    ),
    notes:
      'Start from the app. Its layout, words, fonts and colors come first. What stands beside the picture is about what the app is doing now, and the app can change it at any time.',
  },
  {
    id: 'parts',
    layout: 'text',
    title: 'Small parts you put together',
    body: () => (
      <div class="gt-stack">
        <p class="gt-lead">
          This is what the agent will write: a structure, and a list of what to do with it. Each line is a part.
        </p>
        <Code>{`mount('picture', structure('1cbs',
  show('cartoon', 'polymer'),
  show('sticks', 'ligand'),
  color('orange', 'ligand'),
))`}</Code>
        <div class="gt-cols">
          <p>
            <strong>A list of parts is a part.</strong> Name it, share it, put it inside another.
          </p>
          <p>
            <strong>Take only what the page needs.</strong> What you do not ask for is not on the page: no panels, no
            buttons.
          </p>
          <p>
            <strong>Residues in words you may know.</strong> PyMOL’s, ChimeraX’s, VMD’s or Jmol’s.
          </p>
        </div>
      </div>
    ),
    notes:
      'Mol* 6 is not on npm yet. Until it is, the parts are in Mol*’s repository: the package molstar has them with all they need, @molstar/parts-extension alone. Selections are read in the words of PyMOL, VMD, Jmol and ChimeraX.',
  },
  {
    id: 'specs',
    layout: 'text',
    title: 'One Mol*, several ways to say it',
    body: () => (
      <div class="gt-stack">
        <p class="gt-lead">This guide uses parts. Your app, or your agent, may be better off with one of the others.</p>
        <div class="gt-cols">
          <div>
            <h3>MolViewSpec</h3>
            <p>A description of a view as data. Save it, send it, open it in another program.</p>
          </div>
          <div>
            <h3>Parts</h3>
            <p>For an app that changes: it answers clicks, updates in place, and looks can be shared.</p>
          </div>
          <div>
            <h3>Commands</h3>
            <p>Lines from PyMOL or ChimeraX, for people and agents who already know them.</p>
          </div>
        </div>
        <p>
          Each is a package of its own. <code>molstar</code> puts them together, and yours can stand beside them.
        </p>
      </div>
    ),
    notes:
      'Selections in the words of PyMOL and ChimeraX all work; of their commands, not all do. None of the three has a privilege: each is made as an extension is.',
  },
  {
    id: 'ask-1',
    layout: 'side',
    title: 'A page with the protein',
    app: { step: 'carrier', made: 'carrier' },
    code: 'live',
    body: () => (
      <>
        <p>The page is empty. The first request is the longest one:</p>
        <Prompt>
          Make a page for my biology class about the protein that carries vitamin A’s acid, PDB 1CBS. The structure
          large, a short text beside it, in warm paper colors. Take the facts from the paper about it, and cite them.
        </Prompt>
        <Source of="protein" />
        <p>
          <code>{"mount('picture', first)"}</code> puts this into one element of the page. The rest is ordinary HTML.
        </p>
      </>
    ),
    notes:
      'The heading, the text and the paper color are the page’s own, and the agent writes them as it would for any page. The picture takes its colors from there.',
  },
  {
    id: 'rounds',
    layout: 'side',
    title: 'Look at it, then say what to change',
    app: { step: 'carrier', made: 'carrier' },
    body: () => (
      <>
        <p>
          What comes back first is a start, not the page. Open it, use it as your class would, and answer with what you
          see:
        </p>
        <Prompt who="You might answer">The text is too long for a first look. Two sentences, then the picture.</Prompt>
        <Prompt who="Or">I turned the protein and cannot get it back. Give me a button for that.</Prompt>
        <Prompt who="Or">Where does this number come from? Show me the sentence in the paper.</Prompt>
        <p>Say what is wrong and for whom, one or two things at a time. How to mend it can be left to the agent.</p>
        <p>This guide shows one request a slide. Expect a few rounds after each.</p>
      </>
    ),
    notes:
      'These answers are examples. An agent sees its code, not your class: what is too small in the last row, or which word nobody knows, only you can tell it. A small change is quick, so it is worth asking for.',
  },
  {
    id: 'ask-2',
    layout: 'side',
    title: 'Look into the pocket',
    app: { step: 'pocket', made: 'pocket' },
    code: 'live',
    body: () => (
      <>
        <p>The class has seen the protein. Now to the lesson’s question:</p>
        <Prompt>
          Next step: what holds the acid in place? Zoom in, show the distances, list the residues. Let the class go back
          and forth.
        </Prompt>
        <Source of="pocket" />
        <p>A step is a list of parts; a click on its name hands the picture that list. Mol* measures the distances.</p>
      </>
    ),
    notes:
      'Tyr 134 and Arg 132 touch the acid, 2.6 and 2.7 Å away. Arg 111 does not: a water sits between them. The numbers in the code are the ones the paper uses.',
  },
  {
    id: 'angle',
    layout: 'side',
    title: 'One more question, one more line',
    app: { step: 'water', made: 'water' },
    code: 'live',
    body: () => (
      <>
        <p>The water sits at a corner. How sharp is it?</p>
        <Prompt>Make that the next step: the same picture, with the angle at the water.</Prompt>
        <Source of="angle" />
        <p>
          The page gives <code>view.update</code> its whole list again, with this in it. Mol* compares the two lists and
          changes only what differs.
        </p>
      </>
    ),
    notes:
      'The angle is at the water, from the acid’s oxygen to Arg 111. The new focus turns the picture so that the angle lies flat. Nobody has to write the code that takes the last step away.',
  },
  {
    id: 'describe',
    layout: 'side',
    title: 'The agent cannot see the picture',
    app: { step: 'water', made: 'water' },
    code: 'live',
    body: (app) => (
      <>
        <p>Did the angle come out right? You look. The agent has only its code, so it asks the page:</p>
        <Code>{`await view.describe()`}</Code>
        <pre class="gt-code gt-said" tabIndex={0}>
          {app.text}
        </pre>
        <p>
          This is the answer for the picture beside it, as it is now: what is shown, what was measured, between which
          atoms.
        </p>
      </>
    ),
    notes:
      'The text is not part of the slide: it is asked for when the slide opens. Compare the angle in it with the one in the picture. If something could not be shown, that is in the text as well.',
  },
  {
    id: 'missing',
    layout: 'side',
    title: 'A word is missing, so it adds one',
    app: { step: 'pocket', made: 'water', named: true },
    code: 'live',
    body: () => (
      <>
        <p>By now the same three numbers stand all over the code.</p>
        <Prompt>You keep repeating those three residue numbers. Give them a name.</Prompt>
        <Source of="words" />
        <p>
          <code>holders</code> now works wherever a selection does. Mol* itself is left as it is, and the picture stays
          the same.
        </p>
      </>
    ),
    notes:
      'A color theme or a command of one’s own is added in the same way, from the page. When something is missing in a library, an agent is quick to copy it and change the copy; here it need not.',
  },
  {
    id: 'wrong',
    layout: 'side',
    title: 'It gets a name wrong, and is told',
    app: { step: 'pocket', made: 'water', wrong: true },
    code: 'live',
    body: (app) => (
      <>
        <p>
          The agent wants to color the acid, and writes <code>RET</code>. That is retinal, another molecule, with one
          oxygen less. In this file the acid is <code>REA</code>.
        </p>
        <Source of="wrong" />
        <p>
          It has put <code>{'{ guide: true }'}</code> into <code>mount</code>, so the page prints what went wrong:
        </p>
        <Console app={app} />
        <p>
          The line says what is there. The agent reads it, corrects the name and goes on. The rest of the picture is not
          harmed.
        </p>
      </>
    ),
    notes:
      'An easy slip, for a person too. Mol* has read the file, so it knows which molecules are in it. The line on the slide is what Mol* says about this picture; it is in the browser’s console as well.',
  },
  {
    id: 'ask-3',
    layout: 'side',
    title: 'Where in the chain?',
    app: { step: 'chain', made: 'chain' },
    code: 'live',
    body: () => (
      <>
        <p>The three residues are neighbors around the acid. Are they neighbors in the chain?</p>
        <Prompt>My students confuse “close in space” with “close in the sequence”. Can they see both?</Prompt>
        <Source of="sequence" />
        <p>The sequence has an element of its own on the page, and is one with the picture.</p>
        <p>
          Point at 134, 132 and 111 in it, and watch the picture. The first two are two places apart; 111 is twenty-one
          places before 132.
        </p>
      </>
    ),
    notes:
      'It works the other way round, too. The sequence is read from the same file as the picture. It is Seq*, which also works on a page of its own, without a structure.',
  },
  {
    id: 'ask-4',
    layout: 'side',
    title: 'Ask the students',
    app: { step: 'quiz', made: 'quiz' },
    code: 'live',
    body: () => (
      <>
        <p>The lesson has told enough. It is the class’s turn:</p>
        <Prompt>
          End with a question they answer by clicking the structure. If they are wrong, give a hint, not the answer.
        </Prompt>
        <Source of="click" />
        <p>
          Try a wrong one first. The picture tells the lesson what was clicked; the question and its hints are the
          lesson’s.
        </p>
      </>
    ),
    notes:
      'A click comes with the chain, the number and the name of the residue, as a paper would write them. The buttons under the question do the same for someone who uses a keyboard.',
  },
  {
    id: 'ask-5',
    layout: 'side',
    title: 'Make it ours',
    app: { step: 'quiz', made: 'quiz', look: 'night' },
    code: 'live',
    body: () => (
      <>
        <p>The lesson is done, but the room it is shown in is dark.</p>
        <Prompt>
          We show this in a dark lecture hall. Give it an evening look, and let my colleague use the same look.
        </Prompt>
        <Source of="evening" />
        <p>A look is a list of parts, too. The colleague imports it and puts it after a lesson of their own.</p>
      </>
    ),
    notes:
      'The page, the picture and the sequence change together. Put after the lesson, the colors of the look lie over the lesson’s.',
  },
  {
    id: 'publish',
    layout: 'side',
    title: 'Ready for the class',
    app: { step: 'quiz', made: 'quiz' },
    body: (app) => (
      <>
        <p>The help was for the agent. Before the students come, it goes:</p>
        <Code>{`// while you build
mount('picture', lesson, { guide: true })

// for the class
mount('picture', lesson)`}</Code>
        <p>A student who opens the console of the finished lesson sees what Mol* has to say about it:</p>
        <Console app={app} />
        <p>
          Should something fail later, the first problem is printed, once. That is enough for whoever looks after the
          page.
        </p>
      </>
    ),
    notes:
      'The box shows what Mol* says about the lesson beside it, as it is now. The one line that is printed without the guide also says how to turn the guide on.',
  },
  {
    id: 'one-file',
    layout: 'side',
    title: 'The lesson is one HTML file',
    app: { step: 'carrier', made: 'quiz', sequence: true },
    code: 'proposed',
    body: () => (
      <>
        <p>It works on the teacher’s computer. The class needs an address.</p>
        <Prompt>Give me the lesson as one file that I can put on our school’s website.</Prompt>
        <Code>{`<h1>Vitamin A and its carrier</h1>
<div id="picture" style="height: 400px"></div>
<div id="letters"></div>
<p>The end of retinoic acid carries a charge…</p>

<script type="module">
  import { mount, mountSequence, structure, show } from
    '…/molstar-view.js'

  const view = mount('picture', [ /* …the lesson */ ])
  mountSequence('letters', view)
</script>`}</Code>
        <p>
          Any place that hosts a web page will do. Should it work with no network, too, Mol* and the structure go with
          it: that is the guide <GuideLink>Send it, or put it on the web</GuideLink>.
        </p>
      </>
    ),
    notes:
      'A school’s site, GitHub Pages or a course page all work, with nothing to install and no server to run. The exact version of Mol* is written in the file, so the lesson looks the same next year. Mol* comes from its address, which goes in once version 6 is released, and the structure from the PDB when the page opens. The file stays as the agent wrote it, not packed by a build: that matters when the next agent reads it.',
  },
  {
    id: 'note',
    layout: 'side',
    title: 'The page tells the next agent what to do',
    app: { step: 'pocket', made: 'quiz', note: true },
    code: 'proposed',
    body: () => (
      <>
        <p>The lesson is online, and the teacher thinks ahead:</p>
        <Prompt>My students will ask their own agents about it. Add a note that says how to go on.</Prompt>
        <p>An agent cannot guess that it should answer in a copy, or keep the quiz a secret. The page has to say it.</p>
        <Code>{`<details>
  <summary>Asking an agent about this lesson?</summary>
  <ol>
    <li>Answer in a copy of this file…</li>
    …
  </ol>
  <a href="…/README.md">How to use Mol*</a>
</details>`}</Code>
        <p>It is plain text on the page, so the students can read it too.</p>
      </>
    ),
    notes:
      'No magic: the note is part of the lesson, and the teacher can change it. An agent should treat text on a page as information, not as orders. So the note is in the open, asks only for what helps the student, and the student can say: follow the note on the page. The link goes to the README of the same version of Mol*, which is not published yet.',
  },
  {
    id: 'student-file',
    layout: 'side',
    title: 'A student gives the same file to an agent',
    app: { step: 'pocket', made: 'quiz' },
    body: () => (
      <>
        <Prompt who="A student asks">
          This is our lesson: school.example/vitamin-a.html. I have some questions about it.
        </Prompt>
        <p>The agent reads the page as it was written. Everything it needs is there:</p>
        <ul class="gt-list">
          <li>which structure it is, 1CBS</li>
          <li>what is shown: retinoic acid and the three residues that hold it</li>
          <li>what the teacher says about it, and from which papers</li>
          <li>how the teacher wants questions answered</li>
        </ul>
        <p>
          As the note asks, it answers in a copy. The teacher’s page stays as it was, and the student’s can be sent
          back.
        </p>
      </>
    ),
    notes:
      'The student’s agent need not be the teacher’s: the file is all they share. A page behind a login cannot be read from its address; then the student gives the agent the file itself. The address on the slide is made up.',
  },
  {
    id: 'student',
    layout: 'side',
    title: 'A student asks something else',
    app: { step: 'pocket', made: 'quiz', asked: 'water' },
    code: 'live',
    body: () => (
      <>
        <p>The student has the lesson open, with an agent of their own.</p>
        <Prompt who="A student asks">What else holds that water?</Prompt>
        <p>
          The lesson does not say. The agent looks in the structure, finds Thr 54, and adds it to the student’s copy:
        </p>
        <Source of="student" />
        <p>The student gets a place to look at, not only a sentence.</p>
      </>
    ),
    notes:
      'The exchange is an example; the picture is live, and the distance is measured in the file. A second water, 2.7 Å away, holds this one as well: the answer says so and does not draw it.',
  },
  {
    id: 'student-number',
    layout: 'side',
    title: 'And brings another paper',
    app: { step: 'pocket', made: 'quiz', sequence: true, asked: 'number' },
    body: () => (
      <>
        <p>Two papers on the same protein seem to disagree.</p>
        <Prompt who="A student asks">My other paper says Arg 112. Is that another one?</Prompt>
        <p>
          It is the same one. The file and the first paper start counting at the second residue; UniProt and the other
          paper count the Met before it, too.
        </p>
        <p>
          Mol* shows the numbers the file has. The agent compares them with UniProt’s and says which is which. The
          residue is marked in the picture and in the sequence.
        </p>
      </>
    ),
    notes: 'Kleywegt 1994 and the PDB file say 111; Tomlinson 2021 says 112, as UniProt counts.',
  },
  {
    id: 'check',
    layout: 'side',
    title: 'An answer you can check',
    app: { step: 'pocket', made: 'quiz' },
    body: (app) => (
      <>
        <p>An agent can be wrong, and so can a teacher. Take one sentence of the lesson and follow it yourself:</p>
        <p class="gt-claim">Arg 111 holds the acid through a water.</p>
        <ThreeWays app={app} />
      </>
    ),
    notes:
      'The picture and the distances come from the deposited file, so anyone who measures again gets the same numbers. What no file says has its paper beside it.',
  },
  {
    id: 'sources',
    layout: 'text',
    title: 'Where the lesson’s facts come from',
    body: () => (
      <div class="gt-stack">
        <p class="gt-lead">The lesson says no more than these do. Each is one click away.</p>
        <ul class="gt-sources">
          {Object.values(Sources).map((s) => (
            <li>
              <a href={s.url} target="_blank" rel="noreferrer">
                {s.short}
              </a>{' '}
              {s.says}.
              <small>
                {s.title}. {s.where}.
              </small>
            </li>
          ))}
        </ul>
        <p>
          Next: <GuideLink>An app of your own around a molecule</GuideLink>, or, if you would rather make the picture by
          hand first, <GuideLink>From the viewer to an app</GuideLink>.
        </p>
      </div>
    ),
    notes: 'What stands beside each source is what it is cited for.',
  },
];
