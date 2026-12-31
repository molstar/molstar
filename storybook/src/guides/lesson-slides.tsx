/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The guide "A lesson about vitamin A, one request at a time": a page that teaches, whose picture changes with its words.
// Read alone; the code on a slide is a region of the app (`examples/vitamin-a-lesson`), the app beside it the package
// made of it.

import lesson from 'virtual:packed-app/vitamin-a-lesson';
import { Prompt, Source } from './code.js';
import type { LessonState } from './lesson-page.js';
import type { PageSlide } from './packed-page.js';
import { GuideLink, Link, Output } from './words.js';

/** What the check says of the two steps it pressed its way to; from a server it says the same. */
function pressedWords(): string {
  if (!lesson.checked) return `${lesson.uncheckable}\n(No browser was there as this guide was built.)`;
  const lines = lesson.checked.split('\n');
  const server = lines.findIndex((l) => /^\w.* opened from a server/.test(l));
  const mine = lines.slice(0, server < 1 ? undefined : server);
  const pressed = mine.findIndex((l) => l.includes('Through a water?'));
  return pressed < 0 ? mine.join('\n') : [mine[0], '  …', ...mine.slice(pressed)].join('\n');
}

export const LessonSlides: readonly PageSlide<LessonState>[] = [
  {
    id: 'cover',
    layout: 'cover',
    title: 'A lesson about vitamin A, one request at a time',
    app: { step: 'carrier', bare: true },
    body: () => <p class="gt-lead">Five steps, a structure that follows the words, and a question to click</p>,
    notes:
      'For anyone who explains something with a structure: a teacher, an author, a lab with a result to show. The requests here are the milestones; the smaller corrections between them are left out, and yours will need some as well.',
  },
  {
    id: 'the-app',
    layout: 'app',
    title: 'What we will build',
    app: { step: 'carrier' },
    body: () => <p>Go through it as a student would. At the end it asks you something.</p>,
    notes:
      'The page is a lesson with a picture in it, not a viewer with a text beside it: it offers nothing that is not about the lesson. It is plain HTML, CSS and JavaScript, about 200 lines of code and a file with the words.',
  },
  {
    id: 'first',
    layout: 'side',
    title: 'Say who it is for',
    app: { step: 'carrier', made: 'carrier' },
    body: () => (
      <>
        <Prompt>
          Make a page for my biology class about the protein that carries vitamin A’s acid, PDB 1CBS. The structure
          large, few words beside it, warm like paper. Take the facts from papers, and cite them.
        </Prompt>
        <Source of="protein" />
        <p>
          The picture is a list of parts: the fold, and the acid in it. Their colors come from the page’s own style
          sheet, so that the word “retinoic acid” and the molecule are the same orange.
        </p>
      </>
    ),
    notes:
      'The class, the size and the tone decide more than any detail of the picture. An agent that does not know them makes a viewer.',
  },
  {
    id: 'pocket',
    layout: 'side',
    title: 'A step is a few words and a picture',
    app: { step: 'pocket', made: 'pocket' },
    body: () => (
      <>
        <Prompt>
          Next step: what holds the acid in there? Go close, show the distances, and let me point at a residue in the
          text to find it.
        </Prompt>
        <Source of="pocket" />
        <p>Mol* measures the distances in the file. The parts of the first step are used again, with the fold paler.</p>
      </>
    ),
    notes:
      'Tyr 134 and Arg 132 touch the acid, 2.6 and 2.7 Å away. Arg 111 does not: a water sits between them. Selections are in the words of PyMOL here; those of ChimeraX, VMD and Jmol are read as well.',
  },
  {
    id: 'looked',
    layout: 'side',
    title: 'Look at it, then say what is wrong',
    app: { step: 'pocket', made: 'pocket' },
    body: () => (
      <>
        <p>The first version of these steps worked, and did not look right:</p>
        <ul class="gt-list">
          <li>
            <strong>The numbers hid what they measure.</strong> We had asked for large ones. They covered the dashed
            lines, and are smaller now.
          </li>
          <li>
            <strong>The picture ended in a hard edge,</strong> right beside the text. Now it fades into the paper.
          </li>
          <li>
            <strong>The papers stood between the text and the button.</strong> They moved to the foot of the page.
          </li>
        </ul>
        <Prompt>The numbers cover the lines they belong to. Make them smaller.</Prompt>
        <p>Say what you see and for whom it is wrong. How to mend it can be left to the agent.</p>
      </>
    ),
    notes:
      'These are from the making of this very page. None of them is an error that a program could report: somebody has to look. A small change is quick, so it is worth asking for.',
  },
  {
    id: 'water',
    layout: 'side',
    title: 'Turn the picture for the reader',
    app: { step: 'water', made: 'water' },
    body: () => (
      <>
        <Prompt>
          Arg 111 holds on through a water. Make that a step of its own, seen from where the corner lies flat.
        </Prompt>
        <Source of="corner" />
        <p>
          A step says where it is seen from. When the reader goes on, the page hands over the next step’s whole list;
          Mol* changes what is different, and the camera travels there.
        </p>
      </>
    ),
    notes:
      'The angle is at the water, from the acid’s oxygen to Arg 111. Nobody writes the code that takes the last step away. A reader who turned the picture gets a button that turns it back.',
  },
  {
    id: 'told',
    layout: 'side',
    title: 'What Mol* can tell, it tells',
    app: { step: 'water', made: 'water' },
    body: () => (
      <>
        <p>
          That step did not come out at first. We wanted a little more room around the corner, wrote{' '}
          <code>radius: 1</code>, and the view was from the wrong side. The browser’s console had the answer:
        </p>
        <Output command="Console">[molstar] focus(…): 'from' is of the camera alone: write radius: 0 beside it</Output>
        <p>An agent that reads the console corrects this by itself. So ask it to:</p>
        <Prompt>Before you show me a step, open the page and read the console.</Prompt>
      </>
    ),
    notes:
      'While you build, mount(…, { guide: true }) prints every problem as it comes; without it the first one is printed, once. A wrong residue or molecule name is told in the same way, with the names that are in the file.',
  },
  {
    id: 'see',
    layout: 'side',
    title: 'The agent asks what is in the picture',
    app: { step: 'water', made: 'water' },
    body: () => (
      <>
        <p>Did the angle come out right? You look. An agent can have the page opened, its buttons pressed, and read:</p>
        <Output
          command={`npx @molstar/app-cli check vitamin-a-lesson\n  --press "What holds it in there?" --press "Through a water?"`}
        >
          {pressedWords()}
        </Output>
        <p>
          The angle, and the atoms it is between. The two distances have made way for it. Whether it is a good picture
          is still for you to say.
        </p>
      </>
    ),
    notes:
      'This is what the command said about the page beside it as this guide was built. In the page’s own code, await view.describe() gives the same words for the picture as it is.',
  },
  {
    id: 'chain',
    layout: 'side',
    title: 'A second view of the same molecule',
    app: { step: 'chain', made: 'chain' },
    body: () => (
      <>
        <Prompt>My students confuse “close in space” with “close in the chain”. Can they see both?</Prompt>
        <Source of="sequence" />
        <p>
          The sequence has an element of its own on the page, and is one with the picture. Point at 134, 132 and 111 in
          the text, and watch both.
        </p>
      </>
    ),
    notes:
      'The request names what the students get wrong, not a feature. It is Seq*, which comes with Mol*, and is there only for the two steps that need it. It works the other way round, too.',
  },
  {
    id: 'question',
    layout: 'side',
    title: 'A click is an answer',
    app: { step: 'question', answer: 132 },
    body: () => (
      <>
        <Prompt>
          End with a question they answer by clicking the structure. If they are wrong, give a hint, not the answer.
        </Prompt>
        <Source of="answer" />
        <p>
          Mol* says which residue was clicked. The question, the hints and what is right are the lesson’s. Now try the
          right one.
        </p>
      </>
    ),
    notes:
      'The three buttons do the same for someone who uses a keyboard. Whoever clicks something else is told what it was: that needs only its name, which comes with the click.',
  },
  {
    id: 'further',
    layout: 'side',
    title: 'The right answer opens the next question',
    app: { step: 'question', answer: 111 },
    body: () => (
      <>
        <p>Whoever found it out wants to know more:</p>
        <Prompt who="A student might ask">And what holds the water?</Prompt>
        <Source of="further" />
        <p>
          The agent looks around the water in the file, and finds Thr 54, 3.0 Å away. It is now what you see after the
          right answer.
        </p>
      </>
    ),
    notes:
      'A second water, 2.7 Å away, holds this one as well. From there a chain of waters runs to the entrance of the pocket and keeps the protein firm: Vaezeslami and coworkers, 2008.',
  },
  {
    id: 'room',
    layout: 'side',
    title: 'It has to work in the room',
    app: { step: 'question', answer: 111, isDark: true },
    body: () => (
      <>
        <Prompt>We show this in a dark lecture hall, and the paper color is too bright there.</Prompt>
        <Source of="room" />
        <p>
          The colors are variables of the style sheet, and there are two sets of them. The page, the structure and the
          sequence change together.
        </p>
      </>
    ),
    notes:
      'It is a button, not the computer’s setting: the same laptop shows the page in the classroom and in the hall. Because the picture takes its colors from the page, it needed no list of its own.',
  },
  {
    id: 'check',
    layout: 'side',
    title: 'Follow one sentence back',
    app: { step: 'chain' },
    body: () => (
      <>
        <p>
          An agent can be wrong, and so can a teacher. Under each step stands where it is from: a paper, or the file
          that was measured.
        </p>
        <Prompt>Another paper says Arg 112, not 111. Which one is right?</Prompt>
        <p>
          Both. The file starts counting at the second residue; UniProt and that paper count the Met before it, too. A
          student will meet both numbers, so the lesson now says so.
        </p>
        <Prompt>Go through every sentence and show me the place in the paper it comes from.</Prompt>
      </>
    ),
    notes:
      'Kleywegt 1994 and the PDB file say 111; Tomlinson 2021 says 112, as UniProt counts. The distances and the angle come from the deposited file, so anyone who measures again gets the same numbers.',
  },
  {
    id: 'yours',
    layout: 'side',
    title: 'The words are yours to change',
    app: { step: 'water' },
    body: () => (
      <>
        <p>We asked for one more thing, for the next year:</p>
        <Prompt>Keep the text in a file of its own, so that I can change it without you.</Prompt>
        <Source of="step" />
        <p>
          A sentence can be rewritten or translated there, and nothing else has to be touched. For a lesson about
          another molecule, give an agent this folder and say what should be different.
        </p>
      </>
    ),
    notes: 'It is lesson.js in the app’s folder. The pictures are in app.js, under the same names as the steps.',
  },
  {
    id: 'sources',
    layout: 'text',
    title: 'Where it is all from',
    body: () => (
      <div class="gt-stack">
        <ul class="gt-sources">
          <li>
            <Link to="https://doi.org/10.1016/S0969-2126(94)00125-1">Kleywegt et al. 1994</Link> The structure, and the
            three residues that hold the acid.
            <small>Structure 2, 1241–1258; PDB 1CBS, where the distances and the angle are measured.</small>
          </li>
          <li>
            <Link to="https://pmc.ncbi.nlm.nih.gov/articles/PMC7869897/">Tomlinson et al. 2021</Link> A water bridges to
            the arginine, there numbered 112.
            <small>Acta Crystallographica D 77.</small>
          </li>
          <li>
            <Link to="https://doi.org/10.1194/jlr.R030833">Al Tanoury et al. 2013</Link> Vitamin A acts mainly through
            retinoic acid, which regulates genes.
            <small>Journal of Lipid Research 54, 1761–1775.</small>
          </li>
          <li>
            <Link to="https://doi.org/10.1016/j.jmb.2006.08.059">Vaezeslami et al. 2006</Link> and{' '}
            <Link to="https://doi.org/10.1107/S0907444908032216">2008</Link> The protein keeps the acid dissolved and
            brings it to the nucleus; its chain of waters.
            <small>Journal of Molecular Biology 363, 687–701; Acta Crystallographica D 64, 1228–1239.</small>
          </li>
          <li>
            <Link to="https://github.com/molstar/molstar/tree/master/examples/vitamin-a-lesson">The app itself</Link>{' '}
            The page, its words and its script.
            <small>examples/vitamin-a-lesson, there with version 6.</small>
          </li>
        </ul>
        <p class="gt-lead">
          Now the class needs an address: <GuideLink>Send it, or put it on the web</GuideLink>.
        </p>
      </div>
    ),
    notes: 'The lesson names them on its own page as well: it will be opened without this guide.',
  },
];
