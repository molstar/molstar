// A lesson in five steps around PDB 1CBS: each step is a few words and a list of parts for the picture.

import {
  angle, background, color, createMount, distance, focus, mountSequence, Parts, Sequence, show, structure,
} from 'molstar'; // biome-ignore format: a list
import { Answers, Holders, Steps } from './lesson.js';

const $ = (id) => document.getElementById(id);
const root = document.documentElement;
const css = (name) => getComputedStyle(root).getPropertyValue(name).trim();

let step = Steps[0];
let answered;

// #region protein
const protein = (opacity = 1) => [
  show('cartoon', 'polymer', {
    color: css('--fold'),
    opacity,
  }),
  show('sticks', 'ligand', { carbons: css('--acid') }),
];
// #endregion

// #region pocket
const O1 = 'resn REA and name O1';
const O2 = 'resn REA and name O2';
const water = 'resn HOH and resi 309';
const holders = ['resi 111+132+134', water];
const label = { size: 0.6 };

const pocket = () => [
  protein(0.25), // the fold steps back
  show('sticks', holders, { carbons: css('--holds') }),
  distance(O1, 'resi 134 and name OH', label),
  distance(O1, 'resi 132 and name NH2', label),
];
// #endregion
const throughWater = [
  distance(O2, water, label), // and on to Arg 111
  distance(water, 'resi 111 and name NH2', label),
];
const intoPocket = focus(holders, {
  radius: 0, // the camera alone
  from: [6, 0, 5],
});

// #region corner
const seen = [water, 'resi 111+134', 'resn REA and name C15+O1+O2'];
const corner = () => [
  angle(O2, water, 'resi 111 and name NH2', {
    size: 0.8,
    color: css('--acid'),
  }),
  focus(seen, {
    radius: 0, // the camera alone
    from: [0, 1, 0],
  }),
];
// #endregion

// #region further
// after the right answer: what holds the water
const further = () => [
  show('sticks', 'resi 54 and polymer', {
    carbons: css('--holds'),
  }),
  distance('resi 54 and name OG1', water, label),
];
// #endregion

// #region steps
const Pictures = {
  carrier: () => [protein(), focus('polymer', { radius: 0 })],
  pocket: () => [pocket(), throughWater, intoPocket],
  water: () => [pocket(), corner()],
  chain: () => [pocket(), throughWater, intoPocket],
  question: () => [pocket(), throughWater, intoPocket, answered?.right && further()],
};

const picture = () => [background(css('--paper')), structure('1cbs', Pictures[step.id]())];
// #endregion

// Mol*'s axes and scale bar have no part in the lesson
const off = { name: 'off', params: {} };
const settings = { overrides: { device: { cameraHelper: { axes: off, scale: off } } } };
const mount = createMount([Parts], { features: [Sequence], config: { settings } });

/** What the pointer is on, in the lesson's words. */
function nameOf(at) {
  if (!at?.name) return undefined;
  if (at.name === 'REA') return 'Retinoic acid';
  if (at.name === 'HOH') return 'Water';
  return `${at.name[0]}${at.name.slice(1).toLowerCase()} ${at.residue}`;
}

const view = mount('picture', picture(), {
  name: 'Retinoic acid in its carrier protein, PDB 1CBS',
  tooltip: ({ at }) => nameOf(at),
});

// #region sequence
/** The chain under the picture: point at a letter and its residue lights up, and the other way round. */
let sequence;
function showChain(isShown) {
  $('letters').parentElement.hidden = !isShown;
  if (isShown) sequence ??= mountSequence('letters', view);
}
// #endregion

// #region answer
view.on('click', ({ at }) => {
  if (at && step.id === 'question') answer(at.residue, nameOf(at));
});

function answer(residue, name) {
  answered = Answers[residue] ?? { text: `That is ${name}. Follow the dashed lines from the acid.` };
  render();
  view.update(picture());
}
// #endregion

// #region light-up
/** A residue named in the text lights up in the picture and in the chain. */
async function point(residue) {
  const plugin = await view.plugin;
  const target = residue ? { chain: 'A', residues: [Number(residue)] } : null;
  plugin?.commands.run('hover.set', { surface: 'lesson', target });
}
// #endregion

// #region turn-back
/** Where the step is seen from, kept as the reader takes hold of the picture. */
let from;
const hold = () => {
  from ??= view.plugin.then((p) => p?.commands.run('camera.snapshot', {}));
  $('back').hidden = false;
};
$('picture').addEventListener('pointermove', (e) => e.buttons && hold(), true);
$('picture').addEventListener('wheel', hold, { capture: true, passive: true });

$('back').onclick = async () => {
  const [plugin, seen] = await Promise.all([view.plugin, from]);
  letGo();
  if (seen?.ok) plugin.commands.run('camera.set', { camera: seen.value, durationMs: 400 });
};
function letGo() {
  from = undefined;
  $('back').hidden = true;
}
// #endregion

function go(to) {
  step = to;
  answered = undefined;
  letGo();
  render();
  document.querySelector('.lesson').scrollTop = 0;
  showChain(step.id === 'chain' || step.id === 'question');
  view.update(picture());
}

function render() {
  const at = Steps.indexOf(step);
  $('steps').innerHTML = Steps.map(
    (s, i) => `<button type="button" data-step="${s.id}" ${s === step ? 'aria-current="step"' : ''}
      class="${i < at ? 'done' : ''}"><i>${i + 1}</i><span>${s.name}</span></button>`,
  ).join('');
  const holders = step.says && Holders.map(
    (h) => `<li tabindex="0" data-residue="${h.residue}"><b>${h.name}</b><span>${step.says(h)}</span></li>`,
  ).join(''); // biome-ignore format: as it is read
  const choices = Holders.map((h) => {
    const isChosen = answered && Answers[h.residue] === answered;
    return `<button type="button" data-residue="${h.residue}" data-answer aria-pressed="${isChosen}">${h.name}</button>`;
  }).join('');
  $('words').innerHTML = `
    <h2>${step.title}</h2>
    ${step.words}
    ${holders ? `<ul>${holders}</ul>` : ''}
    ${step.after ?? ''}
    ${step.id === 'question' ? `<div class="choices">${choices}</div>` : ''}
    ${answered ? `<p class="answer ${answered.right ? 'right' : ''}"><b>${answered.right ? 'Yes.' : 'Not that one.'}</b> ${answered.text}</p>` : ''}`;
  $('from').innerHTML = step.from;
  const next = Steps[at + 1];
  $('next').hidden = !next;
  if (next) $('next').textContent = next.ask;
}

$('steps').onclick = (e) => {
  const id = e.target.closest('button')?.dataset.step;
  if (id) go(Steps.find((s) => s.id === id));
};
$('next').onclick = () => go(Steps[Steps.indexOf(step) + 1]);

const residueAt = (e) => e.target.closest('[data-residue]')?.dataset.residue;
$('words').onpointerover = (e) => point(residueAt(e));
$('words').onpointerleave = () => point();
$('words').onfocusin = (e) => point(residueAt(e));
$('words').onfocusout = () => point();
$('words').onclick = (e) => {
  if (e.target.closest('[data-answer]')) answer(residueAt(e));
};

// #region room
/** The lesson's colors are its style sheet's, and the picture takes them from there. */
$('room').onclick = () => {
  const isDark = root.classList.toggle('dark');
  $('room').setAttribute('aria-pressed', isDark);
  view.update(picture());
};
// #endregion

render();
