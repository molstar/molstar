/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page around a scene that was made in the viewer: its steps by buttons of our own, and over the picture the chain,
// amino acid by amino acid. The words of the steps are the scene's.

const { createMount, SavedSession } = molstar;
const $ = (id) => document.getElementById(id);

// #region tour-letters
/** One molecule, from where the two meet to the end; small letters are right-handed. */
const chain = [...'VGAlAvVvWlWlWlW'];
const Names = { A: 'Alanine', G: 'Glycine', L: 'Leucine', V: 'Valine', W: 'Tryptophan' };
const isMirror = (letter) => letter !== letter.toUpperCase();

function nameOf(residue) {
  const letter = chain[residue - 1];
  if (!letter) return residue === 16 ? 'Ethanolamine, the end of the chain' : null;
  return `${Names[letter.toUpperCase()]} ${residue}${isMirror(letter) ? ', right-handed' : ''}`;
}
// #endregion

// (without Mol*'s axes and scale bar)
const off = { name: 'off', params: {} };
const settings = { overrides: { device: { cameraHelper: { axes: off, scale: off } } } };
const mount = createMount([SavedSession], { config: { settings } });

const view = mount(
  'picture',
  { session: './scene.molsx' },
  { name: document.title, tooltip: ({ at }) => (at ? nameOf(at.residue) : null) },
);

/** Runs a command of Mol*, in the scene as it is. */
async function run(command, args = {}) {
  const plugin = await view.plugin;
  return plugin?.commands.run(command, args);
}

let steps = [];
let shown = 0;

// #region tour-steps
function go(i) {
  shown = i;
  const { key, title, description } = steps[i];
  $('name').textContent = title;
  $('text').textContent = description;
  run('snapshot.apply', { key });
  mark(i);
}

view.ready.then(async () => {
  steps = (await view.plugin).models.snapshots.steps.value;
  $('steps').append(...steps.map(({ title }, i) => button(title, () => go(i))));
  go(0);
});
// #endregion

function button(text, press) {
  const it = document.createElement('button');
  it.type = 'button';
  it.textContent = text;
  if (press) it.onclick = press;
  return it;
}

/** The step that is shown, among the buttons; it is as it was saved. */
function mark(i) {
  for (const [n, step] of [...$('steps').children].entries()) step.ariaCurrent = n === i ? 'step' : 'false';
  $('back').hidden = true;
}

view.ready.then(({ ok, issues }) => ok || console.warn(issues));

// #region tour-chain
const light = (target) => run('hover.set', { surface: 'chain', target });

function letterOf(molecule, residue) {
  const letter = button(chain[residue - 1].toUpperCase());
  letter.title = letter.ariaLabel = nameOf(residue);
  letter.className = isMirror(chain[residue - 1]) ? `${molecule} mirror` : molecule;
  letter.onpointerenter = letter.onfocus = () => light({ chain: molecule, residue });
  letter.onpointerleave = letter.onblur = () => light(null);
  return letter;
}
// #endregion

// (from the one end of the tunnel to the middle, and on to the other)
const residues = chain.map((_, i) => i + 1);
$('chain').append(...residues.toReversed().map((n) => letterOf('A', n)), ...residues.map((n) => letterOf('B', n)));

// #region tour-back
const left = () => ($('back').hidden = !steps.length);
$('picture').addEventListener('pointerdown', left);
$('picture').addEventListener('wheel', (e) => (e.ctrlKey || e.metaKey) && left(), { passive: true });
$('back').onclick = () => go(shown);
addEventListener('keydown', (e) => e.key === 'Escape' && !$('back').hidden && go(shown));
// #endregion
