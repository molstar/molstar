/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the article does by itself: the letters of the twelve pairs. A pair that is pointed at is lit in the picture, once
// there is one; the way back is a button and Escape. It knows of the picture only its plugin (`connect`).

export const blue = '#3f78cf';
export const orange = '#e08a3c';

const $ = (id) => document.getElementById(id);
const Names = { A: 'adenine', C: 'cytosine', G: 'guanine', T: 'thymine' };
const Partner = { A: 'T', C: 'G', G: 'C', T: 'A' };
const chain = [...'CGCGAATTCGCG'];

let run;
let lit = null;

$('ladder').innerHTML = chain
  .map((letter, i) => {
    const name = `Pair ${i + 1}: ${Names[letter]} and ${Names[Partner[letter]]}`;
    return `<button type="button" data-pair="${i + 1}" aria-label="${name}"><b>${letter}</b><i></i><b>${Partner[letter]}</b></button>`;
  })
  .join('');

/** The two of a pair: 1 to 12 up the one chain, 13 to 24 down the other. */
const pair = (n) => [
  { chain: 'A', residue: n },
  { chain: 'B', residue: 25 - n },
];
const light = (e) => {
  const n = Number(e.target.closest?.('button')?.dataset.pair);
  lit = n ? pair(n) : null;
  run?.('hover.set', { surface: 'letters', target: lit });
};
$('ladder').onpointerover = light;
$('ladder').addEventListener('focusin', light);
$('ladder').onpointerleave = () => light({ target: {} });
$('ladder').addEventListener('focusout', () => light({ target: {} }));

// (pressed: the picture is asked for)
$('ladder').onclick = () => $('still')?.click();

/** The words of the tooltip: `cytosine, pairs with guanine`. */
export const tip = ({ at }) => {
  const letter = at?.name?.replace('D', '');
  return Names[letter] ? `${Names[letter]}, pairs with ${Names[Partner[letter]]}` : null;
};

/** The picture is there: the letters light it, and there is a way back once it was turned. */
export async function connect(plugin) {
  run = (command, args = {}) => plugin.commands.run(command, args);
  const { value: camera } = await run('camera.snapshot');
  if (lit) run('hover.set', { surface: 'letters', target: lit });
  const back = $('back');
  const turned = () => (back.hidden = false);
  $('picture').addEventListener('pointerdown', turned);
  $('picture').addEventListener('wheel', (e) => (e.ctrlKey || e.metaKey) && turned(), { passive: true });
  back.onclick = () => {
    back.hidden = true;
    run('camera.set', { camera, durationMs: 500 });
  };
  addEventListener('keydown', (e) => e.key === 'Escape' && !back.hidden && back.onclick());
}
