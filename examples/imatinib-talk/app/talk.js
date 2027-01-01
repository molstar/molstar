/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The talk: one slide at a time, by keys, by the buttons, or by its address (`#pocket`).

import { drawPotency, drawSurvival, drawSwap, lightRows } from './charts.js';

const $ = (id) => document.getElementById(id);
const slides = [...document.querySelectorAll('.slide')];
const deck = document.body;
let now;

// #region stills
/** Mol* comes once the first slide is there; until then, and on paper, each slide has its still. */
const pictures = new Promise((ready) => setTimeout(() => ready(import('./pictures.js')), 50));

async function picture(slide) {
  const { still } = slide.dataset;
  deck.dataset.live = 'no';
  if (!still) return;
  const { showPicture } = await pictures;
  // (gone on meanwhile)
  if (now !== slide) return;
  await showPicture(still);
  if (now === slide) deck.dataset.live = 'yes';
}
// #endregion

function go(slide) {
  if (!slide || slide === now) return;
  now = slide;
  for (const s of slides) s.classList.toggle('now', s === slide);
  const at = slides.indexOf(slide);
  $('at').textContent = `${at + 1} / ${slides.length}`;
  $('back').disabled = !at;
  $('next').disabled = at === slides.length - 1;
  history.replaceState(null, '', `#${slide.id}`);
  picture(slide).catch((e) => console.warn(e));
}
const step = (by) => go(slides[slides.indexOf(now) + by]);
const fromAddress = () => go(slides.find((s) => `#${s.id}` === location.hash) ?? now ?? slides[0]);

$('back').onclick = () => step(-1);
$('next').onclick = () => step(1);
addEventListener('hashchange', fromAddress);

// #region keys
const Keys = {
  ArrowRight: () => step(1),
  PageDown: () => step(1), // what a presenter's remote sends
  ' ': () => step(1),
  ArrowLeft: () => step(-1),
  PageUp: () => step(-1),
  Home: () => go(slides[0]),
  End: () => go(slides.at(-1)),
  f: () => (document.fullscreenElement ? document.exitFullscreen() : document.documentElement.requestFullscreen()),
  n: () => deck.classList.toggle('with-notes'),
};
addEventListener('keydown', (e) => {
  if (e.ctrlKey || e.metaKey || e.altKey || !Keys[e.key]) return;
  // (a button is pressed by the space)
  if (e.key === ' ' && e.target.closest?.('button')) return;
  e.preventDefault();
  Keys[e.key]();
});
// #endregion

drawSwap();
drawSurvival();
// #region both-ways
// a row lights its residue in the molecule, a residue its rows
drawPotency(async (residue) => (await pictures).light(residue));
pictures.then(({ onPoint }) => onPoint(lightRows));
// #endregion
fromAddress();
