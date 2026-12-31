/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The drawings that are no molecule: columns, dots on a scale, two chromosomes. Plain SVG and HTML, in the talk's colors.

import { Potency, Survival, Swap } from './numbers.js';

const $ = (id) => document.getElementById(id);

export function drawSurvival() {
  const y = (percent) => 300 - percent * 3;
  $('survival').innerHTML = `
    <svg viewBox="0 -14 1000 350" role="img" aria-label="${Survival.map((s) => `${s.years}: ${s.alive}%`).join(', ')}">
      <path class="axis" d="M0 300H1000" />
      ${Survival.map((s, i) => {
        const x = 20 + i * 200;
        return `<g class="${s.now ? 'now' : ''}">
          <title>${s.years}: ${s.alive}%</title>
          <path class="bar" d="M${x} 300V${y(s.alive) + 6}q0 -6 6 -6h148q6 0 6 6V300Z" />
          <text class="value" x="${x + 12}" y="${y(s.alive) + 40}">${s.alive}%</text>
          <text class="years" x="${x + 80}" y="328">${s.years}</text>
        </g>`;
      }).join('')}
    </svg>`;
}

/** A row for each mutant, its dot on a scale of powers of ten; `point` is told whose row the pointer is on. */
export function drawPotency(point) {
  const [from, to] = [-1, 4];
  const at = (nM) => (100 * (Math.log10(nM) - from)) / (to - from);
  const ticks = [1, 10, 100, 1000];
  $('potency').innerHTML = `
    ${Potency.map(
      ({ name, nM, residue, other }) => `
      <button type="button" class="${other ? 'other' : name === 'T315I' ? 'lost' : ''}" data-residue="${residue ?? ''}">
        <b>${name}</b><i style="--at: ${at(nM)}%"></i><span>${nM}</span>
      </button>`,
    ).join('')}
    <p class="scale"><b></b><i>${ticks.map((t) => `<u style="--at: ${at(t)}%">${t}</u>`).join('')}</i><span>nM</span></p>`;
  const residueAt = (e) => Number(e.target.closest?.('[data-residue]')?.dataset.residue) || undefined;
  $('potency').onpointerover = (e) => point(residueAt(e));
  $('potency').onpointerleave = () => point();
  $('potency').addEventListener('focusin', (e) => point(residueAt(e)));
  $('potency').addEventListener('focusout', () => point());
}

/** The rows of a residue, lit from the picture. */
export function lightRows(residue) {
  for (const row of $('potency').querySelectorAll('button'))
    row.classList.toggle('lit', !!residue && Number(row.dataset.residue) === residue);
}

export function drawSwap() {
  const px = 4.4;
  const { nine, twentyTwo } = Swap;
  /** Pieces end to end, to scale, the whole with round ends. */
  const chromosome = (id, y, pieces) => {
    const length = pieces.reduce((sum, [, l]) => sum + l * px, 0);
    let x = 0;
    return `<clipPath id="${id}"><rect x="0" y="${y}" width="${length}" height="34" rx="17" /></clipPath>
      <g clip-path="url(#${id})">${pieces
        .map(([of, l], i) => {
          const rect = `<rect class="${of}" x="${x + (i ? 1.5 : 0)}" y="${y}" width="${l * px}" height="34" />`;
          x += l * px;
          return rect;
        })
        .join('')}</g>`;
  };
  const [nineTip, tip] = [nine.length - nine.at, twentyTwo.length - twentyTwo.at];
  $('swap').innerHTML = `
    <svg viewBox="0 0 900 300" preserveAspectRatio="xMinYMid" role="img" aria-label="Chromosomes 9 and 22 break and swap their ends">
      <text y="16">Chromosome 9</text>${chromosome('c9', 28, [['nine', nine.at], ['nine', nineTip]])}
      <text x="650" y="16">Chromosome 22</text>
      <g transform="translate(650 0)">${chromosome('c22', 28, [['other', twentyTwo.at], ['other', tip]])}</g>
      <path class="becomes" d="M450 92v52m-9 -10l9 10l9 -10" />
      <text y="186">9, longer</text>${chromosome('d9', 198, [['nine', nine.at], ['other', tip]])}
      <text x="720" y="186" class="ph">Philadelphia</text>
      <g transform="translate(720 0)">${chromosome('ph', 198, [['other', twentyTwo.at], ['nine', nineTip]])}</g>
      <path class="lead" d="M${720 + twentyTwo.at * px} 238v26" />
      <text class="ph gene" x="${720 + twentyTwo.at * px}" y="290">BCR-ABL</text>
    </svg>`;
} // biome-ignore format: as it is read
