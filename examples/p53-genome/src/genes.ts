/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Effects } from './ring.js';

/** A row of the table, by its columns' names. */
export type Gene = Record<string, string>;

/** A table with a header, a row an object. */
export async function readTable(url: string): Promise<Gene[]> {
  const [head, ...rows] = (await (await fetch(url)).text())
    .trim()
    .split(/\r?\n/)
    .map((line) => line.split('\t'));
  return rows.map((row) => Object.fromEntries(head.map((name, i) => [name, row[i] ?? ''])));
}

function el<K extends keyof HTMLElementTagNameMap>(tag: K, className: string, ...children: (Node | string)[]) {
  const made = document.createElement(tag);
  made.className = className;
  made.append(...children);
  return made;
}

/** The genes by what they do, which is the legend of the ring's colors too, and the words about the one chosen. */
export class GeneList {
  private readonly buttons = new Map<Gene, HTMLButtonElement>();

  constructor(
    list: HTMLElement,
    private readonly about: HTMLElement,
    genes: readonly Gene[],
    choose: (gene: Gene) => void,
  ) {
    for (const [effect, { name, color }] of Object.entries(Effects)) {
      const group = el('section', 'group', el('h2', '', name));
      group.style.setProperty('--effect', color);
      for (const gene of genes.filter((g) => g.effect === effect)) {
        const button = el('button', '', el('span', 'name', gene.gene), el('span', 'where', gene.chromosome));
        button.type = 'button';
        button.onclick = () => choose(gene);
        this.buttons.set(gene, button);
        group.append(button);
      }
      list.append(group);
    }
  }

  show(gene?: Gene) {
    for (const [g, button] of this.buttons) button.setAttribute('aria-pressed', `${g === gene}`);
    if (!gene) return this.about.replaceChildren(el('p', '', 'Choose a gene, here or on the ring.'));
    const from = +gene.start;
    const to = +gene.end;
    const place = `${gene.chromosome}: ${from.toLocaleString('en')} to ${to.toLocaleString('en')}`;
    this.about.style.setProperty('--effect', Effects[gene.effect as keyof typeof Effects].color);
    this.about.replaceChildren(
      el('h2', '', gene.gene),
      el('p', '', `${gene.about[0].toUpperCase()}${gene.about.slice(1)}.`),
      el('p', 'where', place, el('br', ''), `${((to - from) / 1000).toFixed(1)} thousand letters`),
    );
  }
}
