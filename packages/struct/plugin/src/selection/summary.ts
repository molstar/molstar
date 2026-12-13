/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection's summary parts (plugin › Selection, Words): a structure's part (`Part`), a history entry (`Entry`),
// what names them (`Wording`) and the summary's words by kind. The live selection's (`model.ts`), made when read.

import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { NodeSelected, SelectedPart, SelectionEntry } from './model.js';
import type { Parts, Sel } from './sel.js';
import { addCounts, countsOf } from './reader.js';
import type { Counts, ElementBundle, Ref, Target } from './types.js';
import { atomWords, lociRuns, type Numbering, type WordsPart } from './words.js';

type Nodes = ReadonlyMap<Ref, NodeSelected>;

/** How the words name things: the numbering, a structure's name (several named). */
export interface Wording {
  readonly numbering: () => Numbering;
  readonly name: (ref: Ref) => string;
}

/** A value kept with the numbering it was made in: made again when read in another. */
export class ByNumbering {
  #numbering?: Numbering;
  #value = '';
  get(numbering: Numbering, make: () => string): string {
    if (this.#numbering !== numbering) {
      this.#value = make();
      this.#numbering = numbering;
    }
    return this.#value;
  }
}

/**
 * The atoms' words of the parts by structure, then the other kinds' (`summaryLabel`); `forName` the words for a name
 * (the first range, "…" where more follow).
 */
export function partsWords(
  parts: ReadonlyMap<Ref, Sel | StructureElement.Loci>,
  count: Counts,
  nodes: Nodes,
  wording: Wording,
  forName = false,
): string {
  const n = wording.numbering();
  const list: WordsPart[] = [...parts].map(([ref, p]) => {
    const loci = 'loci' in p ? p.loci : p;
    return { name: wording.name(ref), loci, runs: () => ('runs' in p ? p.runs(n) : lociRuns(loci, n)) };
  });
  return summaryLabel(count, nodes, atomWords(list, count, n, { forName }));
}

export class Part implements SelectedPart {
  #bundle?: ElementBundle;
  #count?: Counts;
  readonly #words = new ByNumbering();
  constructor(
    readonly sel: Sel,
    private readonly wording: Wording,
  ) {}
  get bundle() {
    return (this.#bundle ??= StructureElement.Bundle.fromLoci(this.sel.loci));
  }
  get count() {
    return (this.#count ??= this.sel.counts);
  }
  get words() {
    const n = this.wording.numbering();
    return this.#words.get(n, () => atomWords([{ loci: this.sel.loci, runs: () => this.sel.runs(n) }], this.count, n));
  }
}

export class Entry implements SelectionEntry {
  #target?: Target;
  #count?: Counts;
  readonly #label = new ByNumbering();
  constructor(
    readonly parts: Parts,
    private readonly write: (parts: Parts) => Target,
    private readonly wording: Wording,
    readonly nodes: Nodes = new Map(),
  ) {}
  get target() {
    return (this.#target ??= this.write(this.parts));
  }
  get count() {
    return (this.#count ??= sumCounts(this.parts));
  }
  get label() {
    return this.#label.get(this.wording.numbering(), () =>
      partsWords(this.parts, this.count, this.nodes, this.wording),
    );
  }
}

function sumCounts(parts: Parts): Counts {
  let c: Counts = { atoms: 0, residues: 0, chains: 0 };
  for (const l of parts.values()) c = addCounts(c, countsOf(l));
  return c;
}

/** The other kinds' words, summed by what they count: "14 volume cells · 1 shape"; none without them. */
export function nodeWords(nodes: Nodes): string | undefined {
  if (nodes.size === 0) return undefined;
  const by = new Map<string, number>();
  for (const n of nodes.values()) {
    const m = /^(\d+) (.+?)s?$/.exec(n.words);
    const unit = m ? m[2] : n.words;
    by.set(unit, (by.get(unit) ?? 0) + (m ? Number(m[1]) : 1));
  }
  return [...by].map(([unit, n]) => `${n} ${unit}${n === 1 ? '' : 's'}`).join(' · ');
}

/**
 * Every kind in words: the atoms' (`atoms`, where then how many: `words.ts`; else their count, "2 residues"), then the
 * other kinds' ("14 volume cells · 1 shape").
 */
export function summaryLabel(c: Counts, nodes: Nodes, atoms = countLabel(c)): string {
  const others = nodeWords(nodes);
  if (!others) return c.atoms > 0 ? atoms : countLabel(c);
  return c.atoms > 0 ? `${atoms} · ${others}` : others;
}

/** "Nothing selected", "1 atom", "1 residue", "12 residues". */
export function countLabel(c: Counts): string {
  if (c.atoms === 0) return 'Nothing selected';
  if (c.atoms === 1) return '1 atom';
  return c.residues === 1 ? `1 residue (${c.atoms} atoms)` : `${c.residues} residues`;
}
