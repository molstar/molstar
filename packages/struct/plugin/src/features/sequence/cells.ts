/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the band's tracks say at a position, in its lens (plugin › Sequence, Lens): the residue's number, its name and
// class, its helix or strand, an extension's own words; the names and numbers the hover label's (`residueWords`). And
// where the lens is. A residue's two numbers are said in the person's order; what is one number (a range's ends, where
// the lens is) is the ruler's beside it.

import { SortedArray } from '@molstar/core/data/int/sorted-array';

import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { UnitIndex } from '@molstar/model/model/structure/structure/element/util';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import { Sequence } from '@molstar/model/model/sequence';
import { plainCell, residueClassOf, type TrackCell, type TrackReading } from '@molstar/seq-viewer/headless';
import { sameValue } from '../../models/scene-edit.js';
import { isCopy, type Numbering, NumberingWords, residueWords, unitRuns } from '../../selection/words.js';
import type { SequenceTrackProvider } from '../../spec.js';
import type { BandTrack } from './band.js';
import type { LinkedUnit, LinkTable } from './describe.js';

const ElementNames: Readonly<Record<string, string>> = { helix: 'Helix', strand: 'Strand', turn: 'Turn' };

/** The cells by track, over the structure linked at the time (none: what Seq* reads, as it is). */
export function bandCells(
  table: () => LinkTable | undefined,
  numbering: () => Numbering,
  ruler: () => Numbering,
  /** The number a ruler of its own shows (a SeqViewSpec's); none: `ruler`'s. */
  own: () => ((system: string, position: number) => string | undefined) | undefined = () => undefined,
): Readonly<Record<BandTrack, TrackCell>> {
  const at = StructureElement.Location.create();
  const unitOf = (r: TrackReading) => table()?.byAddress.get(r.system)?.[0];
  /** The words of the residue modeled at a position of a unit; undefined: none is. */
  const wordsAt = (l: LinkedUnit, position: number, by = numbering()) => {
    const k = l.from[position];
    if (k === undefined || k < 0) return undefined;
    StructureElement.Location.set(at, table()!.structure, l.unit, l.unit.elements[k]);
    return residueWords(at, by);
  };
  /** The number the ruler counts a position by; none where it has no such number (not modeled: no author's). */
  const numberAt = (l: LinkedUnit, position: number) =>
    wordsAt(l, position, ruler())?.number ?? (ruler() === 'label' ? String(l.start + position + 1) : undefined);
  return {
    ruler(r) {
      const l = r.type === 'ruler' ? unitOf(r) : undefined;
      const w = l && wordsAt(l, r.position);
      if (w) return { text: w.number, note: w.note };
      // not modeled: it has no author's number
      return l && numbering() === 'auth' ? { text: r.number, note: NumberingWords.label } : r.number;
    },
    letters(r) {
      const l = unitOf(r);
      if (!l) return r.letter;
      const name = wordsAt(l, r.position)?.name;
      if (l.positions) return name;
      const { sequence } =
        l.unit.model.sequence.byEntityKey[
          l.unit.model.atomicHierarchy.index.getEntityFromChain(l.unit.chainIndex[l.unit.elements[0]])
        ];
      if (name === undefined) return { text: r.letter ?? '', note: 'not modeled' };
      const { kind } = sequence;
      const alphabet = kind === Sequence.Kind.DNA ? 'dna' : kind === Sequence.Kind.RNA ? 'rna' : 'protein';
      return { text: name, note: residueClassOf(alphabet, r.letter ?? '') };
    },
    secondary(r) {
      const l = r.type === 'secondary' ? unitOf(r) : undefined;
      const { item } = r;
      if (!l) return item?.label;
      if (l.positions) return undefined;
      if (!item) return l.from[r.position] >= 0 ? 'Coil' : undefined;
      const shown = own();
      const from = shown ? shown(r.system, item.start) : numberAt(l, item.start);
      const to = shown ? shown(r.system, item.end - 1) : numberAt(l, item.end - 1);
      return {
        text: ElementNames[item.kind ?? ''] ?? item.label,
        note: from === undefined || to === undefined ? undefined : from === to ? from : `${from}–${to}`,
      };
    },
  };
}

/** A track not drawn from the structure as it is now: what it was drawn from, and how it says so. */
export interface TrackBehind {
  readonly structure?: Structure;
  readonly note: string;
}

/**
 * The extensions' tracks' words by track (plugin › Sequence › Tracks): each provider's `cell`, with the residue at the
 * reading; one without words (a lazy part's not in yet, or none) says its value as Seq* reads it. A track whose picture
 * is `behind` the 3D view (frames playing) says what it draws, of the structure it was drawn from, and which that is.
 */
export function trackCells(
  table: () => LinkTable | undefined,
  tracks: readonly SequenceTrackProvider[],
  behind: (track: string) => TrackBehind | undefined,
): Readonly<Record<string, TrackCell>> {
  const at = StructureElement.Location.create();
  const read = (t: SequenceTrackProvider, r: TrackReading, from: Structure | undefined): ReturnType<TrackCell> => {
    const { cell } = t;
    if (!cell) return plainCell(r);
    const on = table()?.byAddress.get(r.system);
    const l = on?.[0];
    const k = l ? l.from[r.position] : undefined;
    if (!l || k === undefined || k < 0) return cell(r, undefined);
    const unit = from ? from.unitMap.get(l.unit.id) : l.unit;
    // drawn from a version of the structure with other atoms: nothing to say of it
    if (
      !unit ||
      !Unit.isAtomic(unit) ||
      unit.model.atomicHierarchy !== l.unit.model.atomicHierarchy ||
      unit.elements.length !== l.unit.elements.length
    )
      return undefined;
    const says = cell(r, StructureElement.Location.set(at, from ?? table()!.structure, unit, l.unit.elements[k]));
    // a row that stands for its copies: what they all have, as it is drawn
    if (t.readsPositions && !from)
      for (let i = 1; i < on!.length; i++) {
        const u = on![i].unit;
        const other = cell(r, StructureElement.Location.set(at, table()!.structure, u, u.elements[k]));
        if (!sameValue(says, other)) return { text: 'Differs', note: 'by copy' };
      }
    return says;
  };
  return Object.fromEntries(
    tracks.map((t): [string, TrackCell] => [
      t.id,
      (r) => {
        const b = behind(t.id);
        if (!b) return read(t, r, undefined);
        // the picture's words, and what they are of: never the frame shown now beside bars of another
        const says = b.structure && read(t, r, b.structure);
        if (says === undefined) return undefined;
        const { text, note } = typeof says === 'string' ? { text: says, note: undefined } : says;
        return { text, note: note ? `${note} · ${b.note}` : b.note };
      },
    ]),
  );
}

/**
 * Where the lens is ("B 142–172"), in the ruler's numbers: the chain (the file's id beside the file's numbers, as the strip
 * is named; the author's beside the author's) and the first and last residues modeled in the window. None where nothing is modeled in it, or the system is not the structure's.
 */
export function bandWhere(
  table: () => LinkTable | undefined,
  /** None: a ruler of its own (a SeqViewSpec's), whose range Seq* says itself. */
  ruler: () => Numbering | undefined,
): (at: { readonly system: string; readonly start: number; readonly end: number }) => string | undefined {
  return ({ system, start, end }) => {
    const by = ruler();
    const t = by && table();
    const l = t?.byAddress.get(system)?.[0];
    if (!t || !l) return undefined;
    let [a, b] = [Math.max(0, start), Math.min(end, l.from.length) - 1];
    while (a <= b && l.from[a] < 0) a++;
    while (b > a && l.from[b] < 0) b--;
    if (a > b) return undefined;
    const ends = SortedArray.ofUnsortedArray<UnitIndex>([l.from[a], l.from[b]] as UnitIndex[]);
    const runs = unitRuns(l.unit, ends, by, isCopy(t.structure, l.unit));
    const { from, chain } = runs[0];
    const { to } = runs[runs.length - 1];
    return `${chain} ${from === to ? from : `${from}–${to}`}`;
  };
}
