/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { DataStore } from '@molstar/seq-core/data';
import { DefaultNumbering, findNumbering } from '@molstar/seq-core/query';
import {
  type ItemDescription,
  type LayerLayout,
  type LettersPrep,
  LettersType,
  type SectionLayout,
  shownLetters,
  type TrackLayout,
  type ValuesLay,
} from '@molstar/seq-core/render';
import { numberText, unitOf } from './card-providers.js';
import type { SeqViewer } from './viewer.js';

// What a track holds at a position, and what is said of it (_spec/composition.md "Hover card", A track's value): the view
// reads, the application says. No DOM: a cell is data, drawn one way wherever it shows.

/** What a track holds at a position. */
export interface TrackReading {
  /** The track's name in the spec (its address's last step), its layer's type. */
  readonly track: string;
  readonly type: string;
  /** The system `position` is on: a block's own (a chain's unit). */
  readonly system: string;
  /** 0-based, on `system`. */
  readonly position: number;
  /** The position as the section's ruler numbers it (an author's number). */
  readonly number: string;
  readonly letter?: string;
  readonly value?: number;
  readonly unit?: string;
  /** The first item there, with its extent. */
  readonly item?: {
    readonly key: string | number;
    readonly label: string;
    readonly start: number;
    readonly end: number;
    /** The value it is drawn by (a helix's `category`), when it has one. */
    readonly kind?: string;
  };
}

export interface ValueCell {
  readonly text: string;
  /** Muted, after the text. */
  readonly note?: string;
  /** A share of a whole, 0 to 1: a short bar under the text. */
  readonly meter?: number;
}

/** What an application says of a track at a position. */
export type TrackCell = (reading: TrackReading) => ValueCell | string | undefined;

/** What a reading says with nothing composed: the number, the letter, the value with its unit, the item's label. */
export function plainCell(r: TrackReading): ValueCell | undefined {
  if (r.type === 'ruler') return { text: r.number };
  if (r.letter) return { text: r.letter };
  if (r.value !== undefined)
    return r.unit ? { text: numberText(r.value), note: r.unit } : { text: numberText(r.value) };
  return r.item && { text: r.item.label };
}

/** A track's cell: the application's for its name, else its reading as it is. */
export function cellOf(r: TrackReading, cells: Readonly<Record<string, TrackCell>> | undefined): ValueCell | undefined {
  const own = cells && Object.hasOwn(cells, r.track) ? cells[r.track] : undefined;
  const said = own ? own(r) : plainCell(r);
  return typeof said === 'string' ? { text: said } : said;
}

/** A track's name in the spec. */
export const trackName = (address: string) => address.slice(address.lastIndexOf('/') + 1);

type Numbered = NonNullable<ReturnType<typeof findNumbering>>;
/** A system's numberings once found: a built-in one is made at each ask, and a lens asks at each move. */
const Numberings = new WeakMap<object, Map<string, Numbered>>();

function numberingOf(system: Parameters<typeof findNumbering>[0], id: string): Numbered | undefined {
  let of = Numberings.get(system);
  const held = of?.get(id);
  if (held) return held;
  // one not found yet may arrive: never kept
  const found = findNumbering(system, id);
  if (!found) return undefined;
  if (!of) Numberings.set(system, (of = new Map()));
  of.set(id, found);
  return found;
}

/** A letters layer as prepared, while its model holds (as the renderer keeps it). */
const Prepared = new WeakMap<
  object,
  { readonly model: unknown; readonly prep: ReturnType<typeof LettersType.prepare> }
>();

function preparedLetters(l: LayerLayout, model: Parameters<typeof LettersType.prepare>[1]) {
  let p = Prepared.get(l.layer);
  if (p?.model !== model) Prepared.set(l.layer, (p = { model, prep: LettersType.prepare(l.layer, model) }));
  return p!.prep;
}

/**
 * A position as a section's ruler numbers it: by its first ruler's numbering; where that names none, the host's
 * (`setRulerNumbering`) where the system has it; else the default one.
 */
export function numberAt(
  viewer: SeqViewer,
  tracks: SectionLayout['section']['tracks'],
  system: string,
  position: number,
): string {
  let id: unknown;
  for (const t of tracks) for (const l of t.layers) if (l.type === 'ruler') id ??= l.params.numbering;
  const s = viewer.addresses.queryModel().system(system);
  const host = viewer.rulerNumbering.value;
  const n =
    s &&
    (typeof id === 'string'
      ? numberingOf(s, id)
      : ((host !== undefined ? numberingOf(s, host) : undefined) ?? numberingOf(s, DefaultNumbering)));
  return n?.numbering.labelAt(position - n.shift) ?? (position + 1).toLocaleString('en-US');
}

/** A position as the shown ruler of its system numbers it (`numberAt`); undefined where no section shown is on it. */
export function shownNumberAt(viewer: SeqViewer, system: string, position: number): string | undefined {
  for (const s of viewer.view.resolved.value?.sections ?? [])
    for (const b of s.blocks ?? [s]) if (b.axis.system === system) return numberAt(viewer, s.tracks, system, position);
  return undefined;
}

/** Whether an item holds a position: by its runs, never by the x it is drawn between, which across an origin is not it. */
function holds(l: LayerLayout, i: ItemDescription, system: string, position: number, x: number): boolean {
  if ((i.system ?? l.layer.data?.system ?? system) !== system) return i.x0 <= x && x <= i.x1;
  if (!i.runs) return i.start <= position && position < i.end;
  for (let k = 0; k + 1 < i.runs.length; k += 2) if (i.runs[k] <= position && position < i.runs[k + 1]) return true;
  return false;
}

/** The letter shown at a position ('' for none, or not here yet): what is in memory is taken in for it. */
export function letterNow(store: DataStore, prep: LettersPrep, dir: 1 | -1, position: number): string {
  const at = [position];
  let r = shownLetters(prep, dir, store, at);
  if (r.wants.length && store.bring(r.wants)) r = shownLetters(prep, dir, store, at);
  return r.text.trim();
}

/** A track of a viewer's last frame read at a position of its section's system. */
export function readTrack(
  viewer: SeqViewer,
  section: SectionLayout,
  t: TrackLayout,
  name: string,
  position: number,
  number: string,
): TrackReading {
  const { axis } = section;
  const base = { track: name, type: t.layers[0]?.type.name ?? '', system: axis?.system ?? '', position, number };
  if (!axis) return base;
  const x = axis.cell(position) ? (axis.sx0 + axis.sx1) / 2 : Number.NaN;
  for (const l of t.layers) {
    const type = l.type.name;
    if (type === 'letters') {
      const prep = preparedLetters(l, viewer.view.model.value);
      const letter = letterNow(viewer.store.store, prep, section.section.axis.dir, position);
      if (letter) return { ...base, type, letter };
    } else if (type === 'values') {
      const lay = l.lay as ValuesLay;
      for (let i = 0; i < lay.n; i++) {
        if (!(lay.x0[i] <= x && x <= lay.x1[i]) || Number.isNaN(lay.v[i])) continue;
        const unit = unitOf(l);
        return unit ? { ...base, type, value: lay.v[i], unit } : { ...base, type, value: lay.v[i] };
      }
    } else {
      const { itemAt } = l.type;
      if (itemAt && (l.layer.data?.system ?? axis.system) === axis.system) {
        const item = itemAt(l.lay, position);
        if (item) return { ...base, type, item };
        continue;
      }
      const item = l.type.items?.(l.lay).find((i) => i.y === undefined && holds(l, i, axis.system, position, x));
      if (item) return { ...base, type, item: { key: item.key, label: item.label, start: item.start, end: item.end } };
    }
  }
  return base;
}
