/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's other rows, the eager part (viewer › Scene › Other rows): which `scene-other-row` entries a structure's Other
// group shows (asked in the places model, its `when` states followed: EC-40, EC-222), their rows' keys, and the chunk
// that draws them, loaded at the first row (an app with no such entry never loads it).

import { LoadOnce } from '@molstar/ui/load-once';
import type { SceneCode } from './scene-code.js';
import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { Ref, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { PlaceItem, PlacesModel } from '@molstar/struct-plugin/extensions/places';
import type { SceneOtherRowOn } from '../../spec.js';
import type { OtherRows } from './scene-other-rows.js';
import type { EditRunOptions } from '../run-options.js';

/** An entry of a structure's Other group: a row, or a lazy part's placeholder (its label and Retry). */
export type OtherItem = PlaceItem<SceneOtherRowOn, unknown>;

export interface SceneOtherHost {
  readonly plugin: StructPlugin;
  run(id: string, args?: object, options?: EditRunOptions): Promise<StructResult>;
  /** The viewer's places (`viewer.places.model`); none: no other rows (a tree made alone). */
  readonly places?: PlacesModel;
  /** Says a line in the status (the viewer's `status.post`): an unavailable row's reason, once. */
  say?(text: string): void;
}

const Mark = '/place:';

/** An other row's key: `<structure>/place:<id>` (its structure's, so the state tree opens at it). */
export const placeKey = (structure: Ref, id: string) => `${structure}${Mark}${id}`;

/** An other row's key read back; undefined for another row's. */
export function placeOf(key: string | undefined): { structure: Ref; id: string } | undefined {
  const i = key ? key.indexOf(Mark) : -1;
  return i > 0 ? { structure: key!.slice(0, i), id: key!.slice(i + Mark.length) } : undefined;
}

const itemState = (i: OtherItem | undefined) => (i?.kind === 'placeholder' ? `${i.state}:${i.error ?? ''}` : '');

/** The same row: the same entry (a loaded one over its stub is another), a placeholder in the same state. */
export const sameItem = (a: OtherItem | undefined, b: OtherItem | undefined) =>
  a?.entry === b?.entry && a?.kind === b?.kind && itemState(a) === itemState(b);

/** The rows' code: once in, a tree made later draws its rows at once. */
const OtherRowsCode = new LoadOnce(() => import('./scene-other-rows.js'));
/** The rows' chunk (the tests preload it). */
export const loadSceneOther = () => OtherRowsCode.load();

/** The other rows of each structure, and their drawing once its chunk is in. */
export class SceneOther {
  /** The rows' words, actions and views: from the chunk. */
  rows: OtherRows | undefined;
  /** The chunk's load (tests await it). */
  loaded: Promise<void> = Promise.resolve();
  #disposed = false;
  /** The rows the person hid (⋯ › Hide; `placeKey`s): back with the next load (`keep`). */
  readonly #dismissed = new State<ReadonlySet<string>>(new Set());

  constructor(
    private readonly host: SceneOtherHost,
    private readonly code: SceneCode,
    /** The chunk arrived: every row drawn anew. */
    private readonly arrived: () => void,
  ) {}

  /** The entries `structure`'s Other group shows now; what they depend on given to `watch`. None until the chunk is in. */
  items(structure: Ref, watch: (state: ReadonlyState<unknown>) => void): readonly OtherItem[] {
    const model = this.host.places;
    if (!model) return [];
    watch(this.#dismissed);
    const hidden = this.#dismissed.value;
    const items = model
      .shown<SceneOtherRowOn, unknown>('scene-other-row', { plugin: this.host.plugin, structure }, watch)
      .filter((i) => !hidden.has(placeKey(structure, i.entry.id)));
    if (items.length && !this.rows && OtherRowsCode.value)
      this.rows = new OtherRowsCode.value.OtherRows(this.host, (st, id) => this.dismiss(st, id));
    if (items.length && !this.rows) this.#load();
    return this.rows ? items : [];
  }

  #owned = new Map<Ref, string>();

  /**
   * The nodes the rows in `items` stand for (`SceneOtherRowPart.node`): each such node is its row, not listed again
   * (viewer › Scene › Other rows, One row). A lazy part's until its code is in owns none.
   */
  owned(structure: Ref, items: readonly OtherItem[], watch: (state: ReadonlyState<unknown>) => void): ReadonlySet<Ref> {
    const mine = new Set<Ref>();
    for (const [node, key] of this.#owned) if (placeOf(key)?.structure === structure) this.#owned.delete(node);
    for (const item of items) {
      const node = this.rows?.nodeOf({ key: placeKey(structure, item.entry.id), structure, place: item });
      if (!node) continue;
      watch(node);
      if (node.value === undefined) continue;
      mine.add(node.value);
      this.#owned.set(node.value, placeKey(structure, item.entry.id));
    }
    return mine;
  }

  /** The key of the row that stands for a node (what picks it from elsewhere: the canvas, a link); none: its own. */
  rowOf(node: Ref): string | undefined {
    return this.#owned.get(node);
  }

  /** ⋯ › Hide: the row is dismissed (an unavailable one; a later load asks again). */
  dismiss(structure: Ref, id: string) {
    this.#dismissed.set(new Set([...this.#dismissed.value, placeKey(structure, id)]));
  }

  /** The structures shown now: a dismissal of one gone is forgotten, so a later load asks again. */
  keep(structures: readonly Ref[]) {
    for (const [node, key] of this.#owned) if (!structures.includes(placeOf(key)!.structure)) this.#owned.delete(node);
    const mine = [...this.#dismissed.value].filter((k) => structures.some((s) => k.startsWith(`${s}${Mark}`)));
    if (mine.length !== this.#dismissed.value.size) this.#dismissed.set(new Set(mine));
  }

  #asked = false;
  #load() {
    if (this.#asked) return;
    this.#asked = true;
    this.loaded = this.code.need(OtherRowsCode, 'The structures’ other rows', (m) => {
      if (this.#disposed) return;
      this.rows ??= new m.OtherRows(this.host, (st, id) => this.dismiss(st, id));
      this.arrived();
    });
  }

  dispose() {
    this.#disposed = true;
    this.rows?.dispose();
  }
}
