/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The headless model of a list of applied style layers (viewer › Layer row §1): what each row shows and edits, the order
// moves and the gesture a drag of a control is. DOM-free; the view (`layer-row.tsx`) only draws it. Every change is
// the host's action (a command), never state of its own.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Color } from '@molstar/core/util/color';

/** One applied layer as the list shows it. */
export interface LayerItem {
  /** Its address (what every action takes). */
  readonly ref: string;
  /** `color`, `transparency`, `emissive` (glow), `substance` (material); any other kind is shown, not edited. */
  readonly kind: string;
  /** A color (`0xRRGGBB`), an amount (0 to 1), a material (`{ metalness, roughness, bumpiness }`) or `'clear'`. */
  readonly value: unknown;
  /** The target in words ("Sample A:7"): the row's label. */
  readonly where: string;
  /** What orders it: layers of one group (an item) are moved among each other, in the list's order. */
  readonly group?: string;
}

/** What the host does (each a command): the model calls them with the layer's `ref`. */
export interface LayerActions {
  /** A new value; `gesture` is the same text for every call of one drag (one undo step). */
  update(ref: string, value: unknown, gesture?: string): void;
  /** To the place `to` among the layers of its group (0 first). */
  move(ref: string, to: number): void;
  remove(ref: string): void;
  clear(): void;
}

/** How a layer's value is edited in its row. */
export type LayerEditor = 'color' | 'amount' | 'material';

export interface Material {
  readonly metalness: number;
  readonly roughness: number;
  readonly bumpiness: number;
}

export const MaterialParts: readonly (readonly [keyof Material, string])[] = [
  ['metalness', 'Metalness'],
  ['roughness', 'Roughness'],
  ['bumpiness', 'Bumpiness'],
];

/** The kinds' names for people. */
const KindNames: Readonly<Record<string, string>> = {
  color: 'color',
  transparency: 'transparency',
  emissive: 'glow',
  substance: 'material',
};

const isMaterial = (v: unknown): v is Material =>
  !!v && typeof v === 'object' && typeof (v as Material).metalness === 'number';

/** How a layer's value is edited; none for a reset (`'clear'`) and for a kind the list does not know. */
export function layerEditor(kind: string, value: unknown): LayerEditor | undefined {
  if (value === 'clear') return undefined;
  if (kind === 'color' && typeof value === 'number') return 'color';
  if ((kind === 'transparency' || kind === 'emissive') && typeof value === 'number') return 'amount';
  if (kind === 'substance' && isMaterial(value)) return 'material';
  return undefined;
}

/** A layer's value in words: `#edc948`, `transparency 40 %`, `glow 25 %`, `material`, `color reset`. */
export function layerWords(kind: string, value: unknown): string {
  const name = KindNames[kind] ?? kind;
  if (value === 'clear') return `${name} reset`;
  if (kind === 'color' && typeof value === 'number') return Color.toHexStyle(Color(value & 0xffffff));
  if (typeof value === 'number') return `${name} ${Math.round(value * 100)} %`;
  return name;
}

let gestures = 0;

export class LayerListModel {
  /** More than one layer: the list's Clear all. */
  readonly canClear: ReadonlyState<boolean>;
  #gesture: string | undefined;

  constructor(
    readonly items: ReadonlyState<readonly LayerItem[]>,
    private readonly actions: LayerActions,
  ) {
    this.canClear = derive(items, (l) => l.length > 1);
  }

  /** A press began on a control (a slider's drag, a picker's): its updates are one gesture until `endGesture`. */
  beginGesture(): void {
    this.#gesture = `layer-list:${++gestures}`;
  }

  endGesture(): void {
    this.#gesture = undefined;
  }

  get gesturing(): boolean {
    return this.#gesture !== undefined;
  }

  /** The gesture now: a control that publishes later (a frame after the input) takes it when the input comes. */
  get gesture(): string | undefined {
    return this.#gesture;
  }

  setColor(ref: string, color: number, gesture = this.#gesture): void {
    this.actions.update(ref, color, gesture);
  }

  setAmount(ref: string, amount: number, gesture = this.#gesture): void {
    this.actions.update(ref, Math.max(0, Math.min(1, amount)), gesture);
  }

  setMaterial(ref: string, part: keyof Material, amount: number, gesture = this.#gesture): void {
    const item = this.items.value.find((i) => i.ref === ref);
    if (!item || !isMaterial(item.value)) return;
    const { metalness, roughness, bumpiness } = item.value;
    this.actions.update(ref, { metalness, roughness, bumpiness, [part]: Math.max(0, Math.min(1, amount)) }, gesture);
  }

  /**
   * A drop before the row at `index` of the list without the row (what a drag gives): the place among its group's.
   * A drop that leaves it where it is runs nothing.
   */
  move(ref: string, index: number): void {
    const items = this.items.value;
    const item = items.find((i) => i.ref === ref);
    if (!item) return;
    const group = items.filter((i) => i.group === item.group);
    const before = items.filter((i) => i.ref !== ref).slice(0, index);
    const to = before.filter((i) => i.group === item.group).length;
    if (to !== group.indexOf(item)) this.actions.move(ref, to);
  }

  /** One place up (-1) or down (1) among its group's: the keyboard's reorder; false at an end. */
  moveBy(ref: string, delta: -1 | 1): boolean {
    const items = this.items.value;
    const item = items.find((i) => i.ref === ref);
    if (!item) return false;
    const group = items.filter((i) => i.group === item.group);
    const from = group.indexOf(item);
    const to = from + delta;
    if (to < 0 || to >= group.length) return false;
    this.actions.move(ref, to);
    return true;
  }

  remove(ref: string): void {
    this.actions.remove(ref);
  }

  clear(): void {
    this.actions.clear();
  }
}
