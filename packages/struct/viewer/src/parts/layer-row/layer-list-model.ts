/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The headless model of a list of applied style layers (viewer › Layer row §1): what each row shows and edits, and the
// order moves. DOM-free; the view (`layer-row.tsx`) only draws it. Every change is
// the host's action (a command), never state of its own.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Color } from '@molstar/core/util/color';
import { clamp } from '@molstar/core/math/interpolate';
import { type FieldGesture, type HeldTransaction, heldEdit } from '@molstar/ui/components/field/field-binding';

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
  /** Its value's edit, a transaction: a press on its control to the release, one undo step (field §3). */
  edit(ref: string): HeldTransaction<unknown>;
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

/** A layer's value as its row's controls edit it. */
export interface LayerValueEdit {
  /** The controls' `gesture`: a press to its release is one edit, Escape or a lost pointer puts the value back. */
  readonly gesture: FieldGesture;
  setColor(color: number): void;
  setAmount(amount: number): void;
  setMaterial(part: keyof Material, amount: number): void;
}

export class LayerListModel {
  /** More than one layer: the list's Clear all. */
  readonly canClear: ReadonlyState<boolean>;

  constructor(
    readonly items: ReadonlyState<readonly LayerItem[]>,
    private readonly actions: LayerActions,
  ) {
    this.canClear = derive(items, (l) => l.length > 1);
  }

  /** The edit of a layer's value: every change comes between its `gesture`'s begin and its end. */
  edit(ref: string): LayerValueEdit {
    const { gesture, set } = heldEdit(() => this.actions.edit(ref));
    return {
      gesture,
      setColor: set,
      setAmount: (amount) => set(clamp(amount, 0, 1)),
      setMaterial: (part, amount) => {
        const value = this.items.value.find((i) => i.ref === ref)?.value;
        if (!isMaterial(value)) return;
        const { metalness, roughness, bumpiness } = value;
        set({ metalness, roughness, bumpiness, [part]: clamp(amount, 0, 1) });
      },
    };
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
