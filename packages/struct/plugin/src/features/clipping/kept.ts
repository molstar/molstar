/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Atoms kept whole by a cut (plugin › Tools › Clipping): the engine's clipping layer on a structure representation,
// its group bit i meaning "not clipped by the representation's clip object i". The layer is the record: a cut's kept
// atoms are read from it and every change writes it back, on the atoms' current flags, never by a layer over them.

import type { State, StateBuilder, StateObjectCell } from '@molstar/core/state';
import { StateSelection } from '@molstar/core/state';
import { Clipping } from '@molstar/graphics/theme/clipping';
import { Structure, StructureElement } from '@molstar/model/model/structure';
import { ClippingStructureRepresentation3DFromBundle } from '@molstar/plugin/state/transforms/structure/effects/clipping';

/** The tag the engine's clipping helpers give the layer cell. */
const LayerTag = 'clipping-controls';

/** Clip objects past this index have no group (the engine has six): their cuts cannot keep atoms whole. */
export const MaxKeptIndex = 5;

/** The structure a representation draws, or undefined (a volume's, a shape's). */
export function structureOf(repr: StateObjectCell): Structure | undefined {
  const data = (repr.obj?.data as { sourceData?: unknown } | undefined)?.sourceData;
  return data instanceof Structure ? data : undefined;
}

function layerCell(state: State, reprRef: string): StateObjectCell | undefined {
  return state.select(
    StateSelection.Generators.ofTransformer(ClippingStructureRepresentation3DFromBundle, reprRef).withTag(LayerTag),
  )[0];
}

/** The representation's layer, merged, on its structure's root; empty without one. */
export function layerOf(state: State, repr: StateObjectCell): Clipping {
  const structure = structureOf(repr);
  const layers = (
    layerCell(state, repr.transform.ref)?.transform.params as { layers?: Clipping.BundleLayer[] } | undefined
  )?.layers;
  if (!structure || !layers?.length) return Clipping.Empty;
  return Clipping.merge(Clipping.ofBundle(layers, structure.root));
}

/** The atoms whose flags have `bit`, or undefined. */
export function keptLoci(layer: Clipping, bit: number): StructureElement.Loci | undefined {
  let out: StructureElement.Loci | undefined;
  for (const l of layer.layers) {
    if (!(l.groups & bit)) continue;
    out = out ? StructureElement.Loci.union(out, l.loci as StructureElement.Loci) : (l.loci as StructureElement.Loci);
  }
  return out && !StructureElement.Loci.isEmpty(out) ? out : undefined;
}

/** `loci` (on the layer's root) with `bit` added to their flags (`on`) or taken from them, the others kept. */
export function withBit(layer: Clipping, loci: StructureElement.Loci, bit: number, on: boolean): Clipping {
  const layers: Clipping.Layer[] = [];
  let rest = loci;
  for (const l of layer.layers) {
    const at = l.loci as StructureElement.Loci;
    const both = StructureElement.Loci.intersect(at, loci);
    const only = StructureElement.Loci.subtract(at, loci);
    if (!StructureElement.Loci.isEmpty(only)) layers.push({ loci: only, groups: l.groups });
    const groups = on ? l.groups | bit : l.groups & ~bit;
    if (!StructureElement.Loci.isEmpty(both) && groups) layers.push({ loci: both, groups: groups as Clipping.Groups });
    rest = StructureElement.Loci.subtract(rest, at);
  }
  if (on && !StructureElement.Loci.isEmpty(rest)) layers.push({ loci: rest, groups: bit as Clipping.Groups });
  return Clipping.merge({ kind: 'element-loci', layers });
}

/** Every flag's bits mapped by `map`; atoms left with none drop out (clipped by everything again). */
function mapGroups(layer: Clipping, map: (groups: number) => number): Clipping {
  const layers: Clipping.Layer[] = [];
  for (const l of layer.layers) {
    const groups = map(l.groups);
    if (groups) layers.push({ loci: l.loci, groups: groups as Clipping.Groups });
  }
  return Clipping.merge({ kind: layer.kind, layers } as Clipping);
}

/** `bit` cleared everywhere: the cut keeps nothing whole. */
export const withoutKept = (layer: Clipping, bit: number) => mapGroups(layer, (g) => g & ~bit);

/** The flags after clip object `index` is removed: its bit dropped, the bits after it one lower. */
export const afterRemoval = (layer: Clipping, index: number) =>
  mapGroups(layer, (g) => (g & ((1 << index) - 1)) | ((g >> (index + 1)) << index));

/** The layer written to the representation in `b`: its cell updated, made (tagged), or deleted when empty. */
export function writeLayer(state: State, b: StateBuilder.Root, repr: StateObjectCell, layer: Clipping) {
  const structure = structureOf(repr);
  const cell = layerCell(state, repr.transform.ref);
  if (!structure || Clipping.isEmpty(layer)) {
    if (cell) b.delete(cell.transform.ref);
    return;
  }
  const params = Clipping.toBundle(Clipping.filter(layer, structure) as Clipping<StructureElement.Loci>) as never;
  if (cell) b.to(cell.transform.ref).update(params);
  else b.to(repr.transform.ref).apply(ClippingStructureRepresentation3DFromBundle, params, { tags: LayerTag });
}

export const hasLayer = (state: State, repr: StateObjectCell) => !!layerCell(state, repr.transform.ref);
