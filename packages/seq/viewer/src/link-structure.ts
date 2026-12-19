/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @molstar/seq-viewer/link-structure (_spec/commands.md "Structure link"): the wiring between a viewer and a structure
// viewer a host translates for (its `side`, plain data): the host link (`linkHost`, "Host link") over one map, a
// Location to targets on units and back, through `@molstar/seq-core/structure`. No behavior, no port: a host that never
// calls it carries none of it.

import { isEmptyLocation, type Location, location, locationsEqual, unionLocations } from '@molstar/seq-core/query';
import {
  fromUnits,
  type StructureBinding,
  type StructureModel,
  type StructureTarget,
  type SyncLimits,
  toUnits,
} from '@molstar/seq-core/structure';
import {
  type ChannelLook,
  type HostMap,
  type HostSide,
  type LinkDirection,
  type LinkHostOptions,
  linkHost,
} from './link-host.js';
import type { SeqViewer } from './viewer.js';

export type { ChannelLook, LinkDirection, StructureBinding, StructureTarget, SyncLimits };

/**
 * A structure viewer as its host translates it: what Seq\* tells it, and its own events, on targets on units (a
 * Location on units, structured-cloneable); its channels are the structure viewer's own lit ranges (a box's two tones).
 */
export type StructureSide = HostSide<StructureTarget>;

export interface LinkStructureOptions extends LinkHostOptions {
  /** The complexes the link is bound to and the maps their paths take; absent: every complex, no `via`. */
  readonly complexes?: readonly StructureBinding[];
  /** A molecule unit lit whole (the default) or on its atoms. */
  readonly ligand?: 'whole' | 'atoms';
}

/**
 * The structure link's map (_spec/commands.md "Structure link"): a Location onto units through `toUnits` (the link's
 * `complexes` and `ligand`, the direction's limits), units onto Seq*'s systems through `fromUnits` (a unit's atoms
 * kept where its atoms form is shown), the echo test by `locationsEqual`.
 */
export function structureMap(
  viewer: SeqViewer,
  options: Pick<LinkStructureOptions, 'complexes' | 'ligand'> = {},
): HostMap<StructureTarget> {
  const complexes = options.complexes;
  const ligand = options.ligand ?? 'whole';
  const model = (): StructureModel => {
    const m = viewer.spec.model.value;
    return { model: m, overlay: viewer.store.currentOverlay(m) };
  };
  /** The systems the view's sections and blocks show: a unit's atoms form among them where it is shown. */
  const shown = () => {
    const out = new Set<string>();
    for (const s of viewer.view.resolved.value?.sections ?? []) {
      out.add(s.axis.system);
      for (const b of s.blocks ?? []) out.add(b.axis.system);
    }
    return out;
  };
  return {
    toHost(loc, limits) {
      const r = toUnits(model(), loc, complexes, { limits, ligand });
      return { target: isEmptyLocation(r.target) ? null : r.target, pending: !!r.pending };
    },
    // a unit's atoms kept as atoms where its atoms form is shown, else collapsed onto its residues, unit by unit (a
    // part on a shown system read with `atoms`, the rest without)
    fromHost(target): Location {
      const systems = shown();
      const kept = target.parts.filter((p) => systems.has(p.system));
      const m = model();
      if (!kept.length) return fromUnits(m, target, complexes).location;
      const rest = target.parts.filter((p) => !systems.has(p.system));
      const atoms = fromUnits(m, location({ parts: kept, rects: target.rects }), complexes, { atoms: true }).location;
      return rest.length ? unionLocations(atoms, fromUnits(m, location({ parts: rest }), complexes).location) : atoms;
    },
    same: locationsEqual,
  };
}

/**
 * Links a viewer to a structure viewer's side both ways (_spec/commands.md "Structure link"): `linkHost` over
 * `structureMap`; returns the disposer. The disposer, the side's `signal` or the viewer retiring clears both ends once
 * (`highlight(null)`, `select(null)` for the directions sent, the link's hover dropped) and ends the link.
 */
export function linkStructure(viewer: SeqViewer, side: StructureSide, options: LinkStructureOptions = {}): () => void {
  return linkHost(viewer, side, structureMap(viewer, options), options);
}
