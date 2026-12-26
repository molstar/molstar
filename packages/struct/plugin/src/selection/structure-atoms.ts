/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { StructureSelection } from '@molstar/model/model/structure/query';
import { Script } from '@molstar/model/script/script';
import type { StructSceneModel } from '../models/scene.js';
import { isOfResidues, ofResidues } from './places.js';
import type { Address, Ref, ScriptExpression, Target, TargetKeyword } from './types.js';
import { stableKey, hasLive } from './address-forms.js';
import type { LiveSources } from './reader-types.js';
import { type ResolutionCache, structureHash } from './resolution-cache.js';

/** What the reader gives to what finds an address's atoms in a structure. */
export interface AtomsSource {
  live(): LiveSources;
  scene(): StructSceneModel | undefined;
  nodeTarget(ref: Ref): Target | 'structure';
  /** The keyword of the selection this address names, if it is one. */
  liveKeyword(a: Address): TargetKeyword | undefined;
  perStructure(a: Address): boolean;
  needsProperty(a: Address): boolean;
  normal(a: Address): Address;
  compile(address: Address, structure?: Ref): ScriptExpression;
  readonly cache: ResolutionCache;
  cacheSize(): number;
}

/** The atoms of an address in one structure; a compiled form's are cached by `key` (else its normal form's). */
export function lociIn(
  source: AtomsSource,
  a: Address,
  ref: Ref,
  structure: Structure,
  key?: string,
): StructureElement.Loci {
  const none = () => StructureElement.Loci.none(structure);
  const live = source.live();
  if ('selection' in a || ('live' in a && a.live === 'selection')) return live.selectionLoci?.(ref) ?? none();
  if ('live' in a) {
    const t = live.focusTarget?.();
    return t ? lociIn(source, t.select, ref, structure) : none();
  }
  if ('per' in a) return Object.hasOwn(a.per, ref) ? lociIn(source, a.per[ref], ref, structure) : none();
  if (source.perStructure(a)) return lociIn(source, { expression: source.compile(a, ref) }, ref, structure);
  if ('bundle' in a) {
    if (a.structureHash !== undefined && a.structureHash !== structureHash(structure)) return none();
    if (a.bundle.hash !== -1 && a.bundle.hash !== structure.hashCode) return none();
    return ofResidues(StructureElement.Bundle.toLoci(a.bundle, structure), isOfResidues(a.bundle));
  }
  if ('node' in a) {
    const scene = source.scene();
    if (scene?.structureOf(a.node) !== ref) return none();
    const t = source.nodeTarget(a.node);
    return t === 'structure' ? StructureElement.Loci.all(structure) : lociIn(source, t.select, ref, structure);
  }
  if ('combine' in a && readsLive(source, a)) {
    const parts = a.of.map((p) => lociIn(source, p, ref, structure));
    if (parts.length === 0) return none();
    const op =
      a.combine === 'union'
        ? StructureElement.Loci.union
        : a.combine === 'intersect'
          ? StructureElement.Loci.intersect
          : StructureElement.Loci.subtract;
    return parts.slice(1).reduce((x, y) => op(x, y), parts[0]);
  }
  if ('around' in a && readsLive(source, a)) {
    const inner = lociIn(source, a.around, ref, structure);
    const out = StructureElement.Loci.extendToRadius(inner, a.radius);
    return a.wholeResidues === false ? out : StructureElement.Loci.extendToWholeResidues(out);
  }
  // a keyword of the selection: v5's query with this structure's selection as its current, each time
  const ofSelection = source.liveKeyword(a);
  if (ofSelection) {
    const loci = live.selectionLoci?.(ref);
    const current =
      loci && !StructureElement.Loci.isEmpty(loci)
        ? StructureSelection.Sequence(structure, [StructureElement.Loci.toStructure(loci)])
        : StructureSelection.Empty(structure);
    const selection = Script.getStructureSelection(ofSelection.expression as never, structure, {
      currentSelection: current,
    });
    return StructureSelection.toLociWithSourceUnits(selection);
  }
  // a compiled form: cached by key and structure version
  const own = key ?? stableKey(source.normal(a));
  const hit = source.cache.get(structure, own);
  if (hit) return hit;
  const expression = 'expression' in a ? a.expression : source.compile(a);
  const selection = Script.getStructureSelection(expression as never, structure);
  const loci = StructureSelection.toLociWithSourceUnits(selection);
  // what reads a property attached later (`prepare`) is not kept: the structure's version does not move with it
  if (source.needsProperty(a)) return loci;
  source.cache.keep(structure, own, loci, source.cacheSize());
  return loci;
}

function readsLive(source: AtomsSource, a: Address): boolean {
  if (source.liveKeyword(a) || source.perStructure(a)) return true;
  if ('combine' in a) return a.of.some((p) => readsLive(source, p));
  if ('around' in a) return readsLive(source, a.around);
  return hasLive(a);
}
