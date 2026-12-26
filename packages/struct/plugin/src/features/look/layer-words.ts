/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a style layer came to, in words (plugin › Themes › Layers): the target, its atoms and where they are, or that
// it is nothing there now. A chunk of its own, loaded with the first layer's step.

import type { PluginContext } from '@molstar/engine/context';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { codeMessage } from '../../reporting/codes.js';
import type { StructIssue } from '../../reporting/log.js';
import type { Address } from '../../selection/types.js';
import { compileTarget } from '../component/index.js';
import { type ComponentType, lociOf, toExpression } from '../component/target.js';
import { chainsOf } from './drawn.js';

/** At most this many of a structure's chains are named. */
const MaxChains = 12;

export interface LayerPlace {
  readonly label: string;
  readonly structure: Structure | undefined;
  readonly select: Address;
}

export interface LayerWords {
  /** "A:45-60, 129 atoms, in 1CBS"; the target alone where it is nothing. */
  readonly what: string;
  /** Set when it is nothing in every structure, which reads as success otherwise (a wrong chain id). */
  readonly nothing?: StructIssue;
}

/** The words of a layer on `target` (as the step says it) in `places`; `layer` is what is kept ("color"). */
export function layerWords(
  engine: PluginContext,
  target: string,
  layer: string,
  places: readonly LayerPlace[],
): LayerWords {
  const on: LayerPlace[] = [];
  let atoms = 0;
  let type: ComponentType | undefined;
  for (const p of places) {
    let size = 0;
    try {
      type = compileTarget(engine, p.select);
      size = p.structure ? StructureElement.Loci.size(lociOf(type, p.structure)) : 0;
    } catch {
      // a target that does not compile is nothing there, as the layers' list says it
    }
    if (size) on.push(p);
    atoms += size;
  }
  if (on.length) {
    const names = where(on);
    // a structure named as the target is not named twice
    const place = on.length === 1 && names === target ? '' : `, in ${names}`;
    return { what: `${target}, ${atoms} atom${atoms === 1 ? '' : 's'}${place}` };
  }
  const code = 'struct.target.nothing';
  const values = { target, layer, structures: where(places), chains: type ? chainsText(type, places) : '' };
  return { what: target, nothing: { code, severity: 'warning', message: codeMessage(code, values) } };
}

const where = (places: readonly LayerPlace[]) =>
  places.length === 1 ? places[0].label : `${places.length} structures`;

/** "; its chains: A, B", for a target that names a chain. */
function chainsText(type: ComponentType, places: readonly LayerPlace[]): string {
  const expression = JSON.stringify(toExpression(type));
  const kind = expression.includes('.auth_asym_id') ? 'auth' : expression.includes('.label_asym_id') ? 'label' : '';
  if (!kind) return '';
  const chains = new Set<string>();
  // a chain of one of several models is keyed with its model (`A|1`)
  for (const p of places)
    if (p.structure) for (const c of chainsOf(p.structure, kind)) chains.add(c.replace(/\|\d+$/, ''));
  if (!chains.size) return '';
  const more = chains.size - MaxChains;
  const names = [...chains].slice(0, MaxChains).join(', ');
  return `; ${places.length === 1 ? 'its' : 'their'} chains: ${names}${more > 0 ? ` and ${more} more` : ''}`;
}
