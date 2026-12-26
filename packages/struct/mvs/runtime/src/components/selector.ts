/**
 * Copyright (c) 2023-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Adam Midlik <midlik@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { SortedArray } from '@molstar/core/data/int';
import {
  type ElementIndex,
  type QueryTurns,
  type QueryWork,
  Structure,
  StructureElement,
  StructureQuery,
} from '@molstar/model/model/structure';
import { structureIntersect } from '@molstar/model/model/structure/query/utils/structure-set';
import {
  StaticStructureComponentTypes,
  createStructureComponentInParts,
} from '@molstar/engine/state/helpers/structure-component';
import { PluginStateObject } from '@molstar/engine/state/objects';
import { MolScriptBuilder } from '@molstar/struct-query-language/language/builder';
import { Expression } from '@molstar/struct-query-language/language/expression';
import { mapArrayToObject, pickObjectKeys } from '@molstar/core/util/object';
import { Choice } from '@molstar/core/util/param-choice';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { capitalize } from '@molstar/core/util/string';
import {
  MVSAnnotationStructureComponentParams,
  createMVSAnnotationStructureComponent,
} from './annotation-structure-component.js';

/** Allowed values for a static selector */
export const StaticSelectorChoice = new Choice(
  mapArrayToObject(StaticStructureComponentTypes, (t) => capitalize(t)),
  'all',
);
export type StaticSelectorChoice = Choice.Values<typeof StaticSelectorChoice>;

/** Parameter definition for specifying a part of structure (kinda extension of `StructureComponentParams` from mol-plugin-state/helpers/structure-component) */
export const SelectorParams = PD.MappedStatic(
  'static',
  {
    static: StaticSelectorChoice.PDSelect(),
    expression: PD.Value<Expression>(MolScriptBuilder.struct.generator.all),
    bundle: PD.Value<StructureElement.Bundle>(StructureElement.Bundle.Empty),
    script: PD.Script({ language: 'mol-script', expression: '(sel.atom.all)' }),
    annotation: PD.Group(
      pickObjectKeys(MVSAnnotationStructureComponentParams, ['annotationId', 'fieldName', 'fieldValues']),
    ),
  },
  {
    description:
      'Define a part of the structure where this layer applies (use Static:all to apply to the whole structure)',
  },
);

/** Parameter values for specifying a part of structure */
export type Selector = PD.Values<{ selector: typeof SelectorParams }>['selector'];

/** `Selector` for selecting the whole structure */
export const SelectorAll = { name: 'static', params: 'all' } satisfies Selector;

/** Decide whether a selector is `SelectorAll` */
export function isSelectorAll(props: Selector): props is typeof SelectorAll {
  return props.name === 'static' && props.params === 'all';
}

/** Data structure for fast lookup of a structure element location in a substructure */
export type ElementSet = { [unitId: number]: SortedArray<ElementIndex> };

export const ElementSet = {
  /** Create an `ElementSet` from a structure */
  fromStructure(structure: Structure | undefined): ElementSet {
    if (!structure) return {};
    const out: ElementSet = {};
    for (const unit of structure.units) {
      out[unit.id] = unit.elements;
    }
    return out;
  },
  /** Create an `ElementSet` from the substructure of `structure` defined by `selector` */
  fromSelector(structure: Structure | undefined, selector: Selector): ElementSet {
    if (!structure) return {};
    const selection = substructureFromSelector(structure, selector);
    return this.fromStructure(selection);
  },
  /** Decide if the element set `set` contains structure element location `location` */
  has(set: ElementSet, location: StructureElement.Location): boolean {
    const array = set[location.unit.id];
    return array ? SortedArray.has(array, location.element) : false;
  },
};

/** Return a substructure of `structure` defined by `selector`; `work`: what its query is part of, else the change being made */
export function substructureFromSelector(structure: Structure, selector: Selector, work?: QueryWork): Structure {
  return StructureQuery.through(substructureInParts(structure, selector, undefined, work));
}

/** `substructureFromSelector` in parts (`QueryWorkMeter.runIn`); `turns`: those of the page. */
export function* substructureInParts(
  structure: Structure,
  selector: Selector,
  turns: QueryTurns | undefined,
  work?: QueryWork,
): StructureQuery.Parts<Structure> {
  const pso =
    selector.name === 'annotation'
      ? createMVSAnnotationStructureComponent(structure, { ...selector.params, label: '', nullIfEmpty: false }, {})
      : yield* createStructureComponentInParts(
          structure,
          { type: selector, label: '', nullIfEmpty: false },
          { source: structure, work },
          turns,
        );
  return PluginStateObject.Molecule.Structure.is(pso) ? pso.data : Structure.Empty;
}

/** What `askSelector` found, for the next that asks for it: by the selector's own params. */
const Asked = new WeakMap<object, { root: Structure; found: Structure | Error }>();
const keyOf = ({ name, params }: Selector) =>
  name !== 'annotation' && typeof params === 'object' ? params : undefined;

/** Asks beforehand what `substructureFromRootSelector` will, in parts: a theme is made in one go. */
export function* askSelector(
  { root }: Structure,
  selector: Selector,
  turns: QueryTurns | undefined,
): Generator<void, void, void> {
  const key = keyOf(selector);
  if (!key) return;
  let found: Structure | Error;
  try {
    found = yield* substructureInParts(root, selector, turns);
  } catch (e) {
    // (the theme says why not)
    found = e instanceof Error ? e : new Error(String(e));
  }
  Asked.set(key, { root, found });
}

/** Select against the root structure, then restrict the result to the supplied substructure. */
export function substructureFromRootSelector(structure: Structure, selector: Selector): Structure {
  const { root } = structure;
  const key = keyOf(selector);
  const asked = key && Asked.get(key);
  // (once: what it was asked of may say more later)
  if (key) Asked.delete(key);
  const found = asked?.root === root ? asked.found : substructureFromSelector(root, selector);
  if (found instanceof Error) throw found;
  return structureIntersect(structure, found);
}
