/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Expression } from '@molstar/struct-query-language/language/expression';
import { MolScriptBuilder } from '@molstar/struct-query-language/language/builder';
import {
  StructureElement,
  Structure,
  StructureSelection as Sel,
  StructureQuery,
  Queries,
  QueryContext,
  type QueryTurns,
  type QueryWork,
  queryWorkOf,
  Model,
  Unit,
} from '@molstar/model/model/structure';
import { IndexPairBonds } from '@molstar/model/formats/structure/property/bonds/index-pair';
import { StructureQueryHelper } from './structure-query.js';
import { PluginStateObject as SO } from '../objects.js';
import { all } from '@molstar/engine/state/queries/structure/basic';
import {
  ion,
  lipid,
  nucleic,
  polymer,
  protein,
  branchedPlusConnected,
  ligandPlusConnected,
  coarse,
} from '@molstar/engine/state/queries/structure/type';
import { nonStandardPolymer } from '@molstar/engine/state/queries/structure/residue';
import { StateTransformer, StateObject } from '@molstar/core/state';
import { Script } from '@molstar/model/script/script';
import { assertUnreachable } from '@molstar/core/util/type-helpers';

export const StaticStructureComponentTypes = [
  'all',

  'polymer',

  'protein',
  'nucleic',
  'water',
  'ion',
  'lipid',

  'branched',
  'ligand',
  'non-standard',

  'coarse',
] as const;

export type StaticStructureComponentType = (typeof StaticStructureComponentTypes)[number];

export const StructureComponentParams = () => ({
  type: PD.MappedStatic(
    'static',
    {
      static: PD.Text<StaticStructureComponentType>('polymer'),
      expression: PD.Value<Expression>(MolScriptBuilder.struct.generator.all),
      bundle: PD.Value<StructureElement.Bundle>(StructureElement.Bundle.Empty),
      script: PD.Script({ language: 'mol-script', expression: '(sel.atom.all)' }),
    },
    { isHidden: true },
  ),
  nullIfEmpty: PD.Optional(PD.Boolean(true, { isHidden: true })),
  label: PD.Text('', { isHidden: true }),
});
export type StructureComponentParams = PD.ValuesFor<ReturnType<typeof StructureComponentParams>>;

/** What `StructureComponent` keeps between its calls */
export interface StructureComponentCache {
  /** The structure which the component was made from */
  source: Structure;
  entry?: StructureQueryHelper.CacheEntry;
  /** The component is the source structure itself (e.g. every element is selected), so its properties are not its own and it must not dispose them */
  isSource?: boolean;
  /** What its query is part of, where it is not the change being made to the scene. */
  work?: QueryWork;
}

type Component = SO.Molecule.Structure | typeof StateObject.Null;

export function createStructureComponent(
  a: Structure,
  params: StructureComponentParams,
  cache: StructureComponentCache,
): Component {
  return StructureQuery.through(createStructureComponentInParts(a, params, cache));
}

/** In parts, for a transform (`QueryWorkMeter.run`); `turns`: those of the page, none: it runs through. */
export function* createStructureComponentInParts(
  a: Structure,
  params: StructureComponentParams,
  cache: StructureComponentCache,
  turns?: QueryTurns,
): StructureQuery.Parts<Component> {
  if (turns?.isDue) yield;
  cache.source = a;

  let component: Structure = Structure.Empty;
  let label: string | undefined = void 0;
  switch (params.type.name) {
    case 'static': {
      let query: StructureQuery;
      switch (params.type.params) {
        case 'all':
          query = all.query;
          label = 'All';
          break;

        case 'polymer':
          query = polymer.query;
          label = 'Polymer';
          break;

        case 'protein':
          query = protein.query;
          label = 'Protein';
          break;
        case 'nucleic':
          query = nucleic.query;
          label = 'Nucleic';
          break;
        case 'water':
          query = Queries.internal.water();
          label = 'Water';
          break;
        case 'ion':
          query = ion.query;
          label = 'Ion';
          break;
        case 'lipid':
          query = lipid.query;
          label = 'Lipid';
          break;

        case 'branched':
          query = branchedPlusConnected.query;
          label = 'Branched';
          break;
        case 'ligand':
          query = ligandPlusConnected.query;
          label = 'Ligand';
          break;

        case 'non-standard':
          query = nonStandardPolymer.query;
          label = 'Non-standard';
          break;

        case 'coarse':
          query = coarse.query;
          label = 'Coarse';
          break;

        default:
          assertUnreachable(params.type);
      }
      const result = yield* StructureQuery.parts(query, new QueryContext(a, { turns }));
      component = Sel.unionStructure(result);
      break;
    }
    case 'script':
    case 'expression': {
      const work = cache.work ?? queryWorkOf(a);
      const { selection, entry } = yield* StructureQueryHelper.createAndRunInParts(a, params.type.params, turns, work);
      cache.entry = entry;
      component = Sel.unionStructure(selection);
      break;
    }
    case 'bundle': {
      if (params.type.params.hash !== a.hashCode) break;
      component = StructureElement.Bundle.toStructure(params.type.params, a);
      break;
    }
  }

  if (params.nullIfEmpty && component.elementCount === 0) return StateObject.Null;

  const props = {
    label: `${params.label || label || 'Component'}`,
    description: Structure.elementDescription(component),
  };
  cache.isSource = component === a;
  return new SO.Molecule.Structure(component, props);
}

export function updateStructureComponent(
  a: Structure,
  b: SO.Molecule.Structure,
  oldParams: StructureComponentParams,
  newParams: StructureComponentParams,
  cache: StructureComponentCache,
): StateTransformer.UpdateResult {
  return StructureQuery.through(updateStructureComponentInParts(a, b, oldParams, newParams, cache));
}

/** As `createStructureComponentInParts`. */
export function* updateStructureComponentInParts(
  a: Structure,
  b: SO.Molecule.Structure,
  oldParams: StructureComponentParams,
  newParams: StructureComponentParams,
  cache: StructureComponentCache,
  turns?: QueryTurns,
): StructureQuery.Parts<StateTransformer.UpdateResult> {
  if (oldParams.type.name !== newParams.type.name) return StateTransformer.UpdateResult.Recreate;

  let updated = false;

  switch (newParams.type.name) {
    case 'static': {
      if (oldParams.type.params !== newParams.type.params) {
        return StateTransformer.UpdateResult.Recreate;
      }
      // A static query reads topology and bonds, and a remapped unit keeps its bonds (unit.md §3): a trajectory frame
      // (the same units and elements on another model's coordinates) remaps the component rather than running the query.
      const equivalent = Structure.areEquivalent(a, cache.source);
      if (!equivalent && !isRemappable(a, cache.source)) {
        return StateTransformer.UpdateResult.Recreate;
      }
      // The same model, or none (an empty substructure): nothing to remap, but the label may have changed (below).
      if (equivalent && (b.data.model === a.model || !b.data.model)) break;
      // a new structure on the same model: nothing to remap it to
      if (!b.data.model || b.data.model === a.model) return StateTransformer.UpdateResult.Recreate;
      if (!Model.areHierarchiesEqual(a.model, b.data.model)) return StateTransformer.UpdateResult.Recreate;

      remapComponent(a, b, cache);
      updated = true;
      break;
    }
    case 'script':
      if (!Script.areEqual(oldParams.type.params as Script, newParams.type.params)) {
        return StateTransformer.UpdateResult.Recreate;
      }
    case 'expression': {
      if ((oldParams.type.params as Expression) !== newParams.type.params) {
        return StateTransformer.UpdateResult.Recreate;
      }

      if (a === cache.source) break;

      const entry = (cache as { entry: StructureQueryHelper.CacheEntry }).entry;

      const selection = yield* StructureQueryHelper.updateStructureInParts(entry, a, turns);
      cache.source = a;
      b.data = Sel.unionStructure(selection);
      cache.isSource = b.data === a;
      StructureQueryHelper.updateStructureObject(b, selection, newParams.label);
      updated = true;
      break;
    }
    case 'bundle': {
      const sameList = StructureElement.Bundle.areEqual(
        oldParams.type.params as StructureElement.Bundle,
        newParams.type.params,
      );
      if (a === cache.source && sameList) break;

      if (newParams.type.params.hash !== a.hashCode) {
        updated = b.data.elementCount !== 0;
        b.data = b.data.elementCount === 0 ? b.data : Structure.Empty;
      } else if (
        // A list of atoms does not depend on coordinates: the next frame remaps the component, as a static one
        sameList &&
        b.data.elementCount > 0 &&
        b.data.model !== a.model &&
        isRemappable(a, cache.source)
      ) {
        updated = true;
        remapComponent(a, b, cache);
      } else {
        updated = true;
        b.data = StructureElement.Bundle.toStructure(newParams.type.params, a);
      }
      cache.source = a;
      cache.isSource = b.data === a;
      break;
    }
  }

  if (updated) {
    if (newParams.nullIfEmpty && b.data.elementCount === 0) return StateTransformer.UpdateResult.Null;

    b.description = Structure.elementDescription(b.data);
  }

  if (oldParams.label !== newParams.label) {
    updated = true;
    b.label = `${newParams.label || b.label}`;
  }

  return updated ? StateTransformer.UpdateResult.Updated : StateTransformer.UpdateResult.Unchanged;
}

/**
 * Whether a component made of `source` holds on `a` once remapped to its model: the same atoms and operators on other
 * coordinates, with the same bonds. Not with bonds computed per frame (a query or the bonds between units would follow
 * them), a moved structure (the remap keeps the units' operators), or frames that bring bonds of their own.
 */
function isRemappable(a: Structure, source: Structure) {
  return (
    !a.dynamicBonds &&
    !source.dynamicBonds &&
    a.bondProvider === source.bondProvider &&
    // one model each: the component is remapped to it whole
    a.models.length === 1 &&
    source.models.length === 1 &&
    Structure.areHierarchiesEqual(a, source) &&
    IndexPairBonds.Provider.get(a.model) === IndexPairBonds.Provider.get(source.model) &&
    areUnitOperatorsEqual(a, source)
  );
}

/** `b`'s component moved onto `a`'s model; `a` is what it is now made of */
function remapComponent(a: Structure, b: SO.Molecule.Structure, cache: StructureComponentCache) {
  // onto the root `a` belongs to, remapped already: the components share it (structure.md §3)
  b.data = cache.isSource ? a : b.data.remapModel(a.model, a.root);
  cache.source = a;
  cache.isSource = b.data === a;
}

/** Whether each unit of `a` has the operator of the unit with its id in `b` */
function areUnitOperatorsEqual(a: Structure, b: Structure) {
  for (const u of a.units) {
    const v = b.unitMap.get(u.id);
    if (!v || !Unit.areOperatorsEqual(u, v)) return false;
  }
  return true;
}
