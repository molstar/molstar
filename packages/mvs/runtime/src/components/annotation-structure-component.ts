/**
 * Copyright (c) 2023-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Adam Midlik <midlik@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Structure } from '@molstar/model/model/structure';
import { PluginStateObject as SO } from '@molstar/engine/state/objects';
import { StateObject, StateTransformer } from '@molstar/core/state';
import { deepEqual } from '@molstar/core/util';
import { omitObjectKeys } from '@molstar/core/util/object';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { substructureFromRows } from '@molstar/model/model/structure/structure/element/schema-selection/row-structure';
import { getMVSAnnotationForStructure } from './annotation-prop.js';

/** Parameter definition for `MVSAnnotationStructureComponent` transformer */
export const MVSAnnotationStructureComponentParams = {
  annotationId: PD.Text('', { description: 'Reference to "Annotation" custom model property' }),
  fieldName: PD.Text('component', { description: 'Annotation field (column) from which to take component identifier' }),
  fieldValues: PD.MappedStatic('all', {
    all: PD.EmptyGroup(),
    selected: PD.ObjectList(
      {
        value: PD.Text(),
      },
      (obj) => obj.value,
    ),
  }),
  nullIfEmpty: PD.Optional(PD.Boolean(true, { isHidden: false })),
  label: PD.Text('', { isHidden: false }),
};

/** Parameter values for `MVSAnnotationStructureComponent` transformer */
export type MVSAnnotationStructureComponentProps = PD.ValuesFor<typeof MVSAnnotationStructureComponentParams>;

/** Transformer builder for MVS extension */
export const MVSTransform = StateTransformer.builderFactory('mvs');

/** Transformer for creating a structure component based on custom model property "Annotations" */
export type MVSAnnotationStructureComponent = typeof MVSAnnotationStructureComponent;
export const MVSAnnotationStructureComponent = MVSTransform({
  name: 'mvs-structure-component-from-annotation',
  display: {
    name: 'MVS Annotation Component',
    description: 'A molecular structure component defined by MVS annotation data.',
  },
  from: SO.Molecule.Structure,
  to: SO.Molecule.Structure,
  params: MVSAnnotationStructureComponentParams,
})({
  apply({ a, params, cache }) {
    return createMVSAnnotationStructureComponent(a.data, params, cache as MVSComponentCache);
  },
  update: ({ a, b, oldParams, newParams, cache }) => {
    return updateMVSAnnotationStructureComponent(a.data, b, oldParams, newParams, cache as MVSComponentCache);
  },
  dispose({ b, cache }) {
    // (when everything is selected the component is the source structure, which has other users)
    // (the empty structure is shared)
    if (b && !(cache as MVSComponentCache | undefined)?.isSource && b.data !== Structure.Empty)
      b.data.customPropertyDescriptors.dispose();
  },
});

/** Create a substructure based on `MVSAnnotationStructureComponentProps` */
export function createMVSAnnotationSubstructure(
  structure: Structure,
  params: MVSAnnotationStructureComponentProps,
): Structure {
  const { annotation } = getMVSAnnotationForStructure(structure, params.annotationId);
  if (annotation) {
    let rows = annotation.getRows();
    if (params.fieldValues.name === 'selected') {
      const selectedValues = new Set<string | undefined>(params.fieldValues.params.map((obj) => obj.value));
      rows = rows.filter((row, i) => selectedValues.has(annotation.getValueForRow(i, params.fieldName)));
    }
    return substructureFromRows(structure, rows);
  } else {
    return Structure.Empty;
  }
}

interface MVSComponentCache {
  source?: Structure;
  /** The component is the source structure itself (everything is selected), so it must not be disposed with the component */
  isSource?: boolean;
}

/** Create a substructure PSO based on `MVSAnnotationStructureComponentProps` */
export function createMVSAnnotationStructureComponent(
  structure: Structure,
  params: MVSAnnotationStructureComponentProps,
  cache: MVSComponentCache,
) {
  cache.source = structure;
  const component = createMVSAnnotationSubstructure(structure, params);
  cache.isSource = component === structure;

  if (params.nullIfEmpty && component.elementCount === 0) return StateObject.Null;

  let label = params.label;
  if (label === undefined || label === '') {
    if (params.fieldValues.name === 'selected' && params.fieldValues.params.length > 0) {
      const values = params.fieldValues.params;
      let valuesStr = `"${values[0].value}"`;
      if (values.length === 2) {
        valuesStr += ` + "${values[1].value}"`;
      } else if (values.length > 2) {
        valuesStr += ` + ${values.length - 1} more values`;
      }
      label = `MVS Annotation Component (${params.fieldName}: ${valuesStr})`;
    } else {
      label = 'MVS Annotation Component';
    }
  }

  const props = { label, description: Structure.elementDescription(component) };
  return new SO.Molecule.Structure(component, props);
}

/** Update a substructure PSO based on `MVSAnnotationStructureComponentProps` */
export function updateMVSAnnotationStructureComponent(
  a: Structure,
  b: SO.Molecule.Structure,
  oldParams: MVSAnnotationStructureComponentProps,
  newParams: MVSAnnotationStructureComponentProps,
  cache: MVSComponentCache,
) {
  const structureChanged = !cache.source || !Structure.areEquivalent(a, cache.source);
  cache.source = a;
  if (structureChanged) {
    return StateTransformer.UpdateResult.Recreate;
  }

  const coreParamsChanged = !deepEqual(omitObjectKeys(newParams, ['label']), omitObjectKeys(oldParams, ['label']));
  if (coreParamsChanged) {
    return StateTransformer.UpdateResult.Recreate;
  }

  const labelChanged = newParams.label !== oldParams.label;
  if (labelChanged) {
    b.label = newParams.label || b.label;
    return StateTransformer.UpdateResult.Updated;
  }

  return StateTransformer.UpdateResult.Unchanged;
}
