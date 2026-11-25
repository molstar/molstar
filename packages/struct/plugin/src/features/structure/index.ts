/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `structure` feature (plugin › Scene › Switches): an assembly, model or symmetry switch updates the structure
// cell's params in place, so its id stays and what hangs from it (components, representations, looks) is derived
// again by the engine; a transform, a removal, custom properties on demand.

import { Mat4 } from '@molstar/core/math/linear-algebra';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ModelSymmetry } from '@molstar/model/formats/structure/property/symmetry';
import type { Model } from '@molstar/model/model/structure/model';
import type { Trajectory } from '@molstar/model/model/structure/trajectory';
import type { PluginContext } from '@molstar/plugin/context';
import { TransformStructureConformation } from '@molstar/plugin/state/transforms/structure/hierarchy';
import { codedError } from '../../engine/errors.js';
import { EngineTransformers } from '../../models/scene-kinds.js';
import { Changed, cellOf, nodeOf, removeCell, Unchanged, updateCellParams } from '../../models/scene-edit.js';
import {
  optional,
  type SceneCommand,
  type SceneFeature,
  type SceneFeatureContext,
} from '../../models/scene-feature.js';
import type { Ref } from '../../models/scene-types.js';

type RootParams = { type: { name: string; params?: Record<string, unknown> } };

export function structureCommands(ctx: SceneFeatureContext): SceneCommand[] {
  const { engine } = ctx;
  const structure = (ref: Ref) => nodeOf(ctx.models.scene, ref, ['structure'], 'structure');

  /** The structure cell's root definition replaced by `type` (other params kept). */
  const setType = async (ref: Ref, name: string, params: Record<string, unknown>) => {
    const cell = cellOf(engine, ref);
    const current = cell.transform.params as RootParams;
    const next: RootParams = { ...current, type: { name, params: { ...current.type.params, ...params } } };
    return updateCellParams(engine, ref, next);
  };

  const setAssembly: SceneCommand<{ structure: Ref; assembly: string }> = {
    id: 'structure.set-assembly',
    title: 'Set assembly',
    category: 'Structure',
    effect: 'commit',
    reshapesScene: true,
    params: () => ({ structure: PD.Text(''), assembly: PD.Text('') }),
    async run(args) {
      const node = structure(args.structure);
      const model = modelOf(engine, args.structure);
      if (args.assembly === 'model') {
        if (!(await setType(args.structure, 'model', {}))) return Unchanged(`'${node.label}' already shows the model`);
        return Changed(`'${node.label}': the model`);
      }
      const assemblies = model ? (ModelSymmetry.Provider.get(model)?.assemblies ?? []) : [];
      if (!assemblies.some((a) => a.id === args.assembly)) {
        throw codedError(
          'struct.structure.no-assembly',
          `'${node.label}' has no assembly '${args.assembly}'`,
          assemblies.length ? `Assemblies: ${assemblies.map((a) => a.id).join(', ')}` : 'It has none',
        );
      }
      // an assembly without an id is the first one
      const current = (cellOf(engine, args.structure).transform.params as RootParams).type;
      const shown = current.name === 'assembly' ? (current.params?.id as string) || assemblies[0].id : undefined;
      if (shown === args.assembly || !(await setType(args.structure, 'assembly', { id: args.assembly }))) {
        return Unchanged(`'${node.label}' already shows assembly ${args.assembly}`);
      }
      return Changed(`'${node.label}': assembly ${args.assembly}`);
    },
  };

  const setModel: SceneCommand<{ structure: Ref; model: number }> = {
    id: 'structure.set-model',
    title: 'Set model',
    category: 'Structure',
    effect: 'commit',
    reshapesScene: true,
    params: () => ({ structure: PD.Text(''), model: PD.Numeric(0, { min: 0, step: 1 }) }),
    async run(args) {
      const node = structure(args.structure);
      const modelRef = ancestorBy(engine, args.structure, EngineTransformers.modelFromTrajectory);
      if (!modelRef) throw codedError('struct.structure.no-models', `'${node.label}' has one model`);
      const trajectory = cellOf(engine, cellOf(engine, modelRef).transform.parent).obj?.data as Trajectory | undefined;
      const count = trajectory?.frameCount ?? 1;
      if (!Number.isInteger(args.model) || args.model < 0 || args.model >= count) {
        throw codedError(
          'struct.structure.no-model',
          `'${node.label}' has no model ${args.model}`,
          `Models 0 to ${count - 1}`,
        );
      }
      const params = cellOf(engine, modelRef).transform.params as { modelIndex: number };
      if (!(await updateCellParams(engine, modelRef, { ...params, modelIndex: args.model }))) {
        return Unchanged(`'${node.label}' already shows model ${args.model}`);
      }
      return Changed(`'${node.label}': model ${args.model + 1} of ${count}`);
    },
  };

  const setSymmetry: SceneCommand<{ structure: Ref; symmetry: string; params?: object }> = {
    id: 'structure.set-symmetry',
    title: 'Set symmetry',
    category: 'Structure',
    effect: 'commit',
    reshapesScene: true,
    params: () => ({
      structure: PD.Text(''),
      symmetry: PD.Select(
        'symmetry',
        PD.arrayToOptions(['model', 'assembly', 'symmetry', 'symmetry-mates', 'symmetry-assembly'] as const),
      ),
      params: optional(PD.Value<object>({})),
    }),
    async run(args) {
      const node = structure(args.structure);
      const definition = cellOf(engine, args.structure).params?.definition.type as
        | PD.Mapped<PD.NamedParams>
        | undefined;
      if (definition && !definition.select.options.some(([name]) => name === args.symmetry)) {
        throw codedError('struct.structure.no-symmetry', `'${node.label}' has no '${args.symmetry}'`);
      }
      if (!(await setType(args.structure, args.symmetry, (args.params ?? {}) as Record<string, unknown>))) {
        return Unchanged(`'${node.label}' already shows '${args.symmetry}'`);
      }
      return Changed(`'${node.label}': ${args.symmetry}`);
    },
  };

  const transform: SceneCommand<{ structure: Ref; matrix: Mat4 }> = {
    id: 'structure.transform',
    title: 'Transform structure',
    category: 'Structure',
    effect: 'commit',
    params: () => ({ structure: PD.Text(''), matrix: PD.Mat4(Mat4.identity()) }),
    async run(args) {
      const node = structure(args.structure);
      if (!(await setTransform(engine, args.structure, args.matrix)))
        return Unchanged(`'${node.label}' is already there`);
      return Changed(`Moved '${node.label}'`);
    },
  };

  const resetTransform: SceneCommand<{ structure: Ref }> = {
    id: 'structure.reset-transform',
    title: 'Reset transform',
    category: 'Structure',
    effect: 'commit',
    params: () => ({ structure: PD.Text('') }),
    async run(args) {
      const node = structure(args.structure);
      if (!(await setTransform(engine, args.structure, Mat4.identity()))) {
        return Unchanged(`'${node.label}' is not moved`);
      }
      return Changed(`Reset '${node.label}'`);
    },
  };

  const remove: SceneCommand<{ structure: Ref }> = {
    id: 'structure.remove',
    title: 'Remove structure',
    category: 'Structure',
    effect: 'commit',
    reshapesScene: true,
    params: () => ({ structure: PD.Text('') }),
    async run(args) {
      const node = structure(args.structure);
      await removeCell(engine, removalRoot(engine, args.structure));
      return Changed(`Removed '${node.label}'`);
    },
  };

  const computeProperties: SceneCommand<{ structure: Ref; properties: readonly string[] }> = {
    id: 'structure.compute-properties',
    title: 'Compute properties',
    category: 'Structure',
    effect: 'commit',
    params: () => ({ structure: PD.Text(''), properties: PD.Value<readonly string[]>([]) }),
    async run(args, _, signal) {
      const node = structure(args.structure);
      const properties = ctx.models.properties;
      const before = args.properties.map((p) => properties.status(args.structure, p).value.state);
      const after = await Promise.all(args.properties.map((p) => properties.ensure(args.structure, p, { signal })));
      const failed = after.find((s) => s.state === 'failed');
      if (failed?.state === 'failed') throw codedError(failed.issue.code, failed.issue.message);
      if (before.every((s) => s === 'ready')) return Unchanged(`'${node.label}' has them already`);
      return Changed(`Computed ${args.properties.length} on '${node.label}'`);
    },
  };

  return [setAssembly, setModel, setSymmetry, transform, resetTransform, remove, computeProperties];
}

/** The model a structure was built from. */
function modelOf(engine: PluginContext, structure: Ref): Model | undefined {
  const parent = cellOf(engine, structure).transform.parent;
  const obj = engine.state.data.cells.get(parent)?.obj;
  return obj?.type.name === 'Model' ? (obj.data as Model) : undefined;
}

function ancestorBy(engine: PluginContext, ref: Ref, transformer: string): Ref | undefined {
  const cells = engine.state.data.cells;
  let t = cells.get(ref)?.transform;
  while (t && t.parent !== t.ref) {
    t = cells.get(t.parent)?.transform;
    if (t?.transformer.id === transformer) return t.ref;
  }
  return undefined;
}

/**
 * The structure's conformation transform: the decorator under it, made the first time (so what hangs from the
 * structure moves with it), its matrix written after; false when it is already `matrix`.
 */
async function setTransform(engine: PluginContext, structure: Ref, matrix: Mat4): Promise<boolean> {
  const state = engine.state.data;
  let existing: Ref | undefined;
  for (const c of state.tree.children.get(structure)?.values() ?? []) {
    if (state.cells.get(c)?.transform.transformer === TransformStructureConformation) existing = c;
  }
  const params = { transform: { name: 'matrix' as const, params: { data: matrix, transpose: false } } };
  if (existing) return updateCellParams(engine, existing, params);
  if (Mat4.areEqual(matrix, Mat4.identity(), 0)) return false;
  await engine
    .build()
    .to(structure)
    .insert(TransformStructureConformation, params as never)
    .commit();
  return true;
}

/** What removing a structure removes: its plumbing up to the first ancestor that holds anything else. */
function removalRoot(engine: PluginContext, structure: Ref): Ref {
  const state = engine.state.data;
  const root = state.tree.root.ref;
  let ref = structure;
  for (;;) {
    const parent = state.cells.get(ref)?.transform.parent;
    if (!parent || parent === root || parent === ref) return ref;
    if ((state.tree.children.get(parent)?.size ?? 0) > 1) return ref;
    ref = parent;
  }
}

export const Structure: SceneFeature = {
  id: 'structure',
  title: 'Structures',
  depends: ['scene'],
  commands: structureCommands,
};
