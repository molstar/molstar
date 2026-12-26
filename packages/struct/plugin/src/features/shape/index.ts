/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `shape` feature (plugin › Tools › Shapes): the scene's shape nodes (a mesh loaded on its own, MolViewSpec
// primitives, a structure's unit cell) as commands: the eye, the representation's params, removal, and a move by the
// engine's `TransformShapeProvider` decorator (the structure's conformation transform for a shape). A shape has the
// provider's geometry params; the unit cell has its own, and no provider, so it cannot be moved.

import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PluginContext } from '@molstar/engine/context';
import { PluginStateObject as SO } from '@molstar/engine/state/objects';
import {
  getTransformFromParams,
  type TransformParam,
  transformParamsNeedCentroid,
} from '@molstar/engine/state/transforms/helpers';
import { ShapeRepresentation3D } from '@molstar/engine/state/transforms/shape/representation';
import { BoxShape3D } from '@molstar/engine/state/transforms/shape/box';
import { TransformShapeProvider } from '@molstar/engine/state/transforms/shape/transform';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import {
  Changed,
  cellOf,
  nodeOf,
  removeCell,
  sameValue,
  setCellVisible,
  Unchanged,
  updateCellParams,
} from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import { codedError } from '../../reporting/errors.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';

declare module '../../commands/table.js' {
  interface StructCommandTable {
    'shape.set-visibility': Cmd<{ ref: Ref; visible: boolean }>;
    /** A shallow merge into the representation's params (a slider's drag coalesces to one step). */
    'shape.update': Cmd<{ ref: Ref; params: object }>;
    'shape.remove': Cmd<{ ref: Ref }>;
    /** The shape moved as a whole; a drag with a `gesture` is one step (F-MOVE-1). */
    'shape.transform': Cmd<{ ref: Ref; matrix: Mat4 }>;
    'shape.reset-transform': Cmd<{ ref: Ref }>;
  }
}

/** The provider a shape representation draws, past its transform decorator; undefined for a shape with none. */
function providerOf(engine: PluginContext, ref: Ref): Ref | undefined {
  const state = engine.state.data;
  let at = state.cells.get(ref)?.transform.parent;
  while (at) {
    const cell = state.cells.get(at);
    if (!cell) return undefined;
    if (cell.transform.transformer === TransformShapeProvider) {
      at = cell.transform.parent;
      continue;
    }
    return SO.Shape.Provider.is(cell.obj) ? at : undefined;
  }
  return undefined;
}

/** The decorator under a provider (the move), if made. */
function decoratorOf(engine: PluginContext, provider: Ref): Ref | undefined {
  const state = engine.state.data;
  for (const c of state.tree.children.get(provider)?.values() ?? []) {
    if (state.cells.get(c)?.transform.transformer === TransformShapeProvider) return c;
  }
  return undefined;
}

/** What removing a shape removes: its plumbing up to the first ancestor that holds anything else. */
function removalRoot(engine: PluginContext, ref: Ref): Ref {
  const state = engine.state.data;
  const root = state.tree.root.ref;
  let at = ref;
  for (;;) {
    const parent = state.cells.get(at)?.transform.parent;
    if (!parent || parent === root || parent === at) return at;
    if ((state.tree.children.get(parent)?.size ?? 0) > 1) return at;
    // a structure's model is never removed with its unit cell
    if (SO.Molecule.Model.is(state.cells.get(parent)?.obj)) return at;
    at = parent;
  }
}

const matrixParams = (matrix: Mat4) => ({
  transform: { name: 'matrix' as const, params: { data: matrix, transpose: false } },
});

/** A shape's own provider (none: it cannot be moved, a unit cell). */
export const shapeProviderOf = (engine: PluginContext, ref: Ref) => providerOf(engine, ref);

/** The shape's matrix now (identity without a move). */
export function shapeMatrix(engine: PluginContext, ref: Ref): Mat4 {
  const provider = providerOf(engine, ref);
  const decorator = provider && decoratorOf(engine, provider);
  const t = decorator ? (cellOf(engine, decorator).transform.params as { transform: TransformParam }) : undefined;
  // (about its centroid: known once it is drawn, and nothing here writes it)
  return t && !transformParamsNeedCentroid(t.transform)
    ? getTransformFromParams(t.transform, Vec3.zero())
    : Mat4.identity();
}

export function shapeCommands(ctx: StructFeatureContext): StructCommand[] {
  const { engine, config } = ctx;
  const shape = (ref: Ref) => nodeOf(ctx.models.scene, ref, ['shape'], 'shape');
  const movable = (ref: Ref) => {
    const node = shape(ref);
    const provider = providerOf(engine, ref);
    if (!provider) {
      throw codedError('struct.shape.not-movable', `'${node.label}' cannot be moved: it has no provider of its own`);
    }
    return { node, provider };
  };

  const setVisibility: StructCommand<{ ref: Ref; visible: boolean }> = {
    id: 'shape.set-visibility',
    title: 'Set shape visibility',
    category: 'Shape',
    effect: config.scene.visibilityUndoable ? 'commit' : 'view',
    coalesce: 'scene.set-visibility',
    params: () => ({ ref: PD.Text(''), visible: PD.Boolean(true) }),
    async run(args) {
      const node = shape(args.ref);
      if (!setCellVisible(engine, args.ref, args.visible)) {
        return Unchanged(`'${node.label}' is already ${args.visible ? 'shown' : 'hidden'}`);
      }
      return Changed(`${args.visible ? 'Shown' : 'Hidden'} '${node.label}'`);
    },
  };

  const update: StructCommand<{ ref: Ref; params: object }> = {
    id: 'shape.update',
    title: 'Update shape',
    category: 'Shape',
    effect: 'commit',
    coalesce: 'shape.update',
    params: () => ({ ref: PD.Text(''), params: PD.Value<object>({}) }),
    async run(args) {
      const node = shape(args.ref);
      const now = (cellOf(engine, args.ref).transform.params ?? {}) as Record<string, unknown>;
      const unknown = Object.keys(args.params).filter((k) => !(k in now));
      if (unknown.length) {
        throw codedError(
          'struct.shape.no-param',
          `'${node.label}' has no param '${unknown[0]}'`,
          undefined,
          undefined,
          { params: Object.keys(now) },
        );
      }
      if (!(await updateCellParams(engine, args.ref, { ...now, ...args.params }))) {
        return Unchanged(`'${node.label}' already has these params`);
      }
      return Changed(`Updated '${node.label}'`);
    },
  };

  const remove: StructCommand<{ ref: Ref }> = {
    id: 'shape.remove',
    title: 'Remove shape',
    category: 'Shape',
    effect: 'commit',
    reshapesScene: true,
    params: () => ({ ref: PD.Text('') }),
    async run(args) {
      const node = shape(args.ref);
      await removeCell(engine, removalRoot(engine, args.ref));
      return Changed(`Removed '${node.label}'`);
    },
  };

  /** The decorator under the provider, made the first time (what hangs from the provider moves with it). */
  const write = async (provider: Ref, matrix: Mat4) => {
    const params = matrixParams(matrix);
    const decorator = decoratorOf(engine, provider);
    if (decorator) {
      if (sameValue(cellOf(engine, decorator).transform.params, params)) return false;
      await updateCellParams(engine, decorator, params);
      return true;
    }
    if (Mat4.areEqual(matrix, Mat4.identity(), 0)) return false;
    await engine
      .build()
      .to(provider)
      .insert(TransformShapeProvider, params as never)
      .commit();
    return true;
  };

  const transform: StructCommand<{ ref: Ref; matrix: Mat4 }> = {
    id: 'shape.transform',
    title: 'Move shape',
    category: 'Shape',
    effect: 'commit',
    coalesce: 'shape.transform',
    params: () => ({ ref: PD.Text(''), matrix: PD.Mat4(Mat4.identity()) }),
    async run(args) {
      const { node, provider } = movable(args.ref);
      if (!(await write(provider, args.matrix))) return Unchanged(`'${node.label}' is already there`);
      return Changed(`Moved '${node.label}'`);
    },
  };

  const resetTransform: StructCommand<{ ref: Ref }> = {
    id: 'shape.reset-transform',
    title: 'Reset shape transform',
    category: 'Shape',
    effect: 'commit',
    params: () => ({ ref: PD.Text('') }),
    async run(args) {
      const { node, provider } = movable(args.ref);
      if (!(await write(provider, Mat4.identity()))) return Unchanged(`'${node.label}' is not moved`);
      return Changed(`Reset '${node.label}'`);
    },
  };

  return [setVisibility, update, remove, transform, resetTransform];
}

export const Shape: StructFeature = {
  id: 'shape',
  title: 'Shapes',
  depends: ['scene'],
  commands: shapeCommands,
  // the engine's shape representation, what every shape draws through (a mesh, MolViewSpec's, an extension's: a
  // kinemage's, the tunnels'): a kind of the sessions, its params its shape's, so open (plugin › Session › Data)
  session: {
    transformers: [ShapeRepresentation3D as never, TransformShapeProvider as never, BoxShape3D as never],
    kinds: [{ kind: 'shape-representation-3d', open: true }],
  },
};
