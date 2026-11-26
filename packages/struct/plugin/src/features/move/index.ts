/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `move` feature (plugin › Tools › Move): which node the move handles are on (`plugin.models.move`), headless: the
// handles are the viewer's (`move.*` need the page). The transform itself is the node kind's own command
// (`structure.transform`, `shape.transform`, `volume.transform`, `particles.transform`), which a drag runs with a
// `gesture`: one step, the handles' release or `move.end` closing it.

import { Mat4 } from '@molstar/core/math/linear-algebra';
import { type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PluginContext } from '@molstar/plugin/context';
import { TransformStructureConformation } from '@molstar/plugin/state/transforms/structure/hierarchy';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import { nodeOf, Unchanged } from '../../models/scene-edit.js';
import type { Ref, SceneNodeKind } from '../../models/scene-types.js';
import { codedError } from '../../reporting/errors.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { shapeMatrix } from '../shape/index.js';

/** The kinds the handles move, and the command that writes each one's matrix. */
export const MoveCommands = {
  structure: { transform: 'structure.transform', reset: 'structure.reset-transform' },
  shape: { transform: 'shape.transform', reset: 'shape.reset-transform' },
  /** A volume has no reset of its own: the handles' Reset writes the identity through `volume.transform`. */
  volume: { transform: 'volume.transform', reset: 'volume.transform' },
  particles: { transform: 'particles.transform', reset: 'particles.reset-transform' },
} as const;
export type MoveKind = keyof typeof MoveCommands;

export interface MoveTarget {
  readonly ref: Ref;
  readonly kind: MoveKind;
  /** The commands the handles run with a `gesture` and on Reset. */
  readonly transform: string;
  readonly reset: string;
}

/** `plugin.models.move`: the node the handles are on. */
export class MoveModel {
  readonly #active = new State<MoveTarget | undefined>(undefined);
  readonly active: ReadonlyState<MoveTarget | undefined> = this.#active.asReadonly;
  /** The matrix a node has now (identity when it is not moved; undefined for a kind with no reader here). */
  readonly #matrix: (target: MoveTarget) => Mat4 | undefined;

  constructor(matrix: (target: MoveTarget) => Mat4 | undefined) {
    this.#matrix = matrix;
  }

  /** @internal */
  set(target: MoveTarget | undefined) {
    this.#active.set(target);
  }

  /** The active node's matrix now: where the handles are drawn. */
  get matrix(): Mat4 | undefined {
    const t = this.#active.value;
    return t && this.#matrix(t);
  }
}

declare module '../../commands/types.js' {
  interface StructModels {
    /** Which node the move handles are on (plugin › Tools › Move). */
    readonly move: MoveModel;
  }
}

declare module '../../commands/table.js' {
  interface StructCommandTable {
    'move.start': Cmd<{ ref: Ref }>;
    'move.end': Cmd<Record<never, never>>;
  }
}

function structureMatrix(engine: PluginContext, ref: Ref): Mat4 {
  const state = engine.state.data;
  for (const c of state.tree.children.get(ref)?.values() ?? []) {
    const cell = state.cells.get(c);
    if (cell?.transform.transformer !== TransformStructureConformation) continue;
    const t = (cell.transform.params as { transform?: { name: string; params: { data: Mat4; transpose: boolean } } })
      .transform;
    if (t?.name === 'matrix') {
      const m = Mat4.clone(t.params.data);
      return t.params.transpose ? Mat4.transpose(m, m) : m;
    }
  }
  return Mat4.identity();
}

export function moveCommands(ctx: StructFeatureContext): StructCommand[] {
  const model = () => ctx.models.move;

  const start: StructCommand<{ ref: Ref }> = {
    id: 'move.start',
    title: 'Move by hand',
    category: 'Move',
    effect: 'view',
    needs: ['page'],
    params: () => ({ ref: PD.Text('') }),
    async run(args) {
      const kinds = Object.keys(MoveCommands) as SceneNodeKind[];
      const node = nodeOf(ctx.models.scene, args.ref, kinds, 'structure, shape, volume or particle list');
      const kind = node.kind as MoveKind;
      // the kind's own transform command must be composed (the volume and particles features bring theirs)
      const wanted = MoveCommands[kind].transform;
      if (!ctx.commands.commands.value.some((c) => c.id === wanted)) {
        throw codedError(
          'struct.move.not-movable',
          `'${node.label}' cannot be moved: there is no '${wanted}'`,
          undefined,
          undefined,
          {
            command: wanted,
          },
        );
      }
      if (model().active.value?.ref === args.ref) return Unchanged(`The handles are already on '${node.label}'`);
      model().set({ ref: args.ref, kind, ...MoveCommands[kind] });
      return { changed: true, message: `Moving '${node.label}'` };
    },
  };

  const end: StructCommand = {
    id: 'move.end',
    title: 'Stop moving',
    category: 'Move',
    effect: 'view',
    needs: ['page'],
    async run() {
      if (!model().active.value) return Unchanged('Nothing is being moved');
      model().set(undefined);
      return { changed: true, message: 'Stopped moving' };
    },
  };

  return [start, end];
}

export const Move: StructFeature = {
  id: 'move',
  title: 'Move by hand',
  depends: ['scene', 'structure', 'shape'],
  models: (ctx) => ({
    move: new MoveModel((t) =>
      t.kind === 'structure'
        ? structureMatrix(ctx.engine, t.ref)
        : t.kind === 'shape'
          ? shapeMatrix(ctx.engine, t.ref)
          : undefined,
    ),
  }),
  commands: moveCommands,
  init(ctx) {
    // the handles leave a node that is gone (an undo, a removal): wiring, the model's own state
    return ctx.engineData.listen((change) => {
      const active = ctx.models.move.active.value;
      if (active && change.removed.includes(active.ref)) ctx.models.move.set(undefined);
    });
  },
};
