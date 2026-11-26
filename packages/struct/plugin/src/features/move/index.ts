/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `move` feature (plugin › Tools › Move): the move area's commands (`area.ts`), which node the move handles are on
// (`plugin.models.move`, `move.start`, `move.end`: the move tool's), the handles on a canvas (`handles.ts`; a release one
// `move.set`). The transform itself is the node kind's own command (`structure.transform`, `shape.transform`,
// `volume.transform`, `particles.transform`).

import { Mat4 } from '@molstar/core/math/linear-algebra';
import { type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import { Unchanged } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { MoveCommands, type MoveKind, moveAreaCommands } from './area.js';
import { matrixNow } from './matrix.js';
import type { MoveHandles } from './handles.js';
import type { StructTool } from '../tools/tool.js';

export {
  MoveCommands,
  type MoveInfo,
  type MoveKind,
  type MovePlacement,
  type MoveNudgeArgs,
  type MoveSetArgs,
} from './area.js';
export type { MovePose } from './pose.js';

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

  /** A handle is being dragged (Escape cancels the drag first, the tool stays on). */
  readonly dragging = new State(false);
  /** @internal: the handles' cancel (set by the feature's init). */
  cancelDrag: () => void = () => {};
  /** @internal: a release (one `move.set`; false: not taken), set by the feature's init. */
  commit: (ref: string, matrix: Mat4) => Promise<boolean> = async () => false;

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
    /** The drag in progress undone (the move tool's Escape while dragging). */
    'move.cancel-drag': Cmd<Record<never, never>>;
  }
}

export function moveCommands(ctx: StructFeatureContext): StructCommand[] {
  const model = () => ctx.models.move;

  const start: StructCommand<{ ref: Ref }> = {
    id: 'move.start',
    title: 'Move by hand',
    category: 'Move',
    effect: 'view',
    params: () => ({ ref: PD.Text('') }),
    async run(args) {
      // what can be moved (its command composed, not a streamed volume, a shape drawn): else refused, said why
      const { node, kind } = (await import('./area-run.js')).placementOfIn(ctx, args.ref);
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
    async run() {
      if (!model().active.value) return Unchanged('Nothing is being moved');
      model().set(undefined);
      return { changed: true, message: 'Stopped moving' };
    },
  };

  const cancelDrag: StructCommand = {
    id: 'move.cancel-drag',
    title: 'Cancel the drag',
    category: 'Move',
    effect: 'view',
    record: false,
    async run() {
      if (!model().dragging.value) return Unchanged('No handle is being dragged');
      model().cancelDrag();
      return { changed: true, message: 'The drag cancelled' };
    },
  };

  return [start, end, cancelDrag];
}

/**
 * The move tool (`tool.set { tool: 'move', args: { ref } }`, plugin › Tools › Tool mode): the model's handles shown while
 * it is on (`move.start`); its canvas clicks are its own and do nothing, so dragging a handle never focuses nor
 * selects. Esc (a drag first), Done or another tool ends it (`move.end`).
 */
export const MoveTool: StructTool<{ ref?: string }> = {
  id: 'move',
  title: 'Move',
  hint: () => 'Drag an arrow or a ring to move or turn the model',
  start: ({ ref }) => ({ command: 'move.start', args: { ref: ref ?? '' } }),
  pick: () => undefined,
  escape: (_args, models) => (models.move.dragging.value ? { command: 'move.cancel-drag' } : undefined),
  end: () => ({ command: 'move.end' }),
};

export const Move: StructFeature = {
  id: 'move',
  title: 'Move by hand',
  depends: ['scene', 'structure', 'shape', 'tools'],
  tools: [MoveTool],
  models: (ctx) => ({ move: new MoveModel((t) => matrixNow(ctx.engine, t.kind, t.ref)) }),
  commands: (ctx) => [...moveCommands(ctx), ...moveAreaCommands(ctx)],
  init(ctx) {
    const model = ctx.models.move;
    const { engine } = ctx;
    let centerOf: typeof import('./area-run.js').centerOf | undefined;
    const item = () => {
      const t = model.active.value;
      if (!t || !centerOf) return undefined;
      const matrix = matrixNow(engine, t.kind, t.ref);
      const center = centerOf(engine, t.kind, t.ref, matrix);
      const label = ctx.models.scene.get(t.ref)?.label ?? t.ref;
      return center ? { key: t.ref, value: { matrix, center }, label, kind: t.kind } : undefined;
    };
    // a release is one `move.set` (one step); an unchanged one is not taken (the controller puts it back)
    model.commit = async (ref, matrix) => {
      const r = await ctx.commands.run('move.set', { ref, matrix: Array.from(matrix) });
      return r.ok && r.result.changed !== false;
    };
    // the handles' code (the gizmo's transform handles) loads the first time a model is active with a canvas: the
    // start bundle carries none of it (plugin › Tools › Move, Handles)
    let handles: MoveHandles | undefined;
    let loading: Promise<void> | undefined;
    let disposed = false;
    const show = () => {
      if (handles) return handles.update();
      if (!model.active.value || !engine.canvas3d || loading) return;
      loading = Promise.all([import('./handles.js'), import('./area-run.js')]).then(([{ MoveHandles }, run]) => {
        if (disposed) return;
        centerOf = run.centerOf;
        handles = new MoveHandles(engine, item, model.commit, (on) => model.dragging.set(on));
        handles.update();
      });
    };
    model.cancelDrag = () => {
      handles?.cancel();
      model.dragging.set(false);
    };
    const subs = [
      model.active.subscribe(show),
      ctx.views.subscribe(show),
      ctx.engineData.subscribe((change) => {
        // the handles leave a node that is gone (an undo, a removal), and the move tool with them
        const active = model.active.value;
        if (active && change.removed.includes(active.ref)) {
          model.set(undefined);
          if (ctx.models.tool?.value?.id === 'move') void ctx.commands.run('tool.clear', {});
        } else handles?.changed();
      }),
    ];
    return () => {
      disposed = true;
      for (const sub of subs) sub.unsubscribe();
      handles?.hide();
    };
  },
};
