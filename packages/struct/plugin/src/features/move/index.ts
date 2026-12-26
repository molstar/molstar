/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `move` feature (plugin › Tools › Move): the move area's commands (`area.ts`), which node the move handles are on
// (`plugin.models.move`, `move.start`, `move.end`: the move tool's), the handles on a canvas (`handles.ts`; a release one
// `move.set`). The transform itself is the node kind's own command (`structure.transform`, `shape.transform`,
// `volume.transform`, `particles.transform`).

import type { Mat4 } from '@molstar/core/math/linear-algebra';
import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { Transaction, Transactions, TxSent } from '@molstar/ui/commands/transactions';
import { EngineRead, overlay } from '../../models/overlay.js';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { LatestShow } from '../../commands/latest-show.js';
import type { Cmd } from '../../commands/table.js';
import { PluginsOwn, type StructCommand } from '../../commands/types.js';
import { Unchanged } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { MoveCommands, type MoveInfo, type MoveKind, moveAreaCommands } from './area.js';
import type { MovePose } from './pose.js';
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

/** A model's pose key (ui commands §4.8): `pose:<ref>`, its value a `MovePose`. */
export const poseKey = (ref: Ref) => `pose:${ref}`;

/** The ports the poses' read model reads: the engine's writes, the transactions, the commands. */
export interface PosesPorts {
  readonly data: ReadonlyState<unknown>;
  readonly transactions: Transactions;
  readonly commands: () => { run(id: string, args: object, options: object): Promise<TxSent> };
}

/**
 * `plugin.models.move`: the node the handles are on, and what can be moved with its pose as `move.list` reads it,
 * committed ⊕ pending (plugin › Tools › Move, Models › Overlay).
 */
export class MoveModel {
  /** The poses' engine read (`move.list`'s reader, set once its chunk loads). */
  readonly read: EngineRead<readonly MoveInfo[]>;
  /** What can be moved, committed ⊕ pending: a pose being edited shows in every reader at once. */
  readonly poses: ReadonlyState<readonly MoveInfo[]>;
  readonly #ports: PosesPorts | undefined;

  constructor(ports?: PosesPorts) {
    this.#ports = ports;
    const empty: readonly MoveInfo[] = [];
    this.read = new EngineRead(ports?.data ?? new State(0), empty);
    this.poses = ports
      ? overlay(this.read.value, ports.transactions, 'pose:', (list, key, v) => {
          const ref = key.slice(5);
          const i = list.findIndex((m) => m.ref === ref);
          if (i < 0 || list[i].pose === v) return list;
          const out = list.slice();
          out[i] = { ...list[i], pose: v as MovePose };
          return out;
        })
      : this.read.value;
  }

  /** What can be moved as the engine has it, no edit laid over. */
  committed(): readonly MoveInfo[] {
    return this.read.value.value;
  }

  /** A model's pose as a transaction (ui commands §4.8): `move.set { ref, position, rotation }`, live, one step. */
  edit(ref: Ref): Transaction<MovePose | undefined> {
    const ports = this.#ports;
    if (!ports) throw new Error('The move model has no transactions');
    return ports.transactions.begin<MovePose | undefined>({
      key: poseKey(ref),
      read: derive(this.read.value, (list) => list.find((m) => m.ref === ref)?.pose),
      equals: (a, b) => a === b || JSON.stringify(a) === JSON.stringify(b),
      label: 'Move',
      send: (pose, { gesture, signal }) =>
        pose
          ? ports
              .commands()
              .run('move.set', { ref, position: pose.position, rotation: pose.rotation }, { gesture, signal })
          : Promise.resolve({ ok: true }),
    });
  }

  readonly #active = new State<MoveTarget | undefined>(undefined);
  readonly active: ReadonlyState<MoveTarget | undefined> = this.#active.asReadonly;
  /** @internal: `move.start` and `move.end`, the last asked wins (plugin › Loading › Lazy shows). */
  readonly shows = new LatestShow<Ref | undefined>(derive(this.#active, (t) => t?.ref));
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
      let label = args.ref;
      const shown = await model().shows.show(args.ref, async (last) => {
        const { node, kind } = (await import('./area-run.js')).placementOfIn(ctx, args.ref);
        label = node.label;
        if (last()) model().set({ ref: args.ref, kind, ...MoveCommands[kind] });
      });
      if (shown) return { changed: true, message: `Moving '${label}'` };
      label = ctx.models.scene.get(args.ref)?.label ?? label;
      const on = model().shows.asked.value === args.ref;
      return Unchanged(on ? `The handles are already on '${label}'` : `Moving '${label}' was ended before it began`);
    },
  };

  const end: StructCommand = {
    id: 'move.end',
    title: 'Stop moving',
    category: 'Move',
    effect: 'view',
    async run() {
      // a start whose chunk is on its way is ended too
      if (!(await model().shows.show(undefined, () => model().set(undefined))))
        return Unchanged('Nothing is being moved');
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
  models: (ctx) => ({
    move: new MoveModel({
      data: ctx.engineData,
      transactions: ctx.commands.transactions,
      commands: () => ctx.commands as never,
    }),
  }),
  commands: (ctx) => [...moveCommands(ctx), ...moveAreaCommands(ctx)],
  init(ctx) {
    const model = ctx.models.move;
    const { engine } = ctx;
    // the move area's chunk (matrix and center readers), set once the handles' load finished
    let run: typeof import('./area-run.js') | undefined;
    const item = () => {
      const t = model.active.value;
      if (!t || !run) return undefined;
      const matrix = run.matrixNow(engine, t.kind, t.ref);
      const center = run.centerOf(engine, t.kind, t.ref, matrix);
      const label = ctx.models.scene.get(t.ref)?.label ?? t.ref;
      return center ? { key: t.ref, value: { matrix, center }, label, kind: t.kind } : undefined;
    };
    // a release is one `move.set` (one step); an unchanged one is not taken (the controller puts it back)
    model.commit = async (ref, matrix) => {
      const r = await ctx.commands.run('move.set', { ref, matrix: Array.from(matrix) }, { pressed: true });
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
      loading = Promise.all([import('./handles.js'), import('./area-run.js')]).then(([{ MoveHandles }, loaded]) => {
        if (disposed) return;
        run = loaded;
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
          if (ctx.models.tool?.value?.id === 'move') void ctx.commands.run('tool.clear', {}, PluginsOwn);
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
