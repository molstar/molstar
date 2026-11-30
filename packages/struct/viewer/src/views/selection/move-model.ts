/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Move's state, with no DOM (viewer › Selection › Panel, Move): the models that can be moved (`move.list`), the one
// shown (the handles' model, else the selection's structure, else the first), its pose as numbers (position, turn:
// each change one `move.set`, a press on the form a gesture: one step), Move by hand (the move tool: its handles),
// Reset (`move.reset`), Done (`tool.clear`). Every action is a command run as the person's.

import { Vec3 } from '@molstar/core/math/linear-algebra';
import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { IconName } from '@molstar/ui/components/icon/icon';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { type Ref, type StructPlugin, type StructResult, sceneDisplayLabels } from '@molstar/struct-plugin';
import type { MoveInfo, MoveKind, MovePlacement } from '@molstar/struct-plugin/default';
import { latestWins } from '@molstar/ui/commands/transactions';

export interface MoveHost {
  readonly plugin: StructPlugin;
  run(id: string, args?: object, options?: { gesture?: string }): Promise<StructResult>;
  /** The selection's structures (the model shown first). */
  readonly structures: ReadonlyState<readonly Ref[]>;
}

/** Each kind's icon in the models' list. */
export const MoveKindIcons: Readonly<Record<MoveKind, IconName>> = {
  structure: 'box',
  shape: 'shapes',
  volume: 'layers',
  particles: 'layout-grid',
};

/** The pose as numbers: where the center is (Å), the turn from as loaded (an axis, degrees). */
const PoseParams = {
  position: PD.Vec3(Vec3.create(0, 0, 0), {}, { label: 'Position (Å)' }),
  axis: PD.Vec3(Vec3.create(0, 0, 1), {}, { label: 'Turn axis' }),
  angle: PD.Numeric(0, { min: -180, max: 180, step: 1 }, { label: 'Turn (°)' }),
};

let gestures = 0;

export class MoveSectionModel {
  readonly #host: MoveHost;
  readonly #off: (() => void)[] = [];
  #disposed = false;
  #gesture: string | undefined;
  /** An axis typed while the turn is 0 (an identity reads back as the default axis): kept for that model until it turns. */
  #typed: { ref: Ref; axis: Vec3 } | undefined;

  /** The models that can be moved (`move.list`). */
  readonly models = new State<readonly MoveInfo[]>([]);
  /** The model the person picked in the list (none: the handles', else the selection's, else the first). */
  readonly picked = new State<Ref | undefined>(undefined);
  /** The model shown. */
  readonly shown: ReadonlyState<MoveInfo | undefined>;
  /** The move tool is on for the model shown (its handles drawn). */
  readonly byHand: ReadonlyState<boolean>;
  /** The pose of the model shown: each change one `move.set`. */
  readonly pose: ParamsFormModel<typeof PoseParams>;
  /** The labels as Scene shows them: same names told apart (`sceneDisplayLabels`). */
  readonly labels: ReadonlyState<ReadonlyMap<Ref, string>>;
  /** Why nothing can be moved, or none. */
  readonly empty: ReadonlyState<string | undefined>;

  constructor(host: MoveHost) {
    this.#host = host;
    const { plugin } = host;
    const active = derive(plugin.models.tool, (t) =>
      t?.id === 'move' ? ((t.args as { ref?: Ref } | undefined)?.ref ?? undefined) : undefined,
    );
    this.shown = derive([this.models, this.picked, active, host.structures], (models, picked, handles, sel) => {
      const of = (ref: Ref | undefined) => (ref ? models.find((m) => m.ref === ref) : undefined);
      return of(picked) ?? of(handles) ?? sel.map(of).find((m) => m) ?? models[0];
    });
    this.labels = derive(plugin.models.scene.roots, (roots) => sceneDisplayLabels(roots));
    this.byHand = derive([active, this.shown], (a, s) => !!s && a === s.ref);
    this.empty = derive(this.models, (m) =>
      m.length
        ? undefined
        : plugin.commands.get('move.list')
          ? 'Nothing loaded can be moved'
          : 'Moving is not part of this viewer',
    );
    this.pose = new ParamsFormModel(PoseParams, undefined, {
      onChange: (next, changed) => {
        const ref = this.shown.value?.ref;
        if (!ref) return;
        if (changed === 'axis') this.#typed = { ref, axis: Vec3.clone(next.axis) };
        const args =
          changed === 'position'
            ? { ref, position: Array.from(next.position) }
            : { ref, rotation: { axis: Array.from(next.axis), angle: next.angle } };
        void this.#run('move.set', args);
      },
    });
    // the list read again when the scene's roots change and after each step (an undo); the form follows the model shown
    const reread = () => void this.refresh();
    const roots = plugin.models.scene.roots.subscribe(reread);
    const shown = this.shown.subscribe(() => this.#load());
    this.#off.push(
      () => roots.unsubscribe(),
      () => shown.unsubscribe(),
      plugin.on('history', reread),
    );
  }

  readonly #refresh = latestWins(() => this.#reread());

  refresh(): Promise<void> {
    return this.#disposed ? Promise.resolve() : this.#refresh.run();
  }

  async #reread(): Promise<void> {
    const r = await this.#read<readonly MoveInfo[]>('move.list', {});
    if (r && !this.#disposed) this.models.set(r);
    this.#load();
  }

  /** The form from the model shown (not while a press holds it). */
  #load() {
    const m = this.shown.value;
    if (!m || this.#gesture) return;
    const { position, rotation } = m.pose;
    const typed = this.#typed?.ref === m.ref && rotation.angle === 0 ? this.#typed.axis : undefined;
    if (!typed) this.#typed = undefined;
    this.pose.load({
      position: Vec3.create(position[0], position[1], position[2]),
      axis: typed ?? Vec3.create(rotation.axis[0], rotation.axis[1], rotation.axis[2]),
      angle: rotation.angle,
    });
  }

  async #read<T>(id: string, args: object): Promise<T | undefined> {
    const { plugin } = this.#host;
    if (!plugin.commands.get(id)) return undefined;
    const r = await (plugin.commands as unknown as Untyped).run(id, args);
    return r.ok ? (r.value as T) : undefined;
  }

  async #run(id: string, args: object = {}): Promise<StructResult> {
    const r = await this.#host.run(id, args, this.#gesture ? { gesture: this.#gesture } : undefined);
    await this.refresh();
    return r;
  }

  /** A model picked in the list: shown; with the handles on, they go to it. */
  async pick(ref: Ref): Promise<void> {
    this.picked.set(ref);
    if (this.#host.plugin.models.tool.value?.id === 'move')
      await this.#run('tool.set', { tool: 'move', args: { ref } });
  }

  /** Move by hand: the move tool on the model shown (its handles), or off (Done). */
  toggleByHand = () => {
    const m = this.shown.value;
    if (!m) return Promise.resolve(undefined);
    return this.byHand.value ? this.#run('tool.clear') : this.#run('tool.set', { tool: 'move', args: { ref: m.ref } });
  };
  /** Done: the handles hidden (the tool off). */
  done = () => this.#run('tool.clear');
  /** Back to as loaded: `move.reset`, one step. */
  reset = () => {
    const m = this.shown.value;
    return m ? this.#run('move.reset', { ref: m.ref }) : Promise.resolve(undefined);
  };

  /** The model shown's placement now (its center, matrix: v5's numbers). */
  placement(): Promise<MovePlacement | undefined> {
    const m = this.shown.value;
    return m ? this.#read<MovePlacement>('move.pose', { ref: m.ref }) : Promise.resolve(undefined);
  }

  beginGesture(): void {
    this.#gesture = `move-${++gestures}`;
  }
  endGesture(): void {
    this.#gesture = undefined;
    this.#load();
  }

  async dispose(): Promise<void> {
    this.#disposed = true;
    for (const off of this.#off.splice(0)) off();
    await this.#refresh.idle();
  }
}

interface Untyped {
  run(id: string, args: object): Promise<StructResult>;
}
