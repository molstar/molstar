/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Move's state, with no DOM (viewer › Selection › Panel, Move): the models that can be moved (`models.move.poses`,
// committed ⊕ pending: the structures and their components), the one shown (the handles' model, else the closest one
// holding the selection, `move.closest`: a ligand's component, not its structure; else the selection's structure, else
// the first), its pose as
// numbers (position, turn: each row's edit one transaction on `models.move.edit`, a drag one step), Move by hand (the
// move tool: its handles), Reset (`move.reset`), Done (`tool.clear`). Every action is a command run as the person's.

import { Vec3 } from '@molstar/core/math/linear-algebra';
import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { IconName } from '@molstar/ui/components/icon/icon';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { type Ref, type StructPlugin, type StructResult, sceneDisplayLabels } from '@molstar/struct-plugin';
import type { MoveInfo, MoveKind, MovePlacement, MovePose } from '@molstar/struct-plugin/default';
import { latestWins } from '@molstar/ui/commands/transactions';
import { through } from '../edit-through.js';

export interface MoveHost {
  readonly plugin: StructPlugin;
  run(id: string, args?: object, options?: { gesture?: string }): Promise<StructResult>;
  /** The selection's structures (the model shown first). */
  readonly structures: ReadonlyState<readonly Ref[]>;
}

/** Each kind's icon in the models' list. */
export const MoveKindIcons: Readonly<Record<MoveKind, IconName>> = {
  structure: 'box',
  component: 'layers',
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

export class MoveSectionModel {
  readonly #host: MoveHost;
  readonly #off: (() => void)[] = [];
  #disposed = false;
  /** An axis typed while the turn is 0 (an identity reads back as the default axis): kept for that model until it turns. */
  #typed: { ref: Ref; axis: Vec3 } | undefined;

  /** The models that can be moved, committed ⊕ pending (`models.move.poses`: a turn dragged shows in every reader). */
  readonly models: ReadonlyState<readonly MoveInfo[]>;
  /** The ref of the model shown (what its body is keyed by: a pose's edit never makes it again). */
  readonly shownRef: ReadonlyState<Ref | undefined>;
  /** The model the person picked in the list (none: the handles', else the selection's, else the first). */
  readonly picked = new State<Ref | undefined>(undefined);
  /** The closest model holding every selected atom (`move.closest`: a ligand's component), read again as it changes. */
  readonly closest = new State<Ref | undefined>(undefined);
  /** The model shown. */
  readonly shown: ReadonlyState<MoveInfo | undefined>;
  /** The move tool is on for the model shown (its handles drawn). */
  readonly byHand: ReadonlyState<boolean>;
  /** The pose of the model shown: each row's edit one transaction (`move.set`, a drag one step). */
  readonly pose: ParamsFormModel<typeof PoseParams>;
  /** The labels as Scene shows them: same names told apart (`sceneDisplayLabels`). */
  readonly labels: ReadonlyState<ReadonlyMap<Ref, string>>;
  /** Why nothing can be moved, or none. */
  readonly empty: ReadonlyState<string | undefined>;

  constructor(host: MoveHost) {
    this.#host = host;
    const { plugin } = host;
    this.models = plugin.models.move.poses;
    const active = derive(plugin.models.tool, (t) =>
      t?.id === 'move' ? ((t.args as { ref?: Ref } | undefined)?.ref ?? undefined) : undefined,
    );
    this.shown = derive(
      [this.models, this.picked, active, this.closest, host.structures],
      (models, picked, handles, closest, sel) => {
        const of = (ref: Ref | undefined) => (ref ? models.find((m) => m.ref === ref) : undefined);
        return of(picked) ?? of(handles) ?? of(closest) ?? sel.map(of).find((m) => m) ?? models[0];
      },
    );
    this.shownRef = derive(this.shown, (s) => s?.ref);
    // a component by its structure's told-apart name too ("Ligand of 1TQN (2)"): two copies' components differ
    this.labels = derive([plugin.models.scene.roots, this.models], (roots, models) => {
      const shown = sceneDisplayLabels(roots);
      const out = new Map(shown);
      const scene = plugin.models.scene;
      for (const m of models) {
        if (m.kind !== 'component') continue;
        let at = scene.get(m.ref);
        const own = at?.label ?? m.label;
        while (at?.parent !== undefined && !shown.has(at.id)) at = scene.get(at.parent);
        if (at && shown.has(at.id)) out.set(m.ref, `${own} of ${shown.get(at.id)}`);
      }
      return out as ReadonlyMap<Ref, string>;
    });
    this.byHand = derive([active, this.shown], (a, s) => !!s && a === s.ref);
    this.empty = derive(this.models, (m) =>
      m.length
        ? undefined
        : plugin.commands.get('move.list')
          ? 'Nothing loaded can be moved'
          : 'Moving is not part of this viewer',
    );
    this.pose = new ParamsFormModel(PoseParams, undefined, {
      // an axis typed while the turn is 0 is kept for that model until it turns (an identity reads back as the default)
      onChange: (next, changed) => {
        const ref = this.shown.value?.ref;
        if (ref && changed === 'axis') this.#typed = { ref, axis: Vec3.clone(next.axis) };
      },
      transactions: { begin: (path) => this.#poseEdit(path) },
    });
    // the list read again when the scene's roots change and after each step (an undo); the form follows the model shown
    // the closest holding the selection too: a step may make the component it is in (Show as's New component)
    const reread = () => {
      void this.refresh();
      void this.#closest.run();
    };
    const roots = plugin.models.scene.roots.subscribe(reread);
    // the form loaded in place from the pose shown (a row held by a press keeps what is being edited)
    const shown = this.shown.subscribe(() => this.#load());
    // the closest model holding the selection, read again when it changes (a new selection drops the person's pick)
    const selection = (plugin.models as { selection?: { summary: ReadonlyState<unknown> } }).selection?.summary;
    const closest = selection?.subscribe(() => {
      this.picked.set(undefined);
      void this.#closest.run();
    });
    void this.#closest.run();
    this.#off.push(
      () => roots.unsubscribe(),
      () => shown.unsubscribe(),
      () => closest?.unsubscribe(),
      plugin.on('history', reread),
    );
  }

  readonly #closest = latestWins(async () => {
    const m = await this.#read<MoveInfo | null>('move.closest', { target: 'selection' });
    if (!this.#disposed) this.closest.set(m?.ref);
  });

  readonly #refresh = latestWins(() => this.#reread());

  refresh(): Promise<void> {
    return this.#disposed ? Promise.resolve() : this.#refresh.run();
  }

  async #reread(): Promise<void> {
    // the poses' read model reads again (`models.move.poses` follows)
    await this.#read<readonly MoveInfo[]>('move.list', {});
  }

  /**
   * A row's edit of the pose shown, one transaction on its pose (`pose:<ref>`): Position the position, Turn and its
   * axis the rotation, the rest as the press found it.
   */
  #poseEdit(path: string) {
    const ref = this.shown.value?.ref;
    if (!ref) throw new Error('No model shown');
    const tx = this.#host.plugin.models.move.edit(ref);
    const base = tx.base;
    const vec = (v: ArrayLike<number>) => [v[0], v[1], v[2]] as const;
    if (path === 'position')
      return through<MovePose | undefined, unknown>(
        tx,
        (v) => base && { ...base, position: vec(v as Vec3) },
        (p) => p && Vec3.create(...vec(p.position)),
      );
    if (path === 'angle') {
      // about the axis shown (one typed while the turn was 0 is kept for this model)
      const typed = this.#typed?.ref === ref ? vec(this.#typed.axis) : undefined;
      return through<MovePose | undefined, unknown>(
        tx,
        (v) => base && { ...base, rotation: { axis: typed ?? base.rotation.axis, angle: v as number } },
        (p) => p?.rotation.angle,
      );
    }
    // the axis: the one typed is the turn's from now on (at a turn of 0 the pose reads back the default axis: the
    // typed one is shown)
    return through<MovePose | undefined, unknown>(
      tx,
      (v) => base && { ...base, rotation: { axis: vec(v as Vec3), angle: this.pose.values.value.angle } },
      (p) => {
        if (!p) return p;
        const typed = this.#typed?.ref === ref && p.rotation.angle === 0 ? this.#typed.axis : undefined;
        return typed ?? Vec3.create(...vec(p.rotation.axis));
      },
    );
  }

  /** The form from the model shown, in place (`load` leaves a row held by a press alone). */
  #load() {
    const m = this.shown.value;
    if (!m) return;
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
    const r = await this.#host.run(id, args);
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

  async dispose(): Promise<void> {
    this.#disposed = true;
    for (const off of this.#off.splice(0)) off();
    await this.#refresh.idle();
    await this.#closest.idle();
  }
}

interface Untyped {
  run(id: string, args: object): Promise<StructResult>;
}
