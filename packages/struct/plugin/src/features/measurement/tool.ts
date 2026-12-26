/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The measure tool (plugin › Measurements, Tool): `measurement.start` (a kind, a first pick), `measurement.pick` (one
// pick: a view's `scene.pick`, a host's), `measurement.cancel` (the viewer's Escape ladder; on the canvas the tool's key
// behavior takes Escape while it measures). Picks are exact atoms (a target per pick); the last one runs
// `measurement.add`, one step. The tool is view state, never in the document: no step, no session. Nothing runs per
// pointer move: picks are commands.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { BehaviorParams, StructBehavior } from '../../behaviors/types.js';
import type { StructCommand, StructRunOptions } from '../../commands/types.js';
import { optional, Unchanged } from '../../models/scene-edit.js';
import { codedError } from '../../reporting/errors.js';
import { bundleTarget } from '../../selection/pick.js';
import type { Ref, Target, TargetInput } from '../../selection/types.js';
import type { StructFeatureContext } from '../../spec.js';
import type { StructTool } from '../tools/tool.js';
import { isEmptyResolution, notFound } from '../selection/index.js';

/** What `measurement.add` and the tool measure. */
export type MeasureKind = 'distance' | 'angle' | 'dihedral' | 'label' | 'orientation' | 'plane';

export const MeasureKinds: readonly MeasureKind[] = ['distance', 'angle', 'dihedral', 'label', 'orientation', 'plane'];

/** Picks each kind needs: one atom each for the three geometric kinds, one target for the rest. */
export const MeasureNeeds: Readonly<Record<MeasureKind, number>> = {
  distance: 2,
  angle: 3,
  dihedral: 4,
  label: 1,
  orientation: 1,
  plane: 1,
};

/** Whether a kind's picks are single atoms. */
export const byAtoms = (kind: MeasureKind) => kind === 'distance' || kind === 'angle' || kind === 'dihedral';

/** The tool in progress: its kind, what it needs, the picks so far (exact atoms, in order). */
export interface MeasureTool {
  readonly kind: MeasureKind;
  readonly needs: number;
  readonly picks: readonly Target[];
}

declare module '../../commands/types.js' {
  interface StructModels {
    /** The measure tool in progress, or none (plugin › Measurements, Tool). */
    readonly measureTool: ReadonlyState<MeasureTool | undefined>;
  }
}

declare module '../../behaviors/types.js' {
  interface StructBehaviorTable {
    /** Escape on the canvas ends the measure tool while it measures (the first rung of the viewer's ladder). */
    'measurement.behavior.tool-keys': Record<never, never>;
  }
}

/** The tool's state: written by its commands and by the scene (a pick of a structure gone is dropped). */
export class MeasureToolModel {
  readonly state = new State<MeasureTool | undefined>(undefined);

  /** Picks naming a structure no longer loaded dropped (EC: a target removed mid-pick); whether any was. */
  drop(has: (ref: Ref) => boolean): boolean {
    const t = this.state.value;
    if (!t) return false;
    const picks = t.picks.filter(
      (p) => p.structures === undefined || p.structures === 'current' || p.structures.every(has),
    );
    if (picks.length === t.picks.length) return false;
    this.state.set({ ...t, picks });
    return true;
  }
}

/** The run a pick is part of: what the finishing add runs with. */
interface Run {
  readonly signal: AbortSignal;
  readonly options: StructRunOptions;
}

const label = (n: number) => `${n} pick${n === 1 ? '' : 's'}`;

/**
 * The tool's commands. `measure` makes the measurement once the picks are complete (`measurement.add`, a commit: its
 * own run and step, queued after this view run).
 */
export function measureToolCommands(ctx: StructFeatureContext, model: MeasureToolModel): StructCommand[] {
  const { targets } = ctx;
  const kindParam = () => PD.Select<MeasureKind>('distance', PD.arrayToOptions([...MeasureKinds]));

  /** One pick as exact atoms in one structure: any part, a point at the centre of its bounding sphere (v5's: `measurement.add`). */
  const pickOf = (input: TargetInput): Target => {
    const r = targets.resolveLoci(input, { single: true });
    if (isEmptyResolution(r)) notFound(targets, r);
    const [ref, loci] = [...r.loci].find(([, l]) => !StructureElement.Loci.isEmpty(l))!;
    return bundleTarget(ref, loci);
  };

  /** The tool with one more pick; the measurement made when it is complete. */
  const add = async (tool: MeasureTool, pick: Target, message: string, run: Run) => {
    const next = { ...tool, picks: [...tool.picks, pick] };
    if (next.picks.length < next.needs) {
      model.state.set(next);
      return { changed: true, message: `${message}: ${label(next.picks.length)} of ${next.needs}` };
    }
    // the add runs as this run does: a group joined by its signal (inside a group, that group's step; a plain run of a
    // lane command from inside one is refused, ui's commands §4.7), with its origin; the picks go once it is made
    const r = await ctx.commands.group(
      `Measure ${tool.kind}`,
      async (scope) => {
        const o = await scope.run('measurement.add', { kind: tool.kind, targets: next.picks });
        if (!o.ok) throw codedError(o.detail?.code ?? 'struct.measurement.failed', o.message);
        return o;
      },
      undefined,
      { signal: run.options.signal ?? run.signal, ...(run.options.origin ? { origin: run.options.origin } : {}) },
    );
    if (!r.ok) {
      // the tool keeps its picks before this one: the last pick may be made again
      model.state.set(tool);
      throw codedError(r.detail?.code ?? 'struct.measurement.failed', `The ${tool.kind} was not made: ${r.message}`);
    }
    if (model.state.value === tool || model.state.value === undefined) model.state.set(undefined);
    return { changed: true, message: r.value?.message ?? r.message, data: r.value?.value };
  };

  const start: StructCommand<{ kind: MeasureKind; from?: TargetInput }> = {
    id: 'measurement.start',
    needs: ['loaded-structure'],
    title: 'Measure',
    category: 'Measurement',
    effect: 'view',
    // a first pick may complete it: `measurement.add`, its own step
    queues: true,
    record: false,
    params: () => ({ kind: kindParam(), from: optional(PD.Value<TargetInput>('')) }),
    fields: { from: { format: 'target' } },
    async run(args, _c, signal, options) {
      const was = model.state.value;
      const tool: MeasureTool = { kind: args.kind, needs: MeasureNeeds[args.kind], picks: [] };
      // a new start ends the one in progress (its picks dropped)
      const said = was ? ` (the ${was.kind} in progress cancelled)` : '';
      if (args.from === undefined) {
        model.state.set(tool);
        return { changed: true, message: `Measuring a ${args.kind}: pick ${label(tool.needs)}${said}` };
      }
      const pick = pickOf(args.from);
      return add(tool, pick, `Measuring a ${args.kind}${said}`, { signal, options });
    },
  };

  // the key's: the measure tool at its last kind (`tool.set` keeps it), on already nothing to do
  const turnOn: StructCommand<object> = {
    id: 'measurement.tool',
    needs: ['loaded-structure'],
    title: 'Start measuring',
    category: 'Measurement',
    shortcut: { key: 'm' },
    effect: 'view',
    // the tool's start is a run of its own
    queues: true,
    record: false,
    when: () => (ctx.commands.get('tool.set') ? true : 'There are no tools here'),
    async run(_args, _c, signal, options) {
      const o = await ctx.commands.run(
        'tool.set',
        { tool: 'measure' },
        { signal: options?.signal ?? signal, ...(options?.origin ? { origin: options.origin } : {}) },
      );
      if (!o.ok) throw codedError(o.detail?.code ?? 'struct.tool.failed', o.message);
      return { changed: o.result.changed !== false, message: o.message };
    },
  };

  const pick: StructCommand<{ target: TargetInput }> = {
    id: 'measurement.pick',
    title: 'Pick for the measurement',
    category: 'Measurement',
    effect: 'view',
    // the last pick runs `measurement.add`, its own step
    queues: true,
    record: false,
    when: () => (model.state.value ? true : 'No measurement is in progress: start one first'),
    params: () => ({ target: PD.Value<TargetInput>('') }),
    async run(args, _c, signal, options) {
      const tool = model.state.value;
      if (!tool) return Unchanged('No measurement is in progress');
      return add(tool, pickOf(args.target), 'Picked', { signal, options });
    },
  };

  const cancel: StructCommand<object> = {
    id: 'measurement.cancel',
    title: 'Stop measuring',
    category: 'Measurement',
    effect: 'view',
    record: false,
    async run(_args, c, signal, options) {
      const tool = model.state.value;
      if (!tool) return Unchanged('No measurement is in progress');
      model.state.set(undefined);
      // cancelled from elsewhere (a view, a host): the measure tool goes off too (its end, run first, finds no picks)
      if (c.models.tool?.value?.id === 'measure')
        await ctx.commands.run(
          'tool.clear',
          {},
          { signal: options?.signal ?? signal, ...(options?.origin ? { origin: options.origin } : {}) },
        );
      return { changed: true, message: `Stopped measuring the ${tool.kind}` };
    },
  };

  return [start, turnOn, pick, cancel];
}

/** Escape on the canvas ends the tool while it measures; otherwise the key goes on (the keys, the viewer's ladder). */
export const ToolKeys: StructBehavior<BehaviorParams<'measurement.behavior.tool-keys'>> = {
  id: 'measurement.behavior.tool-keys',
  label: 'Escape ends measuring',
  params: {},
  triggers: [{ key: 'canvas' }],
  register(ctx) {
    ctx.key('canvas', (k) => {
      if (k.key !== 'escape' || !ctx.models.measureTool.value) return undefined;
      void ctx.run('measurement.cancel');
      return 'measurement.cancel';
    });
    return { update() {}, unregister() {} };
  },
};

const Atoms = ['', 'an atom', 'two atoms', 'three atoms', 'four atoms'];

/**
 * The measure tool as a tool (`tool.set { tool: 'measure', args: { kind } }`, plugin › Tools › Tool mode): turned on,
 * it starts the kind (distance by default); each canvas click at `config.interaction.granularity.measure` is a pick,
 * the first after a measurement is made starting the next of the same kind; it ends by cancelling the picks made.
 */
export const MeasureToolMode: StructTool<{ kind?: MeasureKind }> = {
  id: 'measure',
  title: 'Measure',
  granularity: 'measure',
  // its kinds on the chip (v5's: distance, angle, dihedral, label); another kind starts again
  modes: {
    arg: 'kind',
    options: [
      ['distance', 'Distance'],
      ['angle', 'Angle'],
      ['dihedral', 'Dihedral'],
      ['label', 'Label'],
    ],
  },
  hint: ({ kind = 'distance' }) =>
    byAtoms(kind)
      ? `Click ${Atoms[MeasureNeeds[kind]]} for ${kind === 'angle' ? 'an' : 'a'} ${kind}`
      : `Click what to measure for a ${kind}`,
  // the picks so far, on the active tool's chip
  status: (_args, models) =>
    derive(models.measureTool, (t) => (t?.picks.length ? `${t.picks.length} of ${t.needs} picked` : undefined)),
  start: ({ kind = 'distance' }) => ({ command: 'measurement.start', args: { kind } }),
  pick: (target, { kind = 'distance' }, models) =>
    models.measureTool.value
      ? { command: 'measurement.pick', args: { target } }
      : { command: 'measurement.start', args: { kind, from: target } },
  // another kind: its start drops the picks, and the tool is never off between the two (its chip keeps the focus)
  end: (_args, models, again) => (!again && models.measureTool.value ? { command: 'measurement.cancel' } : undefined),
};
