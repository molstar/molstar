/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Animation panel's model (viewer › Animation), with no DOM: Play (an animation of those this plugin plays, its
// params, Play and Stop) and Wiggle (mode, amplitude, Apply and Clear). Every action a command run as the person's:
// the camera's spin and rock are the device's trackball (`settings.set { area: 'device', values: { animate } }`, no
// step), the frames `trajectory.set-options` then `trajectory.play`, the snapshots `snapshot.play`; Stop stops what
// plays; the wiggle is `representation.wiggle` (one step).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import type { StructPlugin, StructResult } from '@molstar/struct-plugin';
import { DeviceParams } from '@molstar/struct-plugin/features/canvas/device';
import type { TrajectoryState } from '@molstar/struct-plugin/default';
import { playbackParams, playbackValues } from '../trajectory/frames.js';

/** What Play plays: the camera's spin and rock, a structure's frames, the snapshots. */
export type AnimationId =
  | 'spin'
  | 'rock'
  | 'frames'
  | 'snapshots'
  | 'unwind'
  | 'structure-spin'
  | 'explode'
  | 'interpolate';

/** The ids `animation.play` plays (the plugin's state animations, v5's). */
const StateAnimations = ['unwind', 'structure-spin', 'explode', 'interpolate'] as const;
type StateAnimationId = (typeof StateAnimations)[number];
const isStateAnimation = (id: AnimationId): id is StateAnimationId =>
  (StateAnimations as readonly string[]).includes(id);

/** v5's state animations' params: the duration, whether it loops, and each one's own (the structure, the axis). */
function stateAnimationParams(plugin: StructPlugin, id: StateAnimationId): PD.Params {
  const duration = (ms: number, label = 'Duration (ms)') =>
    PD.Numeric(ms, { min: 100, max: 30000, step: 100 }, { label });
  const loop = () => PD.Boolean(true, { label: 'Loop', description: 'Play again from the start; off plays once' });
  switch (id) {
    case 'unwind': {
      const scene = plugin.models.scene;
      const structures = scene.current.value.map((ref): [string, string] => [ref, scene.get(ref)?.label ?? ref]);
      return {
        durationMs: duration(3000),
        loop: loop(),
        structure: PD.Select<string>('', [['', 'All'], ...structures], { label: 'Structure' }),
      };
    }
    case 'structure-spin':
      return {
        durationMs: duration(3000),
        loop: loop(),
        axis: PD.Select<'custom' | 'a' | 'b' | 'c'>(
          'custom',
          [
            ['custom', 'Vector'],
            ['a', 'Principal axis A'],
            ['b', 'Principal axis B'],
            ['c', 'Principal axis C'],
          ],
          { label: 'Axis' },
        ),
        axisVector: PD.Vec3([0, 0, 1] as never, {}, { label: 'Axis vector', hideIf: (p) => p.axis !== 'custom' }),
        origin: PD.Select<'structure' | 'custom'>(
          'structure',
          [
            ['structure', 'Structure center'],
            ['custom', 'Point'],
          ],
          { label: 'Origin' },
        ),
        originVector: PD.Vec3([0, 0, 0] as never, {}, { label: 'Origin point', hideIf: (p) => p.origin !== 'custom' }),
      };
    case 'explode':
      return { durationMs: duration(3000) };
    case 'interpolate':
      return { durationMs: duration(2000, 'Duration of each step (ms)') };
  }
}

const Titles: Readonly<Record<StateAnimationId, string>> = {
  unwind: 'Unwind assembly',
  'structure-spin': 'Spin structure',
  explode: 'Explode units',
  interpolate: 'Interpolate snapshots',
};

/** A state animation's form as `animation.play`'s args. */
function stateArgs(id: StateAnimationId, v: Record<string, unknown>): object {
  const animation = { unwind: 'unwind', 'structure-spin': 'spin', explode: 'explode', interpolate: 'interpolate' }[id];
  const args: Record<string, unknown> = { animation, durationMs: v.durationMs };
  if ('loop' in v) args.loop = v.loop;
  if (id === 'unwind' && v.structure) args.structure = v.structure;
  if (id === 'structure-spin') {
    args.axis = v.axis === 'custom' ? [...(v.axisVector as number[])] : v.axis;
    if (v.origin === 'custom') args.origin = [...(v.originVector as number[])];
  }
  return args;
}

export interface AnimationChoice {
  readonly id: AnimationId;
  readonly title: string;
  readonly form: ParamsFormModel<any>;
}

/** The wiggle's modes (v5's Procedural Animation; Clear is its own action). */
export const WiggleParams = {
  mode: PD.Select<'dynamics' | 'uncertainty'>(
    'dynamics',
    [
      ['dynamics', 'Dynamics'],
      ['uncertainty', 'Uncertainty'],
    ],
    { label: 'Mode', description: 'Dynamics: the whole structure moves; Uncertainty: each atom by its B-factor' },
  ),
  amplitude: PD.Numeric(
    1,
    { min: 0, max: 1, step: 0.01 },
    {
      label: 'Amplitude',
      description: 'How far an uncertain atom moves (Uncertainty)',
      hideIf: (p) => p.mode !== 'uncertainty',
    },
  ),
};

interface PersonRun {
  run(id: string, args: object, options: { origin: 'person' }): Promise<StructResult>;
}

/** The trackball's own params of one of its animations (v5's: spin's speed and axis, rock's speed and angle). */
function trackballParams(name: 'spin' | 'rock'): PD.Params {
  const animate = (DeviceParams as unknown as { animate: PD.Mapped<PD.NamedParams> }).animate;
  const group = animate.map(name) as PD.Group<PD.Params>;
  return group.params;
}

/** The plugin's name of a state animation as the panel's id. */
function toId(name: string | undefined): AnimationId | undefined {
  return name === 'spin' ? 'structure-spin' : (name as StateAnimationId | undefined);
}

export class AnimationModel {
  readonly choices: readonly AnimationChoice[];
  /** The animation Play plays (its params under it). */
  readonly picked: State<AnimationId>;
  /** What plays now, of the choices (the footer names the first); none. */
  readonly playing: ReadonlyState<AnimationId | undefined>;
  /** Every choice playing now: the camera's and the frames may play together (one started elsewhere). */
  readonly allPlaying: ReadonlyState<readonly AnimationId[]>;
  readonly wiggle = new ParamsFormModel(WiggleParams);
  /** A command in flight (Play, Stop, Apply, Clear): Play and Apply wait for it; Stop and Clear never do. */
  readonly busy = new State(false);

  constructor(private readonly plugin: StructPlugin) {
    const choices: AnimationChoice[] = [
      { id: 'spin', title: 'Camera spin', form: new ParamsFormModel(trackballParams('spin')) },
      { id: 'rock', title: 'Camera rock', form: new ParamsFormModel(trackballParams('rock')) },
    ];
    const models = plugin.models as { trajectory?: ReadonlyState<TrajectoryState> };
    if (models.trajectory && plugin.commands.get('trajectory.play')) {
      const t = models.trajectory.value;
      choices.push({
        id: 'frames',
        title: 'Model frames',
        form: new ParamsFormModel(playbackParams(t, 'Seconds a pass'), playbackValues(t) as never),
      });
    }
    if ('snapshots' in plugin.models && plugin.commands.get('snapshot.play'))
      choices.push({
        id: 'snapshots',
        title: 'Snapshots',
        form: new ParamsFormModel({ restart: PD.Boolean(false, { label: 'From the first' }) }),
      });
    if (plugin.commands.get('animation.play') && 'animation' in plugin.models)
      for (const id of StateAnimations)
        choices.push({ id, title: Titles[id], form: new ParamsFormModel(stateAnimationParams(plugin, id)) });
    this.choices = choices;
    this.picked = new State<AnimationId>('spin');
    const device = plugin.models.settings.device;
    const animate = derive(device, (d) => (d.animate as { name?: string } | undefined)?.name);
    const frames = models.trajectory ? derive(models.trajectory, (t) => t.playing !== undefined) : new State(false);
    const snaps = 'snapshots' in plugin.models ? plugin.models.snapshots.playing : new State(false);
    const state = (plugin.models as { animation?: { playing: ReadonlyState<string | undefined> } }).animation?.playing;
    const stateId = state ? derive(state, toId) : new State<AnimationId | undefined>(undefined);
    this.allPlaying = derive([animate, frames, snaps, stateId], (a, f, s, st) => {
      const all: AnimationId[] = [];
      if (a === 'spin' || a === 'rock') all.push(a);
      if (f) all.push('frames');
      if (s) all.push('snapshots');
      if (st) all.push(st);
      return all as readonly AnimationId[];
    });
    this.playing = derive(this.allPlaying, (all): AnimationId | undefined => all[0]);
  }

  /** The picked animation's choice. */
  choice(id: AnimationId = this.picked.value): AnimationChoice {
    return this.choices.find((c) => c.id === id) ?? this.choices[0];
  }

  #run(id: string, args: object = {}) {
    return (this.plugin.commands as unknown as PersonRun).run(id, args, { origin: 'person' });
  }

  /** Commands in flight: Stop and Clear run beside Play and Apply. */
  #running = 0;

  async #busy(work: () => Promise<StructResult | undefined>): Promise<StructResult | undefined> {
    this.#running += 1;
    this.busy.set(true);
    try {
      return await work();
    } finally {
      this.#running -= 1;
      this.busy.set(this.#running > 0);
    }
  }

  /** The starts under way: a Stop ends each before its next command. */
  readonly #starts = new Set<{ stopped: boolean; done?: Promise<unknown> }>();

  /** Plays the picked animation with its params (what played before stops: one at a time); a Stop meanwhile wins. */
  play(): Promise<StructResult | undefined> {
    const c = this.choice();
    const values = c.form.values.value as Record<string, unknown>;
    const start: { stopped: boolean; done?: Promise<unknown> } = { stopped: false };
    const played = this.#busy(async () => {
      for (const now of this.allPlaying.value) if (now !== c.id) await this.#stop(now);
      if (start.stopped) return undefined;
      switch (c.id) {
        case 'spin':
        case 'rock':
          return this.#run('settings.set', { area: 'device', values: { animate: { name: c.id, params: values } } });
        case 'frames': {
          const set = await this.#run('trajectory.set-options', values);
          return set.ok && !start.stopped ? this.#run('trajectory.play', {}) : set;
        }
        case 'snapshots':
          return this.#run('snapshot.play', { restart: !!values.restart });
        default:
          return this.#run('animation.play', stateArgs(c.id, values));
      }
    }).finally(() => this.#starts.delete(start));
    start.done = played;
    this.#starts.add(start);
    return played;
  }

  /**
   * Stops everything that plays (the camera's and the frames alike) and what Play is starting: the start sends nothing
   * more, and what its command in flight started is stopped once it ends. The first refusal, else the last result.
   */
  stop(): Promise<StructResult | undefined> {
    const starts = [...this.#starts];
    if (!starts.length && !this.allPlaying.value.length) return Promise.resolve(undefined);
    for (const s of starts) s.stopped = true;
    return this.#busy(async () => {
      const now = await this.#stopAll();
      if (!starts.length) return now;
      // its failure is Play's to say
      await Promise.allSettled(starts.map((s) => s.done));
      const then = await this.#stopAll();
      return now && !now.ok ? now : (then ?? now);
    });
  }

  async #stopAll(): Promise<StructResult | undefined> {
    let last: StructResult | undefined;
    for (const id of this.allPlaying.value) {
      const r = await this.#stop(id);
      if (!r.ok) return r;
      last = r;
    }
    return last;
  }

  #stop(id: AnimationId): Promise<StructResult> {
    if (id === 'spin' || id === 'rock')
      return this.#run('settings.set', { area: 'device', values: { animate: { name: 'off', params: {} } } });
    if (isStateAnimation(id)) return this.#run('animation.stop');
    return this.#run(id === 'frames' ? 'trajectory.stop' : 'snapshot.stop');
  }

  /** The wiggle as its form says (`representation.wiggle`, one step). */
  applyWiggle(): Promise<StructResult | undefined> {
    const v = this.wiggle.values.value as { mode: 'dynamics' | 'uncertainty'; amplitude: number };
    return this.#busy(() =>
      this.#run('representation.wiggle', { mode: v.mode, ...(v.mode === 'uncertainty' ? { scale: v.amplitude } : {}) }),
    );
  }

  /** No wiggle (`representation.wiggle { mode: 'clear' }`). */
  clearWiggle(): Promise<StructResult | undefined> {
    return this.#busy(() => this.#run('representation.wiggle', { mode: 'clear' }));
  }
}
