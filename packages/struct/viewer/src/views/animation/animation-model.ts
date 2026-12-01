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
import { ModeOptions } from '../trajectory/frames.js';

/** What Play plays: the camera's spin and rock, a structure's frames, the snapshots. */
export type AnimationId = 'spin' | 'rock' | 'frames' | 'snapshots';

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

export class AnimationModel {
  readonly choices: readonly AnimationChoice[];
  /** The animation Play plays (its params under it). */
  readonly picked: State<AnimationId>;
  /** What plays now, of the choices (the footer names the first); none. */
  readonly playing: ReadonlyState<AnimationId | undefined>;
  /** Every choice playing now: the camera's and the frames may play together (one started elsewhere). */
  readonly allPlaying: ReadonlyState<readonly AnimationId[]>;
  readonly wiggle = new ParamsFormModel(WiggleParams);
  /** A command in flight (Play, Stop, Apply, Clear): its buttons busy. */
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
        form: new ParamsFormModel(
          {
            mode: PD.Select(t.mode, ModeOptions, { label: 'Mode' }),
            secondsPerPass: PD.Numeric(
              t.secondsPerPass,
              { min: 0.1, max: 120, step: 0.1 },
              { label: 'Seconds a pass' },
            ),
          },
          { mode: t.mode, secondsPerPass: t.secondsPerPass } as never,
        ),
      });
    }
    if ('snapshots' in plugin.models && plugin.commands.get('snapshot.play'))
      choices.push({
        id: 'snapshots',
        title: 'Snapshots',
        form: new ParamsFormModel({ restart: PD.Boolean(false, { label: 'From the first' }) }),
      });
    this.choices = choices;
    this.picked = new State<AnimationId>('spin');
    const device = plugin.models.settings.device;
    const animate = derive(device, (d) => (d.animate as { name?: string } | undefined)?.name);
    const frames = models.trajectory ? derive(models.trajectory, (t) => t.playing !== undefined) : new State(false);
    const snaps = 'snapshots' in plugin.models ? plugin.models.snapshots.playing : new State(false);
    this.allPlaying = derive([animate, frames, snaps], (a, f, s) => {
      const all: AnimationId[] = [];
      if (a === 'spin' || a === 'rock') all.push(a);
      if (f) all.push('frames');
      if (s) all.push('snapshots');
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

  async #busy(work: () => Promise<StructResult | undefined>): Promise<StructResult | undefined> {
    this.busy.set(true);
    try {
      return await work();
    } finally {
      this.busy.set(false);
    }
  }

  /** Plays the picked animation with its params (what played before stops: one at a time). */
  play(): Promise<StructResult | undefined> {
    const c = this.choice();
    const values = c.form.values.value as Record<string, unknown>;
    return this.#busy(async () => {
      for (const now of this.allPlaying.value) if (now !== c.id) await this.#stop(now);
      switch (c.id) {
        case 'spin':
        case 'rock':
          return this.#run('settings.set', { area: 'device', values: { animate: { name: c.id, params: values } } });
        case 'frames': {
          const set = await this.#run('trajectory.set-options', values);
          return set.ok ? this.#run('trajectory.play', {}) : set;
        }
        case 'snapshots':
          return this.#run('snapshot.play', { restart: !!values.restart });
      }
    });
  }

  /** Stops everything that plays (the camera's and the frames alike); the first refusal, else the last result. */
  stop(): Promise<StructResult | undefined> {
    const all = this.allPlaying.value;
    if (!all.length) return Promise.resolve(undefined);
    return this.#busy(async () => {
      let last: StructResult | undefined;
      for (const id of all) {
        const r = await this.#stop(id);
        if (!r.ok) return r;
        last = r;
      }
      return last;
    });
  }

  #stop(id: AnimationId): Promise<StructResult> {
    if (id === 'spin' || id === 'rock')
      return this.#run('settings.set', { area: 'device', values: { animate: { name: 'off', params: {} } } });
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
