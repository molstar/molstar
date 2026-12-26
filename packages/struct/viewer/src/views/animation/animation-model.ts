/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Animation's model (viewer › Animation), with no DOM: an animation of those this plugin plays, its params, Play and
// Stop. Every action a command run as the person's:
// the camera's spin and rock are the device's trackball (`settings.set { area: 'device', values: { animate } }`, no
// step), the frames `trajectory.set-options` then `trajectory.play`, the snapshots `snapshot.play`, a wiggle
// `representation.wiggle` (a step); Stop stops what plays.

import { derive, type FedState, type ReadonlyState, State, switchMap, toState } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { OwnAction } from '@molstar/ui/components/action/action';
import { Pending } from '@molstar/ui/components/button/pending';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import type { StructPlugin, StructResult } from '@molstar/struct-plugin';
import { DeviceParams } from '@molstar/struct-plugin/features/canvas/device';
import type { TrajectoryState } from '@molstar/struct-plugin/default';
import { playbackParams, playbackValues } from '../trajectory/frames.js';
import {
  type AnimationId,
  AnimationTitles,
  playingNow,
  type StateAnimationId,
  StateAnimations,
  stopPlaying,
} from './playing.js';
import { asPerson } from '../run-options.js';

export type { AnimationId } from './playing.js';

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

/** v5's wiggle: its mode and amplitude, and what of the scene moves (a structure or a component of one). */
function wiggleParams(plugin: StructPlugin): PD.Params {
  const { scene } = plugin.models;
  const parts = scene.roots.value
    .filter((n) => n.kind === 'structure')
    .flatMap((s) => [
      [`@${s.id}`, s.label] as [string, string],
      ...scene.children(s.id, 'components').value.map((c): [string, string] => [`@${c.id}`, `${s.label}: ${c.label}`]),
    ]);
  const { mode, scale } = plugin.commands.get('representation.wiggle')!.params!(
    undefined as never,
    {} as never,
  ) as unknown as {
    mode: PD.Select<string>;
    scale: PD.Base<number>;
  };
  return {
    // (Stop is its Clear)
    mode: { ...mode, options: mode.options.filter(([v]) => v !== 'clear') },
    scale: { ...scale, isOptional: false },
    target: PD.Select<string>('', [['', 'Everything'], ...parts], { label: 'Of' }),
  } as unknown as PD.Params;
}

export interface AnimationChoice {
  readonly id: AnimationId;
  readonly title: string;
  readonly form: ParamsFormModel<any>;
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
  /** The picked one's choice, as the scene's structures change too. */
  readonly shown: ReadonlyState<AnimationChoice>;
  /** What plays now, of the choices (the footer names the first); none. */
  readonly playing: ReadonlyState<AnimationId | undefined>;
  /** Every choice playing now: the camera's and the frames may play together (one started elsewhere). */
  readonly allPlaying: ReadonlyState<readonly AnimationId[]>;
  readonly #parts: FedState<object>;
  readonly #pending = new Pending<'play' | 'stop'>();
  /** Each its own work: a Play on its way holds no Stop back. */
  readonly starting: OwnAction = this.#pending.action('play', { label: 'Play', run: () => this.play() });
  readonly stopping: OwnAction = this.#pending.action('stop', { label: 'Stop', run: () => this.stop() });

  constructor(private readonly plugin: StructPlugin) {
    const choices: AnimationChoice[] = [
      { id: 'spin', title: AnimationTitles.spin, form: new ParamsFormModel(trackballParams('spin')) },
      { id: 'rock', title: AnimationTitles.rock, form: new ParamsFormModel(trackballParams('rock')) },
    ];
    const models = plugin.models as { trajectory?: ReadonlyState<TrajectoryState> };
    if (models.trajectory && plugin.commands.get('trajectory.play')) {
      const t = models.trajectory.value;
      choices.push({
        id: 'frames',
        title: AnimationTitles.frames,
        form: new ParamsFormModel(playbackParams(t, 'Seconds a pass'), playbackValues(t) as never),
      });
    }
    if ('snapshots' in plugin.models && plugin.commands.get('snapshot.play'))
      choices.push({
        id: 'snapshots',
        title: AnimationTitles.snapshots,
        form: new ParamsFormModel({ restart: PD.Boolean(false, { label: 'From the first' }) }),
      });
    if (plugin.commands.get('animation.play') && 'animation' in plugin.models)
      for (const id of StateAnimations)
        choices.push({ id, title: AnimationTitles[id], form: new ParamsFormModel(stateAnimationParams(plugin, id)) });
    if (plugin.commands.get('representation.wiggle'))
      choices.push({ id: 'wiggle', title: AnimationTitles.wiggle, form: new ParamsFormModel(wiggleParams(plugin)) });
    this.choices = choices;
    this.picked = new State<AnimationId>('spin');
    this.allPlaying = playingNow(plugin);
    // a structure's components too, which Wiggle's Of lists
    const { scene } = plugin.models;
    this.#parts = toState(
      scene.roots.pipe(
        switchMap((roots) =>
          derive(
            roots.map((n) => scene.children(n.id, 'components')),
            () => ({}),
          ),
        ),
      ),
      {},
    );
    this.shown = derive([this.picked, scene.current, this.#parts], (id) => this.choice(id));
    this.playing = derive(this.allPlaying, (all): AnimationId | undefined => all[0]);
  }

  /** Follows the scene no more. */
  dispose() {
    this.#parts.dispose();
  }

  /** The picked animation's choice. */
  choice(id: AnimationId = this.picked.value): AnimationChoice {
    const c = this.choices.find((x) => x.id === id) ?? this.choices[0];
    return c.id === 'unwind' || c.id === 'wiggle' ? this.#ofScene(c, c.id) : c;
  }

  readonly #ofNow = new Map<AnimationId, { readonly of: string; readonly choice: AnimationChoice }>();

  /** A form that lists parts of the scene: made again as they change, what was set in it kept. */
  #ofScene(c: AnimationChoice, id: 'unwind' | 'wiggle'): AnimationChoice {
    const params = id === 'unwind' ? stateAnimationParams(this.plugin, id) : wiggleParams(this.plugin);
    const key = id === 'unwind' ? 'structure' : 'target';
    const { options } = params[key] as PD.Select<string>;
    const of = JSON.stringify(options);
    const last = this.#ofNow.get(id);
    if (last?.of === of) return last.choice;
    const was = (last?.choice ?? c).form.values.value as Record<string, unknown>;
    const part = options.some(([v]) => v === was[key]) ? was[key] : '';
    const choice = { ...c, form: new ParamsFormModel(params, { ...was, [key]: part } as never) };
    this.#ofNow.set(id, { of, choice });
    return choice;
  }

  #run(id: string, args?: object) {
    return asPerson(this.plugin)(id, args);
  }

  /** The starts under way: a Stop ends each before its next command. */
  readonly #starts = new Set<{ stopped: boolean; done?: Promise<unknown> }>();

  /** Plays the picked animation with its params (what played before stops, but a wiggle); a Stop meanwhile wins. */
  play(): Promise<StructResult | undefined> {
    const c = this.choice();
    const values = c.form.values.value as Record<string, unknown>;
    const start: { stopped: boolean; done?: Promise<unknown> } = { stopped: false };
    const work = async (): Promise<StructResult | undefined> => {
      // a wiggle is the scene's, a step of its history: it plays beside the others, and only Stop ends it
      if (c.id !== 'wiggle')
        for (const now of this.allPlaying.value)
          if (now !== c.id && now !== 'wiggle') await stopPlaying(this.plugin, now);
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
        case 'wiggle': {
          const { target, mode, scale } = values;
          const { scene } = this.plugin.models;
          // Everything is every structure, hidden or not the current one too
          const structures = scene.roots.value.filter((n) => n.kind === 'structure').map((n) => n.id);
          return this.#run('representation.wiggle', {
            mode,
            scale,
            target: target || { structures, select: { all: true } },
          });
        }
        default:
          return this.#run('animation.play', stateArgs(c.id, values));
      }
    };
    const played = work().finally(() => this.#starts.delete(start));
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
    return (async () => {
      const now = await this.#stopAll();
      if (!starts.length) return now;
      // its failure is Play's to say
      await Promise.allSettled(starts.map((s) => s.done));
      const then = await this.#stopAll();
      return now && !now.ok ? now : (then ?? now);
    })();
  }

  async #stopAll(): Promise<StructResult | undefined> {
    let last: StructResult | undefined;
    for (const id of this.allPlaying.value) {
      const r = await stopPlaying(this.plugin, id);
      if (!r.ok) return r;
      last = r;
    }
    return last;
  }
}
