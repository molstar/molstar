/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The animation runs (plugin › Canvas › Animation): v5's state animations played on the engine's animation manager, whose frames
// the clock port steps. Unwind assembly, Explode units and the interpolation are v5's own; Spin structure is v5's with
// the axis and the loop its transformer had (v5's animation fixed the axis to `[0, 0, 1]` and never ended).

import { StateSelection } from '@molstar/core/state';
import { PluginCommands } from '@molstar/plugin/commands';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { PluginStateAnimation } from '@molstar/plugin/state/animation/model';
import { SpinStructureParams } from '@molstar/plugin/state/animation/helpers';
import { AnimateAssemblyUnwind } from '@molstar/plugin/state/animation/built-in/assembly-unwind';
import { AnimateUnitsExplode } from '@molstar/plugin/state/animation/built-in/explode-units';
import { AnimateStateInterpolation } from '@molstar/plugin/state/animation/built-in/state-interpolation';
import { PluginStateObject } from '@molstar/plugin/state/objects';
import {
  ExplodeStructureRepresentation3D,
  SpinStructureRepresentation3D,
  UnwindStructureAssemblyRepresentation3D,
} from '@molstar/plugin/state/transforms/structure/animation';
import type { CommandRuns } from '../../commands/lazy.js';
import { Unchanged } from '../../models/scene-edit.js';
import { codedError } from '../../reporting/errors.js';
import type { StructFeatureContext } from '../../spec.js';
import { type AnimationName, AnimationNames, EngineAnimationNames, type PlayAnimationArgs } from './index.js';

const SpinTag = 'animate-structure-spin';

/**
 * v5's Spin structure with its transformer's axis and origin given (v5's animation set none) and a loop that can end:
 * one turn in `durationInMs`, the cells it makes under every representation taken away when it stops.
 */
export const SpinStructure = PluginStateAnimation.create({
  name: EngineAnimationNames.spin,
  display: { name: 'Spin Structure' },
  isExportable: true,
  params: () => ({
    durationInMs: PD.Numeric(3000, { min: 100, max: 30000, step: 100 }),
    playOnce: PD.Boolean(false),
    ...SpinStructureParams,
  }),
  initialState: () => ({ t: 0 }),
  getDuration: (p) => ({ kind: 'fixed', durationMs: p.durationInMs }),
  async setup(params, _, plugin) {
    const state = plugin.state.data;
    const reprs = state.select(StateSelection.Generators.ofType(PluginStateObject.Molecule.Structure.Representation3D));
    const update = state.build();
    let changed = false;
    for (const r of reprs) {
      if (state.select(StateSelection.Generators.ofTransformer(SpinStructureRepresentation3D, r.transform.ref)).length)
        continue;
      changed = true;
      update
        .to(r.transform.ref)
        .apply(SpinStructureRepresentation3D, { t: 0, axis: params.axis, origin: params.origin }, { tags: SpinTag });
    }
    if (!changed) return;
    return update.commit({ doNotUpdateCurrent: true });
  },
  teardown(_, __, plugin) {
    const state = plugin.state.data;
    const cells = state.select(
      StateSelection.Generators.ofType(PluginStateObject.Molecule.Structure.Representation3DState).withTag(SpinTag),
    );
    if (!cells.length) return;
    const update = state.build();
    for (const c of cells) update.delete(c.transform.ref);
    return update.commit();
  },
  async apply(animState, t, ctx) {
    const state = ctx.plugin.state.data;
    const spins = state.select(StateSelection.Generators.ofTransformer(SpinStructureRepresentation3D));
    if (!spins.length) return { kind: 'finished' };
    let time = animState.t + (t.current - t.lastApplied) / ctx.params.durationInMs;
    let finished = false;
    if (ctx.params.playOnce && time >= 1) {
      finished = true;
      time = 1;
    } else time %= 1;
    const update = state.build();
    // the cell's own axis and origin stay: only the time moves
    for (const s of spins) update.to(s).update({ ...s.params?.values, t: time });
    await PluginCommands.State.Update(ctx.plugin, { state, tree: update, options: { doNotLogTiming: true } });
    return finished ? { kind: 'finished' } : { kind: 'next', state: { t: time } };
  },
});

/** The engine's animation of a name, with the params the command's args make of its own. */
function engineAnimation(name: AnimationName, args: PlayAnimationArgs) {
  const durationInMs = args.durationMs ?? (name === 'interpolate' ? 2000 : 3000);
  const playOnce = args.loop === false;
  switch (name) {
    case 'unwind':
      return { anim: AnimateAssemblyUnwind, params: { durationInMs, playOnce, target: args.structure || 'all' } };
    case 'explode':
      return { anim: AnimateUnitsExplode, params: { durationInMs } };
    case 'interpolate':
      return { anim: AnimateStateInterpolation, params: { transtionDurationInMs: durationInMs } };
    case 'spin': {
      const axis = args.axis ?? [0, 0, 1];
      const principal = { a: 'dirA', b: 'dirB', c: 'dirC' } as const;
      return {
        anim: SpinStructure,
        params: {
          durationInMs,
          playOnce,
          axis:
            typeof axis === 'string'
              ? { name: 'structure' as const, params: { principalAxis: principal[axis] } }
              : { name: 'custom' as const, params: { vector: Vec3.create(axis[0], axis[1], axis[2]) } },
          origin: args.origin
            ? {
                name: 'custom' as const,
                params: { vector: Vec3.create(args.origin[0], args.origin[1], args.origin[2]) },
              }
            : { name: 'structure' as const, params: {} },
        },
      };
    }
  }
}

/** The transformer of the effect an animation would drive (Effects): such an effect and the animation exclude each other. */
const EffectOf: Partial<Record<AnimationName, unknown>> = {
  unwind: UnwindStructureAssemblyRepresentation3D,
  explode: ExplodeStructureRepresentation3D,
};

export function animationRuns(ctx: StructFeatureContext): CommandRuns {
  const manager = () => ctx.engine.managers.animation;
  return {
    'animation.play': async (args: PlayAnimationArgs) => {
      const { anim, params } = engineAnimation(args.animation, args);
      const state = ctx.engine.state.data;
      // nothing shown, nothing to animate (the interpolation moves the tree's own params: it needs no representation)
      if (
        args.animation !== 'interpolate' &&
        !state.selectQ((q) => q.ofType(PluginStateObject.Molecule.Structure.Representation3D)).length
      )
        throw codedError('struct.animation.cannot', 'Nothing shown to animate');
      // a set effect (Effects) is the document's cell: the animation drives cells of its own, never that one
      const effect = EffectOf[args.animation];
      if (effect) {
        const set = [...state.cells.values()].some(
          (c) => c.transform.transformer === effect && c.transform.tags?.includes(`effect:${args.animation}`),
        );
        if (set)
          throw codedError(
            'struct.animation.effect-set',
            `${anim.display.name} is set as an effect: take it off (structure.${args.animation} with t 0) to play it`,
          );
      }
      const can = anim.canApply?.(ctx.engine);
      if (can && !can.canApply) throw codedError('struct.animation.cannot', can.reason ?? 'Nothing for it to play on');
      // `play` stops what plays first (the engine's one animation), then starts: its cells made before it returns
      await manager().play(anim as never, params as never);
      return { changed: true, message: `Playing ${anim.display.name}` };
    },
    'animation.stop': async () => {
      const m = manager();
      const ours = m.isAnimating && AnimationNames.some((a) => EngineAnimationNames[a] === m.current?.anim.name);
      if (!ours) return Unchanged('No animation plays');
      await m.stop();
      return { changed: true, message: 'Animation stopped' };
    },
  };
}
