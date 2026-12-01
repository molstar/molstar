/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Vec3 } from '@molstar/core/math/linear-algebra';
import type { StateObjectSelector } from '@molstar/core/state';
import { Task } from '@molstar/core/task';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { BondOrders } from '@molstar/bond-orders-extension';
import { CCDFormat } from '@molstar/model/formats/structure/mmcif';
import { ComponentBond } from '@molstar/model/formats/structure/property/bonds/chem_comp';
import { IndexPairBonds } from '@molstar/model/formats/structure/property/bonds/index-pair';
import type { Model } from '@molstar/model/model/structure/model';
import type { Canvas3D } from '@molstar/graphics/canvas3d/canvas3d';
import type { PluginContext } from '@molstar/plugin/context';
import type { PluginRegistryEntry } from '@molstar/plugin/spec';
import { ParseCif } from '@molstar/plugin/state/formats/cif';
import { TrajectoryFromMmCif } from '@molstar/plugin/state/formats/trajectory/mmcif';
import type { PluginStateObject as SO } from '@molstar/plugin/state/objects';
import {
  CustomModelProperties,
  CustomStructureProperties,
  ModelFromTrajectory,
  StructureFromModel,
} from '@molstar/plugin/state/transforms/structure/hierarchy';
import {
  CommonPresetParams,
  component,
  repr,
  type StructCommand,
  type StructExtension,
  type StructPreset,
} from '@molstar/struct-plugin';
import { CommonPresetParts } from '@molstar/struct-plugin/features/look/presets';
import { NaiveDistanceBondProvider, NaiveOrdersBondProvider, RandomBondProvider } from './providers.js';
import { ParseCifForPerception } from './removals.js';

// The example's Struct* extension (struct-plugin's _spec, Extensions): what the page needs of the engine, as commands a
// host runs by id. The bond providers (the example's own, the bond-orders extension's perception) are registry entries
// of its engine part; a side's load (the file parsed, through the removals or not, a model of it with the bonds asked)
// and the removals updated in place are its commands, so each is a run with its undo; the cameras of two plugins are
// kept together through the engine hook.

/** The example's own bond providers, registered as any registry entry is. */
export const NaiveBonds: PluginRegistryEntry = {
  structure: { bondProviders: [NaiveDistanceBondProvider, NaiveOrdersBondProvider, RandomBondProvider] },
};

/** Every atom as ball and stick, the polymers' included: to see every bond (v5's ball-and-stick preset). */
export const BallAndStickPreset: StructPreset<typeof CommonPresetParams> = {
  id: 'ball-and-stick',
  kind: 'representation',
  title: 'Ball and stick',
  group: 'Basic',
  icon: 'ball-and-stick',
  description: 'Everything as ball and stick, the polymers included: every bond shown.',
  params: () => CommonPresetParams,
  build: (_, v) => ({
    nodes: [
      component('all', 'All', [
        repr('ball-and-stick', {
          color: CommonPresetParts.theme(v),
          colorParams: CommonPresetParts.carbon(v),
          typeParams: CommonPresetParts.typeParams(v),
        }),
      ]),
    ],
  }),
};

/** A bond provider and its params (missing ones get defaults). */
export interface Bonds {
  provider: string;
  params: Record<string, unknown>;
}

export interface Removals {
  removeHydrogens: boolean;
  removeCharges: boolean;
}

/** `bond-providers.load`'s args: the file's bytes, a CCD file's coordinates, the removals (none: as served). */
export interface LoadArgs {
  data: Uint8Array<ArrayBuffer> | string;
  label: string;
  kind: 'pdb' | 'ccd';
  coords: CCDFormat.CoordinateType;
  removals?: Removals;
  bonds?: Bonds;
}

/** What a load made: the parse (its removals updated in place), the trajectory, the model shown, the structure. */
export interface Loaded {
  parse: string;
  trajectory: string;
  modelIndex: number;
  structure: string;
}

/**
 * An entry's first model; a CCD file's models are its ideal coordinates then its model ones, each when present
 * (`trajectoryFromCCD`).
 */
async function modelIndexOf(trajectory: StateObjectSelector<SO.Molecule.Trajectory>, args: LoadArgs) {
  const t = trajectory.cell?.obj?.data;
  if (!t || args.kind === 'pdb') return 0;
  for (let i = 0; i < t.frameCount; i++) {
    const model: Model = await Task.resolveInContext(t.getFrameAtIndex(i));
    if (CCDFormat.CoordinateType.get(model) === args.coords) return i;
  }
  throw new Error(`${args.label} has no ${args.coords} coordinates.`);
}

function commands(engineOf: () => PluginContext): StructCommand[] {
  const load: StructCommand<LoadArgs, Loaded> = {
    id: 'bond-providers.load',
    title: 'Load for the bond providers',
    category: 'Structure',
    effect: 'commit',
    reshapesScene: true,
    params: () => ({
      data: PD.Value<Uint8Array<ArrayBuffer> | string>(''),
      label: PD.Text(''),
      kind: PD.Select('pdb', PD.arrayToOptions(['pdb', 'ccd'] as const)),
      coords: PD.Select('ideal', PD.arrayToOptions(['ideal', 'model'] as const)),
      removals: PD.Value<Removals | undefined>(undefined),
      bonds: PD.Value<Bonds | undefined>(undefined),
    }),
    async run(args) {
      const engine = engineOf();
      const state = engine.state.data;
      const raw = await engine.builders.data.rawData(
        { data: args.data, label: args.label },
        { state: { isGhost: true } },
      );
      // the file as served, or through the removals (on the parsed block, never on the file)
      const parse = await state
        .build()
        .to(raw)
        .apply(args.removals ? ParseCifForPerception : ParseCif, args.removals ?? {}, { state: { isGhost: true } })
        .commit({ revertOnError: true });
      const trajectory = await state.build().to(parse).apply(TrajectoryFromMmCif).commit({ revertOnError: true });
      const modelIndex = await modelIndexOf(trajectory, args);
      // v5's hierarchy, as a load makes it (the model, its properties node, the structure, its properties node)
      const b = state.build();
      const structure = b
        .to(trajectory.ref)
        .apply(ModelFromTrajectory, { modelIndex })
        .apply(CustomModelProperties)
        .apply(StructureFromModel, {
          type: {
            name: 'model',
            params: args.bonds ? { bonds: { name: args.bonds.provider, params: args.bonds.params } } : {},
          },
        });
      structure.apply(CustomStructureProperties);
      await b.commit({ revertOnError: true });
      return {
        changed: true,
        message: `Loaded ${args.label}`,
        data: { parse: parse.ref, trajectory: trajectory.ref, modelIndex, structure: structure.ref },
      };
    },
  };

  const setRemovals: StructCommand<{ parse: string; removals: Removals }> = {
    id: 'bond-providers.set-removals',
    title: 'Set the removals',
    category: 'Structure',
    effect: 'commit',
    params: () => ({
      parse: PD.Text(''),
      removals: PD.Value<Removals>({ removeHydrogens: false, removeCharges: true }),
    }),
    async run(args) {
      const engine = engineOf();
      await engine.state.data.build().to(args.parse).update(args.removals).commit({ revertOnError: true });
      return { changed: true, message: 'Parsed again with the removals' };
    },
  };

  /**
   * Whether the model states its bond orders, so that `auto` keeps them (the benchmark's plan §7): a component bond
   * table (`chem_comp_bond`) or an index-pair one (`perceive.ts`'s test).
   */
  const statesOrders: StructCommand<{ trajectory: string; modelIndex: number }, boolean> = {
    id: 'bond-providers.states-orders',
    title: 'Whether the model states its bond orders',
    category: 'Structure',
    effect: 'read',
    params: () => ({ trajectory: PD.Text(''), modelIndex: PD.Numeric(0) }),
    async run(args) {
      const t = engineOf().state.data.cells.get(args.trajectory)?.obj?.data as
        | SO.Molecule.Trajectory['data']
        | undefined;
      if (!t) return { changed: false, data: false };
      const model: Model = await Task.resolveInContext(t.getFrameAtIndex(args.modelIndex));
      const stated = !!(ComponentBond.Provider.get(model) || IndexPairBonds.Provider.get(model));
      return { changed: false, data: stated };
    },
  };

  return [load, setRemovals, statesOrders] as StructCommand[];
}

/**
 * Cameras kept together (`linkCameras`): each plugin's extension joins it in its engine hook and leaves with it.
 * Whichever camera moves, the others cut to its view; a view set on a camera is not heard back from it.
 */
export interface CameraLink {
  join(engine: PluginContext): () => void;
}

export function linkCameras(): CameraLink {
  const engines = new Set<PluginContext>();
  // the view each camera was last set to: its frame showing it again is not a move of its own (no echo)
  const lastSet = new Map<PluginContext, { position: Vec3; target: Vec3 }>();
  const near = (a: Vec3, b: Vec3, eps: number) => Vec3.distance(a, b) <= eps;
  const follow = (source: PluginContext, canvas: Canvas3D) => {
    const s = canvas.camera.state;
    const last = lastSet.get(source);
    const eps = 1e-6 * Math.max(1, Vec3.distance(s.position, s.target));
    if (last && near(last.position, s.position, eps) && near(last.target, s.target, eps)) return;
    for (const other of engines) {
      const to = other.canvas3d;
      if (other === source || !to) continue;
      const view = { position: Vec3.clone(s.position), target: Vec3.clone(s.target), up: Vec3.clone(s.up) };
      to.camera.setState({ mode: s.mode, fov: s.fov, radius: s.radius, ...view }, 0);
      to.camera.transition.complete();
      // what the camera took (it clamps the radius to its scene's), not what it was given
      lastSet.set(other, {
        position: Vec3.clone(to.camera.state.position),
        target: Vec3.clone(to.camera.state.target),
      });
      to.requestDraw();
    }
  };
  return {
    join(engine) {
      engines.add(engine);
      // the canvas this engine has now (one attached later, again after a detach): its camera's moves followed
      let moves: { unsubscribe(): void } | undefined;
      const attached = engine.behaviors.canvas3d.attached.subscribe((canvas) => {
        moves?.unsubscribe();
        moves = canvas?.camera.changed.subscribe(() => follow(engine, canvas));
      });
      return () => {
        attached.unsubscribe();
        moves?.unsubscribe();
        engines.delete(engine);
        lastSet.delete(engine);
      };
    },
  };
}

/**
 * The example's extension, one per plugin: the example's providers and the bond-orders extension's entry
 * (`BondOrders`: bond-order perception) beside the default registry's (`DefaultBonds`: 'none' and 'per-unit'), the
 * ball-and-stick preset, and the loads; its engine hook joins `cameras` when given (undone with it).
 */
export function bondProviders(cameras?: CameraLink): StructExtension {
  let engine: PluginContext | undefined;
  const engineOf = () => {
    if (!engine) throw new Error('The bond providers example is not loaded.');
    return engine;
  };
  return {
    id: 'bond-providers',
    title: 'Bond providers (example)',
    engine: { registry: [NaiveBonds, BondOrders] },
    presets: [BallAndStickPreset as StructPreset],
    commands: () => commands(engineOf),
    engineHook(ctx) {
      engine = ctx.engine;
      const leave = cameras?.join(ctx.engine);
      return () => {
        leave?.();
        engine = undefined;
      };
    },
  };
}
