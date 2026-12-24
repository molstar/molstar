/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The look's defaults (plugin › Themes › Look): the values every representation follows unless it has its own
// (hydrogens, quality, ignore light, material, solid surface, interior, animation, clip, interactions). They are the
// engine's component options, so the engine's presets read them too; a changed default reaches the representations on
// the old one and keeps the rest (an override is read from the representation's params, never stored apart).

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PluginContext } from '@molstar/engine/context';
import { StructureComponentManager } from '@molstar/engine/state/manager/structure/component';
import { checkArgs } from '@molstar/ui/commands/validate';
import { paramFields } from '@molstar/ui/forms/param-fields';
import type { CheckpointLevel } from '../../commands/checkpoint.js';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import { Changed, cellOf, optional, sameValue, Unchanged } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import { codedError } from '../../reporting/errors.js';

type Options = StructureComponentManager.Options;
type OptionKey = StructureComponentManager.OptionKey;

/** The look's names and the engine's options they are. */
const Names = {
  hydrogens: 'hydrogens',
  quality: 'visualQuality',
  ignoreLight: 'ignoreLight',
  material: 'materialStyle',
  solidSurface: 'solidSurface',
  interior: 'interior',
  animation: 'animation',
  clip: 'clipObjects',
  interactions: 'interactions',
} as const satisfies Record<string, OptionKey>;
export type LookKey = keyof typeof Names;
export type LookValues = { [K in LookKey]: Options[(typeof Names)[K]] };

const O = StructureComponentManager.OptionsParams;
/** The look's params (drawn by the one form; Scene's Component options). */
export const LookParams = {
  hydrogens: O.hydrogens,
  quality: O.visualQuality,
  ignoreLight: O.ignoreLight,
  material: O.materialStyle,
  solidSurface: O.solidSurface,
  interior: O.interior,
  animation: O.animation,
  clip: O.clipObjects,
  interactions: O.interactions,
};

declare module '../../commands/table.js' {
  interface StructCommandTable {
    /** `reset`: the representations' own values of those keys go too (v5's quick styles). */
    'look.set': Cmd<{ values: Partial<LookValues>; reset?: readonly LookKey[] }>;
    'look.reset': Cmd<Record<never, never>>;
    'look.get': Cmd<Record<never, never>, LookValues>;
  }
}

function toLook(options: Options): LookValues {
  const out: Record<string, unknown> = {};
  for (const [k, o] of Object.entries(Names)) out[k] = options[o];
  return out as LookValues;
}

function toOptions(values: Partial<LookValues>): Partial<Options> {
  const out: Record<string, unknown> = {};
  for (const [k, v] of Object.entries(values)) out[Names[k as LookKey]] = v;
  return out as Partial<Options>;
}

const manager = (engine: PluginContext) => engine.managers.structure.component;

/** The look as a checkpoint level: the engine's options are not in its tree, so an undo restores them here. */
export class LookLevel implements CheckpointLevel {
  readonly id = 'look';
  #revision = 0;
  readonly #unsubscribe: () => void;

  constructor(private readonly engine: PluginContext) {
    const sub = manager(engine).events.optionsUpdated.subscribe(() => this.#revision++);
    this.#unsubscribe = () => sub.unsubscribe();
  }

  revision() {
    return this.#revision;
  }
  checkpoint() {
    return manager(this.engine).state.options;
  }
  restore(saved: unknown) {
    if (sameValue(saved, manager(this.engine).state.options)) return;
    manager(this.engine)._setSnapshotState(saved as Options);
  }
  dispose() {
    this.#unsubscribe();
  }
}

/** The look's keys a representation overrides (F-LOOK-2): its own value differs from the default. */
export function lookOverrides(engine: PluginContext, representation: Ref): readonly LookKey[] {
  // a node read as its cell goes (a component rebuilt): no cell, no overrides (a view's derive reads it then)
  if (!engine.state.data.cells.has(representation)) return [];
  const params = cellOf(engine, representation).transform.params as { type: { name: string; params: object } };
  const keys = StructureComponentManager.reprOptionOverrides(
    params.type.name,
    params.type.params as Record<string, unknown>,
    manager(engine).state.options,
  );
  return (Object.keys(Names) as LookKey[]).filter((k) => (keys as readonly string[]).includes(Names[k]));
}

/** The look's names as the engine's option keys. */
export const LookOptionNames: Readonly<Record<LookKey, string>> = Names;

export function lookCommands(engine: PluginContext, initial: Options): StructCommand[] {
  const apply = async (next: Options, what: string, reset?: readonly LookKey[], owned = false) => {
    if (!owned && sameValue(next, manager(engine).state.options)) return Unchanged(`The look already has ${what}`);
    await manager(engine).setOptions(next, reset ? { reset: reset.map((k) => Names[k]) as never } : undefined);
    return Changed(`Set the look's ${what}`);
  };

  const set: StructCommand<{ values: Partial<LookValues>; reset?: readonly LookKey[] }> = {
    id: 'look.set',
    title: 'Set the look',
    category: 'Look',
    effect: 'commit',
    // a slider's drag with a `gesture` is one step
    coalesce: 'look.set',
    params: () => ({ values: PD.Value<Partial<LookValues>>({}), reset: optional(PD.Value<readonly LookKey[]>([])) }),
    async run(args) {
      const problem = checkArgs(paramFields(LookParams), args.values ?? {});
      if (problem) {
        throw codedError('struct.look.bad-value', problem.message, undefined, undefined, {
          field: `values.${problem.field}`,
          allowed: problem.allowed,
        });
      }
      const keys = Object.keys(args.values);
      // a reset is asked for when a representation has its own value of a key (the caller knows: a quick style)
      const owned = !!args.reset?.length;
      const next = { ...manager(engine).state.options, ...toOptions(args.values) };
      return apply(next, keys.join(', ') || 'nothing new', args.reset, owned);
    },
  };

  const reset: StructCommand<object> = {
    id: 'look.reset',
    title: 'Reset the look',
    category: 'Look',
    effect: 'commit',
    params: () => ({}),
    run: () => apply(initial, 'its defaults'),
  };

  const get: StructCommand<object, LookValues> = {
    id: 'look.get',
    title: 'The look',
    category: 'Look',
    effect: 'read',
    safe: true,
    params: () => ({}),
    async run() {
      return { data: toLook(manager(engine).state.options), message: 'The look' };
    },
  };

  return [set, reset, get];
}
