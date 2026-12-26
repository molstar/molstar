/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The look's defaults (plugin › Themes › Look): the values every representation follows unless it has its own
// (hydrogens, quality, ignore light, material, solid surface, interior, animation, clip, interactions). They are the
// engine's component options, so the engine's presets read them too; a changed default reaches the representations on
// the old one and keeps the rest (an override is read from the representation's params, never stored apart).

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PluginContext } from '@molstar/engine/context';
import { InteractivityManager } from '@molstar/engine/state/manager/interactivity';
import { StructureComponentManager } from '@molstar/engine/state/manager/structure/component';
import { checkArgs } from '@molstar/ui/commands/validate';
import { paramFields } from '@molstar/ui/forms/param-fields';
import type { CheckpointLevel } from '../../commands/checkpoint.js';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import { Changed, cellOf, optional, sameValue, Unchanged, updateCellParams } from '../../models/scene-edit.js';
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
    /** A representation's own values of the look's keys (`models.looks.overrides`) go: it follows the look again. */
    'representation.follow-look': Cmd<{ ref: Ref }>;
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

interface SavedOptions {
  readonly options: Options;
  readonly own: Options;
  /** The level picks are made at: a session's to say, as the options are. */
  readonly interactivity: Readonly<InteractivityManager.Props>;
}

const Levels = new WeakMap<PluginContext, LookLevel>();
/** The look's level, where the composition has the look. */
export const lookLevelOf = (engine: PluginContext): LookLevel | undefined => Levels.get(engine);

/**
 * The look as a checkpoint level: the engine's options are not in its tree, so an undo restores them here. `own`: the
 * options as the person (or the host) set them, without what a session or a step of one put there.
 */
export class LookLevel implements CheckpointLevel {
  readonly id = 'look';
  #revision = 0;
  #last: Options;
  #own: Options;
  readonly #options: State<Options>;
  /** The look's options as they are now. */
  readonly options: ReadonlyState<Options>;
  readonly #dispose: () => void;

  constructor(private readonly engine: PluginContext) {
    this.#last = this.#own = manager(engine).state.options;
    this.#options = new State(this.#own);
    this.options = this.#options.asReadonly;
    Levels.set(engine, this);
    const sub = manager(engine).events.optionsUpdated.subscribe((by) => {
      this.#revision++;
      const { options } = manager(engine).state;
      if (by !== 'snapshot') {
        const set = Object.entries(options).filter(
          ([k, v]) => k !== 'clipObjects' && !sameValue(v, this.#last[k as keyof Options]),
        );
        const { variant, objects } = options.clipObjects;
        const last = this.#last.clipObjects;
        this.sets(Object.fromEntries(set), {
          ...(variant !== last.variant ? { variant } : {}),
          ...(!sameValue(objects, last.objects) ? { objects } : {}),
        });
      }
      this.#last = options;
      this.#options.set(options);
    });
    const props = engine.managers.interactivity.events.propsUpdated.subscribe(() => this.#revision++);
    this.#dispose = () => {
      sub.unsubscribe();
      props.unsubscribe();
    };
  }

  /** What the person set, also where a session has it already: it is theirs once that is cleared. */
  sets(values: Partial<Options>, clip: Partial<Options['clipObjects']> = {}) {
    const own = { ...this.#own, ...values };
    this.#own = { ...own, clipObjects: { ...own.clipObjects, ...clip } };
  }

  revision() {
    return this.#revision;
  }
  checkpoint(): SavedOptions {
    const { interactivity } = this.engine.managers;
    return { options: manager(this.engine).state.options, own: this.#own, interactivity: interactivity.props };
  }
  restore(saved: unknown) {
    const { options, own, interactivity } = saved as SavedOptions;
    this.#own = own;
    this.engine.managers.interactivity.setProps(interactivity);
    if (!sameValue(options, manager(this.engine).state.options)) manager(this.engine)._setSnapshotState(options);
  }
  /** `session.clear`: what a session put there goes with it, the person's own stays. */
  reset() {
    this.restore({
      options: this.#own,
      own: this.#own,
      interactivity: PD.getDefaultValues(InteractivityManager.Params),
    });
  }
  dispose() {
    this.#dispose();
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

/** What a representation's own params wiggle by (v5's animation: a wiggle, a tumble). */
const movesBy = (animation: { wiggleAmplitude?: number; tumbleAmplitude?: number } | undefined) =>
  (animation?.wiggleAmplitude ?? 0) > 0 || (animation?.tumbleAmplitude ?? 0) > 0;

/**
 * What wiggles now, read from what is drawn, whoever made it so (the look, a representation's own value, a layer, the
 * engine's controls, a session): the representations that move by their own params, those that do not (`still`), and the
 * engine's wiggle layers.
 */
export function wigglesOf(engine: PluginContext): {
  readonly representations: Ref[];
  readonly still: Ref[];
  readonly layers: Ref[];
} {
  const still: Ref[] = [];
  const representations: Ref[] = [];
  const layers: Ref[] = [];
  for (const { transform } of engine.state.data.cells.values()) {
    const { id } = transform.transformer;
    if (id === 'ms-plugin.structure-representation-3d') {
      const p = transform.params as { type?: { params?: { animation?: object } } } | undefined;
      (movesBy(p?.type?.params?.animation) ? representations : still).push(transform.ref);
    } else if (WiggleLayerIds.has(id)) {
      const p = transform.params as { layers?: readonly { value: number }[] } | undefined;
      if (p?.layers?.some((l) => l.value > 0)) layers.push(transform.ref);
    }
  }
  return { representations, still, layers };
}

const WiggleLayerIds: ReadonlySet<string> = new Set([
  'ms-plugin.wiggle-structure-representation-3d-from-bundle',
  'ms-plugin.wiggle-structure-representation-3d-from-script',
]);

/** The look's names as the engine's option keys. */
export const LookOptionNames: Readonly<Record<LookKey, string>> = Names;

export function lookCommands(engine: PluginContext, initial: Options): StructCommand[] {
  const apply = async (values: Partial<Options>, what: string, reset?: readonly LookKey[], owned = false) => {
    lookLevelOf(engine)?.sets(values);
    const next = { ...manager(engine).state.options, ...values };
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
      return apply(toOptions(args.values), keys.join(', ') || 'nothing new', args.reset, owned);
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

  const follow: StructCommand<{ ref: Ref }> = {
    id: 'representation.follow-look',
    needs: ['loaded-structure'],
    title: 'Follow the scene’s look',
    category: 'Representation',
    effect: 'commit',
    params: () => ({ ref: PD.Text('') }),
    async run(args) {
      const own = lookOverrides(engine, args.ref);
      if (!own.length) return Unchanged('It follows the scene’s look already');
      const params = cellOf(engine, args.ref).transform.params as { type: { name: string; params: object } };
      const type = { name: params.type.name, params: { ...params.type.params } };
      for (const k of own)
        StructureComponentManager.applyReprOption(
          type.name,
          type.params as never,
          Names[k] as never,
          manager(engine).state.options,
        );
      await updateCellParams(engine, args.ref, { ...params, type });
      return Changed('Reset to the scene’s look');
    },
  };

  return [set, reset, get, follow];
}
