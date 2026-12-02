/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A stand-in extension for the extension host's tests (never a real one): a model, commands, a behavior, a format
// with its engine reader, a session kind with a v5 translator, an engine hook; its lazy stub; and a log of what it
// did and what was undone, so a test sees all or nothing.

import { State } from '@molstar/core/reactive';
import { StateTransformer } from '@molstar/core/state';
import { PluginStateObject as SO } from '@molstar/plugin/state/objects';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { PluginConfig } from '@molstar/plugin/config';
import type { DataFormatProvider } from '@molstar/plugin/state/formats/provider';
import type { StructBehavior } from '../../behaviors/types.js';
import type { StructCommand } from '../../commands/types.js';
import type { StructFormat } from '../../load/types.js';
import type { LazyStructExtension, StructExtension } from '../../spec.js';

/** What the stand-in did, in order: `hook`, `models`, `init`, `register`, and each undo as `-<what>`. */
export interface StandLog {
  readonly events: string[];
  /** The texts its reader parsed. */
  readonly parsed: string[];
}

/** An engine config item it sets through its hook (restored when it goes). */
export const StandConfigItem = PluginConfig.General.DisableAntialiasing;

/** Its engine transformer: the session kind `<id>:marker` (one per id, made once: transformers are process-wide). */
const Markers = new Map<string, StateTransformer>();
export function standMarker(id = 'stand'): StateTransformer {
  let t = Markers.get(id);
  if (!t) {
    t = StateTransformer.create<SO.Root, SO.Data.String, { note: string }>(id, {
      name: 'marker',
      // `state.applicable` lists every process-wide transformer by its display name
      display: { name: 'Marker' },
      from: [SO.Root],
      to: [SO.Data.String],
      params: () => ({ note: PD.Text('') }),
      apply: ({ params }) => new SO.Data.String(params.note, { label: 'Marker' }),
    });
    Markers.set(id, t);
  }
  return t;
}

export const StandFormat: StructFormat = {
  id: 'stand',
  label: 'Stand-in',
  category: 'other',
  extensions: ['stand'],
  binary: false,
};

export interface StandOptions {
  readonly id?: string;
  /** Throws in `init` (after the engine, models and commands are done). */
  readonly failInit?: boolean;
  /** A command its stub does not declare. */
  readonly extraCommand?: boolean;
  /** With a reader of its format, registered through `engine.registry`. */
  readonly reader?: boolean;
}

export function standIn(log: StandLog, options: StandOptions = {}): StructExtension & { value: State<number> } {
  const id = options.id ?? 'stand';
  const value = new State(0);
  const set: StructCommand<{ value: number }, { value: number }> = {
    id: `${id}.set`,
    title: 'Set the stand-in',
    category: 'Stand-in',
    effect: 'view',
    safe: true,
    params: () => ({ value: PD.Numeric(0) }),
    async run(args) {
      value.set(args.value);
      return { changed: true, data: { value: args.value } };
    },
  };
  const info: StructCommand = {
    id: `${id}.info`,
    title: 'About the stand-in',
    category: 'Stand-in',
    effect: 'output',
    async run() {
      return { data: { value: value.value } };
    },
  };
  const extra: StructCommand = { ...info, id: `${id}.extra`, title: 'Undeclared' };
  const echo: StructBehavior<{ times: number }> = {
    id: `${id}.behavior.echo`,
    label: 'Echo',
    params: { times: PD.Numeric(1) },
    triggers: [],
    register() {
      log.events.push('register');
      return {
        update: () => {},
        unregister: () => {
          log.events.push('-register');
        },
      };
    },
  };
  const reader: DataFormatProvider = {
    name: 'stand',
    label: 'Stand-in',
    description: 'A stand-in format',
    category: 'Miscellaneous',
    stringExtensions: ['stand'],
    async parse(_plugin, data) {
      const d = data.cell?.obj?.data as string | Uint8Array | undefined;
      log.parsed.push(d instanceof Uint8Array ? new TextDecoder().decode(d) : String(d ?? ''));
      return {};
    },
  };
  return {
    id,
    title: 'Stand-in',
    value,
    ...(options.reader ? { engine: { registry: [{ formats: [reader] }] }, formats: [StandFormat] } : {}),
    engineHook({ engine, registrar, models }) {
      log.events.push(`hook:${engine ? 'engine' : 'none'}:${models.history ? 'models' : 'none'}`);
      registrar.config(StandConfigItem, true);
      registrar.add(() => {
        log.events.push('-registrar');
      });
      return () => {
        log.events.push('-hook');
      };
    },
    models() {
      log.events.push('models');
      return { value };
    },
    commands: () => [set, info, ...(options.extraCommand ? [extra] : [])],
    behaviors: [echo],
    session: {
      transformers: [standMarker(id)],
      kinds: [{ kind: `${id}:marker` }],
      translate: [
        {
          v5: `${id}-v5.marker`,
          to: (cell, ctx) => ctx.node(`${id}:marker`, { note: String(cell.params.note ?? '') }),
        },
      ],
    },
    async init() {
      log.events.push('init');
      if (options.failInit) throw new Error('init failed on purpose');
      return () => {
        log.events.push('-init');
      };
    },
  };
}

/** The stand-in's stub: its commands, behavior, format and session kinds declared; `load` given by the test. */
export function standStub(load: () => Promise<StructExtension>, id = 'stand', reader = false): LazyStructExtension {
  return {
    id,
    title: 'Stand-in',
    stub: {
      commands: [
        // its params' shape and its effect declared: a menu pick opens its form, its first run is the loaded one's
        {
          id: `${id}.set`,
          title: 'Set the stand-in',
          category: 'Stand-in',
          params: () => ({ value: PD.Numeric(0) }),
          effect: 'view',
        },
        { id: `${id}.info`, title: 'About the stand-in', category: 'Stand-in' },
      ],
      behaviors: [{ id: `${id}.behavior.echo`, label: 'Echo' }],
      ...(reader ? { formats: [StandFormat] } : {}),
      session: { kinds: [`${id}:marker`], v5: [`${id}-v5.marker`] },
    },
    load,
  };
}

export function standLog(): StandLog {
  return { events: [], parsed: [] };
}
