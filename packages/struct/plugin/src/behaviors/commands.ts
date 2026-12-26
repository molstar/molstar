/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `behavior.*` commands and `plugin.behaviors` over them (plugin › Behaviors › Commands): each a `view` run, never
// undone, recorded; `behavior.register` takes a host's code, never `safe`. A run of origin `person` changes the
// person's layer (kept in `settings` under `behaviors.<id>`), any other the host's (held for the run).

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { CommandRefusal } from '@molstar/ui/commands/types';
import { runOrigin } from '../commands/run-scope.js';
import type { Cmd, NoArgs } from '../commands/table.js';
import type { StructCommand, StructResult, StructRunOptions } from '../commands/types.js';
import type { SettingsArea } from '../features/settings/settings-model.js';
import { optional } from '../models/scene-edit.js';
import { codeMessage } from '../reporting/codes.js';
import { codedError } from '../reporting/errors.js';
import { type BehaviorRegistry, paramsProblem, sourceOf } from './registry.js';
import type { BehaviorId, BehaviorInfo, StructBehavior, StructBehaviors } from './types.js';

declare module '../commands/table.js' {
  interface StructCommandTable {
    'behavior.list': Cmd<NoArgs, readonly BehaviorInfo[]>;
    /** A behavior's params' definitions (`PD`): what a Settings form draws, generic over every behavior. */
    'behavior.params': Cmd<{ id: string }, PD.Params>;
    /** A host's behavior (code): never from a link or a session; its log line names the id. */
    'behavior.register': Cmd<{ behavior: StructBehavior<any>; params?: object }>;
    'behavior.update': Cmd<{ id: string; params: object }>;
    'behavior.set-enabled': Cmd<{ id: string; on: boolean }>;
    'behavior.unregister': Cmd<{ id: string }>;
    /** The person's kept layer forgotten; no `id`: every behavior. */
    'behavior.reset': Cmd<{ id?: string }>;
  }
}

const plain = (v: unknown): v is Record<string, unknown> => !!v && typeof v === 'object' && !Array.isArray(v);

/** `behaviors` in the Settings: the person's layer of each behavior, kept in `settings` (checked again at register). */
export const BehaviorsArea: SettingsArea = {
  id: 'behaviors',
  title: 'Behaviors',
  check(values) {
    for (const [id, v] of Object.entries(values))
      if (v !== undefined && !plain(v))
        return {
          field: `behaviors.${id}`,
          message: `"behaviors.${id}" takes { enabled, params }.`,
          allowed: ['an object'],
        };
    return undefined;
  },
};

// who asked as the runner reads it (plugin › Commands › Runner): a run given a scope only is its scope's origin
const layerOf = (options: StructRunOptions) => (runOrigin(options) === 'person' ? 'person' : 'host');
const sourceOfRun = (options: StructRunOptions) => sourceOf(options.scope ?? { origin: runOrigin(options) });

export function behaviorCommands(registry: BehaviorRegistry): StructCommand<any, any>[] {
  const id = () => PD.Text('');
  const unknown = (args: { id?: string }): CommandRefusal | undefined => {
    if (args.id === undefined || registry.has(args.id)) return undefined;
    return {
      message: codeMessage('struct.behavior.unknown', { id: args.id }),
      code: 'struct.behavior.unknown',
      field: 'id',
    };
  };
  const invalid = (behavior: StructBehavior<any>, params: unknown): CommandRefusal | undefined => {
    const p = paramsProblem(behavior, params);
    if (!p) return undefined;
    const code = 'struct.behavior.invalid';
    return {
      message: codeMessage(code, { id: behavior.id, problem: p.message }),
      code,
      field: p.field,
      data: { allowed: p.allowed },
    };
  };
  const view = { category: 'Behaviors', effect: 'view' } as const;

  const list: StructCommand<NoArgs, readonly BehaviorInfo[]> = {
    ...view,
    id: 'behavior.list',
    title: 'List behaviors',
    effect: 'read',
    record: false,
    async run() {
      return { data: registry.list(), changed: false };
    },
  };

  const register: StructCommand<{ behavior: StructBehavior<any>; params?: object }> = {
    ...view,
    id: 'behavior.register',
    title: 'Register a behavior',
    params: () => ({ behavior: PD.Value<StructBehavior<any> | undefined>(undefined), params: optional(PD.Value({})) }),
    check: (args) => {
      const b = args.behavior as StructBehavior<any> | undefined;
      if (!b || typeof b.register !== 'function' || typeof b.id !== 'string')
        return { message: '"behavior" takes a behavior.', code: 'struct.behavior.invalid', field: 'behavior' };
      // params from the engine are a built-in's (plugin › Behaviors › Composed)
      if (typeof b.params === 'function')
        return {
          message: 'A host’s behavior has its params as values.',
          code: 'struct.behavior.invalid',
          field: 'behavior',
        };
      if (registry.has(b.id)) {
        const code = 'struct.behavior.duplicate-id';
        const owner = registry.list().find((i) => i.id === b.id)?.owner ?? '';
        return { message: codeMessage(code, { id: b.id, owner }), code, field: 'behavior' };
      }
      return args.params === undefined ? undefined : invalid(b, args.params);
    },
    async run(args, _ctx, _signal, options) {
      registry.add(args.behavior, 'host', args.params ? { params: args.params as object } : {}, sourceOfRun(options));
      return { changed: true, message: `Registered ${args.behavior.id}` };
    },
  };

  const update: StructCommand<{ id: string; params: object }> = {
    ...view,
    id: 'behavior.update',
    title: 'Change a behavior',
    params: () => ({ id: id(), params: PD.Value({}) }),
    // params from the engine are checked once read (in the run)
    check: (args) => {
      const b = registry.get(args.id as string);
      return unknown(args) ?? (b && typeof b.params !== 'function' ? invalid(b, args.params) : undefined);
    },
    async run(args, _ctx, _signal, options) {
      const refusal = invalid(await registry.resolve(args.id), args.params);
      if (refusal)
        throw codedError('struct.behavior.invalid', refusal.message, undefined, undefined, { field: refusal.field });
      const changed = registry.update(args.id, args.params, layerOf(options), sourceOfRun(options));
      return { changed, message: changed ? `Changed ${args.id}` : 'Already so' };
    },
  };

  const setEnabled: StructCommand<{ id: string; on: boolean }> = {
    ...view,
    id: 'behavior.set-enabled',
    title: 'Switch a behavior',
    params: () => ({ id: id(), on: PD.Boolean(true) }),
    check: unknown,
    async run(args, _ctx, _signal, options) {
      const changed = registry.setEnabled(args.id, args.on, layerOf(options), sourceOfRun(options));
      return { changed, message: changed ? `${args.id} ${args.on ? 'on' : 'off'}` : 'Already so' };
    },
  };

  const unregister: StructCommand<{ id: string }> = {
    ...view,
    id: 'behavior.unregister',
    title: 'Unregister a behavior',
    params: () => ({ id: id() }),
    check: unknown,
    async run(args) {
      registry.remove(args.id);
      return { changed: true, message: `Unregistered ${args.id}` };
    },
  };

  const reset: StructCommand<{ id?: string }> = {
    ...view,
    id: 'behavior.reset',
    title: 'Reset behaviors',
    params: () => ({ id: optional(id()) }),
    check: unknown,
    async run(args, _ctx, _signal, options) {
      registry.reset(args.id, sourceOfRun(options));
      return { changed: true, message: args.id ? `Reset ${args.id}` : 'Reset every behavior' };
    },
  };

  const params: StructCommand<{ id: string }, PD.Params> = {
    ...view,
    id: 'behavior.params',
    title: 'Behavior params',
    effect: 'read',
    record: false,
    params: () => ({ id: id() }),
    check: (args) => unknown(args),
    async run(args) {
      // read from the engine at the first ask (plugin › Behaviors › Composed)
      return { data: (await registry.resolve(args.id)).params as PD.Params, changed: false };
    },
  };

  return [list, params, register, update, setEnabled, unregister, reset];
}

type Run = (id: string, args: object, options: StructRunOptions) => Promise<StructResult>;

/** `plugin.behaviors`: the commands, run as the host (its layer, held for the run). */
export function behaviorsApi(registry: BehaviorRegistry, run: Run): StructBehaviors {
  const host = { origin: 'host' } as const;
  return {
    list: () => registry.list(),
    explain: (id) => registry.explain(id),
    params: async (id) => (registry.has(id) ? ((await registry.resolve(id)).params as PD.Params) : undefined),
    register: (behavior, params) => run('behavior.register', { behavior, ...(params ? { params } : {}) }, host),
    update: (id, params) => run('behavior.update', { id, params }, host),
    unregister: (id) => run('behavior.unregister', { id }, host),
    enabled: (id: BehaviorId) => registry.enabled(id),
    setEnabled: (id, on) => run('behavior.set-enabled', { id, on }, host),
    reset: (id) => run('behavior.reset', id === undefined ? {} : { id }, host),
  };
}
