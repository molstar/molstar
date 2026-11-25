/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A feature for the behaviors' tests: a probe model with a state, and commands that set it and note who ran them
// (their origin and depth), so a test sees what a behavior's trigger made it run.

import { State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StructBehavior, StructBehaviorContext } from '../behaviors/types.js';
import type { RunScope, StructCommand } from '../commands/types.js';
import type { StructFeature } from '../spec.js';

export interface Probe {
  readonly value: State<number>;
  /** Each `probe.note` run: its tag, origin and depth. */
  readonly notes: { tag: string; origin: string; depth: number }[];
}

export function probeFeature(
  behaviors: readonly StructBehavior<any>[] = [],
  id = 'probe',
): StructFeature & {
  probe: Probe;
} {
  const probe: Probe = { value: new State(0), notes: [] };
  const set: StructCommand<{ value: number }> = {
    id: `${id}.set`,
    title: 'Set the probe',
    category: 'Test',
    effect: 'view',
    safe: true,
    params: () => ({ value: PD.Numeric(0) }),
    async run({ value }) {
      probe.value.set(value);
      return { changed: true };
    },
  };
  const note: StructCommand<{ tag: string }> = {
    id: `${id}.note`,
    title: 'Note who ran it',
    category: 'Test',
    effect: 'view',
    safe: true,
    params: () => ({ tag: PD.Text('') }),
    async run({ tag }, _ctx, _signal, options) {
      const scope = options.scope as RunScope | undefined;
      probe.notes.push({
        tag,
        origin: options.origin ?? 'person',
        depth: typeof scope?.depth === 'number' ? scope.depth : 0,
      });
      return { changed: true };
    },
  };
  return {
    id,
    title: 'Probe',
    probe,
    models: () => ({ [id]: probe }),
    commands: () => [set, note],
    behaviors,
  };
}

/** A behavior from a few lines: `on` wires its triggers through the context it gets. */
export function behavior<P extends object = Record<never, never>>(
  id: string,
  triggers: StructBehavior<P>['triggers'],
  on: (ctx: StructBehaviorContext, params: P) => void,
  more: Partial<StructBehavior<P>> = {},
): StructBehavior<P> {
  return {
    id,
    label: id,
    params: {} as StructBehavior<P>['params'],
    triggers,
    register(ctx, params) {
      on(ctx, params);
      return { update: () => {}, unregister: () => {} };
    },
    ...more,
  };
}
