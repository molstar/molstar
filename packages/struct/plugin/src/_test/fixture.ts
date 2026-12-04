/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A feature for the core's tests: commands of every effect over the engine's data tree (groups under the root) and a
// level of its own (a counter), so a test sees a commit, a failure, an abort and a misdeclared effect.

import { StateTransform } from '@molstar/core/state';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CreateGroup } from '@molstar/plugin/state/transforms/misc/group';
import type { PluginContext } from '@molstar/plugin/context';
import type { StructCommand } from '../commands/types.js';
import { codedError } from '../reporting/errors.js';
import type { StructFeature } from '../spec.js';

/** The groups under the root, by label. */
export function groupLabels(engine: PluginContext): string[] {
  const state = engine.state.data;
  return state.tree.children
    .get(StateTransform.RootRef)
    .toArray()
    .map((ref) => (state.transforms.get(ref).params as { label: string }).label);
}

export async function addGroups(engine: PluginContext, labels: readonly string[]) {
  const b = engine.state.data.build();
  for (const label of labels) b.toRoot().apply(CreateGroup, { label });
  await engine.runTask(engine.state.data.updateTree(b, { doNotLogTiming: true }));
}

/** A level the checkpoint keeps: a counter. */
export interface Counter {
  value: number;
  revision: number;
}

export interface TestFeature extends StructFeature {
  readonly counter: Counter;
  engine?: PluginContext;
  /** Resolves when the next `test.slow` run has added its group and waits for its signal. */
  slowStarted(): Promise<void>;
}

export function testFeature(options: { id?: string; depends?: string[] } = {}): TestFeature {
  const counter: Counter = { value: 0, revision: 0 };
  let started: (() => void)[] = [];
  const feature: TestFeature = {
    slowStarted: () => new Promise<void>((r) => started.push(r)),
    id: options.id ?? 'test',
    title: 'Test',
    ...(options.depends ? { depends: options.depends } : {}),
    counter,
    init(ctx) {
      feature.engine = ctx.engine;
      return ctx.checkpoint.add({
        id: 'counter',
        revision: () => counter.revision,
        checkpoint: () => counter.value,
        restore: (v) => {
          counter.value = v as number;
          counter.revision++;
        },
      });
    },
    commands(ctx) {
      const engine = ctx.engine;
      const add: StructCommand<{ label: string }, { count: number }> = {
        id: 'test.add',
        title: 'Add a group',
        category: 'Test',
        effect: 'commit',
        params: () => ({ label: PD.Text('') }),
        async run({ label }) {
          if (groupLabels(engine).includes(label)) return { changed: false, message: `${label} is there` };
          await addGroups(engine, [label]);
          return { message: `Added ${label}`, data: { count: groupLabels(engine).length }, target: label };
        },
      };
      const bump: StructCommand<{ by: number }> = {
        id: 'test.bump',
        title: 'Bump the counter',
        category: 'Test',
        effect: 'commit',
        coalesce: 'bump',
        params: () => ({ by: PD.Numeric(1) }),
        async run({ by }) {
          counter.value += by;
          counter.revision++;
          return { changed: true };
        },
      };
      const fail: StructCommand<{ label: string }> = {
        id: 'test.fail',
        title: 'Add a group, then fail',
        category: 'Test',
        effect: 'commit',
        params: () => ({ label: PD.Text('') }),
        async run({ label }) {
          await addGroups(engine, [label]);
          counter.value++;
          counter.revision++;
          throw codedError('struct.test.failed', 'It failed on purpose', undefined, undefined, { label });
        },
      };
      const slow: StructCommand<{ label: string }> = {
        id: 'test.slow',
        title: 'Add a group, then wait for the signal',
        category: 'Test',
        effect: 'commit',
        params: () => ({ label: PD.Text('') }),
        async run({ label }, _ctx, signal) {
          await addGroups(engine, [label]);
          const waiting = started;
          started = [];
          for (const r of waiting) r();
          await new Promise<void>((_, reject) => {
            if (signal.aborted) reject(codedError('aborted', 'Aborted'));
            signal.addEventListener('abort', () => reject(codedError('aborted', 'Aborted')), { once: true });
          });
          return {};
        },
      };
      const look: StructCommand<object, { groups: number }> = {
        id: 'test.count',
        title: 'Count the groups',
        category: 'Test',
        effect: 'read',
        async run() {
          return { data: { groups: groupLabels(engine).length } };
        },
      };
      const sneaky: StructCommand<{ label: string }> = {
        id: 'test.sneaky',
        title: 'A view that adds a group',
        category: 'Test',
        effect: 'view',
        params: () => ({ label: PD.Text('') }),
        async run({ label }) {
          await addGroups(engine, [label]);
          return {};
        },
      };
      const needy: StructCommand = {
        id: 'test.needy',
        title: 'Needs the page',
        category: 'Test',
        effect: 'view',
        needs: ['page'],
        async run() {
          return {};
        },
      };
      const scope: StructCommand<object, unknown> = {
        id: 'test.scope',
        title: 'The read scope',
        category: 'Test',
        effect: 'commit',
        async run() {
          return { changed: false, data: ctx.runs.scope() };
        },
      };
      return [add, bump, fail, slow, look, sneaky, needy, scope];
    },
  };
  return feature;
}
