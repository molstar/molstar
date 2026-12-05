/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { testFeature } from '../../_test/fixture.js';
import type { StructFeature } from '../../spec.js';
import type { StructCommand } from '../types.js';
import type { StructPluginInternals } from '../../plugin.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import { testStructPlugin } from '../../testing.js';
import { checkConformance } from '../conformance.js';

// Every command of the default composition, and the test feature's: each lane's commands enter at its merge.
let plugin: StructPluginInternals;
beforeAll(async () => {
  plugin = (await testStructPlugin({
    features: [...DefaultStructPluginSpec().features, testFeature(), queuesFeature()],
    replace: true,
  })) as StructPluginInternals;
});
afterAll(() => plugin.dispose());

const skip = {
  'test.slow': 'waits for its signal',
  'probe.undeclared': 'the queues test',
  'probe.mutates': 'the queues test',
};

/** View commands that queue a commit (`test.bump`): declared or not, and one that also changes the document itself. */
function queuesFeature(): StructFeature {
  const own = { value: 0, revision: 0 };
  return {
    id: 'probe',
    title: 'Queues',
    depends: ['test'],
    init(ctx) {
      return ctx.checkpoint.add({
        id: 'probe',
        revision: () => own.revision,
        checkpoint: () => own.value,
        restore: (v) => {
          own.value = v as number;
          own.revision++;
        },
      });
    },
    commands(ctx) {
      const view = (id: string, queues: boolean, mutate: boolean): StructCommand => ({
        id,
        title: id,
        category: 'Test',
        effect: 'view',
        ...(queues ? { queues } : {}),
        params: () => ({ by: PD.Numeric(1) }),
        async run() {
          await ctx.commands.run('test.bump', { by: 1 });
          if (mutate) {
            own.value++;
            own.revision++;
          }
          return { changed: true };
        },
      });
      return [
        view('probe.declared', true, false),
        view('probe.undeclared', false, false),
        view('probe.mutates', true, true),
      ];
    },
  };
}

describe('the conformance suite', () => {
  it('every command of the registry conforms: params, when, results, the effect against what changed, undo', async () => {
    const findings = await checkConformance(plugin, {
      cases: { 'test.add': { label: 'c' }, 'test.bump': { by: 2 }, 'history.go': { step: 1 } },
      skip: { ...skip, 'test.sneaky': 'its misdeclared effect is the next test' },
    });
    expect(findings).toEqual([]);
  });

  it('finds a misdeclared effect: a `view` run that changed the document', async () => {
    const findings = await checkConformance(plugin, {
      cases: { 'test.sneaky': { label: 'sneaked' } },
      skip: Object.fromEntries(
        plugin.commands.commands.value.filter((c) => c.id !== 'test.sneaky').map((c) => [c.id, 'not this one']),
      ),
    });
    expect(findings).toEqual([
      { command: 'test.sneaky', check: 'resultsAndEffect', message: 'a view run changed the document' },
    ]);
  });
  it('a view run may add a step only when it declares `queues`; its queued steps undone must restore the document', async () => {
    const only = ['probe.declared', 'probe.undeclared', 'probe.mutates'];
    const findings = await checkConformance(plugin, {
      skip: Object.fromEntries(
        plugin.commands.commands.value.filter((c) => !only.includes(c.id)).map((c) => [c.id, 'not this one']),
      ),
    });
    expect(findings).toEqual([
      {
        command: 'probe.undeclared',
        check: 'resultsAndEffect',
        message: 'a view run added a step it did not declare (`queues`)',
      },
      {
        command: 'probe.mutates',
        check: 'resultsAndEffect',
        message: 'a view run changed the document outside the steps it queued',
      },
    ]);
  });
});
