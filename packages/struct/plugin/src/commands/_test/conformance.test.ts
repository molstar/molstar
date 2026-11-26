/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { testFeature } from '../../_test/fixture.js';
import type { StructPluginInternals } from '../../plugin.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import { testStructPlugin } from '../../testing.js';
import { checkConformance } from '../conformance.js';

// Every command of the default composition, and the test feature's: each lane's commands enter at its merge.
let plugin: StructPluginInternals;
beforeAll(async () => {
  plugin = (await testStructPlugin({
    features: [...DefaultStructPluginSpec().features, testFeature()],
    replace: true,
  })) as StructPluginInternals;
});
afterAll(() => plugin.dispose());

const skip = { 'test.slow': 'waits for its signal' };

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
});
