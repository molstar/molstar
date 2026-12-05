/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { setFlagsFromString } from 'node:v8';
import { runInNewContext } from 'node:vm';
import { CreateGroup } from '@molstar/plugin/state/transforms/misc/group';
import { isBounded, itWithin } from '@molstar/test-harness/timing';
import { describe, expect } from 'vitest';
import { type Checkpoint, CheckpointLevels, checkpointPort } from '../commands/checkpoint.js';
import type { StructPluginInternals } from '../plugin.js';
import { testStructPlugin } from '../testing.js';
import { testFeature } from './fixture.js';

// The checkpoint (plugin › Performance, plugin › History › Checkpoint): at 10,000 cells (groups, 100 × 100) one is
// taken in at most 50 ms, and the checkpoints a full history keeps (`config.history.limit`, each after a change)
// retain at most 20 MB; its restore is reported. The quick lane runs it at 1,000 cells, unbounded.

const Budget = { ms: 50, retainedMB: 20 };

function gcOf(): () => void {
  setFlagsFromString('--expose-gc');
  return runInNewContext('gc') as () => void;
}

async function generated(plugin: StructPluginInternals, groups: number, each: number) {
  const engine = plugin.host.engine;
  const b = engine.state.data.build();
  for (let i = 0; i < groups; i++) {
    const g = b.toRoot().apply(CreateGroup, { label: `group ${i}` });
    for (let j = 0; j < each - 1; j++) g.apply(CreateGroup, { label: `group ${i}.${j}`, description: 'x' });
  }
  await engine.runTask(engine.state.data.updateTree(b, { doNotLogTiming: true }));
}

describe('the checkpoint', () => {
  itWithin(
    'at 10,000 cells: taken in at most 50 ms, a full history’s checkpoints retain at most 20 MB',
    async (within) => {
      const bounded = isBounded(within);
      const plugin = (await testStructPlugin({ features: [testFeature()] })) as StructPluginInternals;
      try {
        const side = bounded ? 100 : 30;
        await generated(plugin, side, side);
        const engine = plugin.host.engine;
        expect(engine.state.data.cells.size).toBe(side * side + 1);
        const port = checkpointPort(engine, new CheckpointLevels());

        let ms = Number.POSITIVE_INFINITY;
        for (let i = 0; i < 5; i++) {
          const t0 = performance.now();
          port.checkpoint();
          ms = Math.min(ms, performance.now() - t0);
        }

        // A full history: each checkpoint taken after a change (one group's label), as commits leave them.
        const gc = bounded ? gcOf() : () => {};
        gc();
        gc();
        const before = process.memoryUsage().heapUsed;
        const kept: Checkpoint[] = [];
        const roots = engine.state.data.tree.children.get('-=root=-').toArray();
        for (let i = 0; i < plugin.config.history.limit; i++) {
          kept.push(port.checkpoint());
          const b = engine.state.data
            .build()
            .to(roots[i])
            .update({ label: `changed ${i}` });
          await engine.runTask(engine.state.data.updateTree(b, { doNotLogTiming: true }));
        }
        gc();
        gc();
        const retainedMB = (process.memoryUsage().heapUsed - before) / 2 ** 20;

        const t0 = performance.now();
        await port.restore(kept[0]);
        const restoreMs = performance.now() - t0;
        expect(engine.state.data.cells.size).toBe(side * side + 1);
        // Every group changed after the first checkpoint is back: its params and its object's label.
        for (let i = 0; i < plugin.config.history.limit; i++) {
          const cell = engine.state.data.cells.get(roots[i]);
          expect((cell?.transform.params as { label: string }).label).toBe(`group ${i}`);
          expect(cell?.obj?.label).toBe(`group ${i}`);
        }
        process.stdout.write(
          `checkpoint at ${side * side} cells: ${ms.toFixed(2)} ms, ${kept.length} kept retain ${retainedMB.toFixed(2)} MB, restore ${restoreMs.toFixed(1)} ms, estimate ${(port.size!(kept[0]) / 2 ** 20).toFixed(2)} MB each\n`,
        );
        if (!bounded) return;
        expect(ms).toBeLessThanOrEqual(Budget.ms);
        expect(retainedMB).toBeLessThanOrEqual(Budget.retainedMB);
      } finally {
        plugin.dispose();
      }
    },
    120_000,
  );
});
