/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A run's progress costs nothing per update (plugin › Reporting › Tasks): the task's progress is written in place and
// its publish coalesced to one per microtask. The plugin's part only: what the runner calls with each `onProgress`
// (`@molstar/ui`'s run record is ui's). By hand, never in CI: `pnpm -C packages/struct/plugin test:perf`.

import { measureBytesPerStep, QUIET } from '@molstar/test-harness/alloc';
import { quickCase } from '@molstar/test-harness/quick';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import type { StructPluginInternals } from '../../plugin.js';
import { testStructPlugin } from '../../testing.js';

let plugin: StructPluginInternals;
const run = 1_000_000;
const p = { current: 0, max: 1000, label: 'tile' };
beforeAll(async () => {
  plugin = (await testStructPlugin()) as StructPluginInternals;
  plugin.tasks.begin({ run, command: 'test.long', scope: { origin: 'host' } }, 'Long', undefined, true, 'test.long');
});
afterAll(async () => {
  plugin.tasks.end(run);
  await plugin.dispose();
});

describe('a task’s progress', () => {
  it('an update on one task allocates nothing (its publish waits for the microtask)', () => {
    const r = measureBytesPerStep((i) => {
      p.current = i % 1000;
      plugin.tasks.progress(run, p);
    });
    expect(r.bytesPerStep).toBeLessThan(QUIET);
  });

  it('an update with its publish: the keyed state told, the list’s version raised (the list made only when read)', ({
    task,
  }) => {
    quickCase(task, 'struct-plugin task progress, published', (i) => {
      p.current = i % 1000;
      plugin.tasks.progress(run, p);
      plugin.tasks.publish();
    });
  });
});
