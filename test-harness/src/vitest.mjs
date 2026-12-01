/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Config parts of the opt-in tiers (_spec §4, §7), for a package's own Vitest config to spread: sources through `molstar-src`, the
// heap tier (`*.heap.ts`, one fork at a time, a young generation large enough that a measured run sees no
// collection) and the quick allocation tier (`*.quick.ts`, a 1 MB young generation and early tier-up so a step settles
// in a few thousand calls, read against `<dir>/_test/perf-baseline.json`). Plain JavaScript: configs load it natively.
// Types in `vitest.d.mts`.

import { existsSync, readFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { defaultClientConditions, defaultServerConditions } from 'vite';
import { PerfReporter } from './perf-reporter.mjs';

/** The heap tier's Node flags. */
export const GUARD_FLAGS = ['--expose-gc', '--min-semi-space-size=64', '--max-semi-space-size=64'];

/** Tests that need a browser's DOM or canvas: never in a Node tier. */
export const BROWSER_DIRS = ['_test/**/canvas/**', '_test/**/dom/**', '_test/**/react/**'];

/** Workspace packages resolved to their sources. */
export const SOURCES = {
  resolve: { conditions: ['molstar-src', ...defaultClientConditions] },
  ssr: { resolve: { conditions: ['molstar-src', ...defaultServerConditions] } },
};

/** The quick tier's Node flags (`PERF_FLAGS`, space-separated, replaces them). */
const QuickFlags = [
  '--expose-gc',
  '--max-semi-space-size=1',
  '--single-threaded',
  '--invocation-count-for-turbofan=300',
  '--minimum-invocations-after-ic-update=50',
];

/** A fresh list a config, so one config editing its own leaves the others' alone. */
const nodeOnly = () => [...BROWSER_DIRS, '**/node_modules/**'];

/** The heap tier: `_test/**\/*.heap.ts`, files one after another, each fork under `GUARD_FLAGS`. */
export const heapTests = () => ({
  ...SOURCES,
  test: {
    include: ['_test/**/*.heap.ts'],
    exclude: nodeOnly(),
    passWithNoTests: true,
    pool: 'forks',
    fileParallelism: false,
    execArgv: GUARD_FLAGS,
  },
});

/**
 * The quick allocation tier of the package whose sources are in `dir`: its baseline, `--update` (`-u`,
 * `PERF_UPDATE=1`) to write it, `PERF_THRESHOLD` (4 bytes a step) to loosen it.
 */
export const perfTests = (dir) => {
  const baselinePath = join(dir, '_test', 'perf-baseline.json');
  const argv = process.argv;
  const update = process.env.PERF_UPDATE === '1' || argv.includes('--update') || argv.includes('-u');
  const threshold = Number(process.env.PERF_THRESHOLD ?? 4);
  const flags = process.env.PERF_FLAGS;
  return {
    ...SOURCES,
    test: {
      include: ['_test/**/*.quick.ts'],
      exclude: nodeOnly(),
      passWithNoTests: true,
      pool: 'forks',
      execArgv: flags ? flags.split(' ') : QuickFlags,
      testTimeout: 120_000,
      hookTimeout: 120_000,
      // a module cache of its own, so two runs side by side do not share one
      fsModuleCachePath: join(tmpdir(), `seq-perf-vitest-${process.pid}`),
      reporters: ['default', new PerfReporter(baselinePath, update, threshold)],
      provide: {
        perfBaseline: existsSync(baselinePath) ? JSON.parse(readFileSync(baselinePath, 'utf8')) : {},
        perfUpdate: update,
        perfThreshold: threshold,
      },
    },
  };
};
