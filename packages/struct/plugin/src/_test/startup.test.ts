/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @module-tag medium

import { execFileSync } from 'node:child_process';
import { mkdtempSync, rmSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { isBounded, itWithin } from '@molstar/test-harness/timing';
import { build } from 'esbuild';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';

// Startup and heap (plugin › Performance): the bare engine and the plugin, each a cold process (its bundle's module
// evaluation and the creation resolved, Node, no canvas), taken in turn so a burst meets both. The budgets: the plugin
// at most 1.5× the bare engine's process and 400 ms (bounded in the heavy lane, `itWithin`); its heap after startup at
// most the bare engine's and 15 MB (heavy).

const Budget = { ratio: 1.5, processMs: 400, heapMB: 15 };

interface Start {
  readonly processMs: number;
  readonly createMs: number;
  readonly heapMB: number;
}

let dir: string;
const bundles: Record<'bare' | 'plugin', string> = { bare: '', plugin: '' };

beforeAll(async () => {
  dir = mkdtempSync(join(tmpdir(), 'struct-startup-'));
  for (const name of ['bare', 'plugin'] as const) {
    const outfile = join(dir, `${name}.mjs`);
    await build({
      entryPoints: [fileURLToPath(new URL(`./startup/${name}.ts`, import.meta.url))],
      outfile,
      bundle: true,
      minify: true,
      format: 'esm',
      platform: 'node',
      conditions: ['molstar-src'],
      define: { 'process.env.NODE_ENV': '"production"' },
      external: ['gl', 'webgpu'],
      logLevel: 'error',
    });
    bundles[name] = outfile;
  }
}, 120_000);
afterAll(() => rmSync(dir, { recursive: true, force: true }));

function start(name: 'bare' | 'plugin'): Start {
  const out = execFileSync(process.execPath, ['--expose-gc', bundles[name]], { encoding: 'utf8' });
  return JSON.parse(out.trim().split('\n').pop() as string) as Start;
}

/** The best of `rounds` cold starts of each, taken in turn. */
function best(rounds: number) {
  const bare: Start[] = [];
  const plugin: Start[] = [];
  for (let i = 0; i < rounds; i++) {
    bare.push(start('bare'));
    plugin.push(start('plugin'));
  }
  const min = (list: Start[], k: keyof Start) => Math.min(...list.map((s) => s[k]));
  return {
    bare: { processMs: min(bare, 'processMs'), createMs: min(bare, 'createMs'), heapMB: min(bare, 'heapMB') },
    plugin: { processMs: min(plugin, 'processMs'), createMs: min(plugin, 'createMs'), heapMB: min(plugin, 'heapMB') },
  };
}

describe('startup', { tags: ['medium'] }, () => {
  itWithin(
    'the plugin’s cold process is at most 1.5× the bare engine’s and 400 ms',
    (within) => {
      const bounded = isBounded(within);
      const { bare, plugin } = best(bounded ? 5 : 1);
      console.log(
        `startup: bare ${bare.processMs.toFixed(1)} ms (create ${bare.createMs.toFixed(1)}), plugin ${plugin.processMs.toFixed(1)} ms (create ${plugin.createMs.toFixed(1)}), ratio ${(plugin.processMs / bare.processMs).toFixed(2)}`,
      );
      expect(plugin.processMs).toBeGreaterThan(0);
      if (!bounded) return;
      expect(plugin.processMs).toBeLessThanOrEqual(Budget.ratio * bare.processMs);
      expect(plugin.processMs).toBeLessThanOrEqual(Budget.processMs);
    },
    120_000,
    { tries: 1 },
  );

  it('heap after startup: at most the bare engine’s and 15 MB', { tags: ['heavy'], timeout: 120_000 }, () => {
    const { bare, plugin } = best(3);
    console.log(`heap: bare ${bare.heapMB.toFixed(1)} MB, plugin ${plugin.heapMB.toFixed(1)} MB`);
    expect(plugin.heapMB).toBeLessThanOrEqual(bare.heapMB + Budget.heapMB);
  });
});
