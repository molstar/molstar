/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { createStructPlugin, type StructPlugin } from '@molstar/struct-plugin';
import { manualClock, recordingAssets } from '@molstar/struct-plugin/testing';
import { storyPluginSpec } from './compose.js';

// For tests: a story's document, and its plugin over a web of the test's own (any address not served is gone), no canvas.

/** Where a step reads its structure unless it says. */
export const Here = 'https://files.example.org/1cbs.bcif';
export const Gone = 'https://files.example.org/gone.bcif';

const node = (kind: string, params: object, children: object[] = []) => ({ kind, params, children });
const scene = (url: string) => ({
  kind: 'root',
  children: [
    node('download', { url }, [
      node('parse', { format: 'bcif' }, [
        node('structure', { type: 'model' }, [
          node('component', { selector: 'ligand' }, [node('representation', { type: 'ball_and_stick' })]),
        ]),
      ]),
    ]),
  ],
});

export interface TestStep {
  readonly key?: string;
  readonly title?: string;
  readonly description?: string;
  /** The file its scene reads; default the one there is. */
  readonly url?: string;
}

/** A story's document. */
export const story = (title: string | undefined, steps: readonly TestStep[]) =>
  JSON.stringify({
    kind: 'multiple',
    metadata: { version: '1', timestamp: '2026-01-01T00:00:00Z', ...(title ? { title } : {}) },
    snapshots: steps.map(({ url = Here, ...metadata }) => ({
      root: scene(url),
      metadata: { linger_duration_ms: 1000, ...metadata },
    })),
  });

/** A web that answers what is put `at` an address; `answers`: each read waits for it. */
export function testWeb(at: Record<string, string | Uint8Array>, answers?: () => Promise<void>) {
  const served = { ...at };
  return { served, assets: recordingAssets((url) => served[url], answers) };
}

/** A story's plugin that reads that web. */
export const testStoryPlugin = (assets: ReturnType<typeof testWeb>['assets']): Promise<StructPlugin> =>
  createStructPlugin(storyPluginSpec(), { assets, clock: manualClock() });
