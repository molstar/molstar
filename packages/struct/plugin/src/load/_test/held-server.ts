/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A plugin over a server whose answers wait until let go: what the tests of a load under way share.

import { readFileSync } from 'node:fs';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { until } from '@molstar/test-harness/wait';
import { vi } from 'vitest';
import type { StructPluginConfigPatch } from '../../config.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import type { StructPlugin } from '../../plugin.js';
import { testSecurityDefaults } from '../../security/policy.js';
import type { LazyStructExtension, StructFeature } from '../../spec.js';
import { ccp4Map, testStructPlugin } from '../../testing.js';

const Examples = new URL('../../../../../../data/examples/', import.meta.url);
export const file = (name: string) => new Uint8Array(readFileSync(new URL(name, Examples)));

/** A server whose answers wait until let go. */
export class Server {
  readonly asked: string[] = [];
  readonly aborted: string[] = [];
  readonly files = new Map<string, Uint8Array | string>([
    ['1cbs.cif', file('1cbs_updated.cif')],
    ['1crn.cif', file('1crn.cif')],
    ['1grm.cif', file('1grm_updated.cif')],
    ['map.ccp4', ccp4Map('map.ccp4').bytes],
    ['af', JSON.stringify([{ cifUrl: 'https://a.test/1crn.cif' }])],
    ['bad.cif', 'data_x\n_a 1\n'],
    [
      'scene.mvsj',
      JSON.stringify({
        metadata: { version: '1', timestamp: '' },
        root: {
          kind: 'root',
          children: [
            {
              kind: 'download',
              params: { url: 'https://a.test/1crn.cif' },
              children: [
                {
                  kind: 'parse',
                  params: { format: 'mmcif' },
                  children: [{ kind: 'structure', params: { type: 'model' } }],
                },
              ],
            },
          ],
        },
      }),
    ],
  ]);
  readonly #waiting = new Map<string, (() => void)[]>();
  #free = new Set<string>();
  /** Every answer comes at once. */
  open = false;

  readonly fetch = async (input: string | Request, init?: RequestInit): Promise<Response> => {
    const url = typeof input === 'string' ? input : input.url;
    const name = url.split(/[?#]/)[0].split('/').pop()!;
    this.asked.push(name);
    const signal = init?.signal ?? (typeof input === 'string' ? undefined : input.signal);
    if (!this.open && !this.#free.has(name))
      await new Promise<void>((go, stop) => {
        this.#waiting.set(name, [...(this.#waiting.get(name) ?? []), go]);
        signal?.addEventListener('abort', () => {
          this.aborted.push(name);
          stop(new DOMException('aborted', 'AbortError'));
        });
      });
    const body = this.files.get(name);
    return body === undefined ? new Response('', { status: 404 }) : new Response(body as BodyInit);
  };
  waits = (name: string) => !!this.#waiting.get(name)?.length;
  /** Its next answer waits again. */
  shut(name: string) {
    this.#free.delete(name);
    this.#waiting.delete(name);
  }
  answer(name: string) {
    this.#free.add(name);
    for (const go of this.#waiting.get(name) ?? []) go();
  }
}

/** The test's server, the fetch of the page. */
export let server: Server;
let p: StructPlugin | undefined;
/** For `beforeEach`. */
export function serve() {
  server = new Server();
  vi.stubGlobal('fetch', server.fetch);
}
/** For `afterEach`. */
export async function close() {
  await p?.dispose();
  p = undefined;
}

export const Entries: StructPluginConfigPatch = {
  data: {
    entries: {
      pdb: { label: 'PDB', url: 'https://a.test/{id_lower}.cif', format: 'mmcif', binary: false },
      ix: {
        label: 'AF',
        format: 'mmcif',
        binary: false,
        servers: { af: { label: 'AF', file: { url: 'https://a.test/af', index: 'cifUrl' } } },
      },
    },
  },
};

/** An edit that needs no structure, and one that shows another scene. */
const Edits: StructFeature = {
  id: 'edits',
  title: 'Edits',
  commands: () =>
    (['test.edit', 'test.replace'] as const).map((id) => ({
      id,
      title: 'Edit',
      category: 'Test',
      effect: 'commit' as const,
      ...(id === 'test.replace' ? { replacesScene: () => true } : {}),
      run: async () => ({ changed: true }),
    })),
};

export async function make(features: StructFeature[] = [], extensions: readonly LazyStructExtension[] = []) {
  p = await testStructPlugin({
    features: [...features, Edits],
    extensions,
    config: { ...Entries, security: { test: testSecurityDefaults({ hosts: ['a.test'] }) } } as StructPluginConfigPatch,
    assets: () => ({ manager: new DefaultAssetManager() }),
  });
  return p;
}
export const names = (q: StructPlugin) => q.models.scene.roots.value.map((n) => n.label);
export const steps = (q: StructPlugin) => q.models.history.steps.value.map((s) => s.label);
export const rows = (q: StructPlugin) =>
  q.models.loads.state.value.map((l) => [l.label, l.state, l.after ?? l.message].filter(Boolean).join(' '));
export const asked = (name: string) => until(() => server.asked.includes(name));
/** Two rounds of everything due. */
export const turn = () => new Promise((r) => setTimeout(r, 20));
export const person = { origin: 'person' } as const;
export const entry = (q: StructPlugin, ids: string, o: object = {}) => q.commands.run('data.load-entry', { ids }, o);
export async function makeFull(features: StructFeature[] = [], persons: readonly string[] = [], config: object = {}) {
  const hosts = testSecurityDefaults({ hosts: ['a.test'] });
  // hosts that the person alone may read
  const test = { ...hosts, person: { ...hosts.person, hosts: ['a.test', ...persons] } };
  p = await testStructPlugin({
    features: [...DefaultStructPluginSpec().features, ...features, Edits],
    replace: true,
    config: { ...Entries, ...config, security: { test } } as StructPluginConfigPatch,
    assets: () => ({ manager: new DefaultAssetManager() }),
  });
  return p;
}
/** The files the engine holds. */
export const heldAssets = (q: StructPlugin) =>
  (q.host.engine.managers.asset as unknown as { assets: readonly { asset: { url?: string } }[] }).assets.map(
    (a) => a.asset.url,
  );
