/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { Asset, type AssetManager, DefaultAssetManager } from '@molstar/core/util/assets';
import { Task } from '@molstar/core/task';
import type { DataType } from '@molstar/core/util/data-source';
import { Zip } from '@molstar/core/util/zip/zip';
import type { StructPluginInternals } from '../plugin.js';
import { type HostSecurityDefaults, testSecurityDefaults } from '../security/policy.js';
import { DefaultStructPluginSpec } from '../spec-default.js';
import { testStructPlugin } from '../testing.js';

// Reads that answer, fail or hang when a test says so, and the whole plugin over them.

const FixtureDir = new URL('../../../../../data/examples/', import.meta.url);
export const Bcif = 'https://files.test/1cbs_full.bcif';
export const Crn = 'https://files.test/1crn.cif';

export type Cue = 'answer' | 'fail' | 'hang' | 'deaf';

/**
 * Serves `https://files.test/<fixture>`, a file held or on its way read once, as core's manager does. `hang` ends once
 * every reader stopped, `deaf` never.
 */
export class CuedAssets extends DefaultAssetManager {
  cue: (url: string) => Cue = () => 'answer';
  /** The downloads. */
  readonly reads: { url: string; options: AssetManager.ResolveOptions }[] = [];
  readonly #held = new Map<string, { readers: number; stop: AbortController; file: Promise<File> }>();

  override resolve<T extends DataType>(
    asset: Asset,
    type: T,
    options: boolean | AssetManager.ResolveOptions = true,
  ): Task<Asset.Wrapper<T>> {
    if (!Asset.isUrl(asset) || asset.url.startsWith('arcp:')) return super.resolve(asset, type, options);
    const { url } = asset;
    return Task.create(`Read ${url}`, async (ctx) => {
      const o = typeof options === 'object' ? options : {};
      let held = this.#held.get(url);
      if (!held) {
        this.reads.push({ url, options: o });
        const stop = new AbortController();
        held = { readers: 0, stop, file: this.#download(url, stop.signal) };
        this.#held.set(url, held);
      }
      const h = held;
      h.readers++;
      const leave = () => {
        if (--h.readers > 0) return;
        h.stop.abort();
        if (this.#held.get(url) === h) this.#held.delete(url);
      };
      let end: (() => void) | undefined;
      try {
        const file = await Promise.race([
          h.file,
          new Promise<never>((_, reject) => {
            const deaf = this.cue(url) === 'deaf';
            // (a deaf one tells its reader nothing, and is still not held for the next)
            end = () => (deaf ? leave() : reject(new Error('stopped')));
            if (o.signal?.aborted) end();
            o.signal?.addEventListener('abort', end, { once: true });
          }),
        ]);
        const w = await super.resolve(Asset.File(file), type, options).runInContext(ctx);
        return {
          data: w.data,
          dispose: () => {
            w.dispose();
            leave();
          },
        };
      } catch (e) {
        leave();
        throw e;
      } finally {
        if (end) o.signal?.removeEventListener('abort', end);
      }
    });
  }

  async #download(url: string, stop: AbortSignal): Promise<File> {
    const cue = this.cue(url);
    if (cue === 'deaf') await new Promise(() => {});
    if (cue === 'hang')
      await new Promise((_, reject) => {
        stop.addEventListener('abort', () => reject(new Error('stopped')), { once: true });
      });
    if (cue === 'fail') throw new Error('The server is down');
    const name = url.split(/[?#]/)[0].split('/').pop()!;
    let bytes: Buffer;
    try {
      bytes = readFileSync(new URL(name, FixtureDir));
    } catch {
      throw new Error(`Not served: ${url}`);
    }
    return new File([new Uint8Array(bytes)], name);
  }

  /** Resolves once `n` reads were asked for in all. */
  async asked(n: number) {
    for (let i = 0; this.reads.length < n; i++) {
      if (i > 2000) throw new Error(`${this.reads.length} reads asked for, not ${n}`);
      await new Promise((r) => setTimeout(r, 1));
    }
  }
}

/**
 * The default plugin over cued reads: `run` the hosts whoever runs may read, `file` those an opened file may, `asks`
 * whether its others are asked for.
 */
export async function cuedPlugin(options: { run?: string[]; file?: string[]; asks?: boolean; config?: object } = {}) {
  const assets = new CuedAssets();
  const test: HostSecurityDefaults = {
    ...testSecurityDefaults({ hosts: options.run ?? ['files.test'] }),
    file: {
      ...testSecurityDefaults({ hosts: options.file ?? [] }).file,
      ...(options.asks ? { unknownHosts: 'ask' as const } : {}),
    },
  };
  const p = (await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    assets: () => ({ manager: assets }),
    config: { ...options.config, security: { test } },
  })) as StructPluginInternals;
  return { p, assets };
}

/** An `.mvsx` of `index` and the fixtures `files` names (by their name in the archive). */
export async function mvsx(index: string, files: Record<string, string>): Promise<Uint8Array<ArrayBuffer>> {
  const entries: Record<string, Uint8Array<ArrayBuffer>> = { 'index.mvsj': new Uint8Array(Buffer.from(index)) };
  for (const [name, fixture] of Object.entries(files))
    entries[name] = new Uint8Array(readFileSync(new URL(fixture, FixtureDir)));
  return new Uint8Array(await Zip(entries as never).run());
}

export const metadata = { version: '1', timestamp: '2026-01-01T00:00:00Z' };

/** A `download` down to a cartoon in `color`. */
export const structureNode = (url: string, color = 'red', more: object = {}) => ({
  kind: 'download',
  params: { url },
  children: [
    {
      kind: 'parse',
      params: { format: url.endsWith('bcif') ? 'bcif' : 'mmcif' },
      children: [
        {
          kind: 'structure',
          params: { type: 'model' },
          ...more,
          children: [
            {
              kind: 'component',
              params: { selector: 'polymer' },
              children: [
                {
                  kind: 'representation',
                  params: { type: 'cartoon' },
                  children: [{ kind: 'color', params: { color } }],
                },
              ],
            },
          ],
        },
      ],
    },
  ],
});
export const mvsj = (...children: object[]) => JSON.stringify({ metadata, root: { kind: 'root', children } });
