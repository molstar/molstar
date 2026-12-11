/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { Task } from '@molstar/core/task';
import {
  type Asset,
  type AssetManager,
  type AssetRangeReader,
  DefaultAssetManager,
  type RangeReadOptions,
} from '../assets.js';
import type { DataType } from '../data-source.js';
import { AssetManagerCases, checkAssetManager } from '../assets-conformance.js';

/** What an app writes: the default manager with credentials of its own when a read names none. */
class CredentialedManager extends DefaultAssetManager {
  override resolve<T extends DataType>(
    asset: Asset,
    type: T,
    options: boolean | AssetManager.ResolveOptions = true,
  ): Task<Asset.Wrapper<T>> {
    const given = typeof options === 'boolean' ? { store: options } : options;
    return super.resolve(asset, type, { credentials: 'include', ...given });
  }
}

/** A manager that drops every network option: the suite must tell. */
class IgnoringManager extends DefaultAssetManager {
  override resolve<T extends DataType>(
    asset: Asset,
    type: T,
    options: boolean | AssetManager.ResolveOptions = true,
  ): Task<Asset.Wrapper<T>> {
    const given = typeof options === 'boolean' ? { store: options } : options;
    const { credentials, redirect, signal, maxBytes, ...rest } = given;
    return super.resolve(asset, type, rest);
  }
}

/** A manager whose range readers give no validators: the suite must tell. */
class NoValidatorsManager extends DefaultAssetManager {
  private readonly inner = this.openRange;
  override readonly openRange = (asset: Asset, options?: RangeReadOptions): Task<AssetRangeReader> =>
    Task.create('open', async (ctx) => {
      const r = await this.inner(asset, options).runInContext(ctx);
      return { size: r.size, validators: {}, read: r.read, dispose: r.dispose };
    });
}

describe('checkAssetManager', () => {
  it('has cases', () => {
    expect(AssetManagerCases.length).toBeGreaterThan(5);
  });

  it('DefaultAssetManager conforms', async () => {
    expect(await checkAssetManager(() => new DefaultAssetManager())).toEqual([]);
  });

  it('a derived manager that adds credentials conforms', async () => {
    expect(await checkAssetManager(() => new CredentialedManager())).toEqual([]);
  });

  it('a manager that ignores the four options is caught on each', async () => {
    const failures = await checkAssetManager(() => new IgnoringManager(), { timeoutMs: 150 });
    for (const name of [
      'credentials are honored',
      'redirects are honored',
      'a signal cancels',
      'maxBytes bounds',
      'held data over maxBytes',
    ]) {
      expect(
        failures.some((f) => f.startsWith(name)),
        name,
      ).toBe(true);
    }
    expect(failures.some((f) => f.startsWith('references are counted'))).toBe(false);
  });

  it('a manager whose range readers drop the validators is caught', async () => {
    const failures = await checkAssetManager(() => new NoValidatorsManager());
    for (const name of [
      'range reads give the bytes asked',
      'range reads: a changed ETag',
      'range reads: a server that ignores Range',
    ]) {
      expect(
        failures.some((f) => f.startsWith(name) && /validators/.test(f)),
        name,
      ).toBe(true);
    }
  });
});
