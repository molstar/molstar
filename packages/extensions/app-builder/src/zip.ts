/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Task } from '@molstar/core/task';
import { zip } from '@molstar/core/util/zip/zip';

/** What is small already: stored as it is. */
const Packed = /\.(?:zip|gz|mvsx|molsx|png|jpe?g|gif|webp|avif|woff2?|mp[34]|webm|ogg)$/i;

/** A zip of files by their paths. */
export function zipFiles(files: ReadonlyMap<string, Uint8Array>): Promise<Uint8Array<ArrayBuffer>> {
  for (const name of files.keys())
    if (/^(?:[a-z]:|[\\/])|(?:^|[\\/])\.\.(?:[\\/]|$)/i.test(name))
      throw new Error(`'${name}' would be written outside the folder it is unzipped to`);
  const entries = Object.fromEntries(files) as Record<string, Uint8Array<ArrayBuffer>>;
  const stored = new Set([...files.keys()].filter((name) => Packed.test(name)));
  return Task.create('Zip', async (ctx) => new Uint8Array(await zip(ctx, entries, stored))).run();
}
