/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * Node's module hooks for the checks that import the compiled libraries (`registry-dump.mjs`, `composition-check.mjs`):
 * a bundler-only asset import (an image, a style) is its URL, resolved and loaded without its file. Why: a type build
 * (`tsc -b`) copies no assets into `lib/` (`build:lib` copies them after it, `assets.mjs`), and the checks never read an
 * asset's bytes; the published output is checked as built by `check:publish` (built, packed, the smoke consumers).
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { registerHooks } from 'node:module';

/** The imports read as their URL: images and styles. */
export const AssetImport = /\.(jpe?g|png|gif|svg|webp|css|scss)$/;

/** A relative or file import of an asset: its URL from its importer, whether or not the file is there. */
export function resolveAsset(specifier, parentURL) {
  if (!AssetImport.test(specifier) || !parentURL) return undefined;
  if (!/^(\.{1,2}\/|\/|file:)/.test(specifier)) return undefined;
  return new URL(specifier, parentURL).href;
}

/** Registers the hooks in this process (once is enough; a second registration is harmless). */
export function registerAssetHooks() {
  registerHooks({
    resolve(specifier, context, nextResolve) {
      const url = resolveAsset(specifier, context.parentURL);
      return url ? { url, format: 'module', shortCircuit: true } : nextResolve(specifier, context);
    },
    load(url, context, nextLoad) {
      if (AssetImport.test(url)) {
        return { format: 'module', source: `export default ${JSON.stringify(url)};`, shortCircuit: true };
      }
      return nextLoad(url, context);
    },
  });
}
