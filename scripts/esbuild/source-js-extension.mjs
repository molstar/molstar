/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import fs from 'node:fs';
import path from 'node:path';

/** A relative import's `.js` as its source (`.ts`, `.tsx`) where the workspace's sources are bundled */
export const sourceJsExtensionPlugin = {
  name: 'molstar-source-js-extension',
  setup(build) {
    build.onResolve({ filter: /^\./ }, (args) => {
      if (!args.path.endsWith('.js')) return null;
      const file = path.resolve(args.resolveDir, args.path);
      if (fs.existsSync(file)) return null;
      for (const ext of ['.ts', '.tsx']) {
        const source = file.slice(0, -'.js'.length) + ext;
        if (fs.existsSync(source)) return { path: source };
      }
      return null;
    });
  },
};
