/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { dirname, relative, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { describe, expect, it } from 'vitest';

// The frames entry and the encoders stand alone (the package's `_spec`, Frames): an app that has frames installs core
// and the encoders' libraries, nothing of the engine, the graphics, the viewers or either UI. Types count too: a
// declaration file that names an absent package does not type-check.

const Src = resolve(dirname(fileURLToPath(import.meta.url)), '..');
const Entries = ['frames.ts', 'backend.ts', 'backends/mediabunny.ts', 'backends/h264-wasm.ts'];
const Allowed = /^(@molstar\/core(\/|$)|mediabunny$|h264-mp4-encoder$)/;
const Own = '@molstar/video-export-extension/';

/** Every module specifier in a source: static, re-exported, side effect, dynamic, an import type, a module declaration. */
const Specifiers = /(?:\bfrom\s*|\bimport\s*\(?\s*|\bdeclare\s+module\s+)(['"])([^'"\n]+)\1/g;

/** What `entry` imports from outside the package, types too, transitively, as `file: specifier`. */
function outside(entry: string, read = (file: string) => readFileSync(file, 'utf8')) {
  const seen = new Set<string>();
  const found: string[] = [];
  const visit = (file: string) => {
    if (seen.has(file)) return;
    seen.add(file);
    for (const [, , spec] of read(file).matchAll(Specifiers)) {
      if (spec.startsWith('.')) visit(resolve(dirname(file), spec.replace(/\.js$/, '.ts')));
      else if (spec.startsWith(Own)) visit(resolve(Src, `${spec.slice(Own.length)}.ts`));
      else found.push(`${relative(Src, file)}: ${spec}`);
    }
  };
  visit(resolve(Src, entry));
  return found;
}
const refused = (found: string[]) => found.filter((f) => !Allowed.test(f.slice(f.indexOf(': ') + 2)));

describe('the frames entry and the encoders', () => {
  it('need no other peer than core: what only the other entries need is optional', () => {
    const manifest = JSON.parse(readFileSync(resolve(Src, '../package.json'), 'utf8'));
    const optional = manifest.peerDependenciesMeta;
    const needed = Object.keys(manifest.peerDependencies).filter((name) => !optional[name]?.optional);
    expect(needed).toEqual(['@molstar/core']);
    expect(Object.keys(manifest.dependencies).filter((name) => name.startsWith('@molstar/'))).toEqual([]);
  });

  it.each(Entries)('%s imports only core and the encoders, types too', (entry) => {
    const found = outside(entry);
    expect(found.length).toBeGreaterThan(0);
    expect(refused(found)).toEqual([]);
  });

  it.each([
    "import type { PluginContext } from '@molstar/engine/context';",
    "import type {} from '@molstar/struct-plugin/default';",
    "import '@molstar/ui/dom';",
    "export { Viewport } from '@molstar/graphics/canvas3d/camera/util';",
    "const ui = () => import('@molstar/plugin-ui-v5');",
    "let p: import('@molstar/struct-viewer').StructViewer;",
    "import { encodeVideoAnimation } from '@molstar/video-export-extension/encoder';",
  ])('a planted import is found, however deep: %s', (planted) => {
    const read = (file: string) => readFileSync(file, 'utf8') + (file.endsWith('backend.ts') ? `\n${planted}\n` : '');
    expect(refused(outside('frames.ts', read))).not.toEqual([]);
  });
});
