/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { dirname, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { describe, expect, it } from 'vitest';

// A stub's check runs at creation, in the eager chunk: what it imports statically stays light. The session language
// (repr's schema) loads at the first save or open (plugin › Session › Data), so the stub reads a transformer's kind
// from `session/kinds.ts`.

const Src = resolve(dirname(fileURLToPath(import.meta.url)), '../..');

/** The package modules and the outside specifiers `file` imports statically (type-only imports left out), transitively. */
function staticImports(file: string, seen = new Set<string>(), outside = new Set<string>()) {
  if (seen.has(file)) return outside;
  seen.add(file);
  const text = readFileSync(file, 'utf8');
  for (const m of text.matchAll(/^import\s+(?!type\b)[^;]*?from\s+'([^']+)';/gms)) {
    const spec = m[1];
    if (spec.startsWith('.')) staticImports(resolve(dirname(file), spec.replace(/\.js$/, '.ts')), seen, outside);
    else outside.add(spec);
  }
  return outside;
}

describe("a stub's check", () => {
  it("imports neither the session language nor repr's schema", () => {
    const outside = staticImports(resolve(Src, 'extensions/stub.ts'));
    expect([...outside].filter((s) => s.startsWith('@molstar/core/repr/schema'))).toEqual([]);
  });
});
