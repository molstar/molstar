/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { existsSync, readdirSync, readFileSync } from 'node:fs';
import { join, relative } from 'node:path';
import { describe, expect, it } from 'vitest';

// Every control that sets a value edits a key (ui commands §4.8): over the sources of the views and of the extensions, a control's or a form's
// `onChange` runs no command itself. A form takes `transactions`, a control `Transactions.field` or `.action`: what was
// asked shows at once and goes back when refused.

const Views = join(import.meta.dirname, '../views');
const Extensions = join(import.meta.dirname, '../../../../extensions');

/** A folder's sources, its tests and v5's React parts aside (those keep v5's own state and run no Struct* command). */
const sources = (root: string) =>
  readdirSync(root, { recursive: true, encoding: 'utf8' })
    .filter((f) => /\.tsx?$/.test(f) && !f.split(/[\\/]/).some((p) => p.startsWith('_')))
    .map((f) => join(root, f))
    .filter((f) => !/from '(?:react|@molstar\/plugin-ui-v5)/.test(readFileSync(f, 'utf8')));

/** The viewer's views and every extension's own sources. */
const Files = [
  ...sources(Views),
  ...readdirSync(Extensions, { withFileTypes: true })
    .filter((d) => d.isDirectory() && existsSync(join(Extensions, d.name, 'src')))
    .flatMap((d) => sources(join(Extensions, d.name, 'src'))),
];
const name = (f: string) => relative(join(import.meta.dirname, '../../../..'), f);
/** An `onChange` that runs a command: `run(`, `host.run(`, `viewer.run(` within its arrow. */
const Runs = /onChange[:=]\s*\{?\s*\(?[^=\n]*=>\s*\{?\s*(?:void\s+)?[\w.#?]*\brun\(/g;

describe('the views’ controls', () => {
  it('no control’s `onChange` runs a command', () => {
    expect(Files.length).toBeGreaterThan(150);
    const found: string[] = [];
    for (const f of Files) {
      const text = readFileSync(f, 'utf8');
      for (const hit of text.matchAll(Runs)) found.push(`${name(f)}:${text.slice(0, hit.index).split('\n').length}`);
    }
    expect(found).toEqual([]);
  });

  it('a field’s `onChange` is never taken without its gesture: the edit would stay open', () => {
    const taken = Files.filter((f) => /\w\.onChange\b/.test(readFileSync(f, 'utf8'))).map(name);
    expect(taken).toEqual([]);
  });
});
