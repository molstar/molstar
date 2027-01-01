/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { globSync, readFileSync } from 'node:fs';
import { sep } from 'node:path';
import { fileURLToPath } from 'node:url';
import { expect, it } from 'vitest';

// What a run may do and who hears of it go by its options alone (plugin › Commands › Runner, An inner run): one a
// command of ours or of an extension's makes says what it is part of, a behavior’s gets it from its `ctx`.

const packages = fileURLToPath(new URL('../../../..', import.meta.url));

/** The parts of what stands between a bracket at `from` and its end, by the commas of its own level, without comments. */
function parts(source: string, from: number): string[] {
  const out = [''];
  for (let i = from, open = 1; i < source.length; i++) {
    let c = source[i];
    if (c === '/' && '/*'.includes(source[i + 1])) {
      i = source[i + 1] === '/' ? source.indexOf('\n', i) : source.indexOf('*/', i) + 1;
      continue;
    }
    if ('"\'`'.includes(c)) {
      const start = i;
      for (i++; source[i] !== c; i++) if (source[i] === '\\') i++;
      c = source.slice(start, i + 1);
    } else if ('([{'.includes(c)) open++;
    else if (')]}'.includes(c) && !--open) break;
    if (c === ',' && open === 1) out.push('');
    else out[out.length - 1] += c;
  }
  return out.map((p) => p.trim()).filter(Boolean);
}

/** Each run and group `files` make through `commands`, with its options as written; a constant of the file's is read. */
function made(files: string, commands: RegExp): { at: string; options: string }[] {
  return globSync(files, { cwd: packages, exclude: (f) => /^(_test|_stories|lib|node_modules)$/.test(f) }).flatMap(
    (file) => {
      const source = readFileSync(packages + file, 'utf8');
      return [...source.matchAll(commands)].map((m) => {
        const given = parts(source, m.index + m[0].length)[m[1] === 'run' ? 2 : 3] ?? '';
        const named = /^\w+$/.test(given) && new RegExp(`const ${given} = \\{`).exec(source);
        return {
          at: `${file.split(sep).join('/')}:${source.slice(0, m.index).split('\n').length}`,
          options: named ? `{${parts(source, named.index + named[0].length).join(', ')}}` : given,
        };
      });
    },
  );
}

/** Whether options say what the run is part of, or whose it is: never a person's, whom no command is. */
function says(options: string): boolean {
  if (options === 'PluginsOwn') return true;
  if (!options.startsWith('{')) return false;
  const own = parts(options, 1);
  const has = (is: RegExp) => own.some((p) => is.test(p));
  if (/origin: 'person'/.test(options)) return false;
  // `signal` a field of its own, its value a signal: not a word in another's, nor `undefined`
  return has(/^signal(: (?!undefined$).+)?$/) || has(/^pressed: true$/) || has(/^origin: '(host|link)'$/);
}

it('a run a command makes has its maker’s signal, is a press, or says it is the plugin’s own', () => {
  const ours = made('struct/plugin/src/{features,load,session,commands}/**/*.ts', /ommands(?:\(\))?\.(run|group)\(/g);
  // an extension's commands run through their `ctx`; its views through the plugin, as a view does
  const theirs = made('extensions/*/src/**/*.{ts,tsx}', /\bctx\.commands\.(run|group)\(/g);
  expect(ours.length).toBeGreaterThan(30);
  expect(theirs.length).toBeGreaterThan(12);
  const others = [
    // runs commands to check them
    /plugin\/src\/commands\/conformance\.ts/,
    // hands on what it is given
    /sequence\/structure-side\.ts/,
    // the band's own steps: a press there is the person's, by the step's origin
    /sequence\/runtime\.ts/,
  ];
  const silent = [...ours, ...theirs].filter(({ options }) => !says(options));
  expect(silent.filter(({ at }) => !others.some((o) => o.test(at)))).toEqual([]);
});

it.each([
  ['{ signal }', true],
  ['{ quiet: true, signal: options.signal ?? signal }', true],
  ['PluginsOwn', true],
  ['', false],
  ['options', false],
  ['{ quiet: true }', false],
  ['{ label: `no signal`, quiet: signal.aborted }', false],
  ['{ signal: undefined }', false],
  ["{ signal, origin: 'person' }", false],
])('the check itself: %s', (options, ok) => expect(says(options)).toBe(ok));
