// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { expect, it } from 'vitest';
import { createStructPlugin, type StructPluginSpec } from '@molstar/struct-plugin';
import { type BroughtBy, ExtensionRows } from '@molstar/struct-plugin/testing';
import { appPluginSpec } from '../compose.js';

// Which extension brings a command, a format or a color theme (plugin › Reporting › Codes): the plugin's table is what the app's
// extensions really bring. When it fails, its expected rows are the ones to write.

const source = readFileSync(resolve(import.meta.dirname, '../compose.ts'), 'utf8');

/** Where each extension is imported from, by its name in the app's composition. */
const imports = new Map(
  [...source.matchAll(/import \{ (\w+) \} from '(@molstar\/[\w-]+-extension\/struct(?:-plugin)?)'/g)].map((m) => [
    m[1],
    m[2],
  ]),
);

const spec = appPluginSpec();

async function has(s: StructPluginSpec) {
  const p = await createStructPlugin(s);
  const out = {
    commands: p.commands.commands.value.map((c) => c.id),
    formats: p.models.formats.value.map((f) => f.id),
    themes: p.models.themes.catalog.value.map((t) => t.name),
  };
  await p.dispose();
  return out;
}

it('names the extension that brings each command, format and color theme the default spec lacks', async () => {
  const listed = /spec\.extensions \?\? \[\]\),([^\]]*)\]/.exec(source)![1].match(/\b[A-Z]\w+/g)!;
  const base = await has({ ...spec, extensions: [] });
  const rows: BroughtBy[] = [];
  for (const [i, extension] of (spec.extensions ?? []).entries()) {
    const after = await has({ ...spec, extensions: [extension] });
    const added = (k: 'commands' | 'formats' | 'themes') =>
      after[k]
        .filter((id) => !base[k].includes(id))
        .sort()
        .join(' ');
    const [commands, formats, themes] = [added('commands'), added('formats'), added('themes')];
    if (!commands && !formats && !themes) continue;
    rows.push({
      part: extension.id,
      name: listed[i],
      from: imports.get(listed[i])!,
      ...(commands ? { commands } : {}),
      ...(formats ? { formats } : {}),
      ...(themes ? { themes } : {}),
    });
  }
  expect(ExtensionRows).toEqual(rows);
});
