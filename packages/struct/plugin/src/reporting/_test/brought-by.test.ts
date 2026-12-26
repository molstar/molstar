/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { expect, it } from 'vitest';
import * as Default from '../../default.js';
import { createStructPlugin, type StructPluginInternals } from '../../plugin.js';
import type { StructFeature } from '../../spec.js';
import { MinimalStructPluginSpec } from '../../spec-minimal.js';
import { type BroughtBy, BuiltInRows } from '../brought-by.js';

// Which feature brings a command or a format (plugin › Reporting › Codes): the table is what the features really bring,
// each composed over the minimal spec with what it depends on. When it fails, its expected rows are the ones to write.

const minimal = MinimalStructPluginSpec().features;
const all = Default.DefaultStructPluginSpec().features;
const minimalIds = new Set(minimal.map((f) => f.id));

/** The ids of commands and formats of the minimal spec and `extra`. */
async function has(extra: readonly StructFeature[]) {
  const p = (await createStructPlugin({ features: [...minimal, ...extra] })) as StructPluginInternals;
  const made = [...minimal, ...extra].flatMap((f) => (f.generated ?? []).map((g) => g.prefix));
  const commands = p.commands.commands.value.map((c) => c.id).filter((id) => !made.some((m) => id.startsWith(m)));
  const formats = p.models.formats.value.map((f) => f.id);
  await p.dispose();
  return { commands: [...commands, ...made.map((m) => `${m}*`)], formats };
}

/** What a feature needs beside the minimal ones, each once, itself last. */
function closure(f: StructFeature, out: StructFeature[] = []): StructFeature[] {
  for (const id of f.depends ?? []) {
    const d = all.find((x) => x.id === id);
    if (d && !minimalIds.has(id)) closure(d, out);
  }
  if (!out.includes(f)) out.push(f);
  return out;
}

it('names the feature that brings each command and format the minimal spec lacks', async () => {
  const base = await has([]);
  const rows: BroughtBy[] = [];
  for (const f of all.filter((x) => !minimalIds.has(x.id))) {
    const name = Object.entries(Default).find(([, v]) => (v as { id?: string }).id === f.id)?.[0];
    const needs = closure(f);
    const [before, after] = [needs.length > 1 ? await has(needs.slice(0, -1)) : base, await has(needs)];
    const added = (k: 'commands' | 'formats') =>
      after[k]
        .filter((id) => !before[k].includes(id) && !base[k].includes(id))
        .sort()
        .join(' ');
    const [commands, formats] = [added('commands'), added('formats')];
    if (!commands && !formats) continue;
    rows.push({
      part: f.id,
      ...(name ? { name } : {}),
      ...(commands ? { commands } : {}),
      ...(formats ? { formats } : {}),
    });
  }
  expect(BuiltInRows).toEqual(rows);
});
