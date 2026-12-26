/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import type { Dialect } from '../language/ir.js';
import { CommandLanguage } from '../struct-plugin.js';

// ChimeraX's selections in the Console's PyMOL and VMD commands (_spec §4.3), on 1CBS, once and twice.

const bytes = new Uint8Array(readFileSync(new URL('../../../../../data/examples/1cbs_updated.cif', import.meta.url)));
const files = ['a.cif', 'b.cif'].map((name) => ({ name, bytes }));

interface Outcome {
  readonly ok: boolean;
  readonly message: string;
  readonly hint?: string;
  readonly value?: { readonly outputs: readonly { readonly text: string }[] };
}

let p: StructPlugin;
beforeEach(async () => {
  p = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [CommandLanguage],
  });
  await p.extensions.load('command-language');
});
afterEach(() => p.dispose());

const run = (source: string, dialect: Dialect = 'pymol'): Promise<Outcome> =>
  (p.commands as any).run('script.run', { dialect, source, files }, { origin: 'person' });
const ok = async (source: string, dialect: Dialect = 'pymol') => {
  const r = await run(source, dialect);
  expect(r, source).toMatchObject({ ok: true });
  return r.value!.outputs.map((o) => o.text);
};
const count = async (source: string) => Number((await ok(source)).at(-1)!.match(/\d+/)![0]);

describe('chimerax: in a command', () => {
  it('as PyMOL’s selection, bare or quoted', async () => {
    await ok('load a.cif');
    expect(await count('count_atoms chimerax: /A:45')).toBe(9);
    expect(await count('count_atoms "chimerax: ligand :<5 & protein"')).toBe(161);
    await ok('select near, chimerax: ligand :<5');
    // a name of the Console's, what it was when the text was read
    expect(await count('count_atoms "chimerax: near & protein"')).toBe(161);
    await ok('select both, "chimerax: near & protein"\nselect near, resi 45');
    expect(await count('count_atoms both')).toBe(161);
    await ok('select near, chimerax: ligand :<5');
    expect(await count('count_atoms near and polymer')).toBe(161);
    await ok('show sticks, "chimerax: ligand :<5"');
    await ok('color red, "chimerax: :45,46"');
    await ok('select chimerax: :45');
    expect(p.targets.resolve('selection').count.atoms).toBe(9);
    expect(await count('count_atoms "chimerax: sel"')).toBe(9);
  });

  it('a structure by its number, of what the script loads too', async () => {
    const said = await ok('load a.cif\nload b.cif\ncount_atoms "chimerax: #2/A:45"\ncount_atoms "chimerax: :45"');
    expect(said.slice(-2).map((x) => Number(x.match(/\d+/)![0]))).toEqual([9, 18]);
    expect(await count('count_atoms "chimerax: #1 & ligand"')).toBe(22);
    expect(await count('count_atoms "chimerax: ~#1"')).toBe(1213);
    await ok('select "chimerax: #2:45"');
    const { loci } = p.targets.resolveLoci('selection') as { loci: readonly unknown[] };
    expect(loci).toHaveLength(1);
    await ok('delete a');
    expect(await count('count_atoms "chimerax: #2:45"')).toBe(9);
    expect(await run('count_atoms "chimerax: #1:45"')).toMatchObject({ ok: false });
  });

  it('as VMD’s, in the command’s molecule', async () => {
    await ok('mol new a.cif', 'vmd');
    const said = await ok('set s [atomselect top {chimerax: ligand :<5 & protein}]\n$s num', 'vmd');
    expect(said.at(-1)).toContain('161');
    await ok('mol selection {chimerax: /A:45-60}\nmol addrep top', 'vmd');
  });

  it('a mistake is said before anything runs, in ChimeraX’s words', async () => {
    await ok('load a.cif');
    const steps = p.models.history.steps.value.length;
    const r = await run('color red, polymer\nshow sticks, "chimerax: A:45"');
    expect(r.ok).toBe(false);
    expect(r.message).toContain('/A:45');
    expect(p.models.history.steps.value.length).toBe(steps);
    expect((await run('count_atoms "chimerax: #7"')).message).toMatch(/#7.*#1/);
    // PyMOL ends the line at a # and the argument at a comma
    for (const [typed, write] of [
      ['count_atoms chimerax: :45,46', 'count_atoms "chimerax: :45,46"'],
      ['zoom chimerax: :45,46', 'zoom "chimerax: :45,46"'],
      ['color red, chimerax: :45,46', 'color red, "chimerax: :45,46"'],
      ['show sticks, chimerax: :45,46', 'show sticks, "chimerax: :45,46"'],
      ['select n1, chimerax: :45,46', 'select n1, "chimerax: :45,46"'],
      ['select chimerax: #1:45', 'select "chimerax: #1:45"'],
      ['count_atoms chimerax: ligand & #1 # note', 'count_atoms "chimerax: ligand & #1"'],
      ['select /A:45', 'select "chimerax: /A:45"'],
      ['count_atoms /A:45,46', 'count_atoms "chimerax: /A:45,46"'],
    ]) {
      const wrong = await run(typed);
      expect([typed, wrong.ok], typed).toEqual([typed, false]);
      expect(`${wrong.message} ${wrong.hint ?? ''}`, typed).toContain(write);
      expect(await run(write), write).toMatchObject({ ok: true });
    }
    expect((await run('remove chimerax: :50, 51')).hint).toBe('Write remove "chimerax: :50, 51"');
    // two of them, each an argument of its own
    // (its text needs a canvas, which there is none of)
    const two = await run('distance d1, chimerax: /A:45@CA, chimerax: /A:46@CA');
    expect(two.hint).toBeUndefined();
    expect(two.message).not.toContain('quotes');
    // the whole of a selection, never a piece of PyMOL's
    for (const text of ['(chimerax: :45)', '"chimerax: :45" or resi 46', 'resi 46 or chimerax: :45']) {
      const r = await run(`count_atoms ${text}`);
      expect(`${r.message} ${r.hint ?? ''}`, text).toContain('the whole selection');
    }
    // only what is ChimeraX's and finds atoms
    const none = await run('count_atoms /Z:45');
    expect(`${none.message} ${none.hint ?? ''}`).not.toContain('chimerax');
    // without the word before it, what to write
    const bare = await run('select /A:45');
    expect(`${bare.message} ${bare.hint ?? ''}`).toContain('"chimerax: /A:45"');
    const vmd = await run('mol selection {/A:45}', 'vmd');
    expect(`${vmd.message} ${vmd.hint ?? ''}`).toContain('write chimerax: /A:45');
  });
});
