/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { CommandLanguage } from '../struct-plugin.js';
import { commandLanguageModels } from '../struct/plugin.js';

// ChimeraX's commands on Struct* (_spec §3.4): 1CBS once and twice, by what each leaves in the scene.

const bytes = new Uint8Array(readFileSync(new URL('../../../../../data/examples/1cbs_updated.cif', import.meta.url)));
const files = ['a.cif', 'b.cif'].map((name) => ({ name, bytes }));

// Measurement texts are drawn into a font atlas, which Node has no canvas for: a stand-in that draws nothing.
beforeAll(() => {
  const context = {
    measureText: () => ({ width: 8 }),
    clearRect() {},
    fillText() {},
    getImageData: (_x: number, _y: number, w: number, h: number) => ({ data: new Uint8ClampedArray(w * h * 4) }),
  };
  setCanvasModule({ createCanvas: () => ({ getContext: () => context }) });
});
afterAll(() => {
  setCanvasModule(undefined as never);
  clearFontAtlasCache();
});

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

interface Outcome {
  readonly ok: boolean;
  readonly message: string;
  readonly hint?: string;
  readonly value?: { readonly outputs: readonly { readonly kind: string; readonly text: string }[] };
}
const run = (source: string): Promise<Outcome> =>
  (p.commands as any).run('script.run', { dialect: 'chimerax', source, files }, { origin: 'person' });
const ok = async (source: string) => {
  const r = await run(source);
  expect(r, source).toMatchObject({ ok: true });
  return r.value!.outputs.map((o) => o.text);
};

const selected = () => p.models.selection.summary.value.count.atoms;
const structures = () => p.models.scene.roots.value.filter((n) => n.kind === 'structure');
/** Each component's representations and atoms, of a structure. */
const shown = (i = 0) =>
  p.models.scene
    .children(structures()[i].id)
    .value.flatMap((c) =>
      c.kind !== 'component'
        ? []
        : p.models.scene.children(c.id).value.map((r) => `${r.label} ${p.targets.resolve(`@${c.id}`).count.atoms}`),
    );
const layers = () => p.models.looks.committedLayers(structures()[0].id).value;

describe('ChimeraX’s commands', () => {
  it('open says the number, several in one line; close and hide take whole structures', async () => {
    const said = await ok('open a.cif b.cif\nopen a.cif name third');
    expect(said).toEqual([
      expect.stringMatching(/^Opened a as #1\b/),
      expect.stringMatching(/^Opened b as #2\b/),
      expect.stringMatching(/^Opened third as #3\b/),
    ]);
    await ok('hide #1,3 models');
    expect(structures().map((s) => s.visible)).toEqual([false, true, false]);
    expect(await run('close #2/A:1-10')).toMatchObject({ ok: false, message: expect.stringContaining('part of b') });
    await ok('close #2; select #3:45');
    expect(structures()).toHaveLength(2);
    expect(selected()).toBe(9);
    await ok('close');
    expect(structures()).toHaveLength(0);
  });

  it('one script makes one picture, and one Undo takes it back', async () => {
    await ok('open a.cif');
    const before = shown();
    await ok(
      [
        'hide solvent; ~cartoon /A:1-20',
        'show ligand :<4 & sideonly',
        'color /A light sea green target c',
        'color ligand byhetero; color ligand orange target s',
        'lighting soft; set silhouettes true',
        'select ligand',
      ].join('\n'),
    );
    expect(shown()).not.toEqual(before);
    expect(selected()).toBe(22);
    await p.commands.run('history.undo', {}, { origin: 'person' });
    expect(shown()).toEqual(before);
  });

  it('colors go on what is named: the cartoon alone, the atoms by element', async () => {
    await ok('open a.cif');
    await ok('color #1 #800080 target c');
    expect(layers()).toMatchObject([{ kind: 'color', types: ['backbone', 'cartoon', 'putty'] }]);
    await ok('color ligand byhetero');
    // no carbon: the oxygens of the retinoic acid are its only other atoms
    expect(layers()).toHaveLength(2);
    expect(layers()[1].types).toContain('ball-and-stick');
    expect(layers()[1].types).not.toContain('cartoon');
  });

  it('select: intersect, and up to the next whole', async () => {
    await ok('open a.cif b.cif; select #1:45,46 | #2:50');
    await ok('select intersect #1 | #2:45');
    expect(selected()).toBe(18);
    // the atoms named, not the residues a click picks
    await ok('select #1:45@CA');
    expect(selected()).toBe(1);
    const sizes = [];
    for (let i = 0; i < 3; i++) {
      await ok('select up');
      sizes.push(selected());
    }
    expect(sizes).toEqual([9, 1091, 1213]);
    expect((await ok('select up')).join()).toContain('whole structures already');
  });

  it('sym shows an assembly, ~sym the file’s coordinates; one there is none of is refused', async () => {
    await ok('open a.cif');
    expect(await ok('~sym #1')).toEqual(["'1CBS': the model."]);
    expect(await ok('sym #1 assembly 1')).toEqual(["'1CBS': assembly 1."]);
    expect(await run('sym #1 assembly 7')).toMatchObject({ ok: false, message: expect.stringContaining("'7'") });
    // what opens is that assembly, and the line says how to have the other
    expect(await ok('open b.cif')).toEqual([
      'Opened b as #2, its first assembly; the file’s coordinates: open b.cif coordinates, or ~sym #2.',
    ]);
    expect(await ok('open b.cif coordinates')).toEqual(['Opened b_2 as #3.']);
  });

  it('nothing found: an error where atoms are to be shown or colored, said where they are to be hidden', async () => {
    await ok('open a.cif');
    for (const text of ['show :HEM', 'color :HEM red', 'select :HEM'])
      expect(await run(text), text).toMatchObject({ ok: false, message: expect.stringContaining('selects nothing') });
    expect(await ok('hide :HEM')).toEqual(["':HEM' selects nothing: nothing was hidden."]);
  });

  it('distances are measured, and removed', async () => {
    await ok('open a.cif; distance /A:45@CA /A:60@CA; angle /A:45@N /A:45@CA /A:45@C');
    const measured = () => p.models.scene.roots.value.filter((n) => n.kind === 'measurement').length;
    expect(measured()).toBe(2);
    await ok('~distance');
    expect(measured()).toBe(1);
  });

  it('while the Console reads ChimeraX, one structure shows its number', async () => {
    await ok('open a.cif');
    const { numbersShown } = p.models.scene;
    expect(numbersShown.value).toBe(false);
    const { console } = commandLanguageModels(p.models)!;
    console.setDialect('chimerax');
    expect(numbersShown.value).toBe(true);
    console.setDialect('vmd');
    expect(numbersShown.value).toBe(false);
  });

  it('a page’s command may be written in it, its arguments by place or by name', async () => {
    await p.targets.addWords('page', [
      { name: 'site', about: 'the pocket', select: 'ligand :<5 & protein', language: 'chimerax' },
      {
        name: 'pick',
        about: 'selects around',
        args: { around: 'selection', tint: 'color' },
        run: 'color $around $tint; select $around & ~solvent',
        language: 'chimerax',
      },
    ] as never);
    await ok('open a.cif; pick site red');
    expect(selected()).toBe(161);
    await ok('pick tint cornflowerblue around ligand | :45');
    expect(selected()).toBe(31);
  });
});
