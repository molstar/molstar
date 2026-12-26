/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import type { CanvasHost } from '@molstar/engine-headless/canvas-host';
import { createStructPlugin, type StructPlugin } from '../plugin.js';
import { DefaultStructPluginSpec } from '../spec-default.js';
import { MinimalStructPluginSpec } from '../spec-minimal.js';
import { hemeCif, testStructPlugin } from '../testing.js';
import { standInCanvasHost } from '../testing-canvas.js';

// What a mistake in a call says (plugin › Reporting › Language): what to write instead, with the value written. Whole
// texts: they are what a script's author has to go by.

let p: StructPlugin | undefined;
afterEach(async () => {
  await p?.dispose();
  p = undefined;
});

const minimal = async () => (p = await createStructPlugin(MinimalStructPluginSpec()));
const whole = async () => (p = await createStructPlugin(DefaultStructPluginSpec()));

/** A run's outcome: its message, and its code (the specific one). */
async function run(q: StructPlugin, id: string, args: object) {
  const r = await q.commands.run(id as never, args as never);
  const o = r as { ok: boolean; message?: string; code?: string; detail?: { code?: string } };
  return { ok: o.ok, message: o.message, code: o.detail?.code ?? o.code };
}
const Red = 0xff0000;

describe('a target', () => {
  const loaded = async (q: StructPlugin) => {
    expect(await run(q, 'data.load-data', { data: hemeCif(), format: 'mmcif' })).toMatchObject({ ok: true });
    return q;
  };

  it('in PyMOL where it is not composed: what reads it, and what to write', async () => {
    const q = await loaded(await minimal());
    for (const text of ['chain A and resi 45-60', 'organic', '(chain A or chain B)']) {
      expect(await run(q, 'representation.color', { target: text, color: Red })).toEqual({
        ok: false,
        code: 'struct.target.no-language',
        message: `This plugin reads no PyMOL: '${text}'. Write an address, 'A:45-60'.`,
      });
    }
  });

  it('in a language its prefix names: that language, not the default one', async () => {
    const q = await minimal();
    for (const [text, title] of [
      ['vmd: chain Q', 'VMD'],
      ['jmol: not water', 'Jmol'],
      ['PyMOL: chain A', 'PyMOL'],
    ])
      expect(() => q.targets.read(text)).toThrow(`This plugin reads no ${title}: '${text.replace(/^\w+: /, '')}'`);
    expect(q.targets.read('A:45-60')).toEqual({ select: { address: 'A:45-60' } });
    expect(() => q.targets.read('A:60-45')).toThrow(/60-45 ends before it begins: write 45-60/);
  });

  it('a MolScript text that selects nothing by its kind is refused as it is read', async () => {
    const q = await minimal();
    expect(() => q.targets.read('organic', { language: 'molscript' })).toThrow(
      "MolScript query: 'organic' is a word or a value, not a selection",
    );
    expect(() => q.targets.read('molscript: (+ 1 2)')).toThrow(/is a value, not a selection/);
    for (const good of ['(sel.atom.all)', '(sel.atom.res (= atom.resname ALA))', '(structure-query.generator.all)'])
      expect(q.targets.read(good), good).toMatchObject({ select: { query: good } });
  });

  it('that is an object of another shape: an example this plugin reads', async () => {
    expect(
      (await run(await loaded(await minimal()), 'representation.color', { target: { colour: 'A' }, color: Red }))
        .message,
    ).toBe(
      "Not a target: it has colour: write a text, 'ligand', a place, { chain: 'A', residue: 45 }, what is around one, { around: 'ligand', radius: 5 }, or a list of those",
    );
  });

  it('that is nothing: done, with a warning that says what there is', async () => {
    const q = await loaded(await whole());
    const message =
      "'chain Z' is nothing in HEME; its chains: A, B. The color is kept, and shows once something matches.";
    expect(await run(q, 'representation.color', { target: 'chain Z', color: Red })).toMatchObject({
      ok: true,
      message,
    });
    expect(q.issues.value).toMatchObject([{ code: 'struct.target.nothing', severity: 'warning', message }]);
    expect((await run(q, 'representation.color', { target: 'resn XYZ', color: Red })).message).toBe(
      "'resn XYZ' is nothing in HEME. The color is kept, and shows once something matches.",
    );
  });

  it('what a color came to: the target, its atoms, where', async () => {
    const q = await loaded(await whole());
    expect((await run(q, 'representation.color', { target: 'A:23', color: Red })).message).toBe(
      'Colored A:23, 5 atoms, in HEME',
    );
  });
});

describe('a command that is not there', () => {
  it('a feature brings it: which', async () => {
    const q = await minimal();
    expect(await run(q, 'focus.set', {})).toEqual({
      ok: false,
      code: 'not-found',
      message: `No command "focus.set" here: the feature Focus brings it (import { Focus } from '@molstar/struct-plugin/default'), or use DefaultStructPluginSpec.`,
    });
    expect((await run(q, 'script.run', {})).message).toMatch(
      /^No command "script\.run" here: the extension CommandLanguage brings it \(import \{ CommandLanguage \} from '@molstar\/command-language-extension\/struct-plugin'\)\.$/,
    );
  });

  it('a typo: the nearest', async () => {
    expect((await run(await minimal(), 'representation.colour', {})).message).toBe(
      'No command "representation.colour": did you mean "representation.color"?',
    );
  });
});

describe('data that cannot be read', () => {
  const Words = `The data could not be read as mmCIF: Unexpected token. Expected data_, loop_, or data name. It begins with 'hello <html>'.`;

  it('says why and how it begins; the issues say why too, once', async () => {
    vi.spyOn(console, 'error').mockImplementation(() => {});
    const q = await minimal();
    const r = await run(q, 'data.load-data', { data: 'hello <html>', format: 'mmcif' });
    expect(r.code).toBe('struct.data.unreadable');
    expect(r.message).toBe(Words);
    // the default format: said, where none was given
    const none = await run(q, 'data.load-data', { data: 'hello <html>' });
    expect(none.message).toBe(
      `${Words} mmCIF is what data is read as when no format is given: give format, one of mmcif, pdb, gro.`,
    );
    expect(q.issues.value.map((i) => i.message)).toEqual([
      'The engine reported an error: Unexpected token. Expected data_, loop_, or data name.',
    ]);
    expect(none.code).toBe(r.code);
  });

  it('quotes at most 40 characters of it, no location whole, nothing of a binary file', async () => {
    vi.spyOn(console, 'error').mockImplementation(() => {});
    const q = await minimal();
    const said = async (data: string | Uint8Array) => (await run(q, 'data.load-data', { data, format: 'pdb' })).message;
    expect(await said('x'.repeat(100))).toBe(`The data could not be read as PDB. It begins with '${'x'.repeat(39)}…'.`);
    expect(await said('https://a.test/?key=secret')).not.toContain('secret');
    expect(await said('  ')).toBe('The data could not be read as PDB. It is empty.');
  });

  it('a format another feature reads: which', async () => {
    const r = await run(await minimal(), 'data.load-data', { data: 'x', format: 'sdf' });
    expect(r.code).toBe('struct.data.unknown-format');
    expect(r.message).toMatch(
      /^No reader for format "sdf": the known formats are mmcif, .*\. sdf comes with the feature Trajectory \(import \{ Trajectory \} from '@molstar\/struct-plugin\/default'\)\.$/,
    );
  });
});

it('a canvas that draws nothing is said in the issues', async () => {
  p = await testStructPlugin();
  const { host } = standInCanvasHost();
  const small: CanvasHost = {
    ...host,
    create: (o) => {
      o?.warn?.('<div#app> is 400 × 0 px');
      return host.create(o);
    },
  };
  await p.attachCanvas(small);
  expect(p.issues.value).toMatchObject([{ code: 'struct.view.nothing-drawn', message: '<div#app> is 400 × 0 px' }]);
});
