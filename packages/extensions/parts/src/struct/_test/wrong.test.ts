/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { color, distance, focus, label, type Part, show, structure, type StructureInfo } from '../parts.js';
import { documentOf, keepWritten } from '../scene/to-mvs.js';
import { Page, textCanvas } from './page.js';

// What a page writes a little wrong, or of a file with more in it than a first example (`_spec` §2 to §4): it is drawn,
// or the part alone is refused with what to write.

const Crn = 'https://files.test/crn.cif';

let page: Page | undefined;
textCanvas(beforeEach, afterEach);
afterEach(async () => {
  await page?.close();
  page = undefined;
});
const open = async (...args: Parameters<typeof Page.open>) => (page = await Page.open(...args));
const told = async (...parts: Part[]) =>
  (await page!.show(...parts)).issues.map(({ message, hint }) => (hint ? `${message} | ${hint}` : message));

const atom = (
  rec: string,
  i: number,
  name: string,
  res: string,
  chain: string,
  n: string,
  x: number,
  y: number,
  z = 0,
) =>
  `${rec.padEnd(6)}${`${i}`.padStart(5)}  ${name.padEnd(3)} ${res} ${chain}${n.padStart(4).padEnd(5)}   ${[x, y, z]
    .map((v) => v.toFixed(3).padStart(8))
    .join('')}  1.00 20.00          ${name[0].padStart(2)}`;
/** Two chains of one alanine each, in two copies. */
const Dimer = [
  'HEADER    TEST                                    01-JAN-20   9SYN',
  'REMARK 350 BIOMOLECULE: 1',
  'REMARK 350 APPLY THE FOLLOWING TO CHAINS: A, B',
  ...[1, 2].flatMap((n) =>
    [0, 1, 2].map((i) => {
      const row = [0, 1, 2].map((j) => (i === j ? (n === 2 && i < 2 ? -1 : 1) : 0).toFixed(6).padStart(10)).join('');
      return `REMARK 350   BIOMT${i + 1}   ${n}${row}${(n === 2 && i < 2 ? 40 : 0).toFixed(5).padStart(15)}`;
    }),
  ),
  ...['A', 'B'].flatMap((c, k) => [
    atom('ATOM', 4 * k + 1, 'N', 'ALA', c, '50', 0, 10 * k),
    atom('ATOM', 4 * k + 2, 'CA', 'ALA', c, '50', 1.4, 10 * k),
    atom('ATOM', 4 * k + 3, 'C', 'ALA', c, '50', 2.2, 10 * k + 1.2),
    atom('ATOM', 4 * k + 4, 'O', 'ALA', c, '50', 1.7, 10 * k + 2.3),
  ]),
  'END',
].join('\n');
/** A sugar. */
const Sugar = [
  ...['C1', 'C2', 'C3', 'C4', 'C5', 'O5'].map((name, i) => {
    const a = (i * Math.PI) / 3;
    return atom('HETATM', i + 1, name, 'NAG', 'A', '1', 1.45 * Math.cos(a), 1.45 * Math.sin(a), i % 2 ? 0.25 : -0.25);
  }),
  'END',
].join('\n');

describe('it is drawn', () => {
  it('a label at a word, at a list, at what is around: a position is one row or MolQL', async () => {
    const p = await open();
    const places = [
      'ligand',
      'polymer',
      'all',
      'resi 5',
      [{ residue: 5 }, { residue: 6 }],
      { around: 'ligand', radius: 4 },
    ];
    await p.shown(structure('1cbs', show('cartoon'), ...places.map((w) => label('Here', w))));
    expect(p.primitives('label')).toHaveLength(places.length);
    expect(p.primitives('label')[0].position).toMatchObject({ label_comp_id: 'REA', auth_seq_id: 200 });
  });

  it('a sugar in its symbols, in a structure of its own look too; every color theme by its name', async () => {
    const p = await open();
    await p.shown(structure({ data: Sugar, format: 'pdb' }));
    await p.shown(structure({ data: Sugar, format: 'pdb' }, show('carbohydrate')));
    expect(p.nodes('color')[0].custom!.molstar_color_theme_name).toBe('carbohydrate-symbol');
    const names = ['hydrophobicity', 'molecule-type', 'residue-name', 'illustrative', 'occupancy'];
    for (const theme of names) await p.shown(structure('1cbs', show('cartoon'), color({ theme })));
    expect((p.cells('structure-representation-3d')[0].transform.params as any).colorTheme.name).toBe(names.at(-1));
    expect(await told(structure('1cbs', color({ theme: 'hydrophobicty' })))).toEqual([
      expect.stringContaining("did you mean 'hydrophobicity'?"),
    ]);
  });

  it('residues are those of a list, a range its two ends, a list of places may have texts', async () => {
    const p = await open();
    const count = async (where: Parameters<typeof focus>[0]) => {
      await p.shown(structure('1cbs', show('spacefill', where)));
      const loci = p.cells('structure-component').at(-1)!.obj!.data as { atomicResidueCount: number };
      return loci.atomicResidueCount;
    };
    expect(await count({ residues: [45, 60, 72] })).toBe(3);
    expect(await count({ chain: 'A', residues: { from: 45, to: 60 } })).toBe(16);
    expect(await count({ residues: [45, { from: 50, to: 52 }, '60-61'] })).toBe(6);
    expect(await count(['A:45-60', { residue: 111 }])).toBe(17);
    expect(await count({ residue: '111' as never })).toBe(1);
    // (as a document's rows, which another viewer reads)
    await p.shown(structure('1cbs', show('spacefill', { residues: [45, { from: 50, to: 52 }] })));
    expect(p.nodes('component')[0].params!.selector).toEqual([
      { auth_seq_id: 45 },
      { beg_auth_seq_id: 50, end_auth_seq_id: 52 },
    ]);
  });

  it('a file a visitor picked, bytes and text; an assembly by a number', async () => {
    const p = await open();
    const file = new File([Dimer], 'mine.pdb');
    await p.shown(structure({ data: file }, show('sticks')));
    const [was] = p.structures;
    await p.shown(structure({ data: file }, show('line')));
    expect(p.structures.map((s) => s.id)).toEqual([was.id]);
    await p.shown(structure({ data: new TextEncoder().encode(Dimer).buffer as ArrayBuffer, format: 'pdb' }));
    await p.shown(structure({ entry: '1cbs', assembly_id: 1 }));
    expect(p.nodes('structure')[0].params!.assembly_id).toBe('1');
  });

  it('a place names a structure by its `ref`, all of it too', async () => {
    const p = await open();
    const [left, right] = ['left', 'right'].map((ref) => structure({ entry: '1cbs', ref }, show('cartoon')));
    const at = { structure: 'right', residue: 111 };
    await p.shown(left, right, color('red', at), label('This one', at), show('sticks', { structure: 'left' }));
    const [a, b] = p.nodes('structure').map((n) => JSON.stringify(n));
    expect([a.includes('This one'), b.includes('This one')]).toEqual([false, true]);
    expect([a.includes('ball_and_stick'), b.includes('ball_and_stick')]).toEqual([true, false]);
    expect(await told(left, right, color('red', { structure: 'middle' }))).toEqual([
      "color('red', { structure: 'middle' }): there is no structure 'middle', there is 'left' (1CBS), 'right' (1CBS)",
    ]);
  });

  it('two entries that lie over each other are a hint; what may be placed already is none', async () => {
    const p = await open();
    const r = await p.show(structure('1cbs'), structure('AF-P04637-F1'));
    const over = r.issues.filter((i) => i.code === 'struct.parts.overlap');
    expect(r.ok).toBe(true);
    expect(over).toEqual([expect.objectContaining({ isHint: true, message: expect.stringMatching(/^1CBS and /) })]);
    // one entry twice, a file on an entry, small molecules on a receptor
    const once = structure({ entry: '1cbs', ref: 'b' }, show('sticks', 'ligand'));
    expect((await p.show(structure({ entry: '1cbs', ref: 'a' }), once)).issues).toEqual([]);
    expect((await p.show(structure('1cbs'), structure({ data: Sugar, format: 'pdb' }))).issues).toEqual([]);
    expect((await p.show(structure({ data: Dimer, format: 'pdb' }), structure('1cbs'))).issues).toEqual([]);
  });
});

describe('the part alone is refused, with what to write', () => {
  it('a text that is no place: the line it seems to mean, where that finds something', async () => {
    await open();
    const line = async (text: string) => (await told(structure('1cbs', show('sticks', text))))[0];
    for (const [text, meant] of [
      ['45-60', 'resi 45-60'],
      ['resid 45 to 60', 'resi 45-60'],
      ['A45', 'chain A and resi 45'],
      ['ARG111', 'resn ARG and resi 111'],
      ['ARG 111', 'resn ARG and resi 111'],
      ['R111', 'resi 111'],
      ['A.111.CA', 'chain A and resi 111 and name CA'],
      ['chain a', 'chain A'],
    ])
      expect(await line(text), text).toContain(`Write '${meant}'`);
    expect(await line('pocket')).toContain("words({ name: 'pocket'");
    expect(await line('pocket')).not.toContain('plugin.');
  });

  it('a place with something undefined, no number, no radius: said, and nothing else of the picture goes', async () => {
    const p = await open();
    const issues = await told(
      structure(
        '1cbs',
        show('cartoon', 'polymer'),
        ({ ligands: [, second] }) => show('sticks', { around: second, radius: 4 }),
        show('sticks', { residue: Number.NaN }),
        show('sticks', { residue: [45, 60] } as never),
        show('sticks', { around: 'ligand', radius: -1 }),
      ),
    );
    expect(issues).toEqual([
      expect.stringContaining("What the page looked for is not there. For everything write 'all'"),
      expect.stringContaining('NaN is no number'),
      expect.stringContaining('residues: { from: 45, to: 60 }'),
      expect.stringContaining('radius: -1 is none'),
    ]);
    expect(p.nodes('representation')).toHaveLength(1);
  });

  it('an assembly that is not there names those there are; a wrong type; a file with no atoms', async () => {
    await open();
    expect(await told(structure({ entry: '1cbs', assembly_id: '7' }))).toEqual([
      expect.stringMatching(/no assembly '7' in 1CBS \| There is '1'/),
    ]);
    const typed = await told(structure({ entry: '1cbs', type: 'modle' as never }), structure(Crn));
    expect(typed).toEqual([expect.stringContaining("did you mean 'model'?")]);
    expect(page!.structures.map((s) => s.label)).toEqual(['1CRN']);
    expect(await told(structure({ data: 'garbage', format: 'pdb' }))).toEqual([
      expect.stringContaining('nothing in the file reads as atoms'),
    ]);
    expect(await told(structure({ data: undefined as never, format: 'pdb' }))).toEqual([
      expect.stringContaining('not there yet?'),
    ]);
  });

  it('a type with nothing to draw there is said, never drawn as another', async () => {
    const p = await open();
    expect(await told(structure('1cbs', show('carbohydrate')))).toEqual([expect.stringContaining('no sugar there')]);
    expect(await told(structure('1cbs', show('cartoon', 'ligand')))).toEqual([expect.stringContaining("'sticks'")]);
    expect(p.nodes('representation')).toEqual([]);
  });

  it('what stands in the wrong order says the right one; a theme for a color', async () => {
    await open();
    expect(await told(structure('1cbs', label('ligand', 'Retinoic acid')))).toEqual([
      expect.stringContaining("Write: label('Retinoic acid', 'ligand')"),
    ]);
    expect(await told(structure('1cbs', color('hydrophobicity')))).toEqual([
      expect.stringContaining("{ theme: 'hydrophobicity' }"),
    ]);
  });

  it('a function with nothing to say is no issue, one that only reads what was loaded too; a promise is', async () => {
    await open();
    const said = (f: unknown) => told(structure('1cbs', f as Part));
    let chains = 0;
    expect(
      await said((s: StructureInfo) => {
        chains = s.chains.length;
      }),
    ).toEqual([]);
    expect(chains).toBe(1);
    expect(await said(async () => show('sticks'))).toEqual([expect.stringContaining('await')]);
    expect(await said(({ ligands: [, second] }: StructureInfo) => second && focus(second))).toEqual([]);
  });

  it('an atom in two chains names them; a copy that is not there names those there are', async () => {
    const p = await open();
    const dimer = (...parts: Part[]) => structure({ data: Dimer, format: 'pdb' }, show('sticks'), ...parts);
    const at = (more: object) => ({ residue: 50, atom: 'CA', ...more });
    expect(await told(dimer(distance(at({}), at({ chain: 'B' }))))).toEqual([
      expect.stringMatching(/chain A ALA 50 CA, chain B ALA 50 CA\. Name one: \{ chain: 'A', residue/),
    ]);
    const [message] = await told(dimer(label('Here', at({ copy: '2' }))));
    expect(message).toMatch(/there is no copy '2' in 9SYN \| Its copies are 'ASM-1', 'ASM-2'/);
    let copies: readonly string[] = [];
    await p.shown(
      dimer(
        (s) => ((copies = s.copies), distance(at({ chain: 'A', copy: 'ASM-1' }), at({ chain: 'A', copy: 'ASM-2' }))),
      ),
    );
    expect(copies).toEqual(['ASM-1', 'ASM-2']);
  });

  it("a theme's params: its own names, a color by its name", async () => {
    const p = await open();
    const uniform = (params: object) =>
      structure('1cbs', show('cartoon', 'polymer', { color: { theme: 'uniform', params } }));
    expect(await told(uniform({ colour: 5 }))).toEqual([expect.stringContaining("has no 'colour'")]);
    await p.shown(uniform({ value: 'red' }));
    expect(p.nodes('color')[0].custom!.molstar_color_theme_params.value).toBe(0xff0000);
  });

  it("a theme's values are read by its own definitions, and nothing else of the picture goes", async () => {
    const p = await open();
    const said = async (theme: string, params: unknown, type: 'cartoon' | 'sticks' = 'cartoon') => {
      const issues = await told(structure('1cbs', show(type), color({ theme, params } as never)));
      expect(p.cells('structure-representation-3d').map((c) => c.status)).toEqual(['ok']);
      return issues;
    };
    const colors = () => p.cells('structure-representation-3d')[0].transform.params as any;
    for (const [theme, params, message] of [
      ['uncertainty', { domain: 5 }, /domain: 5 is none: two numbers/],
      ['uncertainty', { domain: [0, 'x'] }, /domain/],
      ['uncertainty', { list: 'nope' }, /list: 'nope' is none: a list of colors/],
      ['uniform', { value: {} }, /value: {} is none: a color/],
      ['uniform', { value: 'nope' }, /value: 'nope' is none/],
      ['uniform', { saturation: 'x' }, /saturation: 'x' is none: a number from -6 to 6/],
      ['chain-id', { palette: 'x' }, /palette: 'x' is none: 'default', 'colorblind'/],
      ['chain-id', 5, /params: 5 is none/],
      ['element-symbol', { carbonColor: 'nope' }, /carbonColor: 'nope' is none: one of .*or a color/],
      ['element-symbol', { carbonColor: { name: 'uniform', params: { value: 'nope' } } }, /carbonColor.params.value/],
    ] as const)
      expect(await said(theme, params), JSON.stringify(params)).toEqual([expect.stringMatching(message)]);
    // what an agent means
    expect(await said('uncertainty', { domain: [10, 40], list: ['white', 'teal'] })).toEqual([]);
    expect(await said('uncertainty', { list: 'viridis' })).toEqual([]);
    expect(await said('chain-id', { palette: ['teal', '#ff8800'] })).toEqual([]);
    expect(colors().colorTheme.params.palette.params.list.colors).toEqual([0x008080, 0xff8800]);
    expect(await said('element-symbol', { carbonColor: 'chain-id' }, 'sticks')).toEqual([]);
    expect(await said('element-symbol', { carbonColor: 'red' }, 'sticks')).toEqual([]);
    expect(colors().colorTheme.params.carbonColor).toMatchObject({ name: 'uniform', params: { value: 0xff0000 } });
  });

  it('what throws while one part is made refuses that part, by its line', async () => {
    const p = await open();
    const { themes, registry } = p.plugin.host.engine.representation.structure;
    const uniform = themes.colorThemeRegistry.get('uniform');
    const thrower = {
      ...uniform,
      name: 'throws',
      factory: () => {
        throw new Error('no such luck');
      },
    }; // prettier-ignore
    themes.colorThemeRegistry.add(thrower as never);
    const picture = [show('cartoon', 'polymer'), show('sticks', 'ligand')];
    const broken = color({ theme: 'throws' }, 'ligand');
    expect(await told(structure('1cbs', ...picture, broken))).toEqual([
      "color({ theme: 'throws' }, 'ligand'): the theme 'throws' cannot be made: no such luck",
    ]);
    expect(p.cells('structure-representation-3d').map((c) => c.status)).toEqual(['ok', 'ok']);
    // the engine's own work, on a representation
    const line = registry.get('line');
    const { factory } = line;
    try {
      (line as { factory: unknown }).factory = () => {
        throw new Error('no lines today');
      };
      expect(await told(structure('1cbs', ...picture, show('line', 'resi 111'), label('Here', 'resi 111')))).toEqual([
        expect.stringMatching(/^show\('line', 'resi 111'\): .*no lines today/),
      ]);
    } finally {
      (line as { factory: unknown }).factory = factory;
    }
    expect(p.primitives('label')).toHaveLength(1);
    expect(p.cells('structure-representation-3d').filter((c) => c.status === 'ok')).toHaveLength(2);
  });

  it('a list with one that is not there: told, the rest is drawn', async () => {
    const p = await open();
    const line = "show('sticks', { residues: [111,999] })";
    expect(await told(structure('1cbs', show('sticks', { residues: [111, 999] })))).toEqual([
      `${line}: residue 999 is not in 1CBS; the rest is as said`,
    ]);
    expect(p.cells('structure-representation-3d')).toHaveLength(1);
    expect(await told(structure('1cbs', show('sticks', [{ residue: 111 }, { residue: 999 }])))).toEqual([
      expect.stringContaining('{ residue: 999 } is not in 1CBS'),
    ]);
    // beside two structures it is there if one has it
    const two = [structure('1cbs', show('cartoon')), structure(Crn, show('cartoon'))];
    expect(await told(...two, color('red', { residues: [5, 111] }))).toEqual([]);
    expect(await told(...two, color('red', { residues: [5, 999] }))).toEqual([
      expect.stringContaining('residue 999 is not in'),
    ]);
  });

  it('a side that is no direction is said; written out without it', async () => {
    const p = await open();
    for (const from of [
      'front',
      5,
      [0, 0],
      [0, 0, 0],
      ['x', 0, 1],
      [Number.NaN, 0, 1],
      [Number.POSITIVE_INFINITY, 0, 1],
    ]) {
      const at = focus('ligand', { radius: 0, from: from as never });
      expect(await told(structure('1cbs', at)), String(from)).toEqual([expect.stringMatching(/from: .* is no side/)]);
      expect(p.nodes('focus')[0].params).toBeUndefined();
    }
    await p.shown(structure('1cbs', focus('ligand', { radius: 0, from: [0, 0, 1] })));
    expect(p.nodes('focus')[0].params).toEqual({ direction: [0, 0, -1] });
  });

  it('several residues with spaces, a file for a structure, a theme for the carbons: the line to write', async () => {
    await open();
    const line = async (...parts: Part[]) => (await told(structure('1cbs', ...parts)))[0];
    expect(await line(show('sticks', 'resi 111 132'))).toContain("Write 'resi 111+132'");
    expect(await line(show('sticks', 'resid 111 132 134'))).toContain("Write 'resi 111+132+134'");
    expect(() => structure(new File([Dimer], 'x.pdb') as never)).toThrow('structure({ data: file })');
    for (const carbons of ['nope', { theme: 'chain-id' }])
      expect(await line(show('sticks', 'ligand', { carbons } as never))).toContain("it takes one color, 'teal'");
  });

  it('a file that failed is not told again as another’s', async () => {
    await open();
    expect(await told(structure('https://files.test/gone.cif'))).toEqual([expect.stringContaining('gone.cif')]);
    expect(await told(structure('https://files.test/lost.cif'))).toEqual([expect.stringContaining('lost.cif')]);
  });
});

describe('written out', () => {
  it('is what is shown, with what it cannot say and nothing else', async () => {
    const p = await open();
    const lost = async (...parts: Part[]) => {
      await p.shown(...parts);
      return documentOf(p.plugin).lost;
    };
    expect(await lost(structure('1cbs', show('cartoon')))).toEqual([]);
    expect(await lost(structure('1cbs', focus('ligand')))).toEqual([expect.stringContaining('draws around')]);
    expect(await lost(structure('1cbs', focus('ligand', { radius: 0 })))).toEqual([
      expect.stringContaining('How near'),
    ]);
    keepWritten(p.plugin, { nodes: [{ kind: 'download', params: { url: './crn.cif' } }] });
    expect(documentOf(p.plugin).lost).toEqual([expect.stringContaining("'./crn.cif'")]);
  });

  it('holds no password, and says so; a key is kept, and said', async () => {
    const p = await open();
    const url = 'https://p.test/a.cif?u=https%3A%2F%2Fme%3AP4SS%40b.test%2Fx&token=T0K';
    keepWritten(p.plugin, { nodes: [{ kind: 'download', params: { url } }] });
    const { data, lost } = documentOf(p.plugin);
    expect(JSON.stringify(data)).not.toContain('P4SS');
    expect(JSON.stringify(data)).toContain('token=T0K');
    expect(lost).toEqual([expect.stringMatching(/password.*left out/), expect.stringMatching(/key.*whoever has/)]);
    expect(lost.join()).not.toMatch(/P4SS|T0K/);
  });
});
