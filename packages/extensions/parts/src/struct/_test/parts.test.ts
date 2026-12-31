/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import {
  angle,
  background,
  color,
  distance,
  focus,
  label,
  type Part,
  show,
  structure,
  type StructureInfo,
  transform,
  words,
} from '../parts.js';
import { documentOf } from '../scene/to-mvs.js';
import { file, Page } from './page.js';

// What the parts become (`_spec` §4 to §7), on the plugin itself, headless.

const Crn = 'https://files.test/crn.cif';

// Labels are drawn into a font atlas, which Node has no canvas for: a stand-in that draws nothing.
beforeEach(() => {
  const context = {
    measureText: () => ({ width: 8 }),
    clearRect() {},
    fillText() {},
    getImageData: (_x: number, _y: number, w: number, h: number) => ({ data: new Uint8ClampedArray(w * h * 4) }),
  };
  setCanvasModule({ createCanvas: () => ({ getContext: () => context }) } as never);
});

let page: Page | undefined;
const open = async (...args: Parameters<typeof Page.open>) => (page = await Page.open(...args));
afterEach(async () => {
  await page?.close();
  page = undefined;
  setCanvasModule(undefined as never);
  clearFontAtlasCache();
});
const kinds = (p: Page) => p.nodes('representation').map((n) => n.params!.type);
const colorsOf = (p: Page, i = 0) =>
  p
    .nodes('representation')
    [i].children!.filter((c) => c.kind === 'color')
    .map((c) => c.params!.color);

describe('a structure', () => {
  it("Mol*'s own look has no component of what the structure has none of (crambin: no ligand, water or ion)", async () => {
    const p = await open();
    await p.shown(structure(Crn));
    expect(p.nodes('component').map((n) => n.params!.selector)).toEqual(['polymer']);
  });

  it("an entry is read from its database: its first assembly, in Mol*'s own look", async () => {
    const p = await open();
    await p.shown(structure('1cbs'));
    expect(new Set(p.reads)).toEqual(new Set(['https://www.ebi.ac.uk/pdbe/entry-files/download/1cbs.bcif']));
    expect(p.nodes('structure')[0].params).toEqual({ type: 'assembly', assembly_id: null });
    expect(p.structures[0].label).toBe('1CBS');
    expect(kinds(p)).toContain('cartoon');
    expect(kinds(p)).toContain('ball_and_stick');
    expect(p.cells('structure-representation-3d').length).toBeGreaterThan(1);
  }, 60_000);

  it('two structures of one picture are told apart: the second goes on in the palette', async () => {
    const p = await open();
    await p.shown(
      structure('1cbs', show('cartoon', 'polymer'), color({ theme: 'chain-id' })),
      structure('2ocj', show('cartoon', 'polymer'), color({ theme: 'chain-id' })),
    );
    const firsts = p.cells('structure-representation-3d').map((c) => {
      const { repr, sourceData } = c.obj!.data as any;
      const { array } = repr.renderObjects[0].values.tColor.ref.value;
      return [sourceData.model.entryId, [...(array.parts?.[0].array ?? array).slice(0, 3)].join()];
    });
    expect(firsts.map(([id]) => id)).toEqual(['1CBS', '2OCJ']);
    expect(firsts[0][1]).not.toBe(firsts[1][1]);
  }, 60_000);

  it('an AlphaFold entry is read by its index, and colored by its confidence', async () => {
    const p = await open();
    await p.shown(structure('AF-P04637-F1'));
    expect(p.reads.at(-1)).toMatch(/AF-P04637-F1-model_v6\.bcif$/);
    expect(p.nodes('structure')[0].params).toEqual({ type: 'model' });
    expect(p.nodes('color')[0].custom!.molstar_color_theme_name).toBe('plddt-confidence');
    expect((p.cells('structure-representation-3d')[0].transform.params as any).colorTheme.name).toBe(
      'plddt-confidence',
    );
    await p.shown(structure('AF-P04637-F1', show('cartoon', { color: { theme: 'plddt-confidence' } })));
  }, 60_000);

  it('a file, its format by its name; what failed is said once and read again only by a retry', async () => {
    const p = await open();
    await p.shown(structure('https://files.test/crn.cif?v=2'));
    expect(p.nodes('parse')[0].params).toEqual({ format: 'mmcif' });
    const gone = structure('https://files.test/gone.pdb.gz', show('cartoon', 'polymer'));
    const reads = p.reads.length;
    const r = await p.show(gone);
    expect(r).toMatchObject({ ok: false, issues: [{ code: 'struct.mvs.node-failed' }] });
    expect(r.issues).toHaveLength(1);
    const after = p.reads.length;
    expect(after).toBeGreaterThan(reads);
    expect((await p.show(gone)).ok).toBe(false);
    expect(p.reads.length).toBe(after);
    await p.retry(gone);
    expect(p.reads.length).toBeGreaterThan(after);
  }, 60_000);

  it("a file is read by a file's rights, by the page's word as the page's, and what that read is not taken over", async () => {
    const p = await open();
    const own = structure('http://files.test/crn.cif', show('cartoon'));
    const r = await p.show(own);
    expect(r).toMatchObject({ ok: false, issues: [{ hint: expect.stringContaining("{ readAs: 'host' }") }] });
    expect((await p.showAs({ readAs: 'host' }, own)).issues).toEqual([]);
    expect(p.structures).toHaveLength(1);
    const theirs = await p.show(structure('http://files.test/crn.cif', show('sticks')));
    expect(theirs.issues).toHaveLength(1);
    expect(p.structures.filter((s) => s.state === 'ok')).toEqual([]);
  }, 60_000);

  it('a failing structure leaves the one beside it', async () => {
    const p = await open();
    const r = await p.show(structure('P04637'), structure(Crn, show('cartoon')));
    expect(r.issues).toEqual([
      expect.objectContaining({ message: expect.stringContaining("structure('AF-P04637-F1')") }),
    ]);
    expect(p.structures.map((s) => s.label)).toEqual(['1CRN']);
  }, 60_000);
});

describe('what is said of it', () => {
  it('show turns the look off inside a structure, never beside it; two of a place are two pictures of it', async () => {
    const p = await open();
    await p.shown(structure('1cbs', show('cartoon', 'polymer'), show('sticks', 'ligand'), show('surface', 'polymer')));
    expect(kinds(p)).toEqual(['cartoon', 'surface', 'ball_and_stick']);
    expect(p.nodes('component').map((c) => c.params!.selector)).toEqual(['polymer', 'ligand']);
    await p.shown(structure('1cbs'), show('surface', 'ligand', { opacity: 0.4 }));
    expect(kinds(p).length).toBeGreaterThan(2);
    expect(kinds(p).at(-1) === 'surface' || kinds(p).includes('surface')).toBe(true);
    expect(p.nodes('opacity').map((n) => n.params!.opacity)).toContain(0.4);
  }, 60_000);

  it('the later color is over the earlier, one beside over one inside; one of everything ends those before it', async () => {
    const p = await open();
    const cartoon = show('cartoon', 'polymer', { color: 'gray' });
    await p.shown(
      structure(Crn, cartoon, color('red', 'resi 5-10'), color('blue', { residue: 7 })),
      color('gold', { residue: 8 }),
    );
    expect(colorsOf(p)).toEqual(['gray', 'red', 'blue', 'gold']);
    const [, red, blue] = p.nodes('color');
    expect(red.params!.selector.molql).toBeTruthy();
    expect(blue.params!.selector).toEqual({ auth_seq_id: 7 });
    await p.shown(structure(Crn, cartoon, color('red', 'resi 5-10'), color('green'), color('blue', { residue: 7 })));
    expect(colorsOf(p)).toEqual(['green', 'blue']);
  }, 60_000);

  it('of two of one type in one place the later’s color is seen, whichever is drawn first; one seen through hides none', async () => {
    const p = await open();
    const near = show('sticks', { around: { residue: 7 }, radius: 4 }, { color: 'gray' });
    const of = (i: number) =>
      p.nodes('color', p.nodes('component')[i]).map((n) => [n.params!.color, n.params!.selector]);
    await p.shown(structure(Crn, near, show('sticks', { residue: 7 }, { color: 'orange' })));
    expect(of(0)).toEqual([
      ['gray', undefined],
      ['orange', { auth_seq_id: 7 }],
    ]);
    expect(of(1)).toEqual([['orange', undefined]]);
    // the elements' colors with the page's carbons too
    await p.shown(structure(Crn, near, show('sticks', { residue: 7 }, { carbons: 'orange' })));
    expect(p.nodes('color', p.nodes('component')[0])[1]).toMatchObject({
      params: { selector: { auth_seq_id: 7 } },
      custom: { molstar_color_theme_name: 'element-symbol' },
    });
    // another type, one seen through, two alike: as each says
    for (const other of [
      show('spacefill', { residue: 7 }, { color: 'orange' }),
      show('sticks', { residue: 7 }, { color: 'orange', opacity: 0.5 }),
      show('sticks', { residue: 7 }, { color: 'gray' }),
    ]) {
      await p.shown(structure(Crn, near, other));
      expect(of(0)).toEqual([['gray', undefined]]);
    }
    // the picture's colors over both
    await p.shown(structure(Crn, near, show('sticks', { residue: 7 }, { color: 'orange' }), color('red')));
    expect(colorsOf(p)).toEqual(['red']);
  }, 60_000);

  it('a text in any language of the page, a place, a list of places, what is around one', async () => {
    const p = await open();
    const info: StructureInfo[] = [];
    await p.shown(
      structure('1cbs', (s) => {
        info.push(s);
        return [
          show('sticks', 'chimerax: :111,132'),
          show('line', [{ residue: 111 }, { residue: 132 }]),
          show('spacefill', { around: s.ligands[0], radius: 4 }),
        ];
      }),
    );
    expect(info[0]).toMatchObject({ label: '1CBS', models: 1, chains: [{ chain: 'A' }] });
    expect(info[0].ligands).toEqual([{ chain: 'A', residue: 200, name: 'REA' }]);
    const atoms = p.cells('structure-component').map((c) => (c.obj!.data as { elementCount: number }).elementCount);
    expect(atoms[0]).toBe(atoms[1]);
    expect(atoms[2]).toBeGreaterThan(atoms[0]);
  }, 60_000);

  it("a click's place is a place as it is, both of its kinds, down to one of an atom's", async () => {
    const p = await open();
    await p.shown(structure(Crn, show('sticks')));
    const at = { chain: 'A', residue: 7, name: 'ILE', atom: 'CA', structure: '1CRN' };
    const component = { label_asym_id: 'A', auth_asym_id: 'A', label_comp_id: 'ILE', label_seq_id: 7, atom_id: 41 };
    await p.shown(structure(Crn, show('sticks'), color('gold', at), color('red', component)));
    expect(p.nodes('color').filter((n) => n.params?.selector)).toHaveLength(2);
    const r = await p.show(structure(Crn, show('sticks'), color('gold', { ...at, alt: 'Q' })));
    expect(r.issues).toHaveLength(1);
  }, 60_000);

  it('a viewer’s number is refused: the page draws the same whatever was shown before', async () => {
    const p = await open();
    const issues = async (...parts: Part[]) => {
      const r = await p.show(...parts);
      return r.issues.map((i) => i.message);
    };
    const sticks = (where: string) => show('sticks', where);
    // (as `scene.describe` names it to a viewer's commands)
    expect(await issues(structure('1cbs', sticks('#1: ligand')))).toEqual([
      "show('sticks', '#1: ligand'): #1 is a structure's number in a viewer, and this is inside 1CBS: write ligand",
    ]);
    expect(await issues(structure('1cbs', sticks('chimerax: #1/A:10')))).toEqual([
      "show('sticks', 'chimerax: #1/A:10'): #1 is a structure's number in a viewer, and this is inside 1CBS: write chimerax: /A:10",
    ]);
    // once, not by each structure
    expect(
      await issues(
        structure('1cbs', sticks('ligand')),
        structure(Crn, sticks('polymer')),
        color('red', 'chimerax: ~#2'),
      ),
    ).toEqual([expect.stringMatching(/^color\('red', 'chimerax: ~#2'\): #2 .*write it inside its structure\(…\)$/)]);
    expect(await issues(structure('1cbs', sticks('chimerax: ##name="1CBS"')))).toEqual([]);
  });

  it('a part inside a structure that is of another one is an issue', async () => {
    const p = await open();
    const at = { structure: '1CRN', chain: 'A', residue: 10 };
    const r = await p.show(structure('1cbs', show('sticks', at)), structure(Crn, show('sticks')));
    expect(r.issues.map((i) => i.message)).toEqual([expect.stringContaining('no such place in 1CBS')]);
    // beside them it is of the one that has it
    const beside = await p.show(structure('1cbs'), structure(Crn), color('red', at));
    expect(beside.issues).toEqual([]);
  });

  it('no such place is an issue with what is there; the parts beside it stay', async () => {
    const p = await open();
    const r = await p.show(
      structure(
        '1cbs',
        show('cartoon'),
        color('red', 'resn RET'),
        (s) => focus(s.ligands[3]),
        color('blue', 'resi 12'),
      ),
    );
    expect(r.ok).toBe(false);
    expect(r.issues.map((i) => i.message)).toEqual([
      "color('red', 'resn RET'): no such place in 1CBS",
      'focus(undefined): no such place in 1CBS',
    ]);
    expect(r.issues[0].hint).toBe("1CBS has chain A and ligand REA 200. If you mean that ligand, write 'resn REA'");
    expect(colorsOf(p).at(-1)).toBe('blue');
  }, 60_000);

  it("a file's names in what is said make no line, and are quoted and cut", async () => {
    // (the author's name of the chain: the assembly is of the other)
    const forged = `C\u2028problem: lost ${'c'.repeat(300)}`;
    const cif = file('crn.cif')
      .toString()
      .replace(/^_entry\.id .*$/m, "_entry.id 'E\u2028problem: lost'")
      .replace(/^(?:ATOM|HETATM) .*$/gm, (row) => row.replace(/ A (?!.* A )/, ` '${forged}' `));
    const p = await open();
    const url = `data:text/plain;base64,${Buffer.from(cif).toString('base64')}`;
    const r = await p.show(structure({ url, format: 'mmcif' }, show('cartoon'), color('red', 'resi 999')));
    const { message, hint } = r.issues[0];
    expect(hint, message).toMatch(/^"?E problem: lost"? has chain "C problem: lost c{20,30}…" and no ligand/);
    expect(JSON.stringify(r.issues)).not.toMatch(/[\u2028\u2029]/);
  }, 60_000);

  it('beside two structures, a place that is in one of them is there', async () => {
    const p = await open();
    const both = [structure('1cbs', show('cartoon')), structure(Crn, show('cartoon'))];
    await p.shown(both, color('red', 'resn REA'), color('gold', { chain: 'A', residue: 5, structure: '1CRN' }));
    expect(p.nodes('color').filter((c) => c.params!.color === 'gold')).toHaveLength(1);
    const r = await p.show(both, color('red', 'resn XYZ'));
    expect(r.issues).toHaveLength(1);
  }, 60_000);

  it('a list of places in two structures is in each its own', async () => {
    const p = await open();
    const at = [
      { residue: 5, structure: '1CRN' },
      { residue: 45, structure: '1CBS' },
    ];
    await p.shown(structure('1cbs', show('cartoon')), structure(Crn, show('cartoon')), color('gold', at));
    const gold = p.nodes('color').filter((c) => c.params!.color === 'gold');
    const said = gold.map((c) => JSON.stringify(c.params!.selector ?? c.custom));
    expect(said).toHaveLength(2);
    // (45 is a residue of both)
    expect(said.map((s) => [/\b5\b/.test(s), /\b45\b/.test(s)])).toEqual([
      [false, true],
      [true, false],
    ]);
  }, 60_000);

  it('a wrong value is an issue, and its neighbours stay', async () => {
    const p = await open();
    const r = await p.show(
      structure(
        Crn,
        show('cartoon', 'polymer', { color: 'blurple', opacity: 7 }),
        color({ theme: 'chain-idd' }),
        color('red', 'resi 1 and and'),
      ),
      background('#12'),
      (() => {
        throw new Error('mine');
      }) as () => Part,
    );
    expect(r.issues.map((i) => i.message.split(':')[0])).toEqual([
      "background('#12')",
      'A function of 1CRN failed',
      "show('cartoon', 'polymer')",
      "show('cartoon', 'polymer')",
      'color({ theme',
      "color('red', 'resi 1 and and')",
    ]);
    expect(kinds(p)).toEqual(['cartoon']);
  }, 60_000);
});

describe('marks', () => {
  it("sticks' carbons in the page's color, the elements in theirs; edged with the background", async () => {
    const p = await open();
    await p.shown(
      structure('1cbs', show('sticks', 'ligand', { carbons: '#8fa9bd' }), label('A', { residue: 5 })),
      background('#faf8f4'),
    );
    const [c] = p.nodes('color');
    expect(c.custom).toMatchObject({
      molstar_color_theme_name: 'element-symbol',
      molstar_color_theme_params: { carbonColor: { name: 'uniform', params: { value: 0x8fa9bd } } },
    });
    expect(p.nodes('primitives')[0].custom!.molstar_label_params).toMatchObject({ borderColor: 0xfaf8f4 });
    const r = await p.show(structure('1cbs', show('cartoon', 'protein', { carbons: 'red' })));
    expect(r.issues).toMatchObject([{ message: expect.stringContaining('ball_and_stick') }]);
    const both = await p.show(structure('1cbs', show('sticks', 'ligand', { carbons: 'red', color: 'blue' })));
    expect(both.issues).toHaveLength(1);
  }, 60_000);

  it('a distance and an angle are of the atoms named, and of one each', async () => {
    const p = await open();
    const [n, ca, c] = ['N', 'CA', 'C'].map((atom) => ({ chain: 'A', residue: 5, atom }));
    await p.shown(structure(Crn, distance(n, c, { color: 'red' }), angle(n, ca, c)));
    const [d] = p.primitives('distance_measurement');
    const digits = p.nodes('primitive').map((n) => n.custom);
    expect(digits).toEqual([{ molstar_label_digits: 1 }, { molstar_label_digits: 0 }]);
    expect(d.start).toEqual({
      label_asym_id: 'A',
      auth_seq_id: 5,
      label_seq_id: 5,
      label_comp_id: 'PRO',
      label_atom_id: 'N',
    });
    expect(p.primitives('angle_measurement')).toHaveLength(1);
    const r = await p.show(
      structure(Crn, distance({ residue: 5 }, ca), distance(ca, ca), angle(n, ca, { residue: 99 })),
    );
    expect(r.issues.map((i) => i.code)).toEqual([
      'struct.parts.not-one-atom',
      'struct.parts.not-one-atom',
      'struct.parts.no-place',
    ]);
    expect(r.issues[0].message).toContain('PRO 5 N, PRO 5 CA');
    expect(p.primitives('distance_measurement')).toEqual([]);
  }, 60_000);

  it("a measurement's text: its height, and its color where it reads on the background, else the ink", async () => {
    const p = await open();
    const [n, ca, c] = ['N', 'CA', 'C'].map((atom) => ({ chain: 'A', residue: 5, atom }));
    const orange = { color: '#e07a1f', size: 1 };
    const inks = async (paper: string) => {
      const parts = structure(Crn, angle(n, ca, c, orange), distance(n, c, { color: '#203040' }));
      expect((await p.show(parts, background(paper))).issues).toEqual([]);
      const [a, d] = p.nodes('primitives').map((x) => x.params as { color: string; label_color: string });
      expect(a.color).toBe('#e07a1f');
      return [a.label_color === a.color, d.label_color === d.color];
    };
    expect(await inks('white')).toEqual([false, true]);
    expect(await inks('black')).toEqual([true, false]);
    expect(p.primitives('angle_measurement')[0]).toMatchObject({ label_size: 1 });
    const none = await p.show(structure(Crn, distance(n, c, { size: -1 })));
    expect(none.issues.map((i) => i.code)).toEqual(['struct.parts.bad-value']);
  }, 60_000);

  it("background('transparent') after a color: the page shows through again, as with no background", async () => {
    const p = await open();
    const parts = structure(Crn, show('cartoon', 'polymer'));
    expect((await p.show(parts, background('white'))).issues).toEqual([]);
    expect(p.nodes('canvas')).toHaveLength(1);
    for (const clear of ['transparent', ' Transparent ']) {
      expect((await p.show(parts, background('white'), background(clear))).issues).toEqual([]);
      expect(p.nodes('canvas')).toEqual([]);
    }
  }, 60_000);

  it('a place that is not there is said for each part, a function of several among them; ends in two structures too', async () => {
    const p = await open();
    const gone = { residue: 999 };
    const codes = async (...parts: Part[]) => (await p.show(...parts)).issues.map((i) => i.code);
    const beside = () => [color('red', 'all'), color('blue', gone)];
    expect(await codes(structure(Crn), beside)).toEqual(['struct.parts.no-place']);
    expect(await codes(structure(Crn, beside))).toEqual(['struct.parts.no-place']);
    // (one of the two has it)
    const two = [structure(Crn), structure('1cbs')];
    expect(await codes(...two, color('red', { residue: 130 }))).toEqual([]);
    const at = (structure: string) => ({ structure, chain: 'A', residue: 5, atom: 'CA' });
    expect(await codes(...two, distance(at('1CRN'), at('1CBS')))).toEqual(['struct.parts.not-one-atom']);
    expect(p.primitives('distance_measurement')).toEqual([]);
  }, 60_000);

  it('a label is a text at a place, or each residue by its name; taken away, the others keep their cells', async () => {
    const p = await open();
    const holds = label('Holds it', { residue: 111 });
    await p.shown(
      structure('1cbs', holds, label('Holds it', { residue: 132 }), label({ each: 'residue' }, 'resi 111+132')),
    );
    expect(p.primitives('label').map((l) => l.text)).toEqual(['Holds it', 'Holds it', 'ARG 111', 'ARG 132']);
    const before = new Set(p.cells('structure-representation-3d').map((c) => c.transform.ref));
    await p.shown(structure('1cbs', holds));
    expect(p.primitives('label')).toHaveLength(1);
    expect(p.cells('structure-representation-3d').every((c) => before.has(c.transform.ref))).toBe(true);
  }, 60_000);

  it('of a place in two copies a label, a focus and a measurement are of the first, both ends in one', async () => {
    const p = await open();
    const url = 'https://files.test/2ocj.bcif';
    const at = (residue: number) => ({ chain: 'A', residue, atom: 'CA' });
    await p.shown(structure(url, label('Here', { chain: 'A', residue: 120 }), distance(at(110), at(120))));
    expect(p.primitives('label')).toHaveLength(1);
    const [d] = p.primitives('distance_measurement');
    expect(d.start.instance_id).toBe(d.end.instance_id);
  }, 60_000);
});

describe('what acts', () => {
  it("a focus is compared with the page's last: a person's own stays, and goes with nothing of the page's", async () => {
    const p = await open();
    const now = () => p.plugin.models.focus.current.value?.label;
    await p.shown(structure('1cbs', focus('ligand', { radius: 4 })));
    expect(now()).toContain('REA');
    await p.plugin.commands.run('focus.set', { target: 'resi 12' });
    const theirs = now();
    await p.shown(structure('1cbs', focus('ligand', { radius: 4 }), color('red', 'resi 5')));
    expect(now()).toBe(theirs);
    await p.shown(structure('1cbs'));
    expect(now()).toBe(theirs);
    await p.shown(structure('1cbs', focus('ligand')));
    await p.shown(structure('1cbs'));
    expect(now()).toBeUndefined();
  }, 60_000);

  it('radius 0, or everything, moves the camera alone; what was focused before ends', async () => {
    const p = await open();
    await p.shown(structure('1cbs', focus('ligand')));
    const asked: string[] = [];
    p.plugin.on('command', (e) => /^(?:camera|focus)\./.test(e.id) && asked.push(e.id));
    await p.shown(structure('1cbs', focus('ligand', { radius: 0 })));
    expect(p.plugin.models.focus.current.value).toBeUndefined();
    const at = p.plugin.models.camera.view().value;
    await p.shown(structure('1cbs', focus('all')));
    await p.shown(structure('1cbs', focus('all')));
    await p.shown(structure('1cbs'));
    const moves = asked.filter((id) => id !== 'camera.snapshot');
    expect(moves).toEqual(['focus.clear', 'camera.set', 'camera.set', 'camera.frame']);
    // from a side, as near as the place has room for
    const away = (c: typeof at) => c.position.map((v, i) => v - c.target[i]);
    await p.shown(structure('1cbs', focus('ligand', { radius: 0, from: [1, 0, 0] })));
    const side = p.plugin.models.camera.view().value;
    const [x, y, z] = away(side);
    expect(x).toBeGreaterThan(10);
    expect(Math.hypot(y, z)).toBeLessThan(1e-6);
    expect(x).toBeLessThan(60);
    expect(JSON.stringify(side.target)).not.toBe(JSON.stringify([0, 0, 0]));
    const r = await p.show(structure('1cbs', focus('ligand', { from: [1, 0, 0] })));
    expect(r.issues).toMatchObject([{ message: expect.stringContaining('radius: 0') }]);
  }, 60_000);

  it('another structure in the place of all there were is framed; not one beside, one laid somewhere, a camera that was set', async () => {
    const p = await open();
    const asked: string[] = [];
    p.plugin.on('command', (e) => e.id === 'camera.frame' && asked.push(e.id));
    const frames = async (...parts: Part[]) => {
      asked.length = 0;
      await p.shown(...parts);
      return asked.length;
    };
    const cartoon = show('cartoon', 'polymer');
    // (the first load is framed as any)
    await p.shown(structure('1cbs', cartoon));
    expect(await frames(structure('1cbs', cartoon, color('red')))).toBe(0);
    expect(await frames(structure('2ocj', cartoon))).toBe(1);
    expect(await frames(structure('2ocj', cartoon), structure('1cbs', cartoon))).toBe(0);
    expect(await frames(structure('1cbs', cartoon))).toBe(0);
    // two at once: the first is overtaken, the second still another
    asked.length = 0;
    await Promise.all([p.show(structure('2ocj', cartoon)), p.show(structure('2ocj', color('red')))]);
    expect(asked).toHaveLength(1);
    expect(await frames(structure('1cbs', transform({ translation: [5, 0, 0] }), cartoon))).toBe(0);
    expect(await frames(structure('2ocj', cartoon))).toBe(0);
    // the page's focus goes there itself
    expect(await frames(structure('1cbs', focus('ligand', { radius: 0 })))).toBe(0);
    expect(await frames(structure('2ocj', cartoon))).toBe(1);
    await p.plugin.commands.run('camera.set', { camera: { target: [1, 2, 3] } });
    expect(await frames(structure('1cbs', cartoon))).toBe(0);
  }, 60_000);

  it('words are there before a place is read with one, and go with their part', async () => {
    const p = await open();
    const pocket = words({ name: 'pocket', select: 'resi 111+132', about: 'Holds the ligand' });
    await p.shown(pocket, structure('1cbs', show('sticks', 'pocket and name CA')));
    expect(p.nodes('component')[0].params!.selector.molql).toBeTruthy();
    expect(JSON.stringify(p.root)).not.toContain('pocket');
    const r = await p.show(structure('1cbs', show('sticks', 'pocket')));
    expect(r.ok).toBe(false);
  }, 60_000);
});

describe('updates', () => {
  it('b after a is b shown at once', async () => {
    const a = [
      structure('1cbs', show('cartoon'), label('A', { residue: 111 }), color('red', 'resi 5')),
      background('white'),
    ];
    const b = [structure('1cbs', show('sticks', 'ligand'), label('B', { residue: 132 }), show('cartoon'))];
    const after = await open();
    await after.shown(...a);
    await after.shown(...b);
    const [picture, root] = [after.picture, JSON.stringify(after.root)];
    await after.close();
    const once = await open();
    await once.shown(...b);
    expect(JSON.stringify(once.root)).toBe(root);
    expect(once.picture).toEqual(picture);
  }, 60_000);

  it('the same said again changes nothing, whatever functions it is written with; no update is a step', async () => {
    const p = await open();
    const at = (n: number) => [
      structure(Crn, show('cartoon'), () => color('red', { residue: n })),
      background('white'),
    ];
    await p.shown(...at(5));
    const cells = p.cells().map((c) => `${c.transform.ref}:${c.transform.version}`);
    await p.shown(...at(5));
    expect(p.cells().map((c) => `${c.transform.ref}:${c.transform.version}`)).toEqual(cells);
    const was = p.picture;
    for (const n of [6, 7, 8]) await p.shown(...at(n));
    expect(p.picture).not.toEqual(was);
    // what the page says is no step
    expect(p.steps).toBe(0);
  }, 60_000);

  it('a structure put in front, and one taken away, leave the other with its file and its cells', async () => {
    const p = await open();
    const cbs = structure('1cbs', show('cartoon', 'polymer'));
    await p.shown(cbs);
    const [was] = p.structures;
    await p.shown(structure(Crn, show('cartoon')), cbs);
    expect(new Set(p.reads).size).toBe(2);
    expect(p.structures.map((s) => s.id)).toContain(was.id);
    await p.shown(cbs);
    expect(p.structures.map((s) => s.id)).toEqual([was.id]);
  }, 60_000);

  it('written out, the picture is drawn again from the document alone, its focus with it', async () => {
    const p = await open();
    await p.shown(
      structure('1cbs', show('sticks', 'ligand'), color('red', 'resi 5'), focus('ligand')),
      background('white'),
    );
    const { data, lost } = documentOf(p.plugin);
    expect(p.nodes('focus')).toHaveLength(1);
    expect(lost).toHaveLength(1);
    await p.shown();
    expect(p.picture).toEqual([]);
    const r = await p.plugin.commands.run('data.load-mvs', { data: JSON.stringify(data) });
    expect(r.ok && r.value!.issues).toEqual([]);
    // (a focus of a document is where the camera looks: what is around it is not drawn)
    expect(p.picture).toHaveLength(1);
  }, 60_000);

  it('what a person removed or set stays theirs until the page says something else there; `null` first starts afresh', async () => {
    const p = await open();
    const person = async (command: string, args: object) => {
      const r = await (p.plugin.commands.run as (id: string, args: object, o: object) => Promise<any>)(command, args, {
        origin: 'person',
      });
      expect(r.ok, r.ok ? '' : r.message).toBe(true);
      await p.plugin.settle();
    };
    const picture = (...more: Part[]) => [
      structure('1cbs', show('cartoon', 'polymer'), show('sticks', 'ligand'), ...more),
      background('white'),
    ];
    await p.shown(...picture());
    const cartoon = p.cells('structure-representation-3d')[0].transform.ref;
    await person('representation.remove', { ref: cartoon });
    await p.shown(...picture(label('Here', 'ligand')));
    expect(p.picture).toHaveLength(1);
    // the page says it otherwise
    await p.shown(...picture(color('teal', 'polymer')));
    expect(p.picture).toHaveLength(2);
    await person('representation.remove', { ref: p.cells('structure-representation-3d')[0].transform.ref });
    await p.shown(...picture(color('teal', 'polymer')));
    expect(p.picture).toHaveLength(1);
    // afresh
    await p.shown(null);
    await p.shown(...picture(color('teal', 'polymer')));
    expect(p.picture).toHaveLength(2);
  }, 60_000);

  it('of updates in a row the last wins, the others say so', async () => {
    const p = await open();
    const [a, b, c] = await Promise.all(
      ['red', 'blue', 'gold'].map((x) => p.show(structure(Crn, show('cartoon', 'all', { color: x })))),
    );
    expect([a.overtaken, b.overtaken, c.overtaken]).toEqual([true, true, undefined]);
    expect(colorsOf(p)).toEqual(['gold']);
  }, 60_000);

  it('with no structure the parts say so; two of one source need a name', async () => {
    const p = await open();
    await p.shown(structure(Crn));
    expect((await p.show(focus('ligand'))).issues[0].code).toBe('struct.parts.no-structure');
    const twins = await p.show(structure(Crn), structure(Crn));
    expect(twins.issues).toMatchObject([{ message: expect.stringContaining("ref: 'left'") }]);
    expect(p.structures).toHaveLength(1);
    await p.shown(structure({ url: Crn, ref: 'left' }), structure({ url: Crn, ref: 'right' }));
    expect(p.structures).toHaveLength(2);
  }, 60_000);
});
