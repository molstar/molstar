/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { StructureElement, StructureProperties } from '@molstar/model/model/structure';
import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { fakeImagePass, standInCanvasHost, withImagePass } from '@molstar/struct-plugin/testing-canvas';
import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { CommandLanguage } from '../struct-plugin.js';
import type { ScriptRunValue } from '../struct/plugin.js';

// Whole ChimeraX scripts as people and agents write them (_spec §3.4), a figure of 1CBS, its files,
// and two structures on one another.

const example = (name: string) =>
  new Uint8Array(readFileSync(new URL(`../../../../../data/examples/${name}`, import.meta.url)));
const files = Object.entries({
  'a.cif': '1cbs_updated.cif',
  'b.cif': '1cbs_updated.cif',
  '1grm.cif': '1grm_updated.cif',
  '1tup.bcif': '1tup.bcif',
  '2ocj.bcif': '2ocj.bcif',
  '21nr.bcif': '21nr.bcif',
  'af.bcif': 'AF-P04637-F1-model_v6.bcif',
}).map(([name, file]) => ({ name, bytes: example(file) }));

// Labels are drawn into a font atlas, which Node has no canvas for: a stand-in that draws nothing.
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
let pass: ReturnType<typeof fakeImagePass>;
beforeEach(async () => {
  p = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [CommandLanguage],
  });
  await p.extensions.load('command-language');
});
/** A stand-in view: an image of it is its background. */
async function attachView(): Promise<void> {
  pass = fakeImagePass();
  const standIn = withImagePass(standInCanvasHost([640, 480]), pass);
  Object.assign((standIn.canvas3d as any).graphics, { capabilities: {} });
  await p.attachCanvas(standIn.host);
}
afterEach(() => p.dispose());

interface Outcome {
  readonly ok: boolean;
  readonly message: string;
  readonly hint?: string;
  readonly value?: ScriptRunValue;
}
const run = (source: string, origin = 'person'): Promise<Outcome> =>
  (p.commands as any).run('script.run', { dialect: 'chimerax', source, files }, { origin });
const done = async (source: string, origin?: string) => {
  const r = await run(source, origin);
  expect(r, `${source}\n${r.message} ${r.hint}`).toMatchObject({ ok: true });
  return r.value!;
};
const said = async (source: string) => (await done(source)).outputs.map((o) => o.text);

const structures = () => p.models.scene.roots.value.filter((n) => n.kind === 'structure');
/** What a structure shows: each representation's type and its atoms. */
const shown = (i = 0) =>
  p.models.scene
    .children(structures()[i].id)
    .value.flatMap((c) =>
      c.kind !== 'component'
        ? []
        : p.models.scene.children(c.id).value.map((r) => `${r.label} ${p.targets.resolve(`@${c.id}`).count.atoms}`),
    )
    .sort();
const labels = () => p.models.scene.roots.value.filter((n) => n.kind === 'measurement').length;

/** The scripts of the review: what a person or an agent types, each run to its end. */
const Scripts: Readonly<Record<string, string>> = {
  'a figure': `open a.cif
hide atoms
show cartoons
color bychain
show ligand
color ligand byhetero
view ligand
set bg white
save ~/Desktop/fig.png width 1600 height 1200 supersample 3`,
  'one line, the width alone':
    'open a.cif; set bgColor white; save fig.png width 2000 supersample 4 transparentBackground true',
  'sticks in orange': `open a.cif
cartoon
hide solvent
color #1 lightgray target c
show :REA atoms
style :REA stick
color :REA orange
color :REA byhetero
lighting soft
graphics silhouettes true
view :REA
save out.png width 1200 height 900`,
  'with headings': `# load
open a.cif

# look
cartoon #1
hide #1 atoms
color #1/A cornflowerblue target c
show #1/A:REA
color #1:REA byelement
lighting soft shadows true intensity 0.5
graphics silhouettes true width 2
view #1:REA
turn y 30
zoom 0.8`,
  'a surface': 'open a.cif; surface; transparency 50; color #1 red transparency 30; preset sticks; stop',
  'a name and labels': 'open a.cif; name site :45; color site red; label site; label :50@CA atoms text "here"',
  'by B-factor': 'open a.cif; color bfactor; color byattribute bfactor palette bluered range 0,100',
  'a distance': 'open a.cif; distance /A:45@CA /A:60@CA color red; ~distance /A:45@CA /A:60@CA',
  'its own selection': 'open a.cif; select ligand; color sel orange; show sel :<4; select #1 & sel; ~select',
  'two structures': 'open a.cif b.cif; color bymodel; matchmaker #2 to #1; hide #1 models; view #2',
};

/** The second review's: other entries, images between, the last line that fails. */
const MoreScripts: Readonly<Record<string, string>> = {
  'p53 on DNA': `open 1tup.bcif
set bgColor white
hide atoms
cartoon
color nucleic gray target c
color /A royalblue; color /B salmon; color /C gold
name site :248,273 & /B
style site ball
show site
color site byhetero
label site residues text "{0.name} {0.number}" height 2 color black
surface /B transparency 70
view site
save figS1a.png width 2400 supersample 3
~label; view
turn y 90
save figS1b.png width 2400`,
  'two p53': `open 1tup.bcif 2ocj.bcif
matchmaker #2 to #1
hide atoms; cartoon
color #1 tan; color #2 skyblue
hide #2/B,C,D cartoons
view
save cmp.png width 1000 height 800`,
  'by B-factor, a ligand by element': `open a.cif
cartoon
hide solvent
color bfactor palette blue:white:red range 10,50
style ligand sphere
show ligand
color ligand byelement
transparency 40 target c
save b.png`,
  'predicted and measured': `open af.bcif 2ocj.bcif
color #1 bfactor palette alphafold
mm #2/A to #1
delete #2/B,C,D
color #2 gray
hide #1:1-93,290-393 cartoons
view #2`,
  'a pocket': `open a.cif
name pocket ligand :<5 & protein
style pocket stick
show pocket
show ligand; style ligand ball
color pocket & C lightgray
color ligand & C orange
label pocket & @CA residues
surface pocket transparency 60
hide protein cartoons
zoom 1.2
save pocket.png`,
  'images between': `open a.cif
set bg white
color red
save s1.png
color blue
hide cartoons
save s2.png
open b.cif
turn x 45
save s3.png`,
  'a mesh':
    'open 21nr.bcif; surface; surface style mesh; color /A cyan target s; transparency #1 30; surface close; surface /A color tan transparency 20',
  'by attributes':
    'open a.cif; color byattribute r:bfactor protein target c; color byattribute occupancy; color sequential protein palette blue:red; color bymodel; color byattribute a:bfactor palette 10,blue:30,white:60,red',
};

/** One residue's color or transparency as each of a structure's representations has it at last, by the layers over it. */
const drawnAt = (residue: number, kind: 'overpaint' | 'transparency' = 'overpaint', i = 0) => {
  const data = p.models.scene.structureData(structures()[i].id)!;
  const cells = (p as any).host.engine.state.data.cells;
  const found: Record<string, unknown> = {};
  cells.forEach((c: any) => {
    if (!c.transform.transformer.id.includes(kind)) return;
    const { type } = cells.get(c.transform.parent).transform.params;
    for (const l of c.transform.params.layers) {
      let hit = false;
      StructureElement.Loci.forEachLocation(StructureElement.Bundle.toLoci(l.bundle, data), (loc) => {
        hit ||= StructureProperties.residue.auth_seq_id(loc) === residue;
      });
      if (hit) found[type.name] = l.clear ? undefined : (l.color ?? l.value);
    }
  });
  return Object.values(found);
};

describe('scripts as they are written', () => {
  it.each(Object.entries(MoreScripts))('%s, undone and done again', async (_, script) => {
    await attachView();
    const scene = () => [structures().map((s, i) => [s.label, shown(i)]), labels()];
    const { files: made } = await done(script);
    expect(made?.length ?? 0).toBe(script.match(/^save/gm)?.length ?? 0);
    const after = scene();
    await p.commands.run('history.undo', {}, { origin: 'person' });
    expect(structures()).toHaveLength(0);
    await p.commands.run('history.redo', {}, { origin: 'person' });
    expect(scene()).toEqual(after);
  });

  it.each([
    ['open 1grm.cif; show #1.2 cartoons; color #1.2 red; hide #1.1 models', /one of its 5 models: .*All Models/],
    [
      'open a.cif; name keep2 ligand; style ligand sphere; surface; label :45; matchmaker #1 to #1',
      /What moves is what stays.* undone/,
    ],
  ])('%s: refused, and nothing is left', async (script, why) => {
    const r = await run(script);
    expect(r).toMatchObject({ ok: false, message: expect.stringMatching(why), hint: expect.any(String) });
    expect(structures()).toHaveLength(0);
    expect(p.models.selection.named.value).toEqual([]);
  });

  it.each(Object.entries(Scripts))('%s', async (_, script) => {
    const { outputs } = await done(script);
    // no view here: the image alone is not made, and says so
    const failed = outputs.filter((o) => o.text.startsWith('The image was not saved'));
    expect(failed).toHaveLength(script.includes('save') ? 1 : 0);
  });
});

describe('the last said wins', () => {
  it.each([
    ['chimerax', 'color red; color :45 blue; color red'],
    ['chimerax', 'color :45 blue; color red; color :45 blue; color red'],
    ['chimerax', 'color #1 red; color #1 byhetero; color #1 red'],
    ['pymol', 'color red; color blue, resi 45; color red'],
  ])('%s: %s', async (dialect, script) => {
    await done('open a.cif; show :45');
    await (p.commands as any).run('script.run', { dialect, source: script }, { origin: 'person' });
    expect(new Set(drawnAt(45))).toEqual(new Set([0xff0000]));
  });

  it('a transparency too', async () => {
    await done('open a.cif; surface; transparency #1 50; transparency :45 80 target s; transparency #1 20');
    expect(drawnAt(45, 'transparency')).toEqual([0.2]);
  });

  it.each([
    ['chimerax', 'color red; color bychain'],
    ['chimerax', 'color red; rainbow'],
    ['chimerax', 'color byelement; color bfactor'],
    ['pymol', 'color red; spectrum b'],
  ])('a theme takes the colors of its atoms: %s: %s', async (dialect, script) => {
    await done('open a.cif; show :45');
    const steps = p.models.history.steps.value.length;
    await (p.commands as any).run('script.run', { dialect, source: script }, { origin: 'person' });
    expect(drawnAt(45)).toEqual([]);
    expect(p.models.history.steps.value).toHaveLength(steps + 1);
  });

  it('a theme of a part leaves the colors of the rest, and those of other representations', async () => {
    await done('open a.cif; show :45,46; color red; color :45 bychain');
    expect(drawnAt(45).filter((x) => x !== undefined)).toEqual([]);
    expect(new Set(drawnAt(46))).toEqual(new Set([0xff0000]));
    await done('color blue; color bychain target c');
    expect(drawnAt(45).filter((x) => x !== undefined)).toEqual([0x0000ff]);
  });

  it('a VMD rep is colored as its own coloring says, the others stay', async () => {
    await done('open a.cif; color red');
    await (p.commands as any).run(
      'script.run',
      { dialect: 'vmd', source: 'mol modcolor 0 0 Chain' },
      { origin: 'person' },
    );
    const colors = drawnAt(45);
    expect(colors.filter((x) => x === undefined)).toHaveLength(1);
  });
});

describe('style', () => {
  it('changes the atoms shown, once each, and keeps their colors', async () => {
    await done('open a.cif; show ligand');
    await done('color ligand orange; style ligand ball');
    const before = shown().length;
    expect(shown()).toContain('Ball & Stick 22');
    await done('style ligand sphere');
    expect(shown()).toContain('Spacefill 22');
    expect(shown()).toHaveLength(before);
    expect(p.models.looks.committedLayers(structures()[0].id).value).toHaveLength(1);
    // shown already: not drawn a second time as sticks
    await done('show ligand');
    expect(shown()).toHaveLength(before);
  });

  it('is kept for atoms shown later, and Undo takes it back', async () => {
    await done('open a.cif');
    const before = shown();
    expect(await said('style :45-46 sphere; style :46 stick')).toEqual([
      '18 atoms will be spheres where shown: show :45-46 atoms.',
      '9 atoms will be sticks where shown: show :46 atoms.',
    ]);
    expect(shown()).toEqual(before);
    await done('show :45-46');
    expect(shown()).toEqual([...before, 'Ball & Stick 9', 'Spacefill 9'].sort());
    await p.commands.run('history.undo', {}, { origin: 'person' });
    await p.commands.run('history.undo', {}, { origin: 'person' });
    await done('show :45-46');
    expect(shown()).toEqual([...before, 'Ball & Stick 18'].sort());
  });
});

describe('save', () => {
  beforeEach(attachView);

  it('gives the file: of the scene at its place, the other side by the view’s shape', async () => {
    const { files: made } = await done(
      'open a.cif; set bgColor white; save one.png width 320; set bgColor black; save two.png height 240; set bgColor white; save three.png width 320 height 240',
    );
    expect(made!.map((f) => [f.name, f.type])).toEqual([
      ['one.png', 'image/png'],
      ['two.png', 'image/png'],
      ['three.png', 'image/png'],
    ]);
    expect(pass.calls.map((c) => [c.width, c.height])).toEqual(Array(3).fill([320, 240]));
    const [one, two, three] = made!.map((f) => Buffer.from(f.bytes).toString('base64'));
    expect(one).toBe(three);
    expect(one).not.toBe(two);
  });

  it('a browser downloads it once the whole script ran', async () => {
    const saved: string[] = [];
    class Anchor {
      get download() {
        return '';
      }
      set download(name: string) {
        saved.push(name);
      }
      dispatchEvent() {}
    }
    vi.stubGlobal('HTMLAnchorElement', Anchor);
    vi.stubGlobal('document', { createElement: () => new Anchor() });
    vi.stubGlobal('MouseEvent', class {});
    try {
      await run('open a.cif; save lost.png; color :HEM red');
      expect(saved).toEqual([]);
      await done('open a.cif; save x.png; color red; save y.png');
      expect(saved).toEqual(['x.png', 'y.png']);
      // the clicks are timers of `download`'s
      await new Promise((r) => setTimeout(r, 5));
    } finally {
      vi.unstubAllGlobals();
    }
  });

  it('is of the colors made before, on what the script itself shows too', async () => {
    const seen: unknown[][] = [];
    const { getPixels } = pass.pass;
    pass.pass.getPixels = (...args: Parameters<typeof getPixels>) => {
      seen.push(drawnAt(45).concat(drawnAt(45, 'transparency')));
      return getPixels(...args);
    };
    await done('open a.cif; hide atoms; color red; transparency 50; surface; save x.png; color blue; save y.png');
    expect(seen).toEqual([
      [0xff0000, 0xff0000, 0.5],
      [0x0000ff, 0x0000ff, 0.5],
    ]);
  });

  it('a .jpg where nothing makes one is a warning that names the .png; the rest is done', async () => {
    const { outputs, files: made } = await done('open a.cif; color red; save x.jpg width 300 height 200; color blue');
    expect(made).toBeUndefined();
    expect(outputs.filter((o) => o.kind === 'warning').map((o) => o.text)).toEqual([
      'x.jpg was not saved: only a browser makes a .jpg. Write x.png.',
    ]);
    expect(drawnAt(45)).toContain(0x0000ff);
  });

  it('a script that fails gives no file', async () => {
    const step = () => p.models.history.steps.value.length;
    const before = step();
    expect((await run('open a.cif; save x.png; color :HEM red')).ok).toBe(false);
    expect(step()).toBe(before);
    expect(pass.calls).toHaveLength(1);
  });

  it('a link’s script writes no file', async () => {
    await done('open a.cif');
    for (const origin of ['url', 'file', 'link']) {
      const r = await run('save x.png', origin);
      expect(r.value?.files, origin).toBeUndefined();
      expect(`${r.message} ${r.value?.outputs.map((o) => o.text)}`, origin).toMatch(
        /a link or a file saves|not allowed from a description/,
      );
    }
    expect(pass.calls).toHaveLength(0);
  });
});

describe('labels, names and what is taken away', () => {
  it('a label for each residue or atom, taken from those named', async () => {
    await done('open a.cif; label :45-47; label :45@CA atoms');
    expect(labels()).toBe(4);
    await done('~label :46');
    expect(labels()).toBe(3);
    await done('~label');
    expect(labels()).toBe(0);
    expect(await run('label #1')).toMatchObject({ ok: false, hint: expect.stringContaining('label /A:') });
  });

  it('a name is the atoms there were, said', async () => {
    await done('open a.cif; select ligand');
    expect(await said('name lig sel; ~select; color lig red')).toEqual([
      "Named 'sel' lig: saved as these 22 atoms.",
      'Cleared the selection.',
      'Colored 22 atoms #ff0000.',
    ]);
  });

  it('a name in any case is one; one of nothing says so', async () => {
    await done('open a.cif; name site :45; name Site :45-46');
    expect(await said('name list')).toEqual(['Site']);
    expect(await said('color SITE red')).toEqual(['Colored 18 atoms #ff0000.']);
    const { outputs } = await done('name none :999');
    expect(outputs).toMatchObject([{ kind: 'warning', text: "':999' selects nothing: none is saved with no atoms." }]);
    await done('name delete all');
    expect(await said('name list')).toEqual(['(none)']);
  });

  it('a specification and a saved name are read in quotes', async () => {
    await done('open a.cif');
    await p.commands.run('selection.save-named', { name: 'My site', target: 'resi 45' });
    expect(await said('color "My site" red; color "/A" blue; color "red"; distance "/A:45@CA" "/A:50@CA"')).toEqual([
      'Colored 9 atoms #ff0000.',
      'Colored 1213 atoms #0000ff.',
      'Colored 1213 atoms #ff0000.',
      expect.stringContaining('distance'),
    ]);
  });

  it('PyMOL’s sele is what is selected in the viewer, until a select gives it atoms', async () => {
    const pymol = async (source: string) => {
      const r = await (p.commands as any).run('script.run', { dialect: 'pymol', source }, { origin: 'person' });
      return r.ok ? r.value.outputs.map((o: any) => o.text) : r.message;
    };
    await done('open a.cif');
    await p.commands.run('selection.set', { target: 'resi 45' });
    expect(await pymol('color red, sele')).toEqual(['Colored 9 atoms #ff0000.']);
    expect(await pymol('count_atoms byres (sele around 3)')).not.toEqual(['0']);
    await p.commands.run('selection.clear', {});
    expect(await pymol('zoom sele')).toContain("'sele' selects nothing");
    expect((await pymol('select resi 45-46; color blue, sele')).at(-1)).toBe('Colored 18 atoms #0000ff.');
  });

  it('~distance between atoms takes that one alone', async () => {
    await done('open a.cif; distance /A:45@CA /A:60@CA; distance /A:45@CA /A:50@CA');
    await done('~distance /A:45@CA /A:60@CA');
    expect(labels()).toBe(1);
  });

  it('delete: whole chains and structures; a part of a chain is refused, with a line that works', async () => {
    await done('open a.cif b.cif; delete #2');
    expect(structures()).toHaveLength(1);
    const r = await run('delete :10-20');
    expect(r).toMatchObject({ ok: false, message: expect.stringContaining('not whole chains') });
    await done(r.hint!.replace(/^.*?: /, ''));
    await done('delete solvent');
    expect(await said('delete ions')).toEqual(["'ions' selects nothing: nothing was deleted."]);
  });
});

describe('two structures', () => {
  it('matchmaker lays one on the other and says its RMSD, pairs and chains', async () => {
    await done('open a.cif b.cif');
    const id = structures()[1].id;
    await p.commands.run('structure.move' as never, { structure: id, translation: [30, 0, 0] } as never);
    const lines = await said('matchmaker #1,2 to #1');
    expect(lines.join('\n')).toMatch(/RMSD 0\.0\d Å over 137.*\): #2\/A to #1\/A/);
    expect(await run('matchmaker #1 to #1')).toMatchObject({ ok: false, hint: 'matchmaker #2 to #1' });
    expect(await run('mm ligand to #1')).toMatchObject({ ok: false });
  });
});

describe('a refusal says what works', () => {
  it.each([
    ['color #1 #888', '#888888'],
    ['color #888', '#888888'],
    ['color #1 red # the chain', 'color #1 red ; # the chain'],
    ['turn 90', 'turn y 90'],
    ['zoom', 'zoom 1.5'],
    ['save x.tif', 'save x.png'],
    ['sym #1', 'sym #1 assembly 1'],
    ['mlp', 'There is no command for it here.'],
    ['select ligand; undo', 'undo on its own'],
    ['distance #1:45@CA #2:45@CA', 'one structure'],
  ])('%s', async (source, works) => {
    await done('open a.cif b.cif');
    const r = await run(source);
    expect(r.ok).toBe(false);
    expect(`${r.message} ${r.hint}`).toContain(works);
    expect(r.message).not.toContain('ChimeraX has no command');
  });

  it('a palette goes from the low value to the high one', async () => {
    await done('open a.cif; color bfactor palette blue:white:red range 10,60');
    const params = p.models.scene
      .children(structures()[0].id)
      .value.flatMap((c) => p.models.scene.children(c.id).value)
      .map((r) => ((p as any).host.engine.state.data.cells.get(r.id)?.transform.params as any)?.colorTheme);
    expect(params[0]).toMatchObject({
      name: 'uncertainty',
      params: {
        domain: [10, 60],
        list: {
          colors: [
            [0x0000ff, 0],
            [0xffffff, 0.5],
            [0xff0000, 1],
          ],
        },
      },
    });
  });
});
