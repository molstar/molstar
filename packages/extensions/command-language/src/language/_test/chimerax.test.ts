/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { ChimeraXCommands } from '../chimerax/commands.js';
import { ChimeraXAdorns, ChimeraXUnsupported } from '../chimerax/unsupported.js';
import { complete } from '../completion.js';
import { createScriptSession, EmptyEnv, type ScriptEnv } from '../env.js';
import type { Command } from '../ir.js';
import { compileScript } from '../script.js';

// ChimeraX's dialect (_spec §3.4): how a line is read, each command's IR, what is passed over and what is refused.

const env: ScriptEnv = {
  ...EmptyEnv,
  objects: [
    { name: '1cbs', molecule: 0, number: '1', chains: ['A'], ligands: ['REA'] },
    { name: '1tqn', molecule: 1, number: '2' },
  ],
  nextMolecule: 2,
  files: ['model.pdb'],
};

const compile = (text: string, session = createScriptSession()) => compileScript(text, 'chimerax', env, session);

/** The commands without their place, a selection as its text. */
function ok(text: string): object[] {
  const { diagnostics, commands } = compile(text);
  const errors = diagnostics.filter((d) => d.severity === 'error');
  if (errors.length) expect.fail(`${text}: ${errors.map((d) => d.message).join('; ')}`);
  return commands.map(plain);
}
const plain = ({ at: _, source: _s, ...c }: Command) =>
  JSON.parse(JSON.stringify(c, (_k, v) => (v && typeof v === 'object' && 'parts' in v ? v.text : v)));
const errorOf = (text: string) =>
  compile(text).diagnostics.find((d) => d.severity === 'error') ?? expect.fail(`${text}: no error`);
const warned = (text: string) => compile(text).diagnostics.map((d) => `${d.severity}: ${d.message}`);

const atoms = ['sticks', 'ball-and-stick', 'spheres', 'lines', 'points', 'ellipsoids'];
const cartoons = ['cartoon', 'putty', 'tube', 'backbone'];
const surfaces = ['surface', 'mesh', 'gaussian-surface'];

describe('a line', () => {
  it('ends at ; or a new line; # is a comment only where a command starts', () => {
    const script = '# a comment; still one\ncolor #1 red; ~select\n\n  select #2 # x';
    expect(errorOf(script).message).toContain('#');
    expect(ok('# a comment; still one\ncolor #1 red; ~select\n\n  select #2')).toEqual([
      { kind: 'color', sel: '#1', color: { rgb: 0xff0000 } },
      { kind: 'select.clear' },
      { kind: 'select', mode: 'set', sel: '#2' },
    ]);
  });

  it('reads the specification as far as it goes, spaces inside allowed', () => {
    for (const [text, sel] of [
      ['color /A:45-60 & ~@CA red', '/A:45-60 & ~@CA'],
      ['color ligand :<5 & protein red', 'ligand :<5 & protein'],
      ['color (/A | /B) & @CA red', '(/A | /B) & @CA'],
      ['color @@bfactor > 30 & /A red', '@@bfactor > 30 & /A'],
      ['color ::name="ALA" red', '::name="ALA"'],
      ["color :5@O5',C5' red", ":5@O5',C5'"],
      ['color #1 /A :45 red', '#1 /A :45'],
      ['color ~ligand red', '~ligand'],
      ['color C red', 'C'],
      ['color red', 'all'],
    ])
      expect(ok(text), text).toEqual([{ kind: 'color', sel, color: { rgb: 0xff0000 } }]);
  });

  it('a command cut short is the one that nothing else of the program starts like', () => {
    expect(ok('sel #1')).toEqual(ok('select #1'));
    expect(ok('col #1 red')).toEqual(ok('color #1 red'));
    expect(ok('ribbon #1')).toEqual(ok('cartoon #1'));
    expect(errorOf('s #1').message).toMatch(/may be sym, show, select/);
    expect(errorOf('colour2 #1').hint).toContain('Did you mean colour?');
  });

  it('says what does not read, where it is', () => {
    const text = 'color /A and :45 red';
    expect(errorOf(text).message).toContain("'and' is written &");
    expect(errorOf('show ligan').message).toMatch(/'ligan' is not a word.*Did you mean 'ligand'/);
    expect(errorOf('color ligan red').message).toContain("'ligan'");
    expect(errorOf('color /A redd')).toMatchObject({ message: "'redd' is not a color." });
    const { at } = errorOf('show /A atms');
    expect('show /A atms'.slice(at.from, at.to)).toBe('atms');
    expect(errorOf('/A:45').hint).toBe('This is a specification: select /A:45');
    expect(errorOf('mol addrep top').hint).toContain('vmd mol');
    expect(errorOf('movi record').hint).toContain('movie');
  });

  it('random lines end in time, read or refused', () => {
    const words = [
      'color',
      'show',
      '/A',
      ':45-',
      '#1',
      '~',
      '(',
      ')',
      '&',
      '|',
      ':<',
      '5',
      'red',
      '"',
      '@@b',
      '=',
      ',',
      ';',
    ];
    let seed = 7;
    const next = () => (seed = (seed * 48271) % 0x7fffffff);
    for (let i = 0; i < 400; i++) {
      const line = Array.from({ length: 1 + (next() % 9) }, () => words[next() % words.length]).join(
        next() % 2 ? ' ' : '',
      );
      expect(() => compile(line), line).not.toThrow();
    }
  });
});

describe('the commands', () => {
  it('every example compiles; every name of the others says why', () => {
    for (const c of ChimeraXCommands) for (const e of c.examples) ok(e);
    for (const u of ChimeraXUnsupported) expect(errorOf(`${u.name} #1`), u.name).toMatchObject({ code: 'unsupported' });
    for (const name of Object.keys(ChimeraXAdorns)) {
      expect(ok(`${name} soft`), name).toEqual([]);
      expect(warned(`${name} soft`), name).toEqual([expect.stringContaining(`warning: ${name} is ignored`)]);
    }
  });

  it('open: several ids, a prediction, a URL, a file; the assembly or the coordinates', () => {
    const load = { kind: 'load', look: 'default', copy: true, shown: 'assembly' };
    expect(ok('open 1crn 2abc')).toEqual([
      { ...load, from: { entry: { db: 'pdb', id: '1crn' } }, name: '1crn', molecule: 2 },
      { ...load, from: { entry: { db: 'pdb', id: '2abc' } }, name: '2abc', molecule: 3 },
    ]);
    expect(ok('open 1cbs coordinates')).toMatchObject([{ name: '1cbs_2', shown: 'coordinates' }]);
    for (const text of ['open alphafold:p69905', 'open P69905 from alphafold', 'open AF-P69905-F1'])
      expect(ok(text), text).toMatchObject([{ from: { entry: { db: 'afdb', id: 'AF-P69905-F1' } } }]);
    expect(ok('open https://x.org/a.cif.gz?x=1 name mine')).toMatchObject([
      { from: { url: 'https://x.org/a.cif.gz?x=1' }, name: 'mine' },
    ]);
    expect(ok('open model.pdb format pdb')).toMatchObject([{ from: { file: 'model.pdb' }, format: 'pdb' }]);
    expect(errorOf('open other.pdb')).toMatchObject({ code: 'no-name' });
    expect(errorOf('open rcsb_bio:1abc').hint).toContain('first assembly already');
    expect(errorOf('open emdb:1234').code).toBe('unsupported');
  });

  it('close and sym take whole structures', () => {
    expect(ok('close')).toEqual([{ kind: 'object.remove', objects: 'all' }]);
    expect(ok('close session')).toEqual([{ kind: 'object.remove', objects: 'all' }]);
    expect(ok('close #2')).toEqual([{ kind: 'object.remove', objects: '#2' }]);
    expect(ok('sym #1 assembly 2')).toEqual([{ kind: 'assembly', objects: '#1', id: '2' }]);
    expect(ok('~sym #1')).toEqual([{ kind: 'assembly', objects: '#1', id: 'model' }]);
    expect(ok('sym clear #1')).toEqual(ok('~sym #1'));
    expect(errorOf('sym #1').message).toContain('needs the assembly');
  });

  it('show and hide: atoms, or what is named, whole, cut short or by letters', () => {
    const show = (as: string, rep: string, sel = '/A') => ({ kind: 'display', mode: 'show', reps: [rep], sel, as });
    const hide = (as: string, reps: string[], sel = '/A') => ({ kind: 'display', mode: 'hide', reps, sel, as });
    expect(ok('show /A')).toEqual([show('atoms', 'sticks')]);
    expect(ok('show')).toEqual([show('atoms', 'sticks', 'all')]);
    expect(ok('show cartoons')).toEqual([show('cartoons', 'cartoon', 'all')]);
    expect(ok('show /A cartoons,surf')).toEqual([show('cartoons', 'cartoon'), show('surfaces', 'surface')]);
    expect(ok('hide /A target ar')).toEqual([hide('atoms', atoms), hide('cartoons', cartoons)]);
    expect(ok('~show /A target s')).toEqual([hide('surfaces', surfaces)]);
    expect(ok('hide #1 models')).toEqual([{ kind: 'object.visibility', objects: '#1', visible: false }]);
    expect(ok('~cartoon /A')).toEqual([hide('cartoons', cartoons)]);
    expect(ok('cartoon hide /A')).toEqual(ok('~cartoon /A'));
    expect(ok('cartoon suppress false')).toEqual([{ kind: 'print', text: expect.any(String) }]);
    expect(errorOf('cartoon suppress true').hint).toContain('sideonly');
    expect(errorOf('cartoon style protein width 3').code).toBe('unsupported');
    expect(errorOf('show /A target x').message).toContain('letters');
  });

  it('color: a name of several words, hex after a specification, what it goes on', () => {
    const color = (sel: string, rgb: number, more = {}) => ({ kind: 'color', sel, color: { rgb }, ...more });
    expect(ok('color /A light sea green')).toEqual([color('/A', 0x20b2aa)]);
    expect(ok('color #1 #800080')).toEqual([color('#1', 0x800080)]);
    expect(ok('color #800080')).toEqual([color('all', 0x800080)]);
    expect(ok('color /A #fa0')).toEqual([color('/A', 0xffaa00)]);
    expect(ok('color #1 rgb(255, 128, 0)')).toEqual([color('#1', 0xff8000)]);
    expect(ok('color #1 100,50,0')).toEqual([color('#1', 0xff8000)]);
    expect(ok('color #1 #80008080')).toEqual([
      color('#1', 0x800080),
      { kind: 'transparency', sel: '#1', transparency: 1 - 128 / 255 },
    ]);
    expect(ok('color sel red target c')).toEqual([color('sel', 0xff0000, { reps: cartoons })]);
    expect(ok('color bychain')).toEqual([{ kind: 'color', sel: 'all', color: { theme: 'chain-id' } }]);
  });

  it('by element: the atoms and their surfaces, never the cartoon; byhetero leaves the carbons', () => {
    const [need, carbon, ...rest] = ok('color /A byelement') as { kind: string; sel: string; reps: string[] }[];
    expect(need).toEqual({ kind: 'require', sel: '/A' });
    expect(carbon.sel).toBe('(/A) and elem C');
    expect(rest.every((c) => c.reps.join() === [...atoms, ...surfaces].join())).toBe(true);
    const hetero = ok('color /A byhetero') as { sel: string }[];
    expect(hetero.some((c) => c.sel.endsWith('elem C'))).toBe(false);
    expect(hetero).toHaveLength(rest.length + 1);
    expect(errorOf('color byelement target c').message).toContain('no elements');
  });

  it('select, view, turn, zoom, measurements, the background, an image', () => {
    expect(ok('select add ligand')).toEqual([{ kind: 'select', mode: 'add', sel: 'ligand' }]);
    expect(ok('select subtract /A')).toEqual([{ kind: 'select', mode: 'remove', sel: '/A' }]);
    expect(ok('select intersect /A')).toEqual([{ kind: 'select', mode: 'intersect', sel: '/A' }]);
    expect(ok('select up; select clear')).toEqual([{ kind: 'select.up' }, { kind: 'select.clear' }]);
    expect(ok('~select /A')).toEqual([{ kind: 'select', mode: 'remove', sel: '/A' }]);
    expect(ok('view')).toEqual([{ kind: 'camera', action: 'frame', animate: true }]);
    expect(ok('view ligand')).toEqual([{ kind: 'camera', action: 'frame', sel: 'ligand', animate: true }]);
    expect(ok('view orient')).toEqual([{ kind: 'camera', action: 'axes', animate: true }]);
    expect(ok('view initial')).toEqual([{ kind: 'camera', action: 'reset', animate: true }]);
    expect(errorOf('view mine').message).toContain('not kept by a name');
    expect(ok('turn y 3 30')).toEqual([{ kind: 'camera.turn', axis: 'y', angle: 90 }]);
    expect(ok('zoom 1.5')).toEqual([{ kind: 'camera.zoom', factor: 1.5 }]);
    expect(ok('distance /A:45@CA /A:60@CA color red')).toEqual([
      { kind: 'measure', measure: 'distance', atoms: ['/A:45@CA', '/A:60@CA'] },
    ]);
    expect(ok('angle #1/A:45@N #1/A:45@CA #1/A:45@C')).toMatchObject([{ measure: 'angle' }]);
    expect(errorOf('distance /A:45,60@CA').message).toContain('2 atoms');
    expect(ok('~distance')).toEqual([{ kind: 'measure.clear', measure: 'distance' }]);
    for (const text of ['set bgColor white', 'set bg #fff', 'graphics bgColor white'])
      expect(ok(text), text).toEqual([{ kind: 'canvas', background: 0xffffff }]);
    expect(ok('save a.jpg width 800 height 600 transparentBackground true supersample 3')).toEqual([
      { kind: 'export.image', name: 'a', format: 'jpeg', width: 800, height: 600, transparent: true },
    ]);
    expect(ok('save a width 2000 format png')).toEqual([
      { kind: 'export.image', name: 'a', format: 'png', width: 2000 },
    ]);
    expect(ok('~distance /A:45@CA /A:60@CA')).toMatchObject([{ atoms: ['/A:45@CA', '/A:60@CA'] }]);
    expect(errorOf('save a.cxs').code).toBe('unsupported');
    expect(ok('rainbow /A')).toEqual([
      { kind: 'color', sel: '/A', color: { theme: 'sequence-id', params: { palette: 'rainbow' } } },
    ]);
  });

  it('a specification is read before a word cut short, in every command', () => {
    for (const text of ['select C', 'select S', 'select I', 'select U'])
      expect(ok(text), text).toEqual([{ kind: 'select', mode: 'set', sel: text.slice(7) }]);
    for (const text of ['view O', 'view N'])
      expect(ok(text), text).toEqual([{ kind: 'camera', action: 'frame', sel: text.slice(5), animate: true }]);
    // not the start of `clear`
    expect(errorOf('sym C').hint).toBe('sym C assembly 1');
    expect(ok('select cl; view or')).toMatchObject([{ kind: 'select.clear' }, { action: 'axes' }]);
  });

  it('zoom goes the whole way at once; turn has the program’s defaults; the last move alone is animated', () => {
    expect(ok('zoom 2 10')).toEqual([{ kind: 'camera.zoom', factor: 2 }]);
    expect(ok('turn; turn x')).toEqual([
      { kind: 'camera.turn', axis: 'y', angle: 90 },
      { kind: 'camera.turn', axis: 'x', angle: 90 },
    ]);
    const moves = ok('view ligand; zoom 2; view /A; save a.png; view');
    expect(moves.map((c) => (c as { animate?: boolean }).animate)).toEqual([false, undefined, false, undefined, true]);
  });

  it('style, surface, transparency, label, names, what is taken away, two structures', () => {
    expect(ok('style ligand stick; style sphere')).toEqual([
      { kind: 'style', sel: 'ligand', style: 'sticks' },
      { kind: 'style', sel: 'all', style: 'spheres' },
    ]);
    expect(errorOf('style ligand wire').hint).toBe('style ligand stick, or ball, or sphere');
    expect(ok('surface #1 color tan transparency 40')).toEqual([
      { kind: 'display', mode: 'show', reps: ['surface'], sel: '#1', as: 'surfaces' },
      { kind: 'color', sel: '#1', color: { rgb: 0xd2b48c }, reps: surfaces },
      { kind: 'transparency', sel: '#1', transparency: 0.4, reps: surfaces },
    ]);
    expect(ok('~surface')).toEqual([{ kind: 'display', mode: 'hide', reps: surfaces, sel: 'all', as: 'surfaces' }]);
    // surfaces alone, unless said
    expect(ok('transparency 50; transparency #1 30 target c')).toEqual([
      { kind: 'transparency', sel: 'all', transparency: 0.5, reps: surfaces },
      { kind: 'transparency', sel: '#1', transparency: 0.3, reps: cartoons },
    ]);
    expect(ok('color #1 #ff000080 transparency 25')).toMatchObject([{ kind: 'color' }, { transparency: 0.25 }]);
    expect(ok('label :45; label :45@CA atoms text "here"; ~label')).toEqual([
      { kind: 'label', sel: ':45', each: 'residue', text: [{ property: 'resn' }, { text: ' ' }, { property: 'resi' }] },
      { kind: 'label', sel: ':45@CA', each: 'atom', text: [{ text: 'here' }] },
      { kind: 'label.clear' },
    ]);
    expect(ok('name site ligand :<5; color site red')).toMatchObject([{ kind: 'name.set', name: 'site' }, {}]);
    expect(errorOf('name ligand :45').hint).toBe('name my_ligand :45');
    expect(ok('delete solvent')).toEqual([{ kind: 'hide-contents', sel: 'solvent', closes: true }]);
    expect(ok('mmaker #2 to #1')).toEqual([{ kind: 'superpose', method: 'best-chains', mobile: '#2', target: '#1' }]);
    expect(errorOf('matchmaker #2 #1').hint).toBe('matchmaker #2 to #1');
  });

  it('color along values: a palette and a range; a palette of its own, reversed by ^', () => {
    const params = (text: string) => (ok(text)[0] as { color: { params: object } }).color.params;
    expect(params('color bfactor')).toEqual({ palette: 'blue_white_red', domain: 'full' });
    expect(params('color byattribute a:bfactor #1 palette ^bluered range 10,60')).toEqual({
      palette: 'red_white_blue',
      domain: [10, 60],
    });
    expect(params('color bfactor palette 0,red:50,white:100,blue')).toEqual({
      palette: [
        [0xff0000, 0],
        [0xffffff, 0.5],
        [0x0000ff, 1],
      ],
      domain: [0, 100],
    });
    expect(errorOf('color byattribute kdHydrophobicity').hint).toContain('color bfactor');
    expect(ok('color sequential #1 residues')).toEqual(ok('rainbow #1'));
  });

  it('every refusal says what works, or that nothing does', () => {
    for (const { name, hint } of ChimeraXUnsupported) expect(hint, name).toBeTruthy();
    const bad = [
      'color',
      'color #1 #888',
      'cartoon tether',
      'camera left',
      'turn 90',
      'zoom',
      'zoom -1',
      'save',
      'open',
      'sym',
      'view list',
      'select zone',
      'surface dust',
      'transparency #1',
      'label #1 bonds',
      'name',
      'delete',
      'delete bonds #1',
      'matchmaker #2',
      'distance /A:45@CA',
      'graphics',
    ];
    for (const text of bad) expect(errorOf(text).hint, text).toBeTruthy();
    expect(errorOf('color #1 #888 target c').hint).toBe('color #1 #888888 target c');
    expect(ok('set bg #000; surface #1 color #888')).toHaveLength(3);
    expect(errorOf('color #1 red # note').hint).toBe('color #1 red ; # note');
  });

  it('what only adorns warns and the script runs on; what would be another picture does not run', () => {
    for (const text of [
      'lighting soft',
      'graphics silhouettes true',
      'set silhouettes true',
      'preset sticks',
      'stop',
    ]) {
      expect(ok(`${text}\nview`), text).toHaveLength(1);
      expect(warned(text), text).toEqual([expect.stringMatching(/^warning: .*is ignored/)]);
    }
    expect(errorOf('size ligand stickRadius 0.4').message).toContain('whole component');
  });

  it('says once in a Console where the picture is not the program’s', () => {
    const session = createScriptSession();
    const first = compile('show /A:45\nshow /A:46\nview ligand\nview /A', session);
    expect(first.diagnostics.map((d) => d.severity)).toEqual(['note', 'note']);
    expect(compile('show /A:47; view /A', first.session).diagnostics).toEqual([]);
    expect(compile('show ligand').diagnostics).toEqual([]);
  });

  it('help names the commands and says beta', () => {
    const [{ text }] = ok('help') as { text: string }[];
    expect(text).toMatch(/open, close, sym, show, hide.*Beta/s);
    expect(ok('help col')).toMatchObject([{ text: expect.stringContaining('color [spec]') }]);
    expect(ok('help size')).toMatchObject([{ text: expect.stringContaining('whole component') }]);
  });
});

describe('completion', () => {
  const labels = (text: string) => complete(text, 'chimerax', env).items.map((i) => i.label);
  it('commands, then specifications, words and colors', () => {
    expect(labels('sh')).toContain('show');
    expect(labels('open 1cbs; col')).toContain('color');
    expect(labels('show ')).toEqual(expect.arrayContaining(['ligand', '#1', '/A', ':REA', 'cartoons']));
    expect(labels('show /A & li')[0]).toBe('ligand');
    expect(labels('show /A car')).toEqual(['cartoons']);
    expect(labels('color /A cornf')).toContain('cornflowerblue');
  });
});

describe('names and words that change nothing', () => {
  it.each([
    ['name c :45', 'an element'],
    ['name Zn :45', 'an element'],
    ['name helix :45', 'a word for atoms'],
    ['name red :45', 'a color'],
    ['name to :45', 'a word of the commands'],
    ['name Cartoons :45', 'a word of the commands'],
  ])('%s: %s', (text, why) => {
    const e = errorOf(text);
    expect(e.message).toContain(why);
    ok(e.hint!);
  });

  it('a name is one word', () => {
    expect(errorOf('name "My two" :3').message).toContain('one is a word');
  });

  it.each(['clip off', '~clip', '~set silhouettes', '~set'])('%s passes with a warning', (text) => {
    expect(ok(text)).toEqual([]);
    expect(warned(text)).toEqual([expect.stringMatching(/^warning: .* is ignored/)]);
  });

  it('a cut is refused still', () => {
    expect(errorOf('clip near 5').message).toContain('Cutting planes');
  });
});
