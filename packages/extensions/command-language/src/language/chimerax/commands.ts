/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { PdbIdHint, pdbId } from '@molstar/core/util/pdb-id';
import { isElement, OwnWords } from '@molstar/struct-query-language/transpilers/chimerax/keywords';
import { chimeraxColor } from '../colors.js';
import { fail, note, ScriptError, warning } from '../diagnostics.js';
import { colorElements } from '../elements.js';
import { OnDisk } from '../env.js';
import type { ColorSpec, CommandBody, LabelPart, LoadSource, RepType, Sel } from '../ir.js';
import { chimeraxText } from '../selection.js';
import type { CommandHelp, Compiled, Compiler, ParamSpec } from '../table.js';
import { type ChimeraXArgs, oneOf, type Token } from './args.js';

// ChimeraX's commands (chimerax.md, _spec §2), by its documentation: each its help, the words it takes and how it
// compiles to the IR. The rest of the program's commands are in `unsupported.ts`.

export interface ChimeraXCommand extends CommandHelp {
  readonly params: readonly ParamSpec[];
  /** The words it takes besides a specification: for completion. */
  readonly words?: readonly string[];
  /** It takes a color. */
  readonly colors?: true;
  compile(a: ChimeraXArgs, c: Compiler): Compiled;
  /** What `~name` does; none: there is no such command. */
  off?(a: ChimeraXArgs, c: Compiler): Compiled;
}

const p = (name: string, kind: ParamSpec['kind'], optional = true, values?: readonly string[]): ParamSpec =>
  values ? { name, kind, optional, values } : { name, kind, optional };
const spec = p('spec', 'selection');

/** What the letters and words of a target mean here. */
const Atoms: readonly RepType[] = ['sticks', 'ball-and-stick', 'spheres', 'lines', 'points', 'ellipsoids'];
const Cartoons: readonly RepType[] = ['cartoon', 'putty', 'tube', 'backbone'];
const Surfaces: readonly RepType[] = ['surface', 'mesh', 'gaussian-surface'];

type Part = 'atoms' | 'cartoons' | 'surfaces' | 'models' | 'pseudobonds';
const PartWords: Readonly<Record<string, Part>> = {
  atoms: 'atoms',
  bonds: 'atoms',
  cartoons: 'cartoons',
  ribbons: 'cartoons',
  surfaces: 'surfaces',
  models: 'models',
  pseudobonds: 'pseudobonds',
};
const PartLetters: Readonly<Record<string, Part>> = {
  a: 'atoms',
  b: 'atoms',
  c: 'cartoons',
  r: 'cartoons',
  s: 'surfaces',
  m: 'models',
  p: 'pseudobonds',
};

/** `atoms,cartoons` or `target ac`: which parts, once each. */
function readParts(a: ChimeraXArgs, words: boolean): Set<Part> {
  const parts = new Set<Part>();
  for (let t = a.peek(); t; t = a.peek()) {
    if (oneOf(t.text, ['target']) && t.text.length > 1) {
      a.next();
      const letters = a.next();
      const given = [...(letters?.text.toLowerCase() ?? '')].map((x) => PartLetters[x]);
      if (!letters || given.some((x) => !x)) {
        const said = letters ? `not '${letters.text}'` : 'one or more';
        fail('argument', `target takes letters, ${said}.`, letters?.at ?? t.at, 'a atoms, c cartoons, s surfaces.');
      }
      for (const x of given) parts.add(x);
      continue;
    }
    const names = words ? t.text.split(',').map((w) => oneOf(w, Object.keys(PartWords))) : [];
    if (!names.length || names.some((n) => !n)) break;
    a.next();
    for (const n of names) parts.add(PartWords[n!]);
  }
  return parts;
}

const PartNames = Object.keys(PartWords);

const Reps = { atoms: Atoms, cartoons: Cartoons, surfaces: Surfaces } as const;
/** What each is drawn as when it is shown. */
const Drawn = { atoms: 'sticks', cartoons: 'cartoon', surfaces: 'surface' } as const;

function display(visible: boolean) {
  return (a: ChimeraXArgs, c: Compiler): Compiled => {
    const sel = a.specOrAll([...PartNames, 'target']);
    const parts = readParts(a, true);
    a.end();
    if (parts.delete('pseudobonds')) {
      const message =
        'Pseudobonds are passed over: metal bonds are drawn with the atoms, hydrogen bonds from the Scene panel.';
      if (!parts.size) fail('unsupported', message, a.unit.at);
      c.report(warning('unsupported-argument', message, a.unit.at));
    }
    if (!parts.size) parts.add('atoms');
    const out: CommandBody[] = [];
    if (visible && parts.has('atoms') && !/^(ligand|solvent|ions|side\w+)$/i.test(sel.text)) {
      a.once(
        'backbone',
        'Mol* draws the backbone’s atoms beside a cartoon, which ChimeraX hides: `& sideonly` leaves them out.',
      );
    }
    for (const part of parts) {
      if (part === 'models')
        out.push({ kind: 'object.visibility', objects: sel.text === 'all' ? 'all' : sel, visible });
      else if (part !== 'pseudobonds') {
        const reps = visible ? [Drawn[part]] : Reps[part];
        out.push({ kind: 'display', mode: visible ? 'show' : 'hide', reps, sel, as: part });
      }
    }
    return out;
  };
}

function cartoon(visible: boolean) {
  return (a: ChimeraXArgs): Compiled => {
    const Subs = ['suppressBackboneDisplay', 'style', 'tether', 'byattribute', 'hide'] as const;
    const first = a.spec(Subs);
    const sub = first ? undefined : a.word(Subs);
    if (sub && sub !== 'suppressBackboneDisplay' && sub !== 'hide')
      fail('unsupported', `cartoon ${sub} is not read here.`, a.unit.at, 'Set the cartoon in the Scene panel.');
    let backbone: boolean | undefined;
    const suppress = () => {
      backbone = !a.bool('suppressBackboneDisplay');
    };
    if (sub === 'suppressBackboneDisplay') suppress();
    const sel = first ?? a.specOrAll(['suppressBackboneDisplay']);
    a.options({ suppressBackboneDisplay: suppress });
    if (backbone !== undefined) {
      if (backbone) return [{ kind: 'print', text: 'The backbone’s atoms are drawn beside a cartoon.' }];
      return fail(
        'unsupported-argument',
        'Mol* does not hide the backbone’s atoms beside a cartoon.',
        a.unit.at,
        'Leave them out where the atoms are shown: show /A:45 & sideonly',
      );
    }
    const show = visible && sub !== 'hide';
    const reps = show ? (['cartoon'] as const) : Cartoons;
    return [{ kind: 'display', mode: show ? 'show' : 'hide', reps, sel, as: 'cartoons' }];
  };
}

/** Its colors of the common elements (Jmol's). */
const ElementColors: Readonly<Record<string, number>> = {
  H: 0xffffff,
  N: 0x3050f8,
  O: 0xff0d0d,
  F: 0x90e050,
  NA: 0xab5cf2,
  MG: 0x8aff00,
  P: 0xff8000,
  S: 0xffff30,
  CL: 0x1ff01f,
  K: 0x8f40d4,
  CA: 0x3dff00,
  MN: 0x9c7ac7,
  FE: 0xe06633,
  CO: 0xf090a0,
  NI: 0x50d050,
  CU: 0xc88033,
  ZN: 0x7d80b0,
  SE: 0xffa100,
  BR: 0xa62929,
  I: 0x940094,
};
const CarbonColor = 0x909090;

/** Its colors of models, by their number: tan, sky blue, plum, light green, …. */
const ModelColors: readonly number[] = [
  0xd2b48c, 0x87ceeb, 0xdda0dd, 0x90ee90, 0xfa8072, 0xd3d3d3, 0xff1493, 0xffd700, 0x1e90ff, 0xa020f0,
];

/** The ways of coloring that are no color. */
const ColorBy = {
  byelement: undefined,
  byatom: undefined,
  byhetero: undefined,
  bychain: 'chain-id',
  bypolymer: 'entity-id',
  bymodel: undefined,
  bfactor: 'uncertainty',
  byattribute: undefined,
  sequential: undefined,
} as const;
const ColorNotBy: Readonly<Record<string, string>> = {
  byidentity: 'color bypolymer colors each kind of molecule.',
  bynucleotide: 'color /A red colors one chain; by residue from the Scene panel.',
  fromatoms: 'Give the same color: color #1 red',
  modify: 'Give the color itself: color #1 #ff8800',
  name: 'Give the color itself: color #1 #ff8800',
  zone: 'color #1 red target s colors a surface whole.',
  electrostatic: 'There is no command for it here.',
};
const ColorWords = [...Object.keys(ColorBy), ...Object.keys(ColorNotBy), 'target'];

/** `target ac`, or with `words` also `cartoons` at the end: what is colored or made transparent. */
function repsOf(a: ChimeraXArgs, words = false): readonly RepType[] | undefined {
  const parts = readParts(a, words);
  if (parts.delete('models') || parts.delete('pseudobonds')) {
    fail('unsupported-argument', 'Colors go on atoms, cartoons and surfaces.', a.unit.at, 'color #1 red target ac');
  }
  return parts.size ? [...parts].flatMap((x) => Reps[x as keyof typeof Reps]) : undefined;
}

const HalfBond = { halfbond: 'a bond has the colors of its two atoms.' };

/** Percent, as `transparency` has it: 0 opaque, 100 not seen. */
function percent(a: ChimeraXArgs, t = a.next()): number {
  const v = Number(t?.text.replace(/%$/, '') || 'none');
  if (!(v >= 0 && v <= 100))
    fail('argument', 'How transparent is a percentage, 0 to 100.', t?.at ?? a.unit.at, 'transparency #1 50');
  return v / 100;
}

interface ColorOptions {
  reps?: readonly RepType[];
  transparency?: number;
}
const transparent = (sel: Sel, { reps, transparency }: ColorOptions): CommandBody[] =>
  transparency === undefined ? [] : [{ kind: 'transparency', sel, transparency, ...(reps ? { reps } : {}) }];

/** What a coloring takes after its color: the parts and how transparent, in any order. */
function colorOptions(a: ChimeraXArgs, more: Readonly<Record<string, () => void>> = {}, adorns = {}): ColorOptions {
  const out: ColorOptions = { reps: repsOf(a, true) };
  a.options(
    {
      transparency: () => {
        out.transparency = percent(a);
      },
      target: () => {
        const t = a.next();
        const parts = [...(t?.text.toLowerCase() ?? '')].map((x) => PartLetters[x]);
        if (!t || parts.some((x) => !x || x === 'models' || x === 'pseudobonds'))
          fail('argument', 'target takes the letters a, c and s.', t?.at ?? a.unit.at, 'color #1 red target ac');
        out.reps = [...new Set(parts)].flatMap((x) => Reps[x as keyof typeof Reps]);
      },
      ...more,
    },
    { ...HalfBond, ...adorns },
  );
  return out;
}

function color(a: ChimeraXArgs): Compiled {
  const given = a.spec(ColorWords, true);
  const not = a.word(Object.keys(ColorNotBy));
  if (not) fail('unsupported', `color ${not} is not read here.`, a.unit.at, ColorNotBy[not]);
  const by = a.word(Object.keys(ColorBy) as (keyof typeof ColorBy)[]);
  const all = () => chimeraxText('all', a.c.state, a.unit.at);
  if (by === 'sequential') return rainbow(a, given);
  if (by === 'bfactor' || by === 'byattribute') return byAttribute(a, by, given);
  if (by) {
    // `color bychain #1` is understood too
    const sel = given ?? a.spec(ColorWords) ?? all();
    const o = colorOptions(a);
    const { reps } = o;
    const theme = ColorBy[by];
    if (theme || by === 'bymodel') {
      const color: ColorSpec = theme ? { theme } : { byStructure: ModelColors };
      return [{ kind: 'color', sel, color, ...(reps ? { reps } : {}) }, ...transparent(sel, o)];
    }
    // the atoms and their surfaces: a cartoon has no elements
    const on = reps?.filter((r) => !Cartoons.includes(r)) ?? [...Atoms, ...Surfaces];
    if (!on.length) fail('argument', 'A cartoon has no elements to color by.', a.unit.at, `color ${sel.text} bychain`);
    const colors = by === 'byhetero' ? ElementColors : { C: CarbonColor, ...ElementColors };
    return [{ kind: 'require', sel }, ...colorElements(sel, colors, on), ...transparent(sel, o)];
  }
  // `color #888`: read as a model, with no color after it
  if (given && !a.peek()) a.notAColor(given.text);
  const { rgb, alpha } = a.color(true);
  const sel = given ?? all();
  const o = colorOptions(a);
  if (alpha < 1) o.transparency ??= 1 - alpha;
  return [{ kind: 'color', sel, color: { rgb }, ...(o.reps ? { reps: o.reps } : {}) }, ...transparent(sel, o)];
}

type PaletteStops = readonly (number | readonly [number, number])[];
interface Palette {
  readonly palette: string | PaletteStops;
  /** Where its colors have values of their own. */
  readonly domain?: readonly [number, number];
}

const Palettes: Readonly<Record<string, Palette>> = {
  rainbow: { palette: 'rainbow' },
  bluered: { palette: 'blue_white_red' },
  redblue: { palette: 'red_white_blue' },
  bluewhitered: { palette: 'blue_white_red' },
  redwhiteblue: { palette: 'red_white_blue' },
  grayscale: { palette: [0x000000, 0xffffff] },
  // its colors of pLDDT, at 0, 50, 70, 90 and 100
  alphafold: {
    palette: [
      [0xff0000, 0],
      [0xffa500, 0.5],
      [0xffff00, 0.7],
      [0x6495ed, 0.9],
      [0x0000ff, 1],
    ],
    domain: [0, 100],
  },
};

function readPalette(a: ChimeraXArgs): Palette {
  const t = a.next();
  const refused = (said: string) =>
    fail(
      'unsupported-argument',
      said,
      t?.at ?? a.unit.at,
      `Palettes: ${Object.keys(Palettes).join(', ')}; or colors: palette blue:white:red`,
    );
  if (!t) return refused('palette needs a palette.');
  const back = t.text.startsWith('^');
  const text = back ? t.text.slice(1) : t.text;
  const named = !text.includes(':');
  let found = named ? Palettes[text.toLowerCase().replace(/[^a-z]/g, '')] : undefined;
  if (!named) {
    const parts = text.split(':').map((part) => {
      const [, value, name] = /^(?:(-?[\d.]+),)?(.+)$/.exec(part) ?? [];
      const c = name && chimeraxColor(name);
      return c ? { rgb: c.rgb, value: value === undefined ? undefined : +value } : undefined;
    });
    const stops = parts.flatMap((x) => (x ? [x] : []));
    const values = stops.flatMap((x) => (x.value === undefined ? [] : [x.value]));
    if (stops.length < parts.length || (values.length && values.length < parts.length))
      return refused(`'${t.text}' is no palette.`);
    const [lo, hi] = [Math.min(...values), Math.max(...values)];
    found = values.length
      ? { palette: stops.map((x) => [x.rgb, (x.value! - lo) / (hi - lo || 1)] as const), domain: [lo, hi] }
      : { palette: stops.map((x) => x.rgb) };
  }
  if (!found) return refused(`The palette '${t.text}' is not read here.`);
  if (!back) return found;
  const { palette } = found;
  if (typeof palette === 'string')
    return {
      palette:
        palette === 'rainbow' ? 'rainbow_rev' : palette === 'blue_white_red' ? 'red_white_blue' : 'blue_white_red',
    };
  return { ...found, palette: palette.map((x) => (typeof x === 'number' ? x : ([x[0], 1 - x[1]] as const))).reverse() };
}

const Attributes: Readonly<Record<string, string>> = { bfactor: 'uncertainty', occupancy: 'occupancy' };

/** `color bfactor`: from the lowest value to the highest of the atoms, unless a range is given. */
function byAttribute(a: ChimeraXArgs, by: string, given: Sel | undefined): Compiled {
  let theme = Attributes.bfactor;
  if (by === 'byattribute') {
    const t = a.next();
    const name = t?.text.replace(/^[arcm]:/, '') ?? '';
    theme = Attributes[name.toLowerCase()];
    if (!theme)
      fail(
        'unsupported',
        `color byattribute reads ${Object.keys(Attributes).join(' and ')} here${t ? `, not '${name}'` : ''}.`,
        t?.at ?? a.unit.at,
        'color bfactor #1 palette blue:white:red',
      );
  }
  const Words = ['palette', 'range', 'target', 'transparency', 'key', 'average', 'noValueColor', ...PartNames];
  const sel = given ?? a.spec(Words) ?? chimeraxText('all', a.c.state, a.unit.at);
  let palette: Palette = Palettes.bluered;
  let range: readonly [number, number] | undefined;
  const o = colorOptions(
    a,
    {
      palette: () => {
        palette = readPalette(a);
      },
      range: () => {
        const t = a.next();
        if (t?.text.toLowerCase() === 'full') return;
        const [lo, hi, more] = (t?.text ?? '').split(',').map((x) => (x.trim() ? Number(x) : Number.NaN));
        if (!(Number.isFinite(lo) && Number.isFinite(hi)) || more !== undefined || lo === hi)
          fail(
            'argument',
            'range takes the lowest and the highest value.',
            t?.at ?? a.unit.at,
            'color bfactor range 10,60',
          );
        range = [lo, hi];
      },
    },
    { key: 'a color key is in the Scene panel.', noValueColor: 'every atom has a value here.' },
  );
  const color: ColorSpec = { theme, params: { palette: palette.palette, domain: range ?? palette.domain ?? 'full' } };
  return [{ kind: 'color', sel, color, ...(o.reps ? { reps: o.reps } : {}) }, ...transparent(sel, o)];
}

/** `rainbow`, `color sequential`: residues, from the first of each chain to its last. */
function rainbow(a: ChimeraXArgs, given?: Sel): Compiled {
  const Levels = ['residues', 'chains', 'polymers', 'structures'];
  const level = (t?: Token) => {
    if (t && oneOf(t.text, Levels) === 'residues') return;
    fail(
      'unsupported-argument',
      `${a.unit.word} colors residues along a chain here.`,
      t?.at ?? a.unit.at,
      'color bychain',
    );
  };
  const sel = given ?? a.specOrAll(['level', 'palette', 'target', 'transparency', ...Levels, ...PartNames]);
  if (oneOf(a.peek()?.text ?? '', Levels)) level(a.next());
  let palette: Palette = Palettes.rainbow;
  const o = colorOptions(a, {
    level: () => level(a.next()),
    palette: () => {
      palette = readPalette(a);
    },
  });
  const color: ColorSpec = { theme: 'sequence-id', params: { palette: palette.palette } };
  return [{ kind: 'color', sel, color, ...(o.reps ? { reps: o.reps } : {}) }, ...transparent(sel, o)];
}

const Styles = { sphere: 'spheres', stick: 'sticks', ball: 'ball-and-stick' } as const;

function style(a: ChimeraXArgs): Compiled {
  const Words = [...Object.keys(Styles), 'ringFill', 'dashes'];
  const sel = a.specOrAll(Words);
  const of = a.word(Object.keys(Styles) as (keyof typeof Styles)[]);
  const other = a.peek();
  if (!of && other && !oneOf(other.text, Words))
    fail('argument', `'${other.text}' is no style of atoms.`, other.at, `style ${sel.text} stick, or ball, or sphere`);
  if (!of && !other) fail('argument', 'style needs a style.', a.unit.at, `style ${sel.text} stick, or ball, or sphere`);
  a.options({}, { ringFill: 'rings are not filled here.', dashes: 'the dashes are Mol*’s own.' });
  return of ? [{ kind: 'style', sel, style: Styles[of] }] : [];
}

/** What `surface` does beside drawing one, by its next word. */
const SurfaceSubs = ['hidePatches', 'showPatches', 'close', 'style'] as const;
const SurfaceNot: Readonly<Record<string, string>> = {
  enclose: 'One surface for each chain: surface #1',
  include: 'show ligand surfaces draws the ligand’s own.',
  resolution: 'There is no command for a smoother one here: surface #1',
  cap: 'There is no command for it here.',
  dust: 'There is no command for it here.',
  zone: 'show ligand :<5 surfaces draws the part near the ligand.',
};

function surface(visible: boolean) {
  return (a: ChimeraXArgs): Compiled => {
    const first = a.spec([...SurfaceSubs, ...Object.keys(SurfaceNot), 'color', 'transparency']);
    const not = first ? undefined : a.word(Object.keys(SurfaceNot));
    const refuse = (word: string) =>
      fail('unsupported', `surface ${word} is not read here.`, a.unit.at, SurfaceNot[word]);
    if (not) refuse(not);
    const sub = first ? undefined : a.word(SurfaceSubs);
    const sel = first ?? a.specOrAll([...Object.keys(SurfaceNot), 'color', 'transparency', 'solid', 'mesh', 'dot']);
    const show = (reps: readonly RepType[]): CommandBody => ({
      kind: 'display',
      mode: 'show',
      reps,
      sel,
      as: 'surfaces',
    });
    const hide = (reps: readonly RepType[]): CommandBody => ({
      kind: 'display',
      mode: 'hide',
      reps,
      sel,
      as: 'surfaces',
    });
    if (sub === 'style') {
      const how = a.word(['solid', 'mesh', 'dot']);
      if (!how || how === 'dot')
        fail('unsupported', 'A surface is solid or a mesh here.', a.unit.at, 'surface style #1 mesh');
      a.end();
      return how === 'mesh'
        ? [hide(['surface', 'gaussian-surface']), show(['mesh'])]
        : [hide(['mesh']), show(['surface'])];
    }
    if (!visible || sub === 'close' || sub === 'hidePatches') {
      a.end();
      return [hide(Surfaces)];
    }
    let rgb: number | undefined;
    let clear: number | undefined;
    const next = a.peek();
    const refused = next && oneOf(next.text, Object.keys(SurfaceNot));
    if (refused) refuse(refused);
    const own = 'Mol* sets it itself.';
    a.options(
      {
        color: () => {
          const c = a.color();
          rgb = c.rgb;
          if (c.alpha < 1) clear ??= 1 - c.alpha;
        },
        transparency: () => {
          clear = percent(a);
        },
      },
      { gridSpacing: own, probeRadius: own, sharpBoundaries: own, update: own, replace: own, visiblePatches: own },
    );
    return [
      show(['surface']),
      ...(rgb === undefined ? [] : [{ kind: 'color', sel, color: { rgb }, reps: Surfaces } as const]),
      ...transparent(sel, { reps: Surfaces, transparency: clear }),
    ];
  };
}

function transparency(a: ChimeraXArgs): Compiled {
  // `transparency 50`: all of it
  const bare = /^\d+(\.\d+)?%?$/.test(a.peek()?.text ?? '');
  const sel = bare ? chimeraxText('all', a.c.state, a.unit.at) : a.specOrAll();
  const transparency = percent(a);
  if (oneOf(a.peek()?.text ?? '', ['all'])) {
    a.next();
    a.end();
    return transparent(sel, { transparency });
  }
  const reps = repsOf(a, true) ?? Surfaces;
  a.end();
  return transparent(sel, { reps, transparency });
}

const LabelLevels = ['atoms', 'residues', 'models', 'bonds', 'pseudobonds'] as const;
/** An attribute as a label has it: of the residue, or of the atom where one is labelled. */
const LabelAttributes: Readonly<Record<string, (atom: boolean) => LabelPart>> = {
  name: (atom) => ({ property: atom ? 'name' : 'resn' }),
  number: () => ({ property: 'resi' }),
  chain_id: () => ({ property: 'chain' }),
  bfactor: () => ({ property: 'b' }),
  element: () => ({ property: 'elem' }),
  serial_number: () => ({ property: 'id' }),
};

function label(a: ChimeraXArgs): Compiled {
  const look = 'labels have Mol*’s look; change it in the Scene panel.';
  const Adorns = {
    height: look,
    size: look,
    color: look,
    bgColor: look,
    font: look,
    offset: look,
    onTop: look,
    position: look,
  };
  const Words = [
    ...LabelLevels,
    'text',
    'attribute',
    'delete',
    'listfonts',
    'missing',
    'orient',
    ...Object.keys(Adorns),
  ];
  const sel = a.spec(Words);
  if (!sel && a.word(['delete'])) return unlabel(a);
  const other = sel ? undefined : a.word(['listfonts', 'missing', 'orient', 'defaultHeight']);
  if (other) fail('unsupported', `label ${other} is not read here.`, a.unit.at, 'label /A:45 text "here"');
  const level = a.word(LabelLevels) ?? 'residues';
  if (level !== 'atoms' && level !== 'residues')
    fail('unsupported', `Mol* labels atoms and residues, not ${level}.`, a.unit.at, 'label :45 residues');
  const atom = level === 'atoms';
  const attribute = (name: string, at: Token['at']) =>
    LabelAttributes[name]?.(atom) ??
    fail(
      'unsupported',
      `The attribute '${name}' is not read here.`,
      at,
      `Attributes: ${Object.keys(LabelAttributes).join(', ')}.`,
    );
  let text: LabelPart[] | undefined;
  a.options(
    {
      text: () => {
        const t = a.next();
        if (!t) return fail('argument', 'text needs a text.', a.unit.at, 'label :45 text "here"');
        if (t.text === 'default') return;
        text = t.text
          .split(/(\{[^}]*\})/)
          .filter(Boolean)
          .map((part) => {
            const own = /^\{0\.(\w+)\}$/.exec(part)?.[1];
            return own ? attribute(own, t.at) : { text: part.replace(/\\n/g, '\n') };
          });
      },
      attribute: () => {
        const t = a.next();
        text = [attribute(t?.text ?? '', t?.at ?? a.unit.at)];
      },
    },
    Adorns,
  );
  if (!sel) {
    // the labels there are, changed: their look alone, which is passed over
    if (!text) {
      if (a.unit.rest.trim()) return [];
      return fail('argument', 'label needs what to label.', a.unit.at, 'label :45');
    }
    return fail('unsupported', 'The labels there are keep their text.', a.unit.at, 'label :45 text "here"');
  }
  const own: LabelPart[] = atom ? [{ property: 'name' }] : [{ property: 'resn' }, { text: ' ' }, { property: 'resi' }];
  return [{ kind: 'label', sel, text: text ?? own, each: atom ? 'atom' : 'residue' }];
}

function unlabel(a: ChimeraXArgs): Compiled {
  const sel = a.spec(LabelLevels);
  a.word(LabelLevels);
  a.end();
  return [{ kind: 'label.clear', ...(sel ? { sel } : {}) }];
}

function name(a: ChimeraXArgs, c: Compiler): Compiled {
  const sub = a.peek()?.text.toLowerCase();
  if (sub === 'list') {
    a.next();
    a.options({}, { builtins: 'the words there are for atoms complete as you type.' });
    return [{ kind: 'read', read: { kind: 'names', only: 'selections' } }];
  }
  if (sub === 'delete') {
    a.next();
    const t = a.next();
    if (!t) return fail('argument', 'name delete needs a name.', a.unit.at, 'name delete site');
    a.end();
    if (t.text.toLowerCase() === 'all') return [{ kind: 'name.remove', names: 'all' }];
    const known = c.state.name(t.text);
    if (!known) fail('no-name', `Nothing is named '${t.text}'.`, t.at, 'name list says what is.');
    return [{ kind: 'name.remove', names: [known!.name] }];
  }
  // evaluated now or later: here a name is always the atoms there were, which the printed line says
  if (sub === 'frozen') a.next();
  const t = a.next();
  if (!t) return fail('argument', 'name needs a name and what it is.', a.unit.at, 'name site ligand :<5');
  if (!/^[A-Za-z][\w+-]*$/.test(t.text))
    fail(
      'argument',
      `'${t.text}' is no name: one is a word of letters, digits, _, + and -.`,
      t.at,
      'name site ligand :<5',
    );
  const instead = `name my_${t.text} ${a.unit.rest.slice(a.unit.rest.indexOf(t.text) + t.text.length).trim() || 'sel'}`;
  const means = meaningOf(t.text);
  if (means) fail('argument', `'${t.text}' is ${means}: it could not be told from the name.`, t.at, instead);
  // (one the scene has saved is given anew, also where a text is read as from the start: _spec §12)
  const saved = [...(c.state.words?.names([]).keys() ?? [])].some((n) => n.toLowerCase() === t.text.toLowerCase());
  if (!saved && !c.state.name(t.text) && isWord(t.text, a, c))
    fail('argument', `'${t.text}' means atoms already.`, t.at, instead);
  const sel = a.spec() ?? chimeraxText('sel', c.state, a.unit.at);
  a.end();
  return [{ kind: 'name.set', name: t.text, sel }];
}

/** What a word is to the commands already, in any case; none: free to be a name. */
function meaningOf(text: string): string | undefined {
  const w = text.toLowerCase();
  if (isElement(w[0].toUpperCase() + w.slice(1)) || isElement(w.toUpperCase())) return 'an element';
  if (OwnWords.has(w)) return 'a word for atoms';
  if (chimeraxColor(text)) return 'a color';
  const words = [...ChimeraXCommands.flatMap((c) => c.words ?? []), ...ColorWords, 'to'];
  return words.some((x) => x.toLowerCase() === w) ? 'a word of the commands' : undefined;
}

function isWord(text: string, a: ChimeraXArgs, c: Compiler): boolean {
  try {
    chimeraxText(text, c.state, a.unit.at);
    return true;
  } catch {
    return false;
  }
}

function remove(a: ChimeraXArgs): Compiled {
  const What = ['atoms', 'bonds', 'pseudobonds', 'pbonds'] as const;
  const first = a.spec(What);
  const what = first ? undefined : a.word(What);
  if (what && what !== 'atoms')
    fail('unsupported', `Mol* does not take ${what} away.`, a.unit.at, 'hide /A:45 atoms takes the atoms with them.');
  const sel = first ?? a.spec();
  if (!sel) return fail('argument', 'delete needs what to delete.', a.unit.at, 'delete solvent');
  a.options({}, { attachedHyds: 'whole chains go, with their hydrogens.' });
  return [{ kind: 'hide-contents', sel, closes: true }];
}

function matchmaker(a: ChimeraXArgs): Compiled {
  const mobile = a.spec(['to']);
  if (!mobile || !a.word(['to']))
    return fail('argument', `${a.unit.word} needs what moves and what stays.`, a.unit.at, 'matchmaker #2 to #1');
  const target = a.spec();
  if (!target) return fail('argument', `${a.unit.word} needs what stays.`, a.unit.at, 'matchmaker #2 to #1');
  const align = 'the sequences are aligned Mol*’s way.';
  const refused = (what: string) => () =>
    fail(
      'unsupported-argument',
      `${a.unit.word} ${what} is not read here.`,
      a.unit.at,
      'matchmaker #2/A to #1/B names the chains',
    );
  a.options(
    {
      pairing: () => {
        const t = a.next();
        if (!t || !['bb', 'bs'].includes(t.text.toLowerCase()))
          fail(
            'unsupported-argument',
            'The two best chains are paired here.',
            t?.at ?? a.unit.at,
            'matchmaker #2/A to #1/B',
          );
      },
      bring: refused('bring'),
      showAlignment: () => {
        if (a.bool('showAlignment')) a.c.report(note('Alignments are in the Sequence panel.', a.unit.at));
      },
    },
    {
      cutoffDistance: 'pairs farther apart than 2 Å are left out.',
      alg: align,
      matrix: align,
      ssFraction: align,
      computeSS: align,
      gapOpen: align,
      gapExtend: align,
      logParameters: 'the line says what was done.',
      reportMatrix: 'the line says what was done.',
      verbose: 'the line says what was done.',
    },
  );
  return [{ kind: 'superpose', method: 'best-chains', mobile, target }];
}

function open(a: ChimeraXArgs, c: Compiler): Compiled {
  const Keywords = ['name', 'format', 'from', 'coordinates'];
  const sources: { readonly from: LoadSource; readonly name: string }[] = [];
  let format: string | undefined;
  let name: string | undefined;
  let database: string | undefined;
  let coordinates = false;
  const words = [];
  for (let t = a.peek(); t; t = a.peek()) {
    if (words.length && Keywords.includes(t.text.toLowerCase())) break;
    a.next();
    words.push(t);
  }
  const text = () => a.next()?.text ?? fail('argument', 'A value is missing.', a.unit.at, `Usage: ${a.usage}.`);
  a.options(
    {
      name: () => {
        name = text();
      },
      format: () => {
        format = text();
      },
      from: () => {
        database = text().toLowerCase();
      },
      coordinates: () => {
        coordinates = true;
      },
    },
    { autostyle: 'Mol* opens with its own style.', log: 'What was opened is said here.' },
  );
  if (!words.length) fail('argument', 'open needs what to open.', a.unit.at, `Usage: ${a.usage}.`);
  for (const { text, at } of words) {
    const from = c.state.sourceOf(text);
    if (from) {
      sources.push({ from, name: stemOf(text) });
      continue;
    }
    const why = `'${text}' is no PDB id and no file given with this script.`;
    const noFile = () => {
      const [message, hint] = c.state.noFile(text, why);
      fail('no-name', message, at, hint);
    };
    if (OnDisk.test(text)) noFile();
    const [, prefix, id] = /^(?:(\w+):)?(.*)$/.exec(text)!;
    const db = (prefix ?? database ?? (/^AF-/i.test(id) ? 'alphafold' : 'pdb')).toLowerCase();
    if (db === 'rcsb_bio' || db === 'pdbe_bio') {
      fail('unsupported', `'${db}' is not read here.`, at, `open ${id} shows the first assembly already.`);
    }
    if (db === 'alphafold') {
      const af = /^AF-/i.test(id) ? id.toUpperCase() : `AF-${id.toUpperCase()}-F1`;
      if (!/^AF-[A-Z0-9]+-F\d+$/.test(af))
        fail('argument', `'${id}' is not a UniProt accession.`, at, 'open alphafold:P69905');
      sources.push({ from: { entry: { db: 'afdb', id: af } }, name: af.toLowerCase() });
      continue;
    }
    if (!['pdb', 'rcsb', 'pdbe', 'pdbj'].includes(db)) {
      fail('unsupported', `Mol* does not open '${db}' here.`, at, 'A PDB entry, alphafold:P69905, a URL or a file.');
    }
    const pdb = pdbId(id);
    if (!pdb) {
      if (/[./\\]/.test(id)) noFile();
      fail('argument', why, at, PdbIdHint);
    }
    sources.push({ from: { entry: { db: 'pdb', id: pdb! } }, name: id.toLowerCase() });
  }
  const taken = new Set<string>();
  return sources.map(({ from, name: own }, i): CommandBody => {
    const base = name === undefined ? own : i ? `${name}_${i + 1}` : name;
    let free = c.state.freeName(base);
    for (let n = 2; taken.has(free); n++) free = c.state.freeName(`${base}_${n}`);
    taken.add(free);
    return {
      kind: 'load',
      from,
      name: free,
      molecule: c.state.nextMolecule + i,
      look: 'default',
      // the program opens it again, as another model
      copy: true,
      shown: coordinates ? 'coordinates' : 'assembly',
      ...(format ? { format } : {}),
    };
  });
}

const stemOf = (path: string) =>
  (path.split(/[?#]/)[0].split(/[\\/]/).pop() ?? path).replace(/\.(gz|zip)$/i, '').replace(/\.[^.]+$/, '');

function save(a: ChimeraXArgs): Compiled {
  const file = a.next();
  if (!file) return fail('argument', 'save needs a file’s name.', a.unit.at, 'save image.png width 1600');
  let type = /\.(\w+)$/.exec(file.text)?.[1].toLowerCase();
  let width: number | undefined;
  let height: number | undefined;
  let transparent = false;
  a.options(
    {
      width: () => {
        width = a.number('width');
      },
      height: () => {
        height = a.number('height');
      },
      transparentBackground: () => {
        transparent = a.bool('transparentBackground');
      },
      format: () => {
        type = a.text('format').toLowerCase();
      },
      pixelSize: () =>
        fail('unsupported-argument', 'An image’s size is in pixels here.', a.unit.at, `save ${file.text} width 1600`),
    },
    { supersample: 'Mol* smooths edges itself.', quality: 'Mol* uses its own.' },
  );
  const format = type === 'png' ? 'png' : type === 'jpg' || type === 'jpeg' ? 'jpeg' : undefined;
  if (!format) {
    fail(
      'unsupported',
      `save writes an image, not ${type ? `.${type}` : `'${file.text}'`}.`,
      file.at,
      `save ${stemOf(file.text)}.png, or .jpg. The session and the structures are saved from the menu.`,
    );
  }
  for (const side of [width, height])
    if (side !== undefined && !(Number.isInteger(side) && side > 0))
      fail(
        'argument',
        'An image’s width and height are whole numbers of pixels.',
        a.unit.at,
        `save ${file.text} width 1600`,
      );
  return [
    {
      kind: 'export.image',
      name: stemOf(file.text),
      format,
      ...(width ? { width } : {}),
      ...(height ? { height } : {}),
      ...(transparent ? { transparent } : {}),
    },
  ];
}

function measure(kind: 'distance' | 'angle' | 'dihedral', n: number) {
  return (a: ChimeraXArgs): Compiled => {
    const atoms = a.specs();
    if (atoms.length !== n) {
      const usage = `Write each apart: ${a.usage}.`;
      fail('argument', `${a.unit.word} takes ${n} atoms, each its specification.`, a.unit.at, usage);
    }
    const look = 'a measurement has Mol*’s look; change it in the Scene panel.';
    a.options({}, { color: look, dashes: look, radius: look, decimalPlaces: look, symbol: look, showUnits: look });
    return [{ kind: 'measure', measure: kind, atoms }];
  };
}
const unmeasure =
  (measure: 'distance' | 'angle') =>
  (a: ChimeraXArgs): Compiled => {
    const atoms = a.specs();
    a.end();
    return [{ kind: 'measure.clear', measure, ...(atoms.length ? { atoms } : {}) }];
  };

function view(a: ChimeraXArgs, c: Compiler): Compiled {
  const Subs = ['orient', 'initial', 'matrix', 'list', 'delete', 'name'] as const;
  const Adorns = {
    clip: 'nothing is cut away.',
    cofr: 'the view turns about what it frames.',
    pad: 'Mol* leaves its own margin.',
    frames: 'the view goes there at once.',
  };
  const first = a.peek();
  const Snapshot = 'view ligand frames it. A view is kept as a snapshot, in the Snapshots panel.';
  let sub: (typeof Subs)[number] | undefined;
  let sel: Sel | undefined;
  try {
    // a word cut short is one after it is no specification: `view O` frames the oxygens
    sel = a.spec([...Subs, ...Object.keys(Adorns)]);
    if (!sel) sub = a.word(Subs);
    if (sub && sub !== 'orient' && sub !== 'initial')
      fail('unsupported', `view ${sub} is not read here.`, a.unit.at, Snapshot);
    if (sub === 'initial') {
      a.end();
      return [{ kind: 'camera', action: 'reset', animate: true }];
    }
    if (sub) sel = a.spec(Object.keys(Adorns));
  } catch (e) {
    // a bare word that is no specification: a view kept by that name, in the program
    if (sub || !first || !/^\w+$/.test(first.text) || !(e instanceof ScriptError)) throw e;
    const { message, at } = e.diagnostic;
    fail('no-name', `${message}. Views are not kept by a name here.`, at, Snapshot);
  }
  if (a.maybeNumber() !== undefined) c.report(note(`frames are passed over: ${Adorns.frames}`, a.unit.at));
  a.options({}, Adorns);
  if (sel && sel.text !== 'all')
    a.once('view', 'What is in front of it stays: Mol* does not cut it away, as ChimeraX’s view does.');
  return [{ kind: 'camera', action: sub ? 'axes' : 'frame', ...(sel ? { sel } : {}), animate: true }];
}

function select(a: ChimeraXArgs): Compiled {
  const Subs = ['add', 'subtract', 'intersect', 'clear', 'up', 'down', 'zone'] as const;
  const first = a.spec(Subs);
  const sub = first ? undefined : a.word(Subs);
  if (sub === 'down') fail('unsupported', 'select down is not read here.', a.unit.at, 'undo takes select up back.');
  if (sub === 'zone')
    fail(
      'unsupported',
      'select zone is not read here.',
      a.unit.at,
      'A zone is in the specification: select ligand :<5',
    );
  if (sub === 'clear') {
    a.end();
    return [{ kind: 'select.clear' }];
  }
  if (sub === 'up') {
    a.end();
    return [{ kind: 'select.up' }];
  }
  const sel = first ?? (sub ? a.spec() : a.specOrAll());
  if (!sel) return fail('argument', `select ${sub} needs a specification.`, a.unit.at, 'select add /A:45');
  a.end();
  const mode = sub === undefined ? 'set' : sub === 'subtract' ? 'remove' : sub;
  return [{ kind: 'select', mode, sel }];
}

const Settings: Readonly<Record<string, string>> = {
  silhouettes: 'outlines are in the Scene panel’s look.',
  silhouetteWidth: 'outlines are in the Scene panel’s look.',
  silhouetteColor: 'outlines are in the Scene panel’s look.',
  silhouetteDepthJump: 'outlines are in the Scene panel’s look.',
  subdivision: 'Mol* sets the quality itself.',
  maxFrameRate: 'Mol* draws as often as it can.',
};

/** `set bgColor white`, and the settings that only adorn. */
function set(a: ChimeraXArgs): Compiled {
  const t = a.peek();
  if (!t) return fail('argument', 'set needs a setting.', a.unit.at, 'set bgColor white');
  if (oneOf(t.text, ['bgColor', 'bg_color', 'bg'])) {
    a.next();
    const { rgb } = a.color();
    a.end();
    return [{ kind: 'canvas', background: rgb }];
  }
  a.options({}, Settings);
  return [];
}

export const ChimeraXCommands: readonly ChimeraXCommand[] = [
  {
    name: 'open',
    summary: 'Open PDB entries (their first assembly), a predicted structure, a URL or a file given with the script.',
    usage: 'open 1cbs [2abc …] [coordinates] [name x] [format mmcif]',
    params: [p('source', 'text', false), p('coordinates', 'enum', true, ['coordinates']), p('name', 'name')],
    words: ['coordinates', 'name', 'format', 'from'],
    examples: ['open 1cbs', 'open 1cbs 1tqn', 'open 1cbs coordinates', 'open alphafold:P69905'],
    compile: open,
  },
  {
    name: 'close',
    summary: 'Remove structures; everything without a specification.',
    usage: 'close [#1]',
    params: [spec],
    words: ['session'],
    examples: ['close #2', 'close'],
    compile(a) {
      const Whole = ['session', 'all'] as const;
      const sel = a.spec(Whole);
      if (!sel) a.word(Whole);
      a.end();
      return [{ kind: 'object.remove', objects: sel ?? 'all' }];
    },
  },
  {
    name: 'sym',
    summary: 'Show an assembly of a structure; `~sym` goes back to the file’s coordinates.',
    usage: 'sym #1 assembly 1',
    params: [spec, p('assembly', 'text', false)],
    words: ['assembly'],
    examples: ['sym #1 assembly 1', '~sym #1'],
    compile(a) {
      const first = a.spec(['clear', 'assembly']);
      if (!first && a.word(['clear'])) return this.off!(a, a.c);
      const objects = first ?? a.specOrAll(['assembly']);
      let id: string | undefined;
      const said = 'the whole assembly is one structure.';
      a.options(
        {
          assembly: () => {
            id = a.next()?.text;
          },
        },
        { copies: said, newModel: said, surfaceOnly: 'its atoms are there too.' },
      );
      if (!id) fail('argument', 'sym needs the assembly.', a.unit.at, `sym ${objects.text} assembly 1`);
      return [{ kind: 'assembly', objects, id: id! }];
    },
    off(a) {
      const objects = a.specOrAll();
      a.end();
      return [{ kind: 'assembly', objects, id: 'model' }];
    },
  },
  ...(['show', 'hide'] as const).map(
    (verb): ChimeraXCommand => ({
      name: verb,
      ...(verb === 'show' ? { aliases: ['display'] } : {}),
      summary: `${verb === 'show' ? 'Show' : 'Hide'} atoms (without another word), cartoons, surfaces or whole models.`,
      usage: `${verb} [spec] [atoms|cartoons|surfaces|models] [target acsm]`,
      params: [spec, p('what', 'enum', true, PartNames)],
      words: [...PartNames, 'target'],
      examples: [`${verb} ligand`, `${verb} /A cartoons`, `${verb} #1 target ac`],
      compile: display(verb === 'show'),
      ...(verb === 'show' ? { off: display(false) } : {}),
    }),
  ),
  {
    name: 'cartoon',
    aliases: ['ribbon'],
    summary: 'Show the cartoon; `~cartoon` hides it.',
    usage: 'cartoon [spec] [suppressBackboneDisplay false]',
    params: [spec],
    words: ['suppressBackboneDisplay'],
    examples: ['cartoon /A', '~cartoon /A', 'cartoon suppress false'],
    compile: cartoon(true),
    off: cartoon(false),
  },
  {
    name: 'color',
    aliases: ['colour'],
    summary:
      'Color by a name or #ff8800, by element, by heteroatom (carbons stay), by chain, by kind of molecule, by structure, by B-factor or along a chain.',
    usage:
      'color [spec] red|#ff8800|byelement|byhetero|bychain|bypolymer|bymodel|bfactor|sequential [target acs] [transparency 50]',
    params: [spec, p('color', 'color', false)],
    words: [...Object.keys(ColorBy), 'target', 'transparency', 'palette', 'range'],
    colors: true,
    examples: [
      'color /A cornflower blue',
      'color #1 #800080',
      'color ligand byhetero',
      'color bychain target c',
      'color bfactor range 10,60',
    ],
    compile: color,
  },
  {
    name: 'rainbow',
    summary: 'Color residues from the first to the last, blue to red.',
    usage: 'rainbow [spec] [palette rainbow|blue:white:red] [target acs]',
    params: [spec, p('palette', 'enum', true, Object.keys(Palettes))],
    words: ['palette', 'level', 'target'],
    examples: ['rainbow', 'rainbow /A target c'],
    compile: (a) => rainbow(a),
  },
  {
    name: 'select',
    summary:
      'Select atoms, or `add`, `subtract`, `intersect`; `up` grows to whole residues, then chains (not helices), then structures; `~select` clears.',
    usage: 'select [add|subtract|intersect|up|clear] [spec]',
    params: [spec],
    words: ['add', 'subtract', 'intersect', 'up', 'clear'],
    examples: ['select ligand :<5', 'select add /A:45', 'select up', '~select'],
    compile: select,
    off(a) {
      const sel = a.spec();
      a.end();
      return [sel ? { kind: 'select', mode: 'remove', sel } : { kind: 'select.clear' }];
    },
  },
  {
    name: 'style',
    summary: 'Draw atoms as sticks, balls and sticks or spheres: those shown, and the others once they are shown.',
    usage: 'style [spec] stick|ball|sphere',
    params: [spec, p('style', 'enum', false, Object.keys(Styles))],
    words: Object.keys(Styles),
    examples: ['style ligand ball', 'style :45-50 stick', 'style ions sphere'],
    compile: style,
  },
  {
    name: 'surface',
    summary: 'Draw a surface over each chain; `~surface` takes it away, `surface style #1 mesh` makes it a mesh.',
    usage: 'surface [spec] [color tan] [transparency 50]',
    params: [spec, p('color', 'color'), p('transparency', 'number')],
    words: ['color', 'transparency', 'close', 'hidePatches', 'style'],
    colors: true,
    examples: ['surface #1', 'surface /A transparency 50', '~surface'],
    compile: surface(true),
    off: surface(false),
  },
  {
    name: 'transparency',
    summary: 'Make surfaces see-through, in percent; `target ac` atoms and cartoons.',
    usage: 'transparency [spec] 50 [target acs]',
    params: [spec, p('percent', 'number', false)],
    words: ['target', 'atoms', 'cartoons', 'surfaces'],
    examples: ['transparency #1 50', 'transparency /A 70 target c'],
    compile: transparency,
  },
  {
    name: 'label',
    summary: 'Label residues (name and number) or `atoms`; `~label` takes labels away.',
    usage: 'label spec [atoms|residues] [text "here"] [attribute name]',
    params: [p('spec', 'selection', false), p('level', 'enum', true, ['atoms', 'residues']), p('text', 'text')],
    words: ['atoms', 'residues', 'text', 'attribute', 'delete'],
    examples: ['label :45', 'label :45@CA atoms', 'label ligand text "retinoic acid"', '~label'],
    compile: label,
    off: unlabel,
  },
  {
    name: 'name',
    summary: 'Name atoms, for later specifications; `name delete` forgets, `name list` lists.',
    usage: 'name site spec',
    params: [p('name', 'name', false), spec],
    words: ['frozen', 'list', 'delete'],
    examples: ['name site ligand :<5', 'name list', 'name delete all'],
    compile: name,
  },
  {
    name: 'delete',
    summary: 'Take whole chains or molecules out of the scene (a whole structure is closed).',
    usage: 'delete spec',
    params: [p('spec', 'selection', false)],
    examples: ['delete solvent', 'delete /B'],
    compile: remove,
  },
  {
    name: 'matchmaker',
    aliases: ['mmaker'],
    summary: 'Superpose structures by sequence, on the two chains that align best.',
    usage: 'matchmaker #2 to #1',
    params: [p('spec', 'selection', false), p('to', 'selection', false)],
    words: ['to'],
    examples: ['matchmaker #2 to #1', 'matchmaker #2/A to #1/B'],
    compile: matchmaker,
  },
  {
    name: 'view',
    summary:
      'Frame everything or a specification; `orient` turns the axes to x right and y up, `initial` starts again.',
    usage: 'view [spec|orient|initial]',
    params: [spec],
    words: ['orient', 'initial'],
    examples: ['view', 'view ligand', 'view orient'],
    compile: view,
  },
  {
    name: 'turn',
    summary: 'Turn the view about an axis of the screen, in degrees.',
    usage: 'turn [x|y|z] [angle] [times]',
    params: [p('axis', 'enum', true, ['x', 'y', 'z']), p('angle', 'number'), p('times', 'int')],
    words: ['x', 'y', 'z'],
    examples: ['turn y 90', 'turn x -45'],
    compile(a) {
      const axis = a.word(['x', 'y', 'z']);
      if (!axis && a.peek())
        return fail('argument', 'turn takes its axis first: x, y or z.', a.unit.at, `turn y ${a.maybeNumber() ?? 90}`);
      // `turn` alone is `turn y 90`
      const angle = a.maybeNumber() ?? 90;
      const times = a.maybeNumber() ?? 1;
      const by = 'the whole view turns about what it frames.';
      a.options({}, { center: by, coordinateSystem: by });
      return [{ kind: 'camera.turn', axis: axis ?? 'y', angle: angle * times }];
    },
  },
  {
    name: 'zoom',
    summary: 'Move closer by a factor (2: twice as large).',
    usage: 'zoom factor',
    params: [p('factor', 'number', false)],
    examples: ['zoom 1.5', 'zoom 0.5'],
    compile(a) {
      const said = 'Its frames are passed over: the view is there at once.';
      const factor = a.maybeNumber();
      if (factor === undefined || factor <= 0)
        return fail('argument', 'zoom takes a factor over 0.', a.unit.at, 'zoom 1.5');
      // the factor is the whole way, however many frames it is spread over
      if (a.maybeNumber() !== undefined) a.c.report(note(said, a.unit.at));
      a.options(
        {
          pixelSize: () =>
            fail('unsupported-argument', 'The view is sized by a factor here.', a.unit.at, 'zoom 1.5, or view ligand'),
        },
        { frames: 'the view is there at once.' },
      );
      return [{ kind: 'camera.zoom', factor }];
    },
  },
  {
    name: 'camera',
    summary: 'With or without perspective.',
    usage: 'camera ortho|mono',
    params: [p('mode', 'enum', false, ['ortho', 'mono'])],
    words: ['ortho', 'mono'],
    examples: ['camera ortho'],
    compile(a) {
      const mode = a.word(['ortho', 'mono', 'perspective']);
      if (!mode) return fail('unsupported', 'camera takes ortho or mono here.', a.unit.at, 'camera ortho');
      a.end();
      return [{ kind: 'canvas', projection: mode === 'ortho' ? 'orthographic' : 'perspective' }];
    },
  },
  {
    name: 'distance',
    summary: 'Measure between two atoms; `~distance` removes the distances, all or those between atoms.',
    usage: 'distance /A:45@CA /A:60@CA',
    params: [p('atom1', 'selection', false), p('atom2', 'selection', false)],
    examples: ['distance /A:45@CA /A:60@CA', '~distance', '~distance /A:45@CA /A:60@CA'],
    compile: measure('distance', 2),
    off: unmeasure('distance'),
  },
  {
    name: 'angle',
    summary: 'Measure the angle of three atoms; `~angle` removes the angles.',
    usage: 'angle /A:45@N /A:45@CA /A:45@C',
    params: [p('atom1', 'selection', false), p('atom2', 'selection', false), p('atom3', 'selection', false)],
    examples: ['angle /A:45@N /A:45@CA /A:45@C'],
    compile: measure('angle', 3),
    off: unmeasure('angle'),
  },
  {
    name: 'torsion',
    summary: 'Measure the dihedral angle of four atoms.',
    usage: 'torsion /A:45@N /A:45@CA /A:45@C /A:46@N',
    params: [1, 2, 3, 4].map((n) => p(`atom${n}`, 'selection', false)),
    examples: ['torsion /A:45@N /A:45@CA /A:45@C /A:46@N'],
    compile: measure('dihedral', 4),
  },
  {
    name: 'set',
    summary: 'Set the background; settings that only adorn are passed over with a warning.',
    usage: 'set bgColor white',
    params: [p('bgColor', 'color', false)],
    words: ['bgColor'],
    colors: true,
    examples: ['set bgColor white'],
    compile: set,
    off(a, c) {
      while (a.next()) {}
      c.report(warning('unsupported-argument', '~set is ignored: what is set stays.', a.unit.at));
      return [];
    },
  },
  {
    name: 'graphics',
    summary: 'Set the background, as `set bgColor`.',
    usage: 'graphics bgColor white',
    params: [p('bgColor', 'color', false)],
    words: ['bgColor'],
    colors: true,
    examples: ['graphics bgColor white'],
    compile: (a) => {
      if (oneOf(a.peek()?.text ?? '', ['bgColor', 'silhouettes', 'quality', 'rate']) === undefined) {
        fail('unsupported', 'graphics takes bgColor here.', a.unit.at, 'graphics bgColor white');
      }
      if (oneOf(a.peek()!.text, ['bgColor'])) return set(a);
      const what = a.next()!.text;
      while (a.next()) {}
      a.c.report(warning('unsupported-argument', `graphics ${what} is ignored: ${Settings.silhouettes}`, a.unit.at));
      return [];
    },
  },
  {
    name: 'save',
    summary: 'Save an image of the view as it is then; with a width or a height alone, the other by the view’s shape.',
    usage: 'save image.png [width 1600] [height 1200] [transparentBackground true]',
    params: [p('file', 'text', false), p('width', 'int'), p('height', 'int'), p('transparentBackground', 'bool')],
    words: ['width', 'height', 'transparentBackground'],
    examples: ['save view.png', 'save view.png width 1600 height 1200 transparentBackground true'],
    compile: save,
  },
  ...(['undo', 'redo'] as const).map(
    (action): ChimeraXCommand => ({
      name: action,
      summary: action === 'undo' ? 'Undo the last step (on its own line).' : 'Redo (on its own line).',
      usage: action,
      params: [],
      examples: [action],
      compile(a) {
        a.end();
        return [{ kind: 'history', action }];
      },
    }),
  ),
];

export const ChimeraXCommandsByName: ReadonlyMap<string, ChimeraXCommand> = new Map(
  ChimeraXCommands.flatMap((c) => [c.name, ...(c.aliases ?? [])].map((n) => [n, c] as const)),
);
