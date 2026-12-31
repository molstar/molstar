/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A structure's parts as MolViewSpec nodes (`_spec` §6). What each needs of the structure is found first; a part that
// cannot be written is left out with an issue, its neighbours stay.

import { StructureElement, StructureProperties } from '@molstar/model/model/structure';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Color } from '@molstar/core/util/color';
import { decodeColor } from '@molstar/core/util/color/utils';
import type { StructPlugin } from '@molstar/struct-plugin';
import { EngineColorThemeNames, nameInWords } from '@molstar/struct-plugin/extension';
import { isCategorical, type ThemeInfo, withPalette } from '@molstar/struct-plugin/features/look/themes';
import type { PaletteValue } from '@molstar/struct-plugin/models/look-config';
import type { ViewIssue } from '@molstar/struct-plugin/mvs';
import { nearest } from '@molstar/core/util/nearest';
import { ColorNames } from '@molstar/mvs-builder/color-names';
import type { FocusOptions, PartColor, PartNode, Place, ShowOptions, StructureInfo, Where } from '../parts.js';
import type { Item } from './layout.js';
import { flatOf } from './layout.js';
import { meantBy } from './meant.js';
import { lineOf, whereOf } from './line.js';
import { lookOf } from './look.js';
import { readColor, readParams, shown } from './theme-values.js';
import { type Found, copiesOf, isNone, oneAtom, type Places, residuesOf, type Row, type Selector } from './places.js';

export interface DocNode {
  readonly kind: string;
  readonly ref?: string;
  readonly params?: Readonly<Record<string, unknown>>;
  readonly custom?: Readonly<Record<string, unknown>>;
  readonly children?: readonly DocNode[];
}

/** What is said of one structure, written. */
export interface Written {
  readonly nodes: readonly DocNode[];
  readonly focus?: { readonly found: Found; readonly options: FocusOptions; readonly isBeside: boolean };
  /** The parts that found their place here. */
  readonly there: ReadonlySet<string>;
  /** The line each node is of, for one that fails as it is made. */
  readonly lines: ReadonlyMap<DocNode, string>;
}

export interface WriteContext {
  readonly plugin: StructPlugin;
  readonly places: Places;
  readonly info: StructureInfo;
  /** What reads on the page's background. */
  readonly ink: string;
  /** The page's background, where it says one. */
  readonly paper?: string;
  issue(issue: ViewIssue): void;
  /** No such place of a part beside: an issue only when no structure has it. */
  missing(key: string, issue: ViewIssue): void;
}

const Code = {
  place: 'struct.parts.no-place',
  color: 'struct.parts.no-color',
  value: 'struct.parts.bad-value',
  atoms: 'struct.parts.not-one-atom',
  failed: 'struct.parts.function-failed',
};

/** How deep functions may return functions. */
const Depth = 8;

/** The items with every function replaced by what it returned of this structure. */
export function opened(items: readonly Item[], ctx: WriteContext, depth = 0): Said[] {
  const out: Said[] = [];
  for (const [i, of] of items.entries()) {
    if (typeof of !== 'function') {
      out.push({ item: of, key: `${i}` });
      continue;
    }
    try {
      if (depth >= Depth) throw new Error('it returns functions without end');
      // (nothing returned is nothing to say: one may be there to read what was loaded)
      for (const { item, key } of opened(flatOf(of(ctx.info)), ctx, depth + 1)) out.push({ item, key: `${i}.${key}` });
    } catch (e) {
      ctx.issue({ code: Code.failed, message: `A function of ${ctx.info.label} failed: ${firstLine(e)}` });
    }
  }
  return out;
}

const Atoms = new Set(['ball_and_stick', 'line', 'spacefill']);

/** Mol*'s own colors of a type, as the look has them. */
const themeOf = (type: string): { theme: string; params?: object } =>
  type === 'carbohydrate'
    ? { theme: 'carbohydrate-symbol' }
    : Atoms.has(type)
      ? { theme: 'element-symbol', params: { carbonColor: { name: 'chain-id', params: {} } } }
      : { theme: 'chain-id' };

/** The elements' colors, the carbons in one of the page's. */
const withCarbons = (color: string): PartColor => ({ theme: 'element-symbol', params: { carbonColor: color } });

/** Mol*'s color theme by its name, loaded when it is not there yet; none: the text says which there are. */
async function themeNamed(name: string, ctx: WriteContext) {
  const { themes } = ctx.plugin.models;
  const find = () => themes.catalog.value.find((t) => t.name === name);
  if (await themes.ensure(name)) return find();
  const names = [...new Set([...themes.catalog.value.map((t) => t.name), ...Object.keys(EngineColorThemeNames)])];
  const near = nearest(name, names);
  return `no color theme '${name.slice(0, 60)}'${near ? `; did you mean '${near}'?` : `; there is ${names.join(', ')}`}`;
}

/**
 * A theme's params as the page wrote them, by the theme's own definitions, and tried: what it throws at would take the
 * whole of what it colors. `palette` by its name or as a list too, the page's own else.
 */
function themeParams(theme: ThemeInfo, given: object, ctx: WriteContext): Record<string, unknown> | string {
  const { themes } = ctx.plugin.models;
  const has = theme.params({ structures: [ctx.info.ref] });
  const { palette, ...rest } = given as { palette?: unknown };
  const isPalette = isCategorical(has) && (typeof palette === 'string' || Array.isArray(palette));
  const read = readParams(has, isPalette ? rest : given, `the theme '${theme.name}'`);
  if (typeof read === 'string') return read;
  let params = read;
  if (isPalette || palette === undefined)
    try {
      params = withPalette(has, read, (palette as PaletteValue) ?? ctx.plugin.config.themes.palette.default);
    } catch {
      return `palette: ${shown(palette)} is none: 'default', 'colorblind', 'standard' or a list of colors`;
    }
  // (one that needs data of its own is made with it, later)
  if (theme.needs) return params;
  try {
    const { structure } = ctx.places;
    const made = themes.registry.create(theme.name, { structure }, PD.normalizeParams(has, params, 'all'));
    const [unit] = structure.units;
    if (unit && 'color' in made && typeof made.color === 'function')
      made.color(StructureElement.Location.create(structure, unit, unit.elements[0]), false);
  } catch (e) {
    return `the theme '${theme.name}' cannot be made${Object.keys(given).length ? ' with these params' : ''}: ${firstLine(e)}`;
  }
  return params;
}

export const firstLine = (e: unknown) =>
  String((e as Error)?.message ?? e)
    .split('\n')[0]
    .slice(0, 200);

/** `color` as a document's color node, of `selector` if it is not of everything; an issue's text if it is none. */
async function colorNode(
  color: PartColor,
  selector: Selector | undefined,
  ctx: WriteContext,
): Promise<DocNode | string> {
  const where = selector === undefined || selector === 'all' ? {} : { selector };
  if (typeof color === 'string') {
    const c = colorOf(color);
    return c.color ? { kind: 'color', params: { ...where, color: c.color } } : c.problem!;
  }
  const theme = await themeNamed(String(color.theme), ctx);
  if (typeof theme !== 'object') return theme ?? `no color theme '${String(color.theme)}'`;
  if (color.params !== undefined && (typeof color.params !== 'object' || !color.params || Array.isArray(color.params)))
    return `params: ${shown(color.params)} is none: { … }, what the theme '${theme.name}' has`;
  const params = themeParams(theme, { ...color.params }, ctx);
  if (typeof params === 'string') return params;
  return {
    kind: 'color',
    params: { ...where, color: 'white' },
    custom: { molstar_color_theme_name: theme.name, molstar_color_theme_params: params },
  };
}

const isTheme = (name: string) => Object.hasOwn(EngineColorThemeNames, name) || LookThemes.includes(name);
const LookThemes = ['chain-id', 'element-symbol', 'entity-id', 'residue-name', 'secondary-structure', 'sequence-id'];

/** A color a document takes, or why it is none and what to write. */
export function colorOf(text: string): { readonly color?: string; readonly problem?: string } {
  const color = readColor(text);
  if (color) return { color };
  const c = text.trim().toLowerCase();
  const near = nearest(c, Object.keys(ColorNames));
  return {
    problem: `no color '${text.slice(0, 40)}': ${isTheme(c) ? `as a theme { theme: '${c}' }` : "a CSS name or '#ff8800'"}${near && !isTheme(c) ? `; did you mean '${near}'?` : ''}`,
  };
}

/** Which of `show`'s options a type has, and what each may be. */
const Of: Readonly<Record<string, readonly string[] | 'all'>> = {
  size_factor: 'all',
  carbons: [...Atoms],
  tubular_helices: ['cartoon'],
  ignore_hydrogens: ['ball_and_stick', 'line', 'spacefill', 'surface'],
  surface_type: ['surface'],
  size_theme: ['putty'],
};
const Takes: Readonly<Record<string, readonly [is: (v: unknown) => boolean, takes: string]>> = {
  carbons: [(v) => typeof v === 'string' && !!readColor(v), "one color, 'teal' or '#008080'; a theme is `color`'s"],
  opacity: [(v) => typeof v === 'number' && v >= 0 && v <= 1, 'a number from 0 to 1'],
  size_factor: [(v) => typeof v === 'number' && v > 0 && Number.isFinite(v), 'a number, 1 as it is'],
  tubular_helices: [(v) => typeof v === 'boolean', 'true or false'],
  ignore_hydrogens: [(v) => typeof v === 'boolean', 'true or false'],
  surface_type: [(v) => v === 'molecular' || v === 'gaussian', "'molecular' or 'gaussian'"],
  size_theme: [(v) => v === 'uniform' || v === 'uncertainty', "'uniform' or 'uncertainty'"],
};

/** `show`'s options without those that are none, each said. */
function optionsOf(type: string, options: ShowOptions, say: (problem: string) => void): Record<string, unknown> {
  const out: Record<string, unknown> = {};
  for (const [k, v] of Object.entries(options)) {
    if (v === undefined || k === 'color') continue;
    const types = Of[k];
    const [is, takes] = Takes[k];
    if (types && types !== 'all' && !types.includes(type))
      say(`'${k}' does nothing here: it is of ${types.join(', ')}`);
    else if (!is(v)) say(`${k}: ${shown(v)} is none: it takes ${takes}`);
    else out[k] = v;
  }
  return out;
}

const representation = (
  type: string,
  options: Readonly<Record<string, unknown>>,
  colors: readonly DocNode[],
  custom?: DocNode['custom'],
): DocNode => {
  const { opacity, ...params } = options;
  return {
    kind: 'representation',
    params: { type, ...params },
    ...(custom ? { custom } : {}),
    children: [...colors, ...(opacity === undefined ? [] : [{ kind: 'opacity', params: { opacity } }])],
  };
};

/** The picture's colors over a representation's own: from the last that is of everything on. */
function layered(own: DocNode, over: readonly DocNode[]): readonly DocNode[] {
  const all = [own, ...over];
  let from = all.length - 1;
  while (from > 0 && all[from].params?.selector !== undefined) from--;
  return all.slice(from);
}

/** What one part is written from: itself, and which it is of the list (a function gives several). */
export interface Said {
  readonly item: PartNode;
  readonly key: string;
}

/** What is said of a structure: inside it, and beside. */
export interface SaidOf {
  readonly own: readonly Said[];
  readonly beside: readonly Said[];
}

/** The parts `inside` a structure and those `beside` it, every function asked. */
export const saidOf = (inside: readonly Item[], beside: readonly Item[], ctx: WriteContext): SaidOf => ({
  // (those inside are of this structure alone: a key of another's never meets theirs)
  own: opened(inside, ctx).map((p) => ({ ...p, key: `${ctx.info.ref}/${p.key}` })),
  beside: opened(beside, ctx),
});

/** What is said of a structure, those inside it first: of the colors the later is over the earlier. */
export async function writeParts({ own, beside }: SaidOf, ctx: WriteContext): Promise<Written> {
  const { places, info } = ctx;
  const there = new Set<string>();
  const parts = [...own, ...beside];
  const say = (item: PartNode, code: string, problem: string) =>
    ctx.issue({ code, message: `${lineOf(item)}: ${problem}` });

  const nowhere = (p: Said, hint = whatIsThere(info), problem = `no such place in ${info.label}`) => {
    const issue = { code: Code.place, message: `${lineOf(p.item)}: ${problem}`, hint };
    // (inside a structure it is of that one; beside, another may have it)
    if (own.includes(p)) ctx.issue(issue);
    else ctx.missing(p.key, issue);
    return undefined;
  };

  /** A part's place; none, and why it is said: no such place, or a text that is none. */
  const find: Find = async (p, where) => {
    const { item, key } = p;
    if (('isGiven' in item || 'ends' in item) && isNone(where))
      return nowhere(p, "What the page looked for is not there. For everything write 'all'");
    let found: Found;
    try {
      if (places.isNumbered(where)) {
        const text = lineOf(item);
        const number = /(?:^|[^#])(#[\d.,*-]*\d|#\*)(?!#)/.exec(text)?.[1] ?? '#1';
        const only =
          typeof where === 'string' ? /^(chimerax:\s*)?#[\d.,*-]+(?::\s+|(?=[/:@][^#]*$))/i.exec(where) : undefined;
        const problem = `${number} is a structure's number in a viewer`;
        if (!own.includes(p))
          ctx.missing(key, { code: Code.place, message: `${text}: ${problem}: write it inside its structure(…)` });
        else
          say(
            item,
            Code.place,
            `${problem}, and this is inside ${info.label}: ${only ? `write ${only[1] ?? ''}${(where as string).slice(only[0].length)}` : 'leave it out'}`,
          );
        return undefined;
      }
      found = await places.find(where);
    } catch (e) {
      const { code = Code.place, message, detail } = e as { code?: string; message: string; detail?: string };
      const line = await meantBy(where, places);
      if (
        (item.kind === 'label' || item.kind === 'tooltip') &&
        typeof item.text === 'string' &&
        typeof where === 'string'
      ) {
        const isSwapped = await places.find(item.text).then(
          (f) => f.loci.elements.length > 0,
          () => false,
        );
        if (isSwapped) {
          say(
            item,
            code,
            `The text first, then where. Write: ${item.kind}('${where.slice(0, 40)}', '${item.text.slice(0, 40)}')`,
          );
          return undefined;
        }
      }
      const problem = line ? `${quoted(where)} is no place. Write '${line}'` : ownWords(message);
      const hint = !line && detail ? { hint: ownWords(detail) } : {};
      ctx.issue({ code, message: `${lineOf(item)}: ${problem}`, ...hint });
      return undefined;
    }
    // (a measurement is there with all its ends)
    if (found.isElsewhere && 'ends' in item) return found;
    if (!found.loci.elements.length) {
      const copy = copyIn(where);
      const { copies } = info;
      if (copy !== undefined && !copies.includes(copy))
        return nowhere(
          p,
          copies.length
            ? `Its copies are ${copies.map((c) => `'${c}'`).join(', ')}`
            : 'There is one of each: leave `copy` out',
          `there is no copy '${copy}' in ${info.label}`,
        );
      const line = await meantBy(where, places);
      const other = otherLigand(where, info);
      if (other) return nowhere(p, `${whatIsThere(info)}. If you mean that ligand, write ${other}`);
      return line ? nowhere(p, `Write '${line}'`) : nowhere(p);
    }
    if (!('ends' in item)) there.add(key);
    // (what is there of a list is as said; what is not is told)
    for (const [i, one] of piecesOf(where).entries()) {
      const piece = `${key}/${i}`;
      const f = await places.find(one.where).catch(() => undefined);
      if (!f || f.isElsewhere) continue;
      if (f.loci.elements.length) there.add(piece);
      else {
        const problem = `${one.name} is not in ${info.label}; the rest is as said`;
        const issue = { code: Code.place, message: `${lineOf(item)}: ${problem}` };
        if (own.includes(p)) ctx.issue(issue);
        else ctx.missing(piece, issue);
      }
    }
    return found;
  };

  const colors: DocNode[] = [];
  const drawing: Shown[] = [];
  const marks: DocNode[] = [];
  const lines = new Map<DocNode, string>();
  const mark = (item: PartNode, node: DocNode) => {
    marks.push(node);
    lines.set(node, lineOf(item));
  };
  let focus: Written['focus'];
  const write = async (p: Said) => {
    const { item } = p;
    switch (item.kind) {
      case 'show': {
        const found = await find(p, item.where);
        if (!found) break;
        const type = item.type === 'sticks' ? 'ball_and_stick' : item.type;
        const nothing = nothingOf(type, found);
        if (nothing) {
          say(item, Code.place, nothing);
          break;
        }
        const { carbons, ...options } = optionsOf(type, item.options, (problem) => say(item, Code.value, problem));
        if (carbons && item.options.color !== undefined)
          say(item, Code.value, "'carbons' does nothing beside 'color', which is of every atom");
        const said = item.options.color ?? (carbons ? withCarbons(colorOf(carbons as string).color!) : undefined);
        const color = said === undefined ? undefined : await colorNode(said, undefined, ctx);
        if (typeof color === 'string') say(item, Code.color, color);
        drawing.push({
          selector: found.selector,
          type,
          options,
          color: typeof color === 'object' ? color : await typeColor(type, ctx),
          line: lineOf(item),
        });
        break;
      }
      case 'color': {
        const found = await find(p, item.where);
        const node = found && (await colorNode(item.color, found.selector, ctx));
        if (typeof node === 'string') say(item, Code.color, node);
        else if (node) colors.push(node);
        break;
      }
      case 'label': {
        const found = await find(p, item.where);
        if (!found) break;
        const one = places.one(found);
        const { text } = item;
        const texts =
          typeof text === 'string'
            ? [{ text, position: places.position(one) }]
            : residuesOf(one.loci).map((r) => ({ text: r.name, position: r.row }));
        mark(
          item,
          labelNode(texts, inkOf(item, ctx, say), sizeOf(item, say) ?? LabelSize, frontOf(item, one), ctx.paper),
        );
        break;
      }
      case 'tooltip': {
        const found = await find(p, item.where);
        if (!found) break;
        mark(item, {
          kind: 'component',
          params: { selector: found.selector },
          children: [{ kind: 'tooltip', params: { text: item.text } }],
        });
        break;
      }
      case 'distance':
      case 'angle':
      case 'dihedral': {
        const atoms = await atomsAt(p, item.ends, find, ctx, (problem) => say(item, Code.atoms, problem));
        if (atoms?.length) there.add(p.key);
        else if (atoms) nowhere(p);
        if (!atoms?.length) break;
        const [ink, size] = [inkOf(item, ctx, say), sizeOf(item, say)];
        if (item.kind !== 'dihedral') mark(item, measurementNode(item.kind, atoms, ink, size, ctx));
        else {
          const node = dihedralNode(atoms, ink, size, ctx);
          if (node) mark(item, node);
          else say(item, Code.atoms, 'three of its atoms are on one line, so it has no angle');
        }
        break;
      }
      case 'focus': {
        const found = await find(p, item.where);
        if (!found) break;
        const { from, ...rest } = item.options;
        const isSide = Array.isArray(from) && from.length === 3 && from.every(Number.isFinite) && from.some((v) => v);
        if (from !== undefined && !isSide)
          say(item, Code.value, `from: ${shown(from)} is no side: three numbers, [0, 0, 1], where it is seen from`);
        const options = isSide ? { ...rest, from: from! } : rest;
        focus = { found: places.one(found), options, isBeside: !own.includes(p) };
      }
    }
  };
  for (const p of parts) {
    try {
      await write(p);
    } catch (e) {
      say(p.item, Code.failed, firstLine(e));
    }
  }

  // (Mol*'s look is under what stands beside)
  const look: Shown[] = [];
  for (const l of own.some((p) => p.item.kind === 'show') ? [] : lookOf(ctx.plugin, info.ref)) {
    const { selector, loci } =
      l.where === 'all' ? { selector: 'all', loci: undefined } : await places.find(l.where).catch(() => Nowhere);
    // (nobody asked for what the structure has none of: a component of it would read as asked for)
    if (selector === undefined || (loci && StructureElement.Loci.isEmpty(loci))) continue;
    const color = l.color && (await colorNode(l.color, undefined, ctx));
    const own = typeof color === 'object' ? color : await typeColor(l.type, ctx);
    look.push({ selector, type: l.type, options: l.options, color: own, custom: l.custom });
  }
  const drawn = pictures([...look, ...drawing], colors, lines);
  return { nodes: [...drawn, ...marks], there, lines, ...(focus ? { focus } : {}) };
}

/** The pieces of a place that is a list of them, each to be there: `{ residues: [111, 999] }`, `[a, b]`. */
function piecesOf(where: Where | undefined): readonly { readonly name: string; readonly where: Where }[] {
  if (typeof where !== 'object') return [];
  if (Array.isArray(where))
    return where.flatMap((w) => (piecesOf(w).length ? piecesOf(w) : [{ name: whereOf(w), where: w }]));
  if ('around' in where) return [];
  const { residues } = where as Place;
  if (!Array.isArray(residues) || residues.length < 2) return [];
  return residues.map((r) => ({
    name: `residue ${typeof r === 'object' ? `${r.from}-${r.to}` : r}`,
    where: { ...(where as Place), residues: [r] },
  }));
}

const Nowhere = { selector: undefined, loci: undefined };
type Find = (p: Said, where: Where | undefined) => Promise<Found | undefined>;

interface Shown {
  readonly selector: Selector;
  readonly type: string;
  readonly options: Readonly<Record<string, unknown>>;
  readonly color: DocNode;
  readonly custom?: DocNode['custom'];
  /** None: of Mol*'s own look. */
  readonly line?: string;
}

/** (its chunk did not load: one color, and no picture less) */
const typeColor = async (type: string, ctx: WriteContext): Promise<DocNode> => {
  const node = await colorNode(themeOf(type), undefined, ctx);
  return typeof node === 'string' ? { kind: 'color', params: { color: 'gray' } } : node;
};

const OfPolymer = ['cartoon', 'backbone', 'putty'];
/** A type that has nothing to draw there; drawn anyway it would be another type, and nobody told. */
function nothingOf(type: string, found: Found): string | undefined {
  const isPolymer = OfPolymer.includes(type);
  if (!isPolymer && type !== 'carbohydrate') return undefined;
  const there = StructureElement.Loci.toStructure(found.loci);
  if (isPolymer ? there.polymerUnitCount : there.carbohydrates.elements.length) return undefined;
  return isPolymer
    ? `there is no chain to draw as ${type} there: a ligand is drawn as 'sticks' or 'spacefill'`
    : 'there is no sugar there';
}

/**
 * The colors of what is drawn after `s` in its own type, each of its place: the atoms both have are drawn twice in one
 * place, where the renderer keeps the first; in one color it is the later's, whichever is seen. One seen through hides
 * nothing.
 */
function laterOf(s: Shown, later: readonly Shown[]): DocNode[] {
  const out: DocNode[] = [];
  const own = JSON.stringify(s.color);
  for (const { type, options, color, selector } of later) {
    if (type !== s.type || (options.opacity !== undefined && options.opacity !== 1)) continue;
    // (alike from the start: nothing to say)
    if (!out.length && JSON.stringify(color) === own) continue;
    out.push(selector === 'all' ? color : { ...color, params: { selector, ...color.params } });
  }
  return out;
}

/** What is drawn, a component a place: two of one place are its two representations. */
function pictures(all: readonly Shown[], colors: readonly DocNode[], lines: Map<DocNode, string>): DocNode[] {
  const at = new Map<string, { selector: Selector; children: DocNode[] }>();
  for (const [i, s] of all.entries()) {
    const key = JSON.stringify(s.selector);
    const place = at.get(key) ?? { selector: s.selector, children: [] };
    at.set(key, place);
    const node = representation(
      s.type,
      s.options,
      layered(s.color, [...laterOf(s, all.slice(i + 1)), ...colors]),
      s.custom,
    );
    if (s.line) lines.set(node, s.line);
    place.children.push(node);
  }
  return [...at.values()].map(({ selector, children }) => ({ kind: 'component', params: { selector }, children }));
}

function inkOf(
  item: Extract<PartNode, { kind: 'label' | 'distance' | 'angle' | 'dihedral' }>,
  ctx: WriteContext,
  say: (item: PartNode, code: string, problem: string) => void,
): string {
  if (item.options.color === undefined) return ctx.ink;
  const { color, problem } = colorOf(String(item.options.color));
  if (problem) say(item, Code.color, problem);
  return color ?? ctx.ink;
}

/** The text's height a page asks for, in Å; undefined: none, or one that is none, which is said. */
function sizeOf(
  item: Extract<PartNode, { kind: 'label' | 'distance' | 'angle' | 'dihedral' }>,
  say: (item: PartNode, code: string, problem: string) => void,
): number | undefined {
  const { size } = item.options;
  if (size === undefined || (typeof size === 'number' && size > 0 && Number.isFinite(size))) return size;
  say(item, Code.value, `size: ${shown(size)} is none: it takes the text's height in Å, a number`);
  return undefined;
}

/** A text's height, in Å, that is read beside a residue. */
const LabelSize = 2;

/**
 * Text in `color` that reads over atoms of any color, `front` Å toward the viewer: edged with the page's background, with
 * its own opposite where that is not told or is as dark as the text.
 */
const inkText = (color: string, front: number, paper: string | undefined) => {
  const isPaper = paper !== undefined && isDark(paper) !== isDark(color);
  const borderColor = isPaper ? decodeColor(paper)! : isDark(color) ? 0xffffff : 0x000000;
  return { molstar_label_params: { borderColor, borderWidth: 0.3, offsetZ: front } };
};

/** Whether light is what reads on it. */
export function isDark(color: string): boolean {
  const [r, g, b] = Color.toRgb(decodeColor(color) ?? Color(0xffffff));
  return 0.299 * r + 0.587 * g + 0.114 * b < 128;
}

/**
 * How far before its own place a label is drawn, in Å. MolViewSpec draws it before all of what it names already (its
 * radius toward the viewer), so that of a whole structure is at the camera's near plane: any farther is cut off.
 */
const frontOf = ({ text }: Extract<PartNode, { kind: 'label' }>, { loci }: Found): number =>
  typeof text === 'string' && StructureElement.Loci.getBoundary(loci).sphere.radius > LargeRadius ? 0 : Beside;
/** (Å) Before the atoms it is written beside. */
const Beside = 2;
/** (Å) What is larger is no few atoms in a structure, but most of one. */
const LargeRadius = 10;

const labelNode = (
  texts: readonly { text: string; position: Selector }[],
  color: string,
  size: number,
  front: number,
  paper?: string,
): DocNode => ({
  kind: 'primitives',
  params: { label_color: color },
  custom: inkText(color, front, paper),
  children: texts.map(({ text, position }) => ({
    kind: 'primitive',
    params: { kind: 'label', text, position, label_size: size },
  })),
});

interface Atom {
  readonly row: Row;
  /** As the structure lies, its copy's place in it. */
  readonly at: Vec3;
}

/** The one atom of each end, all in one copy, none where they are of another structure; an end that is several atoms is said, never measured from their middle. */
async function atomsAt(
  p: Said,
  ends: readonly (Where | undefined)[],
  find: Find,
  ctx: WriteContext,
  say: (problem: string) => void,
): Promise<readonly Atom[] | undefined> {
  const found: Found[] = [];
  for (const end of ends) {
    const f = await find(p, end);
    if (!f) return undefined;
    found.push(f);
  }
  const elsewhere = found.filter((f) => f.isElsewhere).length;
  if (elsewhere === found.length) return [];
  if (elsewhere) {
    // (said once, not by each)
    const message = `${lineOf(p.item)}: its ends are in two structures, and it is of one`;
    ctx.missing(p.key, { code: Code.atoms, message });
    return undefined;
  }
  const copies = found.map((f) => copiesOf(f.loci)).filter((c) => c.size);
  const copy = [...(copies[0] ?? [])].find((id) => copies.every((c) => c.has(id)));
  const rows: Atom[] = [];
  for (const [i, f] of found.entries()) {
    const { loci } = ctx.places.one(f, copy);
    const atom = oneAtom(loci);
    if (Array.isArray(atom)) {
      const names = atom as readonly string[];
      const list = names.length
        ? `it is ${names.slice(0, 5).join(', ')}${names.length > 5 ? ', …' : ''}`
        : 'it has no atoms';
      // (a chain that is no word is not written: half of its name would be)
      const chain = /^chain (\w+) /.exec(names[0] ?? '')?.[1];
      say(
        `end ${i + 1} is not one atom: ${list}. Name one: { ${chain ? `chain: '${chain}', ` : ''}${names.length ? 'residue: …, ' : ''}atom: 'CA' }`,
      );
      return undefined;
    }
    const l = StructureElement.Loci.getFirstLocation(loci)!;
    const { x, y, z } = StructureProperties.atom;
    rows.push({ row: atom as Row, at: Vec3.create(x(l), y(l), z(l)) });
  }
  if (new Set(rows.map((r) => JSON.stringify(r.row))).size < rows.length) {
    say('two of its ends are the same atom');
    return undefined;
  }
  return rows;
}

/** Lines in `color`; one as light or as dark as the page is for lines alone: its number is read in the page's ink. */
const inkOfMeasure = (color: string, ink: string, paper: string | undefined) => {
  const text = paper !== undefined && isDark(paper) === isDark(color) ? ink : color;
  return { kind: 'primitives', params: { color, label_color: text }, custom: inkText(text, 4, paper) };
};

/** Its three bonds, the one it turns about whole, and what it is in degrees; undefined: it is none. */
function dihedralNode(
  atoms: readonly Atom[],
  color: string,
  size: number | undefined,
  { ink, paper }: WriteContext,
): DocNode | undefined {
  const [a, b, c, d] = atoms.map((x) => x.at);
  const isFlat = (p: Vec3, q: Vec3, r: Vec3) => {
    const angle = Vec3.angle(Vec3.sub(Vec3(), p, q), Vec3.sub(Vec3(), r, q));
    return !(Math.sin(angle) > 0.02);
  };
  if (isFlat(a, b, c) || isFlat(b, c, d)) return undefined;
  const degrees = Math.round((Vec3.dihedralAngle(a, b, c, d) * 180) / Math.PI);
  const line = (i: number, dash: number | null) => ({
    kind: 'primitive',
    params: { kind: 'tube', start: atoms[i].row, end: atoms[i + 1].row, radius: 0.06, dash_length: dash },
  });
  const { label_auto_size_scale: scale, label_auto_size_min: least } = MeasureText;
  const label_size = size ?? Math.max(least, scale * Vec3.distance(b, c));
  const position = { expressions: [atoms[1].row, atoms[2].row] };
  const look = inkOfMeasure(color, ink, paper);
  // (MolViewSpec has no dihedral: what these draw together, for who reads the document: `describe()`)
  const molstar_measurement = { kind: 'dihedral', points: atoms.map((x) => x.row) };
  return {
    ...look,
    custom: { ...look.custom, molstar_measurement, molstar_label_digits: 0 },
    children: [
      line(0, 0.2),
      line(1, null),
      line(2, 0.2),
      { kind: 'primitive', params: { kind: 'label', text: `${degrees}°`.replace('-', '−'), position, label_size } },
    ],
  };
}

const measurementNode = (
  kind: 'distance' | 'angle',
  atoms: readonly Atom[],
  color: string,
  size: number | undefined,
  { ink, paper }: WriteContext,
): DocNode => {
  const ends = atoms.map((a) => a.row);
  return {
    ...inkOfMeasure(color, ink, paper),
    children: [
      {
        kind: 'primitive',
        // (as a page says them: 2.3 Å, 109°)
        custom: { molstar_label_digits: kind === 'distance' ? 1 : 0 },
        params:
          kind === 'distance'
            ? { kind: 'distance_measurement', start: ends[0], end: ends[1], dash_length: 0.2, ...textOf(size) }
            : {
                kind: 'angle_measurement',
                a: ends[0],
                b: ends[1],
                c: ends[2],
                section_radius_scale: 0.55,
                ...textOf(size),
              },
      },
    ],
  };
};
/** As tall as a part of what it measures, and to be read at a bond's length. */
const MeasureText = { label_auto_size_scale: 0.12, label_auto_size_min: 0.65 };
const textOf = (size: number | undefined) => (size === undefined ? MeasureText : { label_size: size });

const quoted = (where: Where | undefined) => (typeof where === 'string' ? `'${where.slice(0, 60)}'` : 'It');
/** The plugin's advice in the parts' words. */
const ownWords = (message: string) =>
  message.replace(
    /A page can add it: await plugin\.targets\.addWords\('page', \[(.*?)\]\)/,
    'A word of your own: words($1)',
  );

const copyIn = (where: Where | undefined): string | undefined =>
  typeof where === 'object' && !Array.isArray(where) && 'copy' in where && where.copy !== undefined
    ? String(where.copy)
    : undefined;

/** The one ligand there is, written as `where` names another: `'resn REA'` for `'resn RET'`. */
function otherLigand(where: Where | undefined, { ligands }: StructureInfo): string | undefined {
  const names = [...new Set((ligands as readonly Place[]).map((l) => l.name))];
  // (one that is no word is nothing to write)
  if (names.length !== 1 || !/^\w{1,5}$/.test(names[0]!)) return undefined;
  if (typeof where === 'string') return /^\s*resn\s+\w{1,5}\s*$/i.test(where) ? `'resn ${names[0]}'` : undefined;
  const isNamed = typeof where === 'object' && 'name' in where && Object.keys(where).length === 1;
  return isNamed ? `{ name: '${names[0]}' }` : undefined;
}

/** What a page could have meant, of a place that is not there. */
function whatIsThere({ label, chains, ligands }: StructureInfo): string {
  const some = (names: readonly string[]) => `${names.slice(0, 6).join(', ')}${names.length > 6 ? ', …' : ''}`;
  const c = chains.length
    ? `chain${chains.length > 1 ? 's' : ''} ${some(chains.map((x) => nameInWords(String((x as Place).chain))))}`
    : 'no chains';
  const l = (ligands as readonly Place[]).map((x) => `${nameInWords(String(x.name))} ${x.residue}`);
  return `${label} has ${c} and ${l.length ? `ligand${l.length > 1 ? 's' : ''} ${some(l)}` : 'no ligand'}`;
}
