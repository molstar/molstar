/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The parts (`_spec` §2): plain values a page's scene is said with. Made here and checked for their shape, which throws
// with the line to write; what a value names (an entry, a place, a color) is looked at when it is shown (`scene.ts`).

import { nearest } from '@molstar/core/util/nearest';
import { nestingProblem } from '@molstar/struct-query-language/language/nesting';
import type { AddedWord, Around, MolQL, Place, PlaceComponent, Where } from '@molstar/struct-plugin';
import type { TooltipEvent } from '@molstar/struct-plugin/mvs';
import type { StructGroupScope } from '@molstar/struct-plugin/commands/table';

export type { AddedWord, Place, PlaceComponent, TooltipEvent };

const Brand = Symbol.for('molstar.part');
/** The shape of the values below: a part of another major is refused by name, never half read. */
export const PartVersion = 1;

export type { Around, MolQL, Where };

/** What was loaded, for a part written as a function of it. */
export interface StructureInfo {
  /** The scene's name of it. */
  readonly ref: string;
  /** Its entry, `1CBS`. */
  readonly label: string;
  /** A place a polymer chain, in the author's names. */
  readonly chains: readonly Place[];
  /** A place a ligand, the first copy's alone. */
  readonly ligands: readonly Place[];
  /** The names of the copies its assembly makes (`ASM-1`, `ASM-2`), for a place's `copy`; none: there is one of each. */
  readonly copies: readonly string[];
  /** How many models its file has. */
  readonly models: number;
}

export type StructureSource = (
  | { readonly entry: string; readonly source?: string; readonly url?: never; readonly data?: never }
  | { readonly url: string; readonly entry?: never; readonly source?: never; readonly data?: never }
  /** A file's text or bytes. */
  | {
      readonly data: string | Uint8Array | ArrayBuffer;
      readonly format: string;
      readonly entry?: never;
      readonly source?: never;
      readonly url?: never;
    }
  /** The file itself (what an `<input type="file">` gives), whose name may say its format. */
  | { readonly data: Blob; readonly entry?: never; readonly source?: never; readonly url?: never }
) & {
  /** What a file is, where its name does not say: `mmcif`, `bcif`, `pdb`, … */
  readonly format?: string;
  /** Its name on the page: two of one source need one each. */
  readonly ref?: string;
  /**
   * Default `assembly`: the biological one, the file's first. `model`: the file as it is. `symmetry_mates`: its crystal
   * neighbours within `radius` too; `symmetry`: the cells of the crystal from `ijk_min` to `ijk_max`.
   */
  readonly type?: 'assembly' | 'model' | 'symmetry_mates' | 'symmetry';
  /** Å, of `symmetry_mates`; default 5. */
  readonly radius?: number;
  /** Three numbers, as `ijk_max`. */
  readonly ijk_min?: readonly number[];
  readonly ijk_max?: readonly number[];
  readonly assembly_id?: string | number;
};

export const RepresentationTypes = [
  'cartoon',
  'ball_and_stick',
  'sticks',
  'spacefill',
  'surface',
  'line',
  'backbone',
  'putty',
  'carbohydrate',
] as const;
export type RepresentationType = (typeof RepresentationTypes)[number];

/** Of any type `color` and `opacity`; the rest are MolViewSpec's, of the types that have them. */
export interface ShowOptions {
  readonly color?: PartColor;
  /** Of atoms: the carbons' color, the other elements in their own. */
  readonly carbons?: string;
  /** From 0 to 1, as it is without it. */
  readonly opacity?: number;
  /** 1 is as it is. */
  readonly size_factor?: number;
  readonly tubular_helices?: boolean;
  readonly ignore_hydrogens?: boolean;
  readonly surface_type?: 'molecular' | 'gaussian';
  readonly size_theme?: 'uniform' | 'uncertainty';
}
/** `red`, `#ff0000`, or one of Mol*'s color themes. */
export type PartColor = string | { readonly theme: string; readonly params?: object };

export interface LabelOptions {
  readonly color?: string;
  /** The text's height in Å. */
  readonly size?: number;
}
export interface SpinOptions {
  /** Turns a second, below 0 the other way. Default 0.05: one in 20 s. */
  readonly speed?: number;
}
export interface MeasureOptions {
  /** Of the lines, the angle's sector, and the text where it reads on the background. */
  readonly color?: string;
  /** The text's height in Å; none: by how far apart the atoms are. */
  readonly size?: number;
}
export interface FocusOptions {
  /** How far around it is drawn, in Å. `0`: nothing is drawn, the camera alone goes there. */
  readonly radius?: number;
  readonly interactions?: boolean;
  /** The side it is seen from, as a direction in the picture's axes, a structure's own unless it was turned: `[0, 0, 1]`. With `radius: 0`, or of everything. */
  readonly from?: readonly number[];
}

/** What of this structure (`from`) lies on what of the other (`to`); none: of the polymer of each the two chains that align best. */
export type HowSuperposed = {
  /**
   * Which fit places it: `pruned` (default) leaves out the pairs that lie over 2 Å apart, so that what they have in
   * common lies on itself; `all` is over every pair.
   */
  readonly fit?: 'pruned' | 'all';
} & (
  | {
      /** `chains` pairs residues by their sequences; `tm-align` by the fold, for proteins of little sequence in common. */
      readonly by?: 'chains' | 'tm-align';
      readonly from?: Where;
      readonly to?: Where;
      readonly pairs?: never;
    }
  /** A ligand of each, by their common part; none: the one ligand each has. */
  | { readonly by: 'ligands'; readonly from?: Where; readonly to?: Where; readonly pairs?: never }
  /** By UniProt's numbering, where the files have it. */
  | { readonly by: 'uniprot'; readonly from?: never; readonly to?: never; readonly pairs?: never }
  /** Three pairs or more, an atom here and its own there. */
  | {
      readonly by: 'atoms';
      readonly pairs: readonly (readonly [here: Where, there: Where])[];
      readonly from?: never;
      readonly to?: never;
    }
);

/** How well one structure lies on another. */
export interface Superposed {
  /** All of it in words: `RMSD 0.42 Å over 193 of 196, 0.97 Å over all`. */
  readonly text: string;
  /** Å, over all that was paired. */
  readonly rmsd: number;
  /** How many atoms were paired. */
  readonly paired: number;
  /** Those that lie within 2 Å of their own, the others left out in rounds: the RMSD that papers quote. */
  readonly pruned?: { readonly rmsd: number; readonly paired: number };
  /** Of `tm-align`, by the length of the other's chain: above 0.5 the fold is the same. */
  readonly tmScore?: number;
  /** The same by the length of this one's own chain: a domain on a whole protein has a small one and a large one. */
  readonly tmScoreOwn?: number;
  /** The chains paired: this one's own, and the other's. */
  readonly chains?: { readonly own: string; readonly reference: string };
}

/** MolViewSpec's params of a `transform`. */
export interface TransformParams {
  readonly rotation?: readonly number[];
  readonly translation?: readonly number[];
  /** Left out: the picture's origin. */
  readonly rotation_center?: readonly number[] | 'centroid';
  readonly matrix?: readonly number[];
}
export type Moved =
  | TransformParams
  | { readonly by: readonly number[] }
  | { readonly axis: 'x' | 'y' | 'z' | readonly number[]; readonly angle: number };

/** What `make` is given. */
export interface PartContext {
  /**
   * Runs a command as `plugin.commands.run` does: `{ ok, message, value }`, what a command made is `value.ref`. One that
   * fails takes back all of this `make`. A place in its args (`{ chain, residue, atom }`) is one of this structure.
   */
  readonly run: StructGroupScope['run'];
  /** Aborted when another update comes first. */
  readonly signal: AbortSignal;
  /** The structure it is of. */
  readonly structure: StructureInfo;
}

/** A part of one's own (`definePart`). */
export interface PartDefinition<V> {
  readonly name: string;
  /**
   * Makes it, for each structure it is of, again when its value is another. What it gives back is how it goes: the refs
   * of what it made, or a function that takes it away; nothing: what its commands made goes with it. It has to end:
   * the page's update waits for it, and nobody after the next one does.
   */
  make(ctx: PartContext, value: V): Made | Promise<Made>;
  /** The same as nodes of a MolViewSpec `structure`, for `toMVS`; none: named in `lost`. */
  toMVS?(value: V, structure: StructureInfo): readonly object[];
}
export type Made = string | readonly string[] | (() => void | Promise<void>) | void;

/** A place, or `undefined` where the page looked for one and there was none (an issue: "no such place"). */
type Given<T> = { readonly where?: T; readonly isGiven?: true };

/** What the page's tooltip says: a text (a line each, the first the title), an element of its own, or nothing. */
export type TooltipWords = (e: TooltipEvent) => string | Element | null | undefined | false;

export type PartOf =
  | { readonly kind: 'structure'; readonly source: string | StructureSource; readonly inside: readonly Part[] }
  | ({ readonly kind: 'show'; readonly type: RepresentationType; readonly options: ShowOptions } & Given<Where>)
  | ({ readonly kind: 'color'; readonly color: PartColor } & Given<Where>)
  | ({
      readonly kind: 'label';
      readonly text: string | { readonly each: 'residue' };
      readonly options: LabelOptions;
    } & Given<Where>)
  | ({ readonly kind: 'tooltip'; readonly text: string } & Given<Where>)
  | { readonly kind: 'tooltips'; readonly say: TooltipWords | false }
  | { readonly kind: 'distance'; readonly ends: readonly Where[]; readonly options: MeasureOptions }
  | { readonly kind: 'angle'; readonly ends: readonly Where[]; readonly options: MeasureOptions }
  | { readonly kind: 'dihedral'; readonly ends: readonly Where[]; readonly options: MeasureOptions }
  | { readonly kind: 'spin'; readonly speed: number }
  | ({ readonly kind: 'focus'; readonly options: FocusOptions } & Given<Where>)
  | { readonly kind: 'background'; readonly color: string }
  | { readonly kind: 'words'; readonly words: readonly AddedWord[] }
  | {
      readonly kind: 'superpose';
      /** The other's name; none: the first structure of the page. */
      readonly onto?: string;
      readonly how: HowSuperposed;
      /** (not `then`: a value with one is a promise to JavaScript, and an `await` would call it) */
      readonly tell?: (r: Superposed) => Part;
    }
  | { readonly kind: 'transform'; readonly as: Moved }
  | { readonly kind: 'own'; readonly of: PartDefinition<never>; readonly value: unknown };

export type PartNode = PartOf & { readonly [Brand]: typeof PartVersion };

/** A part; a list of parts is one, a function of what was loaded is one, and nothing is one (`ligand && focus(ligand)`). */
export type Part = PartNode | readonly Part[] | ((s: StructureInfo) => Part) | null | undefined | false;

declare const Whole: unique symbol;
/** A structure's own part: beside another structure, never in it. */
export type StructurePart = PartNode & { readonly [Whole]: true };
/** What a structure has in it: any part but a structure. */
export type InnerPart =
  | (PartNode & { readonly [Whole]?: never })
  | readonly InnerPart[]
  | ((s: StructureInfo) => Part)
  | null
  | undefined
  | false;

// --- What is one ----------------------------------------------------------------------------------------------------

/** (its own, not the plugin's: a value of the plugin's here is the plugin in the start of a page that has one part) */
class PartError extends Error {
  override name = 'CodedError';
  readonly code = 'struct.parts.not-a-part';
}
export const refuse = (message: string): Error => new PartError(message);
const isObject = (v: unknown): v is Record<PropertyKey, unknown> => typeof v === 'object' && v !== null;
export const isPartNode = (v: unknown): v is PartNode => isObject(v) && Brand in v;

/** What `v` is called in a message: short, never a file's text. */
export function called(v: unknown): string {
  if (Array.isArray(v)) return 'a list';
  if (typeof v === 'function') return 'a function';
  if (isObject(v)) return `{ ${Object.keys(v).slice(0, 4).join(', ')} }`;
  return typeof v === 'string' ? `'${v.length > 60 ? `${v.slice(0, 60)}…` : v}'` : String(v);
}

const isDocument = (v: unknown): boolean =>
  isObject(v) &&
  (typeof v.getState === 'function' ||
    (isObject(v.root) && v.root.kind === 'root') ||
    Symbol.for('molstar.mvs-source') in v);

/** What a page says a color with most: a text among the parts that is one is a background. */
const Colorful =
  /^(?:#[0-9a-f]{3,8}|(?:rgb|hsl)a?\(.*\)|(?:dark|light)?(?:white|black|gr[ae]y|red|green|blue|navy|yellow|orange|pink|purple|cyan|teal|gold|silver|beige|ivory|snow|transparent))$/i;
const Entry = /^(?:\d[a-z0-9]{3}|pdb_[a-z0-9]{8}|AF-.+)$/i;
const Areas = ['all', 'polymer', 'protein', 'nucleic', 'ligand', 'water', 'ion'];

/** `v` as it is written, short. */
function written(v: unknown): string {
  if (typeof v === 'string') return called(v);
  if (!isObject(v) || Array.isArray(v)) return called(v);
  const fields = Object.entries(v).map(([k, x]) => `${k}: ${isObject(x) ? '…' : called(x)}`);
  return `{ ${fields.slice(0, 4).join(', ')}${fields.length > 4 ? ', …' : ''} }`;
}

/** The line that says what `v` seems to mean; `source`: the structure it was written in. */
function lineFor(v: unknown, source?: string | StructureSource): string {
  if (typeof v === 'string') {
    const t = v.trim();
    if (Entry.test(t) || /[./]/.test(t)) {
      const one = `structure(${called(t)})`;
      return source === undefined ? one : `structure(${written(source)}), ${one}: two beside each other`;
    }
    const type = t.toLowerCase().replaceAll('-', '_');
    if ((RepresentationTypes as readonly string[]).includes(type)) return `show('${type}')`;
    if (Areas.includes(type)) return `show('sticks', '${type}')`;
    if (Colorful.test(t)) return `background(${called(t)})`;
  } else if (isObject(v)) {
    const has = (...names: string[]) => names.some((k) => k in v);
    if (typeof v.structure === 'string' && Object.keys(v).length === 1) return `structure(${called(v.structure)})`;
    if (has('theme')) return `color(${written(v)})`;
    if (has('entry', 'url', 'data')) return `structure(${written(v)})`;
    if (has('assembly_id', 'format', 'ref') || v.type === 'model' || v.type === 'assembly') {
      const of =
        typeof source === 'object' ? source : { [Entry.test(source ?? '1cbs') ? 'entry' : 'url']: source ?? '1cbs' };
      const all: Record<string, unknown> = { ...of, ...v };
      // (an entry's file has its own format)
      if ('entry' in all) delete all.format;
      return `structure(${Object.keys(all).join() === 'entry' ? called(all.entry) : written(all)})`;
    }
    if (isMolQL(v)) return "show('sticks', MolQL)";
    if (has('color')) return `color(${called(v.color)})`;
    if (has('background')) return `background(${called(v.background)})`;
    if (Object.keys(v).length && Object.keys(v).every((k) => PlaceNames.includes(k) || k === 'around'))
      return `show('sticks', ${written(v)})`;
    if ('then' in v) return 'await it first: mount(element, await parts)';
  }
  return "structure('1cbs', show('cartoon', 'polymer'))";
}

/** Why `v` is no part, with the line to write; undefined: it is one. Told without its code (`SceneSpec.is`). */
export function notAPart(v: unknown, source?: string | StructureSource): string | undefined {
  if (v === null || v === undefined || v === false || typeof v === 'function') return undefined;
  if (Array.isArray(v)) {
    for (const x of v) {
      const why = notAPart(x, source);
      if (why) return why;
    }
    return undefined;
  }
  if (isPartNode(v)) {
    const version = (v as { [Brand]: unknown })[Brand];
    return version === PartVersion
      ? undefined
      : `This part is of another version of @molstar/parts-extension (${String(version)}, here ${PartVersion}): the page has two copies of it, keep one`;
  }
  if (isDocument(v))
    return 'A MolViewSpec document is a scene of its own, not a part: mount(element, document), and say the rest in it';
  return `${called(v)} is not a part. Write: ${lineFor(v, source)}`;
}

/** Whether `v` is the parts' to show or to refuse: a part, nothing, a function, or a list with no other scene's alone. */
export const isOfParts = (v: unknown): v is Part =>
  v === null || v === false || typeof v === 'function' || isPartNode(v) || Array.isArray(v);

const part = (of: PartOf): PartNode => Object.freeze({ ...of, [Brand]: PartVersion }) as PartNode;

const PlaceNames = ['chain', 'residue', 'residues', 'insertion', 'name', 'atom', 'alt', 'copy', 'structure'];
/** What another program or a reader's habit calls a place's fields. */
const Meant: Readonly<Record<string, string>> = {
  resi: 'residue',
  resid: 'residue',
  resno: 'residue',
  resn: 'name',
  resname: 'name',
  chain_id: 'chain',
  chainId: 'chain',
  asym_id: 'chain',
  atomName: 'atom',
  atom_name: 'atom',
  ligand: 'name',
};
const isComponentName = (k: string) =>
  /^(?:beg_|end_)?(?:label|auth)_|^(?:pdbx_PDB_ins_code|type_symbol|atom_id|instance_id)$/.test(k);

/** Whether `v` has the shape the builder gives; what is in it is looked at when it is shown. */
export const isMolQL = (v: unknown): v is MolQL =>
  isObject(v) && isObject(v.head) && typeof v.head.name === 'string' && (v.args === undefined || isObject(v.args));

/** Whether `v` can only be a place, what is around one, or MolQL: each of its names one of theirs. */
export const isPlace = (v: unknown): v is Place | PlaceComponent | Around | MolQL =>
  isObject(v) &&
  Object.keys(v).length > 0 &&
  (isMolQL(v) ||
    ('around' in v
      ? Object.keys(v).every((k) => k === 'around' || k === 'radius')
      : Object.keys(v).every((k) => PlaceNames.includes(k) || isComponentName(k))));

/** A symbol of the builder as code writes it: `MS.struct.generator.atomGroups`. */
const symbolName = (v: unknown): string | undefined => {
  const id = typeof v === 'function' ? (v as { id?: unknown }).id : undefined;
  if (typeof id !== 'string') return undefined;
  return `MS.${id.replace(/^structure-query/, 'struct').replace(/-([a-z])/g, (_, c: string) => c.toUpperCase())}`;
};

/** Throws at a symbol of the builder that was not called, as deep as it is; each object once (`seen`). */
function checkCalled(v: unknown, seen = new Set<unknown>()): void {
  const name = symbolName(v);
  if (name) throw refuse(`${name} is a function: call it, ${name}()`);
  if (!isObject(v) || seen.has(v)) return;
  seen.add(v);
  for (const x of Object.values(v)) checkCalled(x, seen);
}

/** MolQL, or a symbol of it: first whether anything can walk it at all (`_spec` §4). */
function checkMolQL(v: unknown, line: string): void {
  const problem = nestingProblem(v);
  if (problem) throw refuse(`This MolQL cannot be read. ${problem} ${line}`);
  checkCalled(v);
}

/** What is meant as MolQL and is not it, as the line to write. */
function meantAsMolQL(v: Record<PropertyKey, unknown>): string | undefined {
  if (typeof v.kind === 'string' && v.kind.endsWith('-loci'))
    return "A Loci is atoms of one loaded structure: say where they are, { chain: 'A', residue: 45 }, or give its MolQL, StructureElement.Loci.toExpression(loci)";
  for (const k of ['expression', 'molql'])
    if (isMolQL(v[k]))
      return `${called(v)} has its MolQL inside. Write that alone: ${k === 'molql' ? 'selector' : 'query'}.${k}`;
  if (typeof v.expression !== 'string') return undefined;
  const { language = 'mol-script', expression } = v;
  const text = `${language === 'pymol' ? '' : `${String(language).replace('-', '')}: `}${expression}`;
  return `A query is a text with its language before it: ${text.includes("'") ? JSON.stringify(text) : `'${text}'`}`;
}

/** Throws at what cannot be a place at all; one that names nothing there, or came out undefined, is an issue. */
function checkWhere(v: unknown, line: string): void {
  if (v === undefined || typeof v === 'string') return;
  if (typeof v === 'function' || isMolQL(v)) checkMolQL(v, line);
  if (isMolQL(v)) return;
  if (Array.isArray(v)) {
    for (const x of v) checkWhere(x, line);
    return;
  }
  if (!isObject(v) || isPartNode(v))
    throw refuse(
      `${called(v)} is no place: 'ligand', 'chain A and resi 45-60' or { chain: 'A', residue: 45 }. ${line}`,
    );
  if ('around' in v) {
    if (typeof v.radius !== 'number') throw refuse("Around what, and how far? { around: 'ligand', radius: 5 }");
    const more = Object.keys(v).find((k) => k !== 'around' && k !== 'radius');
    if (more)
      throw refuse(
        `What is around a place has no '${more}': { around: 'ligand', radius: 5 }${PlaceNames.includes(more) ? `, the place in it: { around: { ${more}: ${called(v[more])} }, radius: 5 }` : ', whole residues'}`,
      );
    return checkWhere(v.around, line);
  }
  const meant = meantAsMolQL(v);
  if (meant) throw refuse(meant);
  for (const k of Object.keys(v)) {
    if (PlaceNames.includes(k) || isComponentName(k)) continue;
    const name = Object.hasOwn(Meant, k) ? Meant[k] : nearest(k, PlaceNames);
    throw refuse(
      `A place has no '${k}'${name ? `: write { ${name}: ${called(v[k])} }` : `; it has ${PlaceNames.join(', ')}`}`,
    );
  }
}

/** Arguments past those a part has: refused, with the line that says both places, or whose the options are. */
function checkCount(args: readonly unknown[], n: number, name: string, first: string): void {
  if (args.length <= n) return;
  const [a, b] = [args[1], args[n]];
  if (name === 'show' && typeof b === 'string' && Colorful.test(b))
    throw refuse(`A color is an option: show(${first}, ${written(a)}, { color: ${called(b)} })`);
  if (typeof a === 'string' && typeof b === 'string')
    throw refuse(
      `${name} takes one place: ${name}(${first}, '${a} and ${b}'), or either: [${called(a)}, ${called(b)}]`,
    );
  if (name === 'color' && isObject(b) && Object.keys(b).some((k) => ShowNames.includes(k)))
    throw refuse(`${called(b)} is of show: show('cartoon', ${written(a)}, ${written({ color: args[0], ...b })})`);
  if (isObject(a) && isObject(b))
    throw refuse(`${name} takes one place, or a list of them: ${name}(${first}, [${written(a)}, ${written(b)}])`);
  throw refuse(
    `${name} takes ${n === 1 ? 'one argument' : `${n} arguments`}, here ${args.length}: ${called(b)} would be left out`,
  );
}

function checkOptions(v: unknown, names: readonly string[], of: string): asserts v is object {
  if (!isObject(v) || Array.isArray(v) || isPartNode(v))
    throw refuse(`${called(v)} is no options: ${of} takes { ${names.join(', ')} }`);
  for (const k of Object.keys(v)) {
    if (names.includes(k)) continue;
    const near = nearest(k, names);
    throw refuse(`${of} has no '${k}'${near ? `; did you mean '${near}'?` : `; it has ${names.join(', ')}`}`);
  }
}

// --- The parts ------------------------------------------------------------------------------------------------------

const isData = (v: unknown) => v instanceof ArrayBuffer || ArrayBuffer.isView(v) || v instanceof Blob;
const Sources = [
  'entry',
  'source',
  'url',
  'data',
  'format',
  'ref',
  'type',
  'assembly_id',
  'radius',
  'ijk_min',
  'ijk_max',
];

/**
 * A structure, and what is said of it: a PDB entry (`1cbs`, `pdb_00001cbs`), an AlphaFold DB one (`AF-P04637-F1`), a
 * file (`./my.cif`, `https://…/x.pdb.gz`). An entry shows its biological assembly. With no `show` inside it has Mol*'s own look.
 */
export function structure(source: string | StructureSource, ...inside: InnerPart[]): StructurePart {
  if (typeof source !== 'string') {
    if (isData(source))
      throw refuse(
        `A file is its structure's data. Write: structure({ data: ${source instanceof Blob ? 'file' : "bytes, format: 'bcif'"} })`,
      );
    if (typeof (source as { then?: unknown })?.then === 'function')
      throw refuse('Await it first: structure({ data: await file })');
    const line = "Write: structure('1cbs'), structure('./my.cif') or structure({ url, format: 'pdb' })";
    if (!isObject(source) || Array.isArray(source) || isPartNode(source))
      throw refuse(`${called(source)} is no structure. ${line}`);
    checkOptions(source, Sources, 'structure({ … })');
    const said = ['entry', 'url', 'data'].filter((k) => k in source);
    if (!said.length || said.filter((k) => source[k as 'url'] !== undefined).length > 1)
      throw refuse(`A structure is one of entry, url and data. ${line}`);
    if (source.entry !== undefined && 'format' in source)
      throw refuse(
        `An entry's file has its own format: leave 'format' out. A file of yours: structure({ url, format })`,
      );
  }
  const why = notAPart(inside, source);
  if (why) throw refuse(why);
  return part({ kind: 'structure', source, inside }) as StructurePart;
}

const ShowNames = [
  'color',
  'carbons',
  'opacity',
  'size_factor',
  'tubular_helices',
  'ignore_hydrogens',
  'surface_type',
  'size_theme',
];
/** Options where a place could be: with one of `names`, and nothing of a place. */
const isOptions = (v: unknown, names: readonly string[]) =>
  isObject(v) &&
  !Array.isArray(v) &&
  Object.keys(v).some((k) => names.includes(k)) &&
  !Object.keys(v).some((k) => k === 'around' || PlaceNames.includes(k));
/** The place given, an `undefined` one too: one looked for and not found is not everything. */
const given = (args: readonly unknown[]) =>
  args.length ? { where: args[0] as Where | undefined, isGiven: true as const } : {};

/** Draws what is there: `show('cartoon', 'polymer')`, `show('sticks', 'ligand', { color: 'gold' })`; no place: everything. */
export function show(type: RepresentationType | 'ball-and-stick', where?: Where, options?: ShowOptions): PartNode;
export function show(type: RepresentationType | 'ball-and-stick', options: ShowOptions): PartNode;
export function show(asked: RepresentationType | 'ball-and-stick', ...rest: unknown[]): PartNode {
  // (a command's and Mol*'s own name of it)
  const type = asked === 'ball-and-stick' ? 'ball_and_stick' : asked;
  const line = "Write: show('cartoon', 'polymer')";
  if (!RepresentationTypes.includes(type)) {
    const asked = String(type).toLowerCase().replaceAll('-', '_');
    const near = RepresentationTypes.find((t) => t === asked) ?? nearest(asked, RepresentationTypes);
    throw refuse(
      `There is no representation ${called(type)}${near ? `; did you mean '${near}'?` : `; there is ${RepresentationTypes.join(', ')}`}`,
    );
  }
  // (options with no place before them: everything, so drawn)
  const [where, options = {}] = isOptions(rest[0], ShowNames) ? [undefined, rest[0]] : rest;
  const isPlaced = rest.length > 0 && !isOptions(rest[0], ShowNames);
  if (typeof options === 'string' || Array.isArray(options)) checkCount([type, ...rest], 2, 'show', `'${type}'`);
  checkCount([type, ...rest], isPlaced ? 3 : 2, 'show', `'${type}'`);
  checkWhere(where, line);
  checkOptions(options, ShowNames, `show('${type}', …)`);
  const { color: own } = options as ShowOptions;
  if (own !== undefined && typeof own !== 'string' && !(isObject(own) && 'theme' in own))
    throw refuse(`${called(own)} is no color. Write: show('${type}', 'polymer', { color: 'red' })`);
  return part({ kind: 'show', type, options, ...(isPlaced ? given([where]) : {}) });
}

/** Colors what is drawn there, the later over the earlier: `color('red', 'resi 45-60')`, `color({ theme: 'chain-id' })`. */
export function color(what: PartColor, ...rest: [where?: Where]): PartNode {
  if (typeof what === 'function' || (isObject(what) && !('theme' in what)))
    throw refuse(
      "A color is a name, '#ff8800' or { theme: 'chain-id' }. Of one's own values: a color(…) a residue, in a list: rows.map((r) => color(r.color, { residue: r.residue }))",
    );
  if (typeof what === 'string' && typeof rest[0] === 'string' && Colorful.test(rest[0]) && !Colorful.test(what))
    throw refuse(`The color first, then where: color(${called(rest[0])}, ${called(what)})`);
  if (typeof what !== 'string' && !isObject(what))
    throw refuse(`${called(what)} is no color. Write: color('red', 'resi 45-60')`);
  if (isObject(what)) checkOptions(what, ['theme', 'params'], 'A theme');
  checkCount([what, ...rest], 2, 'color', written(what));
  checkWhere(rest[0], "What, then where: color('red', 'resi 45-60')");
  return part({ kind: 'color', color: what, ...given(rest) });
}

/** A text at a place: `label('Holds it', { chain: 'A', residue: 111 })`; `{ each: 'residue' }` names each residue there. */
export function label(what: string | { readonly each: 'residue' }, where: Where, options: LabelOptions = {}): PartNode {
  const text = typeof what === 'string' ? what : 'text';
  if (isObject(what) && !('each' in what)) throw refuse(`The text first, then where: label('Text', ${called(what)})`);
  if (typeof what !== 'string' && !(isObject(what) && what.each === 'residue'))
    throw refuse(`${called(what)} is no text. Write: label('Holds it', { chain: 'A', residue: 111 })`);
  // (a place that came out undefined is told from one forgotten)
  if (arguments.length < 2) throw refuse(`A label of what? label('${text.slice(0, 40)}', 'ligand')`);
  checkWhere(where, "The text, then where: label('Holds it', { chain: 'A', residue: 111 })");
  checkCount([...arguments], typeof options === 'string' ? 2 : 3, 'label', called(text));
  checkOptions(options, ['color', 'size'], 'label(…)');
  return part({ kind: 'label', text: what, options, where, isGiven: true });
}

/**
 * What the pointer finds there. A text at a place, under what Mol* says of it: `tooltip('Holds the acid', 'resi 111+132')`.
 * All of it in the page's words: `tooltip((e) => e.at?.residue === 111 ? 'Holds the acid' : e.label)`, where nothing given
 * back is no tooltip; none at all: `tooltip(false)`.
 */
export function tooltip(text: string, where: Where): PartNode;
export function tooltip(say: TooltipWords | false): PartNode;
export function tooltip(...args: unknown[]): PartNode {
  const [what, where] = args;
  const line = "tooltip('Holds the acid', { chain: 'A', residue: 111 })";
  if (typeof what === 'function' || what === false) {
    if (args.length > 1)
      throw refuse(
        `A function is of the whole picture, and is told where the pointer is: tooltip((e) => …). A text: ${line}`,
      );
    return part({ kind: 'tooltips', say: what as TooltipWords | false });
  }
  if (typeof what !== 'string') throw refuse(`${called(what)} is no text. Write: ${line}, or tooltip((e) => e.label)`);
  if (args.length < 2) throw refuse(`A tooltip of what? ${line}. Of everything: tooltip((e) => e.label)`);
  checkWhere(where as Where, `The text, then where: ${line}`);
  checkCount(args, 2, 'tooltip', called(what));
  return part({ kind: 'tooltip', text: what, where: where as Where, isGiven: true });
}

/** `n` places, then options, or the line to write. */
function ends(args: readonly unknown[], n: number, name: string, line: string) {
  if (args.length < n || args.length > n + 1) throw refuse(`${name} is between ${n} atoms. Write: ${line}`);
  const options = args[n] ?? {};
  for (const where of args.slice(0, n)) checkWhere(where, `Write: ${line}`);
  checkOptions(options, ['color', 'size'], name);
  return { ends: args.slice(0, n) as Where[], options: options as MeasureOptions };
}

/** The distance between two atoms, drawn and said: `distance({ residue: 111, atom: 'NE' }, { residue: 200, atom: 'O1' })`. */
export function distance(from: Where, to: Where, options?: MeasureOptions): PartNode;
export function distance(...args: unknown[]): PartNode {
  const line = "distance({ residue: 111, atom: 'NE' }, { residue: 200, atom: 'O1' })";
  return part({ kind: 'distance', ...ends(args, 2, 'A distance', line) });
}

/** The angle at the second of three atoms. */
export function angle(from: Where, at: Where, to: Where, options?: MeasureOptions): PartNode;
export function angle(...args: unknown[]): PartNode {
  const line = "angle({ residue: 1, atom: 'N' }, { residue: 1, atom: 'CA' }, { residue: 1, atom: 'C' })";
  return part({ kind: 'angle', ...ends(args, 3, 'An angle', line) });
}

/** The torsion about the middle two of four atoms, from -180° to 180° (IUPAC's sign). */
export function dihedral(a: Where, b: Where, c: Where, d: Where, options?: MeasureOptions): PartNode;
export function dihedral(...args: unknown[]): PartNode {
  const line =
    "dihedral({ residue: 1, atom: 'C' }, { residue: 2, atom: 'N' }, { residue: 2, atom: 'CA' }, { residue: 2, atom: 'C' })";
  return part({ kind: 'dihedral', ...ends(args, 4, 'A dihedral', line) });
}

/**
 * Turns the camera about the picture until the reader takes hold of it; still for who asked their system for less
 * motion. Beside the structures: `spin()`, slower `spin({ speed: 0.02 })`.
 */
export function spin(options: SpinOptions = {}): PartNode {
  if (typeof options === 'number') throw refuse(`The speed by its name: spin({ speed: ${options} })`);
  checkOptions(options, ['speed'], 'spin(…)');
  const { speed = 0.05 } = options;
  if (!(typeof speed === 'number' && speed !== 0 && Math.abs(speed) <= 1))
    throw refuse(
      `speed: ${called(speed)} is none: turns a second, up to 1. Write: spin({ speed: 0.05 }); without a spin, leave it out`,
    );
  return part({ kind: 'spin', speed });
}

/** Looks at a place closely: the camera goes there, what is around it is drawn. The last one counts. */
export function focus(where: Where, options: FocusOptions = {}): PartNode {
  // (a place that came out undefined is told from one forgotten)
  if (!arguments.length) throw refuse("Focus on what? focus('ligand')");
  checkWhere(where, "Write: focus('ligand')");
  if (typeof options === 'string' || arguments.length > 2)
    throw refuse(
      typeof where === 'string' && typeof options === 'string'
        ? `focus takes one place: focus('${where} and ${options}'), or either: focus(['${where}', '${options}'])`
        : "focus takes a place and options: focus('ligand', { radius: 0 })",
    );
  checkOptions(options, ['radius', 'interactions', 'from'], 'focus(…)');
  return part({ kind: 'focus', options, where, isGiven: true });
}

/** The picture's background; without it, or with `transparent`, the element's own is seen. */
export function background(color: string): PartNode {
  if (typeof color !== 'string') throw refuse(`${called(color)} is no color. Write: background('white')`);
  if (arguments.length > 1) throw refuse(`background takes a color alone: background(${called(color)})`);
  return part({ kind: 'background', color });
}

/** One's own words for places, read in every text of the page: `words({ name: 'pocket', select: 'resi 111+132', about: '…' })`. */
export function words(...added: (AddedWord | readonly AddedWord[])[]): PartNode {
  const list = added.flat() as AddedWord[];
  const line = "Write: words({ name: 'pocket', select: 'resi 111+132', about: 'Holds the ligand' })";
  for (const w of list) {
    if (!isObject(w) || typeof w.name !== 'string') throw refuse(`${called(w)} is no word. ${line}`);
    if (!('select' in w) || typeof w.select === 'string') continue;
    checkWhere(w.select, line);
    if (!isMolQL(w.select)) throw refuse(`${called(w.select)}: a word selects by a text or by MolQL. ${line}`);
  }
  return part({ kind: 'words', words: list });
}

// --- Where a structure lies ---------------------------------------------------------------------------------------

const OnAnother = "structure('1cbr', superpose('1cbs'))";
const HowNames = ['by', 'from', 'to', 'pairs', 'fit'];
const Ways: readonly string[] = ['chains', 'tm-align', 'ligands', 'uniprot', 'atoms'];

/**
 * Puts a structure on another: inside the one that moves, `superpose('1cbs')`; beside the structures, each on it. No
 * name: on the first. `then` gives parts of how well they fit: `(r) => label(r.text, 'polymer')`.
 */
export function superpose(onto?: string, how?: HowSuperposed, then?: (r: Superposed) => Part): PartNode;
export function superpose(onto: string, then: (r: Superposed) => Part): PartNode;
export function superpose(how: HowSuperposed, then?: (r: Superposed) => Part): PartNode;
export function superpose(then: (r: Superposed) => Part): PartNode;
export function superpose(...args: unknown[]): PartNode {
  const said = args.filter((a) => a !== undefined);
  if (said.some(isPartNode) || said.filter((a) => typeof a === 'string').length > 1)
    throw refuse(`superpose is written in the structure that moves, with the other's name: ${OnAnother}`);
  const onto = typeof said[0] === 'string' ? said.shift() : undefined;
  const how = isObject(said[0]) ? said.shift()! : {};
  const then = typeof said[0] === 'function' ? said.shift() : undefined;
  if (said.length)
    throw refuse(
      `${called(said[0])}: superpose takes a name, how, and what to do with the result: superpose('1cbs', { by: 'tm-align' }, (r) => label(r.text, 'polymer'))`,
    );
  if (isObject(how) && ('method' in how || 'align' in how))
    throw refuse("It is 'by': superpose('1cbs', { by: 'tm-align' })");
  checkOptions(how, HowNames, 'superpose(…)');
  const {
    by = 'chains',
    from,
    to,
    pairs,
    fit,
  } = how as {
    by?: string;
    from?: Where;
    to?: Where;
    pairs?: unknown;
    fit?: unknown;
  };
  if (fit !== undefined && fit !== 'pruned' && fit !== 'all')
    throw refuse(`fit: ${called(fit)} is none: 'pruned' leaves the far pairs out, 'all' does not`);
  if (!Ways.includes(by)) throw refuse(`There is no way ${called(by)} to superpose; there is ${Ways.join(', ')}`);
  const line = "Write: superpose('1cbs', { from: 'chain A', to: 'chain B' })";
  checkWhere(from, line);
  checkWhere(to, line);
  if (by === 'atoms' || pairs !== undefined) {
    const isPairs = Array.isArray(pairs) && pairs.every((p) => Array.isArray(p) && p.length === 2);
    if (by !== 'atoms' || !isPairs || from !== undefined || to !== undefined)
      throw refuse(
        "Atoms are paired, each here with its own there: superpose('1cbs', { by: 'atoms', pairs: [[{ residue: 10, atom: 'CA' }, { residue: 12, atom: 'CA' }], …] })",
      );
    for (const pair of pairs as Where[][]) for (const where of pair) checkWhere(where, line);
  }
  if (by === 'uniprot' && (from !== undefined || to !== undefined))
    throw refuse("By UniProt the numbering says what lies on what: leave 'from' and 'to' out");
  return part({
    kind: 'superpose',
    ...(onto === undefined ? {} : { onto: onto as string }),
    how: how as HowSuperposed,
    ...(then ? { tell: then as (r: Superposed) => Part } : {}),
  });
}

// (a list of any length to the types: one a page holds in a `const` first is that to TypeScript)
const isTriple = (v: unknown) => Array.isArray(v) && v.length === 3 && v.every((x) => typeof x === 'number');

/** Moves a structure, in Å along the picture's axes: `structure('1cbr', superpose('1cbs'), translate([40, 0, 0]))`. */
export function translate(by: readonly number[]): PartNode {
  if (arguments.length !== 1 || !isTriple(by))
    throw refuse('translate takes how far along each of x, y and z, in Å: translate([40, 0, 0])');
  return part({ kind: 'transform', as: { by } });
}

/** Turns a structure about its own middle, in degrees: `rotate('y', 90)`, about any axis `rotate([1, 1, 0], 45)`. */
export function rotate(axis: 'x' | 'y' | 'z' | readonly number[], angle: number): PartNode {
  const isAxis = axis === 'x' || axis === 'y' || axis === 'z' || isTriple(axis);
  if (arguments.length !== 2 || !isAxis || typeof angle !== 'number')
    throw refuse("rotate takes an axis, 'x', 'y', 'z' or three numbers, and degrees: rotate('y', 90)");
  return part({ kind: 'transform', as: { axis, angle } });
}

const TransformNames = ['rotation', 'translation', 'rotation_center', 'matrix'];
/** MolViewSpec's `transform`, as it is: a `rotation` is 9 numbers, a `matrix` 16, a column after the other. */
export function transform(params: TransformParams): PartNode {
  checkOptions(params, TransformNames, 'transform({ … })');
  if (arguments.length !== 1 || !Object.keys(params).length)
    throw refuse("transform takes MolViewSpec's params: transform({ rotation, translation }) or transform({ matrix })");
  return part({ kind: 'transform', as: params as TransformParams });
}

// --- One's own ------------------------------------------------------------------------------------------------------

/**
 * A part that makes what no other says, with the plugin's commands: `const x = definePart({ name: 'x', make: … })`, then
 * `x(value)` among the parts. Define it once, outside of what runs again: each one defined is another part. What parts
 * can say needs none of it: a function that returns parts is a part of your own.
 */
export function definePart<V = any>(
  definition: PartDefinition<V>,
): (...value: undefined extends V ? [value?: V] : [value: V]) => PartNode {
  const line = "Write: definePart({ name: 'mine', async make({ run, structure }, value) { … } })";
  if (!isObject(definition) || typeof definition.make !== 'function' || typeof definition.name !== 'string')
    throw refuse(
      `A part of one's own has a name and what makes it. ${line}. A function that returns parts is one too, and needs none of it`,
    );
  checkOptions(definition, ['name', 'make', 'toMVS'], 'definePart({ … })');
  const { name } = definition;
  if (!/^[a-z][\w-]{0,39}$/i.test(name)) throw refuse(`${called(name)} is no name: a word, as 'membrane'. ${line}`);
  return (...[value]) => part({ kind: 'own', of: definition as unknown as PartDefinition<never>, value });
}
