/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Where each structure lies (`_spec` §9): on another, then as its transforms say in their order, all of it one matrix.
// Worked out before anything is written of it, a pair measured once; what cannot be placed stays as it was loaded.

import { Mat3, Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import type { StructPlugin, Target } from '@molstar/struct-plugin';
import { rmsdWords } from '@molstar/struct-plugin/extension';
import type { ViewIssue } from '@molstar/struct-plugin/mvs';
import type { Moved, PartNode, Superposed, TransformParams, Where } from '../parts.js';
import { flatOf, type LaidStructure } from './layout.js';
import { lineOf, whereOf } from './line.js';
import type { Found, Places } from './places.js';
import { isNone, residuesOf } from './places.js';
import { firstLine, opened, type Said, type SaidOf, type WriteContext } from './write.js';

type Superpose = Extract<PartNode, { kind: 'superpose' }>;

/** A structure that is there, with what is said of it. */
export interface Present {
  readonly laid: LaidStructure;
  readonly ref: string;
  readonly places: Places;
  readonly ctx: WriteContext;
  said: SaidOf;
}

interface Fit extends Superposed {
  readonly matrix: Mat4;
  /** Why it says little, where it does. */
  readonly hint?: string;
}
/** Each pair as it was measured, by what was asked: the coordinates are as loaded, so nothing else is in it. */
export type Fits = Map<string, Fit>;

const Code = { place: 'struct.parts.no-place', fit: 'struct.parts.no-superposition', value: 'struct.parts.bad-value' };

interface Page {
  readonly plugin: StructPlugin;
  readonly origin: 'host' | 'url';
  /** Every structure said, there or not. */
  readonly all: readonly LaidStructure[];
  readonly there: readonly Present[];
  readonly fits: Fits;
  issue(issue: ViewIssue): void;
  isOver(): boolean;
}

/** Where a structure was put, and that in words, for `describe()`. */
export interface Placed {
  readonly matrix: Mat4;
  readonly told: string;
}

/** Where each lies, by its name, those that lie as loaded left out; what its function gave is put among what is said. */
export async function placed(page: Page): Promise<ReadonlyMap<string, Placed>> {
  const { there } = page;
  const onto = new Map<Present, { readonly part: Superpose; readonly to: Present }>();
  for (const s of there) {
    const last = lastSuperpose(s.said);
    const to = last && reference(page, s, last);
    if (to) onto.set(s, { part: last.said.item as Superpose, to });
  }
  for (const loop of loopsOf(onto)) {
    const names = loop.map(({ laid }) => nameOf(laid));
    page.issue({
      code: Code.fit,
      message: `${lineOf(onto.get(loop[0])!.part)}: ${names.join(' is on ')} is on ${names[0]}, so none of them has a place`,
      hint: 'One of them stays: leave its superpose out',
    });
    for (const s of loop) onto.delete(s);
  }

  const out = new Map<string, Placed>();
  const done = new Map<Present, Mat4>();
  const place = async (s: Present): Promise<Mat4> => {
    const known = done.get(s);
    if (known) return known;
    let at = Mat4.identity();
    const on = onto.get(s);
    const told: string[] = [];
    if (on) {
      const lead = await place(on.to);
      if (page.isOver()) return at;
      const fit = await measured(page, s, on.to, on.part);
      if (fit) {
        at = Mat4.mul(Mat4(), lead, fit.matrix);
        s.said = withTold(s, on.part, fit);
        told.push(`on ${nameOf(on.to.laid)} (${fit.text}, ${on.part.how.by ?? 'chains'})`);
        if (fit.hint) page.issue({ code: Code.fit, message: `${lineOf(on.part)}: ${fit.hint}`, isHint: true });
      }
    }
    // (each about the middle of where it is by then)
    const middle = s.places.structure.boundary.sphere.center;
    for (const { item } of [...s.said.own, ...s.said.beside]) {
      if (item.kind !== 'transform') continue;
      const by = matrixOf(item.as, Vec3.transformMat4(Vec3(), middle, at));
      if (typeof by === 'string') page.issue({ code: Code.value, message: `${lineOf(item)}: ${by}` });
      else {
        at = Mat4.mul(Mat4(), by, at);
        told.push(`${told.length ? 'then ' : ''}${movedWords(item.as)}`);
      }
    }
    done.set(s, at);
    if (!Mat4.isIdentity(at)) out.set(s.laid.name, { matrix: at, told: told.join(', ') });
    return at;
  };
  for (const s of there) {
    await place(s);
    if (page.isOver()) break;
  }
  return out;
}

/** The last one counts, one beside the structures over one inside. */
function lastSuperpose({ own, beside }: SaidOf): { said: Said; isBeside: boolean } | undefined {
  const last = (list: readonly Said[]) => list.filter((p) => p.item.kind === 'superpose').at(-1);
  const [b, o] = [last(beside), last(own)];
  return b ? { said: b, isBeside: true } : o && { said: o, isBeside: false };
}

/** The structure it goes on; none: it is that one itself, or there is none, which is said. */
function reference(
  { all, there, issue }: Page,
  s: Present,
  { said, isBeside }: NonNullable<ReturnType<typeof lastSuperpose>>,
): Present | undefined {
  const part = said.item as Superpose;
  const no = (message: string, hint?: string) => {
    issue({ code: Code.fit, message: `${lineOf(part)}: ${message}`, ...(hint ? { hint } : {}) });
    return undefined;
  };
  const { onto } = part;
  if (all.length < 2)
    return no(
      'there is one structure, and nothing to put it on',
      "Write: structure('1cbs'), structure('1cbr', superpose('1cbs'))",
    );
  if (onto === undefined) {
    const [first] = all;
    const to = there.find((t) => t.laid === first);
    if (!to)
      return no(`${sourceOf(first)}, the first structure, is not there, so the others are where they were loaded`);
    if (to !== s) return to;
    return isBeside
      ? undefined
      : no('this is the first structure: name the other', `Write: superpose('${nameOf(all[1])}')`);
  }
  const isRef = (t: Present) => t.laid.ref?.toLowerCase() === onto.trim().toLowerCase();
  const named = there.some(isRef) ? there.filter(isRef) : there.filter((t) => isNamed(t, onto));
  const others = named.filter((t) => t !== s);
  if (others.length > 1) {
    const refs = others.map((t) => t.laid.ref);
    return no(
      `there are ${others.length} structures '${onto.slice(0, 40)}', and which one is not said`,
      refs.every((r) => r !== undefined)
        ? `By its ref: superpose('${refs[0]}'); there is ${refs.map((r) => `'${r}'`).join(', ')}`
        : `Give each a ref, and name one: structure({ entry: '${onto.slice(0, 40)}', ref: 'left' }), superpose('left')`,
    );
  }
  const [to] = others;
  if (to && !(isBeside && named.includes(s))) return to;
  if (named.length) return isBeside ? undefined : no('a structure is not put on itself');
  const isSaid = all.some((l) => nameOf(l).toLowerCase() === onto.toLowerCase());
  return no(
    isSaid
      ? 'it is not there, so what goes on it is where it was loaded'
      : `there is no structure '${onto.slice(0, 40)}'`,
    isSaid ? undefined : `There is ${all.map((l) => `'${nameOf(l)}'`).join(', ')}`,
  );
}

/** What a page calls a structure: its `ref`, else its entry, else its file. */
function nameOf({ ref, part, read }: LaidStructure): string {
  if (ref !== undefined) return ref;
  if (read && 'entry' in read.origin) return read.origin.entry.id;
  return sourceOf({ part });
}
const sourceOf = ({ part }: Pick<LaidStructure, 'part'>): string => {
  const { source } = part;
  const text = typeof source === 'string' ? source : (source.entry ?? source.url ?? 'its data');
  return text.split(/[?#]/)[0].split('/').pop()!.slice(0, 40);
};
const isNamed = ({ laid, places }: Present, name: string): boolean => {
  const { source } = laid.part;
  const has = [
    laid.ref,
    nameOf(laid),
    typeof source === 'string' ? source : source.url,
    places.structure.models[0]?.entryId,
  ];
  return has.some((n) => n?.toLowerCase() === name.trim().toLowerCase());
};

/** The structures each of which is on the next, and the last on the first. */
function loopsOf(onto: ReadonlyMap<Present, { readonly to: Present }>): Present[][] {
  const loops: Present[][] = [];
  const seen = new Set<Present>();
  for (const start of onto.keys()) {
    const way: Present[] = [];
    let at: Present | undefined = start;
    while (at && !seen.has(at)) {
      seen.add(at);
      way.push(at);
      at = onto.get(at)?.to;
    }
    const from = at ? way.indexOf(at) : -1;
    if (from >= 0) loops.push(way.slice(from));
  }
  return loops;
}

// --- Measuring --------------------------------------------------------------------------------------------------------

async function measured(page: Page, s: Present, to: Present, part: Superpose): Promise<Fit | undefined> {
  const { plugin, origin, fits, issue } = page;
  const line = lineOf(part);
  const { by = 'chains', from, to: there, pairs, fit: way = 'pruned' } = part.how;
  const at = async (p: Present, where: Where): Promise<Target | undefined> => {
    let found: Found | undefined;
    try {
      found = isNone(where) ? undefined : await p.places.find(where);
    } catch (e) {
      issue({ code: Code.place, message: `${line}: ${firstLine(e)}` });
      return undefined;
    }
    if (by === 'ligands' && found?.loci.elements.length) {
      const all = residuesOf(p.places.one(found).loci);
      if (all.length > 1) {
        const { name, residue, chain } = all[0].place;
        issue({
          code: Code.fit,
          message: `${line}: ${p.ctx.info.label} has ${all.length} there, ${all
            .slice(0, 5)
            .map((r) => r.name)
            .join(', ')}${all.length > 5 ? ', …' : ''}, and one lies on one`,
          hint: `Say which: superpose('${nameOf(to.laid)}', { by: 'ligands', ${p === s ? 'from' : 'to'}: { chain: '${chain}', residue: ${residue}, name: '${name}' } })`,
        });
        return undefined;
      }
    }
    if (found?.loci.elements.length) return { structures: [p.ref], select: p.places.one(found).address };
    issue({ code: Code.place, message: `${line}: ${whereOf(where)} is not in ${p.ctx.info.label}` });
    return undefined;
  };
  const args: Record<string, unknown> = {
    reference: to.ref,
    structures: [s.ref],
    by: by === 'uniprot' ? 'db' : by,
    fit: way,
  };
  if (pairs) {
    const [here, other]: Target[][] = [[], []];
    for (const [a, b] of pairs) {
      const [x, y] = [await at(s, a), await at(to, b)];
      if (!x || !y) return undefined;
      here.push(x);
      other.push(y);
    }
    if (pairs.length < 3) {
      issue({ code: Code.fit, message: `${line}: ${pairs.length} pairs do not say how it is turned: three or more` });
      return undefined;
    }
    args.atoms = { [to.ref]: other, [s.ref]: here };
  } else {
    // (the one ligand of each: with more, which one is for the page to say)
    const [mine, its] = by === 'ligands' ? [from ?? 'ligand', there ?? 'ligand'] : [from, there];
    const x = mine === undefined ? undefined : await at(s, mine);
    const y = its === undefined ? undefined : await at(to, its);
    if ((mine !== undefined && !x) || (its !== undefined && !y)) return undefined;
    args.targets = { ...(x ? { [s.ref]: x } : {}), ...(y ? { [to.ref]: y } : {}) };
  }
  const key = JSON.stringify([s.laid.name, to.laid.name, args]);
  const known = fits.get(key);
  if (known) return known;
  if (page.isOver()) return undefined;
  const r = await (plugin.commands.run as Run)('superposition.measure', args, { origin });
  const found = r.ok ? r.value?.results[0] : undefined;
  if (!found) {
    const why = r.ok ? 'they have nothing in common' : (r.message ?? '');
    issue({
      code: Code.fit,
      message: `${line}: ${why}`,
      ...(by === 'chains' && !/nucleic acid/.test(why)
        ? { hint: "By the fold, where the sequences have little in common: { by: 'tm-align' }" }
        : {}),
    });
    return undefined;
  }
  const { rmsd, paired, pruned, tmScore, tmScoreOwn, chains } = found;
  const hint = saysLittle(found);
  const fit: Fit = {
    text: rmsdWords(found),
    rmsd,
    paired,
    ...(pruned ? { pruned } : {}),
    ...(tmScore === undefined ? {} : { tmScore }),
    ...(tmScoreOwn === undefined ? {} : { tmScoreOwn }),
    ...(chains ? { chains } : {}),
    ...(hint ? { hint } : {}),
    matrix: Mat4.fromArray(Mat4(), found.matrix, 0),
  };
  fits.set(key, fit);
  return fit;
}
/** Å over which all pairs lie far apart, and the least part of them within 2 Å for a common core. */
const Far = { rmsd: 5, core: 1 / 3 };
/** Why a fit says nothing of the two: another fold, or pairs that lie nowhere near each other. */
function saysLittle({ rmsd, paired, pruned, tmScore, tmScoreOwn = 0 }: Omit<Superposed, 'text'>): string | undefined {
  if (tmScore !== undefined) {
    const best = Math.max(tmScore, tmScoreOwn);
    return best < 0.5
      ? `the TM-score is ${best.toFixed(2)}, by the shorter of the two: below 0.5 they have not one fold, and where it lies says little`
      : undefined;
  }
  if (rmsd <= Far.rmsd || (pruned?.paired ?? 0) >= paired * Far.core) return undefined;
  return `RMSD ${rmsd.toFixed(1)} Å over ${paired}: most of it lies nowhere near its pair, so where it lies says little`;
}

type Run = (
  id: string,
  args: object,
  options: object,
) => Promise<{
  ok: boolean;
  message?: string;
  value?: { results: readonly (Omit<Superposed, 'text'> & { matrix: number[] })[] };
}>;

/** What is said of a structure, with what the page says of how well it fits in the place of its `superpose`. */
function withTold(s: Present, part: Superpose, { matrix: _, hint: _hint, ...fit }: Fit): SaidOf {
  if (!part.tell) return s.said;
  let parts: Said[];
  try {
    parts = opened(flatOf(part.tell(Object.freeze(fit))), s.ctx);
  } catch (e) {
    s.ctx.issue({
      code: 'struct.parts.function-failed',
      message: `${lineOf(part)}: its function failed: ${firstLine(e)}`,
    });
    return s.said;
  }
  if (parts.some((p) => p.item.kind === 'superpose')) {
    s.ctx.issue({
      code: Code.fit,
      message: `${lineOf(part)}: what it gives of the result has another superpose, left out`,
    });
    parts = parts.filter((p) => p.item.kind !== 'superpose');
  }
  const among = (list: readonly Said[]) =>
    list.flatMap((p) => (p.item === part ? [p, ...parts.map((q) => ({ ...q, key: `${p.key}/${q.key}` }))] : [p]));
  // (of this one alone, wherever its superpose stands)
  return s.said.own.some((p) => p.item === part)
    ? { ...s.said, own: among(s.said.own) }
    : { own: [...s.said.own, ...parts.map((q) => ({ ...q, key: `${s.ref}/then/${q.key}` }))], beside: s.said.beside };
}

// --- A transform --------------------------------------------------------------------------------------------------------

const Axes = { x: Vec3.create(1, 0, 0), y: Vec3.create(0, 1, 0), z: Vec3.create(0, 0, 1) };
/** How far from a turn a matrix may be: what a page's numbers rounded to two decimals leave. */
const Rounded = 2e-2;

/** `as` as a matrix, `middle` the thing's own where it is; else why it is none. */
export function matrixOf(as: Moved, middle: Vec3): Mat4 | string {
  if ('by' in as) {
    if (!as.by.every(Number.isFinite)) return 'it takes three numbers, in Å: [40, 0, 0]';
    return Mat4.fromTranslation(Mat4(), vec(as.by));
  }
  if ('axis' in as) {
    if (!Number.isFinite(as.angle)) return 'the angle is no number: degrees, 90';
    const axis = typeof as.axis === 'string' ? Axes[as.axis] : vec(as.axis);
    if (!(Vec3.magnitude(axis) > 0 && Vec3.magnitude(axis) < Infinity))
      return "the axis is none: 'x', 'y', 'z' or [1, 1, 0]";
    const turn = Mat4.fromRotation(Mat4(), (as.angle * Math.PI) / 180, Vec3.normalize(Vec3(), axis));
    return about(turn, middle);
  }
  return paramsMatrix(as, middle);
}

function paramsMatrix(
  { matrix, rotation, translation, rotation_center }: TransformParams,
  middle: Vec3,
): Mat4 | string {
  const isNumbers = (v: unknown, n: number): v is number[] =>
    Array.isArray(v) && v.length === n && v.every((x) => Number.isFinite(x));
  const NoTurn =
    'is no turn: it would stretch or mirror the structure. Its columns are one long and square to each other';
  if (matrix !== undefined) {
    if (!isNumbers(matrix, 16)) return 'matrix: 16 numbers, a column after the other';
    if (rotation || translation || rotation_center) return "'matrix' says all of it: leave the others out";
    const m = Mat4.fromArray(Mat4(), matrix, 0);
    const turn = m[3] === 0 && m[7] === 0 && m[11] === 0 && m[15] === 1 ? turnOf(Mat3.fromMat4(Mat3(), m)) : undefined;
    if (turn) return Mat4.setTranslation(turn, Vec3.create(m[12], m[13], m[14]));
    return m[12] === 0 && m[13] === 0 && m[14] === 0 && (m[3] || m[7] || m[11])
      ? 'matrix: its shift is in the last row: a column after the other, so [12], [13] and [14] are the shift'
      : `matrix ${NoTurn}, and the last numbers of them are 0, 0, 0, 1`;
  }
  if (rotation !== undefined && !isNumbers(rotation, 9)) return 'rotation: 9 numbers, a column after the other';
  if (translation !== undefined && !isNumbers(translation, 3)) return 'translation: three numbers, in Å';
  if (rotation_center !== undefined && rotation_center !== 'centroid' && !isNumbers(rotation_center, 3))
    return "rotation_center: 'centroid' or a point, three numbers";
  const turn = rotation ? turnOf(Mat3.fromArray(Mat3(), rotation, 0)) : Mat4.identity();
  if (!turn) return `rotation ${NoTurn}`;
  const center = rotation_center === 'centroid' ? middle : rotation_center ? vec(rotation_center) : undefined;
  const out = center ? about(turn, center) : turn;
  return translation ? Mat4.mul(Mat4(), Mat4.fromTranslation(Mat4(), vec(translation)), out) : out;
}

/** `m` as the turn its rounded numbers mean, its columns square to each other: the engine refuses less. Else none. */
function turnOf(m: Mat3): Mat4 | undefined {
  const column = (i: number) => Vec3.create(m[i * 3], m[i * 3 + 1], m[i * 3 + 2]);
  const [x, y, z] = [column(0), column(1), column(2)];
  const isNear = (a: number, b: number) => Math.abs(a - b) < Rounded;
  const isTurn =
    [x, y, z].every((v) => isNear(Vec3.magnitude(v), 1)) &&
    [Vec3.dot(x, y), Vec3.dot(y, z), Vec3.dot(x, z)].every((d) => isNear(d, 0)) &&
    Vec3.dot(Vec3.cross(Vec3(), x, y), z) > 0;
  if (!isTurn) return undefined;
  Vec3.normalize(x, x);
  Vec3.normalize(y, Vec3.scaleAndSub(Vec3(), y, x, Vec3.dot(x, y)));
  Vec3.cross(z, x, y);
  return Mat4.ofRows([
    [x[0], y[0], z[0], 0],
    [x[1], y[1], z[1], 0],
    [x[2], y[2], z[2], 0],
    [0, 0, 0, 1],
  ]);
}

const vec = (v: readonly number[]) => Vec3.create(v[0], v[1], v[2]);
/** What a transform did, for `describe()`. */
function movedWords(as: Moved): string {
  if ('by' in as) return `moved [${as.by.join(', ')}]`;
  if ('axis' in as)
    return `turned ${as.angle}° about ${typeof as.axis === 'string' ? as.axis : `[${as.axis.join(', ')}]`}`;
  return 'transformed';
}

/** `turn` about a point. */
function about(turn: Mat4, center: Vec3): Mat4 {
  const back = Mat4.fromTranslation(Mat4(), Vec3.negate(Vec3(), center));
  return Mat4.mul(Mat4(), Mat4.fromTranslation(Mat4(), center), Mat4.mul(Mat4(), turn, back));
}
