/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The rule of an app's document (`@molstar/mvs` › load.md §7) by what a person sees, over plain objects: what the
// random test holds the plugin to. It does not say which of several alike things is which, but gives every picture that
// is right: a thing said the same stays as it is, one said differently is the same thing changed. Every structure has a
// mark, which no document carries: by it the test knows when what the app put on one is on another.

/** What a page says of a part and a person may change, each a thing of its own. */
export interface Look {
  color: string;
  size: number;
  opacity: number;
}
export interface Part extends Look {
  at: number;
  type: string;
  ref?: string;
}
export interface Structure {
  mark: number;
  url: string;
  moved: boolean;
  ref?: string;
  parts: Part[];
}
export interface Doc {
  structures: Structure[];
  background?: string;
  camera?: number;
}

/** What is there of one part: as it was said last, and as it is. */
export interface PartNow {
  said: Part;
  there: boolean;
  look: Look;
  hidden: boolean;
}
export interface StructureNow {
  said: Structure;
  there: boolean;
  parts: PartNow[];
  /** The app's components on it: the mark of the structure each was put on. */
  apps: number[];
}

export const Names = ['main', 'other'] as const;
export type Name = (typeof Names)[number];
/** What two documents made; several of them where nobody can tell which of those alike is which. */
export type Scene = Record<Name, StructureNow[]>;

export interface World {
  scenes: Scene[];
  docs: Record<Name, Doc>;
  /** Opened from a session, no update since: what its document said of the camera is the saved one's. */
  opened?: boolean;
  /** No update yet: false. */
  loaded: boolean;
  canvas: { now: string; before?: string; said?: string };
  /** `now` 0: the canvas framed it. `due`: named while there is nothing to apply it to. */
  camera: { now: number; said?: number; due?: number };
}

export const newWorld = (background: string): World => ({
  scenes: [{ main: [], other: [] }],
  docs: { main: { structures: [] }, other: { structures: [] } },
  loaded: false,
  canvas: { now: background },
  camera: { now: 0 },
});

const partText = (p: Part) => JSON.stringify([p.at, p.type, p.color, p.size, p.opacity, p.ref]);
const structureText = (s: Structure) => JSON.stringify([s.url, s.moved, s.ref, s.parts.map(partText)]);
/** The same, whatever the order of its parts. */
const looseText = (s: Structure) => JSON.stringify([s.url, s.moved, s.ref, s.parts.map(partText).sort()]);
/** What makes two the same thing said differently: a name, else the address, else the place. */
const structureKey = (s: Structure) => `${s.ref} ${s.url}`;
const partKey = (p: Part) => (p.ref ? `ref ${p.ref}` : `at ${p.at}`);

/**
 * Which old one each new one may be: of one key, as many as there are of both, and of those that say the same as many
 * as there are of both. All the ways.
 */
function ways(olds: { key: string; text: string }[], news: { key: string; text: string }[]): (number | undefined)[][] {
  let all: (number | undefined)[][] = [news.map(() => undefined)];
  for (const key of new Set(news.map((n) => n.key))) {
    const o = olds.flatMap((x, i) => (x.key === key ? [i] : []));
    const n = news.flatMap((x, i) => (x.key === key ? [i] : []));
    const texts = [...new Set(n.map((i) => news[i].text))];
    const count = (is: number[], of: { text: string }[], text: string) => is.filter((i) => of[i].text === text).length;
    const equal = new Map(texts.map((t) => [t, Math.min(count(o, olds, t), count(n, news, t))]));
    const found: [number, number][][] = [];
    const visit = (at: number, free: number[], pairs: [number, number][]) => {
      if (at === n.length) {
        const same = (t: string) => pairs.filter(([a, b]) => news[a].text === t && olds[b].text === t).length;
        if (pairs.length === Math.min(o.length, n.length) && texts.every((t) => same(t) === equal.get(t)))
          found.push(pairs);
        return;
      }
      for (const b of free)
        visit(
          at + 1,
          free.filter((x) => x !== b),
          [...pairs, [n[at], b]],
        );
      if (n.length > o.length) visit(at + 1, free, pairs);
    };
    visit(0, o, []);
    all = all.flatMap((a) =>
      found.map((pairs) => {
        const out = [...a];
        for (const [i, b] of pairs) out[i] = b;
        return out;
      }),
    );
  }
  return all;
}

const lookOf = ({ color, size, opacity }: Part): Look => ({ color, size, opacity });
const fresh = (p: Part): PartNow => ({ said: p, there: true, look: lookOf(p), hidden: false });
const freshStructure = (s: Structure): StructureNow => ({ said: s, there: true, parts: s.parts.map(fresh), apps: [] });

/** A part that `p` says now. */
function partAfter(was: PartNow | undefined, p: Part): PartNow {
  if (!was) return fresh(p);
  // removed: away until it is said differently
  if (!was.there) return partText(was.said) === partText(p) ? was : fresh(p);
  // another type is another picture, in the component there was: one hidden stays so
  if (was.said.type !== p.type) return { ...fresh(p), hidden: was.hidden };
  const look = { ...was.look } as Record<keyof Look, unknown>;
  for (const k of ['color', 'size', 'opacity'] as const) if (was.said[k] !== p[k]) look[k] = p[k];
  return { ...was, said: p, look: look as unknown as Look };
}

/** What a structure that `s` says now may be. */
function structureAfter(was: StructureNow | undefined, s: Structure): StructureNow[] {
  if (!was) return [freshStructure(s)];
  // removed, all of it: said again the same it stays away, else it is back (another order of parts is no difference)
  if (!was.there) return looseText(was.said) === looseText(s) ? [{ ...was, said: s }] : [freshStructure(s)];
  const side = (p: Part) => ({ key: partKey(p), text: partText(p) });
  return ways(
    was.parts.map((p) => side(p.said)),
    s.parts.map(side),
  ).map((of) => ({
    ...was,
    said: s,
    parts: s.parts.map((p, i) => partAfter(of[i] === undefined ? undefined : was.parts[of[i]!], p)),
  }));
}

const unique = <T>(xs: T[]): T[] => [...new Map(xs.map((x) => [JSON.stringify(x), x])).values()];
const isSame = (a: string[], b: string[]) => a.length === b.length && a.every((x, i) => x === b[i]);

/** Whether the app's component on `s`, or on none, is not where the marks say: not of two that say the same. */
const isStrayed = (old: StructureNow[], next: StructureNow[]) =>
  old.some((o) => {
    if (!o.there || !o.apps.length) return false;
    const on = next.find((s) => s.apps.includes(o.apps[0]));
    const its = next.find((s) => s.said.mark === o.said.mark && structureKey(s.said) === structureKey(o.said));
    if (on === its) return false;
    return !on || !its || structureText(on.said) !== structureText(its.said);
  });

export interface Seen {
  /** The picture there is, in lines; none: it was not seen. */
  lines: string[] | undefined;
  /** Nothing is said to be a guess: a stray is none of the scenes. */
  isCertain?: boolean;
  hasCanvas: boolean;
  camera?: 'apply' | 'keep' | 'orientation';
}

/**
 * The world after `name` says `doc`, its scenes those that look as what is there: none, and the plugin is wrong.
 * `strayed`: in each of them what the app put on a structure is on another. `unsure`: some say the same, so which is
 * which may be a guess.
 */
export function update(
  w: World,
  name: Name,
  doc: Doc,
  seen: Seen,
): { world: World; strayed: boolean; unsure: boolean } {
  const side = (s: Structure) => ({ key: structureKey(s), text: structureText(s) });
  const scenes: Scene[] = [];
  const strays: boolean[] = [];
  const news = doc.structures.map(side);
  for (const scene of w.scenes) {
    const old = scene[name];
    const isThere = (s: StructureNow) => !s.there || !seen.lines || seen.lines.includes(lineOf(name, s));
    for (const of of ways(
      old.map((s) => side(s.said)),
      news,
    )) {
      let all: StructureNow[][] = [[]];
      doc.structures.forEach((s, i) => {
        const may = unique(structureAfter(of[i] === undefined ? undefined : old[of[i]!], s)).filter(isThere);
        all = all.flatMap((a) => may.map((x) => [...a, x]));
      });
      for (const next of all) {
        const s = { ...scene, [name]: next };
        if (seen.lines && !isSame(linesOf(s), seen.lines)) continue;
        scenes.push(s);
        strays.push(isStrayed(old, next));
      }
    }
  }
  const strayed = scenes.length > 0 && strays.every((s) => s);
  const world: World = {
    scenes: unique(seen.isCertain ? scenes.filter((_, i) => !strays[i]) : scenes),
    docs: { ...w.docs, [name]: doc },
    loaded: true,
    canvas: name === 'main' ? canvasAfter(w.canvas, doc.background) : w.canvas,
    camera: w.camera,
  };
  if (name === 'main') {
    const { said, due, now } = w.camera;
    const named = seen.camera === 'keep' ? undefined : seen.camera || doc.camera !== said ? doc.camera : due;
    world.camera = { now, said: doc.camera, ...(named === undefined ? {} : { due: named }) };
  }
  if (seen.hasCanvas) world.camera = look(world, w, name === 'main' && seen.camera !== 'keep');
  const hasTwins = (all: { text: string }[]) => new Set(all.map((x) => x.text)).size < all.length;
  const unsure = hasTwins(news) || w.scenes.some((s) => hasTwins(s[name].map((x) => side(x.said))));
  return { world, strayed, unsure };
}

function canvasAfter(was: World['canvas'], says: string | undefined): World['canvas'] {
  const canvas = { ...was };
  if (says === canvas.said) return canvas;
  if (says === undefined) {
    if (canvas.now === canvas.said) canvas.now = canvas.before!;
    canvas.before = undefined;
  } else {
    if (canvas.said === undefined || canvas.now !== canvas.said) canvas.before = canvas.now;
    canvas.now = says;
  }
  canvas.said = says;
  return canvas;
}

const all = (w: World) => Names.flatMap((n) => w.scenes[0]?.[n] ?? []);
const isDrawn = (w: World) => all(w).some((s) => s.there && s.parts.some((p) => p.there && !p.hidden));
const isEmpty = (w: World) => !all(w).some((s) => s.there);

/**
 * The camera with a canvas: what is due waits for something drawn; what comes into an empty scene is seen from the one
 * its document names (`isSeen`), and framed without one.
 */
export function look(w: World, before: World, isSeen: boolean): World['camera'] {
  const { said, due } = w.camera;
  // (the test's canvas frames what is not drawn too)
  if (!isDrawn(w)) return isEmpty(before) && !isEmpty(w) ? { ...w.camera, now: 0 } : w.camera;
  if (due !== undefined && isSeen) return { now: due, said };
  return isDrawn(before) ? w.camera : { ...w.camera, now: isSeen ? (said ?? 0) : 0 };
}

/** The picture in lines: structures and parts in no order, what is not there left out. */
export const linesOf = (scene: Scene): string[] =>
  Names.flatMap((n) => scene[n].filter((s) => s.there).map((s) => lineOf(n, s))).sort();

export const lineOf = (name: Name, { said, parts, apps }: StructureNow) =>
  line(
    name,
    said,
    parts.filter((p) => p.there).map((p) => partLine(p.said, p.look, p.hidden)),
    apps,
  );

export const partLine = ({ at, type, ref }: Pick<Part, 'at' | 'type' | 'ref'>, l: Look, hidden: boolean) =>
  `${at} ${type} ${l.color} x${l.size} o${l.opacity}${hidden ? ' hidden' : ''}${ref ? ` #${ref}` : ''}`;

export const line = (
  name: string,
  { url, moved, ref }: Pick<Structure, 'url' | 'moved' | 'ref'>,
  parts: string[],
  apps: number[],
) =>
  `${name} ${url.split('/').pop()}${moved ? ' moved' : ''}${ref ? ` #${ref}` : ''}: ${parts.sort().join(', ')} | app ${apps.sort().join(' ')}`;
