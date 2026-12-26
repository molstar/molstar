/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The one thing a name means now (plugin › Values, Names), for a word: a scene node's ref, the name a document gave it, its label
// as the Scene panel shows it, or a word for the only one there is. Read again at each change of the scene.

import type { State as EngineState } from '@molstar/core/state';
import { nearest } from '@molstar/core/util/nearest';
import { sceneDisplayLabels } from '../models/scene-labels.js';
import type { StructSceneModel } from '../models/scene.js';
import type { Ref, SceneNode } from '../models/scene-types.js';
import { codeMessage } from '../reporting/codes.js';
import type { StructValueWord } from './types.js';

/** What has the value: one node, or those of a joined one. */
export interface Holder {
  readonly word: StructValueWord;
  readonly nodes: readonly SceneNode[];
  /** What a person calls it, the joined one's label. */
  readonly label: string;
  /** From the root to it, as shown: how two of one label are told apart. */
  readonly path: readonly string[];
}

export type Found =
  /** `name`: one that is read back as it alone. */
  | { readonly holder: Holder; readonly also: number; readonly name: (isWhole?: boolean) => string }
  | { readonly holder?: undefined; readonly code: string; readonly message: string };

interface Placed {
  readonly node: SceneNode;
  readonly path: readonly string[];
}

const MvsRef = 'mvs-ref:';
/** How the Scene panel tells two of one label apart: "Ligand (2)". */
const Count = / \(\d+\)(?=\/|$)/g;
const plain = (s: string) => s.trim().toLowerCase().replace(/−/g, '-');

/** The scene as names are looked for in it: made once a change, for every value followed. */
export interface NameIndex {
  readonly all: readonly Placed[];
  /** The cells with a tag. */
  readonly tagged: ReadonlyMap<string, readonly Ref[]>;
}

export function nameIndex(scene: StructSceneModel, state: EngineState): NameIndex {
  const tagged = new Map<string, Ref[]>();
  for (const [ref, cell] of state.cells)
    for (const tag of cell.transform.tags ?? []) tagged.set(tag, [...(tagged.get(tag) ?? []), ref]);
  return { all: placed(scene), tagged };
}

/**
 * `was`: what the name has meant, the first first. Where it means several, the first of them that is there; and where it
 * counts among its like (`1CBS (2)`), that one, whatever its count is now. `every`: all words, for what else it has.
 */
export function find(
  words: readonly StructValueWord[],
  name: string,
  scene: StructSceneModel,
  state: EngineState,
  index: NameIndex,
  was: readonly ReadonlySet<Ref>[],
  every: ReadonlyMap<string, readonly StructValueWord[]>,
): Found {
  const { all } = index;
  const { title, id } = words[0];
  const text = plain(name);
  const none = (has: readonly string[], otherwise: string) =>
    refuse('struct.value.none', { name, word: id, has: has.length ? `It has ${has.join(', ')}` : otherwise });
  const others = (has: (of: readonly StructValueWord[]) => boolean) =>
    [...every].flatMap(([other, of]) => (other !== id && has(of) ? [other] : []));
  const isNamed = (w: StructValueWord) => !!w.names?.includes(text);
  const named = nodesOf(name, index, scene, state);
  const meaning = named.length ? [] : words.filter(isNamed);
  // another word's own name for the only one there is ("density" of a style): whatever there is
  const elsewhere = named.length || meaning.length ? [] : others((of) => of.some(isNamed));
  if (elsewhere.length) return none(elsewhere, '');
  if (!all.length) return refuse('struct.value.nothing', { name, title });

  const roots = all.filter((p) => p.path.length === 1);
  const first = (list: readonly Holder[]) => {
    for (const refs of was) {
      const holder = list.find((h) => h.nodes.some((n) => refs.has(n.id)));
      if (holder) return holder;
    }
    return undefined;
  };
  const found = (holder: Holder, also: number): Found => ({
    holder,
    also,
    name: (isWhole) => {
      if (isWhole) return namesOf([holder], scene, true)[0];
      const every = holdersOf(words, roots, scene);
      const at = every.findIndex((h) => h.nodes[0].id === holder.nodes[0].id);
      return namesOf(at < 0 ? [holder] : every, scene)[Math.max(at, 0)];
    },
  });
  const bare = text.replace(Count, '');
  if (bare !== text && was.length) {
    const kept = first(holdersOf(words, nodesOf(bare, index, scene, state), scene));
    if (kept) return found(kept, 0);
  }
  const holders = holdersOf(words, named, scene);
  const there = holders.length ? holders : holdersOf(meaning.length ? meaning : words, roots, scene);
  if (!holders.length && !meaning.length) {
    const list = namesOf(there, scene);
    const near = named.length ? undefined : nearest(text, list.map(plain));
    const meant = near && list.find((l) => plain(l) === near);
    const has = !list.length
      ? `Nothing there has ${title} yet`
      : meant
        ? `Did you mean '${meant}'?`
        : `There is ${listed(list)}`;
    if (!named.length) return refuse('struct.value.no-name', { name, has });
    return none(
      others((of) => holdersOf(of, named, scene).length > 0),
      has,
    );
  }
  if (!there.length) return refuse('struct.value.none-yet', { title });
  if (there.length === 1) return found(there[0], 0);
  const kept = first(there);
  if (kept) return found(kept, there.length - 1);
  return refuse('struct.value.several', { name, count: there.length, names: listed(namesOf(there, scene)) });
}

const refuse = (code: `struct.value.${string}`, values: Record<string, unknown>): Found => ({
  code,
  message: codeMessage(code, values),
});

const listed = (names: readonly string[]) =>
  names.length > 6
    ? `${names
        .slice(0, 6)
        .map((n) => `'${n}'`)
        .join(', ')} and ${names.length - 6} more`
    : names.map((n) => `'${n}'`).join(', ');

/** The Scene panel's labels ("Ligand", "Ligand (2)"), the first of two as "Ligand (1)": the bare name is both. */
function toldApart(siblings: readonly SceneNode[]): ReadonlyMap<Ref, string> {
  const shown = sceneDisplayLabels(siblings);
  const count = new Map<string, number>();
  for (const { label } of siblings) count.set(label, (count.get(label) ?? 0) + 1);
  return new Map(
    siblings.map((n) => {
      const label = shown.get(n.id)!;
      return [n.id, count.get(n.label)! > 1 && label === n.label ? `${label} (1)` : label];
    }),
  );
}

/** Every node with the labels from its root. */
function placed(scene: StructSceneModel): Placed[] {
  const out: Placed[] = [];
  const visit = (siblings: readonly SceneNode[], above: readonly string[]) => {
    const labels = toldApart(siblings);
    for (const node of siblings) {
      const path = [...above, labels.get(node.id)!];
      out.push({ node, path });
      visit(scene.children(node.id).value, path);
    }
  };
  visit(scene.roots.value, []);
  return out;
}

/** The nodes a name means: the first way of these that finds any. */
function nodesOf(
  name: string,
  { all, tagged: byTag }: NameIndex,
  scene: StructSceneModel,
  state: EngineState,
): Placed[] {
  const byRef = all.filter((p) => p.node.id === name);
  if (byRef.length) return byRef;
  const under = new Set<Ref>([name, `${MvsRef}${name}`].flatMap((t) => byTag.get(t) ?? []));
  const tagged = topmost(all.filter((p) => under.has(p.node.id)));
  if (tagged.length) return tagged;
  // the name of what is no row (a file, a parse): the rows it leads to
  if (under.size) {
    const above = (ref: Ref) => {
      for (let at = state.cells.get(ref); at; at = state.cells.get(at.transform.parent)) {
        if (under.has(at.transform.ref)) return true;
        if (at.transform.parent === at.transform.ref) return false;
      }
      return false;
    };
    const led = topmost(all.filter((p) => above(p.node.id)));
    if (led.length) return led;
  }
  const text = plain(name);
  const whole = all.filter((p) => calledOf(p.node, p.path.at(-1)!, scene).includes(text));
  if (whole.length) return topmost(whole);
  return all.filter((p) => isPath(p.node, p.path, text, scene));
}

/** What a node is called: its label, as shown and as told apart, a structure's number (`#1.2` as `#1` too). */
function calledOf(node: SceneNode, shown: string, scene: StructSceneModel): string[] {
  const number = scene.numberOf(node.id);
  return [plain(node.label), plain(shown), ...(number === undefined ? [] : [`#${number}`, `#${number.split('.')[0]}`])];
}

/** Whether `text` is labels from the outside in, down to this node (one left out between is no matter; one may have a `/`). */
function isPath(node: SceneNode, path: readonly string[], text: string, scene: StructSceneModel): boolean {
  const chain = chainOf(node, scene);
  const fits = (at: number, rest: string): boolean => {
    for (const label of calledOf(chain[at], path[at], scene)) {
      if (rest === label) return true;
      if (!rest.endsWith(`/${label}`)) continue;
      const left = rest.slice(0, -label.length - 1);
      for (let up = at - 1; up >= 0; up--) if (fits(up, left)) return true;
    }
    return false;
  };
  return chain.length === path.length && fits(path.length - 1, text);
}

/** Without those under another of them (a component and its picture of one tag). `all` is in the tree's order. */
function topmost(list: readonly Placed[]): Placed[] {
  const taken = new Set<string>();
  const key = (path: readonly string[]) => path.join('\0');
  return list.filter((p) => {
    for (let n = 1; n < p.path.length; n++) if (taken.has(key(p.path.slice(0, n)))) return false;
    taken.add(key(p.path));
    return true;
  });
}

/** What has the word at `from` or below. */
function holdersOf(words: readonly StructValueWord[], from: readonly Placed[], scene: StructSceneModel): Holder[] {
  const out: Holder[] = [];
  const seen = new Set<Ref>();
  const visit = ({ node, path }: Placed) => {
    if (seen.has(node.id)) return;
    seen.add(node.id);
    const word = words.find((w) => w.has(node));
    if (word) {
      out.push({ word, nodes: [node], label: path.at(-1)!, path });
      return;
    }
    const children = scene.children(node.id).value;
    const joining = words.find((w) => w.joins === node.kind);
    const joined = joining && children.filter((c) => joining.has(c));
    if (joined?.length) {
      out.push({ word: joining!, nodes: joined, label: path.at(-1)!, path });
      return;
    }
    const labels = toldApart(children);
    const at = out.length;
    for (const c of children) visit({ node: c, path: [...path, labels.get(c.id)!] });
    // the only one below is called by what it is of: a map, a component, not its "Isosurface"
    const [only] = out.slice(at);
    if (
      out.length === at + 1 &&
      only.nodes.length === 1 &&
      only.nodes[0].parent === node.id &&
      (node.parent === undefined || node.kind === 'component')
    )
      out[at] = { ...only, label: path.at(-1)!, path };
  };
  from.forEach(visit);
  return out;
}

/**
 * A name for each, one that `find` reads back as it alone: its label, else its path, a structure told apart by its number
 * (`#2/Ligand`; each, `isWhole`): its count among its like (`1CBS (2)`) is another's as one before it goes.
 */
function namesOf(holders: readonly Holder[], scene: StructSceneModel, isWhole = false): string[] {
  const count = new Map<string, number>();
  for (const { label } of holders) count.set(plain(label), (count.get(plain(label)) ?? 0) + 1);
  return holders.map((h) => {
    const isCounted = h.path.some((shown) => shown.replace(Count, '') !== shown);
    if (!isWhole && count.get(plain(h.label)) === 1 && !isCounted) return h.label;
    const chain = chainOf(h.nodes[0], scene);
    return h.path
      .map((shown, i) => {
        const number = !isWhole && shown === chain[i]?.label ? undefined : chain[i] && scene.numberOf(chain[i].id);
        return number === undefined ? shown : `#${number}`;
      })
      .join('/');
  });
}

/** From its root to it. */
function chainOf(node: SceneNode, scene: StructSceneModel): SceneNode[] {
  const chain: SceneNode[] = [node];
  for (let at = node.parent; at !== undefined; at = scene.get(at)?.parent) {
    const above = scene.get(at);
    if (!above) break;
    chain.unshift(above);
  }
  return chain;
}
