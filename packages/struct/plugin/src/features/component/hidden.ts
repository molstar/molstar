/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The contents hidden from a structure's components (plugin › Scene › Visibility, Hidden contents): the one place that
// compiles them, for an eye's press and for whatever changes what a component is over (an assembly, a model, a frame, a
// component made by a preset). An eye says what is drawn.

import type { StateObjectCell } from '@molstar/core/state';
import { deepEqual } from '@molstar/core/util/object';
import type { PluginContext } from '@molstar/engine/context';
import { StructureComponent } from '@molstar/engine/state/transforms/structure/selection';
import { Task } from '@molstar/core/task';
import type { Model } from '@molstar/model/model/structure/model/model';
import type { Trajectory } from '@molstar/model/model/structure/trajectory';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { Structure } from '@molstar/model/model/structure/structure/structure';
import { layersFromTags } from '../../models/looks.js';
import { type HiddenContent, hiddenContentsOf, type NamedContent } from '../../models/scene.js';
import {
  copiesOf,
  entitiesRowCopy,
  entitiesRowCovers,
  entitiesRowSelect,
  hasCopies,
} from '../../models/scene-facts.js';
import type { Ref } from '../../models/scene-types.js';
import type { StructFeatureContext } from '../../spec.js';
import { compileTarget, readerCompile } from './compile.js';
import {
  type Address,
  type ComponentType,
  drawnTargetOf,
  isSubtracted,
  lociOf,
  type ScriptExpression,
  type Target,
  targetFromTags,
  targetTag,
  toExpression,
} from './target.js';

type Loci = StructureElement.Loci;
const { areIntersecting, isEmpty, union } = StructureElement.Loci;

export const hiddenIn = (engine: PluginContext, structure: Ref) =>
  hiddenContentsOf(engine.state.data.cells.get(structure));

/** What a content is: what it said then, where its words may say something else now, or nothing. */
const said = (c: NamedContent) => (c.was ? { expression: c.was } : c.select) as Address;
const less = (a: Address, by: readonly Address[]): Address => (by.length ? { combine: 'subtract', of: [a, ...by] } : a);
const both = (combine: 'union' | 'intersect', of: readonly Address[]): Address => {
  const own = [...new Map(of.map((a) => [JSON.stringify(a), a])).values()];
  return own.length === 1 ? own[0] : { combine, of: own };
};
const copyOf = (c: NamedContent) => (c.id ? entitiesRowCopy(c.id) : undefined);
const hiddenAddress = (h: HiddenContent) => less(said(h), (h.less ?? []).map(said));
/** The same in every copy: what may be left of it anywhere, a copy turned on aside. */
const everyCopy = (c: NamedContent): Address => {
  const copy = copyOf(c);
  return copy ? entitiesRowSelect(copy.everyCopy)! : said(c);
};
const anyCopyLeft = (h: HiddenContent) => less(everyCopy(h), (h.less ?? []).filter((l) => !copyOf(l)).map(said));

/**
 * What is hidden in a structure as it stands (plugin › Scene › Hidden contents). With copies, each content as it says;
 * without (the plain model, an assembly of one), a chain's atoms where they are hidden in every copy it had.
 */
function hiddenHere(hidden: readonly HiddenContent[], root: Structure | undefined): readonly Address[] {
  const mentions = (h: HiddenContent) => !!copyOf(h) || !!h.less?.some(copyOf);
  if (!root || hasCopies(root) || !hidden.some(mentions)) return hidden.map(hiddenAddress);
  const out = hidden.filter((h) => !mentions(h)).map(hiddenAddress);
  const per = hidden.filter(mentions);
  const chains = new Map<string, readonly string[]>();
  for (const c of per.flatMap((h) => [h, ...(h.less ?? [])])) {
    const copy = copyOf(c);
    if (copy && c.copies) chains.set(copy.chain, c.copies);
  }
  /** A content in one copy of a chain; undefined where it says nothing of it. */
  const at = (c: NamedContent, chain?: string, operator?: string): Address | undefined => {
    const copy = copyOf(c);
    if (!copy) return said(c);
    return copy.chain === chain && copy.operator === operator ? entitiesRowSelect(copy.everyCopy) : undefined;
  };
  const inCopy = (chain?: string, operator?: string) =>
    per.flatMap((h) => {
      const of = at(h, chain, operator);
      return of
        ? [
            less(
              of,
              (h.less ?? []).flatMap((l) => at(l, chain, operator) ?? []),
            ),
          ]
        : [];
    });
  const rows = [...chains.keys()].map((c) => entitiesRowSelect(c)!);
  // the chains no copy was pressed of
  for (const a of inCopy()) out.push(less(a, rows));
  for (const [chain, copies] of chains) {
    const each = copies.map((operator) => inCopy(chain, operator));
    if (each.some((of) => !of.length)) continue;
    out.push(both('intersect', [entitiesRowSelect(chain)!, ...each.map((of) => both('union', of))]));
  }
  return out;
}

/** What a component selects: its target less the hidden (F-COMP-5). */
export function compileLess(
  ctx: StructFeatureContext,
  structure: Ref,
  address: Address,
  hidden: readonly Address[],
): ComponentType {
  return compileTarget(ctx.engine, less(address, hidden), readerCompile(ctx, structure));
}

/**
 * The tag that keeps a component's target where something is hidden of it: exact atoms (which have none of their own)
 * as an expression, since what its params give back is then its target less the hidden.
 */
export function keptTag(target: Target, type: ComponentType): string | undefined {
  return targetTag('bundle' in target.select ? { select: { expression: toExpression(type) } } : target, type);
}

/** Where a content is depends on coordinates (`within 5 of`): it may reach into any component at the next frame. */
const Placed =
  /"structure-query\.(filter\.(within|is-connected-to)|modifier\.(include-surroundings|include-connected|expand))/;

/** The atoms of each hidden content in the structure now; none of one that does not read. */
function lociIn(ctx: StructFeatureContext, structure: Ref, hidden: readonly Address[], root: Structure): Loci[] {
  const other = readerCompile(ctx, structure);
  return hidden.map((h) => {
    try {
      return lociOf(compileTarget(ctx.engine, h, other), root);
    } catch {
      return StructureElement.Loci.none(root);
    }
  });
}

/**
 * The atoms the hide layers keep from being drawn (`representation.hide`: a transparency over the target on every
 * representation, in order: a later one over the same atoms draws them again).
 */
export function layerHiddenAtoms(ctx: StructFeatureContext, structure: Ref): Loci | undefined {
  const root = ctx.models.scene.structureData(structure);
  const layers = layersFromTags(ctx.engine.state.data.cells.get(structure)?.transform.tags);
  if (!root || !layers.some((l) => l.role === 'hide')) return undefined;
  let out = StructureElement.Loci.none(root);
  for (const l of layers) {
    if (l.kind !== 'transparency' || l.scope || l.types) continue;
    const [loci] = lociIn(ctx, structure, [l.target.select], root);
    out = l.role === 'hide' && l.value === 1 ? union(out, loci) : StructureElement.Loci.subtract(out, loci);
  }
  return out;
}

/** Every atom hidden of the structure now: what its Entities rows read (`SceneModel`). */
export function hiddenAtoms(ctx: StructFeatureContext, structure: Ref): Loci | undefined {
  const root = ctx.models.scene.structureData(structure);
  if (!root) return undefined;
  const off = lociIn(ctx, structure, hiddenHere(hiddenIn(ctx.engine, structure), root), root);
  const layers = layerHiddenAtoms(ctx, structure);
  if (layers) off.push(layers);
  return off.length ? off.reduce((a, b) => union(a, b)) : undefined;
}

/** What is hidden in the structure as it stands, for a component made in it. */
export const hiddenOf = (ctx: StructFeatureContext, structure: Ref) =>
  hiddenHere(hiddenIn(ctx.engine, structure), ctx.models.scene.structureData(structure));

/** Whether some atoms are the content's too. */
export const holdsAnyOf = (ctx: StructFeatureContext, structure: Ref, content: Address, atoms: Loci) =>
  areIntersecting(lociIn(ctx, structure, [content], atoms.structure)[0], atoms);

/** A row of one copy with its chain's copies, as the structure has them now (`NamedContent.copies`). */
export function withCopies<T extends NamedContent>(ctx: StructFeatureContext, structure: Ref, content: T): T {
  const copy = copyOf(content);
  const root = ctx.models.scene.structureData(structure);
  return copy && root ? { ...content, copies: copiesOf(root, copy.chain) } : content;
}

/** The models `structure` may show (its trajectory's), or undefined where reading them all costs too much. */
function modelsOf(ctx: StructFeatureContext, structure: Ref): Model[] | undefined {
  const { cells } = ctx.engine.state.data;
  for (let c = cells.get(structure); c && c.transform.parent !== c.transform.ref; c = cells.get(c.transform.parent)) {
    const t = c.obj?.data as Partial<Trajectory> | undefined;
    if (typeof t?.frameCount !== 'number' || !t.getFrameAtIndex) continue;
    if (t.frameCount > MaxModels) return undefined;
    const out: Model[] = [];
    for (let i = 0; i < t.frameCount; i++) {
      const m = t.getFrameAtIndex(i);
      if (Task.is(m)) return undefined;
      out.push(m);
    }
    return out;
  }
  return undefined;
}
const MaxModels = 100;

/**
 * The hidden contents with every atom of `content` turned on: each keeps what it said beside what is on of it (`less`),
 * so its own words show the rest, and goes once nothing of it is left in any copy or model of the file (one whose
 * models cannot be read cheaply stays, hiding nothing). What an Entities row's eye turned on does, whatever hid its
 * atoms.
 */
export function revealed(
  ctx: StructFeatureContext,
  structure: Ref,
  content: NamedContent,
  hidden: readonly HiddenContent[],
): readonly HiddenContent[] {
  const root = ctx.models.scene.structureData(structure);
  if (!root || !hidden.length) return hidden;
  const covers = (c: NamedContent) => !!content.id && !!c.id && entitiesRowCovers(content.id, c.id);
  const [on] = lociIn(ctx, structure, [said(content)], root);
  const here = lociIn(ctx, structure, hidden.map(hasCopies(root) ? hiddenAddress : anyCopyLeft), root);
  let all: Structure[] | undefined;
  const left = (h: HiddenContent) => {
    const some = (s: Structure) => !isEmpty(lociIn(ctx, structure, [anyCopyLeft(h)], s)[0]);
    if (some(root)) return true;
    all ??= modelsOf(ctx, structure)?.map((m) => Structure.ofModel(m));
    return !all || all.some(some);
  };
  return hidden.flatMap((h, i): readonly HiddenContent[] => {
    if (covers(h)) return [];
    if (!areIntersecting(here[i], on)) return [h];
    let next = [...(h.less ?? []).filter((l) => !covers(l)), content];
    // every copy on: the chain is
    const copy = copyOf(content);
    if (copy && content.copies) {
      const mates = next.filter((l) => copyOf(l)?.everyCopy === copy.everyCopy);
      if (content.copies.every((o) => mates.some((l) => copyOf(l)!.operator === o)))
        next = [
          ...next.filter((l) => !mates.includes(l)),
          { id: copy.everyCopy, select: entitiesRowSelect(copy.everyCopy) },
        ];
    }
    const rest = { ...h, less: next };
    return left(rest) ? [rest] : [];
  });
}

/** The components under a structure as the engine has them: the scene model hears of a run's own at its end. */
function componentCells(engine: PluginContext, structure: Ref): StateObjectCell[] {
  const { cells, tree } = engine.state.data;
  const out: StateObjectCell[] = [];
  const visit = (ref: Ref) => {
    for (const c of tree.children.get(ref)?.values() ?? []) {
      const cell = cells.get(c);
      if (cell?.transform.transformer === StructureComponent) out.push(cell);
      else visit(c);
    }
  };
  visit(structure);
  return out;
}

/**
 * Each component of the structure less what is hidden of it, written into `b`: a content its target holds atoms of now,
 * or that it leaves out already. Another keeps its version (nothing below it made again), until a change of the
 * structure brings them together. True when anything is written.
 */
function compileInto(ctx: StructFeatureContext, structure: Ref, b: ReturnType<PluginContext['build']>): boolean {
  const { engine } = ctx;
  const root = ctx.models.scene.structureData(structure);
  const hidden = hiddenHere(hiddenIn(engine, structure), root);
  const other = readerCompile(ctx, structure);
  const read = hidden.map((h) => toExpression(compileTarget(engine, h, other)));
  let loci: Loci[] | undefined;
  let wrote = false;
  for (const cell of componentCells(engine, structure)) {
    const { ref } = cell.transform;
    const params = cell.transform.params as { type: ComponentType };
    // read before the first rewrite: a component made without its tag (a builder's, a preset's) keeps its
    // target on the cell from now on, so what is shown again is its target, not "its target less the hidden"
    const target = drawnTargetOf(engine, ref, other)!;
    let own: Loci | undefined;
    const holds = (i: number) => {
      if (!root) return true;
      try {
        own ??= lociOf(compileTarget(engine, target.select, other), root);
      } catch {
        // a target that does not read: assumed so
        return true;
      }
      loci ??= lociIn(ctx, structure, hidden, root);
      return areIntersecting(own, loci[i]);
    };
    const off = hidden.filter((_, i) => isSubtracted(params.type, read[i]) || isPlaced(read[i]) || holds(i));
    const type = compileLess(ctx, structure, target.select, off);
    if (deepEqual(type, params.type)) continue;
    wrote = true;
    b.to(ref).update({ ...params, type });
    if (targetFromTags(cell.transform.tags)) continue;
    const tag = keptTag(target, compileTarget(engine, target.select, other));
    if (tag) b.to(ref).tag(tag);
  }
  return wrote;
}

const placed = new WeakMap<object, boolean>();
function isPlaced(e: ScriptExpression): boolean {
  if (typeof e !== 'object' || e === null) return false;
  let is = placed.get(e);
  if (is === undefined) placed.set(e, (is = Placed.test(JSON.stringify(e))));
  return is;
}

/** What a compile saw: while none of it moved there is nothing to compile. */
interface Seen {
  readonly parts: unknown;
  readonly tags: unknown;
  readonly structure: Structure | undefined;
  readonly components: readonly unknown[];
}
const seenOf = new WeakMap<PluginContext, Map<Ref, Seen>>();

function look(ctx: StructFeatureContext, structure: Ref): Seen {
  const cell = ctx.engine.state.data.cells.get(structure);
  return {
    parts: cell?.state.hiddenParts,
    // an older session's
    tags: cell?.transform.tags,
    structure: ctx.models.scene.structureData(structure),
    components: componentCells(ctx.engine, structure).map((c) => c.transform.params),
  };
}

/** The same contents, components and atoms: a trajectory's next frame moves the atoms only. */
const same = (a: Seen | undefined, b: Seen) =>
  !!a &&
  a.parts === b.parts &&
  a.tags === b.tags &&
  a.components.length === b.components.length &&
  a.components.every((x, i) => x === b.components[i]) &&
  (a.structure === b.structure ||
    (!!a.structure && !!b.structure && Structure.areHierarchiesEqual(a.structure, b.structure)));

/**
 * The hidden contents of every structure compiled again where what its components are over, or the components, changed
 * since the last time (plugin › Scene › Hidden contents): at the end of a lane run, in its step (`runs.finish`), and
 * after a frame. Nothing hidden: nothing read.
 */
export async function followHidden(ctx: StructFeatureContext): Promise<void> {
  const { engine } = ctx;
  let seen = seenOf.get(engine);
  if (!seen) seenOf.set(engine, (seen = new Map()));
  let b: ReturnType<PluginContext['build']> | undefined;
  const wrote: Ref[] = [];
  for (const root of ctx.models.scene.roots.value) {
    if (root.kind !== 'structure' || !hiddenIn(engine, root.id).length) continue;
    const now = look(ctx, root.id);
    if (same(seen.get(root.id), now)) continue;
    seen.set(root.id, now);
    b ??= engine.build();
    let any = true;
    try {
      any = compileInto(ctx, root.id, b);
    } catch {
      // a content or a target that does not read now (an extension's keyword gone): what was compiled stays, and no
      // other command fails for it
    }
    if (any) wrote.push(root.id);
  }
  for (const ref of seen.keys()) if (!engine.state.data.cells.has(ref)) seen.delete(ref);
  if (!wrote.length) return;
  await b!.commit();
  // what the compile wrote moved the components: seen as they are now
  for (const ref of wrote) seen.set(ref, look(ctx, ref));
}

/** One structure's components for its hidden contents as they are now, with what else `b` holds (an eye's press). */
export async function compileHidden(
  ctx: StructFeatureContext,
  structure: Ref,
  b: ReturnType<PluginContext['build']>,
): Promise<void> {
  compileInto(ctx, structure, b);
  await b.commit();
}
