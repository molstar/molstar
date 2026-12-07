/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Style layers are nodes over targets (plugin › Themes › Layers): a color, a transparency, a glow, a material, a
// clipping exclusion or a wiggle over a target, without a component. The plugin owns them (kept on the structure's cell, in
// order) and compiles them into the engine's layer cells, one per representation and kind, their targets resolved to
// the representation's structure; a structure change re-resolves them (`LayerReresolution`).

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { StateObjectCell } from '@molstar/core/state';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import type { PluginContext } from '@molstar/plugin/context';
import { ClippingStructureRepresentation3DFromBundle } from '@molstar/plugin/state/transforms/structure/effects/clipping';
import { EmissiveStructureRepresentation3DFromBundle } from '@molstar/plugin/state/transforms/structure/effects/emissive';
import { OverpaintStructureRepresentation3DFromBundle } from '@molstar/plugin/state/transforms/structure/effects/overpaint';
import { SubstanceStructureRepresentation3DFromBundle } from '@molstar/plugin/state/transforms/structure/effects/substance';
import { TransparencyStructureRepresentation3DFromBundle } from '@molstar/plugin/state/transforms/structure/effects/transparency';
import { WiggleStructureRepresentation3DFromBundle } from '@molstar/plugin/state/transforms/structure/effects/wiggle';
import type { Transaction, Transactions, TxSent } from '@molstar/ui/commands/transactions';
import type { Cmd } from '../../commands/table.js';
import { overlay } from '../../models/overlay.js';
import type { Counts, ScriptExpression } from '../../selection/types.js';
import type { StructCommand } from '../../commands/types.js';
import {
  isLayersTag,
  layerRef,
  layersFromTags,
  layersTag,
  parseLayerRef,
  type StoredLayer,
  type StyleLayer,
  type StyleLayerKind,
  StyleLayerKinds,
} from '../../models/looks.js';
import { InternalTagPrefix, type StructSceneModel } from '../../models/scene.js';
import { Changed, optional, sameValue, Unchanged } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import { codedError } from '../../reporting/errors.js';
import type { StructFeatureContext } from '../../spec.js';
import { compileTarget, componentTarget } from '../component/index.js';
import {
  type ComponentType,
  componentKey,
  lociOf,
  type Target,
  type TargetInput,
  toExpression,
} from '../component/target.js';
import { holdsAtoms } from '../../selection/reader.js';
import { readColor, structuresOf } from './targets.js';
import { EngineTransformers } from '../../models/scene-kinds.js';

declare module '../../commands/table.js' {
  interface StructCommandTable {
    /** "Color [target] [color]": compiled into a color layer; the same place again recolors it. */
    'representation.color': Cmd<
      { target: TargetInput; color: string | number; types?: readonly string[] },
      { ref: Ref }
    >;
    /** `types`: only the representations of these types (v5's "representations"); none: every one. */
    /** `role: 'hide'`: hide's and show's own layers (`StoredLayer.role`). */
    'representation.add-layer': Cmd<
      {
        target: TargetInput;
        kind: StyleLayerKind;
        value: unknown;
        scope?: Ref;
        types?: readonly string[];
        role?: 'hide';
      },
      { ref: Ref }
    >;
    'representation.update-layer': Cmd<{ ref: Ref; value?: unknown; target?: TargetInput }>;
    'representation.move-layer': Cmd<{ ref: Ref; to: number }>;
    'representation.remove-layer': Cmd<{ ref: Ref }>;
    'representation.clear-layers': Cmd<{ target?: TargetInput; structure?: Ref }>;
  }
}

/** The engine's layer cell per kind (from bundles: the plugin resolves the targets). */
const KindTransformers = {
  color: OverpaintStructureRepresentation3DFromBundle,
  transparency: TransparencyStructureRepresentation3DFromBundle,
  emissive: EmissiveStructureRepresentation3DFromBundle,
  substance: SubstanceStructureRepresentation3DFromBundle,
  clipping: ClippingStructureRepresentation3DFromBundle,
  wiggle: WiggleStructureRepresentation3DFromBundle,
} as const;

/** The engine cells the plugin compiles its layers into: another writer's layer cells are left alone. */
const LayerCellTag = `${InternalTagPrefix}layer-cell`;

const isClear = (v: unknown) => v === 'clear';

/** A layer's value checked for its kind and normalized (a color read from text); `struct.layer.bad-value` else. */
export function normalizeValue(kind: StyleLayerKind, value: unknown): unknown {
  if (isClear(value)) return 'clear';
  const bad = (what: string) => codedError('struct.layer.bad-value', `A ${kind} layer's value is ${what}`);
  switch (kind) {
    case 'color': {
      const c = readColor(value);
      if (c === undefined) throw bad('a color');
      return c;
    }
    case 'wiggle':
      // v5's per-group wiggle from the uncertainty: `{ uncertainty: scale }`, compiled by its part (`LayerValueEntries`)
      if ((value as { uncertainty?: unknown })?.uncertainty !== undefined) {
        const u = (value as { uncertainty: unknown }).uncertainty;
        if (typeof u !== 'number' || !(u >= 0 && u <= 1)) throw bad('an uncertainty scale from 0 to 1');
        return { uncertainty: u };
      }
    // falls through: an amplitude, as a transparency's
    case 'transparency':
    case 'emissive':
      if (typeof value !== 'number' || !(value >= 0 && value <= 1)) throw bad('a number from 0 to 1');
      return value;
    case 'substance': {
      const m = value as { metalness?: unknown; roughness?: unknown; bumpiness?: unknown } | null;
      const ok = (x: unknown) => x === undefined || (typeof x === 'number' && x >= 0 && x <= 1);
      if (!m || typeof m !== 'object' || !ok(m.metalness) || !ok(m.roughness) || !ok(m.bumpiness))
        throw bad('a material (metalness, roughness, bumpiness from 0 to 1)');
      return { metalness: m.metalness ?? 0, roughness: m.roughness ?? 1, bumpiness: m.bumpiness ?? 0 };
    }
    case 'clipping':
      if (typeof value !== 'number' || !Number.isInteger(value) || value < 0) throw bad('clipping groups (a flag)');
      return value;
  }
}

/**
 * A value a layer kind compiles into several entries over the target's atoms (the uncertainty wiggle: a band per
 * uncertainty level), registered by the part that brings it (the look menu's), so the minimal plugin carries none of
 * it; without it such a layer compiles to nothing.
 */
export const LayerValueEntries: {
  [K in StyleLayerKind]?: (value: unknown, loci: StructureElement.Loci) => readonly object[] | undefined;
} = {};

/** The engine's layer entry of one stored layer over `bundle`. */
function entryOf(kind: StyleLayerKind, value: unknown, bundle: StructureElement.Bundle): object {
  const clear = isClear(value);
  switch (kind) {
    case 'color':
      return { bundle, color: clear ? 0 : value, clear };
    case 'transparency':
    case 'emissive':
    case 'wiggle':
      return { bundle, value: clear ? 0 : value };
    case 'substance':
      return {
        bundle,
        material: clear ? { metalness: 0, roughness: 1, bumpiness: 0 } : value,
        clear,
      };
    case 'clipping':
      return { bundle, groups: clear ? 0 : value };
  }
}

/**
 * The representation cells under a structure, each with its component, read from the engine's tree (the scene model
 * derives after the update: a run's own representations are there before it).
 */
export function representationCells(engine: PluginContext, structure: Ref): { ref: Ref; component?: Ref }[] {
  const state = engine.state.data;
  const out: { ref: Ref; component?: Ref }[] = [];
  const walk = (ref: Ref, component: Ref | undefined) => {
    for (const c of state.tree.children.get(ref)?.values() ?? []) {
      const t = state.cells.get(c)?.transform.transformer.id;
      if (t === EngineTransformers.structureRepresentation) out.push({ ref: c, ...(component ? { component } : {}) });
      else if (t === EngineTransformers.structureFromModel || t === EngineTransformers.structureFromTrajectory)
        continue;
      else walk(c, t === EngineTransformers.component ? c : component);
    }
  };
  walk(structure, undefined);
  return out;
}

/** A layer's place: its normalized target, scope and kind (the same place again replaces, plugin › Themes › Layers). */
function placeOf(engine: PluginContext, layer: Pick<StoredLayer, 'kind' | 'target' | 'scope' | 'types'>): string {
  const key = componentKey(compileTarget(engine, layer.target.select));
  return `${layer.kind}|${layer.scope ?? ''}|${layer.types?.join(',') ?? ''}|${key}`;
}

/**
 * Compiles a structure's layers into the engine's layer cells of its representations, in `b` (a builder of the
 * caller's edit): per representation in scope and per kind, one cell with the layers in order; a kind with none has no
 * cell. Writes only what differs; returns whether it wrote anything.
 */
export function compileLayers(
  engine: PluginContext,
  scene: StructSceneModel,
  structure: Ref,
  layers: readonly StoredLayer[],
  b: ReturnType<PluginContext['build']>,
): boolean {
  const state = engine.state.data;
  const types = new Map<string, ComponentType>();
  const bundles = new Map<string, StructureElement.Bundle>();
  const manyOf = new Map<string, readonly object[]>();
  let wrote = false;
  for (const { ref: repr, component } of representationCells(engine, structure)) {
    const cell = state.cells.get(repr);
    const source = (cell?.obj?.data as { sourceData?: Structure } | undefined)?.sourceData;
    if (!cell || !source) continue;
    const reprType = (cell.transform.params as { type?: { name?: string } } | undefined)?.type?.name;
    const existing = new Map<StyleLayerKind, StateObjectCell>();
    for (const c of state.tree.children.get(repr)?.values() ?? []) {
      const child = state.cells.get(c);
      if (!child?.transform.tags?.includes(LayerCellTag)) continue;
      const kind = StyleLayerKinds.find((k) => KindTransformers[k] === child.transform.transformer);
      if (kind) existing.set(kind, child);
    }
    for (const kind of StyleLayerKinds) {
      const entries: object[] = [];
      for (const layer of layers) {
        if (layer.kind !== kind || (layer.scope && layer.scope !== component)) continue;
        if (layer.types && !(reprType && layer.types.includes(reprType))) continue;
        let type = types.get(layer.id);
        if (!type) {
          type = compileTarget(engine, layer.target.select);
          types.set(layer.id, type);
        }
        // the bundle is resolved on the structure's root: the same for every representation of it
        const key = `${layer.id}`;
        const value = layer.value;
        if (typeof value === 'object' && value !== null && kind !== 'substance') {
          let many = manyOf.get(key);
          if (!many) manyOf.set(key, (many = LayerValueEntries[kind]?.(value, lociOf(type, source.root)) ?? []));
          entries.push(...many);
          continue;
        }
        let bundle = bundles.get(key);
        if (!bundle) {
          bundle = StructureElement.Bundle.fromLoci(lociOf(type, source.root));
          bundles.set(key, bundle);
        }
        entries.push(entryOf(kind, layer.value, bundle));
      }
      const current = existing.get(kind);
      if (entries.length === 0) {
        if (current) {
          b.delete(current.transform.ref);
          wrote = true;
        }
        continue;
      }
      const params = { layers: entries };
      if (current) {
        if (sameValue(current.transform.params, params)) continue;
        b.to(current.transform.ref).update(params as never);
      } else {
        b.to(repr).apply(KindTransformers[kind] as never, params as never, { tags: [LayerCellTag] });
      }
      wrote = true;
    }
  }
  return wrote;
}

/** `plugin.models.looks`' layers: a structure's style layers, in order, each with whether it matches anything. */
export class StructLayersModel {
  constructor(
    private readonly engine: PluginContext,
    private readonly scene: StructSceneModel,
    /** The selection's, when composed: a layer's `where` as an address (the minimal plugin says its atom count). */
    private readonly selection: () => SelectionParts | undefined = () => undefined,
  ) {}

  /** The stored layers of a structure now. */
  stored(structure: Ref): readonly StoredLayer[] {
    return layersFromTags(this.engine.state.data.cells.get(structure)?.transform.tags);
  }

  /** The layers now, each with its ref and match (EC-313: one that matches nothing stays, marked). */
  now(structure: Ref): readonly StyleLayer[] {
    const data = this.scene.structureData(structure);
    return this.stored(structure).map((l) => {
      let loci: StructureElement.Loci | undefined;
      try {
        const found = data && lociOf(compileTarget(this.engine, l.target.select), data);
        if (found && !StructureElement.Loci.isEmpty(found)) loci = found;
      } catch {
        // a target that no longer compiles (a component it named is gone) matches nothing
      }
      const selection = this.selection;
      // its words read when asked (a list draws a few): a short address, else its atom count
      return {
        ...l,
        ref: layerRef(structure, l.id),
        structure,
        matches: loci ? 'some' : 'nothing',
        get where() {
          return loci
            ? (selection()?.addressOf(loci, WhereRanges) ?? `${StructureElement.Loci.size(loci)} atoms`)
            : 'nothing';
        },
      };
    });
  }

  /**
   * A structure's layers, committed ⊕ pending: an open edit of a layer's value (`layer:<ref>`) laid over (plugin ›
   * Models › Overlay).
   */
  layers(structure: Ref): ReadonlyState<readonly StyleLayer[]> {
    const committed = this.committed(structure);
    const t = this.transactions;
    if (!t) return committed;
    let composed = this.#composed.get(structure);
    if (composed) return composed;
    composed = overlay(committed, t, 'layer:', (layers, key, v) => {
      const ref = key.slice(6);
      const i = layers.findIndex((l) => l.ref === ref);
      if (i < 0 || Object.is(layers[i].value, v)) return layers;
      const out = layers.slice();
      out[i] = withValue(layers[i], v);
      return out;
    });
    this.#composed.set(structure, composed);
    return composed;
  }

  /** A structure's layers as the engine has them, no edit laid over. */
  committed(structure: Ref): ReadonlyState<readonly StyleLayer[]> {
    let c = this.#committed.get(structure);
    if (!c) {
      c = derive(this.scene.node(structure), () => this.now(structure));
      this.#committed.set(structure, c);
    }
    return c;
  }

  /** One state per structure each (a hide and every view read them again and again). */
  readonly #committed = new Map<Ref, ReadonlyState<readonly StyleLayer[]>>();
  readonly #composed = new Map<Ref, ReadonlyState<readonly StyleLayer[]>>();

  /** Cells the engine removed: a structure among them has its states let go (none outlives it). */
  forget(removed: readonly string[]) {
    for (const ref of removed) {
      this.#committed.delete(ref);
      this.#composed.delete(ref);
    }
  }

  /** The transactions and commands a layer's edit runs through (set once by the feature). */
  transactions: Transactions | undefined;
  commands: (() => { run(id: string, args: object, options: object): Promise<TxSent> }) | undefined;

  /**
   * A layer value's edit (ui commands §4.8): `layer:<ref>`, sent as `representation.update-layer { ref, value }` with
   * the transaction's gesture (it coalesces: a drag is one step).
   */
  edit(ref: Ref): Transaction<unknown> {
    const t = this.transactions;
    const commands = this.commands;
    const at = parseLayerRef(ref);
    if (!t || !commands || !at) throw new Error(`No layer '${ref}' to edit`);
    return t.begin<unknown>({
      key: layerKey(ref),
      read: derive(this.scene.node(at.structure), () => this.stored(at.structure).find((l) => l.id === at.id)?.value),
      equals: (a, b) => a === b || JSON.stringify(a) === JSON.stringify(b),
      label: 'Change a layer',
      send: (value, { gesture }) => commands().run('representation.update-layer', { ref, value }, { gesture }),
    });
  }
}

/** A layer's key (ui commands §4.8): its ref (`<structure>/looks/<id>`). */
export const layerKey = (ref: Ref) => `layer:${ref}`;

/** A layer with another value, its `where` still read when asked. */
function withValue(layer: StyleLayer, value: unknown): StyleLayer {
  const descriptors = Object.getOwnPropertyDescriptors(layer);
  return Object.defineProperties({}, { ...descriptors, value: { value, enumerable: true } }) as StyleLayer;
}

/**
 * A reaction (a behavior once the plugin has them): what a structure with layers shows changed (a switch, a
 * representation added or rebuilt), so its layers are compiled again onto what is there now. Trigger: the end of a lane
 * run (a commit or a group), inside its transaction and step, so the compile is part of the run that caused it; effect:
 * `compileLayers`, for the structures whose objects, representations or layers moved since their last compile.
 * Compiling what is compiled writes nothing. Returns the work the runner calls (`runs.finish`).
 */
export function layerReresolution(ctx: StructFeatureContext): (signal: AbortSignal) => Promise<void> {
  const { engine } = ctx;
  const scene = () => ctx.models.scene;
  /** Per structure, what its last compile saw: a compile again only when any of it moved. */
  const seen = new Map<Ref, readonly unknown[]>();
  const signature = (structure: Ref): readonly unknown[] => {
    const state = engine.state.data;
    const cell = state.cells.get(structure);
    const out: unknown[] = [cell?.obj, (cell?.transform.tags ?? []).find(isLayersTag)];
    for (const r of representationCells(engine, structure)) out.push(r.ref, state.cells.get(r.ref)?.obj);
    return out;
  };
  const same = (a: readonly unknown[] | undefined, b: readonly unknown[]) =>
    !!a && a.length === b.length && a.every((x, i) => x === b[i]);

  return async () => {
    const state = engine.state.data;
    const b = engine.build();
    let wrote = false;
    for (const root of scene().roots.value) {
      if (root.kind !== 'structure') continue;
      const layers = layersFromTags(state.cells.get(root.id)?.transform.tags);
      if (layers.length === 0 && !seen.has(root.id)) continue;
      const sig = signature(root.id);
      if (same(seen.get(root.id), sig)) continue;
      wrote = compileLayers(engine, scene(), root.id, layers, b) || wrote;
      if (layers.length === 0) seen.delete(root.id);
      else seen.set(root.id, sig);
    }
    for (const ref of seen.keys()) if (!state.cells.has(ref)) seen.delete(ref);
    if (wrote) {
      await b.commit();
      // what the compile wrote moved the objects: seen as they are now
      for (const ref of seen.keys()) seen.set(ref, signature(ref));
    }
  };
}

/**
 * What the selection model gives a layer (`StructSelectionModel`, the default spec's: its code never in the minimal
 * plugin): each structure's part as a layer's target, and atoms as a short address.
 */
export interface SelectionParts {
  layerTarget(
    read: Target,
    expressionOf: (part: Target) => ScriptExpression,
  ): { structures?: readonly Ref[]; target: Target; per?: ReadonlyMap<Ref, Target> };
  addressOf(loci: StructureElement.Loci, maxRanges: number): string | undefined;
}

/**
 * A layer's target and scope from a target input: a component node is its own target, scoped to it. The live
 * selection (plugin › Themes › Layers): each structure holds its own part, never another's (`per`): its address as an
 * expression when it reads back, else its atoms as an expression of that structure (the engine's loci → expression).
 */
function layerTarget(
  ctx: StructFeatureContext,
  input: TargetInput,
  scope?: Ref,
): { structures: readonly Ref[]; target: Target; scope?: Ref; per?: ReadonlyMap<Ref, Target> } {
  const scene = ctx.models.scene;
  const read = ctx.targets.readInput(input);
  const selected = (ctx.models as { selection?: SelectionParts }).selection?.layerTarget(read, (t) =>
    toExpression(compileTarget(ctx.engine, t.select, (x) => ctx.targets.compile(x))),
  );
  // exact atoms (a pick's bundle, the atom menu's): each structure's own element-level query (the reader's `asQuery`)
  const held = selected?.target ?? read;
  const live = !selected?.per && holdsAtoms(held.select) ? ctx.targets.asQuery(held) : selected;
  if (live?.per)
    return { structures: live.structures!, target: live.target, per: live.per, ...(scope ? { scope } : {}) };
  const target = live?.target ?? read;
  if ('node' in target.select) {
    const node = scene.get(target.select.node);
    const structures = structuresOf(scene, target);
    if (node?.kind === 'component') {
      const own = componentTarget(ctx.engine, node.id)!;
      return { structures, target: { select: own.select }, scope: node.id };
    }
    return { structures, target: { select: { all: true } }, ...(scope ? { scope } : {}) };
  }
  // the structures resolved now are the layer's: each structure keeps its own
  return { structures: structuresOf(scene, target), target: { select: target.select }, ...(scope ? { scope } : {}) };
}

/** A layer's `where` prints at most this many ranges; past them its atom count. */
const WhereRanges = 4;

/** A layer target's own part in a structure (the selection's), else the one target. */
const targetIn = (t: { target: Target; per?: ReadonlyMap<Ref, Target> }, structure: Ref) =>
  t.per?.get(structure) ?? t.target;

export function layerCommands(ctx: StructFeatureContext): StructCommand[] {
  const { engine } = ctx;
  const scene = () => ctx.models.scene;
  const stored = (s: Ref) => layersFromTags(engine.state.data.cells.get(s)?.transform.tags);

  /** Writes a structure's layers (its tag) and compiles them, in one edit. */
  const write = async (structure: Ref, layers: readonly StoredLayer[]) => {
    const cell = engine.state.data.cells.get(structure)!;
    const b = engine.build();
    const old = (cell.transform.tags ?? []).filter(isLayersTag);
    const to = b.to(structure);
    if (old.length) to.untag(old);
    const tag = layersTag(layers);
    if (tag) to.tag(tag);
    compileLayers(engine, scene(), structure, layers, b);
    await b.commit();
    const max = ctx.config.themes.layers.maxPerStructure;
    if (layers.length > max) {
      const code = 'struct.layer.many';
      ctx.report({
        code,
        severity: 'warning',
        message: `${layers.length} style layers on '${scene().get(structure)?.label}': many layers slow updates`,
      });
    }
  };

  const layerOf = (ref: Ref) => {
    const at = parseLayerRef(ref);
    const layers = at ? stored(at.structure) : [];
    const index = at ? layers.findIndex((l) => l.id === at.id) : -1;
    if (!at || index < 0) throw codedError('struct.layer.not-found', `No style layer '${ref}'`);
    return { structure: at.structure, layers, index };
  };

  const add = async (args: {
    target: TargetInput;
    kind: StyleLayerKind;
    value: unknown;
    scope?: Ref;
    types?: readonly string[];
    role?: 'hide';
  }) => {
    if (args.scope !== undefined && scene().get(args.scope)?.kind !== 'component') {
      throw codedError('struct.scene.not-found', `No component '${args.scope}'`);
    }
    const value = normalizeValue(args.kind, args.value);
    const t = layerTarget(ctx, args.target, args.scope);
    const { structures, scope } = t;
    // sorted and once each, so the same types are the same place; none (or an empty list) is every type
    const types = args.types?.length ? [...new Set(args.types)].sort() : undefined;
    const refs: Ref[] = [];
    let changed = false;
    for (const structure of structures) {
      const layers = [...stored(structure)];
      const layer = {
        kind: args.kind,
        target: targetIn(t, structure),
        value,
        ...(scope ? { scope } : {}),
        ...(types ? { types } : {}),
        ...(args.role ? { role: args.role } : {}),
      };
      const place = placeOf(engine, layer);
      const same =
        ctx.config.themes.layers.samePlace === 'replace' ? layers.findIndex((l) => placeOf(engine, l) === place) : -1;
      if (same >= 0) {
        refs.push(layerRef(structure, layers[same].id));
        if (sameValue(layers[same].value, value) && layers[same].role === layer.role) continue;
        // the value and whose it is (a person's transparency over a hide's place is the person's)
        const { role: _role, ...kept } = layers[same];
        layers[same] = { ...kept, value, ...(layer.role ? { role: layer.role } : {}) };
      } else {
        const id = `l${layers.reduce((m, l) => Math.max(m, Number(l.id.slice(1)) || 0), 0) + 1}`;
        layers.push({ id, ...layer });
        refs.push(layerRef(structure, id));
      }
      await write(structure, layers);
      changed = true;
    }
    const data = { ref: refs[0] };
    if (!changed) return { ...Unchanged('The layer is already so'), data };
    // what was styled in words: the live selection's (its summary's words, where then how many: plugin › Selection,
    // Words), else the structures
    const sel = t.per
      ? (
          ctx.models as {
            selection?: {
              summary: ReadonlyState<{ count: Counts; label: string; others?: string }>;
              granularity: ReadonlyState<string>;
            };
          }
        ).selection
      : undefined;
    const summary = sel?.summary.value;
    const c = summary?.count;
    const plural = (n: number, w: string) => `${n} ${w}${n === 1 ? '' : 's'}`;
    // beside other kinds, the atoms' count only (a layer styles atoms): picked by atom said in atoms, else in residues
    const atoms = c && (c.atoms === 1 || sel?.granularity.value === 'element');
    const what = c
      ? !summary?.others
        ? summary!.label
        : atoms
          ? plural(c.atoms, 'atom')
          : plural(c.residues, 'residue')
      : plural(refs.length, 'structure');
    // the step says what was done to what (plugin › History, Step labels)
    // the step's words, loaded with the first step that needs them (off the app's start)
    const { colorWords, nodeWords, StepWords, targetWords } = await import('../../commands/step-words.js');
    const target = targetWords(args.target, nodeWords(scene()));
    // a cleared value reads as clearing, never as adding (`isClear`)
    const label = isClear(value)
      ? StepWords.clear(args.kind, target)
      : args.kind === 'color'
        ? StepWords.color(target, colorWords(args.value))
        : StepWords.layer(args.kind, target);
    return {
      ...Changed(
        `${isClear(value) ? `Cleared ${args.kind} on` : args.kind === 'color' ? 'Colored' : `Added ${args.kind} to`} ${what}`,
      ),
      data,
      label,
      target: '',
    };
  };

  const color: StructCommand<{ target: TargetInput; color: string | number; types?: readonly string[] }, { ref: Ref }> =
    {
      id: 'representation.color',
      group: 'styles',
      needs: ['loaded-structure'],
      title: 'Color',
      category: 'Representation',
      effect: 'commit',
      params: () => ({
        target: PD.Value<TargetInput>(''),
        color: PD.Value<string | number>(0),
        types: optional(PD.Value<readonly string[]>([])),
      }),
      run: (args) => add({ target: args.target, kind: 'color', value: args.color, types: args.types }),
    };

  const addLayer: StructCommand<
    { target: TargetInput; kind: StyleLayerKind; value: unknown; scope?: Ref; types?: readonly string[] },
    { ref: Ref }
  > = {
    id: 'representation.add-layer',
    group: 'styles',
    needs: ['loaded-structure'],
    title: 'Add style layer',
    category: 'Representation',
    effect: 'commit',
    params: () => ({
      target: PD.Value<TargetInput>(''),
      kind: PD.Select<StyleLayerKind>('color', PD.arrayToOptions([...StyleLayerKinds])),
      value: PD.Value<unknown>(undefined),
      scope: optional(PD.Text('')),
      types: optional(PD.Value<readonly string[]>([])),
      role: optional(PD.Value<'hide' | undefined>(undefined)),
    }),
    run: (args) => add(args),
  };

  const updateLayer: StructCommand<{ ref: Ref; value?: unknown; target?: TargetInput }> = {
    id: 'representation.update-layer',
    needs: ['loaded-structure'],
    title: 'Update style layer',
    category: 'Representation',
    effect: 'commit',
    coalesce: 'representation.update-layer',
    params: () => ({
      ref: PD.Text(''),
      value: optional(PD.Value<unknown>(undefined)),
      target: optional(PD.Value<TargetInput>('')),
    }),
    async run(args) {
      const { structure, layers, index } = layerOf(args.ref);
      const layer = layers[index];
      const next: StoredLayer = {
        ...layer,
        ...(args.value !== undefined ? { value: normalizeValue(layer.kind, args.value) } : {}),
        ...(args.target !== undefined ? { target: targetIn(layerTarget(ctx, args.target), structure) } : {}),
      };
      if (sameValue(next, layer)) return Unchanged('The layer is already so');
      const list = [...layers];
      list[index] = next;
      await write(structure, list);
      return Changed(`Updated the ${layer.kind} layer`);
    },
  };

  const moveLayer: StructCommand<{ ref: Ref; to: number }> = {
    id: 'representation.move-layer',
    needs: ['loaded-structure'],
    title: 'Move style layer',
    category: 'Representation',
    effect: 'commit',
    params: () => ({ ref: PD.Text(''), to: PD.Numeric(0, { min: 0, step: 1 }) }),
    async run(args) {
      const { structure, layers, index } = layerOf(args.ref);
      const to = Math.max(0, Math.min(layers.length - 1, Math.floor(args.to)));
      if (to === index) return Unchanged('The layer is already there');
      const list = [...layers];
      const [layer] = list.splice(index, 1);
      list.splice(to, 0, layer);
      await write(structure, list);
      return Changed(`Moved the ${layer.kind} layer to ${to + 1}`);
    },
  };

  const removeLayer: StructCommand<{ ref: Ref }> = {
    id: 'representation.remove-layer',
    needs: ['loaded-structure'],
    title: 'Remove style layer',
    category: 'Representation',
    effect: 'commit',
    params: () => ({ ref: PD.Text('') }),
    async run(args) {
      const { structure, layers, index } = layerOf(args.ref);
      await write(
        structure,
        layers.filter((_, i) => i !== index),
      );
      return Changed(`Removed the ${layers[index].kind} layer`);
    },
  };

  const clearLayers: StructCommand<{ target?: TargetInput; structure?: Ref }> = {
    id: 'representation.clear-layers',
    needs: ['loaded-structure'],
    title: 'Clear style layers',
    category: 'Representation',
    effect: 'commit',
    params: () => ({ target: optional(PD.Value<TargetInput>('')), structure: optional(PD.Text('')) }),
    async run(args) {
      let structures: readonly Ref[];
      let keyOf: ((structure: Ref) => string) | undefined;
      if (args.structure !== undefined) {
        if (scene().get(args.structure)?.kind !== 'structure')
          throw codedError('struct.scene.not-found', `No structure '${args.structure}'`);
        structures = [args.structure];
      } else if (args.target !== undefined) {
        const t = layerTarget(ctx, args.target);
        structures = t.structures;
        keyOf = (s) => componentKey(compileTarget(engine, targetIn(t, s).select));
      } else {
        structures = scene()
          .roots.value.filter((n) => n.kind === 'structure')
          .map((n) => n.id);
      }
      let removed = 0;
      for (const s of structures) {
        const layers = stored(s);
        const key = keyOf?.(s);
        const kept = key ? layers.filter((l) => componentKey(compileTarget(engine, l.target.select)) !== key) : [];
        if (kept.length === layers.length) continue;
        removed += layers.length - kept.length;
        await write(s, kept);
      }
      if (removed === 0) return Unchanged('No style layers to clear');
      return Changed(`Cleared ${removed} style layer${removed === 1 ? '' : 's'}`);
    },
  };

  return [color, addLayer, updateLayer, moveLayer, removeLayer, clearLayers];
}
