/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The engine side of assembly symmetry's Struct* part (the package's `_spec`, Plugin part): what the engine hook keeps
// per plugin, and the reads and writes of the engine's state tree the model and the commands share. Reached only
// through the hook's engine (plugin › Extensions › Engine hook): the extension sees no engine otherwise.

import { type State, StateTransformer, type StateTransform } from '@molstar/core/state';
import { State as Reactive } from '@molstar/core/reactive';
import { Task } from '@molstar/core/task';
import type { AssetManager } from '@molstar/core/util/assets';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Structure } from '@molstar/model/model/structure';
import { propertiesNodeOf, setCellVisible, type StructEngineContext } from '@molstar/struct-plugin/extension';
import { AssemblySymmetryData, AssemblySymmetryDataProvider, AssemblySymmetryProvider } from '../prop.js';
import { AssemblySymmetry3D, getAssemblySymmetryConfig } from '../transforms.js';
import { symmetryLabel } from './labels.js';
import type { SymmetryInfo } from './types.js';

export type Engine = StructEngineContext['engine'];
type Tree = State['tree'];

export const Tag = AssemblySymmetryData.Tag;
export const PropName = AssemblySymmetryProvider.descriptor.name;
const PropertiesTransformer = 'ms-plugin.custom-structure-properties';
const RepresentationTransformer = 'ms-plugin.structure-representation-3d';

/** What the hook keeps per plugin (by its models): the engine, a revision moved by each engine update and fetch. */
export interface EnginePart {
  readonly engine: Engine;
  readonly revision: Reactive<number>;
  /** Each representation's color before Color by cluster turned on: what turning it off puts back. */
  readonly colors: Map<string, { name: string; params: object }>;
}

export const Engines = new WeakMap<object, EnginePart>();

export const bump = (part: EnginePart) => part.revision.set(part.revision.value + 1);

/** The service the engine is configured for, by name (an error and the row's line say it). */
export function serviceName(engine: Engine): string {
  return getAssemblySymmetryConfig(engine).DefaultServerType === 'pdbe' ? 'PDBe' : 'RCSB PDB';
}

/** The service's params of the property (the engine's config: `assembly-symmetry.server-type`, `.server-url`). */
export function serviceParams(engine: Engine) {
  const c = getAssemblySymmetryConfig(engine);
  return { serverType: c.DefaultServerType, serverUrl: c.DefaultServerUrl };
}

/** The structure a cell holds, if it holds one. */
export function structureAt(engine: Engine, ref: string): Structure | undefined {
  const obj = engine.state.data.cells.get(ref)?.obj;
  return obj?.type.name === 'Structure' ? (obj.data as Structure) : undefined;
}

/**
 * Whether the row is for a structure: a PDB entry's assembly the service annotates (v5's `isApplicable`) with two
 * polymer chains or more (one has no symmetry but C1: no row, EC-222).
 */
export function appliesTo(s: Structure | undefined): boolean {
  if (!s || !AssemblySymmetryData.isApplicable(s)) return false;
  let polymers = 0;
  for (const u of s.units) if (u.polymerElements.length > 0 && ++polymers >= 2) return true;
  return false;
}

/** The symmetries as the row and the commands list them, numbered from 1. */
export function infosOf(s: Structure | undefined): SymmetryInfo[] | undefined {
  const list = s && AssemblySymmetryDataProvider.get(s).value;
  if (!list) return undefined;
  return list.map((x, i) => {
    const info = {
      index: i + 1,
      kind: x.kind,
      symbol: x.symbol,
      type: x.type,
      oligomericState: x.oligomeric_state,
      stoichiometry: [...x.stoichiometry],
      clusters: x.clusters?.length ?? 0,
      axes: x.rotation_axes?.length ?? 0,
    };
    return { ...info, label: symmetryLabel(info) };
  });
}

/** The transforms under `ref` (itself excluded), parents first. */
function subtree(tree: Tree, ref: string): StateTransform[] {
  const out: StateTransform[] = [];
  const walk = (r: string) => {
    tree.children.get(r).forEach((c) => {
      const t = tree.transforms.get(c);
      if (!t) return;
      out.push(t);
      walk(c);
    });
  };
  walk(ref);
  return out;
}

/** The structure's properties node, through the decorators above it (every load's; none on an older tree). */
export function propertiesNode(engine: Engine, ref: string): StateTransform | undefined {
  return propertiesNodeOf(engine, ref);
}

/** The axes' cell under the structure. */
export function axesRef(engine: Engine, ref: string): string | undefined {
  return subtree(engine.state.data.tree, ref).find((t) => t.transformer.id === AssemblySymmetry3D.id)?.ref;
}

/** Whether the axes' node is there and not hidden. */
export const isShown = (engine: Engine, node: string | undefined): boolean =>
  !!node && !engine.state.data.cells.get(node)?.state.isHidden;

/** The structure representations under the structure (its components' too). */
export function representations(engine: Engine, ref: string): StateTransform[] {
  return subtree(engine.state.data.tree, ref).filter((t) => t.transformer.id === RepresentationTransformer);
}

type PropertiesParams = { autoAttach: string[]; properties: Record<string, unknown> };

/** The chosen symmetry's index (from 0) in the properties node; -1: none chosen. */
export function chosenIndex(engine: Engine, ref: string): number {
  const p = propertiesNode(engine, ref)?.params as PropertiesParams | undefined;
  const v = p?.properties?.[PropName] as { symmetryIndex?: number } | undefined;
  return typeof v?.symmetryIndex === 'number' ? v.symmetryIndex : -1;
}

/** Whether every representation under the structure is colored by the clusters (one at least). */
export function coloredByCluster(engine: Engine, ref: string): boolean {
  const reprs = representations(engine, ref);
  return reprs.length > 0 && reprs.every((t) => colorOf(t).name === Tag.Cluster);
}

const colorOf = (t: StateTransform) =>
  ((t.params as { colorTheme?: { name: string; params: object } }).colorTheme ?? { name: '', params: {} }) as {
    name: string;
    params: object;
  };

/**
 * Chooses a symmetry and, as asked, shows its axes and colors by its clusters, in one engine update: the choice in the
 * structure's custom-properties node (inserted when it has none), so undo and sessions carry it; the axes under that
 * node, so a new choice updates them. The property is never auto-attached by the node (the `_spec`, Plugin part:
 * nothing reads outside a command's scoped assets): the choice is computed here, through the run's assets, from the
 * symmetries fetched already.
 */
export async function choose(
  part: EnginePart,
  ref: string,
  s: Structure,
  index: number,
  o: { axes?: boolean; color?: boolean },
  assets: AssetManager,
): Promise<void> {
  const engine = part.engine;
  const values = { ...serviceParams(engine), symmetryIndex: index };
  await engine.runTask(
    Task.create('Assembly symmetry', (runtime) =>
      AssemblySymmetryProvider.attach({ runtime, assetManager: assets, errorContext: engine.errorContext }, s, values),
    ),
  );
  const b = engine.state.data.build();
  const node = propertiesNode(engine, ref);
  let holder: ReturnType<typeof b.to>;
  if (node) {
    const p = node.params as PropertiesParams;
    b.to(node.ref).update({
      autoAttach: p.autoAttach.filter((n) => n !== PropName),
      properties: { ...p.properties, [PropName]: values },
    } as never);
    holder = b.to(node.ref);
  } else {
    const defaults = PD.getDefaultValues(engine.customStructureProperties.getParams(s)) as PropertiesParams;
    holder = b.to(ref).apply(
      StateTransformer.get(PropertiesTransformer) as never,
      {
        autoAttach: defaults.autoAttach.filter((n) => n !== PropName),
        properties: { ...defaults.properties, [PropName]: values },
      } as never,
    ) as never;
  }
  if (o.axes) holder.applyOrUpdateTagged(Tag.Representation, AssemblySymmetry3D as never);
  if (o.color !== undefined) recolor(part, b, ref, o.color);
  await b.commit({ revertOnError: true });
  // hidden before: the axes asked for are shown
  const axes = o.axes && axesRef(engine, ref);
  if (axes) setCellVisible(engine, axes, true);
}

/** The structure's representations colored by the clusters, or back to their color before (else their type's). */
export function recolor(part: EnginePart, b: ReturnType<Engine['state']['data']['build']>, ref: string, on: boolean) {
  const { engine, colors } = part;
  const themes = engine.representation.structure.themes.colorThemeRegistry;
  for (const t of representations(engine, ref)) {
    const color = colorOf(t);
    let next: { name: string; params: object };
    if (on) {
      if (color.name === Tag.Cluster) continue;
      colors.set(t.ref, color);
      next = { name: Tag.Cluster, params: { ...themes.get(Tag.Cluster).defaultValues } };
    } else {
      if (color.name !== Tag.Cluster) continue;
      const before = colors.get(t.ref);
      colors.delete(t.ref);
      if (before) next = before;
      else {
        const type = (t.params as { type?: { name: string } }).type?.name ?? '';
        const name = engine.representation.structure.registry.get(type)?.defaultColorTheme?.name ?? 'chain-id';
        next = { name, params: { ...themes.get(name).defaultValues } };
      }
    }
    b.to(t.ref).update({ ...(t.params as object), colorTheme: next } as never);
  }
}

/** Removes the axes; false when there were none. */
export async function removeAxes(engine: Engine, ref: string): Promise<boolean> {
  const axes = axesRef(engine, ref);
  if (!axes) return false;
  await engine.state.data.build().delete(axes).commit();
  return true;
}
