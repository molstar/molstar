/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The engine side of ANVIL's Struct* part (the package's `_spec`, Plugin part): what the engine hook keeps per plugin,
// and the reads and writes of the engine's state tree the model and the commands share. Reached only through the
// hook's engine (plugin › Extensions › Engine hook): the extension sees no engine otherwise.

import { Vec3 } from '@molstar/core/math/linear-algebra';
import { State as Reactive } from '@molstar/core/reactive';
import { type State, StateTransformer, type StateTransform } from '@molstar/core/state';
import { Task } from '@molstar/core/task';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Structure } from '@molstar/model/model/structure';
import {
  decoratedParent,
  propertiesNodeOf,
  setCellVisible,
  type StructEngineContext,
} from '@molstar/struct-plugin/extension';
import { MembraneOrientation3D } from '../behavior.js';
// the settings from `prop.ts`, never `algorithm.ts` first: the two import each other, the property's first
import {
  type MembraneOrientation,
  MembraneOrientationParams as ANVILParams,
  type MembraneOrientationProps as ANVILProps,
  MembraneOrientationProvider,
} from '../prop.js';
import type { MembraneOrientationProps as LookProps } from '../representation.js';
import type { MembraneRow } from './types.js';

export type Engine = StructEngineContext['engine'];
type Tree = State['tree'];

export const PropName = MembraneOrientationProvider.descriptor.name;
const Tag = 'membrane-orientation-3d';
const PropertiesTransformer = 'ms-plugin.custom-structure-properties';

/** What the hook keeps per plugin (by its models): the engine, a revision moved by each engine update and computation. */
export interface EnginePart {
  readonly engine: Engine;
  readonly revision: Reactive<number>;
}

export const Engines = new WeakMap<object, EnginePart>();

export const bump = (part: EnginePart) => part.revision.set(part.revision.value + 1);

/**
 * The structure a structure node draws: its last decorator's (a conformation transform's moved atoms; what the
 * membrane under it is computed on), if it holds one.
 */
export function structureAt(engine: Engine, ref: string): Structure | undefined {
  if (!engine.state.data.cells.has(ref)) return undefined;
  const obj = engine.state.data.cells.get(decoratedParent(engine, ref))?.obj;
  return obj?.type.name === 'Structure' ? (obj.data as Structure) : undefined;
}

const Applies = new WeakMap<Structure, boolean>();

/** v5's `isApplicable`: atomic, a protein entity of 15 residues or more (once per structure: it walks the entities). */
export function appliesTo(s: Structure | undefined): boolean {
  if (!s) return false;
  let a = Applies.get(s);
  if (a === undefined) Applies.set(s, (a = MembraneOrientationProvider.isApplicable(s)));
  return a;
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

/** The membrane's cell under the structure. */
export function membraneRef(engine: Engine, ref: string): string | undefined {
  return subtree(engine.state.data.tree, ref).find((t) => t.transformer.id === MembraneOrientation3D.id)?.ref;
}

/** The structure's properties node, through the decorators above it (every load's; none on an older tree). */
const propertiesNode = (engine: Engine, ref: string): StateTransform | undefined => propertiesNodeOf(engine, ref);

type PropertiesParams = { autoAttach: string[]; properties: Record<string, unknown> };

/** ANVIL's settings the structure's membrane is placed with: its properties node's, else the defaults (v5's). */
export function settingsOf(engine: Engine, ref: string): ANVILProps {
  const p = propertiesNode(engine, ref)?.params as PropertiesParams | undefined;
  return { ...PD.getDefaultValues(ANVILParams), ...(p?.properties?.[PropName] as Partial<ANVILProps> | undefined) };
}

/** The membrane as placed (none before a command computed it). */
export function placed(s: Structure | undefined): MembraneOrientation | undefined {
  return s ? MembraneOrientationProvider.get(s.root).value : undefined;
}

/** The distance between the two planes, in Å. */
export function thicknessOf(m: MembraneOrientation): number {
  return Math.abs(Vec3.dot(Vec3.sub(Vec3(), m.planePoint1, m.planePoint2), m.normalVector));
}

/** The membrane node's look (v5's representation params). */
export function lookOf(engine: Engine, ref: string | undefined): LookProps | undefined {
  return ref ? (engine.state.data.tree.transforms.get(ref)?.params as LookProps | undefined) : undefined;
}

/** Whether the membrane's node is there and not hidden. */
export const isShown = (engine: Engine, node: string | undefined): boolean =>
  !!node && !engine.state.data.cells.get(node)?.state.isHidden;

/** A structure's row, read from the engine (nothing computed). */
export function readRow(engine: Engine, ref: string): MembraneRow {
  const s = structureAt(engine, ref);
  const settings = settingsOf(engine, ref);
  if (!s) return { applies: false, shown: false, settings };
  const m = placed(s);
  const node = membraneRef(engine, ref);
  const p = lookOf(engine, node);
  return {
    applies: appliesTo(s),
    shown: isShown(engine, node),
    ...(node ? { node } : {}),
    ...(m ? { thickness: Math.round(thicknessOf(m) * 10) / 10 } : {}),
    ...(p
      ? {
          look: {
            planes: p.visuals.includes('bilayer-planes'),
            rims: p.visuals.includes('bilayer-rims'),
            dashed: p.dashedLines,
            opacity: p.sectorOpacity,
          },
        }
      : {}),
    settings,
  };
}

/** Computes the membrane with the structure's settings (local, once a structure and settings), stopped by the signal. */
export async function compute(
  part: EnginePart,
  s: Structure,
  signal: AbortSignal,
): Promise<MembraneOrientation | undefined> {
  signal.throwIfAborted();
  const { engine } = part;
  const task = Task.create('Membrane orientation', (runtime) =>
    MembraneOrientationProvider.attach(
      { runtime, assetManager: engine.managers.asset, errorContext: engine.errorContext },
      s,
    ),
  );
  const stop = () => engine.managers.task.requestAbort(task.id, 'Cancelled');
  signal.addEventListener('abort', stop, { once: true });
  try {
    await engine.runTask(task);
  } finally {
    signal.removeEventListener('abort', stop);
    // the membrane is the structure's property, no engine update: the rows read it again
    bump(part);
  }
  // a small structure is done before the task looks at its abort: nothing goes on from it
  signal.throwIfAborted();
  return placed(s);
}

/**
 * Places the membrane, in one engine update: ANVIL's settings (when given) in the structure's custom-properties node
 * (inserted when it has none: undo and sessions carry them), the membrane's node under it, so new settings place it
 * again; the property is never auto-attached by the node (it is set, the membrane's node computes it).
 */
export async function place(engine: Engine, ref: string, s: Structure, settings: ANVILProps | undefined) {
  const b = engine.state.data.build();
  const node = propertiesNode(engine, ref);
  let holder: ReturnType<typeof b.to>;
  if (settings && node) {
    const p = node.params as PropertiesParams;
    b.to(node.ref).update({
      autoAttach: p.autoAttach.filter((n) => n !== PropName),
      properties: { ...p.properties, [PropName]: settings },
    } as never);
    holder = b.to(node.ref);
  } else if (settings) {
    // ANVIL's own params only: every other property is left as it is (its params never written here)
    holder = b
      .to(ref)
      .apply(
        StateTransformer.get(PropertiesTransformer) as never,
        { autoAttach: [], properties: { [PropName]: settings } } as never,
      ) as never;
  } else holder = b.to(node?.ref ?? ref);
  const shown = membraneRef(engine, ref);
  const parent = shown ? engine.state.data.tree.transforms.get(shown)?.parent : undefined;
  if (!shown) holder.apply(MembraneOrientation3D as never, undefined, { tags: Tag });
  else if (settings && parent !== node?.ref) {
    // shown outside the settings' node: made again under it, its look kept
    const look = lookOf(engine, shown);
    b.delete(shown);
    holder.apply(MembraneOrientation3D as never, look as never, { tags: Tag });
  }
  await b.commit({ revertOnError: true });
  if (shown && engine.state.data.cells.has(shown)) setCellVisible(engine, shown, true);
}

/** Removes the membrane; false when there was none. */
export async function removeMembrane(engine: Engine, ref: string): Promise<boolean> {
  const m = membraneRef(engine, ref);
  if (!m) return false;
  await engine.state.data.build().delete(m).commit();
  return true;
}
