/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the last documents of an app say, in their order (plugin › Loading › MolViewSpec): which of a document's nodes a
// cell is of, and in which order the scene's nodes are said. Read from the documents' records in the tree.

import { Mat4 } from '@molstar/core/math/linear-algebra';
import { placementOfNode } from '../engine/decorators.js';
import type { StructPlugin, StructPluginInternals } from '../plugin-types.js';
import type { Ref } from '../models/scene-types.js';

interface SaidCell {
  readonly ref: Ref;
  readonly node: string;
  readonly transformer: string;
}

/** The cells the documents say, in the documents' order (`@molstar/mvs`'s record of each). */
function* saidCells(plugin: StructPlugin): Iterable<SaidCell> {
  for (const cell of (plugin as StructPluginInternals).host.engine.state.data.cells.values()) {
    if (cell.transform.transformer.id !== 'mvs.document-said') continue;
    const { said } = (cell.transform.params ?? {}) as { said?: { cells?: readonly SaidCell[] } };
    yield* said?.cells ?? [];
  }
}

/** The place of each cell in what the documents say: one that is not there is somebody else's. */
export function documentOrder(plugin: StructPlugin): ReadonlyMap<Ref, number> {
  const out = new Map<Ref, number>();
  for (const { ref } of saidCells(plugin)) if (!out.has(ref)) out.set(ref, out.size);
  return out;
}

/** Where a structure lies now, from its file's coordinates: its document's transforms, then what a person moved it. */
export function placeOfStructure(plugin: StructPlugin, ref: Ref): Mat4 {
  return placementOfNode((plugin as StructPluginInternals).host.engine, ref).matrix;
}

/** Whether a structure lies elsewhere than its document puts it (or its file, with none): somebody moved it since. */
export function movedBy(plugin: StructPlugin, ref: Ref): boolean {
  const { matrix, loaded } = placementOfNode((plugin as StructPluginInternals).host.engine, ref);
  return !Mat4.areEqual(matrix, loaded, 1e-4);
}

/** What makes a node of each kind known by its cells. */
const Makers: Readonly<Record<string, RegExp>> = {
  representation: /\.structure-representation-3d$/,
  component: /\.structure-component$|\.structure-component-from-/,
  primitives: /\.mvs-inline-primitive-data$/,
};

/** The document's node a cell is of: its kind and which of that kind it is, in the document's order. */
export function documentNodeOf(plugin: StructPlugin, ref: Ref): { kind: string; index: number } | undefined {
  const cells = [...saidCells(plugin)];
  const node = cells.find((c) => c.ref === ref)?.node;
  if (node === undefined) return undefined;
  for (const [kind, made] of Object.entries(Makers)) {
    const nodes = [...new Set(cells.filter((c) => made.test(c.transformer)).map((c) => c.node))];
    const index = nodes.indexOf(node);
    if (index >= 0) return { kind, index };
  }
  return undefined;
}
