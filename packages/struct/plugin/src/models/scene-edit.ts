/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the scene's commands write into the engine's tree (the truth): a cell's params, its eye, its removal. Each is
// desired state: the same write twice changes nothing and says so (EC-9).

import type { StateObjectCell } from '@molstar/core/state';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PluginContext } from '@molstar/plugin/context';
import type { CommandResult } from '@molstar/ui/commands/types';
import { type CodedError, codedError } from '../reporting/errors.js';
import type { StructSceneModel } from './scene.js';
import type { Ref, SceneNode, SceneNodeKind } from './scene-types.js';

export const Unchanged = (message: string): CommandResult => ({ changed: false, message });
export const Changed = (message: string): CommandResult => ({ changed: true, undoable: true, message });

/** An optional param (absent keeps what is there), typed as the param it wraps so it fits `PD.Params`. */
export function optional<P extends PD.Any>(p: P): P {
  return PD.Optional(p as PD.Base<unknown>) as unknown as P;
}

export function notFound(what: string, ref: Ref): CodedError {
  return codedError('struct.scene.not-found', `No ${what} '${ref}'`);
}

/** The node `ref` of one of `kinds`, or a `struct.scene.not-found` error. */
export function nodeOf(scene: StructSceneModel, ref: Ref, kinds: readonly SceneNodeKind[], what: string): SceneNode {
  const node = scene.get(ref);
  if (!node || !kinds.includes(node.kind)) throw notFound(what, ref);
  return node;
}

export function cellOf(engine: PluginContext, ref: Ref): StateObjectCell {
  const cell = engine.state.data.cells.get(ref);
  if (!cell) throw notFound('cell', ref);
  return cell;
}

/** Sets a cell's eye (the engine's `isHidden`); false when it already is. */
export function setCellVisible(engine: PluginContext, ref: Ref, visible: boolean): boolean {
  const cell = cellOf(engine, ref);
  if (!cell.state.isHidden === visible) return false;
  engine.state.data.updateCellState(ref, { isHidden: !visible });
  return true;
}

/** Writes a cell's params; false when they are already these. */
export async function updateCellParams(engine: PluginContext, ref: Ref, params: object): Promise<boolean> {
  const cell = cellOf(engine, ref);
  if (sameValue(cell.transform.params, params)) return false;
  await engine.build().to(ref).update(params).commit();
  return true;
}

export async function removeCell(engine: PluginContext, ref: Ref) {
  await engine.build().delete(ref).commit();
}

/**
 * The topmost cell only `ref` hangs from (a map's or a list's data and parse cells, plumbing), so removing a root node
 * leaves nothing of it behind; a parent with other children, or a structure, stays.
 */
export function ownChain(engine: PluginContext, ref: Ref): Ref {
  const { tree, cells } = engine.state.data;
  let at = ref;
  for (;;) {
    const parent = cells.get(at)?.transform.parent;
    if (parent === undefined || parent === tree.root.ref || (tree.children.get(parent)?.size ?? 0) !== 1) return at;
    if (cells.get(parent)?.obj?.type.name === 'Structure') return at;
    at = parent;
  }
}

/** The cell a node's children hang from: the node's last decorator (a transform, custom properties, targets). */
export function tipOf(engine: PluginContext, ref: Ref): Ref {
  const { cells, tree } = engine.state.data;
  let at = ref;
  for (;;) {
    let next: Ref | undefined;
    tree.children.get(at)?.forEach((c) => {
      if (next === undefined && cells.get(c)?.transform.transformer.definition.isDecorator) next = c;
    });
    if (next === undefined) return at;
    at = next;
  }
}

/** The node's decorator of `transformer` (an id) between it and its children, if any. */
export function decoratorOf(engine: PluginContext, ref: Ref, transformer: string): Ref | undefined {
  const { cells, tree } = engine.state.data;
  let at = ref;
  for (;;) {
    let next: Ref | undefined;
    tree.children.get(at)?.forEach((c) => {
      if (next === undefined && cells.get(c)?.transform.transformer.definition.isDecorator) next = c;
    });
    if (next === undefined) return undefined;
    if (cells.get(next)!.transform.transformer.id === transformer) return next;
    at = next;
  }
}

/** Deep equality of plain params (typed arrays by value). */
export function sameValue(a: unknown, b: unknown): boolean {
  if (Object.is(a, b)) return true;
  if (typeof a !== 'object' || typeof b !== 'object' || !a || !b) return false;
  if (ArrayBuffer.isView(a) || ArrayBuffer.isView(b)) {
    if (!ArrayBuffer.isView(a) || !ArrayBuffer.isView(b)) return false;
    const x = a as unknown as ArrayLike<number>;
    const y = b as unknown as ArrayLike<number>;
    if (x.length !== y.length) return false;
    for (let i = 0; i < x.length; i++) if (x[i] !== y[i]) return false;
    return true;
  }
  if (Array.isArray(a) !== Array.isArray(b)) return false;
  const ka = Object.keys(a);
  const kb = Object.keys(b);
  if (ka.length !== kb.length) return false;
  for (const k of ka)
    if (!sameValue((a as Record<string, unknown>)[k], (b as Record<string, unknown>)[k])) return false;
  return true;
}
