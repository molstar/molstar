/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What is drawn follows every eye on the path (plugin › Scene › Visibility): hiding a structure hides its
// descendants' drawing without changing their own eyes, and showing it again draws exactly those whose eyes are on.
// The engine draws a representation by its own cell's eye only; this follows each update's changed cells and sets
// the representations under them.

import type { ReadonlyState } from '@molstar/core/reactive';
import type { StateObjectCell } from '@molstar/core/state';
import type { PluginContext } from '@molstar/plugin/context';
import { PluginStateObject } from '@molstar/plugin/state/objects';
import type { EngineDataChange } from '../../engine/bridge.js';

export function followDrawnVisibility(engine: PluginContext, data: ReadonlyState<EngineDataChange>): () => void {
  return data.listen((change) => {
    const state = engine.state.data;
    const seen = new Set<string>();
    let synced = false;
    const visit = (ref: string, hiddenAbove: boolean) => {
      if (seen.has(ref)) return;
      seen.add(ref);
      const cell = state.cells.get(ref);
      if (!cell) return;
      const hidden = hiddenAbove || !!cell.state.isHidden;
      if (applyDrawn(cell, hidden)) synced = true;
      const children = state.tree.children.get(ref);
      if (children) for (const c of children.values()) visit(c, hidden);
    };
    for (const ref of change.changed) visit(ref, hiddenAbove(engine, ref));
    if (synced) engine.canvas3d?.syncVisibility();
  });
}

function hiddenAbove(engine: PluginContext, ref: string) {
  const cells = engine.state.data.cells;
  let t = cells.get(ref)?.transform;
  while (t && t.parent !== t.ref) {
    const parent = cells.get(t.parent);
    if (!parent) return false;
    if (parent.state.isHidden) return true;
    t = parent.transform;
  }
  return false;
}

function applyDrawn(cell: StateObjectCell, hidden: boolean) {
  if (!PluginStateObject.isRepresentation3D(cell.obj)) return false;
  const repr = cell.obj.data.repr;
  if (repr.state.visible === !hidden) return false;
  repr.setState({ visible: !hidden });
  return true;
}
