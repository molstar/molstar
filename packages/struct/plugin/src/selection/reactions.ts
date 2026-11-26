/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection's and the focus's reactions, each one named function, a trigger and its effect, returning its undo:
// what the features wire in their `init` (plugin › Selection, plugin › Focus). Each keeps a model true (a derived
// state, the engine's marks of the selection) and runs no command a person could run: none is a behavior (plugin ›
// Behaviors › What is not a behavior).

import type { Observable, ReadonlyState } from '@molstar/core/reactive';
import type { PluginContext } from '@molstar/plugin/context';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import type { EngineDataChange } from '../engine/bridge.js';
import type { PendingWork, SettleSource } from '../engine/settle.js';
import type { StructSceneModel } from '../models/scene.js';
import type { StructSelectionModel } from './model.js';
import { sceneStructure } from './pick.js';
import { EngineObjectTypes } from '../models/scene-kinds.js';
import type { Ref } from './types.js';

/** Trigger: an engine update. Effect: the selection follows its structures (gone: dropped; a new version: remapped). */
export function selectionFollowsStructures(
  selection: StructSelectionModel,
  engineData: ReadonlyState<EngineDataChange>,
): () => void {
  return engineData.listen(() => selection.sync());
}

/**
 * Trigger: the selection's atoms, a representation the engine made (the bridge's `representations`: its object
 * carries no marks), or a view attached. Effect: the engine's selection manager and its marks written, once per frame however many
 * operations ran (coalesced), only the structures that changed, and those whose representation is new, from the
 * plugin's selection; `settle` waits for the write (plugin › Selection › Marks).
 */
export function selectionMarks(
  engine: PluginContext,
  selection: StructSelectionModel,
  settle: { add(source: SettleSource): () => void },
  representations?: Observable<string>,
  views?: ReadonlyState<readonly unknown[]>,
): () => void {
  let written = new Map<Ref, StructureElement.Loci>();
  let scheduled = false;
  let disposed = false;
  const listeners = new Set<() => void>();
  const flush = () => {
    scheduled = false;
    if (disposed) return;
    const parts = selection.parts.value;
    const selects = engine.managers.interactivity?.lociSelects;
    for (const ref of new Set([...written.keys(), ...parts.keys()])) {
      const next = parts.get(ref);
      const before = written.get(ref);
      if (next === before) continue;
      const structure = (next ?? before)!.structure;
      const loci = next ?? StructureElement.Loci.none(structure);
      if (selects) selects.selectOnly({ loci }, false);
      else engine.managers.structure.selection.modify('set', loci);
    }
    written = new Map(parts);
    for (const fn of listeners) fn();
  };
  const schedule = () => {
    if (scheduled) return;
    scheduled = true;
    queueMicrotask(flush);
    for (const fn of listeners) fn();
  };
  const off = selection.parts.listen(schedule);
  // a view attached (again): what its representations carry from before (a selection changed while detached reached no
  // canvas) is cleared, and every structure's selection written again (plugin › Selection › Marks)
  let attached = views?.value.length ?? 0;
  const offViews = views?.listen((list) => {
    const grew = list.length > attached;
    attached = list.length;
    if (!grew) return;
    engine.managers.interactivity?.lociSelects.deselectAll();
    written = new Map();
    schedule();
  });
  // a new representation of a selected structure: that structure's marks written again
  const made = representations?.subscribe((ref) => {
    const structure = structureOfCell(engine, ref);
    if (structure === undefined || !selection.parts.value.has(structure)) return;
    written.delete(structure);
    schedule();
  });
  const source: SettleSource = {
    collect(out: PendingWork[]) {
      if (scheduled) out.push({ kind: 'derived', label: 'selection: marks' });
    },
    onChange(fn) {
      listeners.add(fn);
      return () => listeners.delete(fn);
    },
  };
  const offSettle = settle.add(source);
  return () => {
    disposed = true;
    off();
    made?.unsubscribe();
    offViews?.();
    offSettle();
  };
}

/** The scene structure a cell (a representation) draws: its first structure ancestor's topmost structure cell. */
function structureOfCell(engine: PluginContext, ref: Ref): Ref | undefined {
  const cells = engine.state.data.cells;
  let cell = cells.get(ref);
  while (cell) {
    const data = cell.obj?.data;
    if (cell.obj?.type.name === EngineObjectTypes.structure)
      return sceneStructure(engine, data as Structure)?.transform.ref;
    const parent = cell.transform.parent;
    cell = parent === cell.transform.ref ? undefined : cells.get(parent);
  }
  return undefined;
}

/** Trigger: the selection's and the focus's structures. Effect: the scene's current structures follow them. */
export function currentFollowsSelection(
  scene: StructSceneModel,
  sources: { selection?: ReadonlyState<readonly Ref[]>; focused?: ReadonlyState<Ref | undefined> },
): () => void {
  return scene.connectCurrent(sources);
}

/**
 * Trigger: an engine update. Effect: the focus clears when its structure is gone or switched (EC-276); its history
 * entry stays.
 */
export function focusFollowsStructures(engineData: ReadonlyState<EngineDataChange>, check: () => void): () => void {
  return engineData.listen(() => check());
}
