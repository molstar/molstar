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
import { Loci } from '@molstar/model/model/loci';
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
  // the other kinds' parts written, by node (plugin › Selection › A selection of any kind)
  let writtenNodes = new Map<Ref, Loci>();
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
    // a node's part: its node unmarked whole, then the part marked (v5's mark of any loci)
    const nodes = selection.nodes.value;
    for (const ref of new Set([...writtenNodes.keys(), ...nodes.keys()])) {
      const next = nodes.get(ref)?.loci;
      const before = writtenNodes.get(ref);
      if (next === before || !selects) continue;
      selects.deselect({ loci: wholeOf((before ?? next)!) }, false);
      if (next) selects.select({ loci: next }, false);
    }
    // written only where the engine's select manager took them: without one, a later write marks them still
    if (selects) writtenNodes = new Map([...nodes].map(([ref, n]) => [ref, n.loci]));
    for (const fn of listeners) fn();
  };
  const schedule = () => {
    if (scheduled) return;
    scheduled = true;
    queueMicrotask(flush);
    for (const fn of listeners) fn();
  };
  const off = selection.parts.listen(schedule);
  const offNodes = selection.nodes.listen(schedule);
  // a view attached (again): what its representations carry from before (a selection changed while detached reached no
  // canvas) is cleared, and every structure's selection written again (plugin › Selection › Marks)
  let attached = views?.value.length ?? 0;
  const offViews = views?.listen((list) => {
    const grew = list.length > attached;
    attached = list.length;
    if (!grew) return;
    engine.managers.interactivity?.lociSelects.deselectAll();
    written = new Map();
    writtenNodes = new Map();
    schedule();
  });
  // a new representation of a selected structure: that structure's marks written again
  const made = representations?.subscribe((ref) => {
    // a new representation of a selected node (a volume's, a shape's, a list's): its part written again
    const node = selectedNodeOfCell(engine, ref, selection.nodes.value);
    if (node !== undefined) {
      writtenNodes.delete(node);
      schedule();
      return;
    }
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
    offNodes();
    made?.unsubscribe();
    offViews?.();
    offSettle();
  };
}

/** A node's whole (a volume, a shape, a list): what its part's mark is cleared from. */
function wholeOf(loci: Loci): Loci {
  return Loci.applyGranularity(Loci.applyGranularity(Loci.applyGranularity(loci, 'volume'), 'shape'), 'particleList');
}

/** The selected node a cell (a representation) is, or is under. */
function selectedNodeOfCell(engine: PluginContext, ref: Ref, nodes: ReadonlyMap<Ref, unknown>): Ref | undefined {
  if (nodes.size === 0) return undefined;
  const cells = engine.state.data.cells;
  for (let cell = cells.get(ref); cell; ) {
    const at: Ref = cell.transform.ref;
    if (nodes.has(at)) return at;
    const parent: Ref = cell.transform.parent;
    cell = parent === at ? undefined : cells.get(parent);
  }
  return undefined;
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
