/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection's and the focus's reactions, each one named function, a trigger and its effect, returning its undo:
// what the features wire in their `init` (plugin › Selection, plugin › Focus). Each keeps a model true (a derived
// state, the engine's marks of the selection) and runs no command a person could run: none is a behavior (plugin ›
// Behaviors › What is not a behavior).

import type { ReadonlyState } from '@molstar/core/reactive';
import type { PluginContext } from '@molstar/plugin/context';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { EngineDataChange } from '../engine/bridge.js';
import type { PendingWork, SettleSource } from '../engine/settle.js';
import type { StructSceneModel } from '../models/scene.js';
import type { StructSelectionModel } from './model.js';
import type { Ref } from './types.js';

/** Trigger: an engine update. Effect: the selection follows its structures (gone: dropped; a new version: remapped). */
export function selectionFollowsStructures(
  selection: StructSelectionModel,
  engineData: ReadonlyState<EngineDataChange>,
): () => void {
  return engineData.listen(() => selection.sync());
}

/**
 * Trigger: the selection's atoms. Effect: the engine's selection manager and its marks written, once per frame however
 * many operations ran (coalesced), only the structures that changed; `settle` waits for the write.
 */
export function selectionMarks(
  engine: PluginContext,
  selection: StructSelectionModel,
  settle: { add(source: SettleSource): () => void },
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
  const off = selection.parts.listen(() => {
    if (scheduled) return;
    scheduled = true;
    queueMicrotask(flush);
    for (const fn of listeners) fn();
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
    offSettle();
  };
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
