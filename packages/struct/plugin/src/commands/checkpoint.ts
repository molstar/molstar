/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The checkpoint (plugin › History › Checkpoint): the engine's data tree and the plugin levels' saved states, taken
// before a commit and restored by its failure, its undo and its redo. The engine's tree is persistent: holding it is
// holding the tree as it was (it shares structure with the later ones), and restoring it is one engine update that
// rebuilds only the cells that differ, as the engine's own transaction does.

import type { StateTree } from '@molstar/core/state';
import type { PluginContext } from '@molstar/engine/context';
import type { HistoryPort } from '@molstar/ui/history/history-model';
import type { SessionLevel } from '../session/types.js';
import { transientCells } from '../engine/transient-cells.js';

/** One item of a level in a saved session: its id (a structure's ref when `refs`), its value (plain data). */
export interface SessionLevelItem {
  readonly id: string;
  readonly value: unknown;
}

/**
 * How a level is written in a saved session and read back (plugin › Session, Levels): its node kind, its items' kind
 * and param, the save's include it goes with, ids as refs or not, and its value as items and back.
 */
export interface CheckpointSession {
  readonly kind: string;
  readonly item: string;
  readonly param: string;
  readonly include: SessionLevel;
  readonly refs?: boolean;
  /** The level's value (its `checkpoint()`'s) as items. */
  items(value: unknown): readonly SessionLevelItem[];
  /** Items as the level's value (what `restore` takes). */
  value(items: readonly SessionLevelItem[]): unknown;
  /**
   * The value an opened session restores when it holds this level's include (its `scene` node, v5's included) but not
   * the level (the palette's legacy one, EC-316); none, or a session saved without the include: the level stays.
   */
  absent?(): unknown;
}

/** A level of the session the plugin keeps itself (named selections, sequences' edits): saved and restored with it. */
export interface CheckpointLevel {
  /** The session level it is ('selections', 'sequences', …). */
  readonly id: string;
  /** Raised by every change: a `view` run that moved it changed the document (`struct.command.effect`). */
  revision(): number;
  /** Its state now, as a value nothing later changes. */
  checkpoint(): unknown;
  restore(saved: unknown): void | Promise<void>;
  /**
   * What it keeps of the view that no step undoes and a structure made again may take (the selection, the focus): asked
   * before a gesture's first run that reshapes the scene; the returned function gives back what the gesture's runs
   * took, once a cancelled one has put its values back (plugin › History, Gestures).
   */
  hold?(): () => void;
  /** How a saved session keeps it, when it does. */
  readonly session?: CheckpointSession;
  /** A cleared session (`session.clear`) puts it back to empty: for what a level holds that is neither undone nor saved. */
  reset?(): void | Promise<void>;
}

export interface Checkpoint {
  readonly tree: StateTree;
  /** Cells in the tree when taken: the size estimate's measure. */
  readonly cells: number;
  readonly levels: ReadonlyMap<string, unknown>;
}

/** What changed is read by identity: the tree, and each level's revision. */
export interface Revision {
  readonly state: PluginContext['state']['data'];
  readonly tree: StateTree;
  readonly levels: readonly number[];
}

/**
 * The estimate of a checkpoint's retained heap per cell, in bytes: the engine's snapshot of 10,000 cells retained
 * 0.86 MB (slice-0's measurement), so a held tree retains at most that much once nothing is shared. An estimate, not a
 * choice: `config.history.maxCheckpointBytes` is the item.
 */
export const CheckpointBytesPerCell = 90;

/** The engine's data tree as an immutable value (the state keeps a transient one and freezes it on read). */
export function immutableTree(engine: PluginContext): StateTree {
  const tree = engine.state.data.tree as StateTree & { asImmutable?(): StateTree };
  return tree.asImmutable ? tree.asImmutable() : tree;
}

export class CheckpointLevels {
  #levels: CheckpointLevel[] = [];

  /** A level joins every checkpoint; the returned function takes it out. An id twice throws. */
  add(level: CheckpointLevel): () => void {
    if (this.#levels.some((l) => l.id === level.id)) throw new Error(`Checkpoint level "${level.id}" is added twice`);
    this.#levels = [...this.#levels, level];
    return () => {
      this.#levels = this.#levels.filter((l) => l !== level);
    };
  }

  get list(): readonly CheckpointLevel[] {
    return this.#levels;
  }
}

export function revisionOf(engine: PluginContext, levels: CheckpointLevels): Revision {
  return { state: engine.state.data, tree: immutableTree(engine), levels: levels.list.map((l) => l.revision()) };
}

export function sameRevision(a: Revision, b: Revision): boolean {
  // a run that changed only transient cells (a drawing) changed nothing (plugin › Engine › Transient cells)
  if (a.levels.length !== b.levels.length) return false;
  if (a.tree !== b.tree && !transientCells(a.state)?.sameDocument(a.tree, b.tree)) return false;
  for (let i = 0; i < a.levels.length; i++) if (a.levels[i] !== b.levels[i]) return false;
  return true;
}

/**
 * The history's port over the engine and the levels; `restored(ms, label)` is told how long a restore took, and the
 * label of the step it undid or redid (none: a failed run taken back).
 */
export function checkpointPort(
  engine: PluginContext,
  levels: CheckpointLevels,
  restored?: (ms: number, label?: string) => void,
): HistoryPort<Checkpoint> {
  return {
    checkpoint() {
      const saved = new Map<string, unknown>();
      for (const l of levels.list) saved.set(l.id, l.checkpoint());
      // the document only: a drawing (transient cells) is never restored; its feature draws it again (a level)
      const tree = transientCells(engine.state.data)?.withoutTransient(immutableTree(engine)) ?? immutableTree(engine);
      return { tree, cells: engine.state.data.cells.size, levels: saved };
    },
    async restore(c, label) {
      const t0 = performance.now();
      await engine.runTask(engine.state.data.updateTree(c.tree, { doNotLogTiming: true }));
      // the restored tree holds no drawing: what draws it draws again (plugin › Engine › Transient cells)
      transientCells(engine.state.data)?.restored?.();
      for (const l of levels.list) if (c.levels.has(l.id)) await l.restore(c.levels.get(l.id));
      restored?.(performance.now() - t0, label);
    },
    size: (c) => c.cells * CheckpointBytesPerCell,
  };
}
