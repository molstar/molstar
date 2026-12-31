/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The checkpoint (plugin › History › Checkpoint): the engine's data tree and the plugin levels' saved states, taken
// before a commit and restored by its failure, its undo and its redo. The engine's tree is persistent: holding it is
// holding the tree as it was (it shares structure with the later ones), and restoring it is one engine update that
// rebuilds only the cells that differ, as the engine's own transaction does.

import { locationName } from '@molstar/core/util/location-name';
import type { StateTree } from '@molstar/core/state';
import type { PluginContext } from '@molstar/engine/context';
import type { HistoryPort } from '@molstar/ui/history/history-model';
import type { SessionLevel } from '../session/types.js';
import { withoutClass } from '../engine/errors.js';
import { transientCells } from '../engine/transient-cells.js';
import type { FilesOfStep, KeptFiles } from '../security/kept-files.js';
import { oneLine, redactText } from '../security/text.js';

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
  /** The ids are cells' refs: one that does not decode is a new cell's. Any other id is any text, kept as it is. */
  readonly refs?: boolean;
  /** The level's value (its `checkpoint()`'s) as items. */
  items(value: unknown): readonly SessionLevelItem[];
  /** Items as the level's value (what `restore` takes). */
  value(items: readonly SessionLevelItem[]): unknown;
  /** What its cells are made with: told an opened session's items (none, too) before they are, and the cells. */
  before?(
    items: readonly SessionLevelItem[],
    cells: readonly { readonly ref: string; readonly version: string; readonly transformer: string }[],
  ): void;
  /**
   * The value an opened session restores when it holds this level's include (its `scene` node, v5's included) but not
   * the level (the palette's legacy one, EC-316); none, or a session saved without the include: the level stays.
   */
  absent?(): unknown;
}

/**
 * The view as it was before a step (`CheckpointLevel.hold`). Called once the document is as it was: gives back what the
 * step took of it, unless somebody else changed it since.
 */
export interface ViewHold {
  (): void;
  /** Whether it is still as held, or as the step's own runs left it. */
  isOwn?(): boolean;
  /** What there is now is the step's own doing: called after each of its view runs. */
  keep?(): void;
  /** The run is kept: nothing is given back, and nothing held any more. `isStep`: Undo takes it back. */
  drop?(isStep: boolean): void;
}

/** A level of the session the plugin keeps itself (named selections, sequences' edits): saved and restored with it. */
export interface CheckpointLevel {
  /** The session level it is ('selections', 'sequences', …). */
  readonly id: string;
  /** Raised by every change: a `view` run that moved it changed the document (`struct.command.effect`). */
  revision(): number;
  /** Its state now, as a value nothing later changes. */
  checkpoint(): unknown;
  /** `isMove`: by an undo or a redo, which leaves the story's step shown as it is; else all is as it was. */
  restore(saved: unknown, isMove?: boolean): void | Promise<void>;
  /**
   * What it keeps of the view that no step undoes and a structure made again may take (the selection, the focus): asked
   * before a step, given back when the step is not kept (plugin › History, The view of a step not kept).
   */
  hold?(): ViewHold;
  /**
   * What of the story or the view goes with the scene (plugin › History, A scene replaced): asked as the scene is left,
   * put back, over the document it had, when it is there again.
   */
  ofScene?(): PutBack;
  /**
   * What plays over the document stops, a step of it still being shown given up: before an undo, a redo, another scene.
   * `reads`: only where one is being shown (a load beside the story).
   */
  still?(only?: 'reads'): void | Promise<void>;
  /**
   * It holds at most `bytes` of its own for steps that Undo and Redo go back to (an archive's files), the oldest let go
   * of first; how much it holds then.
   */
  boundHeld?(bytes: number): number;
  /** How a saved session keeps it, when it does. */
  readonly session?: CheckpointSession;
  /** A cleared session (`session.clear`) puts it back to empty: for what a level holds that is neither undone nor saved. */
  reset?(): void | Promise<void>;
}

/** Puts back what went with a scene; `holds`: what it keeps in memory for that, by what it is, in bytes. */
export interface PutBack {
  (): void | Promise<void>;
  readonly holds?: ReadonlyMap<object, number>;
}

/** One scene, from the load that shows it to the next that replaces it; `left`: puts back what went with it. */
export interface SceneShown {
  left?: readonly PutBack[];
}

export interface Checkpoint {
  readonly tree: StateTree;
  /** Cells in the tree when taken: the size estimate's measure. */
  readonly cells: number;
  readonly levels: ReadonlyMap<string, unknown>;
  /** The scene it is of: another one's brings back what went with it (`CheckpointLevel.ofScene`). */
  readonly scene?: SceneShown;
  /** The cells that had failed when it was taken: a restore does not miss them. */
  readonly failing?: ReadonlySet<string>;
  /** The files its cells had (plugin › History, Files of a step). */
  readonly files: FilesOfStep;
}

/** A cell a restore could not make again: what it is called, and why. */
export interface NotRestored {
  readonly what: string;
  readonly why: string;
}

/** The document's cells that failed of themselves (what hangs on one only waits), a drawing's left out. */
function failingCells(engine: PluginContext): Set<string> | undefined {
  const { data } = engine.state;
  let out: Set<string> | undefined;
  for (const [ref, cell] of data.cells) {
    if (cell.status !== 'error' || transientCells(data)?.isTransient(cell.transform)) continue;
    (out ??= new Set()).add(ref);
  }
  return out;
}

const ArchiveGone = 'open its file again: Undo no longer holds it';

function notRestored(
  engine: PluginContext,
  before: ReadonlySet<string> | undefined,
  nameOf: (address: string) => string,
): NotRestored[] {
  const out: NotRestored[] = [];
  for (const ref of failingCells(engine) ?? []) {
    if (before?.has(ref)) continue;
    const cell = engine.state.data.cells.get(ref)!;
    const params = (cell.transform.params ?? {}) as { label?: unknown; url?: unknown };
    const url = typeof params.url === 'string' ? params.url : (params.url as { url?: unknown } | undefined)?.url;
    const file = typeof url === 'string' ? nameOf(url) : undefined;
    const label = typeof params.label === 'string' ? params.label : undefined;
    // (an opened archive's files that Undo had no room for are nowhere to be read)
    const why = file && url!.toString().startsWith('arcp:') ? ArchiveGone : (cell.errorText ?? '');
    out.push({
      what: (label && oneLine(redactText(label))) || file || cell.transform.transformer.definition.display.name,
      why: /^Aborted\b/.test(why) ? 'stopped' : redactText(withoutClass(why)),
    });
  }
  return out;
}

/** What was not brought back, in a sentence: the first few, each with its reason. */
export function notRestoredWords(lost: readonly NotRestored[]): string {
  const shown = lost.slice(0, 3).map((l) => (l.why ? `${l.what} (${l.why})` : l.what));
  return shown.join(', ') + (lost.length > shown.length ? ` and ${lost.length - shown.length} more` : '');
}

/** History's port, and what its latest restore could not bring back (asked once). */
export interface CheckpointPort extends HistoryPort<Checkpoint> {
  /** `isMove`: by an undo or a redo (one with a step's `label` is, unless said). */
  restore(c: Checkpoint, label?: string, isMove?: boolean): Promise<void>;
  takeNotRestored(): readonly NotRestored[];
  /** The files its latest restore read from the network, by name (asked once). */
  takeReadAgain(): readonly string[];
  /** The scene is about to be replaced as a whole: what plays stops, and its story and its view are kept with it. */
  replacing(): Promise<void>;
  /** What plays over the document stops. */
  still(only?: 'reads'): Promise<void>;
  /** No run is under way: the files of what it would have gone back to are the history's alone to hold. */
  idle(): void;
  /** Whether what a run would go back to is held. */
  readonly isHolding: boolean;
  /** From now to the returned call: what fails then and did not now is not restored (a transaction's own revert). */
  watch(): () => void;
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

const treeBytes = (c: Checkpoint) => c.cells * CheckpointBytesPerCell;

/**
 * What of `checkpoints`, the oldest first, fits in `max` bytes (plugin › History, Bounds): how many of the last ones
 * with what their scenes left (`kept`, one at least), each thing counted once; then what the levels hold (`others`, given what
 * is left) and their files in the bytes still left, the newest step's first: the rest are let go of, and read again when
 * their step is restored.
 */
export function boundCheckpoints(
  checkpoints: readonly Checkpoint[],
  max: number,
  others: (left: number) => number = () => 0,
): { kept: number; bytes: number } {
  const counted = new Set<object>();
  const once = (what: object, size: number) => {
    if (counted.has(what)) return 0;
    counted.add(what);
    return size;
  };
  let bytes = 0;
  let kept = 0;
  const newest = [...checkpoints].reverse();
  for (const c of newest) {
    let more = treeBytes(c);
    for (const { holds } of c.scene?.left ?? []) for (const [what, size] of holds ?? []) more += once(what, size);
    if (kept && bytes + more > max) break;
    bytes += more;
    kept++;
  }
  const steps = bytes;
  bytes += others(Math.max(0, max - bytes));
  const dropped = new Set<object>();
  for (const c of newest.slice(0, kept))
    for (const [key, file] of c.files) {
      const more = file.isHeld ? 0 : once(file, file.size);
      if (more && bytes + more > max) dropped.add(file);
      if (dropped.has(file)) c.files.delete(key);
      else bytes += more;
    }
  return { kept, bytes: steps };
}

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

/** What a part does with its marks (plugin › History › Checkpoint, Marks). */
export interface CheckpointMarking {
  /** The document as it is now in this run, under a name: the part's older one of that name is gone. */
  mark(name: string): void;
  /** Back to it, as one of this run's changes; false: there is none. */
  backTo(name: string): Promise<boolean>;
}

/** Documents to go back to: one a part and name, never given out. */
export class CheckpointMarks {
  readonly #marks = new Map<string, Checkpoint>();

  constructor(
    private readonly port: CheckpointPort,
    private readonly hasLane: () => boolean,
  ) {}

  of(owner: string): CheckpointMarking {
    const keyOf = (name: string) => {
      if (!this.hasLane()) throw new Error('A checkpoint is marked, and gone back to, in a run or a group');
      return `${owner} ${name}`;
    };
    return {
      mark: (name) => void this.#marks.set(keyOf(name), this.port.checkpoint()),
      backTo: async (name) => {
        const mark = this.#marks.get(keyOf(name));
        if (mark) await this.port.restore(mark);
        return !!mark;
      },
    };
  }

  clear() {
    this.#marks.clear();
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
  files?: () => KeptFiles | undefined,
): CheckpointPort {
  let lost: readonly NotRestored[] = [];
  let readAgain: readonly string[] = [];
  /** The cells a restore did not make again: tried at the next one. */
  let missed = new Set<string>();
  let scene: SceneShown = {};
  const still = async (only?: 'reads') => {
    for (const l of levels.list) await l.still?.(only);
  };
  /** The scene is left: what goes with it is kept as it is now. */
  const leave = () => {
    scene.left = levels.list.flatMap((l) => l.ofScene?.() ?? []);
  };
  const failed = (before: ReadonlySet<string> | undefined) => {
    lost = notRestored(engine, before, (a) => files?.()?.names.of(a) ?? locationName(a));
    missed = new Set([...(failingCells(engine) ?? [])].filter((ref) => !before?.has(ref)));
  };
  /** The missed ones out of the tree: the restored one makes them anew (what did not change is not evaluated). */
  const forgetMissed = async (tree: StateTree) => {
    const { data } = engine.state;
    const again = [...missed].filter((ref) => data.cells.get(ref)?.status === 'error' && tree.transforms.has(ref));
    if (!again.length) return;
    const b = data.build();
    for (const ref of again) b.delete(ref);
    await engine.runTask(data.updateTree(b, { doNotLogTiming: true }));
  };
  return {
    still,
    async replacing() {
      await still();
      leave();
      scene = {};
    },
    takeNotRestored() {
      const l = lost;
      lost = [];
      return l;
    },
    takeReadAgain() {
      const names = readAgain;
      readAgain = [];
      return names;
    },
    get isHolding() {
      return files?.()?.source !== undefined;
    },
    idle() {
      const kept = files?.();
      if (kept) kept.source = undefined;
    },
    watch() {
      const before = failingCells(engine);
      const kept = files?.();
      if (kept) kept.source = kept.of(engine.state.data.cells.values());
      return () => failed(before);
    },
    checkpoint() {
      const saved = new Map<string, unknown>();
      for (const l of levels.list) saved.set(l.id, l.checkpoint());
      // the document only: a drawing (transient cells) is never restored; its feature draws it again (a level)
      const tree = transientCells(engine.state.data)?.withoutTransient(immutableTree(engine)) ?? immutableTree(engine);
      const failing = failingCells(engine);
      // (one a restore missed is missed until it is there)
      for (const ref of missed) failing?.delete(ref);
      const kept = files?.();
      const own: FilesOfStep = kept?.of(engine.state.data.cells.values()) ?? new Map();
      // what a transaction that fails is taken back to, before this is restored
      if (kept) kept.source = own;
      const cells = engine.state.data.cells.size;
      return { tree, cells, levels: saved, scene, files: own, ...(failing?.size ? { failing } : {}) };
    },
    async restore(c, label, isMove = label !== undefined) {
      const t0 = performance.now();
      const back = c.scene !== undefined && c.scene !== scene ? c.scene : undefined;
      if (back) {
        await still();
        // (a redo brings this one back as it is now)
        leave();
      }
      const kept = files?.();
      const asked = new Set<string>();
      if (kept) {
        kept.source = c.files;
        kept.readAgain = asked;
      }
      try {
        await forgetMissed(c.tree);
        await engine.runTask(engine.state.data.updateTree(c.tree, { doNotLogTiming: true }));
        // the restored tree holds no drawing: what draws it draws again (plugin › Engine › Transient cells)
        transientCells(engine.state.data)?.restored?.();
        for (const l of levels.list) if (c.levels.has(l.id)) await l.restore(c.levels.get(l.id), isMove);
        if (back) {
          scene = back;
          for (const putBack of back.left ?? []) await putBack();
          back.left = undefined;
        }
      } finally {
        if (kept) kept.readAgain = undefined;
      }
      readAgain = [...asked];
      failed(c.failing);
      restored?.(performance.now() - t0, label);
    },
    size: treeBytes,
  };
}
