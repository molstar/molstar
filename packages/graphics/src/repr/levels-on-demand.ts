/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { RuntimeContext } from '@molstar/core/task';
import { now } from '@molstar/core/util/now';

// Levels of detail that are geometries of their own, made as a view draws them: the coarsest of every item (a
// structure's unit, a particle target), a finer one of the items a view draws within its distances, made a few a turn
// (nearest first) and let go over the memory to keep. Of an item's levels one is drawn: the level of its distance once
// that and every coarser one draw, till then the finest of the coarser ones that do, in its place; so an item a level
// holds is held by every coarser one. Who holds the geometries (`LevelsOnDemandHost`) makes and drops them.

export type LevelValues = { readonly [k: string]: unknown };

/** What levels made on demand read of an item's geometry of a level, by its values */
export interface LevelsOnDemandKind {
  /** whether the geometry is drawn over the level's range and before it; whether that changed */
  setDrawn(values: LevelValues, range: boolean, before: boolean): boolean;
  /** what tells the geometry from one made again */
  getToken(values: LevelValues): unknown;
  /** settles once the geometry draws (none: it does) */
  whenReady(values: LevelValues): Promise<void> | undefined;
  /** about the bytes of the geometry */
  getBytes(values: LevelValues): number;
}

/** Who holds the levels' geometries of `LevelsOnDemand` */
export interface LevelsOnDemandHost {
  /** the coarsest level (every item's), as many finer ones before it; 0: no levels */
  coarsest(): number;
  /** the values of an item's geometry of a level, where it has one */
  getValues(level: number, item: number): LevelValues | undefined;
  /** what an item's geometry of a level costs to make, about (a turn makes `TurnCost` at most) */
  getCost(level: number): number;
  /** the MiB of the finer levels kept (0: all) */
  getMemory(): number;
  /** the finest level an item is made at (none: the finest) */
  getFinest?(item: number): number;
  /**
   * The items the `changed` levels hold are others (`LevelsOnDemand.getHeld`): their geometries made and dropped,
   * `added` the ones newly held. False: given up (destroyed meanwhile)
   */
  update(
    changed: ReadonlySet<number>,
    added: readonly { readonly level: number; readonly item: number }[],
    runtime: RuntimeContext,
  ): Promise<boolean>;
  /** values of a level's items were written (`LevelsOnDemandKind.setDrawn`): what draws them reads them again */
  written(level: number): void;
  /** what is drawn changed outside an update of the host's */
  told(): void;
  /** the view told again (`LevelsOnDemand.tell`): a still one tells none by itself */
  retell(): void;
  /** `turn` run once the host's updates before it are done, one at a time */
  run(turn: (runtime: RuntimeContext) => Promise<void>): Promise<void>;
  /** whether it has what the levels are of (its data given) */
  isLive(): boolean;
}

export interface LevelsOnDemand {
  /** the items a level but the coarsest holds */
  getHeld(level: number): Iterable<number>;
  /** as many finer levels as `count`, each holding what it did */
  setCount(count: number): void;
  /** no level holds an item: other levels, or other items */
  reset(): void;
  /** an item no level holds or is wanted at any more: its geometries are another's (the item made again) */
  forget(item: number): void;
  /** the items a view draws, the level of each by its distance, and their distances */
  tell(items: readonly number[], levels: readonly number[], distances: readonly number[]): void;
  /** every item a finer level holds: its geometry read again where made again, its levels drawn anew */
  refreshAll(): void;
  /**
   * a level's geometries not drawn (`off`: what they are made of does not hold what a view draws, a coarser level in
   * their place), or drawn again as made; whether that is another
   */
  setOff(level: number, off: boolean): boolean;
  /**
   * while paused the coarsest level draws every item whole, the finer ones nothing: set before the levels' geometries
   * are made again (one after another: a finer one made again draws nothing till read, `refreshAll`), unset before
   * they are read (`levels-of-detail.md §1`)
   */
  setPaused(paused: boolean): void;
  /**
   * while held nothing is made or let go (a host's: no work of the levels' in a move it paces itself); what is made
   * draws on, a view's item at the finest level made (`levels-of-detail.md §3`). Released: the view told again
   */
  setHeld(held: boolean): void;
  dispose(): void;
}

/** an item a level holds: when a view last drew it at that level or a finer one, and its geometry once it draws */
type Held = { seen: number; ready: boolean; token: unknown };

/** what a turn makes at most, by the levels' costs (`LevelsOnDemandHost.getCost`), and an item at least: a frame's time */
const TurnCost = 4;
/** the time since a view drew an item at a level before the level may be let go (not what a turn back wants again) */
const LetGoCooldownMs = 1000;

export function createLevelsOnDemand(kind: LevelsOnDemandKind, host: LevelsOnDemandHost): LevelsOnDemand {
  /** by level but the coarsest, the items it holds */
  const held: Map<number, Held>[] = [];
  /**
   * the items a view wants at a level that does not hold them, by level and item: their distances, and when a view
   * last wanted them (`told`: one no view wants any more is not made, `turn`)
   */
  const pending = new Map<number, { level: number; item: number; distance: number; told: number }>();
  const pendingKey = (level: number, item: number) => item * 8 + level;
  let timer: ReturnType<typeof setTimeout> | undefined;
  let running = false;
  /** levels to let go at the next turn, with nothing to make too */
  let letGoWanted = false;
  /** when a view was last told: what it drew then is drawn still (a still view tells once), `letGo` */
  let lastTold = 0;
  let retellTimer: ReturnType<typeof setTimeout> | undefined;
  let disposed = false;
  /** by level, whether its geometries are not drawn (`setOff`) */
  const off: boolean[] = [];
  /** the coarsest level alone drawn (`setPaused`) */
  let paused = false;
  /** nothing made or let go (`setHeld`) */
  let isHeld = false;

  /** the levels whose items' values were written since they were last told (`flushWritten`) */
  const written = new Set<number>();
  function flushWritten() {
    if (written.size === 0) return false;
    for (const j of written) host.written(j);
    written.clear();
    return true;
  }

  /**
   * Which of `item`'s levels is drawn where: the finest level from which every coarser one draws too over its range and
   * before it, the coarser ones over their ranges, a finer one (its geometry not drawing yet, or a level between
   * missing) not
   */
  function refresh(item: number) {
    const c = host.coarsest();
    let first = c;
    for (let j = c - 1; j >= 0 && !paused && !off[j] && held[j].get(item)?.ready; --j) first = j;
    for (let j = 0; j <= c; ++j) {
      if (j < c && !held[j].has(item)) continue;
      const values = host.getValues(j, item);
      if (values && kind.setDrawn(values, j >= first, j === first)) written.add(j);
    }
  }

  /** a level's item read once its geometry draws: its levels drawn anew (`refresh`), what draws them told */
  function probe(level: number, item: number) {
    const entry = held[level].get(item);
    const values = entry && host.getValues(level, item);
    if (!entry || !values) return;
    const token = kind.getToken(values);
    if (entry.ready && entry.token === token) return;
    entry.ready = false;
    entry.token = token;
    const done = () => {
      if (disposed || held[level]?.get(item) !== entry || entry.token !== token) return false;
      entry.ready = true;
      refresh(item);
      return true;
    };
    const ready = kind.whenReady(values);
    if (!ready) {
      done();
      return;
    }
    ready.then(
      () => {
        if (done() && flushWritten()) host.told();
      },
      () => {},
    );
  }

  function refreshAll() {
    const items = new Set<number>();
    for (let j = 0; j < host.coarsest(); ++j) {
      for (const item of held[j].keys()) {
        probe(j, item);
        items.add(item);
      }
    }
    for (const item of items) refresh(item);
    flushWritten();
  }

  function tell(items: readonly number[], itemLevels: readonly number[], distances: readonly number[]) {
    const c = host.coarsest();
    if (c === 0 || disposed) return;
    const time = now();
    lastTold = time;
    for (let i = 0, il = items.length; i < il; ++i) {
      const item = items[i];
      if (item < 0) continue;
      const finest = host.getFinest?.(item) ?? 0;
      // at its level and every coarser one (drawn in its place till it draws, and over the band they fade in)
      for (let j = Math.max(itemLevels[i], finest); j < c; ++j) {
        const entry = held[j].get(item);
        if (entry) {
          entry.seen = time;
          continue;
        }
        if (isHeld) continue;
        const key = pendingKey(j, item);
        const p = pending.get(key);
        // as this view wants it: not by a distance it had on the way here
        if (p) {
          p.distance = distances[i];
          p.told = time;
        } else pending.set(key, { level: j, item, distance: distances[i], told: time });
      }
    }
    // over the memory to keep: the levels no view drew for a while let go; the ones this view does not draw (it
    // moved off them) once that is a while ago, a still view told again then (it tells none by itself)
    let stale = false;
    let unseen = false;
    if (!isHeld && isOverMemory()) {
      for (let j = 0; j < c && !stale; ++j) {
        for (const entry of held[j].values()) {
          if (time - entry.seen > LetGoCooldownMs) stale = true;
          else if (entry.seen < time) unseen = true;
          if (stale) break;
        }
      }
    }
    if (stale) letGoWanted = true;
    else if (unseen) retellLater();
    if (pending.size > 0 || letGoWanted) schedule();
  }

  /** a view told again once the levels it left may be let go: a still view tells none by itself */
  function retellLater() {
    retellTimer ??= setTimeout(() => {
      retellTimer = undefined;
      if (disposed || host.coarsest() === 0) return;
      host.retell();
    }, LetGoCooldownMs + 50);
  }

  function isOverMemory() {
    const memory = host.getMemory() * 1024 * 1024;
    return memory > 0 && heldBytes() > memory;
  }

  function schedule() {
    if (disposed) return;
    timer ??= setTimeout(() => {
      timer = undefined;
      if (running || isHeld || (pending.size === 0 && !letGoWanted) || !host.isLive() || disposed) return;
      running = true;
      host
        .run(turn)
        .catch(() => {})
        .finally(() => {
          running = false;
          if (pending.size > 0) schedule();
        });
    }, 0);
  }

  /** the bytes of the finer levels' items */
  function heldBytes() {
    let bytes = 0;
    for (let j = 0; j < host.coarsest(); ++j) {
      for (const item of held[j].keys()) {
        const values = host.getValues(j, item);
        if (values) bytes += kind.getBytes(values);
      }
    }
    return bytes;
  }

  /** whether a level holds an item the last view told did not draw (what may be let go once that is a while ago) */
  function hasUnseen() {
    for (let j = 0; j < host.coarsest(); ++j) {
      for (const entry of held[j].values()) if (entry.seen < lastTold) return true;
    }
    return false;
  }

  /**
   * Over the memory to keep: the items' finest levels no view drew for a while dropped, the longest ago first, till
   * under it; the levels changed. A while before the view last told, not before now: a still view tells once, and
   * what it drew then it draws still
   */
  function letGo(changed: Set<number>) {
    const memory = host.getMemory() * 1024 * 1024;
    if (memory <= 0) return;
    let bytes = heldBytes();
    if (bytes <= memory) return;
    const time = lastTold;
    const c = host.coarsest();
    const items: { level: number; item: number; seen: number }[] = [];
    for (let j = 0; j < c; ++j) {
      held[j].forEach((entry, item) => {
        if (time - entry.seen > LetGoCooldownMs) items.push({ level: j, item, seen: entry.seen });
      });
    }
    // an item's finer level before its coarser ones: an item a level holds is held by every coarser one
    items.sort((a, b) => a.seen - b.seen || a.level - b.level);
    for (const { level, item } of items) {
      if (bytes <= memory) break;
      if (level > 0 && held[level - 1].has(item)) continue;
      // nor one a finer level is to be made over (it would wait for this one for good)
      if (level > 0 && pending.has(pendingKey(level - 1, item))) continue;
      const values = host.getValues(level, item);
      if (values) bytes -= kind.getBytes(values);
      held[level].delete(item);
      // a coarser one in its place before it goes
      refresh(item);
      changed.add(level);
    }
  }

  /** a turn: levels let go, then the items wanted nearest first made, the host's geometries updated */
  async function turn(runtime: RuntimeContext) {
    if (disposed || isHeld || !host.isLive()) return;
    const c = host.coarsest();
    const changed = new Set<number>();
    letGoWanted = false;
    // what no view wants any more (wanted on the way to this one) is not made, and holds no coarser level (`letGo`)
    for (const [key, p] of pending) if (lastTold - p.told > LetGoCooldownMs) pending.delete(key);
    letGo(changed);
    // what is left over the memory was drawn too lately: looked at again later, where the view left some of it (the
    // view's own is kept, and made, over the memory: what it draws)
    if (isOverMemory() && hasUnseen()) retellLater();
    const items = [...pending.values()].filter((p) => p.level < c && !held[p.level].has(p.item));
    pending.clear();
    const wanted = new Set<number>();
    for (const p of items) wanted.add(pendingKey(p.level, p.item));
    // nearest first, an item's coarser levels before its finer ones (what draws in their place sooner)
    items.sort((a, b) => a.distance - b.distance || b.level - a.level);
    const added: { level: number; item: number }[] = [];
    const time = now();
    let cost = 0;
    let i = 0;
    for (; i < items.length && cost < TurnCost; ++i) {
      const { level, item } = items[i];
      // a level holds what every coarser one does: made after it, where that one is wanted too (else no turn
      // would make it: dropped, asked again by a view that wants it)
      if (level + 1 < c && !held[level + 1].has(item)) {
        if (wanted.has(pendingKey(level + 1, item))) pending.set(pendingKey(level, item), items[i]);
        continue;
      }
      held[level].set(item, { seen: time, ready: false, token: undefined });
      // its coarser levels drawn in its place till it is made: wanted as lately (let go after it, `letGo`)
      for (let j = level + 1; j < c; ++j) held[j].get(item)!.seen = time;
      added.push(items[i]);
      changed.add(level);
      cost += host.getCost(level);
    }
    for (; i < items.length; ++i) pending.set(pendingKey(items[i].level, items[i].item), items[i]);
    if (changed.size === 0) return;
    flushWritten();
    if (!(await host.update(changed, added, runtime)) || disposed) return;
    for (const { level, item } of added) probe(level, item);
    flushWritten();
    host.told();
  }

  return {
    getHeld: (level) => held[level]?.keys() ?? [],
    setCount(count) {
      held.length = count;
      for (let j = 0; j < count; ++j) held[j] ??= new Map();
    },
    reset() {
      off.length = 0;
      for (const h of held) h.clear();
      pending.clear();
    },
    forget(item) {
      for (let j = 0; j < held.length; ++j) {
        held[j].delete(item);
        pending.delete(pendingKey(j, item));
      }
    },
    tell,
    refreshAll,
    setPaused(value) {
      if (paused === value) return;
      paused = value;
      if (!value) return;
      const items = new Set<number>();
      for (const h of held) for (const item of h.keys()) items.add(item);
      for (const item of items) refresh(item);
      if (flushWritten()) host.told();
    },
    setHeld(value) {
      if (isHeld === value) return;
      isHeld = value;
      if (value) {
        // what a view wanted before: asked again by the view told on release
        pending.clear();
        letGoWanted = false;
      } else if (!disposed && host.coarsest() > 0) {
        host.retell();
      }
    },
    setOff(level, value) {
      if (!!off[level] === value || level >= held.length) return false;
      off[level] = value;
      // the items of the level and of the finer ones (not drawn past a level that is not)
      const items = new Set<number>();
      for (let j = 0; j <= level; ++j) for (const item of held[j].keys()) items.add(item);
      for (const item of items) refresh(item);
      flushWritten();
      return true;
    },
    dispose() {
      disposed = true;
      if (timer !== undefined) clearTimeout(timer);
      timer = undefined;
      if (retellTimer !== undefined) clearTimeout(retellTimer);
      retellTimer = undefined;
    },
  };
}
