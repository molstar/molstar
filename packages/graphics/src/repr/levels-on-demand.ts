/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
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
  /** whether the geometry, once ready, has no parts missing (none: it has none): else a coarser one is drawn for it */
  isWhole?(values: LevelValues): boolean;
  /** whether the geometry, once ready, draws nothing (none: each does): a coarser one that does is drawn for it */
  isEmpty?(values: LevelValues): boolean;
  /** about the bytes of the geometry */
  getBytes(values: LevelValues): number;
}

/** Who holds the levels' geometries of `LevelsOnDemand` */
export interface LevelsOnDemandHost {
  /** the coarsest level (every item's), as many finer ones before it; 0: no levels */
  coarsest(): number;
  /** the values of an item's geometry of a level, where it has one */
  getValues(level: number, item: number): LevelValues | undefined;
  /** what `item`'s geometry of a level costs to make, about (a turn makes `LevelsOnDemandTurnCost` at most) */
  getCost(level: number, item: number): number;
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
  /** whether a level of `item` is wanted and not made yet, or made and not read as drawing */
  isMaking(item: number): boolean;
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
  /**
   * settles once what the views told so far want is made and draws (none wanted, no turn to come or running, every
   * level made read as drawing), or given up (held, disposed, not live); none: so already (`levels-of-detail.md §5`)
   */
  whenSettled(): Promise<void> | undefined;
  /**
   * every finer level let go, nothing told so far wanted any more (the coarsest drawn in their place): what the views
   * told from then on make is by them alone (`whenSettled` waits for it; `levels-of-detail.md §5`)
   */
  letGoAll(): void;
  /**
   * every one of `items` made at its finest level and nothing let go, whatever the memory, until released
   * (`whenSettled` waits for it; `levels-of-detail.md §5`)
   */
  holdFinest(items: readonly number[]): () => void;
  /** `items` wanted at their finest level again where held (`holdFinest`): the levels or the items are others */
  holdAgain(items: readonly number[]): void;
  dispose(): void;
}

/**
 * an item a level holds: when a view last drew it at that level or a finer one, its geometry once it is ready, whether
 * that has parts missing or draws nothing, and its bytes once asked (`heldBytes`)
 */
type Held = {
  seen: number;
  ready: boolean;
  partial: boolean;
  empty: boolean;
  token: unknown;
  bytes?: number;
};

/** what a turn makes at most, by the levels' costs (`LevelsOnDemandHost.getCost`), and an item at least: a frame's time */
export const LevelsOnDemandTurnCost = 4;
/**
 * The times levels made on demand wait (ms): `letGoCooldownMs`, the time since a view drew an item at a level before
 * the level may be let go (not what a turn back wants again). Shorter in a test that waits for it (and set back after)
 * `retryMs`, the time before a geometry with parts missing is made again where a view wants it, twice as long after
 * each try
 */
export const LevelsOnDemandTimes = { letGoCooldownMs: 1000, retryMs: 1000 };

export function createLevelsOnDemand(kind: LevelsOnDemandKind, host: LevelsOnDemandHost): LevelsOnDemand {
  /** by level but the coarsest, the items it holds */
  const held: Map<number, Held>[] = [];
  /**
   * the items a view wants at a level that does not hold them, by level and item: their distances, and when a view
   * last wanted them (`told`: one no view wants any more is not made, `turn`)
   */
  const pending = new Map<number, { level: number; item: number; distance: number; told: number }>();
  const pendingKey = (level: number, item: number) => item * 8 + level;
  /**
   * the items made at a level with parts missing, by level and item: how often, and from when on they are made again.
   * No timer: a still view sets off nothing, so one that never fits comes to rest
   */
  const partials = new Map<number, { tries: number; after: number }>();
  /** the ones of them a view wants made again (`turn`: let go, then made) */
  const again = new Set<number>();
  let timer: ReturnType<typeof setTimeout> | undefined;
  let running = false;
  /** levels to let go at the next turn, with nothing to make too */
  let letGoWanted = false;
  /** every one of them (`letGoAll`) */
  let letGoAllWanted = false;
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
  /** how many hold the items at their finest level (`holdFinest`) */
  let finestHolds = 0;
  /** the items' geometries whose drawing is waited for (`probe`) */
  let probing = 0;
  /** `whenSettled`'s waiters */
  let settleWaiters: (() => void)[] = [];

  function isSettled() {
    if (disposed || isHeld || host.coarsest() === 0 || !host.isLive()) return true;
    return !running && timer === undefined && pending.size === 0 && probing === 0 && !letGoAllWanted;
  }
  /** `whenSettled`'s waiters resolved where settled now */
  function checkSettled() {
    if (settleWaiters.length === 0 || !isSettled()) return;
    const w = settleWaiters;
    settleWaiters = [];
    for (const resolve of w) resolve();
  }

  /** the levels whose items' values were written since they were last told (`flushWritten`) */
  const written = new Set<number>();
  function flushWritten() {
    if (written.size === 0) return false;
    for (const j of written) host.written(j);
    written.clear();
    return true;
  }

  /**
   * Whether `item`'s geometry of a level that holds it is one a coarser one is drawn for, over its range and before it:
   * with parts missing, or without any where a coarser one has some. No finer one is drawn over it, nor made
   */
  function isPassedOver(level: number, item: number) {
    const entry = held[level].get(item);
    if (!entry?.ready) return false;
    if (entry.partial) return true;
    if (!entry.empty) return false;
    const c = host.coarsest();
    for (let j = level + 1; j < c; ++j) if (!held[j].get(item)?.empty) return true;
    const values = host.getValues(c, item);
    return !!values && !kind.isEmpty?.(values);
  }

  /**
   * Which of `item`'s levels is drawn where: the finest level from which every coarser one draws too over its range and
   * before it, the coarser ones over their ranges, a finer one (its geometry not drawing yet, or a level between
   * missing) not
   */
  function refresh(item: number) {
    const c = host.coarsest();
    let first = c;
    for (let j = c - 1; j >= 0 && !paused && !off[j]; --j) {
      if (!held[j].get(item)?.ready || isPassedOver(j, item)) break;
      first = j;
    }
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
    entry.partial = false;
    entry.empty = false;
    entry.token = token;
    entry.bytes = undefined;
    bytesOfHeld = -1;
    const done = () => {
      if (disposed || held[level]?.get(item) !== entry || entry.token !== token) return false;
      entry.ready = true;
      entry.partial = !(kind.isWhole?.(values) ?? true);
      entry.empty = !entry.partial && !!kind.isEmpty?.(values);
      const key = pendingKey(level, item);
      if (entry.partial) {
        const tries = (partials.get(key)?.tries ?? 0) + 1;
        partials.set(key, { tries, after: now() + LevelsOnDemandTimes.retryMs * 2 ** (tries - 1) });
      } else partials.delete(key);
      // its count read back: its bytes by it now
      entry.bytes = undefined;
      bytesOfHeld = -1;
      refresh(item);
      return true;
    };
    const ready = kind.whenReady(values);
    if (!ready) {
      done();
      return;
    }
    probing += 1;
    ready.then(
      () => {
        probing -= 1;
        if (done() && flushWritten()) host.told();
        checkSettled();
      },
      () => {
        probing -= 1;
        checkSettled();
      },
    );
  }

  function refreshAll() {
    bytesOfHeld = -1;
    for (const h of held) for (const entry of h.values()) entry.bytes = undefined;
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
      for (let j = c - 1; j >= Math.max(itemLevels[i], finest); --j) {
        const entry = held[j].get(item);
        if (entry) entry.seen = time;
        const key = pendingKey(j, item);
        // with parts missing, a while ago: made again, the finer ones after it; till then none of them
        const partial = !entry || entry.partial ? partials.get(key) : undefined;
        const isDue = !!partial && !isHeld && time >= partial.after;
        if (isDue && entry) again.add(key);
        if (!isDue && (partial || isPassedOver(j, item))) break;
        if ((entry && !isDue) || isHeld) continue;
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
          if (time - entry.seen > LevelsOnDemandTimes.letGoCooldownMs) stale = true;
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
    }, LevelsOnDemandTimes.letGoCooldownMs + 50);
  }

  function isOverMemory() {
    if (finestHolds > 0) return false;
    const memory = host.getMemory() * 1024 * 1024;
    return memory > 0 && heldBytes() > memory;
  }

  function schedule() {
    if (disposed) return;
    timer ??= setTimeout(() => {
      timer = undefined;
      if (running || isHeld || (pending.size === 0 && !letGoWanted) || !host.isLive() || disposed) {
        checkSettled();
        return;
      }
      running = true;
      host
        .run(turn)
        .catch(() => {})
        .finally(() => {
          running = false;
          if (pending.size > 0 || letGoAllWanted) schedule();
          checkSettled();
        });
    }, 0);
  }

  /** `heldBytes` as last summed, -1 where what is held or its geometry is another since */
  let bytesOfHeld = -1;
  /**
   * the bytes of the finer levels' items: summed where they changed, asked at each told view (thousands of items, so
   * an item's own kept till its geometry is another)
   */
  function heldBytes() {
    if (bytesOfHeld >= 0) return bytesOfHeld;
    let bytes = 0;
    for (let j = 0; j < host.coarsest(); ++j) {
      for (const [item, entry] of held[j]) {
        if (entry.bytes === undefined) {
          const values = host.getValues(j, item);
          if (values) entry.bytes = kind.getBytes(values);
        }
        bytes += entry.bytes ?? 0;
      }
    }
    bytesOfHeld = bytes;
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
    if (memory <= 0 || finestHolds > 0) return;
    let bytes = heldBytes();
    if (bytes <= memory) return;
    const time = lastTold;
    const c = host.coarsest();
    const items: { level: number; item: number; seen: number }[] = [];
    for (let j = 0; j < c; ++j) {
      held[j].forEach((entry, item) => {
        if (time - entry.seen > LevelsOnDemandTimes.letGoCooldownMs) items.push({ level: j, item, seen: entry.seen });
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
      bytesOfHeld = -1;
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
    if (letGoAllWanted) {
      letGoAllWanted = false;
      const items = new Set<number>();
      for (let j = 0; j < c; ++j) {
        if (held[j].size === 0) continue;
        for (const item of held[j].keys()) items.add(item);
        held[j].clear();
        changed.add(j);
      }
      bytesOfHeld = -1;
      for (const item of items) refresh(item);
    }
    // what no view wants any more (wanted on the way to this one) is not made, and holds no coarser level (`letGo`)
    if (finestHolds === 0)
      for (const [key, p] of pending) if (lastTold - p.told > LevelsOnDemandTimes.letGoCooldownMs) pending.delete(key);
    letGo(changed);
    // what is left over the memory was drawn too lately: looked at again later, where the view left some of it (the
    // view's own is kept, and made, over the memory: what it draws)
    if (isOverMemory() && hasUnseen()) retellLater();
    // those to be made again let go first, with the finer ones (not drawn over them): made by the next turn
    const gone = new Set<number>();
    for (const key of again) {
      const level = key % 8;
      const item = (key - level) / 8;
      if (level >= c || !held[level].get(item)?.partial) continue;
      for (let j = level; j >= 0; --j) if (held[j].delete(item)) changed.add(j);
      gone.add(key);
      bytesOfHeld = -1;
    }
    again.clear();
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
    for (; i < items.length && cost < LevelsOnDemandTurnCost; ++i) {
      const { level, item } = items[i];
      if (gone.has(pendingKey(level, item))) {
        pending.set(pendingKey(level, item), items[i]);
        continue;
      }
      // a level holds what every coarser one does: made after it, where that one is wanted too (else no turn
      // would make it: dropped, asked again by a view that wants it)
      if (level + 1 < c && !held[level + 1].has(item)) {
        if (wanted.has(pendingKey(level + 1, item))) pending.set(pendingKey(level, item), items[i]);
        continue;
      }
      // wanted before a coarser one was found with parts missing, or without any
      let passedOver = false;
      for (let j = level + 1; j < c; ++j) passedOver ||= isPassedOver(j, item);
      if (passedOver) {
        // none to wait for any more (`isMaking`)
        refresh(item);
        continue;
      }
      held[level].set(item, { seen: time, ready: false, partial: false, empty: false, token: undefined });
      // its coarser levels drawn in its place till it is made: wanted as lately (let go after it, `letGo`)
      for (let j = level + 1; j < c; ++j) held[j].get(item)!.seen = time;
      added.push(items[i]);
      changed.add(level);
      cost += host.getCost(level, item);
    }
    for (; i < items.length; ++i) pending.set(pendingKey(items[i].level, items[i].item), items[i]);
    if (changed.size === 0) {
      if (flushWritten()) host.told();
      return;
    }
    flushWritten();
    let updated: boolean;
    try {
      updated = await host.update(changed, added, runtime);
      bytesOfHeld = -1;
    } catch {
      // a make that failed: the items added let go, asked again by a view that wants them (held, they never were);
      // what the host made of them is dropped by its next update of their levels
      if (disposed) return;
      for (const { level, item } of added) held[level]?.delete(item);
      bytesOfHeld = -1;
      for (const { item } of added) refresh(item);
      if (flushWritten()) host.told();
      return;
    }
    if (!updated || disposed) return;
    for (const { level, item } of added) probe(level, item);
    flushWritten();
    host.told();
  }

  return {
    getHeld: (level) => held[level]?.keys() ?? [],
    setCount(count) {
      bytesOfHeld = -1;
      held.length = count;
      for (let j = 0; j < count; ++j) held[j] ??= new Map();
    },
    reset() {
      off.length = 0;
      letGoAllWanted = false;
      for (const h of held) h.clear();
      bytesOfHeld = -1;
      pending.clear();
      partials.clear();
      again.clear();
      // held at the finest: wanted again once the levels are made (`holdAgain`), waited for till then
      if (finestHolds === 0) checkSettled();
    },
    forget(item) {
      bytesOfHeld = -1;
      for (let j = 0; j < held.length; ++j) {
        held[j].delete(item);
        pending.delete(pendingKey(j, item));
        partials.delete(pendingKey(j, item));
      }
    },
    isMaking(item) {
      for (let j = 0; j < held.length; ++j) {
        const entry = held[j].get(item);
        if (entry ? !entry.ready : pending.has(pendingKey(j, item))) return true;
      }
      return false;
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
        again.clear();
        letGoWanted = false;
        letGoAllWanted = false;
        checkSettled();
      } else if (!disposed && host.coarsest() > 0) {
        host.retell();
      }
    },
    letGoAll() {
      if (disposed || isHeld || host.coarsest() === 0) return;
      pending.clear();
      partials.clear();
      again.clear();
      letGoWanted = true;
      letGoAllWanted = true;
      schedule();
    },
    holdFinest(items) {
      finestHolds += 1;
      const zeros = items.map(() => 0);
      tell(items, zeros, zeros);
      let released = false;
      return () => {
        if (released) return;
        released = true;
        finestHolds -= 1;
        // over the memory: let go as a view not drawing them is told
        if (finestHolds === 0 && !disposed && host.coarsest() > 0) retellLater();
      };
    },
    holdAgain(items) {
      if (finestHolds === 0) return;
      const zeros = items.map(() => 0);
      tell(items, zeros, zeros);
      checkSettled();
    },
    whenSettled() {
      if (isSettled()) return undefined;
      return new Promise<void>((resolve) => settleWaiters.push(resolve));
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
      checkSettled();
    },
  };
}
