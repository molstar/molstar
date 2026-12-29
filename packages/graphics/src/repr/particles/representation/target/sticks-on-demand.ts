/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { type RuntimeContext, Scheduler } from '@molstar/core/task';
import { now } from '@molstar/core/util/now';
import { LevelsOnDemandTimes } from '../../../levels-on-demand.js';

/**
 * The times of sticks made on demand (ms): `commit`, how long a turn makes them before what is made is drawn and updates
 * waiting go first; `turn`, how long one works before the event loop goes on (frames are drawn between); `settle`, how
 * long after a view told what is kept is looked at (every object of every view told by then)
 */
export const SticksTimes = { commit: 250, turn: 15, settle: 250 };

export interface SticksOnDemandHost<T> {
  /** whether `target` is there to make the sticks of */
  canMake(target: number): boolean;
  /** the sticks of `target`, none without bonds */
  make(target: number, runtime: RuntimeContext): Promise<T | undefined>;
  /** the targets whose sticks were made or let go: drawn or not from now on, their balls grown or not */
  commit(targets: ReadonlySet<number>): void;
  /** the sticks of `target` let go, before the `commit` of it */
  release?(target: number, sticks: T | undefined): void;
  getBytes(sticks: T): number;
  /** the bytes of the sticks kept (0: all) */
  getMemory(): number;
  /** the views told again */
  retell(): void;
  /** `turn` run once the owner's updates before it are done, one at a time */
  run(turn: (runtime: RuntimeContext) => Promise<void>): Promise<void>;
  isLive(): boolean;
}

/**
 * The sticks of ball & stick targets, made as views tell they draw a target's balls at their finest level (`tell`);
 * over the memory the ones no view drew for a while let go, the longest ago first. Off a page store and on it alike
 * (`createTargetSticksStage`, `createStoreSticks`)
 */
export function createSticksOnDemand<T>(host: SticksOnDemandHost<T>) {
  /** the targets asked of, those without bonds with none */
  const made = new Map<number, T | undefined>();
  const seen = new Map<number, number>();
  const pending = new Set<number>();
  const dropping = new Set<number>();
  let toldAt = 0;
  let levelsHeld = false;
  let finestHeld = 0;
  let making: Promise<void> | undefined;
  let checkTimer: ReturnType<typeof setTimeout> | undefined;
  let retellTimer: ReturnType<typeof setTimeout> | undefined;
  /** a still view told again before anything is let go: what it does not draw is a while ago then; once, not on and on */
  let asked: 'no' | 'waiting' | 'yes' = 'no';

  const hasWork = () => host.isLive() && (dropping.size > 0 || (pending.size > 0 && !levelsHeld));

  function start() {
    if (making || !hasWork()) return;
    making = work()
      .catch((e) => {
        console.error(e);
        pending.clear();
      })
      .finally(() => {
        making = undefined;
        start();
      });
  }
  async function work() {
    while (hasWork()) await host.run(turn);
  }

  /** the sticks of the targets pending for a while, those dropped let go: the owner's updates between two turns */
  async function turn(runtime: RuntimeContext) {
    const changed = new Set<number>();
    for (const id of dropping) {
      if (!made.has(id)) continue;
      host.release?.(id, made.get(id));
      made.delete(id);
      seen.delete(id);
      changed.add(id);
    }
    dropping.clear();
    const since = now();
    for (const id of [...pending]) {
      if (levelsHeld || !host.isLive()) break;
      pending.delete(id);
      // gone meanwhile: asked again where a view draws it again
      if (made.has(id) || !host.canMake(id)) continue;
      let sticks: T | undefined;
      try {
        sticks = await host.make(id, runtime);
      } catch (e) {
        // as without bonds, not tried again each frame
        console.error(e);
      }
      if (!host.isLive()) return;
      made.set(id, sticks);
      changed.add(id);
      if (now() - since > SticksTimes.commit) break;
      await yieldIfDue();
    }
    if (changed.size > 0 && host.isLive()) host.commit(changed);
    await Scheduler.immediatePromise();
  }

  let yielded = 0;
  async function yieldIfDue() {
    if (now() - yielded < SticksTimes.turn) return;
    await Scheduler.immediatePromise();
    yielded = now();
  }

  function getExcess() {
    const memory = host.getMemory();
    if (memory <= 0) return 0;
    let bytes = -memory;
    for (const sticks of made.values()) if (sticks) bytes += host.getBytes(sticks);
    return bytes;
  }

  function check() {
    checkTimer = undefined;
    if (!host.isLive() || levelsHeld || finestHeld > 0) return;
    let excess = getExcess();
    if (excess <= 0) {
      asked = 'no';
      return;
    }
    const old = [...made.keys()]
      .filter((id) => made.get(id) && toldAt - (seen.get(id) ?? 0) > LevelsOnDemandTimes.letGoCooldownMs)
      .sort((a, b) => (seen.get(a) ?? 0) - (seen.get(b) ?? 0));
    for (const id of old) {
      if (excess <= 0) break;
      excess -= host.getBytes(made.get(id)!);
      dropping.add(id);
    }
    if (dropping.size > 0) {
      asked = 'no';
      start();
    } else if (asked === 'yes') {
      // every one drawn
      asked = 'no';
    } else if (asked === 'no') {
      asked = 'waiting';
      retellTimer = setTimeout(() => {
        asked = 'yes';
        if (host.isLive()) host.retell();
      }, LevelsOnDemandTimes.letGoCooldownMs + 50);
    }
  }

  function clearTimers() {
    if (checkTimer !== undefined) clearTimeout(checkTimer);
    if (retellTimer !== undefined) clearTimeout(retellTimer);
    checkTimer = retellTimer = undefined;
    asked = 'no';
  }

  return {
    /** whether `target`'s sticks were made (`get`: none of no bonds) */
    has: (target: number) => made.has(target),
    get: (target: number) => made.get(target),
    /** the targets whose sticks were made, those of no bonds too */
    getMade: () => [...made.keys()],
    /** `target`'s sticks made by an update of the owner */
    set(target: number, sticks: T | undefined) {
      made.set(target, sticks);
      pending.delete(target);
      if (!seen.has(target)) seen.set(target, toldAt);
    },
    /** the targets a view drew copies of at their finest level */
    tell(targets: readonly number[]) {
      toldAt = now();
      for (const id of targets) {
        seen.set(id, toldAt);
        dropping.delete(id);
        if (!made.has(id)) pending.add(id);
      }
      start();
      if (made.size > 0 && host.getMemory() > 0) checkTimer ??= setTimeout(check, SticksTimes.settle);
    },
    delete(target: number) {
      made.delete(target);
      seen.delete(target);
      pending.delete(target);
      dropping.delete(target);
    },
    clear() {
      made.clear();
      seen.clear();
      pending.clear();
      dropping.clear();
    },
    /** nothing made nor let go while held */
    setHeld(value: boolean) {
      if (levelsHeld === value) return;
      levelsHeld = value;
      if (!value) host.retell();
    },
    /** the sticks of `targets` made, in a view or not, and all kept until released (`MergedWants.holdFinest`) */
    holdFinest(targets: Iterable<number>) {
      finestHeld += 1;
      dropping.clear();
      for (const id of targets) if (!made.has(id)) pending.add(id);
      start();
      let released = false;
      return () => {
        if (released) return;
        released = true;
        finestHeld -= 1;
        if (finestHeld === 0 && host.isLive()) host.retell();
      };
    },
    /** settles once what the views told want is made, or given up */
    whenMade: () => making,
    letGoAll() {
      if (finestHeld > 0) return;
      pending.clear();
      for (const id of made.keys()) dropping.add(id);
      start();
    },
    clearTimers,
  };
}
