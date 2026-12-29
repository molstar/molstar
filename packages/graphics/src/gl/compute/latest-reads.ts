/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { now } from '@molstar/core/util/now';
import type { ComputeContext, StorageBuffer } from '../compute.js';
import type { PendingWork } from '../pending-work.js';

/** Bytes a cull writes and its owner reads back */
export interface ReadRange {
  readonly buffer: StorageBuffer;
  readonly byteOffset: number;
  readonly byteLength: number;
}

/** Takes what was read of an offer's ranges, in their order */
export type TakeReads = (data: readonly ArrayBuffer[]) => void;

export interface LatestReadsOptions {
  /** of the pending work and of the buffer results are copied to */
  readonly label: string;
  /** every offer read, however many at once (an image's culls: a tile's not in place of the one before) */
  readonly isEvery?: boolean;
  /** the least time between the begins of two reads (ms); none: a read once the one before landed */
  getWaitMs?(): number;
}

/**
 * What the culls of one kind of view wrote, read back: the last one's always, those before it as they can be, one read
 * under way at a time. A read is quiet pending work (`PendingWork.track`): no frame is asked for as it lands, what takes
 * it asks for one where a frame would differ. Why: every frame's culls are read, so a frame for each read draws a still
 * view without end; and the last always, so what a view at rest lacks is found, whatever changed before it
 */
export interface LatestReads {
  /**
   * What the cull being recorded writes into `ranges`, in place of an earlier offer not read yet: given to `take` once
   * read, from after the running step (a frame's phases and batch recorded by then) or once the wait is over
   * (`isUrgent`: without it, the next too where it takes this one's place unread; nor once waited for,
   * `PendingWork.whenReady`), where it is until then. Forgotten where a buffer is destroyed before
   */
  offer(ranges: readonly ReadRange[], take: TakeReads, isUrgent?: boolean): void;
  /** Before the buffers of an offer are written by what is no later result of it: copied, read from the copy */
  keep(): void;
  /** An offer not read yet forgotten: before its buffers are written by a later result of it, or by what is none */
  drop(): void;
  destroy(): void;
}

interface Offer {
  ranges: readonly ReadRange[];
  readonly take: TakeReads;
  isUrgent: boolean;
  isKept: boolean;
  /** settles the pending work it is tracked as, from the offer on: also while it waits for its time (`whenReady`) */
  readonly settle: (error?: unknown) => void;
}

export function createLatestReads(
  compute: ComputeContext,
  pending: PendingWork,
  { label, isEvery = false, getWaitMs }: LatestReadsOptions,
): LatestReads {
  let next: Offer | undefined;
  /** the reads under way */
  let count = 0;
  let begunAt = Number.NEGATIVE_INFINITY;
  /** an urgent offer made and none read since */
  let isUrgentLeft = false;
  let isScheduled = false;
  let timer: ReturnType<typeof setTimeout> | undefined;
  /** where an offer is copied to (`keep`), as large as the largest so far */
  let kept: StorageBuffer | undefined;
  let isDestroyed = false;

  const getWait = (offer: Offer) =>
    isEvery || offer.isUrgent || !getWaitMs ? 0 : Math.max(0, getWaitMs() - (now() - begunAt));

  const track = () => {
    let settle!: Offer['settle'];
    const work = new Promise<void>((resolve, reject) => {
      settle = (error) => (error === undefined ? resolve() : reject(error));
    });
    void pending.track(work, label, { quiet: true, hurry });
    return settle;
  };

  /** the offer waited for: read as soon as can be */
  function hurry() {
    if (!next) return;
    next.isUrgent = true;
    // (else after the step it is offered in)
    if (!isScheduled) run();
  }

  const drop = () => {
    next?.settle();
    next = undefined;
  };

  const isLost = (offer: Offer) => offer.ranges.some((r) => r.buffer.isDestroyed);

  const begin = (offer: Offer) => {
    next = undefined;
    count += 1;
    begunAt = now();
    isUrgentLeft = false;
    const land = (error?: unknown) => {
      count -= 1;
      offer.settle(error);
      run();
    };
    Promise.all(offer.ranges.map((r) => r.buffer.readAsync(r.byteOffset, r.byteLength, true))).then(
      (data) => {
        try {
          if (!isDestroyed) offer.take(data);
        } catch (e) {
          land(e);
          return;
        }
        land();
      },
      // reported by the read itself, or of a lost device: nothing to take
      () => land(),
    );
  };

  /** the offer read, where one can be now */
  function run() {
    if (!next || isDestroyed) return;
    if (isLost(next)) {
      drop();
      return;
    }
    const wait = getWait(next);
    if (wait <= 0 && (isEvery || count === 0)) {
      begin(next);
      return;
    }
    // once the one under way landed, or once its time has come
    if (count > 0 || timer !== undefined) return;
    timer = setTimeout(() => {
      timer = undefined;
      run();
    }, wait);
    // not keeping Node (headless rendering, tests) alive: its timers are objects, browsers' numbers
    if (typeof timer === 'object') (timer as { unref?: () => void }).unref?.();
  }

  return {
    offer(ranges, take, isUrgent = false) {
      if (isDestroyed) return;
      drop();
      isUrgentLeft ||= isUrgent;
      next = { ranges, take, isUrgent: isUrgentLeft, isKept: false, settle: track() };
      if (isScheduled) return;
      isScheduled = true;
      queueMicrotask(() => {
        isScheduled = false;
        run();
      });
    },
    keep() {
      if (!next || next.isKept) return;
      if (isLost(next)) {
        drop();
        return;
      }
      if (isEvery) {
        begin(next);
        return;
      }
      let size = 0;
      for (const { byteLength } of next.ranges) size += byteLength;
      if (!kept || kept.byteLength < size) {
        kept?.destroy();
        kept = compute.createBuffer(size, label);
      }
      const buffer = kept;
      let at = 0;
      next.ranges = next.ranges.map((r) => {
        const byteOffset = at;
        at += r.byteLength;
        r.buffer.copyTo(buffer, r.byteOffset, byteOffset, r.byteLength);
        return { buffer, byteOffset, byteLength: r.byteLength };
      });
      next.isKept = true;
    },
    drop,
    destroy() {
      isDestroyed = true;
      drop();
      clearTimeout(timer);
      timer = undefined;
      kept?.destroy();
      kept = undefined;
    },
  };
}

/**
 * The kinds of views an object is culled for: a frame's; another of a frame (`Renderable.prepareCullView`: illumination's
 * thickness, a ray's pick, a shadow map); an image's (`LodView.still`), a view primed (`Renderer.primeView`) as one: what
 * waits for it draws no frames meanwhile, so every one read. Culls of one kind replace each other, as one frame does the
 * last; those of two may take turns in every frame, into the same buffers
 */
export type CullKind = 'frame' | 'view' | 'image';

export function getCullKind(lod: { readonly still: boolean }, isFrame: boolean): CullKind {
  if (lod.still) return 'image';
  return isFrame ? 'frame' : 'view';
}

/** What an object's culls wrote read back, by kind of view: none of two kinds taking turns left unread for the other's */
export interface CullReads {
  /** Before a cull of a view of `kind` writes, or replaces, what the culls before it offered */
  turn(kind: CullKind): void;
  /** `LatestReads.offer`, of a cull of a view of `kind` */
  offer(kind: CullKind, ranges: readonly ReadRange[], take: TakeReads, isUrgent?: boolean): void;
  /** Before the last cull's own next step writes what it offered (`LatestReads.keep`) */
  keep(): void;
  destroy(): void;
}

export function createCullReads(
  compute: ComputeContext,
  pending: PendingWork,
  options: Omit<LatestReadsOptions, 'isEvery'>,
): CullReads {
  const readers = new Map<CullKind, LatestReads>();
  return {
    turn(kind) {
      for (const [of, reader] of readers) {
        if (of === kind && kind !== 'image') reader.drop();
        else reader.keep();
      }
    },
    offer(kind, ranges, take, isUrgent) {
      let reader = readers.get(kind);
      if (!reader) {
        const isEvery = kind === 'image';
        readers.set(kind, (reader = createLatestReads(compute, pending, { ...options, isEvery })));
      }
      reader.offer(ranges, take, isUrgent);
    },
    keep() {
      for (const reader of readers.values()) reader.keep();
    },
    destroy() {
      for (const reader of readers.values()) reader.destroy();
      readers.clear();
    },
  };
}
