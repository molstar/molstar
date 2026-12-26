/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `plugin.models.highlight` (plugin › Interaction › Channels): lit targets by channel (`hover` from the hover model,
// `menu`, `link`, `preview`, `search`, `measurement`, a host's own; atoms, or a part of a volume, a shape or a list) and marks by owner, two tones. In 3D one highlight, the
// channel of the highest priority drawing it, and the marks under it in their two tones (marker bits of their own),
// written once a microtask (the hover feature's writer); the marks light the sequence band too (its link's channels)
// and the PAE plot draws its own box. A channel is written only when its target changes; one whose structure left the
// scene is cleared.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { NodePart, Target } from '../selection/types.js';
import type { HoverModel } from './hover.js';

/** 'hover', 'menu', 'link', 'preview', 'search', 'measurement', or a host's own. */
export type HighlightChannel = 'hover' | 'menu' | 'link' | 'preview' | 'search' | 'measurement' | (string & {});

export interface HighlightMark {
  readonly target: Target;
  readonly tone: 'primary' | 'secondary';
  /** Dim what is outside the mark (a plot's box). */
  readonly dim: boolean;
  /** What the owner calls it ("Aligned range"): the band's legend names the tone by it. */
  readonly name?: string;
}

/** `plugin.models.highlight`. */
export interface StructHighlightModel {
  /** The channels' targets; `hover` is the hover model's current target, made when read. */
  readonly channels: ReadonlyState<ReadonlyMap<HighlightChannel, Target>>;
  /** The channels lighting a part of a volume, a shape or a list, not atoms; `channels` tells their changes. */
  readonly parts: ReadonlyMap<HighlightChannel, NodePart>;
  /** The marks per owner. */
  readonly marks: ReadonlyState<ReadonlyMap<string, readonly HighlightMark[]>>;
}

/** The channels as a map: the commanded ones and `hover`, read live from the hover model. */
class ChannelMap implements ReadonlyMap<HighlightChannel, Target> {
  constructor(
    readonly own: Map<HighlightChannel, Target>,
    private readonly hover: HoverModel,
  ) {}

  #hover(): Target | undefined {
    return this.hover.current.value?.target;
  }

  get(key: HighlightChannel): Target | undefined {
    return key === 'hover' ? this.#hover() : this.own.get(key);
  }

  has(key: HighlightChannel): boolean {
    return this.get(key) !== undefined;
  }

  get size(): number {
    return this.own.size + (this.hover.current.value ? 1 : 0);
  }

  *entries(): MapIterator<[HighlightChannel, Target]> {
    const h = this.#hover();
    if (h) yield ['hover', h];
    yield* this.own.entries();
  }

  *keys(): MapIterator<HighlightChannel> {
    for (const [k] of this.entries()) yield k;
  }

  *values(): MapIterator<Target> {
    for (const [, v] of this.entries()) yield v;
  }

  [Symbol.iterator](): MapIterator<[HighlightChannel, Target]> {
    return this.entries();
  }

  forEach(fn: (value: Target, key: HighlightChannel, map: ReadonlyMap<HighlightChannel, Target>) => void): void {
    for (const [k, v] of this.entries()) fn(v, k, this);
  }
}

const Always = () => false;
const same = (a: Target, b: Target) => a === b || JSON.stringify(a) === JSON.stringify(b);
/** A target naming a ref that is no longer there. */
const dangling = (t: Target, has: (ref: string) => boolean) =>
  Array.isArray(t.structures) && (t.structures as readonly string[]).some((r) => !has(r));

export class HighlightModel implements StructHighlightModel {
  readonly #map: ChannelMap;
  readonly #channels: State<ReadonlyMap<HighlightChannel, Target>>;
  readonly #marks = new State<ReadonlyMap<string, readonly HighlightMark[]>>(new Map());
  readonly channels: ReadonlyState<ReadonlyMap<HighlightChannel, Target>>;
  readonly marks: ReadonlyState<ReadonlyMap<string, readonly HighlightMark[]>>;
  readonly #parts = new Map<HighlightChannel, NodePart>();
  readonly parts: ReadonlyMap<HighlightChannel, NodePart> = this.#parts;
  /** Raised by every change of a commanded channel or a mark. */
  version = 0;
  /** The hover feature's 3D writer (internal: the allocation case flushes it a move). */
  writer: { flush(): void } | undefined = undefined;

  constructor(readonly hover: HoverModel) {
    this.#map = new ChannelMap(new Map(), hover);
    // one map, changed in place: told on every write (the hover's from the hover model, without a new map)
    this.#channels = new State<ReadonlyMap<HighlightChannel, Target>>(this.#map, Always);
    this.channels = this.#channels.asReadonly;
    this.marks = this.#marks.asReadonly;
  }

  /** The hover changed: the `hover` channel is told (the same map). */
  hoverChanged(): void {
    this.#channels.set(this.#map);
  }

  /** The commanded channels (not `hover`). */
  get own(): ReadonlyMap<HighlightChannel, Target> {
    return this.#map.own;
  }

  /** A channel on a part of a node that is no structure, in place of its atoms. */
  setPart(channel: HighlightChannel, part: NodePart): boolean {
    const now = this.#parts.get(channel);
    if (now && JSON.stringify(now) === JSON.stringify(part)) return false;
    this.#map.own.delete(channel);
    this.#parts.set(channel, part);
    this.version++;
    this.#channels.set(this.#map);
    return true;
  }

  set(channel: HighlightChannel, target: Target): boolean {
    const now = this.#map.own.get(channel);
    if (now && same(now, target)) return false;
    this.#parts.delete(channel);
    this.#map.own.set(channel, target);
    this.version++;
    this.#channels.set(this.#map);
    return true;
  }

  /** One channel, or every commanded channel. */
  clear(channel?: HighlightChannel): boolean {
    const { own } = this.#map;
    if (channel === undefined) {
      if (own.size + this.#parts.size === 0) return false;
      own.clear();
      this.#parts.clear();
    } else {
      const atoms = own.delete(channel);
      if (!this.#parts.delete(channel) && !atoms) return false;
    }
    this.version++;
    this.#channels.set(this.#map);
    return true;
  }

  /**
   * The structures changed: channels and marks naming one no longer there, or exact atoms of which none is, are cleared;
   * the others' exact atoms are on theirs now (`move`).
   */
  sync(has: (ref: string) => boolean, move: (target: Target) => Target | undefined): void {
    let changed = false;
    for (const [channel, t] of [...this.#map.own]) {
      const now = dangling(t, has) ? undefined : move(t);
      if (now === t) continue;
      if (now) this.#map.own.set(channel, now);
      else this.#map.own.delete(channel);
      changed = true;
    }
    for (const [channel, p] of [...this.#parts]) if (!has(p.node)) changed = this.#parts.delete(channel) || changed;
    if (changed) {
      this.version++;
      this.#channels.set(this.#map);
    }
    let marks: Map<string, readonly HighlightMark[]> | undefined;
    for (const [owner, list] of this.#marks.value) {
      const kept = list.flatMap((m) => {
        const target = dangling(m.target, has) ? undefined : move(m.target);
        return target === m.target ? [m] : target ? [{ ...m, target }] : [];
      });
      if (kept.length === list.length && kept.every((m, i) => m === list[i])) continue;
      marks ??= new Map(this.#marks.value);
      if (kept.length) marks.set(owner, kept);
      else marks.delete(owner);
    }
    if (marks) {
      this.version++;
      this.#marks.set(marks);
    }
  }

  mark(owner: string, target: Target, tone: 'primary' | 'secondary' = 'primary', dim = false, label?: string): boolean {
    // an empty name is none
    const name = label || undefined;
    const list = this.#marks.value.get(owner) ?? [];
    if (list.some((m) => m.tone === tone && m.dim === dim && m.name === name && same(m.target, target))) return false;
    // one mark per tone: a new one of a tone replaces the old (a box dragged again)
    const next = [...list.filter((m) => m.tone !== tone), { target, tone, dim, ...(name ? { name } : {}) }];
    const map = new Map(this.#marks.value);
    map.set(owner, next);
    this.version++;
    this.#marks.set(map);
    return true;
  }

  /** An owner's marks, or its one mark of `target`. */
  unmark(owner: string, target?: Target): boolean {
    const list = this.#marks.value.get(owner);
    if (!list) return false;
    const next = target ? list.filter((m) => !same(m.target, target)) : [];
    if (next.length === list.length) return false;
    const map = new Map(this.#marks.value);
    if (next.length) map.set(owner, next);
    else map.delete(owner);
    this.version++;
    this.#marks.set(map);
    return true;
  }
}
