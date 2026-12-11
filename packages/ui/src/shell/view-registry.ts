/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { batch, derive, isState, listen, type ReadonlyState, State } from '@molstar/core/reactive';
import type { MaybeReactive } from '../dom/index.js';
import { findView, isBand, layoutIndex, moveView, setGroupState, type ShellLayout, type ViewRef } from './layout.js';
import { type RailItem, type ShellSection, type ShellViewDef, viewIdOf } from './shell-types.js';

/**
 * A value that may be a state, as a state the model follows (a plain value, or none: a state that never changes). A
 * stream that is no state is not followed by the headless model: its value is the fallback.
 */
export function stateOf<T>(value: MaybeReactive<T> | undefined, fallback: T): ReadonlyState<T> {
  if (isState(value)) return value as ReadonlyState<T>;
  if (value && typeof value === 'object' && 'asReadonly' in value && isState(value.asReadonly)) return value.asReadonly;
  return new State<T>(
    value === undefined || (typeof value === 'object' && value !== null && 'subscribe' in value)
      ? fallback
      : (value as T),
  );
}

/** A view's place among its group's views now (`order`, a number or a state; none: after the others). */
export function orderOf(def: ShellViewDef | undefined): number {
  const o = def?.order;
  if (typeof o === 'number') return o;
  return o === undefined ? Number.POSITIVE_INFINITY : stateOf(o, Number.POSITIVE_INFINITY).value;
}

/**
 * `l` with view `id`'s tabs where their `order` puts them among their groups' views (shell §2, Contributions by state):
 * a tab moved in its group and nothing else (its group's active view, its fold and its size kept); a band (a group of
 * one) never moves.
 */
export function reordered(l: ShellLayout, id: string, view: (ref: ViewRef) => ShellViewDef | undefined): ShellLayout {
  let next = l;
  for (const ref of layoutIndex(l).views.keys()) {
    if (viewIdOf(ref) !== id) continue;
    const g = findView(next, ref)?.group;
    if (!g || isBand(g)) continue;
    const order = orderOf(view(ref));
    const others = g.views.filter((v) => v !== ref);
    const at = others.findIndex((v) => orderOf(view(v)) > order);
    const index = at < 0 ? others.length : at;
    if (g.views.indexOf(ref) === index) continue;
    next = setGroupState(moveView(next, ref, { kind: 'tab', group: g.id, index }), g.id, g.active, g.fold);
  }
  return next;
}

/** What the registry does to the model: a view's place when it registers, the layers a view leaves. */
export interface ViewRegistryHost {
  /** Views registered: those with a docked home the layout has not are placed there (hidden, when on demand). */
  place(defs: readonly ShellViewDef[]): void;
  /** Views unregistered: what showed any of them in a layer goes. */
  dropLayers(removed: ReadonlySet<string>): void;
  // contributions by state (shell §2, Contributions by state)
  /** A view's `order` changed: its tabs move among their groups' views, nothing else. */
  reorder(id: string): void;
}

/**
 * What is registered (shell §2), a collaborator of `ShellModel`: the views, the sections of their slots, the rail items,
 * and which of them are absent (their `visible` flag is false: out of their strips, their places kept).
 */
export class ViewRegistry {
  readonly views = new State<ReadonlyMap<string, ShellViewDef>>(new Map());
  readonly #sections = new State<readonly ShellSection[]>([]);
  readonly railItems = new State<readonly RailItem[]>([]);
  /** Views whose `visible` is false now, or unregistered: out of their strips, their places kept. */
  readonly absent = new State<ReadonlySet<string>>(new Set());
  /** The listener of each registered view's `visible` flag (one a view id: registering anew replaces it). */
  readonly #visibleStops = new Map<string, () => void>();
  /** The listener of each registered view's `order` when it is a state (one a view id, as `visible`'s). */
  readonly #orderStops = new Map<string, () => void>();
  readonly #sectionOpen = new Map<string, boolean>();
  readonly #slots = new Map<string, ReadonlyState<readonly ShellSection[]>>();
  readonly #host: ViewRegistryHost;

  constructor(host: ViewRegistryHost) {
    this.#host = host;
  }

  #setAbsent(id: string, absent: boolean): void {
    const now = this.absent.value;
    if (now.has(id) === absent) return;
    const next = new Set(now);
    if (absent) next.add(id);
    else next.delete(id);
    this.absent.set(next);
  }

  /**
   * Adds views; returns their undo (an extension unloads). A view with a docked home is placed there now, by its order
   * (unless the layout has it already: a stored layout keeps where the person put it); a view with another home waits
   * for `show`. A view registered again under its id replaces the one before (its `visible` flag followed instead);
   * the undo of the one before then leaves it.
   */
  registerViews(defs: readonly ShellViewDef[]): () => void {
    batch(() => {
      const next = new Map(this.views.value);
      for (const d of defs) {
        next.set(d.id, d);
        this.#followVisible(d.id, d.visible);
        this.#followOrder(d);
      }
      this.views.set(next);
      this.#host.place(defs);
    });
    return () =>
      batch(() => {
        const next = new Map(this.views.value);
        const removed = new Set<string>();
        for (const d of defs) {
          // Registered anew since: that one stays.
          if (next.get(d.id) !== d) continue;
          next.delete(d.id);
          removed.add(d.id);
          this.#followVisible(d.id, undefined);
          this.#orderStops.get(d.id)?.();
          this.#orderStops.delete(d.id);
          // it leaves as a view whose flag turns false (shell §2, Contributions that come and go): its group shows the
          // one before it; registered again under its id, it is present
          this.#setAbsent(d.id, true);
        }
        if (!removed.size) return;
        this.views.set(next);
        // Its place stays in the layout (a view that registers again lands there); what showed it in a layer goes.
        this.#host.dropLayers(removed);
      });
  }

  /** Follows a view's `visible` flag (none: present), the listener of the view registered before under its id stopped. */
  #followVisible(id: string, flag: ReadonlyState<boolean> | undefined): void {
    this.#visibleStops.get(id)?.();
    this.#visibleStops.delete(id);
    if (!flag) return this.#setAbsent(id, false);
    const write = () => this.#setAbsent(id, !flag.value);
    write();
    this.#visibleStops.set(id, listen(flag, write));
  }

  /** Follows a view's `order` when it is a state (shell §2, Contributions by state): a change moves its tabs only. */
  #followOrder(def: ShellViewDef): void {
    this.#orderStops.get(def.id)?.();
    this.#orderStops.delete(def.id);
    if (def.order === undefined || typeof def.order === 'number') return;
    const flag = stateOf(def.order, Number.POSITIVE_INFINITY);
    this.#orderStops.set(
      def.id,
      listen(flag, () => this.#host.reorder(def.id)),
    );
  }

  /** The sections of a slot, by order. */
  sections(slot: string): ReadonlyState<readonly ShellSection[]> {
    // One derived state a slot, made once (every list of the slot shares it).
    let d = this.#slots.get(slot);
    if (!d) {
      d = derive(this.#sections, (all) =>
        all.filter((s) => s.slot === slot).sort((a, b) => (a.order ?? 0) - (b.order ?? 0)),
      );
      this.#slots.set(slot, d);
    }
    return d;
  }

  registerSections(sections: readonly ShellSection[]): () => void {
    this.#sections.set([...this.#sections.value, ...sections]);
    return () => this.#sections.set(this.#sections.value.filter((s) => !sections.includes(s)));
  }

  /** Adds the app's rail items; their `visible` flags are followed as views' are (`absent`, `item:<id>`). */
  registerRailItems(items: readonly RailItem[]): () => void {
    const stops: (() => void)[] = [];
    batch(() => {
      for (const i of items) {
        if (!i.visible) continue;
        const flag = i.visible;
        const write = () => this.#setAbsent(`item:${i.id}`, !flag.value);
        write();
        stops.push(listen(flag, write));
      }
      this.railItems.set([...this.railItems.value, ...items]);
    });
    return () => {
      for (const stop of stops) stop();
      batch(() => {
        for (const i of items) if (i.visible) this.#setAbsent(`item:${i.id}`, false);
        this.railItems.set(this.railItems.value.filter((i) => !items.includes(i)));
      });
    };
  }

  /** Whether a section is open, as the person left it this session (`undefined`: not touched yet). */
  sectionOpen(view: string, section: string): boolean | undefined {
    return this.#sectionOpen.get(`${view}/${section}`);
  }

  setSectionOpen(view: string, section: string, open: boolean): void {
    this.#sectionOpen.set(`${view}/${section}`, open);
  }
}
