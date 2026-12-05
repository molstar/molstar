/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Subject } from 'rxjs';
import type { ComposeProducer } from './compose.js';
import type { ScreenEffect } from './effect.js';
import { type EffectPriority, orderEffects } from './effect-order.js';

/** What a canvas draws of the post-processing: the output chain's effects and the compose program's producers */
export type CanvasEffect = ScreenEffect | ComposeProducer;

export function isScreenEffect(effect: CanvasEffect): effect is ScreenEffect {
  return 'stage' in effect;
}

/**
 * An effect's value when off: the effects' values are `PD.MappedStatic`s with an `off` case, so an effect not listed
 * (or not supported) is turned off without its descriptor. Told by identity from a value given off (`EffectList.apply`)
 */
export const EffectOff = { name: 'off', params: {} } as const;

function isOn(value: any) {
  return value !== undefined && value?.name !== 'off';
}

/** The post-processing props an effect list applies to: `enabled`, `background`, and each effect's value by its id */
type EffectValues = Record<string, any>;

/** Not effects: the post-processing props of the passes themselves */
const PassKeys = new Set(['enabled', 'background', 'priority']);

/** how many lists list each descriptor (`EffectList`): one no list holds any more is said by `EffectUnlisted` */
const ListedBy = new WeakMap<CanvasEffect, number>();

/**
 * A descriptor no effect list holds any more (removed, or replaced by another of its id, `EffectList.replace`): what
 * holds instances of descriptors (`EffectChain`) drops its instance, so that a descriptor made again (e.g. of an
 * extension's registry, its presets changed) does not keep the programs of each before it. A list dropped without
 * removing its effects keeps them listed, their instances kept
 */
export const EffectUnlisted = new Subject<CanvasEffect>();

/** What holds instances of descriptors (`EffectChain`, `ComposeProducers`): drops one no list holds any more */
export interface EffectHolder {
  drop(effect: CanvasEffect): void;
}

/**
 * The holders listening (`listenUnlisted`), held weakly: a holder its pass dropped without disposing it (a context
 * replaced, a pass made again) is collected with what it holds, not kept by the module-level signal (`EffectUnlisted`)
 */
const Holders = new Set<WeakRef<EffectHolder>>();
let listening = false;

/**
 * Drops from `holder` the descriptors no list holds any more (`EffectUnlisted`), until `unlisten` with the returned
 * ref (its dispose). One subscription for every holder, the collected ones forgotten
 */
export function listenUnlisted(holder: EffectHolder): WeakRef<EffectHolder> {
  const ref = new WeakRef(holder);
  Holders.add(ref);
  if (!listening) {
    listening = true;
    EffectUnlisted.subscribe((effect) => {
      for (const r of Holders) {
        const h = r.deref();
        if (h) h.drop(effect);
        else Holders.delete(r);
      }
    });
  }
  return ref;
}

export function unlisten(ref: WeakRef<EffectHolder>) {
  Holders.delete(ref);
}

function listedBy(effect: CanvasEffect) {
  ListedBy.set(effect, (ListedBy.get(effect) ?? 0) + 1);
}

function unlistedBy(effect: CanvasEffect) {
  const count = (ListedBy.get(effect) ?? 1) - 1;
  if (count > 0) {
    ListedBy.set(effect, count);
    return;
  }
  ListedBy.delete(effect);
  EffectUnlisted.next(effect);
}

/**
 * The effects a canvas draws (`Canvas3D.effects`), each by its id, which is its key in `Canvas3DProps.postprocessing`.
 * The instances are the context's, shared by its canvases (made per descriptor on first use, `EffectChain`,
 * `ComposeProducers`); the list says which draw for this canvas. An effect not listed is not drawn: its value is kept
 * as given and applied once it is listed (`apply`)
 */
export class EffectList {
  private readonly byId = new Map<string, CanvasEffect>();
  /** how often each listed effect was added (`add`), removed at zero (`remove`), as the plugin's registries count */
  private readonly counts = new Map<CanvasEffect, number>();
  private _screen: readonly ScreenEffect[] = [];
  private _dropped: readonly ScreenEffect[] = [];
  /** the last order for a priority (`screenFor`): its key, the list's version, the order */
  private prioritized: { key: string; version: number; screen: readonly ScreenEffect[] } | undefined = undefined;
  private _producers: readonly ComposeProducer[] = [];
  private _all: readonly CanvasEffect[] = [];
  /** advanced on every change */
  version = 0;
  /** after `add`, `remove` and `replace` */
  readonly changed = new Subject<void>();

  constructor(effects: Iterable<CanvasEffect> = []) {
    for (const effect of effects) this.insert(effect);
    this.update();
  }

  /** Why `effect` can't be added: another effect of its id listed */
  findConflict(effect: CanvasEffect): string | undefined {
    const listed = this.byId.get(effect.id);
    if (listed && listed !== effect) return `Canvas effect '${effect.id}' is already listed by a different descriptor.`;
    return undefined;
  }

  /** Returns whether the list changed (else counted) */
  private insert(effect: CanvasEffect) {
    const conflict = this.findConflict(effect);
    if (conflict) throw new Error(conflict);
    const count = this.counts.get(effect) ?? 0;
    this.counts.set(effect, count + 1);
    if (count > 0) return false;
    this.byId.set(effect.id, effect);
    listedBy(effect);
    return true;
  }

  private update() {
    const screen: ScreenEffect[] = [];
    const producers: ComposeProducer[] = [];
    for (const effect of this.byId.values()) {
      if (isScreenEffect(effect)) screen.push(effect);
      else producers.push(effect);
    }
    // in the order listed: the cycle rule drops the constraints of the effect listed last
    const order = orderEffects(screen);
    for (const effect of order.dropped) {
      if (!this._dropped.includes(effect)) {
        console.warn(
          `Canvas effect '${effect.id}': its order constraints (after, before) contradict those of other effects listed; dropped.`,
        );
      }
    }
    this._screen = order.effects;
    this._dropped = order.dropped;
    // in the order listed: the compose program's slots are fixed, the order planned is theirs
    this._producers = producers;
    this._all = [...this.byId.values()];
    this.version += 1;
  }

  /**
   * the output chain's, in its order: by stage (`EffectStage`), the class constraints within (`after`, `before`), then
   * `order`, then id (`orderEffects`)
   */
  get screen() {
    return this._screen;
  }

  /**
   * The output chain's effects in their order with the user's `priority` (`PostprocessingProps.priority`: in place of
   * `order` where the constraints leave the order open); `screen` where none is given. Kept for the last priority
   */
  screenFor(priority: EffectPriority | undefined): readonly ScreenEffect[] {
    if (!priority) return this._screen;
    let key = '';
    for (const effect of this._screen) {
      const p = priority[effect.id];
      if (p !== undefined && p !== effect.order) key += `${effect.id}:${p};`;
    }
    if (key === '') return this._screen;
    const cached = this.prioritized;
    if (cached && cached.key === key && cached.version === this.version) return cached.screen;
    const listed = this._all.filter(isScreenEffect);
    const screen = orderEffects(listed, listed, priority).effects;
    this.prioritized = { key, version: this.version, screen };
    return screen;
  }

  /** the effects whose order constraints were dropped, contradicting others' (a cycle, `orderEffects`) */
  get droppedConstraints() {
    return this._dropped;
  }

  /** the compose program's, in the order listed */
  get producers() {
    return this._producers;
  }

  /** every effect listed, in the order listed */
  get all() {
    return this._all;
  }

  get ids() {
    return [...this.byId.keys()];
  }

  has(id: string) {
    return this.byId.has(id);
  }

  get(id: string) {
    return this.byId.get(id);
  }

  /**
   * Lists `effect`: added again, it is counted (and removed with the last `remove`); an error where another effect of
   * its id is listed (`replace` for that)
   */
  add(effect: CanvasEffect) {
    if (!this.insert(effect)) return;
    this.update();
    this.changed.next();
  }

  /**
   * Removes `effect` (or the effect of an id) once removed as often as it was added; another effect of its id is left.
   * Returns whether the list changed
   */
  remove(effect: CanvasEffect | string) {
    const listed = this.byId.get(typeof effect === 'string' ? effect : effect.id);
    if (!listed || (typeof effect !== 'string' && listed !== effect)) return false;
    const count = this.counts.get(listed) ?? 1;
    if (count > 1) {
      this.counts.set(listed, count - 1);
      return false;
    }
    this.counts.delete(listed);
    this.byId.delete(listed.id);
    this.update();
    this.changed.next();
    unlistedBy(listed);
    return true;
  }

  /** Lists `effect` in place of the one of its id (e.g. a built-in, its count dropped), where listed, else as `add` */
  replace(effect: CanvasEffect) {
    const listed = this.byId.get(effect.id);
    if (listed === effect) return;
    if (listed) this.counts.delete(listed);
    this.counts.set(effect, 1);
    this.byId.set(effect.id, effect);
    listedBy(effect);
    this.update();
    this.changed.next();
    if (listed) unlistedBy(listed);
  }

  /**
   * Turns off in `values` the effects not listed, their values moved to `kept`, and applies the values `kept` of
   * the listed ones. Returns whether `values` changed
   */
  apply(values: EffectValues, kept: EffectValues) {
    let changed = false;
    for (const id of Object.keys(kept)) {
      if (!this.byId.has(id)) continue;
      // a value given since (not the one turned off here, `EffectOff`) replaces what was kept
      if (values[id] === EffectOff) {
        values[id] = kept[id];
        changed = true;
      }
      delete kept[id];
    }
    for (const id of Object.keys(values)) {
      if (PassKeys.has(id) || this.byId.has(id)) continue;
      if (isOn(values[id])) {
        kept[id] = values[id];
        values[id] = EffectOff;
        changed = true;
      } else if (values[id] !== EffectOff) {
        // given off (not turned off here, `EffectOff`): an earlier value kept is replaced
        delete kept[id];
      }
    }
    return changed;
  }
}
