/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `plugin.models.hover` (plugin › Interaction): one hover target from every surface, per surface and view, with the
// last surface's as `current`. A canvas hover is compared with the current one at the hover level by indices, and on a
// change its slot is updated in place: its `target`, `lines` and `label` are made when read, and an event object only
// when someone listens (plugin › Performance: the plugin's part of the hover path allocates nothing).

import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { type ReadonlyState, State } from '@molstar/core/reactive';
import { lociLabel } from '@molstar/model/model/label';
import { oneLine } from '../security/text.js';
import { isEmptyLoci, Loci } from '@molstar/model/model/loci';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { Bond } from '@molstar/model/model/structure/structure/unit/bonds';
import { Grid } from '@molstar/model/model/volume/grid';
import type { Volume } from '@molstar/model/model/volume/volume';
import type { PluginContext } from '@molstar/engine/context';
import type { InteractivityManager } from '@molstar/engine/state/manager/interactivity';
import type { ModifierKeys } from '../behaviors/types.js';
import type { HoverEvent, InteractionSurface } from '../events/types.js';
import {
  applyGranularity,
  NoPick,
  onScene,
  type PickKey,
  pickAtoms,
  pickTarget,
  samePick,
  structureRef,
  writeBondKey,
  writePickKey,
} from '../selection/pick.js';
import { type PickedPlace, placeOf } from '../selection/place.js';
import { countsOf, type StructTargetReader } from '../selection/reader.js';
import type { Counts, Granularity, ResolvedTarget, Target } from '../selection/types.js';
import { type LabelContext, type LabelLine, type LabelRegistry, lineText } from './hover-labels.js';

/** What is hovered on a surface: updated in place; its target, lines and label made when read. */
export interface HoverState {
  readonly surface: InteractionSurface;
  readonly viewId?: string;
  /** Atoms of structures (a ref and exact atoms for a pick). */
  readonly target: Target | undefined;
  /** The label lines, highest first (the registry's). */
  readonly lines: readonly LabelLine[];
  /** The lines as plain text, one a line. */
  readonly label: string;
  /**
   * The engine's pick when it is not atoms (a volume, an isosurface, a shape, any other kind): no target, lit on the
   * canvas as the engine gave it and labelled by the engine's words (plugin › Interaction, Other picks).
   */
  readonly engineLoci: Loci | undefined;
}

/** `plugin.models.hover`. */
export interface StructHoverModel {
  /** The last surface's hover, or none. */
  readonly current: ReadonlyState<HoverState | undefined>;
  /** A surface's (and view's) own hover. */
  on(surface: InteractionSurface, viewId?: string): ReadonlyState<HoverState | undefined>;
  /**
   * Shift held over a surface (the one Shift gesture, plugin › Selection › Extend): the hover's highlight is what a
   * Shift+click would add (the span from the last pick to the hovered atoms). The canvas's pointer tells it; a surface
   * without one (the band, a row) or the viewer's keys by `hover.shift`.
   */
  readonly shift: ReadonlyState<boolean>;
}

/** Told on every write: the slot is the same object, changed in place. */
const Always = () => false;
const NoModifiers: ModifierKeys = { shift: false, alt: false, control: false, meta: false };

export interface HoverModelOptions {
  readonly engine: PluginContext;
  readonly targets: StructTargetReader;
  readonly labels: LabelRegistry;
  readonly granularity: () => Granularity;
  readonly numbering: 'auth' | 'label';
  readonly viewId: string;
}

/** What a hover is of: a pick (the canvas's atoms, at a level) or a given target. */
interface Source {
  readonly options: HoverModelOptions;
  pick: StructureElement.Loci | undefined;
  level: Granularity;
  given: Target | undefined;
}

function targetOf(s: Source): Target | undefined {
  if (s.given) return s.given;
  return s.pick ? pickTarget(s.options.engine, s.pick, s.level) : undefined;
}

function lociOf(s: Source, target: Target | undefined): StructureElement.Loci | undefined {
  if (s.pick) return applyGranularity(onScene(s.options.engine, s.pick), s.level);
  if (!target) return undefined;
  try {
    for (const l of s.options.targets.resolveLoci(target).loci.values())
      if (!StructureElement.Loci.isEmpty(l)) return l;
  } catch {
    // a target that no longer resolves: no atoms
  }
  return undefined;
}

/** The lines of a target: resolved once, each provider given the resolution and the atoms on request. */
function linesOf(s: Source, target: Target | undefined, surface: InteractionSurface): LabelLine[] {
  if (!target) return [];
  const o = s.options;
  let resolved: ResolvedTarget;
  let loci: StructureElement.Loci | undefined;
  if (s.pick) {
    loci = applyGranularity(onScene(o.engine, s.pick), s.level);
    const ref = structureRef(o.engine, loci.structure);
    if (ref === undefined) return [];
    const count: Counts = countsOf(loci);
    const bundle = (target.select as { bundle: StructureElement.Bundle }).bundle;
    resolved = { target, key: '', byStructure: new Map([[ref, { bundle, count }]]), count, rule: 'named' };
  } else {
    try {
      resolved = o.targets.resolve(target);
    } catch {
      return [];
    }
  }
  const ctx: LabelContext = {
    numbering: o.numbering,
    surface,
    loci: (ref) => {
      if (loci && (ref === undefined || resolved.byStructure.has(ref))) return loci;
      if (ref === undefined) return (loci ??= lociOf(s, target));
      const one = o.targets.resolveLoci({ structures: [ref], select: target.select }).loci.get(ref);
      return one && !StructureElement.Loci.isEmpty(one) ? one : undefined;
    },
  };
  return o.labels.lines(resolved, ctx);
}

/** A surface's hover: one object, written in place. */
class HoverSlot implements HoverState, Source {
  readonly key: PickKey = NoPick();
  pick: StructureElement.Loci | undefined = undefined;
  engineLoci: Loci | undefined = undefined;
  /** Where the pointer hit it (the engine's, copied): a volume's value is read there. */
  readonly position = Vec3();
  hasPosition = false;
  level: Granularity = 'residue';
  given: Target | undefined = undefined;
  #version = 0;
  #targetAt = -1;
  #target: Target | undefined = undefined;
  #linesAt = -1;
  #lines: readonly LabelLine[] = [];
  #labelAt = -1;
  #label = '';
  readonly state = new State<HoverState | undefined>(undefined, Always);

  constructor(
    readonly options: HoverModelOptions,
    readonly surface: InteractionSurface,
    readonly viewId: string | undefined,
  ) {}

  /** Raised by every write: what is cached is made again when read. */
  changed() {
    this.#version++;
  }

  get version(): number {
    return this.#version;
  }

  get target(): Target | undefined {
    if (this.#targetAt !== this.#version) {
      this.#target = targetOf(this);
      this.#targetAt = this.#version;
    }
    return this.#target;
  }

  get lines(): readonly LabelLine[] {
    if (this.#linesAt !== this.#version) {
      this.#lines = this.engineLoci
        ? otherLines(this.engineLoci, this.hasPosition ? this.position : undefined)
        : linesOf(this, this.target, this.surface);
      this.#linesAt = this.#version;
    }
    return this.#lines;
  }

  get label(): string {
    if (this.#labelAt !== this.#version) {
      this.#label = this.lines.map(lineText).join('\n');
      this.#labelAt = this.#version;
    }
    return this.#label;
  }

  get hovered(): boolean {
    return this.pick !== undefined || this.given !== undefined || this.engineLoci !== undefined;
  }
}

/** A volume's value at a point, its interpolation made once per volume. */
const ValueAt = new WeakMap<Volume, (p: Vec3) => number>();
const Inverse = Mat4();
const Local = Vec3();

/** The volume of a pick that has one (a volume's, an isosurface's, a segment's), when it has values. */
function valuedVolume(loci: Loci): Volume | undefined {
  const volume = (loci as { volume?: Volume }).volume;
  return volume?.grid && !Grid.isEmpty(volume.grid) ? volume : undefined;
}

/** The point in the volume's own frame: the picked instance's transform undone (the first of the pick's). */
function volumePoint(volume: Volume, loci: Loci, position: Vec3): Vec3 {
  const instances = (loci as { instances?: OrderedSet<Volume.InstanceIndex> }).instances;
  const transform =
    instances && OrderedSet.size(instances) > 0
      ? volume.instances[OrderedSet.getAt(instances, 0)]?.transform
      : undefined;
  if (!transform || Mat4.isIdentity(transform)) return position;
  return Vec3.transformMat4(Local, position, Mat4.invert(Inverse, transform));
}

/**
 * The lines of a pick that is not atoms: the engine's label (any kind of loci, v5's label manager's default), its parts
 * a line each, the first the title; a volume's value at the point under the pointer beside it.
 */
function otherLines(loci: Loci, position: Vec3 | undefined): LabelLine[] {
  const raw = lociLabel(loci, { htmlStyling: false });
  // every non-atom label is its maker's markup (v5 showed it as HTML: DNATCO's steps, assembly symmetry's axes'
  // <small>): its breaks are parts, its tags dropped, its references decoded (plain text, never markup)
  const text = lineText({ text: raw.replace(/<br\s*\/?>/gi, ' | '), format: 'html' });
  const lines: LabelLine[] = text
    .split(' | ')
    .filter((t) => t)
    .map((t) => oneLine(t))
    .map((t, i) => (i === 0 ? { text: t } : { text: t, tone: 'muted' as const }));
  const volume = valuedVolume(loci);
  if (volume && position) {
    let at = ValueAt.get(volume);
    if (!at) ValueAt.set(volume, (at = Grid.makeGetTrilinearlyInterpolated(volume.grid, 'none')));
    const v = at(volumePoint(volume, loci, position));
    if (Number.isFinite(v)) {
      const { mean, sigma } = volume.grid.stats;
      const rel = sigma > 0 ? ` (${((v - mean) / sigma).toFixed(2)} σ)` : '';
      lines.push({ text: `Value ${v.toPrecision(4)}${rel}`, tone: 'muted' });
    }
  }
  return lines.length ? lines : [{ text: loci.kind }];
}

/**
 * A hover event: one object, holding what it was of; its target and label made when read, the slot's own while the
 * slot still holds this hover (one set of lines a hover: the providers' budget counts hovers, not reads).
 */
class HoverEventObject implements HoverEvent, Source {
  #target: Target | undefined | null = null;
  #label: string | undefined = undefined;
  constructor(
    readonly options: HoverModelOptions,
    private readonly slot: HoverSlot,
    private readonly version: number,
    readonly surface: InteractionSurface,
    readonly pick: StructureElement.Loci | undefined,
    readonly level: Granularity,
    readonly given: Target | undefined,
    readonly modifiers: ModifierKeys,
    readonly buttons: number,
    readonly button: number,
    readonly viewId?: string,
    readonly page?: readonly [x: number, y: number],
  ) {}

  get target(): Target | undefined {
    if (this.#target === null) this.#target = this.slot.version === this.version ? this.slot.target : targetOf(this);
    return this.#target;
  }

  get label(): string {
    if (this.#label === undefined)
      this.#label =
        this.slot.version === this.version
          ? this.slot.label
          : linesOf(this, this.target, this.surface).map(lineText).join('\n');
    return this.#label;
  }

  loci(): StructureElement.Loci | undefined {
    return lociOf(this, this.target);
  }

  place(): PickedPlace | undefined {
    const loci = this.pick ?? this.loci();
    return loci && placeOf(this.options.engine, loci);
  }
}

export class HoverModel implements StructHoverModel {
  readonly #o: HoverModelOptions;
  readonly #slots = new Map<string, HoverSlot>();
  readonly #current = new State<HoverState | undefined>(undefined, Always);
  readonly #probe: PickKey = NoPick();
  /** The canvas's own slot (the main view): the hover path's, made once. */
  readonly #canvas: HoverSlot;
  #last: HoverSlot | undefined;
  #version = 0;
  /** Told after every change, the states first (the highlight channel). */
  onChange: (() => void) | undefined = undefined;
  /** Where the hover event goes: the pointer input's registration (none: no events). */
  events: { wants(kind: 'hover'): boolean; emit(kind: 'hover', e: object): void } | undefined = undefined;

  readonly current: ReadonlyState<HoverState | undefined>;
  readonly #shift = new State(false);
  readonly shift: ReadonlyState<boolean> = this.#shift.asReadonly;

  constructor(options: HoverModelOptions) {
    this.#o = options;
    this.current = this.#current.asReadonly;
    this.#canvas = this.#slot('canvas', options.viewId);
  }

  on(surface: InteractionSurface, viewId?: string): ReadonlyState<HoverState | undefined> {
    return this.#slot(surface, viewId).state.asReadonly;
  }

  /** The current hover's pick, as the engine gave it (its level is `pickLevel`), or none. */
  get pick(): StructureElement.Loci | undefined {
    return this.#last?.pick;
  }

  get pickLevel(): Granularity {
    return this.#last?.level ?? 'residue';
  }

  /** The current hover's atoms at its level, or none. */
  loci(): StructureElement.Loci | undefined {
    const s = this.#last;
    if (!s?.hovered) return undefined;
    // a pick's atoms at its level, never through its target (a bundle made a move)
    return lociOf(s, s.target);
  }

  /**
   * The structures changed (one went, an undo): a hover of atoms no longer in the scene leaves. A pick is of its
   * structure object; a given target of its refs, its exact atoms on theirs now (`move`).
   */
  sync(has: (ref: string) => boolean, move: (target: Target) => Target | undefined): void {
    for (const slot of this.#slots.values()) {
      if (!slot.hovered) continue;
      const { given } = slot;
      let now: Target | undefined;
      if (slot.pick) {
        if (structureRef(this.#o.engine, slot.pick.structure) !== undefined) continue;
      } else {
        const refs = Array.isArray(given?.structures) ? (given.structures as readonly string[]) : undefined;
        if (!given || !refs?.some((r) => !has(r))) now = given && move(given);
        if (now === given) continue;
      }
      writePickKey(slot.key, undefined, 'element');
      slot.pick = undefined;
      slot.given = now;
      this.#publish(slot);
    }
  }

  /** Raised by every change: a mark written at one need not be written again. */
  get version(): number {
    return this.#version;
  }

  /**
   * The canvas's hover, from the engine (the hover path): compared at the hover level by indices; on a change the slot
   * is written in place, the states told, then the event made only when someone listens.
   */
  fromEngine(e: InteractivityManager.HoverEvent): void {
    // Shift pressed or let go over the canvas: the highlight previews the span (nothing made while it stays)
    if (e.modifiers.shift !== this.#shift.value) this.setShift(e.modifiers.shift);
    const l = e.current.loci;
    const level = this.#o.granularity();
    const slot = this.#canvas;
    // not atoms (a volume, a shape, …): carried as the engine gave it (compared by the engine's equality)
    if (!Bond.isLoci(l) && !StructureElement.Loci.is(l) && !isEmptyLoci(l)) {
      // the same pick changes nothing, but a volume's value moves with the point (plugin › Interaction, Other picks)
      const moved = !!e.position && !(slot.hasPosition && Vec3.exactEquals(slot.position, e.position));
      if (
        slot.given === undefined &&
        slot.engineLoci &&
        Loci.areEqual(slot.engineLoci, l) &&
        !(moved && valuedVolume(l))
      )
        return;
      writePickKey(slot.key, undefined, 'element');
      slot.pick = undefined;
      slot.given = undefined;
      slot.engineLoci = l;
      slot.hasPosition = !!e.position;
      if (e.position) Vec3.copy(slot.position, e.position);
      this.#publish(slot);
      this.#emit(slot, e, undefined, level);
      return;
    }
    // a bond keyed by its atoms' indices; its atoms made only when the hover changed (v5's conversion)
    const bond = Bond.isLoci(l);
    if (bond) writeBondKey(this.#probe, l, level);
    else
      writePickKey(
        this.#probe,
        StructureElement.Loci.is(l) && !StructureElement.Loci.isEmpty(l) ? l : undefined,
        level,
      );
    if (
      slot.given === undefined &&
      slot.engineLoci === undefined &&
      slot.level === level &&
      samePick(this.#probe, slot.key)
    )
      return;
    const pick = bond ? pickAtoms(l) : StructureElement.Loci.is(l) && this.#probe.owner !== undefined ? l : undefined;
    slot.key.structure = this.#probe.structure;
    slot.key.owner = this.#probe.owner;
    slot.key.index = this.#probe.index;
    slot.key.other = this.#probe.other;
    slot.pick = pick;
    slot.level = level;
    slot.given = undefined;
    slot.engineLoci = undefined;
    this.#publish(slot);
    this.#emit(slot, e, pick, level);
  }

  /** The hover event, made only when someone listens. */
  #emit(
    slot: HoverSlot,
    e: InteractivityManager.HoverEvent,
    pick: StructureElement.Loci | undefined,
    level: Granularity,
  ) {
    const r = this.events;
    if (!r?.wants('hover')) return;
    const page = e.page as unknown as readonly [number, number] | undefined;
    r.emit(
      'hover',
      new HoverEventObject(
        this.#o,
        slot,
        slot.version,
        'canvas',
        pick,
        level,
        undefined,
        e.modifiers,
        e.buttons,
        e.button,
        slot.viewId,
        page,
      ),
    );
  }

  /** The current hover's pick when it is not atoms, as the engine gave it, or none. */
  get engineLoci(): Loci | undefined {
    return this.#last?.engineLoci;
  }

  /** A hover a surface or a host sets (`hover.set`): `undefined` leaves. False when it is the hover already. */
  set(surface: InteractionSurface, target: Target | undefined, viewId?: string): boolean {
    const slot = this.#slot(surface, viewId);
    if (!target && !slot.hovered) return false;
    if (target && slot.given && JSON.stringify(slot.given) === JSON.stringify(target)) return false;
    writePickKey(slot.key, undefined, 'element');
    slot.pick = undefined;
    slot.engineLoci = undefined;
    slot.given = target;
    this.#publish(slot);
    const r = this.events;
    if (r?.wants('hover'))
      r.emit(
        'hover',
        new HoverEventObject(
          this.#o,
          slot,
          slot.version,
          surface,
          undefined,
          slot.level,
          target,
          NoModifiers,
          0,
          0,
          viewId,
        ),
      );
    return true;
  }

  /** Shift held or let go (`shift`): the highlight written again. False when it is so already. */
  setShift(on: boolean): boolean {
    if (on === this.#shift.value) return false;
    this.#shift.set(on);
    this.#version++;
    this.onChange?.();
    return true;
  }

  /** A target's label as text (a click event's `label`). */
  labelOf(target: Target, surface: InteractionSurface): string {
    const s: Source = { options: this.#o, pick: undefined, level: 'element', given: target };
    return linesOf(s, target, surface).map(lineText).join('\n');
  }

  /** Every surface's hover left (a surface's only, when named). */
  clear(surface?: InteractionSurface): boolean {
    let changed = false;
    for (const slot of this.#slots.values())
      if ((surface === undefined || slot.surface === surface) && slot.hovered)
        changed = this.set(slot.surface, undefined, slot.viewId) || changed;
    return changed;
  }

  dispose(): void {
    this.onChange = undefined;
    this.events = undefined;
  }

  #slot(surface: InteractionSurface, viewId?: string): HoverSlot {
    const key = viewId === undefined ? surface : `${surface}\u0000${viewId}`;
    let s = this.#slots.get(key);
    if (!s) this.#slots.set(key, (s = new HoverSlot(this.#o, surface, viewId)));
    return s;
  }

  /** The state first (the slot, or none), then `current`, then the channel. */
  #publish(slot: HoverSlot) {
    slot.changed();
    this.#version++;
    const value = slot.hovered ? slot : undefined;
    slot.state.set(value);
    if (value) this.#last = slot;
    else if (this.#last === slot) this.#last = undefined;
    this.#current.set(this.#last);
    this.onChange?.();
  }
}
