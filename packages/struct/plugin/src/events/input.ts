/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The pointer and key input (plugin › Events › Pointer): the canvas's through the bridge, a surface's forwarded by the
// viewer (`gesture`). A gesture reaches the behaviors first (the bindings run its command), then its event goes out
// with the command it ran. A press that moved past the slop is no click (plugin › Events › Bindings); a double click is
// two clicks, then the double's binding (`config.events.doubleClick`). Hover goes to the hover feature when composed.

import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { KeyInput } from '@molstar/core/util/input/input-observer';
import type { PluginContext } from '@molstar/plugin/context';
import type { InteractivityManager } from '@molstar/plugin/state/manager/interactivity';
import { type BehaviorRegistry, PersonScope } from '../behaviors/registry.js';
import type { GestureInput, ModifierKeys } from '../behaviors/types.js';
import type { StructModels } from '../commands/types.js';
import type { StructPluginConfig } from '../config.js';
import type { EngineInputSink } from '../engine/bridge.js';
import { NoPick, type PickKey, pickTarget, samePick, writePickKey } from '../selection/pick.js';
import type { Granularity, Target } from '../selection/types.js';
import type { ClickEvent, DragEvent, InteractionSurface } from './types.js';

const NoModifiers: ModifierKeys = { shift: false, alt: false, control: false, meta: false };

/** A gesture a surface forwards (the viewer's scene rows, the sequence band, a plot), or the canvas's. */
export interface PointerGesture {
  readonly surface: InteractionSurface;
  readonly gesture: 'click' | 'drag-start' | 'drag' | 'drag-end';
  /** What it is on; none: empty space. */
  readonly target?: Target;
  /** The engine's atoms when the canvas picked them: the target is made from them at the gesture's level. */
  readonly loci?: StructureElement.Loci;
  readonly modifiers?: ModifierKeys;
  readonly button?: number;
  readonly buttons?: number;
  readonly viewId?: string;
  /** Where it was released, and where it was pressed: past the slop it is no click. */
  readonly page?: readonly [x: number, y: number];
  readonly down?: readonly [x: number, y: number];
  readonly pointer?: 'mouse' | 'pen' | 'touch';
  /** 2: the surface knows it is a double click's second; else told by time and target. */
  readonly count?: 1 | 2;
}

/** What a gesture did: whether it was a click, the command its bindings ran. */
export interface GestureOutcome {
  readonly click: boolean;
  readonly command?: string;
}

/** A pointer event (click, drag): one object; its label and `loci()` made when read. */
class PointerEventObject implements ClickEvent, DragEvent {
  #label: string | undefined;
  constructor(
    readonly surface: InteractionSurface,
    readonly target: Target | undefined,
    readonly modifiers: ModifierKeys,
    readonly buttons: number,
    readonly button: number,
    readonly count: 1 | 2,
    readonly command: string | undefined,
    readonly phase: 'start' | 'move' | 'end',
    private readonly input: StructInput,
    readonly viewId?: string,
    readonly page?: readonly [x: number, y: number],
  ) {}

  get label(): string {
    return (this.#label ??= this.input.labelOf?.(this.target, this.surface) ?? '');
  }

  loci(): StructureElement.Loci | undefined {
    return this.input.lociOf(this.target);
  }
}

export interface StructInputOptions {
  readonly registry: BehaviorRegistry;
  readonly config: StructPluginConfig;
  readonly engine: PluginContext;
  readonly models: StructModels;
  /** The milliseconds a double click is timed by. */
  readonly now: () => number;
  /** A target's atoms (the target reader's). */
  readonly loci: (target: Target) => StructureElement.Loci | undefined;
}

export class StructInput implements EngineInputSink {
  /** The hover feature's: the canvas's hover goes there (plugin › Interaction). */
  hoverSink: ((e: InteractivityManager.HoverEvent) => void) | undefined = undefined;
  /** The hover feature's label lines as text, for a pointer event's `label`. */
  labelOf: ((target: Target | undefined, surface: InteractionSurface) => string) | undefined = undefined;

  readonly #o: StructInputOptions;
  readonly #last: PickKey = NoPick();
  readonly #now: PickKey = NoPick();
  #lastTarget: string | undefined;
  #lastAt = -Infinity;
  #waiting: { timer: ReturnType<typeof setTimeout>; run: () => void } | undefined;

  constructor(options: StructInputOptions) {
    this.#o = options;
  }

  lociOf(target: Target | undefined): StructureElement.Loci | undefined {
    if (!target) return undefined;
    try {
      return this.#o.loci(target);
    } catch {
      // a target that no longer resolves: no atoms
      return undefined;
    }
  }

  /** Whether anyone hears `kind` (an event object is made only then; allocates nothing). */
  wants(kind: 'hover' | 'click' | 'drag' | 'key'): boolean {
    return this.#o.registry.wants(kind);
  }

  /** A pointer occurrence, a person's. */
  emit(kind: 'hover' | 'click' | 'drag' | 'key', e: object): void {
    this.#o.registry.emit(kind, e, PersonScope);
  }

  // --- The canvas, through the bridge ------------------------------------------------------------------------------

  hover(e: InteractivityManager.HoverEvent): void {
    this.hoverSink?.(e);
  }

  click(e: InteractivityManager.ClickEvent): void {
    this.gesture({
      surface: 'canvas',
      gesture: 'click',
      ...lociOf(e.current.loci),
      modifiers: e.modifiers,
      button: e.button,
      buttons: e.buttons,
      viewId: this.#o.config.views.defaultId,
      ...(e.page ? { page: [e.page[0], e.page[1]] as const } : {}),
    });
  }

  drag(e: InteractivityManager.DragEvent): void {
    this.gesture({
      surface: 'canvas',
      gesture: 'drag-end',
      ...lociOf(e.current.loci),
      modifiers: e.modifiers,
      button: e.button,
      buttons: e.buttons,
      viewId: this.#o.config.views.defaultId,
      page: [e.pageEnd[0], e.pageEnd[1]],
      down: [e.pageStart[0], e.pageStart[1]],
    });
  }

  key(e: KeyInput): void {
    const m = e.modifiers;
    const chord = `${m.control || m.meta ? 'mod+' : ''}${m.alt ? 'alt+' : ''}${m.shift ? 'shift+' : ''}${e.key.toLowerCase()}`;
    this.keyInput(chord, m, 'canvas');
  }

  // --- Any surface -------------------------------------------------------------------------------------------------

  /** A key in a scope: the nearest key behavior takes it, else it goes out as a `key` event. */
  keyInput(key: string, modifiers: ModifierKeys, scope: string): string | undefined {
    const o = this.#o;
    const command = o.registry.key({ key, modifiers, scope });
    if (command === undefined && o.registry.wants('key'))
      o.registry.emit('key', { key, modifiers, scope }, PersonScope);
    return command;
  }

  /**
   * A gesture: the bindings first (their command with its target), then its event. A click past the slop is none; a
   * second click on the same target within `config.events.doubleClickMs` is a double click's.
   */
  gesture(g: PointerGesture): GestureOutcome {
    const o = this.#o;
    const isClick = g.gesture === 'click';
    if (isClick && g.down && g.page) {
      const slop = o.config.interaction.clickSlopPx[g.pointer === 'touch' ? 'touch' : 'pointer'];
      if (Math.hypot(g.page[0] - g.down[0], g.page[1] - g.down[1]) >= slop) return { click: false };
    }
    const target = g.target ?? (g.loci ? pickTarget(o.engine, g.loci, this.#granularity()) : undefined);
    if (!isClick) {
      const command = this.#run(g, target, g.gesture, 1);
      this.#emit('drag', g, target, 1, command);
      return { click: false, ...(command ? { command } : {}) };
    }
    const count = g.count ?? this.#count(g, target);
    if (o.config.events.doubleClick === 'wait') {
      if (count === 1) {
        this.#cancelWaiting();
        const run = () => {
          this.#waiting = undefined;
          this.#emit('click', g, target, 1, this.#run(g, target, 'click', 1));
        };
        this.#waiting = { timer: setTimeout(run, o.config.events.doubleClickMs), run };
        return { click: true };
      }
      this.#cancelWaiting();
      const command = this.#run(g, target, 'dblclick', 2);
      this.#emit('click', g, target, 2, command);
      return { click: true, ...(command ? { command } : {}) };
    }
    const first = this.#run(g, target, 'click', count);
    const second = count === 2 ? this.#run(g, target, 'dblclick', 2) : undefined;
    const command = first ?? second;
    this.#emit('click', g, target, count, command);
    return { click: true, ...(command ? { command } : {}) };
  }

  dispose(): void {
    this.#cancelWaiting();
    this.hoverSink = undefined;
    this.labelOf = undefined;
  }

  #cancelWaiting() {
    if (this.#waiting) clearTimeout(this.#waiting.timer);
    this.#waiting = undefined;
  }

  /** The level a click's pick is made a target at: the selection's (its toolbar level), else the config's. */
  #granularity(): Granularity {
    const selection = (this.#o.models as { selection?: { granularity: { value: Granularity } } }).selection;
    return selection?.granularity.value ?? this.#o.config.interaction.granularity.select;
  }

  /** 2 when the last click was on the same target (by pick, else by value) within the double-click time. */
  #count(g: PointerGesture, target: Target | undefined): 1 | 2 {
    const at = this.#o.now();
    let same: boolean;
    let key: string | undefined;
    if (g.loci) {
      writePickKey(this.#now, g.loci, this.#granularity());
      same = samePick(this.#now, this.#last);
      writePickKey(this.#last, g.loci, this.#granularity());
    } else {
      key = JSON.stringify([g.surface, target ?? null]);
      same = key === this.#lastTarget;
      writePickKey(this.#last, undefined, 'element');
    }
    const double = same && at - this.#lastAt <= this.#o.config.events.doubleClickMs;
    this.#lastTarget = key;
    // a double click's second click starts no third
    this.#lastAt = double ? -Infinity : at;
    return double ? 2 : 1;
  }

  #run(g: PointerGesture, target: Target | undefined, gesture: GestureInput['gesture'], count: 1 | 2) {
    const input: GestureInput = {
      surface: g.surface,
      gesture,
      ...(target ? { target } : {}),
      ...(g.viewId ? { viewId: g.viewId } : {}),
      modifiers: g.modifiers ?? NoModifiers,
      button: g.button ?? 0,
      count,
    };
    return this.#o.registry.gesture(input)[0];
  }

  #emit(kind: 'click' | 'drag', g: PointerGesture, target: Target | undefined, count: 1 | 2, command?: string) {
    const r = this.#o.registry;
    if (!r.wants(kind)) return;
    const e = new PointerEventObject(
      g.surface,
      target,
      g.modifiers ?? NoModifiers,
      g.buttons ?? 0,
      g.button ?? 0,
      count,
      command,
      g.gesture === 'drag-start' ? 'start' : g.gesture === 'drag' ? 'move' : 'end',
      this,
      g.viewId,
      g.page,
    );
    r.emit(kind, e, PersonScope);
  }
}

/** The engine's pick as the gesture's atoms: element atoms only (a shape, a volume, nothing: empty space). */
function lociOf(loci: unknown): { loci?: StructureElement.Loci } {
  return StructureElement.Loci.is(loci) && !StructureElement.Loci.isEmpty(loci) ? { loci } : {};
}
