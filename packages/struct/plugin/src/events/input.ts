/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The pointer and key input (plugin › Events › Pointer): the canvas's through the bridge, a surface's forwarded by the
// viewer (`gesture`). A gesture reaches the behaviors first (the bindings run its command), then its event goes out
// with the command it ran. A press that moved past the slop is no click (plugin › Events › Bindings); a double click is
// two clicks, then the double's binding (`config.events.doubleClick`; `wait` times on the clock port and is a settle
// source while it waits). Hover goes to the one registered hover sink (the hover feature's) when composed.

import { isEmptyLoci, type Loci } from '@molstar/model/model/loci';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { ButtonsType, type KeyInput } from '@molstar/core/util/input/input-observer';
import { isClickMove } from '@molstar/core/util/input/click-slop';
import type { PluginContext } from '@molstar/engine/context';
import type { InteractivityManager } from '@molstar/engine/state/manager/interactivity';
import { type BehaviorRegistry, PersonScope } from '../behaviors/registry.js';
import type { GestureInput, GestureLink, ModifierKeys } from '../behaviors/types.js';
import type { StructModels } from '../commands/types.js';
import type { StructPluginConfig } from '../config.js';
import type { EngineInputSink } from '../engine/bridge.js';
import { isManualClock, type StructClock } from '../engine/ports.js';
import type { PendingWork, SettleSource } from '../engine/settle.js';
import { codeMessage } from '../reporting/codes.js';
import type { StructIssue } from '../reporting/log.js';
import { type PickedPlace, placeOf } from '../selection/place.js';
import { NoPick, type PickKey, pickAtoms, pickTarget, samePick, writePickKey } from '../selection/pick.js';
import type { Granularity, NodePart, Target } from '../selection/types.js';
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
  /** What the picked visual links to (a label's step): its click is a `click-link`. */
  readonly link?: GestureLink;
  /**
   * The canvas picked something that is not atoms (a volume, a shape): a click on it is no click on nothing; its
   * bindings run nothing (v5's), only its link.
   */
  readonly other?: boolean;
  /** That pick as a node's part (a volume's cells, a shape's groups, a list's particles): what a selection op takes. */
  readonly part?: NodePart;
  readonly modifiers?: ModifierKeys;
  readonly button?: number;
  readonly buttons?: number;
  readonly viewId?: string;
  /** Where it was released, and where it was pressed: past the slop it is no click (`isClickMove`, the canvas's rule). */
  readonly page?: readonly [x: number, y: number];
  readonly down?: readonly [x: number, y: number];
  /** A touch's path from `down` to `page` (px): measured as the canvas measures a touch; none, the straight line. */
  readonly path?: number;
  readonly pointer?: 'mouse' | 'pen' | 'touch';
  /** 2: the surface knows it is a double click's second; else told by time and target. */
  readonly count?: 1 | 2;
  /** When it was made (`performance.now()`), told later; default now. */
  readonly at?: number;
}

/** Two taps of a finger this close are at one place (px): a finger lands less exactly than a pointer. */
const DoubleTapSlopPx = 24;

/** What a gesture did: whether it was a click, the command its bindings ran. */
export interface GestureOutcome {
  readonly click: boolean;
  readonly command?: string;
}

/** Where the canvas's hover goes, and what makes a target's label: the hover feature's. */
export interface HoverSink {
  hover(e: InteractivityManager.HoverEvent): void;
  labelOf(target: Target, surface: InteractionSurface): string;
}

/** A registered hover sink: the hover events it may emit, and its own removal. */
export interface HoverRegistration {
  wants(kind: 'hover'): boolean;
  emit(kind: 'hover', e: object): void;
  dispose(): void;
}

/** What a feature's context has of the pointer input: one hover sink (a second is refused, said). */
export interface PointerHooks {
  registerHover(sink: HoverSink, owner: string): HoverRegistration | undefined;
  /** A surface's gesture the plugin's own parts relay (the sequence band's clicks): `StructInput.gesture`. */
  gesture(g: PointerGesture): GestureOutcome;
  /** A key in a scope (plugin › Keys): the nearest key behavior takes it, else it goes out as a `key` event. */
  keyInput(key: string, modifiers: ModifierKeys, scope: string): string | undefined;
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
    readonly onNothing: boolean,
    private readonly input: StructInput,
    readonly viewId?: string,
    readonly page?: readonly [x: number, y: number],
    /** The atoms under the pointer, before the picking level. */
    private readonly picked?: StructureElement.Loci,
  ) {}

  get label(): string {
    return (this.#label ??= this.input.labelFor(this.target, this.surface));
  }

  loci(): StructureElement.Loci | undefined {
    return this.input.lociOf(this.target);
  }

  place(): PickedPlace | undefined {
    return this.input.placeOf(this.picked ?? this.loci());
  }
}

export interface StructInputOptions {
  readonly registry: BehaviorRegistry;
  readonly config: StructPluginConfig;
  readonly engine: PluginContext;
  readonly models: StructModels;
  /** The milliseconds a double click is timed by. */
  readonly now: () => number;
  /** The clock port: a waiting click's time (`config.events.doubleClick: wait`). */
  readonly clock: StructClock;
  report(issue: StructIssue): void;
  /** A target's atoms (the target reader's). */
  readonly loci: (target: Target) => StructureElement.Loci | undefined;
}

export class StructInput implements EngineInputSink, PointerHooks {
  #sink: { readonly sink: HoverSink; readonly owner: string } | undefined = undefined;
  readonly #settleListeners = new Set<() => void>();
  /** A click waiting for a second (`wait`): settle waits for it, and drives a manual clock to it. */
  readonly settleSource: SettleSource = {
    collect: (out: PendingWork[]) => {
      if (this.#waiting) out.push({ kind: 'derived', label: 'a click waiting for a second' });
    },
    drive: () => {
      const clock = this.#o.clock;
      if (this.#waiting && isManualClock(clock)) clock.step(this.#o.config.settle.frameMs);
    },
    onChange: (fn) => {
      this.#settleListeners.add(fn);
      return () => this.#settleListeners.delete(fn);
    },
  };

  readonly #o: StructInputOptions;
  readonly #last: PickKey = NoPick();
  readonly #now: PickKey = NoPick();
  #lastTarget: string | undefined;
  #lastAt = -Infinity;
  /** The last click on the canvas: what a second at its place belongs to. */
  #lastClick: PointerGesture | undefined;
  /** The command a first click on nothing ran: its double runs it not again (plugin › Events › Pointer). */
  #emptyRan: string | undefined;
  #waiting: { cancel: () => void } | undefined;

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

  placeOf(loci: StructureElement.Loci | undefined): PickedPlace | undefined {
    return loci && placeOf(this.#o.engine, loci);
  }

  /** A target's label as text (a pointer event's), from the hover sink; none without one. */
  labelFor(target: Target | undefined, surface: InteractionSurface): string {
    return target && this.#sink ? this.#sink.sink.labelOf(target, surface) : '';
  }

  /** The hover sink: one owner; a second is refused and said (`struct.pointer.hover-taken`). */
  registerHover(sink: HoverSink, owner: string): HoverRegistration | undefined {
    if (this.#sink) {
      const code = 'struct.pointer.hover-taken';
      this.#o.report({
        code,
        severity: 'warning',
        message: codeMessage(code, { owner, by: this.#sink.owner }),
        source: owner,
      });
      return undefined;
    }
    const entry = { sink, owner };
    this.#sink = entry;
    const registry = this.#o.registry;
    return {
      wants: (kind) => registry.wants(kind),
      emit: (kind, e) => registry.emit(kind, e, PersonScope),
      dispose: () => {
        if (this.#sink === entry) this.#sink = undefined;
      },
    };
  }

  /** The structures changed (one went, an undo): the last click's pick is forgotten (no double click across it). */
  forget(): void {
    writePickKey(this.#last, undefined, 'element');
    this.#lastTarget = undefined;
    this.#lastClick = undefined;
    this.#lastAt = -Infinity;
  }

  // --- The canvas, through the bridge ------------------------------------------------------------------------------

  hover(e: InteractivityManager.HoverEvent): void {
    this.#sink?.sink.hover(e);
  }

  /**
   * A host takes the canvas's clicks while `take` says so (plugin › Events › Pointer): an overlay that a press outside
   * closes (the viewer's command menu) closes on a click on the canvas, and the click does nothing else (no binding, no
   * event). A drag never is a click: it turns the camera and leaves the overlay. Returns its removal.
   */
  takeCanvasClicks(take: () => boolean): () => void {
    this.#takers.add(take);
    return () => {
      this.#takers.delete(take);
    };
  }

  readonly #takers = new Set<() => boolean>();

  click(e: InteractivityManager.ClickEvent): void {
    // a right click is the canvas menu's (the viewer's, plugin › Events › Pointer): never a binding's, never a click
    if (e.button === ButtonsType.Flag.Secondary) return;
    for (const take of this.#takers) if (take()) return;
    const picked = lociOf(e.current.loci);
    // a volume's, a shape's or a list's pick: its node's part, read on a click only (plugin › Selection › A selection
    // of any kind); the selection model's when composed
    const part = picked.other
      ? (this.#o.models as { selection?: { partOf?(l: Loci): NodePart | undefined } }).selection?.partOf?.(
          e.current.loci,
        )
      : undefined;
    this.gesture({
      surface: 'canvas',
      gesture: 'click',
      ...picked,
      ...(part ? { part } : {}),
      ...linkOf(e.current.repr),
      modifiers: e.modifiers,
      button: e.button,
      buttons: e.buttons,
      viewId: this.#o.config.views.defaultId,
      ...(e.page ? { page: [e.page[0], e.page[1]] as const } : {}),
      ...(e.time === undefined ? {} : { at: e.time }),
      ...(e.touch ? { pointer: 'touch' as const } : {}),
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
    // a held key's repeat is no press (ui commands §6.1), as in the keydowns a page forwards (`keyInputOf`)
    // and one heard by the page around the canvas first is forwarded by it already
    if (e.repeat || e.around) return;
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
   * second click on the same target, or on the canvas at the same place, within `config.events.doubleClickMs` is a double
   * click's.
   */
  gesture(given: PointerGesture): GestureOutcome {
    const o = this.#o;
    let g = given;
    const isClick = g.gesture === 'click';
    if (isClick && g.down && g.page) {
      const touch = g.pointer === 'touch';
      const moved = touch && g.path !== undefined ? g.path : Math.hypot(g.page[0] - g.down[0], g.page[1] - g.down[1]);
      if (!isClickMove(touch ? 'touch' : 'pointer', moved, o.config.interaction.clickSlopPx)) return { click: false };
    }
    if (isClick && g.surface === 'canvas' && !this.#tool()) {
      g = this.#asSecond(g);
      this.#lastClick = g;
    }
    const target = g.target ?? (g.loci ? pickTarget(o.engine, g.loci, this.#granularity(g.surface)) : undefined);
    if (!isClick) {
      const command = this.#run(g, target, g.gesture, 1);
      this.#emit('drag', g, target, 1, command);
      return { click: false, ...(command ? { command } : {}) };
    }
    // a tool's clicks are each a pick, never a double click's (plugin › Tools › Tool mode)
    if (g.surface === 'canvas' && this.#tool()) {
      this.#cancelWaiting();
      this.#lastAt = -Infinity;
      const command = this.#run(g, target, 'click', 1);
      this.#emit('click', g, target, 1, command);
      return { click: true, ...(command ? { command } : {}) };
    }
    const count = g.count ?? this.#count(g, target);
    // a surface's own double click: its second starts no third
    if (g.count === 2) this.#lastAt = -Infinity;
    if (o.config.events.doubleClick === 'wait') {
      if (count === 1) {
        this.#cancelWaiting();
        // on the clock port's frames: the time from the first frame after the click
        const ms = o.config.events.doubleClickMs;
        const waiting = { cancel: () => {} };
        let start: number | undefined;
        const tick = (time: number) => {
          if (this.#waiting !== waiting) return;
          start ??= time;
          if (time - start < ms) {
            waiting.cancel = o.clock.requestFrame(tick);
            return;
          }
          this.#waiting = undefined;
          this.#told();
          this.#emit('click', g, target, 1, this.#run(g, target, 'click', 1));
        };
        this.#waiting = waiting;
        waiting.cancel = o.clock.requestFrame(tick);
        this.#told();
        return { click: true };
      }
      this.#cancelWaiting();
      const command = this.#run(g, target, 'dblclick', 2);
      this.#emit('click', g, target, 2, command);
      return { click: true, ...(command ? { command } : {}) };
    }
    // on nothing the second click runs only the double's binding, and not the command its first click ran (Interact:
    // one reset; Select: one clear, then one reset; plugin › Events › Pointer)
    const onNothing = target === undefined && !g.link && !g.other;
    const first = count === 2 && onNothing ? undefined : this.#run(g, target, 'click', count);
    if (count === 1) this.#emptyRan = onNothing ? first : undefined;
    const second =
      count === 2 ? this.#run(g, target, 'dblclick', 2, onNothing ? this.#emptyRan : undefined) : undefined;
    const command = first ?? second;
    this.#emit('click', g, target, count, command);
    return { click: true, ...(command ? { command } : {}) };
  }

  dispose(): void {
    this.#cancelWaiting();
    this.#sink = undefined;
    this.#settleListeners.clear();
  }

  #cancelWaiting() {
    if (!this.#waiting) return;
    this.#waiting.cancel();
    this.#waiting = undefined;
    this.#told();
  }

  #told() {
    for (const fn of this.#settleListeners) fn();
  }

  /**
   * The level a click's pick is made a target at: the tool's on the canvas while one is on (plugin › Tools › Tool mode),
   * else the selection's (its toolbar level), else the config's.
   */
  #granularity(surface?: string): Granularity {
    const level = surface === 'canvas' ? this.#tool()?.granularity : undefined;
    const config = this.#o.config.interaction.granularity;
    if (level && level !== 'select') return config[level];
    const selection = (this.#o.models as { selection?: { granularity: { value: Granularity } } }).selection;
    return selection?.granularity.value ?? config.select;
  }

  /** The tool on, which takes the canvas's clicks (the core's `models.tool`). */
  #tool() {
    return (this.#o.models as Partial<Pick<StructModels, 'tool'>>).tool?.value;
  }

  /**
   * A click on the canvas as the second of a double click: at the place of the last and in its time it is on what that
   * was on, whatever is there by now (the first click's own command moves the camera).
   */
  #asSecond(g: PointerGesture): PointerGesture {
    const first = this.#lastClick;
    if (!first?.page || !g.page || (g.at ?? this.#o.now()) - this.#lastAt > this.#o.config.events.doubleClickMs)
      return g;
    const slop = g.pointer === 'touch' ? DoubleTapSlopPx : this.#o.config.interaction.clickSlopPx.pointer;
    if (Math.hypot(g.page[0] - first.page[0], g.page[1] - first.page[1]) > slop) return g;
    const { target: _t, loci: _l, other: _o, part: _p, link: _k, ...at } = g;
    const { target, loci, other, part, link } = first;
    return {
      ...at,
      ...(target ? { target } : {}),
      ...(loci ? { loci } : {}),
      ...(other ? { other } : {}),
      ...(part ? { part } : {}),
      ...(link ? { link } : {}),
    };
  }

  /** 2 when the last click was on the same target (by pick, else by value) within the double-click time. */
  #count(g: PointerGesture, target: Target | undefined): 1 | 2 {
    const at = g.at ?? this.#o.now();
    let same: boolean;
    let key: string | undefined;
    if (g.loci) {
      writePickKey(this.#now, g.loci, this.#granularity());
      same = samePick(this.#now, this.#last);
      writePickKey(this.#last, g.loci, this.#granularity());
    } else {
      key = JSON.stringify([g.surface, target ?? g.part ?? null]);
      same = key === this.#lastTarget;
      writePickKey(this.#last, undefined, 'element');
    }
    const double = same && at - this.#lastAt <= this.#o.config.events.doubleClickMs;
    this.#lastTarget = key;
    // a double click's second click starts no third
    this.#lastAt = double ? -Infinity : at;
    return double ? 2 : 1;
  }

  #run(g: PointerGesture, target: Target | undefined, gesture: GestureInput['gesture'], count: 1 | 2, ran?: string) {
    const input: GestureInput = {
      surface: g.surface,
      gesture,
      ...(target ? { target } : {}),
      ...(g.part && !target ? { part: g.part } : {}),
      ...(g.viewId ? { viewId: g.viewId } : {}),
      modifiers: g.modifiers ?? NoModifiers,
      button: g.button ?? 0,
      count,
      ...(ran ? { ran } : {}),
    };
    // a click on a visual that links is a `click-link` first; one nothing takes (Select mode, a modifier, its behavior
    // off) is the plain click it is (plugin › Events › Bindings)
    if (gesture === 'click' && g.link) {
      const taken = this.#o.registry.gesture({ ...input, gesture: 'click-link', link: g.link })[0];
      if (taken) return taken;
    }
    // a pick that is not atoms: no command of a click on something runs without its target, nor one on nothing
    if (g.other && target === undefined && !g.part) return undefined;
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
      target === undefined && !g.link && !g.other && !g.part,
      this,
      g.viewId,
      g.page,
      g.loci,
    );
    r.emit(kind, e, PersonScope);
  }
}

/** What a picked representation links to (its props' `snapshotKey`, `markdownCommands`), none when nothing. */
function linkOf(repr: unknown): { link?: GestureLink } {
  const props = (repr as { props?: { snapshotKey?: unknown; markdownCommands?: unknown } } | undefined)?.props;
  const key = typeof props?.snapshotKey === 'string' ? props.snapshotKey.trim() : '';
  const commands = props?.markdownCommands;
  const hasCommands = !!commands && typeof commands === 'object' && Object.keys(commands).length > 0;
  if (!key && !hasCommands) return {};
  return {
    link: {
      ...(key ? { snapshotKey: key } : {}),
      ...(hasCommands ? { commands: commands as Readonly<Record<string, unknown>> } : {}),
    },
  };
}

/** The engine's pick as the gesture's atoms: element atoms only (a shape, a volume, nothing: empty space). */
function lociOf(loci: Loci): { loci?: StructureElement.Loci; other?: true } {
  // a bond's two atoms, as the hover's (v5's conversion); anything else picked is `other`, never nothing
  const atoms = pickAtoms(loci);
  return atoms ? { loci: atoms } : isEmptyLoci(loci) ? {} : { other: true };
}
