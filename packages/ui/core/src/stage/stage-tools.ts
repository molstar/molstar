/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { isState, type ReadonlyState, State, type Subscription } from '@molstar/core/reactive';
import {
  bind,
  type Child,
  deepActiveElement,
  drag,
  dragEscape,
  eventTarget,
  focusedByKeyboard,
  frames,
  InteractiveSelector,
  isEditable,
  type MaybeReactive,
  on,
  requireScope,
  setAttr,
} from '../dom/index.js';
import { pressGuard } from './press-guard.js';

// The stage's tools by drags (stage §3.4): what a tool answers a press with, and the stage's side of it, which offers
// the press before the canvas hears it and keeps it from the canvas while it is claimed.

/** A point of the stage (px from its top left; a drag may take it outside, it is not clamped). */
export interface StagePoint {
  readonly x: number;
  readonly y: number;
}

/** Where the pointer is, with the modifiers held. */
export interface StagePointer extends StagePoint {
  readonly shift: boolean;
  readonly ctrl: boolean;
  readonly alt: boolean;
  readonly meta: boolean;
}

/** A position the pointer passed through, when, and how hard. */
export interface StageSample extends StagePoint {
  /** Its event's `timeStamp`: ms on `performance.now()`'s clock. */
  readonly time: number;
  /** 0 to 1, as the pointer event's: a pen's own (some fingers' too), 0.5 from what measures none (a mouse). */
  readonly pressure: number;
}

/**
 * A move as a claim is told it (stage §3.4, A move's samples): where the pointer is, when and how hard, and every
 * position it passed through since the last move told, oldest first, the last this move's own point: the browser's coalesced ones
 * (a frame's moves are one event), and with the first move those inside the click's slop. The one before again (its
 * place and its pressure: a release where the last move was) is no sample, nor is a modifier's repeat (it did not move).
 */
export interface StageMove extends StagePointer, StageSample {
  readonly samples: readonly StageSample[];
}

/** A press on the canvas, as a tool is offered it: a stroke's first sample too. */
export interface StagePress<Hit = unknown> extends StagePointer, StageSample {
  /** The button, as a pointer event's (0 the main one). */
  readonly button: number;
  /** `mouse`, `pen` or `touch`. */
  readonly pointerType: string;
  /**
   * What is under it, in the app's terms (`StageToolsOptions.hit`, asked once): now, or later (a pick on the GPU). A
   * claim never waits for it; what comes after `signal` aborted changes nothing.
   */
  hit(): Hit | undefined | Promise<Hit | undefined>;
  /** Aborted as the claim is cancelled. */
  readonly signal: AbortSignal;
}

/** The press as the tool took it: the drag's, until its release or its cancel. */
export interface StageClaim {
  /**
   * The pointer moved, past the click's slop; also as a modifier is pressed or let go during the drag. A tool that lays
   * a stroke reads `samples`, one batch a move.
   */
  move?(at: StageMove): void;
  /** Released; `click`: it never moved past the slop (no `move` was told). */
  up?(at: StagePointer, click: boolean): void;
  /** Cancelled (Escape, another tool or mode, a second finger, the stage's end): leave nothing behind. */
  cancel?(): void;
}

/** A tool that works by presses and drags. Its modes, hint and status are its chip's (`StageTool`). */
export interface StagePressTool<Hit = unknown> {
  readonly id: string;
  /** Its path from the keyboard, in words (the canvas's description while it is on); with none, what does the same. */
  readonly keyboard: string;
  /** The buttons it takes (default the main one, `[0]`): the others are the canvas's. */
  readonly buttons?: readonly number[];
  /** The canvas's cursor while it is on (CSS); none, the canvas's own. */
  readonly cursor?: MaybeReactive<string | undefined>;
  /** A press: what it claims, or nothing, and the canvas has the press. */
  down?(press: StagePress<Hit>, mode: string | undefined): StageClaim | undefined;
  /** The pointer over the canvas outside a drag, once a frame; none as it leaves, or as a drag begins. */
  hover?(at: StagePointer | undefined): void;
  /**
   * What it draws over the canvas while it is on (a lasso, an outline): SVG content in the stage's points, in the
   * canvas's ink, under all chrome. It takes no pointer. Made as the tool comes on, disposed as it goes.
   */
  draw?(): Child;
}

export interface StageToolsOptions<Hit> {
  /** The tool on; none, or one without `down`: every press is the canvas's. */
  readonly tool: ReadonlyState<StagePressTool<Hit> | undefined>;
  /** Its mode (its chip's). */
  readonly mode?: ReadonlyState<string | undefined>;
  /** What is at a point, in the app's terms. */
  hit?(at: StagePoint): Hit | undefined | Promise<Hit | undefined>;
}

/** The tools of a stage (`stageTools`), for its `tools`. */
export interface StageTools {
  /** A tool has the press. */
  readonly claimed: ReadonlyState<boolean>;
  /** Space is held over the canvas: a press is the canvas's, whatever the tool. */
  readonly passing: ReadonlyState<boolean>;
  /** Cancels the claim, if a tool has one. */
  cancel(): void;
  /** @internal The tool on: the stage draws what it draws. */
  readonly tool: ReadonlyState<{ draw?(): Child } | undefined>;
  /** @internal The stage's: listens on its canvas's box, in the current scope. */
  attach(box: HTMLElement, stage: HTMLElement): void;
}

/** How far a press moves before it is a drag, not a click (CSS pixels): a mouse or a pen, and a finger. */
const ClickSlopPx = 4;
const TouchSlopPx = 10;
/** Layers whose rows a Space presses, however they were opened. */
const OwnSpace = '[role="menu"], [role="listbox"], [role="dialog"], dialog';
const ModifierKeys = new Set(['Shift', 'Control', 'Alt', 'Meta']);

interface Claimed {
  readonly claim: StageClaim;
  readonly abort: AbortController;
  readonly pointerType: string;
  readonly from: StagePointer;
  last: StagePointer;
  moved: boolean;
  /** The samples not told yet (the slop's, until the first move), and the last one. */
  pending: StageSample[];
  tail: StageSample;
}

const sameKeys = (a: StagePointer, b: StagePointer) =>
  a.shift === b.shift && a.ctrl === b.ctrl && a.alt === b.alt && a.meta === b.meta;

/**
 * A stage's tools by drags (stage §3.4), generic over what a press hits: give it as the stage's `tools`. The stage
 * offers each press on its canvas to the tool on (`down`), in the capture phase; claimed, the canvas gets none of its
 * pointer, mouse or touch events until its release, a cancelled one's too.
 */
export function stageTools<Hit = unknown>(options: StageToolsOptions<Hit>): StageTools {
  const claimed = new State(false);
  const passing = new State(false);
  let cancel = () => {};
  return {
    claimed,
    passing,
    tool: options.tool,
    cancel: () => cancel(),
    attach(box, stage) {
      const scope = requireScope('stageTools');
      const { tool, mode } = options;
      const doc = box.ownerDocument;
      const win: EventTarget = doc.defaultView ?? doc;

      const pointerAt = (
        e: { clientX: number; clientY: number } & Keys,
        r = stage.getBoundingClientRect(),
      ): StagePointer => ({
        x: e.clientX - r.left,
        y: e.clientY - r.top,
        ...keysOf(e),
      });
      /** The event's coalesced positions (none: the event itself), in the stage's terms. */
      const samplesOf = (e: PointerEvent, r: DOMRect, pressure?: number): StageSample[] => {
        const coalesced = e.getCoalescedEvents?.();
        const list: readonly PointerEvent[] = coalesced?.length ? coalesced : [e];
        return list.map((p) => ({
          x: p.clientX - r.left,
          y: p.clientY - r.top,
          time: p.timeStamp,
          pressure: pressure ?? p.pressure,
        }));
      };
      /** A pointer event's move: its point, its time, its samples. */
      const moveOf = (c: Claimed, e: PointerEvent) => {
        const r = stage.getBoundingClientRect();
        // a release presses no more (0): its sample is as hard as the one before, or a stroke would end in a point
        const pressure = e.type === 'pointerup' ? c.tail.pressure : undefined;
        moveTo(c, pointerAt(e, r), e.timeStamp, samplesOf(e, r, pressure));
      };

      // --- Space: the canvas has the press (a tap is the keymap's, at its release)
      let over = false;
      /** Space held: where its press was told, and whether a press came in it. */
      let space: { readonly target: EventTarget; used: boolean } | undefined;
      let replaying = false;
      on<KeyboardEvent>(
        win,
        'keydown',
        (e) => {
          if (ModifierKeys.has(e.key)) return modifiers(e);
          if (e.key !== ' ' || replaying) return;
          if (!space) {
            const target = eventTarget(e);
            if (e.repeat || e.isComposing || e.ctrlKey || e.metaKey || e.altKey || e.shiftKey) return;
            if (!tool.value?.down || !target || !holds(target)) return;
            space = { target, used: claimed.value };
            passing.set(true);
            endHover();
          }
          e.preventDefault();
          e.stopImmediatePropagation();
        },
        { capture: true },
      );
      /**
       * From the canvas itself, or while the pointer is over it from what takes no Space: nothing, or a control a press
       * left the focus on (the button that armed the tool). Never from a field, a menu, or what the keyboard focused.
       */
      const holds = (target: EventTarget) => {
        const el = target instanceof Element ? target : undefined;
        const taking = el?.closest(InteractiveSelector);
        if (taking === box || taking?.contains(box)) return over || taking === box;
        if (!taking) return over || (!!el && box.contains(el));
        return over && !isEditable(el!) && !taking.closest(OwnSpace) && taking !== keyed;
      };
      /** The control the keyboard focused, told as it is: the Space itself makes its focus ring show (`:focus-visible`). */
      let keyed: Element | undefined;
      const focused = (el: Element | null | undefined) => {
        keyed = focusedByKeyboard(el) ? (el!.closest(InteractiveSelector) ?? undefined) : undefined;
      };
      focused(deepActiveElement(doc));
      on<FocusEvent>(win, 'focusin', (e) => focused(eventTarget(e) as Element), { capture: true });
      on<PointerEvent>(
        win,
        'pointerdown',
        (e) => {
          if (keyed?.contains(eventTarget(e) as Node)) keyed = undefined;
        },
        { capture: true, passive: true },
      );
      on<KeyboardEvent>(
        win,
        'keyup',
        (e) => {
          if (ModifierKeys.has(e.key)) return modifiers(e);
          if (e.key !== ' ' || !space) return;
          const { target, used } = space;
          space = undefined;
          // (a button in Firefox is pressed at the key's release, whatever its press was told)
          e.preventDefault();
          passing.set(false);
          if (used) return;
          // a tap: its press told now, to whoever has the key
          replaying = true;
          try {
            const control = target instanceof Element && target.closest(InteractiveSelector);
            const at =
              (target instanceof Node && !target.isConnected) || (control && !control.contains(box)) ? box : target;
            const init = { key: ' ', code: 'Space', bubbles: true, cancelable: true, composed: true };
            at.dispatchEvent(new KeyboardEvent('keydown', init));
          } finally {
            replaying = false;
          }
        },
        { capture: true },
      );
      const letGo = () => {
        space = undefined;
        passing.set(false);
      };
      on(win, 'blur', letGo);

      // --- A claimed press: the canvas gets none of its events until its release
      let current: Claimed | undefined;
      /** The pointer whose events the canvas does not get; -1: none. */
      const guard = pressGuard(box);
      const escape = dragEscape(doc);

      const slopOf = (c: Claimed) => (c.pointerType === 'touch' ? TouchSlopPx : ClickSlopPx);
      // A move's samples (stage §3.4): kept until a move is told, so the slop's come with the first.
      const moveTo = (c: Claimed, at: StagePointer, time: number, samples: readonly StageSample[]) => {
        for (const p of samples) {
          if (p.x === c.tail.x && p.y === c.tail.y && p.pressure === c.tail.pressure) continue;
          c.pending.push(p);
          c.tail = p;
        }
        c.last = at;
        if (!c.moved && Math.hypot(at.x - c.from.x, at.y - c.from.y) <= slopOf(c)) return;
        c.moved = true;
        const move: StageMove = { ...at, time, pressure: c.tail.pressure, samples: c.pending };
        c.pending = [];
        c.claim.move?.(move);
      };
      /** A modifier pressed or let go during the drag: the last move again, with it (no sample: it did not move). */
      const modifiers = (e: KeyboardEvent) => {
        const c = current;
        if (!c?.moved) return;
        const { x, y } = c.last;
        const at = { x, y, ...keysOf(e) };
        if (!sameKeys(at, c.last)) moveTo(c, at, e.timeStamp, []);
      };

      // Before the drag hears it: a second finger has the canvas take both (a pinch is the camera's).
      on<PointerEvent>(
        box,
        'pointerdown',
        (e) => {
          if (current?.pointerType !== 'touch' || e.pointerType !== 'touch' || e.pointerId === guard.kept) return;
          gesture.cancel();
          guard.giveBack();
        },
        { capture: true },
      );
      const gesture = drag<Claimed>(
        box,
        {
          start(e) {
            guard.giveBack();
            const t = tool.value;
            if (space) {
              space.used = true;
              return undefined;
            }
            // another finger, its first the canvas's: the canvas's too
            if (!t?.down || e.isPrimary === false || !(t.buttons ?? [0]).includes(e.button)) return undefined;
            const abort = new AbortController();
            const from = pointerAt(e);
            let hit: { readonly of: Hit | undefined | Promise<Hit | undefined> } | undefined;
            const press: StagePress<Hit> = {
              ...from,
              time: e.timeStamp,
              pressure: e.pressure,
              button: e.button,
              pointerType: e.pointerType,
              signal: abort.signal,
              hit: () => (hit ??= { of: options.hit?.({ x: from.x, y: from.y }) }).of,
            };
            const claim = t.down(press, mode?.value);
            if (!claim) return undefined;
            endHover();
            guard.keep(e.pointerId);
            e.preventDefault();
            e.stopPropagation();
            // the press's own default is not the browser's any more: the focus it would give a canvas that takes keys
            if (box.tabIndex >= 0) box.focus({ preventScroll: true });
            current = {
              claim,
              abort,
              pointerType: e.pointerType,
              from,
              last: from,
              moved: false,
              pending: [],
              tail: { x: from.x, y: from.y, time: e.timeStamp, pressure: e.pressure },
            };
            escape.hold(() => gesture.cancel());
            claimed.set(true);
            return current;
          },
          move(e, c) {
            moveOf(c, e);
          },
          end(c, how, e) {
            current = undefined;
            escape.release();
            if (how === 'up') {
              if (e) moveOf(c, e);
              c.claim.up?.(c.last, !c.moved);
            } else {
              c.abort.abort();
              c.claim.cancel?.();
            }
            claimed.set(false);
          },
        },
        { capture: true },
      );
      cancel = () => gesture.cancel();

      // --- Outside a drag: the tool's hover, once a frame
      let hovering: StagePressTool<Hit> | undefined;
      let hoverAt: PointerEvent | undefined;
      const endHover = () => {
        hoverAt = undefined;
        const t = hovering;
        hovering = undefined;
        t?.hover?.(undefined);
      };
      const hovers = frames(() => {
        const t = tool.value;
        const e = hoverAt;
        hoverAt = undefined;
        if (!t?.hover || !e || current || space) return;
        hovering = t;
        t.hover(pointerAt(e));
      });
      on<PointerEvent>(
        box,
        'pointermove',
        (e) => {
          over = true;
          if (e.buttons !== 0 || e.pointerType === 'touch' || !tool.value?.hover) return;
          hoverAt = e;
          hovers.request();
        },
        { capture: true, passive: true },
      );
      on(box, 'pointerenter', () => (over = true));
      on(box, 'pointerleave', () => {
        over = false;
        endHover();
      });

      // --- Another tool, or another mode: the claim cancelled first
      const changed = () => {
        gesture.cancel();
        if (hovering && hovering !== tool.value) endHover();
      };
      let first = true;
      const followed: Subscription[] = [];
      for (const s of [tool, mode]) if (s) followed.push(s.subscribe(() => void (first || changed())));
      first = false;
      const cursor = new State<string | undefined>(undefined);
      let cursorOf: Subscription | undefined;
      bind(tool, (t) => {
        cursorOf?.unsubscribe();
        cursorOf = undefined;
        // a finger's or a pen's drag is the tool's, never the page's pan (read at its start, so set before it)
        box.style.touchAction = t?.down ? 'none' : '';
        const c = t?.cursor;
        if (isState(c)) cursorOf = (c as ReadonlyState<string | undefined>).subscribe((v) => cursor.set(v));
        else cursor.set(c as string | undefined);
        if (box.tabIndex >= 0) setAttr(box, 'aria-description', t?.keyboard);
      });
      // Space held: the canvas's own cursor
      const drawCursor = () => {
        const c = passing.value ? undefined : cursor.value;
        box.style.cursor = c ?? '';
        setAttr(box, 'data-tool-cursor', !!c);
      };
      followed.push(cursor.subscribe(drawCursor), passing.subscribe(drawCursor));
      scope.onActive((active) => {
        if (active) return;
        letGo();
      });
      scope.onCleanup(() => {
        for (const s of followed) s.unsubscribe();
        cursorOf?.unsubscribe();
        endHover();
        cancel = () => {};
      });
    },
  };
}

interface Keys {
  readonly shiftKey: boolean;
  readonly ctrlKey: boolean;
  readonly altKey: boolean;
  readonly metaKey: boolean;
}
const keysOf = (e: Keys) => ({ shift: e.shiftKey, ctrl: e.ctrlKey, alt: e.altKey, meta: e.metaKey });
