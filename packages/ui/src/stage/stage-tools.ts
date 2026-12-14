/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { isState, type ReadonlyState, State, type Subscription } from '@molstar/core/reactive';
import {
  bind,
  DomHost,
  drag,
  dragEscape,
  eventTarget,
  frames,
  InteractiveSelector,
  type MaybeReactive,
  on,
  requireScope,
  setAttr,
} from '../dom/index.js';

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

/** A press on the canvas, as a tool is offered it. */
export interface StagePress<Hit = unknown> extends StagePointer {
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
  /** The pointer moved, past the click's slop; also as a modifier is pressed or let go during the drag. */
  move?(at: StagePointer): void;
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
  /** @internal The stage's: listens on its canvas's box, in the current scope. */
  attach(box: HTMLElement, stage: HTMLElement): void;
}

/** How far a press moves before it is a drag, not a click (CSS pixels): a mouse or a pen, and a finger. */
const ClickSlopPx = 4;
const TouchSlopPx = 10;
const ModifierKeys = new Set(['Shift', 'Control', 'Alt', 'Meta']);

interface Claimed {
  readonly claim: StageClaim;
  readonly abort: AbortController;
  readonly pointerType: string;
  readonly from: StagePointer;
  last: StagePointer;
  moved: boolean;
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
    cancel: () => cancel(),
    attach(box, stage) {
      const scope = requireScope('stageTools');
      const { tool, mode } = options;
      const doc = box.ownerDocument;
      const win: EventTarget = doc.defaultView ?? doc;

      const pointerAt = (e: { clientX: number; clientY: number } & Keys): StagePointer => {
        const r = stage.getBoundingClientRect();
        return { x: e.clientX - r.left, y: e.clientY - r.top, ...keysOf(e) };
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
      /** From the canvas itself, or from nothing that takes keys while the pointer is over it. */
      const holds = (target: EventTarget) => {
        const el = target instanceof Element ? target : undefined;
        const taking = el?.closest(InteractiveSelector);
        if (taking === box || taking?.contains(box)) return over || taking === box;
        return !taking && (over || (!!el && box.contains(el)));
      };
      on<KeyboardEvent>(
        win,
        'keyup',
        (e) => {
          if (ModifierKeys.has(e.key)) return modifiers(e);
          if (e.key !== ' ' || !space) return;
          const { target, used } = space;
          space = undefined;
          passing.set(false);
          if (used) return;
          // a tap: its press told now, to whoever has the key
          replaying = true;
          try {
            const at = target instanceof Node && !target.isConnected ? box : target;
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
      let kept = -1;
      let ending: unknown;
      const giveBack = () => {
        if (ending !== undefined) DomHost.clearTimeout(ending);
        ending = undefined;
        kept = -1;
      };
      const escape = dragEscape(doc);

      const slopOf = (c: Claimed) => (c.pointerType === 'touch' ? TouchSlopPx : ClickSlopPx);
      const moveTo = (c: Claimed, at: StagePointer) => {
        c.last = at;
        if (!c.moved && Math.hypot(at.x - c.from.x, at.y - c.from.y) <= slopOf(c)) return;
        c.moved = true;
        c.claim.move?.(at);
      };
      /** A modifier pressed or let go during the drag: the last move again, with it. */
      const modifiers = (e: KeyboardEvent) => {
        const c = current;
        if (!c?.moved) return;
        const at = { ...c.last, ...keysOf(e) };
        if (!sameKeys(at, c.last)) moveTo(c, at);
      };

      // Before the drag hears it: a second finger has the canvas take both (a pinch is the camera's).
      on<PointerEvent>(
        box,
        'pointerdown',
        (e) => {
          if (current?.pointerType !== 'touch' || e.pointerType !== 'touch' || e.pointerId === kept) return;
          gesture.cancel();
          giveBack();
        },
        { capture: true },
      );
      const gesture = drag<Claimed>(
        box,
        {
          start(e) {
            giveBack();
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
              button: e.button,
              pointerType: e.pointerType,
              signal: abort.signal,
              hit: () => (hit ??= { of: options.hit?.({ x: from.x, y: from.y }) }).of,
            };
            const claim = t.down(press, mode?.value);
            if (!claim) return undefined;
            endHover();
            kept = e.pointerId;
            e.preventDefault();
            e.stopPropagation();
            // the press's own default is not the browser's any more: the focus it would give a canvas that takes keys
            if (box.tabIndex >= 0) box.focus({ preventScroll: true });
            current = { claim, abort, pointerType: e.pointerType, from, last: from, moved: false };
            escape.hold(() => gesture.cancel());
            claimed.set(true);
            return current;
          },
          move(e, c) {
            moveTo(c, pointerAt(e));
          },
          end(c, how, e) {
            current = undefined;
            escape.release();
            if (how === 'up') {
              if (e) moveTo(c, pointerAt(e));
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

      const keep = (e: Event) => {
        if (kept < 0) return;
        // a release lost (a mouse moving with no button): the canvas's again
        if (e.type === 'pointermove' && !current) {
          const p = e as PointerEvent;
          if (p.pointerId === kept && p.buttons === 0 && p.pointerType === 'mouse') return giveBack();
        }
        if ('pointerId' in e && e.type.startsWith('pointer') && e.pointerId !== kept) return;
        if (e.cancelable && !e.type.startsWith('pointer')) e.preventDefault();
        e.stopPropagation();
      };
      for (const type of [
        'pointermove',
        'pointerup',
        'pointercancel',
        'mousedown',
        'touchstart',
        'touchmove',
        'touchend',
        'touchcancel',
        'click',
        'auxclick',
        'dblclick',
        'contextmenu',
      ])
        on(box, type, keep, { capture: true, passive: false });
      // a canvas follows its drag on the window
      for (const type of ['mousemove', 'mouseup'])
        on(
          win,
          type,
          (e) => {
            if (kept >= 0) e.stopImmediatePropagation();
          },
          { capture: true },
        );
      // its release: what the browser sends for it (the touch's end, a mouse's, a click) comes in the same task
      for (const type of ['pointerup', 'pointercancel'])
        on<PointerEvent>(
          win,
          type,
          (e) => {
            if (e.pointerId === kept) ending ??= DomHost.setTimeout(giveBack, 0);
          },
          { capture: true },
        );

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
        giveBack();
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
