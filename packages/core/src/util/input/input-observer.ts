/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Russell Parker <russell@benchling.com>
 * @author Herman Bergwerf <post@hbergwerf.nl>
 */

import { Subject, type Observable } from 'rxjs';
import { Viewport } from '../viewport.js';
import { normalizeWheel } from './normalize-wheel.js';
import type { Ray3D } from '@molstar/core/math/geometry/primitives/ray3d';
import { Vec2 } from '@molstar/core/math/linear-algebra/3d/vec2';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { EPSILON } from '@molstar/core/math/linear-algebra/3d/common';
import { BitFlags } from '../bit-flags.js';
import { clientToLocal, shownScale } from './event-offset.js';
import { noop } from '../index.js';
import { type ClickSlop, DefaultClickSlop, isClickMove } from './click-slop.js';

export { type ClickSlop, type ClickMoveKind, DefaultClickSlop, isClickMove } from './click-slop.js';

export function getButtons(event: MouseEvent | Touch) {
  if (typeof event === 'object') {
    if ('buttons' in event) {
      return event.buttons;
    } else if ('which' in event) {
      const b = (event as any).which; // 'any' to support older browsers
      if (b === 2) {
        return 4;
      } else if (b === 3) {
        return 2;
      } else if (b > 0) {
        return 1 << (b - 1);
      }
    }
  }
  return 0;
}

export function getButton(event: MouseEvent | Touch) {
  if (typeof event === 'object') {
    if ('button' in event) {
      const b = event.button;
      if (b === 1) {
        return 4;
      } else if (b === 2) {
        return 2;
      } else if (b >= 0) {
        return 1 << b;
      }
    }
  }
  return 0;
}

export function getModifiers(event: MouseEvent | Touch): ModifiersKeys {
  return {
    alt: 'altKey' in event ? event.altKey : false,
    shift: 'shiftKey' in event ? event.shiftKey : false,
    control: 'ctrlKey' in event ? event.ctrlKey : false,
    meta: 'metaKey' in event ? event.metaKey : false,
  };
}

export const DefaultInputObserverProps = {
  noScroll: true,
  noMiddleClickScroll: true,
  noContextMenu: true,
  noPinchZoom: true,
  noTextSelect: true,
  preventGestures: false,
  mask: (x: number, y: number) => true,

  pixelScale: 1,
  /** How far a press may move and still be a click (`ClickSlop`, `isClickMove`); `DefaultClickSlop` for what is not given */
  clickSlop: undefined as Partial<ClickSlop> | undefined,
};
export type InputObserverProps = Partial<typeof DefaultInputObserverProps>;

export type ModifiersKeys = {
  shift: boolean;
  alt: boolean;
  control: boolean;
  meta: boolean;
};
export namespace ModifiersKeys {
  export const None: Readonly<ModifiersKeys> = create();

  export function areEqual(a: ModifiersKeys, b: ModifiersKeys) {
    return a.shift === b.shift && a.alt === b.alt && a.control === b.control && a.meta === b.meta;
  }

  export function areNone(a: ModifiersKeys) {
    return areEqual(a, None);
  }

  export function size(a?: ModifiersKeys) {
    if (!a) return 0;
    let ret = 0;
    if (!!a.shift) ret++;
    if (!!a.alt) ret++;
    if (!!a.control) ret++;
    if (!!a.meta) ret++;
    return ret;
  }

  export function create(modifierKeys: Partial<ModifiersKeys> = {}): ModifiersKeys {
    return {
      shift: !!modifierKeys.shift,
      alt: !!modifierKeys.alt,
      control: !!modifierKeys.control,
      meta: !!modifierKeys.meta,
    };
  }
}

export type ButtonsType = BitFlags<ButtonsType.Flag>;

export namespace ButtonsType {
  export const has: (btn: ButtonsType, f: Flag) => boolean = BitFlags.has;
  export const create: (fs: Flag) => ButtonsType = BitFlags.create;

  export enum Flag {
    /** No button or un-initialized */
    None = 0x0,
    /** Primary button (usually left) */
    Primary = 0x1,
    /** Secondary button (usually right) */
    Secondary = 0x2,
    /** Auxilary button (usually middle or mouse wheel button)  */
    Auxilary = 0x4,
    /** 4th button (typically the "Browser Back" button) */
    Forth = 0x8,
    /** 5th button (typically the "Browser Forward" button) */
    Five = 0x10,
    /** Trigger button */
    Trigger = 0x20,
    /** Squeeze button */
    Squeeze = 0x30,
  }
}

export type KeyCode = string;

export type PointerHandedness = 'left' | 'right' | 'none';

type BaseInput = {
  buttons: ButtonsType;
  button: ButtonsType.Flag;
  modifiers: ModifiersKeys;
};

export type DragInput = {
  x: number;
  y: number;
  dx: number;
  dy: number;
  pageX: number;
  pageY: number;
  isStart: boolean;
  useDelta?: boolean;
} & BaseInput;

export type WheelInput = {
  x: number;
  y: number;
  pageX: number;
  pageY: number;
  dx: number;
  dy: number;
  dz: number;
  spinX: number;
  spinY: number;
  /**
   * The spin at a pixel delta's size: a pixel delta (`deltaMode` 0) over 100, the pixels of one notch where a browser
   * sends both; a line, page or legacy event's spin as `spinX`/`spinY`, which round a small pixel delta up to a notch
   */
  pixelSpinX: number;
  pixelSpinY: number;
  /**
   * Whether the wheel is a trackpad's pinch: the event's `ctrlKey` set while no Control key is held (Chrome, Firefox
   * and Edge send a pinch so). `modifiers` stay the held keys, so a pinch reads as a plain wheel to every binding; a
   * reader that treats a pinch apart checks this. A Control key pressed while the page had no focus reads as a pinch
   */
  isPinch?: boolean;
} & BaseInput;

export type ClickInput = {
  x: number;
  y: number;
  pageX: number;
  pageY: number;
  ray?: Ray3D;
  /** When the press ended (`performance.now()`): what is under it may be read later */
  time?: number;
  /** A finger's */
  touch?: true;
} & BaseInput;

export type MoveInput = {
  x: number;
  y: number;
  pageX: number;
  pageY: number;
  ray?: Ray3D;
  movementX?: number;
  movementY?: number;
  inside: boolean;
  // Move is subscribed to window element
  // This indicates that the event originated from the element the InputObserver was created on
  onElement: boolean;
} & BaseInput;

export type PinchInput = {
  isStart: boolean;
  distance: number;
  delta: number;
  fraction: number;
  fractionDelta: number;
  startX: number;
  startY: number;
  centerPageX: number;
  centerPageY: number;
  /** The centre of the two touches in the element's pixels, as `x`, `y` of the other inputs */
  centerX: number;
  centerY: number;
} & BaseInput;

export type GestureInput = {
  scale: number;
  rotation: number;
  deltaScale: number;
  deltaRotation: number;
  isStart?: boolean;
  isEnd?: boolean;
} & BaseInput;

export type KeyInput = {
  key: string;
  code: string;
  modifiers: ModifiersKeys;
  x: number;
  y: number;
  pageX: number;
  pageY: number;
  /** A held key's repeat (`KeyboardEvent.repeat`), not its press. */
  repeat?: true;
  /** The focus was on a container of the element (a stage around a canvas), whose own handlers heard the key first. */
  around?: true;
  /** for overwriting browser shortcuts like `ctrl+s` as needed */
  preventDefault: () => void;
};

export type TrackedPointerInput = {
  handedness: PointerHandedness;
  buttons: ButtonsType;
  x: number;
  y: number;
  dx: number;
  dy: number;
  ray: Ray3D;
  axes?: readonly number[];
};

export type ScreenTouchInput = {
  x: number;
  y: number;
  ray: Ray3D;
};

export const EmptyKeyInput: KeyInput = {
  key: '',
  code: '',
  modifiers: ModifiersKeys.None,
  x: -1,
  y: -1,
  pageX: -1,
  pageY: -1,
  preventDefault: noop,
};

export type ResizeInput = {};

enum DraggingState {
  Stopped = 0,
  Started = 1,
  Moving = 2,
}

type PointerEvent = {
  clientX: number;
  clientY: number;
  pageX: number;
  pageY: number;
  movementX?: number;
  movementY?: number;
  target: EventTarget | null;
  composedPath?: () => EventTarget[];

  preventDefault?: () => void;
};

/** The innermost target of an event; inside a shadow root `event.target` is retargeted to the host. */
function originalTarget(ev: { target: EventTarget | null; composedPath?: () => EventTarget[] }): EventTarget | null {
  return ev.composedPath?.()[0] ?? ev.target;
}

type GestureEvent = {
  scale: number;
  rotation: number;
} & MouseEvent;

interface InputObserver {
  noScroll: boolean;
  noContextMenu: boolean;
  /** Its click slop (`DefaultClickSlop` unless given in its props or set) */
  clickSlop: ClickSlop;

  readonly width: number;
  readonly height: number;
  readonly pixelRatio: number;
  readonly pointerLock: boolean;

  readonly drag: Observable<DragInput>;
  // Equivalent to mouseUp and touchEnd
  readonly interactionEnd: Observable<undefined>;
  readonly wheel: Observable<WheelInput>;
  readonly pinch: Observable<PinchInput>;
  readonly gesture: Observable<GestureInput>;
  readonly click: Observable<ClickInput>;
  readonly move: Observable<MoveInput>;
  readonly leave: Observable<undefined>;
  readonly enter: Observable<undefined>;
  readonly resize: Observable<ResizeInput>;
  readonly modifiers: Observable<ModifiersKeys>;
  readonly key: Observable<KeyInput>;
  readonly keyUp: Observable<KeyInput>;
  readonly keyDown: Observable<KeyInput>;
  readonly lock: Observable<boolean>;
  readonly trackedPointers: Observable<TrackedPointerInput[]>;

  setPixelScale: (pixelScale: number) => void;
  updateTrackedPointers: (trackedPointers: TrackedPointerInput[]) => void;
  updateScreenTouches: (screenTouches: ScreenTouchInput[]) => void;
  requestPointerLock: (viewport: Viewport) => void;
  exitPointerLock: () => void;
  /** Moves the listeners to `element` (e.g. a canvas replacing the observed one), the subjects stay the same */
  setElement: (element: Element) => void;
  dispose: () => void;
}

function createEvents() {
  return {
    drag: new Subject<DragInput>(),
    interactionEnd: new Subject<undefined>(),
    click: new Subject<ClickInput>(),
    move: new Subject<MoveInput>(),
    wheel: new Subject<WheelInput>(),
    pinch: new Subject<PinchInput>(),
    gesture: new Subject<GestureInput>(),
    resize: new Subject<ResizeInput>(),
    leave: new Subject<undefined>(),
    enter: new Subject<undefined>(),
    modifiers: new Subject<ModifiersKeys>(),
    key: new Subject<KeyInput>(),
    keyUp: new Subject<KeyInput>(),
    keyDown: new Subject<KeyInput>(),
    lock: new Subject<boolean>(),
    trackedPointers: new Subject<TrackedPointerInput[]>(),
  };
}

const AllowedNonPrintableKeys = ['Backspace', 'Delete'];

namespace InputObserver {
  export function create(props: InputObserverProps = {}): InputObserver {
    const { noScroll, noContextMenu, clickSlop } = { ...DefaultInputObserverProps, ...props };
    return {
      noScroll,
      noContextMenu,
      clickSlop: { ...DefaultClickSlop, ...clickSlop },
      pointerLock: false,

      width: 0,
      height: 0,
      pixelRatio: 1,

      ...createEvents(),

      setPixelScale: noop,
      updateTrackedPointers: noop,
      updateScreenTouches: noop,
      requestPointerLock: noop,
      exitPointerLock: noop,
      setElement: noop,
      dispose: noop,
    };
  }

  export function fromElement(_element: Element, props: InputObserverProps = {}): InputObserver {
    let element = _element;
    let { noScroll, noMiddleClickScroll, noContextMenu, noPinchZoom, noTextSelect, mask, pixelScale, preventGestures } =
      { ...DefaultInputObserverProps, ...props };
    let clickSlop: ClickSlop = { ...DefaultClickSlop, ...props.clickSlop };

    let width = element.clientWidth * pixelRatio();
    let height = element.clientHeight * pixelRatio();

    let isLocked = false;
    let lockedViewport = Viewport();

    const pointerDown = Vec2();
    const pointerStart = Vec2();
    const pointerEnd = Vec2();
    const pointerDelta = Vec2();
    const rectSize = Vec2();
    /** The element's shown scale by axis, as of the last point read (`event-offset.ts`). */
    const shown = Vec2.create(1, 1);
    const onScreen = Vec2();
    const modifierKeys: ModifiersKeys = {
      shift: false,
      alt: false,
      control: false,
      meta: false,
    };
    const position = {
      x: -1,
      y: -1,
      pageX: -1,
      pageY: -1,
    };

    function pixelRatio() {
      return window.devicePixelRatio * pixelScale;
    }

    function getModifierKeys(): ModifiersKeys {
      return { ...modifierKeys };
    }

    function getKeyOnElement(event: Event): boolean {
      const target = originalTarget(event);
      return target === document.body || target === element;
    }

    /**
     * The focus on a container of the element itself (a stage that takes it at a press on its canvas), so on nothing
     * that types or has keys of its own; a key its handlers took is theirs
     */
    function getKeyAround(event: Event): boolean {
      const target = originalTarget(event);
      return (
        !event.defaultPrevented &&
        target instanceof HTMLElement &&
        target !== element &&
        target !== document.body &&
        target.contains(element) &&
        !target.isContentEditable
      );
    }

    /**
     * The keys `keyDown` reported and `keyUp` has not, by `code` (a key's `key` changes with Shift between its press and
     * its release), with the `key` each was pressed as (_spec/README.md "Keys held and let go").
     */
    const heldKeys = new Map<string, string>();

    let dragging: DraggingState = DraggingState.Stopped;
    let disposed = false;
    let buttons = ButtonsType.create(ButtonsType.Flag.None);
    let button = ButtonsType.Flag.None;
    let isInside = false;
    let hasMoved = false;

    let resizeObserver: ResizeObserver | undefined;
    if (typeof window.ResizeObserver !== 'undefined') {
      resizeObserver = new window.ResizeObserver(onResize);
    }

    const events = createEvents();
    const {
      drag,
      interactionEnd,
      wheel,
      pinch,
      gesture,
      click,
      move,
      leave,
      enter,
      resize,
      modifiers,
      key,
      keyUp,
      keyDown,
      lock,
      trackedPointers,
    } = events;

    attach();

    function attach() {
      attachElement();

      // for dragging to work outside canvas bounds,
      // mouse move/up events have to be added to a parent, i.e. window
      window.addEventListener('mousemove', onMouseMove as any, false);
      window.addEventListener('mouseup', onMouseUp as any, false);

      // reset buttons and modifier keys state when browser window looses focus
      window.addEventListener('blur', handleBlur);
      window.addEventListener('keyup', handleKeyUp as EventListener, false);
      window.addEventListener('keydown', handleKeyDown as EventListener, false);
      window.addEventListener('keypress', handleKeyPress as EventListener, false);

      document.addEventListener('pointerlockchange', onPointerLockChange, false);
      document.addEventListener('pointerlockerror', onPointerLockError, false);

      if (resizeObserver == null) {
        window.addEventListener('resize', onResize, false);
      }
    }

    function attachElement() {
      element.addEventListener('contextmenu', onContextMenu as any, false);

      element.addEventListener('wheel', onMouseWheel as any, false);
      element.addEventListener('mousedown', onMouseDown as any, false);

      element.addEventListener('touchstart', onTouchStart as any, false);
      element.addEventListener('touchmove', onTouchMove as any, false);
      element.addEventListener('touchend', onTouchEnd as any, false);

      element.addEventListener('gesturechange', onGestureChange as any, false);
      element.addEventListener('gesturestart', onGestureStart as any, false);
      element.addEventListener('gestureend', onGestureEnd as any, false);

      resizeObserver?.observe(element.parentElement!);
    }

    function detachElement() {
      element.removeEventListener('contextmenu', onContextMenu as any, false);

      element.removeEventListener('wheel', onMouseWheel as any, false);
      element.removeEventListener('mousedown', onMouseDown as any, false);

      element.removeEventListener('touchstart', onTouchStart as any, false);
      element.removeEventListener('touchmove', onTouchMove as any, false);
      element.removeEventListener('touchend', onTouchEnd as any, false);

      element.removeEventListener('gesturechange', onGestureChange as any, false);
      element.removeEventListener('gesturestart', onGestureStart as any, false);
      element.removeEventListener('gestureend', onGestureEnd as any, false);

      if (element.parentElement) resizeObserver?.unobserve(element.parentElement);
    }

    function setElement(e: Element) {
      if (disposed || e === element) return;
      detachElement();
      element = e;
      attachElement();
    }

    function dispose() {
      if (disposed) return;
      disposed = true;
      heldKeys.clear();

      detachElement();
      window.removeEventListener('mousemove', onMouseMove as any, false);
      window.removeEventListener('mouseup', onMouseUp as any, false);

      window.removeEventListener('blur', handleBlur);
      window.removeEventListener('keyup', handleKeyUp as EventListener, false);
      window.removeEventListener('keydown', handleKeyDown as EventListener, false);
      window.removeEventListener('keypress', handleKeyPress as EventListener, false);

      document.removeEventListener('pointerlockchange', onPointerLockChange, false);
      document.removeEventListener('pointerlockerror', onPointerLockError, false);

      cross.remove();

      if (resizeObserver != null) {
        resizeObserver.disconnect();
      } else {
        window.removeEventListener('resize', onResize, false);
      }
    }

    function onPointerLockChange() {
      if (element.ownerDocument.pointerLockElement === element) {
        isLocked = true;
      } else {
        isLocked = false;
      }
      toggleCross(isLocked);
      lock.next(isLocked);
    }

    function onPointerLockError() {
      console.error('Unable to use Pointer Lock API');
      isLocked = false;
      toggleCross(isLocked);
      lock.next(isLocked);
    }

    function onContextMenu(event: MouseEvent) {
      if (!mask(event.clientX, event.clientY)) return;

      if (noContextMenu) {
        event.preventDefault();
      }
    }

    function updateModifierKeys(event: MouseEvent | WheelEvent | TouchEvent) {
      modifierKeys.alt = event.altKey;
      modifierKeys.shift = event.shiftKey;
      modifierKeys.control = event.ctrlKey;
      modifierKeys.meta = event.metaKey;
    }

    function handleBlur() {
      // every held key let go: its keyup goes to the window that lost the focus, never here
      if (heldKeys.size) {
        const held = [...heldKeys];
        heldKeys.clear();
        for (const [code, key] of held)
          keyUp.next({ key, code, modifiers: { ...ModifiersKeys.None }, ...position, preventDefault: noop });
      }
      if (buttons || modifierKeys.shift || modifierKeys.alt || modifierKeys.meta || modifierKeys.control) {
        buttons = 0 as ButtonsType;
        modifierKeys.shift = modifierKeys.alt = modifierKeys.control = modifierKeys.meta = false;
      }
    }

    function handleKeyDown(event: KeyboardEvent) {
      let changed = false;
      if (!modifierKeys.alt && event.altKey) {
        changed = true;
        modifierKeys.alt = true;
      }
      if (!modifierKeys.shift && event.shiftKey) {
        changed = true;
        modifierKeys.shift = true;
      }
      if (!modifierKeys.control && event.ctrlKey) {
        changed = true;
        modifierKeys.control = true;
      }
      if (!modifierKeys.meta && event.metaKey) {
        changed = true;
        modifierKeys.meta = true;
      }

      if (changed && isInside) modifiers.next(getModifierKeys());

      const around = isInside && getKeyAround(event);
      if (isInside && (around || getKeyOnElement(event))) {
        heldKeys.set(event.code, event.key);
        keyDown.next({
          key: event.key,
          code: event.code,
          modifiers: getModifierKeys(),
          ...position,
          ...(event.repeat ? { repeat: true as const } : {}),
          ...(around ? { around: true as const } : {}),
          preventDefault: () => event.preventDefault(),
        });
      }
    }

    function handleKeyUp(event: KeyboardEvent) {
      let changed = false;

      if (modifierKeys.alt && !event.altKey) {
        changed = true;
        modifierKeys.alt = false;
      }
      if (modifierKeys.shift && !event.shiftKey) {
        changed = true;
        modifierKeys.shift = false;
      }
      if (modifierKeys.control && !event.ctrlKey) {
        changed = true;
        modifierKeys.control = false;
      }
      if (modifierKeys.meta && !event.metaKey) {
        changed = true;
        modifierKeys.meta = false;
      }

      if (changed && isInside) modifiers.next(getModifierKeys());

      if (AllowedNonPrintableKeys.includes(event.key)) handleKeyPress(event);

      // a held key is let go wherever it is let go (a field that took the focus meanwhile), else on the body or the element
      if (heldKeys.delete(event.code) || (getKeyOnElement(event) && isInside)) {
        keyUp.next({
          key: event.key,
          code: event.code,
          modifiers: getModifierKeys(),
          ...position,
          preventDefault: () => event.preventDefault(),
        });
      }
    }

    function handleKeyPress(event: KeyboardEvent) {
      if (!getKeyOnElement(event) || !isInside) return;

      key.next({
        key: event.key,
        code: event.code,
        modifiers: getModifierKeys(),
        ...position,
        preventDefault: () => event.preventDefault(),
      });
    }

    const trackedPointerState = {
      primary: {
        prev: undefined as TrackedPointerInput | undefined,
        down: Vec2(),
        end: Vec2(),
        axes: [] as readonly number[],
      },
      secondary: {
        prev: undefined as TrackedPointerInput | undefined,
        down: Vec2(),
        end: Vec2(),
        axes: [] as readonly number[],
      },
      distance: -1,
    };

    function buttonUp(flag: ButtonsType.Flag, buttons: ButtonsType, prevButtons?: ButtonsType) {
      const pressed = ButtonsType.has(buttons, flag);
      const prevPressed = prevButtons ? ButtonsType.has(prevButtons, flag) : false;
      return prevPressed && !pressed;
    }

    function handleTrackedPointer(trackedPointer: TrackedPointerInput, isSecondary: boolean) {
      const { x, y, dx, dy, ray, buttons, axes } = trackedPointer;
      const [pageX, pageY] = [x, y];
      const modifiers = ModifiersKeys.create();
      const useDelta = true;

      const state = isSecondary ? trackedPointerState.secondary : trackedPointerState.primary;
      const { prev } = state;

      if (buttons === ButtonsType.Flag.Secondary) {
        move.next({
          x,
          y,
          pageX,
          pageY,
          buttons: ButtonsType.Flag.None,
          button: ButtonsType.Flag.None,
          modifiers,
          inside: true,
          onElement: true,
          ray,
        });
      } else if (prev?.buttons === ButtonsType.Flag.Secondary) {
        leave.next(undefined);
      }

      const pressed = ButtonsType.has(buttons, ButtonsType.Flag.Primary);
      const prevPressed = prev ? ButtonsType.has(prev.buttons, ButtonsType.Flag.Primary) : false;

      if (prevPressed && !pressed) {
        Vec2.set(state.end, x, y);
        if (isClickMove('xr', Vec2.distance(state.end, state.down), clickSlop)) {
          click.next({
            x,
            y,
            pageX,
            pageY,
            buttons: ButtonsType.Flag.Trigger,
            button: ButtonsType.Flag.Trigger,
            modifiers,
            ray,
          });
        }
        interactionEnd.next(undefined);
      }

      if (pressed) {
        const isStart = !prevPressed;
        drag.next({
          x,
          y,
          dx,
          dy,
          pageX,
          pageY,
          buttons: ButtonsType.Flag.Trigger,
          button: ButtonsType.Flag.Trigger,
          modifiers,
          isStart,
          useDelta,
        });
        if (isStart) {
          Vec2.set(state.down, x, y);
        }
      }

      const keyValue = { x: 0, y: 0, pageX: 0, pageY: 0, modifiers, preventDefault: () => {} };

      if (buttonUp(ButtonsType.Flag.Forth, buttons, prev?.buttons)) {
        const forth = isSecondary ? 'GamepadX' : 'GamepadA';
        keyUp.next({ ...keyValue, code: forth, key: forth });
      }

      if (buttonUp(ButtonsType.Flag.Five, buttons, prev?.buttons)) {
        const five = isSecondary ? 'GamepadY' : 'GamepadB';
        keyUp.next({ ...keyValue, code: five, key: five });
      }

      if (axes) {
        if (axes[2] < 0) {
          keyDown.next({ ...keyValue, code: 'GamepadLeft', key: 'GamepadLeft' });
          keyUp.next({ ...keyValue, code: 'GamepadRight', key: 'GamepadRight' });
        } else if (axes[2] > 0) {
          keyDown.next({ ...keyValue, code: 'GamepadRight', key: 'GamepadRight' });
          keyUp.next({ ...keyValue, code: 'GamepadLeft', key: 'GamepadLeft' });
        } else if (axes[2] !== state.axes[2]) {
          keyUp.next({ ...keyValue, code: 'GamepadLeft', key: 'GamepadLeft' });
          keyUp.next({ ...keyValue, code: 'GamepadRight', key: 'GamepadRight' });
        }

        if (axes[3] < 0) {
          keyDown.next({ ...keyValue, code: 'GamepadUp', key: 'GamepadUp' });
          keyUp.next({ ...keyValue, code: 'GamepadDown', key: 'GamepadDown' });
        } else if (axes[3] > 0) {
          keyDown.next({ ...keyValue, code: 'GamepadDown', key: 'GamepadDown' });
          keyUp.next({ ...keyValue, code: 'GamepadUp', key: 'GamepadUp' });
        } else if (axes[3] !== state.axes[3]) {
          keyUp.next({ ...keyValue, code: 'GamepadUp', key: 'GamepadUp' });
          keyUp.next({ ...keyValue, code: 'GamepadDown', key: 'GamepadDown' });
        }
      }
      state.axes = axes || [];
      state.prev = trackedPointer;
    }

    function handleTrackedPointerGesture(
      primary: TrackedPointerInput,
      left: TrackedPointerInput,
      button: ButtonsType.Flag,
    ) {
      const d = Vec3.distance(primary.ray.origin, left.ray.origin);

      if (trackedPointerState.distance > 0) {
        const f = d / trackedPointerState.distance;
        gesture.next({
          scale: f,
          rotation: 0,
          deltaScale: 0,
          deltaRotation: 0,
          buttons: button,
          button,
          modifiers: getModifierKeys(),
        });
      }

      trackedPointerState.distance = d;
    }

    function handleTrackedPointers(trackedPointers: TrackedPointerInput[]) {
      let primary: TrackedPointerInput | undefined;
      let secondary: TrackedPointerInput | undefined;

      for (const tp of trackedPointers) {
        if (tp.handedness === 'right') {
          primary = tp;
        } else if (tp.handedness === 'left') {
          secondary = tp;
        }
      }

      if (!primary && secondary) {
        primary = secondary;
        secondary = undefined;
      }

      if (primary?.buttons === ButtonsType.Flag.Primary && secondary?.buttons === ButtonsType.Flag.Primary) {
        handleTrackedPointerGesture(primary, secondary, ButtonsType.Flag.Trigger);
      } else if (primary?.buttons === ButtonsType.Flag.Secondary && secondary?.buttons === ButtonsType.Flag.Secondary) {
        handleTrackedPointerGesture(primary, secondary, ButtonsType.Flag.Squeeze);
      } else {
        if (trackedPointerState.distance === -1) {
          if (primary) handleTrackedPointer(primary, false);
          if (secondary) handleTrackedPointer(secondary, true);
        }
        // end gesture only if all button are released
        if (!primary?.buttons && !secondary?.buttons) {
          trackedPointerState.distance = -1;
        }
      }
    }

    let screenTouchPrev: ScreenTouchInput | undefined = undefined;
    let screenTouchStart: ScreenTouchInput | undefined = undefined;
    let screenTouchDistance = -1;

    function handleScreenTouches(screenTouches: ScreenTouchInput[]) {
      if (screenTouches.length === 2) {
        const a = Vec2.fromObj(screenTouches[0]);
        const b = Vec2.fromObj(screenTouches[1]);
        const d = Vec2.distance(a, b);
        const button = ButtonsType.Flag.Trigger;

        if (screenTouchDistance > 0) {
          const f = d / screenTouchDistance;
          gesture.next({
            scale: f,
            rotation: 0,
            deltaScale: 0,
            deltaRotation: 0,
            buttons: button,
            button,
            modifiers: getModifierKeys(),
          });
        }

        screenTouchDistance = d;
        screenTouchPrev = undefined;
        return;
      }

      screenTouchDistance = -1;

      const t = screenTouches[0];
      if (!t) {
        if (screenTouchStart && screenTouchPrev) {
          const a = Vec2.fromObj(screenTouchStart);
          const b = Vec2.fromObj(screenTouchPrev);
          if (Vec2.distance(a, b) < 10) {
            const [x, y] = a;
            const [pageX, pageY] = [x, y];
            const modifiers = ModifiersKeys.create();
            const button = ButtonsType.Flag.Trigger;
            const { ray } = screenTouchStart;

            click.next({ x, y, pageX, pageY, buttons: button, button, modifiers, ray });
          }
          interactionEnd.next(undefined);
        }
        screenTouchPrev = undefined;
        screenTouchStart = undefined;
        return;
      }

      const p = Vec2.fromObj(t);
      const [x, y] = p;
      const [pageX, pageY] = [x, y];
      const modifiers = ModifiersKeys.create();
      const button = ButtonsType.Flag.Trigger;
      const useDelta = true;
      const isStart = screenTouchPrev === undefined;

      const dx = screenTouchPrev ? x - screenTouchPrev.x : 0;
      const dy = screenTouchPrev ? y - screenTouchPrev.y : 0;
      screenTouchPrev = t;
      if (isStart) screenTouchStart = t;

      drag.next({ x, y, dx, dy, pageX, pageY, buttons: button, button, modifiers, isStart, useDelta });
    }

    function getCenterTouch(ev: TouchEvent): PointerEvent {
      const t0 = ev.touches[0];
      const t1 = ev.touches[1];
      return {
        clientX: (t0.clientX + t1.clientX) / 2,
        clientY: (t0.clientY + t1.clientY) / 2,
        pageX: (t0.pageX + t1.pageX) / 2,
        pageY: (t0.pageY + t1.pageY) / 2,
        target: ev.target,
      };
    }

    function getTouchDistance(ev: TouchEvent) {
      const dx = (ev.touches[0].pageX - ev.touches[1].pageX) / shown[0];
      const dy = (ev.touches[0].pageY - ev.touches[1].pageY) / shown[1];
      return Math.sqrt(dx * dx + dy * dy);
    }

    let singleTouchDistance = -1;
    let lastSingleTouch: Touch | undefined = undefined;
    const singleTouchPosition = Vec2(),
      singleTouchTmp = Vec2();

    function updateSingleTouchDistance(ev: TouchEvent) {
      if (singleTouchDistance < 0) return;

      // a click slop's distance: in screen px
      Vec2.set(singleTouchTmp, ev.touches[0].pageX, ev.touches[0].pageY);
      singleTouchDistance += Vec2.distance(singleTouchPosition, singleTouchTmp);
      Vec2.copy(singleTouchPosition, singleTouchTmp);
    }

    const firstTouchStart = Vec2();
    const pinchCenter = Vec2();
    let firstTouchStartSet = false;
    let initialTouchDistance = 0,
      lastTouchFraction = 1;

    function onTouchStart(ev: TouchEvent) {
      ev.preventDefault();

      lastSingleTouch = undefined;
      singleTouchDistance = -1;
      if (ev.touches.length === 1) {
        buttons = button = ButtonsType.Flag.Primary;

        singleTouchDistance = 0;
        Vec2.set(singleTouchPosition, ev.touches[0].pageX, ev.touches[0].pageY);
        lastSingleTouch = ev.touches[0];

        onPointerDown(ev.touches[0]);
        Vec2.copy(firstTouchStart, pointerStart);
        firstTouchStartSet = true;
      } else if (ev.touches.length === 2) {
        buttons = ButtonsType.Flag.Secondary | ButtonsType.Flag.Auxilary;
        button = ButtonsType.Flag.Secondary;
        updateModifierKeys(ev);

        lastTouchFraction = 1;
        const { pageX: centerPageX, pageY: centerPageY } = getPagePosition(getCenterTouch(ev));
        const [centerX, centerY] = eventOffset(pinchCenter, getCenterTouch(ev));
        initialTouchDistance = getTouchDistance(ev);
        if (!firstTouchStartSet) {
          eventOffset(firstTouchStart, getCenterTouch(ev));
          firstTouchStartSet = true;
        }

        pinch.next({
          isStart: true,
          distance: initialTouchDistance,
          delta: 0,
          fraction: lastTouchFraction,
          fractionDelta: 0,
          startX: firstTouchStart[0],
          startY: firstTouchStart[1],
          centerPageX,
          centerPageY,
          centerX,
          centerY,
          buttons,
          button,
          modifiers: getModifierKeys(),
        });
      } else if (ev.touches.length === 3) {
        buttons = button = ButtonsType.Flag.Forth;
        onPointerDown(getCenterTouch(ev));
      }
    }

    function onTouchEnd(ev: TouchEvent) {
      endDrag();

      if (lastSingleTouch && isClickMove('touch', singleTouchDistance, clickSlop)) {
        const t = lastSingleTouch;
        if (!mask(t.clientX, t.clientY)) return;

        eventOffset(singleTouchTmp, t);
        const { pageX, pageY } = getPagePosition(t);
        const [x, y] = singleTouchTmp;

        const time = performance.now();
        click.next({ x, y, pageX, pageY, buttons, button, modifiers: getModifierKeys(), time, touch: true });
      }
      lastSingleTouch = undefined;
      firstTouchStartSet = false;
    }

    function onTouchMove(ev: TouchEvent) {
      button = ButtonsType.Flag.None;

      if (noPinchZoom) {
        ev.preventDefault();
        ev.stopPropagation();
        if ((ev as any).originalEvent) {
          (ev as any).originalEvent.preventDefault();
          (ev as any).originalEvent.stopPropagation();
        }
      }

      lastSingleTouch = undefined;
      if (ev.touches.length === 1) {
        buttons = ButtonsType.Flag.Primary;
        lastSingleTouch = ev.touches[0];
        updateSingleTouchDistance(ev);
        onPointerMove(ev.touches[0]);
      } else if (ev.touches.length === 2) {
        buttons = ButtonsType.Flag.Secondary | ButtonsType.Flag.Auxilary;
        button = ButtonsType.Flag.Secondary;
        updateModifierKeys(ev);

        const { pageX: centerPageX, pageY: centerPageY } = getPagePosition(getCenterTouch(ev));
        const [centerX, centerY] = eventOffset(pinchCenter, getCenterTouch(ev));
        const distance = getTouchDistance(ev);
        const delta = initialTouchDistance - distance;
        const fraction = initialTouchDistance / distance;
        const fractionDelta = fraction - lastTouchFraction;
        lastTouchFraction = fraction;

        pinch.next({
          isStart: false,
          distance,
          delta,
          fraction,
          fractionDelta,
          startX: firstTouchStart[0],
          startY: firstTouchStart[1],
          centerPageX,
          centerPageY,
          centerX,
          centerY,
          buttons,
          button,
          modifiers: getModifierKeys(),
        });
      } else if (ev.touches.length === 3) {
        buttons = ButtonsType.Flag.Forth;
        onPointerMove(getCenterTouch(ev));
      }
    }

    function onMouseDown(ev: MouseEvent) {
      singleTouchDistance = -1;
      updateModifierKeys(ev);
      buttons = getButtons(ev);
      button = getButton(ev);
      if (noMiddleClickScroll && buttons === ButtonsType.Flag.Auxilary) {
        ev.preventDefault;
      }
      onPointerDown(ev);
    }

    function onMouseMove(ev: MouseEvent) {
      updateModifierKeys(ev);
      buttons = getButtons(ev);
      button = ButtonsType.Flag.None;
      onPointerMove(ev);
    }

    function onMouseUp(ev: MouseEvent) {
      updateModifierKeys(ev);
      buttons = getButtons(ev);
      button = getButton(ev);
      onPointerUp(ev);
      endDrag();
    }

    function endDrag() {
      interactionEnd.next(void 0);
    }

    function onPointerDown(ev: PointerEvent) {
      if (!mask(ev.clientX, ev.clientY)) return;

      eventOffset(pointerStart, ev);
      Vec2.copy(pointerDown, pointerStart);

      hasMoved = false;
      if (insideBounds(pointerStart)) {
        dragging = DraggingState.Started;
      }
    }

    /** Whether the press, let go now, is a click: a finger's by the length of its path, as `onTouchEnd` */
    function isClickNow() {
      return singleTouchDistance >= 0
        ? isClickMove('touch', singleTouchDistance, clickSlop)
        : isClickMove('pointer', screenDistance(pointerEnd, pointerDown), clickSlop);
    }

    /** The distance of two local points as the screen shows it: a click slop is a hand's, not the element's. */
    function screenDistance(a: Vec2, b: Vec2) {
      return Math.hypot((a[0] - b[0]) * shown[0], (a[1] - b[1]) * shown[1]);
    }

    function onPointerUp(ev: PointerEvent) {
      dragging = DraggingState.Stopped;
      if (!mask(ev.clientX, ev.clientY)) return;

      eventOffset(pointerEnd, ev);
      if (!hasMoved && isClickMove('pointer', screenDistance(pointerEnd, pointerDown), clickSlop)) {
        const { pageX, pageY } = getPagePosition(ev);
        const [x, y] = pointerEnd;

        click.next({ x, y, pageX, pageY, buttons, button, modifiers: getModifierKeys(), time: performance.now() });
      }
      hasMoved = false;
    }

    function onPointerMove(ev: PointerEvent) {
      eventOffset(pointerEnd, ev);
      const { pageX, pageY } = getPagePosition(ev);
      const [x, y] = pointerEnd;
      const movementX = ev.movementX === undefined ? undefined : ev.movementX / shown[0];
      const movementY = ev.movementY === undefined ? undefined : ev.movementY / shown[1];

      const inside = insideBounds(pointerEnd) && mask(ev.clientX, ev.clientY);
      if (isInside && !inside) {
        leave.next(void 0);
      } else if (!isInside && inside) {
        enter.next(void 0);
      }
      isInside = inside;

      position.x = x;
      position.y = y;
      position.pageX = pageX;
      position.pageY = pageY;

      move.next({
        x,
        y,
        pageX,
        pageY,
        movementX,
        movementY,
        buttons,
        button,
        modifiers: getModifierKeys(),
        inside,
        onElement: originalTarget(ev) === element,
      });

      if (dragging === DraggingState.Stopped) return;

      if (noTextSelect) {
        ev.preventDefault?.();
      }

      Vec2.div(pointerDelta, Vec2.sub(pointerDelta, pointerEnd, pointerStart), getClientSize(rectSize));
      if (Vec2.magnitude(pointerDelta) < EPSILON) return;

      const isStart = dragging === DraggingState.Started;
      if (isStart && !mask(ev.clientX, ev.clientY)) return;

      // a press is no drag until it can be no click: one that slipped a pixel turns nothing
      if (isStart && isClickNow()) return;
      hasMoved = true;

      const [dx, dy] = pointerDelta;
      drag.next({ x, y, dx, dy, pageX, pageY, buttons, button, modifiers: getModifierKeys(), isStart });

      Vec2.copy(pointerStart, pointerEnd);
      dragging = DraggingState.Moving;
    }

    function onMouseWheel(ev: WheelEvent) {
      if (!mask(ev.clientX, ev.clientY)) return;

      eventOffset(pointerEnd, ev);
      const { pageX, pageY } = getPagePosition(ev);
      const [x, y] = pointerEnd;

      if (noScroll) {
        ev.preventDefault();
      }

      const normalized = normalizeWheel(ev);
      buttons = button = ButtonsType.Flag.Auxilary;

      if (normalized.dx || normalized.dy || normalized.dz) {
        const modifiers = getModifierKeys();
        const isPinch = ev.ctrlKey && !modifiers.control;
        wheel.next({ x, y, pageX, pageY, ...normalized, buttons, button, modifiers, isPinch });
      }
    }

    function tryPreventGesture(ev: GestureEvent) {
      // console.log(ev, preventGestures);
      if (!preventGestures) return;
      ev.preventDefault();
      ev.stopImmediatePropagation?.();
      ev.stopPropagation?.();
    }

    let prevGestureScale = 0,
      prevGestureRotation = 0;

    function onGestureStart(ev: GestureEvent) {
      tryPreventGesture(ev);
      prevGestureScale = ev.scale;
      prevGestureRotation = ev.rotation;
      gesture.next({
        scale: ev.scale,
        rotation: ev.rotation,
        deltaRotation: 0,
        deltaScale: 0,
        isStart: true,
        buttons,
        button,
        modifiers: getModifierKeys(),
      });
    }

    function gestureDelta(ev: GestureEvent, isEnd?: boolean) {
      gesture.next({
        scale: ev.scale,
        rotation: ev.rotation,
        deltaRotation: prevGestureRotation - ev.rotation,
        deltaScale: prevGestureScale - ev.scale,
        isEnd,
        buttons,
        button,
        modifiers: getModifierKeys(),
      });
      prevGestureRotation = ev.rotation;
      prevGestureScale = ev.scale;
    }

    function onGestureChange(ev: GestureEvent) {
      tryPreventGesture(ev);
      gestureDelta(ev);
    }

    function onGestureEnd(ev: GestureEvent) {
      tryPreventGesture(ev);
      gestureDelta(ev, true);
    }

    function onResize() {
      width = element.clientWidth * pixelRatio();
      height = element.clientHeight * pixelRatio();
      resize.next({});
    }

    function insideBounds(pos: Vec2) {
      if (element instanceof Window || element instanceof Document || element === document.body) {
        return true;
      } else {
        const rect = element.getBoundingClientRect();
        const { offsetWidth, offsetHeight } = element as HTMLElement;
        return (
          pos[0] >= 0 &&
          pos[1] >= 0 &&
          pos[0] < rect.width / shownScale(rect.width, offsetWidth) &&
          pos[1] < rect.height / shownScale(rect.height, offsetHeight)
        );
      }
    }

    function getClientSize(out: Vec2) {
      out[0] = element.clientWidth;
      out[1] = element.clientHeight;
      return out;
    }

    function eventOffset(out: Vec2, ev: { clientX: number; clientY: number }) {
      width = element.clientWidth * pixelRatio();
      height = element.clientHeight * pixelRatio();

      if (isLocked) {
        // the scale alone: the movements under a lock are screen px
        clientToLocal(onScreen, element, 0, 0, shown);
        const pr = pixelRatio();
        out[0] = (lockedViewport.x + lockedViewport.width / 2) / pr;
        out[1] = (height - (lockedViewport.y + lockedViewport.height / 2)) / pr;
      } else {
        clientToLocal(out, element, ev.clientX || 0, ev.clientY || 0, shown);
      }
      return out;
    }

    function getPagePosition(ev: { pageX: number; pageY: number }) {
      if (isLocked) {
        return {
          pageX: Math.round(window.innerWidth / 2) + lockedViewport.x,
          pageY: Math.round(window.innerHeight / 2) + lockedViewport.y,
        };
      } else {
        return {
          pageX: ev.pageX,
          pageY: ev.pageY,
        };
      }
    }

    const crossWidth = 30;
    const cross = addCross();

    function addCross() {
      const cross = document.createElement('div');

      const b = '30%';
      const t = '10%';
      const c = `#000 ${b}, #0000 0 calc(100% - ${b}), #000 0`;
      const vline = `linear-gradient(0deg, ${c}) 50%/${t} 100% no-repeat`;
      const hline = `linear-gradient(90deg, ${c}) 50%/100% ${t} no-repeat`;
      const cdot = 'radial-gradient(circle at 50%, #000 5%, #0000 5%)';
      Object.assign(cross.style, {
        width: `${crossWidth}px`,
        aspectRatio: 1,
        background: `${vline}, ${hline}, ${cdot}`,
        display: 'none',
        zIndex: 1000,
        position: 'absolute',
        mixBlendMode: 'difference',
        filter: 'invert(1)',
      });

      element.parentElement?.appendChild(cross);

      return cross;
    }

    function toggleCross(value: boolean) {
      cross.style.display = value ? 'block' : 'none';
      if (value) {
        const pr = pixelRatio();
        const offsetX = (lockedViewport.x + lockedViewport.width / 2) / pr;
        const offsetY = (lockedViewport.y + lockedViewport.height / 2) / pr;
        cross.style.width = `${crossWidth}px`;
        cross.style.left = `calc(${offsetX}px - ${crossWidth / 2}px)`;
        cross.style.bottom = `calc(${offsetY}px - ${crossWidth / 2}px)`;
      }
    }

    return {
      get noScroll() {
        return noScroll;
      },
      set noScroll(value: boolean) {
        noScroll = value;
      },
      get noContextMenu() {
        return noContextMenu;
      },
      set noContextMenu(value: boolean) {
        noContextMenu = value;
      },
      get clickSlop() {
        return clickSlop;
      },
      set clickSlop(value: ClickSlop) {
        clickSlop = { ...value };
      },

      get width() {
        return width;
      },
      get height() {
        return height;
      },
      get pixelRatio() {
        return pixelRatio();
      },
      get pointerLock() {
        return isLocked;
      },

      ...events,

      setPixelScale: (value: number) => {
        pixelScale = value;
        width = element.clientWidth * pixelRatio();
        height = element.clientHeight * pixelRatio();
      },

      updateTrackedPointers: (input: TrackedPointerInput[]) => {
        handleTrackedPointers(input);
        trackedPointers.next(input);
      },

      updateScreenTouches: (input: ScreenTouchInput[]) => {
        handleScreenTouches(input);
      },

      requestPointerLock: (viewport: Viewport) => {
        lockedViewport = viewport;
        if (!isLocked) {
          element.requestPointerLock();
        }
      },
      exitPointerLock: () => {
        if (isLocked) {
          element.ownerDocument.exitPointerLock();
        }
      },
      setElement,
      dispose,
    };
  }
}

export { InputObserver, normalizeWheel };
