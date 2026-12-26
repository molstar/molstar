/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the platform's events are to the viewer's input (`input.ts`).

/** The modifier keys of an event, and where it is. */
export interface KeyState {
  readonly shiftKey?: boolean;
  readonly metaKey?: boolean;
  readonly ctrlKey?: boolean;
  readonly altKey?: boolean;
  /** The pointer's kind (a pointer event's): `touch` widens a window's hit. */
  readonly pointerType?: string;
}

/** A click's state: its count (`detail`: 2 for the second click of a double-click). */
export interface ClickState extends KeyState {
  readonly detail?: number;
}

/** How far a pointer moves before a press is a drag, not a click (CSS px). */
export const DragSlop = 3;

export interface WheelState extends KeyState {
  readonly deltaX: number;
  readonly deltaY: number;
  /** 0: pixels, 1: lines, 2: pages. */
  readonly deltaMode?: number;
}
