/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `plugin.events` (plugin › Events): an event for every occurrence, read-only streams over the behavior registry's
// delivery; the pointer events carry a serializable `Target` and make the engine's `Loci` on request. The kinds are
// `StructEventTable`'s: each area adds its own where it emits them (`declare module`), and `plugin.events` has a stream
// for each.

import type { Observable } from '@molstar/core/reactive';
import type { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { EventOf, ModifierKeys, StructEventKind } from '../behaviors/types.js';
import type { StructIssue, StructLogEntry } from '../reporting/log.js';
import type { PickedPlace } from '../selection/place.js';
import type { Target } from '../selection/types.js';

/** A surface: 'canvas', 'scene', 'sequence', 'selection', 'command', or an extension's by its id ('pae'). */
export type InteractionSurface = 'canvas' | 'scene' | 'sequence' | 'selection' | 'command' | (string & {});

export interface HoverEvent {
  readonly surface: InteractionSurface;
  /** Serializable: the structure's ref and an address (made when read). */
  readonly target: Target | undefined;
  /**
   * The hover label's text: the label lines as plain text, one a line (made when read). Empty where the composition has
   * no hover feature, which makes the labels (`MinimalStructPluginSpec`): `target` and `loci()` still say what it is.
   */
  readonly label: string;
  /** The view a canvas event came from ('main' in v6). */
  readonly viewId?: string;
  readonly modifiers: ModifierKeys;
  readonly buttons: number;
  readonly button: number;
  /** Where on the page, when from a pointer. */
  readonly page?: readonly [x: number, y: number];
  /** The engine's Loci of the target, made on request (not stored); empty with no target. */
  loci(): StructureElement.Loci | undefined;
  /**
   * Where it is as plain data, in the author's numbers and in the file's (plugin › Targets › Places): down to the atom
   * under the pointer, whatever level is picked. Made on request; none on nothing. `plugin.targets.place` reads it back.
   */
  place(): PickedPlace | undefined;
}

export interface ClickEvent extends HoverEvent {
  /** 2: the second click of a double click. */
  readonly count: 1 | 2;
  /** The command its binding ran, if any (the first, if several behaviors took it). */
  readonly command: string | undefined;
  /** Nothing was there: no atoms, nor a volume or a shape (those have no `target` either). */
  readonly onNothing: boolean;
}

export interface DragEvent extends HoverEvent {
  readonly phase: 'start' | 'move' | 'end';
}

export interface KeyEvent {
  readonly key: string;
  readonly modifiers: ModifierKeys;
  /** The keymap scope that received it. */
  readonly scope: string;
}

export interface FrameEvent {
  readonly viewId: string;
  readonly time: number;
}

export interface CanvasEvent {
  readonly kind: 'attached' | 'detached' | 'resized' | 'context-lost' | 'context-restored';
  readonly viewId: string;
}

declare module '../behaviors/types.js' {
  interface StructEventTable {
    /** Each move onto a new target, and each leave (from every surface). */
    readonly hover: HoverEvent;
    /** After the bindings ran: `command` says what ran. */
    readonly click: ClickEvent;
    /** A drag the canvas did not claim. */
    readonly drag: DragEvent;
    /** Keys the plugin's scope received and no key behavior took. */
    readonly key: KeyEvent;
    /** Each issue as it is reported (`plugin.issues` holds the open's). */
    readonly issue: StructIssue;
    /** Each log line. */
    readonly log: StructLogEntry;
    /** After a frame drew, only while observed. */
    readonly frame: FrameEvent;
    /** A view attached or detached; its canvas resized, its context lost or restored. */
    readonly canvas: CanvasEvent;
  }
}

/** `plugin.events`: a read-only stream per kind (`subscribe`, `pipe`); `dispose()` completes them. */
export type StructEvents = { readonly [K in StructEventKind]: Observable<EventOf<K>> } & {
  /** Extensions' events, under their id (`ext.<id>.<name>` for a behavior's trigger). */
  readonly ext: Readonly<Record<string, Readonly<Record<string, Observable<unknown>>>>>;
};

/** `plugin.on`'s filter: a `filter` and a `listen` in one call; each field checked where the event has it. */
export interface EventFilter {
  readonly surface?: InteractionSurface;
  readonly button?: number;
  readonly modifiers?: Partial<ModifierKeys>;
}

/** `plugin.on(kind, fn, filter?)`: returns the unlisten. */
export type StructOn = <K extends StructEventKind>(
  kind: K,
  fn: (e: EventOf<K>) => void,
  filter?: EventFilter,
) => () => void;
