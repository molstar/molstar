/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `plugin.events` beside the models: an event for every occurrence, a state where it has a current value; observe-only,
// behavior through bindings. Follows the events design (with the interaction design's surfaces and the reporting design's log).

import type { Observable } from '@molstar/core/reactive';
import type { Loci } from './engine.js';
import type { InteractionSurface } from './interaction.js';
import type { StructIssue, StructLogEntry, StructResult } from './reporting.js';
import type { StructOrigin } from './security.js';
import type { Ref, Target } from './target.js';

export interface ModifierKeys {
  shift: boolean;
  alt: boolean;
  control: boolean;
  meta: boolean;
}

export interface HoverEvent {
  surface: InteractionSurface;
  /** Serializable: the structure's ref and an address. */
  target: Target | undefined;
  /** The hover label's text (the label providers' lines, joined). */
  label: string;
  /** The view a canvas event came from ('main' in v6). */
  viewId?: string;
  modifiers: ModifierKeys;
  buttons: number;
  button: number;
  /** Where on the page, when from a pointer. */
  page?: readonly [x: number, y: number];
  /** The engine's Loci for this target, made on request (not stored). */
  loci(): Loci;
}

export interface ClickEvent extends HoverEvent {
  /** 2: the second click of a double click. */
  count: 1 | 2;
  /** The command the binding ran, if any. */
  command: string | undefined;
}

export interface DragEvent extends HoverEvent {
  phase: 'start' | 'move' | 'end';
}

export interface KeyEvent {
  key: string;
  modifiers: ModifierKeys;
  /** The keymap scope that received it. */
  scope: string;
}

export interface CommandRunEvent {
  /** The run's id: a task's `run` names it. */
  run: number;
  id: string;
  args: object;
  origin: StructOrigin;
  result: StructResult;
  durationMs: number;
}

export interface LoadEvent {
  /** Who asked: a behavior's runs on it carry it. */
  origin: StructOrigin;
  /** The scene was empty before it. */
  first: boolean;
  /** It set the camera itself (a session, a MolViewSpec file with a camera). */
  camera: boolean;
  made: readonly { ref: Ref; kind: string }[];
  skipped: readonly { what: string; reason: string }[];
  issues: readonly StructIssue[];
}

export interface RemovedEvent {
  removed: readonly { ref: Ref; kind: string }[];
}

export interface SessionEvent {
  kind: 'opened' | 'saved' | 'cleared';
  issues: readonly StructIssue[];
}

export interface HistoryEvent {
  kind: 'committed' | 'undone' | 'redone';
  label: string;
}

export interface SnapshotEvent {
  kind: 'applied' | 'transition-started' | 'transition-ended';
  key: string;
}

export interface FrameEvent {
  viewId: string;
  time: number;
}

export interface CanvasEvent {
  kind: 'attached' | 'detached' | 'resized' | 'context-lost' | 'context-restored';
  viewId: string;
}

/** `plugin.events`: read-only streams (`subscribe`, `pipe`); `dispose()` completes them. */
export interface StructEvents {
  readonly hover: Observable<HoverEvent>;
  readonly click: Observable<ClickEvent>;
  /** A drag the canvas did not claim. */
  readonly drag: Observable<DragEvent>;
  /** Keys the plugin's scope received and no binding took. */
  readonly key: Observable<KeyEvent>;
  readonly command: Observable<CommandRunEvent>;
  readonly loaded: Observable<LoadEvent>;
  readonly removed: Observable<RemovedEvent>;
  readonly session: Observable<SessionEvent>;
  readonly history: Observable<HistoryEvent>;
  readonly snapshot: Observable<SnapshotEvent>;
  readonly issue: Observable<StructIssue>;
  readonly log: Observable<StructLogEntry>;
  /** Only while observed. */
  readonly frame: Observable<FrameEvent>;
  readonly canvas: Observable<CanvasEvent>;
  /** Extensions' events, under their id. */
  readonly ext: Readonly<Record<string, Readonly<Record<string, Observable<unknown>>>>>;
}

export type StructEventKind = Exclude<keyof StructEvents, 'ext'>;
export type EventOf<K extends StructEventKind> = StructEvents[K] extends Observable<infer T> ? T : never;

/** `plugin.on`'s filter: a `filter` and a `listen` in one call. */
export interface EventFilter {
  surface?: InteractionSurface;
  button?: number;
  modifiers?: Partial<ModifierKeys>;
}

/** An extension's declared event (`StructFeature.events`). */
export interface EventDeclaration {
  title: string;
  description?: string;
}

/** `plugin.models.drag`, `plugin.models.input`. */
export interface InputState {
  modifiers: ModifierKeys;
  buttons: number;
}
