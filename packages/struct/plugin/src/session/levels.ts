/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The plugin's own levels the session saves and opens (plugin › Session, Levels): a feature's document state beside
// the engine's (the camera's named views, the sequence bands), given by its feature as the looks are. Apart from the
// session's own modules so a feature gives one without loading the session's code (it is lazy).

import type { PluginContext } from '@molstar/plugin/context';
import type { SessionLevel } from './types.js';

/** One item of a level: its id (a structure's ref when `refs`), its value (plain data). */
export interface SessionLevelItem {
  readonly id: string;
  readonly value: unknown;
}

/** A level the session keeps: its node kind, its items' kind and param, and what a save must include for it. */
export interface SessionLevelPart {
  readonly kind: string;
  readonly item: string;
  readonly param: string;
  /** Saved when a save includes this level. */
  readonly include: SessionLevel;
  /** Its ids are engine refs: written as session ids, read back as the opened refs. */
  readonly refs?: boolean;
  read(): readonly SessionLevelItem[];
  /** The opened session's items (none: the level emptied). */
  apply(items: readonly SessionLevelItem[]): void;
}

const Parts = new WeakMap<PluginContext, SessionLevelPart[]>();

/** A feature gives a level the session saves and opens; the returned function takes it back. */
export function provideSessionLevel(engine: PluginContext, part: SessionLevelPart): () => void {
  let parts = Parts.get(engine);
  if (!parts) Parts.set(engine, (parts = []));
  parts.push(part);
  return () => {
    const i = parts!.indexOf(part);
    if (i >= 0) parts!.splice(i, 1);
  };
}

export function sessionLevelsOf(engine: PluginContext): readonly SessionLevelPart[] {
  return Parts.get(engine) ?? [];
}
