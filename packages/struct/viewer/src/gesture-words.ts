/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The words a gesture says in the status line (viewer › Status): a gesture that is several runs (a parent's eye over
// its children) names what the person pressed, once, instead of each run's own message. Set by the part that makes
// the gesture while it runs, read by the status bridge for the runs that carry it.

import type { StructPlugin } from '@molstar/struct-plugin';

const Words = new WeakMap<StructPlugin, Map<string, string>>();

/** The status line's words for the runs of `gesture`, until the returned function is called. */
export function sayGesture(plugin: StructPlugin, gesture: string, text: string): () => void {
  let words = Words.get(plugin);
  if (!words) Words.set(plugin, (words = new Map()));
  words.set(gesture, text);
  return () => void words.delete(gesture);
}

/** The words set for `gesture`, if any. */
export function gestureWords(plugin: StructPlugin, gesture: string): string | undefined {
  return Words.get(plugin)?.get(gesture);
}
