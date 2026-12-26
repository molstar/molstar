/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Where a reader's undo ends in a page (viewer › Hosts › Panels alone, Undo).

import type { StructPlugin } from '@molstar/struct-plugin';

const Pages = new WeakSet<StructPlugin>();

/**
 * What the page itself made (its loads, its code's runs) before the person's first step is no step to undo: ⌘Z never
 * takes away what the page is about. After it, the page's are undone as any. Once a plugin; the viewer's history is
 * another matter, where a person opens and closes structures.
 */
export function undoEndsAtPage(plugin: StructPlugin): void {
  if (Pages.has(plugin)) return;
  Pages.add(plugin);
  const { history } = plugin.models;
  const forget = () => history.forgetOldest((step) => !step.origin.pressed);
  // after the run that made the step has told of it, before anything else runs
  history.steps.subscribe(() => queueMicrotask(forget));
}
