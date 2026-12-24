/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the announcer said, for a test (dom §7): a reader of its regions, never on an app's path.

import { AnnouncerAttribute, type Politeness } from '../dom/announce.js';

/** The announcer's region of `politeness` in `container` (the body, or an open modal), if made. */
export function announcerRegion(
  politeness: Politeness = 'polite',
  container: Element | undefined = typeof document === 'undefined' ? undefined : document.body,
): HTMLElement | undefined {
  for (const c of container?.children ?? [])
    if (c.getAttribute(AnnouncerAttribute) === politeness) return c as HTMLElement;
  return undefined;
}
