/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ViewLayout } from '@molstar/seq-core/render';

/**
 * The section at a page point (a pointer over its label, its tracks or the gaps within), by address (_spec/README.md
 * "Behaviors", The window): a pinned rail's at the frame's foot first (past the sections, or over the foot of a section
 * the frame clips), a ring beside its follower in its square (core's "Render", Section layouts, Beside: a NaN `x`
 * reads none), else the section whose rows hold `y`.
 */
export function sectionAtPoint(layout: ViewLayout, x: number, y: number): string | undefined {
  const sections = layout.sections;
  for (const s of sections) {
    const rs = s.rails;
    for (let i = 0; rs && i < rs.length; i++)
      if (rs[i].pinned && y >= rs[i].top && y < rs[i].bottom) return s.section.address;
  }
  for (const s of sections) {
    const b = s.beside ? s.placement.box : undefined;
    if (b && x >= b.x && x < b.x + b.width && y >= b.y && y < b.y + b.height) return s.section.address;
  }
  for (const s of sections) if (!s.beside && y >= s.y && y < s.y + s.height) return s.section.address;
  return undefined;
}
