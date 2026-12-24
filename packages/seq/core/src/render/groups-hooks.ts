/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The track groups' door (_spec/render-tracks.md "Render", Track groups: lazy): the folding, the summary bands and the
// headers' layout (`groups.ts`) and their drawing and hit (`groups-draw.ts`) load the first time a spec holds a
// section with a group, a model waiting for them as for the categorical axes (`withViewKind`), so a section with
// groups is never drawn without them; a folded section's line (`section-line.ts`) is part of it. Why lazy: groups and
// folds are rare; a view without one pays nothing for them.

import type { Node } from '@molstar/core/repr/tree';
import { withViewKind } from '@molstar/seq-core/resolve';
import { holdsGroup } from '@molstar/seq-core/view';

/** The chevron's room before a group's label, px (here: the label column's measure reads it without the chunk). */
export const ChevronPx = 14;
/** The gap between a group's label and its count, px. */
export const CountGapPx = 6;

/** A folded group's quiet count: its tracks ("1 track", "3 tracks") and what its summary leaves out. */
export function groupCount(tracks: number, left = 0): string {
  const n = `${tracks} track${tracks === 1 ? '' : 's'}`;
  return left ? `${n} · +${left} not shown` : n;
}

export const GroupsHooks: {
  /** The folding of a section's groups (`groups.ts`), once landed. */
  fold?: typeof import('./groups.js').foldGroups;
  /** The headers' layout (`groups.ts`), once landed. */
  headers?: typeof import('./groups.js').groupHeaders;
  /** The headers' drawing (`groups-draw.ts`), once landed. */
  draw?: typeof import('./groups-draw.js').drawGroupHeaders;
  /** The headers' hit (`groups-draw.ts`), once landed. */
  hit?: typeof import('./groups-draw.js').hitGroupHeader;
  /** A folded section's band, its header, their drawing and hit (`section-line.ts`, by `groups-draw.ts`), once landed. */
  lineBands?: typeof import('./section-line.js').lineBands;
  line?: typeof import('./section-line.js').sectionLine;
  drawLine?: typeof import('./section-line.js').drawSectionLine;
  hitLine?: typeof import('./section-line.js').hitSectionLine;
} = {};

/** Whether the track groups' chunk is loaded (a folded section is drawn as its line only then). */
export function groupsLoaded(): boolean {
  return GroupsHooks.lineBands !== undefined;
}

/** Loads the track groups' chunk. */
export function loadGroups(): Promise<void> {
  return Promise.all([import('./groups.js'), import('./groups-draw.js')]).then(([g, d]) => {
    GroupsHooks.fold = g.foldGroups;
    GroupsHooks.headers = g.groupHeaders;
    GroupsHooks.draw = d.drawGroupHeaders;
    GroupsHooks.hit = d.hitGroupHeader;
    GroupsHooks.lineBands = d.lineBands;
    GroupsHooks.line = d.sectionLine;
    GroupsHooks.drawLine = d.drawSectionLine;
    GroupsHooks.hitLine = d.hitSectionLine;
  });
}

let registered = false;

/** A section that needs the chunk: one with a group, or one that opens folded to its line. */
export function needsGroups(section: Node): boolean {
  return section.params?.folded === true || holdsGroup(section);
}

/**
 * Registers the chunk with resolve (the tracks layout calls it): loaded when a spec holds a section with a group or a
 * folded one (a host folding a section first loads it, `loadGroups`).
 */
export function registerGroups(): void {
  if (registered) return;
  registered = true;
  withViewKind('section', loadGroups, needsGroups);
}
