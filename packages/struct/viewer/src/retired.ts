/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The views by name (viewer › Composition): the viewer's own there are, those there were and what took each in, and the
// one way from a name to an id, for a viewer and for panels alone.

import type { StructPieceId } from './pieces.js';
import type { StructPartId } from './spec.js';

/** The viewer's own views, by id: what a name leads to where no viewer lists them. */
export const ViewIds = [
  'core.tab.home',
  'core.tab.scene',
  'core.tab.selection',
  'core.tab.snapshots',
  'core.tab.export',
  'core.tab.history',
  'core.tab.settings',
  'core.tab.help',
  'core.card.story',
  'core.top.sequence',
] as const satisfies readonly StructPartId[];

/**
 * Retired parts by their id or name, and the part that took them in (viewer › History and Log: the Log card is
 * History's lower part; viewer › Settings: the canvas card is Settings' first part): a script, a link or a kept layout naming one still opens.
 */
export const RetiredParts: Readonly<Record<string, string>> = {
  'core.card.log': 'core.tab.history',
  log: 'core.tab.history',
  // the canvas settings are Settings' first part (viewer › Settings)
  'core.card.canvas': 'core.tab.settings',
  canvas: 'core.tab.settings',
  // the state tree shows in Scene's place (viewer › State tree)
  'core.page.state-tree': 'core.tab.scene',
  'core.tab.state-tree': 'core.tab.scene',
  'state-tree': 'core.tab.scene',
  // Animation shows in Scene's lower half (viewer › Animation)
  'core.tab.animation': 'core.tab.scene',
  animation: 'core.tab.scene',
};

/** The section a retired part is of the part that took it in, by its id or name: a name that leads to it opens it there. */
const RetiredSections: Readonly<Record<string, string>> = {
  'core.page.state-tree': 'state-tree',
  'core.tab.state-tree': 'state-tree',
  'state-tree': 'state-tree',
  'core.tab.animation': 'animation',
  animation: 'animation',
};

/** The piece that opens what a retired part was: an override that leaves the part out leaves out the piece. */
export const RetiredPieces: Readonly<Record<string, StructPieceId>> = {
  'core.page.state-tree': 'core.scene-toolbar.state-tree',
  'core.tab.state-tree': 'core.scene-toolbar.state-tree',
  'core.tab.animation': 'core.scene-toolbar.animation',
};

/** The section `name` means of the view `id` it was resolved to; none unless it is a retired part's. */
const retiredSection = (name: string, id: string | undefined): string | undefined =>
  name !== id && RetiredParts[name] === id ? RetiredSections[name] : undefined;

/** What a caller's name means: its one view, at the section of it that a retired part is; no one view: all it `may` be. */
export interface ViewNamed {
  readonly view?: string;
  readonly section?: string;
  readonly may: readonly string[];
}

/** What `name` means among `ids` (`partIdsOf`). */
export function viewNamed(name: string, ids: Iterable<string>): ViewNamed {
  const may = partIdsOf(name, ids);
  return may.length === 1 ? { view: may[0], section: retiredSection(name, may[0]), may } : { may };
}

/**
 * The views a caller's name may mean: the part's id, else every part whose last segment it is (`scene` for
 * `core.tab.scene`), else what took in a retired part (`RetiredParts`); one is the view, none or several an error the
 * caller says.
 */
export function partIdsOf(name: string, ids: Iterable<string>): string[] {
  const found: string[] = [];
  // read again for an heir: a map's keys are read once
  const all = [...ids];
  for (const id of all) {
    if (id === name) return [id];
    if (id.slice(id.lastIndexOf('.') + 1) === name) found.push(id);
  }
  const heir = RetiredParts[name];
  return found.length || heir === undefined ? found : partIdsOf(heir, all);
}
