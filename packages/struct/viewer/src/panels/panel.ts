/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a panel is to whatever it is in (viewer › Hosts › Panels alone, A record): one record a panel, a file each, read by
// the viewer and by a page's own element. This file brings no view.

import type { ReadonlyState } from '@molstar/core/reactive';
import { importWords, type StructPlugin } from '@molstar/struct-plugin';
import type { IconRef } from '@molstar/ui/components/icon/icon';
import type { SectionSource } from '@molstar/ui/shell/section-list';
import { fail } from '../part-check.js';
import type { ResolvedPlaces } from '../places.js';
import { PiecePlaces, type Pieces, type StructPieceId } from '../pieces.js';
import { meant } from '../shape.js';
import type { SharedModels } from '../shared-models.js';
import type {
  PanelViewRenderer,
  PlaceContribution,
  SectionPlace,
  StructPanelContext,
  StructUiHost,
  StructViewerSpec,
  ViewSurroundings,
} from '../spec.js';

/** What a built-in panel reads of what it is in: the viewer, or a page's own host. */
export interface PanelHost extends StructUiHost {
  /** The fields its record names (`PanelRecord.spec`). */
  readonly spec: Pick<StructViewerSpec, 'export' | 'selection' | 'busy'>;
  readonly places: ResolvedPlaces;
  readonly shared: SharedModels;
  /** Whether a half of a panel (`halfOf`) is in an element of its own now; none in a viewer, which has it elsewhere. */
  readonly apart?: (id: string) => ReadonlyState<boolean>;
}

export interface PanelContext extends StructPanelContext {
  readonly viewer: PanelHost;
  /** The sections added to it, and which are open. */
  readonly shell: SectionSource;
  readonly around: ViewSurroundings;
}

/** A feature of the plugin a panel is nothing without. */
export interface PanelNeed {
  /** Its name, as a plugin's spec composes it. */
  readonly feature: string;
  there(plugin: StructPlugin): boolean;
}

/** What a panel is, its view aside. */
export interface PanelFacts {
  readonly id: string;
  readonly label: string;
  readonly icon: IconRef;
  /** It takes the height it is given and scrolls its own parts; else what it is in scrolls it. */
  readonly fill?: boolean;
  /** A landmark of the page, by its label. */
  readonly region: boolean;
  /** The panel it is a half of: mounted, that one draws the rest only. */
  readonly halfOf?: string;
  /** The places whose parts it draws. */
  readonly places: readonly PlaceContribution['place'][];
  /** The parts of those places that are the viewer's own, with no view of theirs: a page's panels have them too. */
  readonly parts?: readonly PlaceContribution[];
  /** What the ids of its pieces start with (viewer › Composition, Pieces). */
  readonly pieces: readonly string[];
  /** Its own sections as `view.open` names them, each with the piece that leaves it out (none: it is always there). */
  readonly sections: Readonly<Record<string, StructPieceId | undefined>>;
  /** The place of the sections added to it. */
  readonly added?: SectionPlace;
  readonly needs: readonly PanelNeed[];
  /** The fields of a viewer's spec it reads. */
  readonly spec: readonly (keyof StructViewerSpec)[];
  /** The models it keeps in `shared`, by id: another panel finds them. */
  readonly shared: readonly string[];
  /** Its sections that are not there, for what is not composed; `alone`: in a page (a viewer's may say whose one is). */
  uncomposed?(plugin: StructPlugin, alone: boolean): readonly StructPieceId[];
}

export interface PanelRecord extends PanelFacts {
  /** Its view, its code a chunk where the panel mounts alone; none: the line of the answers. */
  readonly view?: PanelViewRenderer<PanelContext>;
}

/** Whether `id` is a piece of one of these panels. */
export const isPieceOf = (panels: readonly PanelFacts[], id: string): id is StructPieceId =>
  id in PiecePlaces && panels.some((p) => p.pieces.some((head) => id.startsWith(head)));

/** Whether a panel has its own section `name` as the overrides leave it; one it does not list is the view's to say. */
export function hasSection(panel: PanelFacts | undefined, name: string, pieces: Pieces): boolean {
  const piece = panel && Object.hasOwn(panel.sections, name) ? panel.sections[name] : undefined;
  return piece === undefined || !pieces.out(piece);
}

/** The sections of a panel by name: its own left, then those added. */
export const sectionNames = (
  panel: PanelFacts,
  { pieces, sections }: Pick<ResolvedPlaces, 'pieces' | 'sections'>,
): readonly string[] => [
  ...Object.keys(panel.sections).filter((name) => hasSection(panel, name, pieces)),
  ...sections.flatMap((s) => (s.place === panel.added ? [s.id] : [])),
];

/** Why a panel has no such section, the nearest one it has named; none for a view with no record. */
export function sectionWhy(
  panel: PanelFacts | undefined,
  name: string,
  places: Pick<ResolvedPlaces, 'pieces' | 'sections'>,
): string | undefined {
  if (!panel) return undefined;
  const names = sectionNames(panel, places);
  if (names.includes(name)) return undefined;
  const known = names.length ? `; it has ${names.join(', ')}` : '';
  return `'${panel.id}' has no section '${name}'${known}${meant(name, names)}`;
}

/** Whether the plugin has all a panel needs. */
export const isComposed = (panel: PanelFacts, plugin: StructPlugin): boolean =>
  panel.needs.every((n) => n.there(plugin));

/** Refuses a panel whose feature the page has not composed, with what to add. */
export function checkNeeds(panel: PanelFacts, plugin: StructPlugin): void {
  const lacks = panel.needs.filter((n) => !n.there(plugin)).map((n) => n.feature);
  if (!lacks.length) return;
  const list = lacks.join(', ');
  fail(
    'struct.viewer.not-composed',
    `'${panel.id}' needs ${list}, which the plugin has not: ${importWords(list, '@molstar/struct-plugin/default')}, and in the plugin's spec features: [...MinimalStructPluginSpec().features, ${list}]`,
    panel.id,
  );
}
