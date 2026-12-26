/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The row of Scene's tree (viewer › Scene › Tree).

import type { Ref, SceneNodeKind } from '@molstar/struct-plugin';
import type { RecentFocus } from './scene-focus.js';
import type { OtherItem } from './scene-other.js';

/** The groups under a structure, in their order; `frames`: a particle list's frame row (viewer › Particles). */
export type SceneGroup = 'trajectory' | 'entities' | 'sequence' | 'components' | 'other' | 'frames';
/** The root sections after the structures, in their order. */
export type SceneSection = 'volumes' | 'particles' | 'shapes' | 'measurements' | 'focus';

/** One row of the flat list the tree draws: kept by key, so a row keeps its element (its parts follow the plugin). */
export interface SceneRow {
  /** `density`: a structure's Density row (viewer › Volume › Rows), its node's id while streaming is on. */
  readonly type:
    | 'node'
    | 'group'
    | 'section'
    | 'show-all'
    | 'loading'
    | 'focus'
    | 'density'
    | 'place'
    | 'load'
    | 'load-ended';
  readonly key: string;
  readonly level: number;
  /** It opens (it has children, or may: a lazy group). */
  readonly expandable: boolean;
  /** A node's id and kind (a node row, a match). */
  readonly id?: Ref;
  readonly kind?: SceneNodeKind;
  readonly group?: SceneGroup;
  readonly section?: SceneSection;
  /** The structure a group row is under. */
  readonly structure?: Ref;
  /** Show all: the list's key and its length. */
  readonly list?: string;
  readonly count?: number;
  /** The row after a list shown in full: Show fewer, back to its first few. */
  readonly fewer?: boolean;
  /** A Focus row (viewer › Scene › Focus): what is focused, the Recent fold, a recent focus. */
  readonly focus?: 'current' | 'recent-fold' | 'recent';
  readonly recent?: RecentFocus;
  /** An extension's row of the Other group (viewer › Scene › Other rows), or its lazy part's placeholder. */
  readonly place?: OtherItem;
  /** A load on its way or failed (`plugin.models.loads`, viewer › Scene › Tree, Loads), or the place one left: its id. */
  readonly load?: number;
}
