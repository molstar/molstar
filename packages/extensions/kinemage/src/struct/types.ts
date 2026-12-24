/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Kinemage's Struct* shapes (the package's `_spec`): ids the stub, the loaded part and the viewer part share, the
// commands' args and results, the model as the viewer part reads it; no engine code.

import type { ReadonlyState } from '@molstar/core/reactive';
import type { StructFormat } from '@molstar/struct-plugin/load/types';

export const KinemageId = 'kinemage';

/**
 * The format as Struct* lists it: the engine reader's id, name and extension (v5's `KINFormatProvider`), read by the
 * reader's own visuals (`other`: the kinemages' shapes, not the structure presets). Text, never sniffed: by its name.
 */
export const KinFormatInfo: StructFormat = {
  id: 'KIN',
  label: 'Kinemage',
  category: 'other',
  extensions: ['kin'],
  binary: false,
};

/**
 * The kinemage's transformers as session kinds (plugin › Session › Data: `ns.x` is `ns:x`): a session holding one
 * loads the extension first.
 */
export const KinemageSessionKinds = [
  'sb-kinemage:sb-kinemage-parse',
  'sb-kinemage:sb-kinemage-select',
  'sb-kinemage:sb-kinemage-visibility-controller',
  'sb-kinemage:sb-kinemage-shape-points-provider',
  'sb-kinemage:sb-kinemage-shape-lines-provider',
  'sb-kinemage:sb-kinemage-shape-mesh-provider',
  'sb-kinemage:sb-kinemage-shape-spheres-provider',
];

/** The commands (the package's `_spec`, Commands). */
export const KinemageCommandIds = {
  list: 'kinemage.list',
  goToView: 'kinemage.go-to-view',
  nextFrame: 'kinemage.next-frame',
  previousFrame: 'kinemage.previous-frame',
  setFrame: 'kinemage.set-frame',
  setMaster: 'kinemage.set-master',
  setGroup: 'kinemage.set-group',
} as const;

const alias = ['kin', 'molprobity'];
const frames = [...alias, 'animate', 'frame'];
const effect = (e: 'read' | 'view' | 'commit') => e;

/**
 * What the stub lists and the loaded commands say alike (plugin › Commands, Priority and aliases): title, category,
 * effect, icon, aliases.
 */
export const KinemageCommandListing = {
  [KinemageCommandIds.list]: { title: 'List the kinemages', effect: effect('read'), icon: 'list', alias },
  [KinemageCommandIds.goToView]: { title: "Go to a kinemage's view", effect: effect('commit'), icon: 'camera', alias },
  [KinemageCommandIds.nextFrame]: {
    title: 'Next kinemage frame',
    effect: effect('commit'),
    icon: 'step-forward',
    alias: frames,
  },
  [KinemageCommandIds.previousFrame]: {
    title: 'Previous kinemage frame',
    effect: effect('commit'),
    icon: 'step-back',
    alias: frames,
  },
  [KinemageCommandIds.setFrame]: {
    title: 'Show a kinemage frame',
    effect: effect('commit'),
    icon: 'film',
    alias: frames,
  },
  [KinemageCommandIds.setMaster]: {
    title: 'Set a kinemage master',
    effect: effect('commit'),
    icon: 'eye',
    alias: [...alias, 'master'],
  },
  [KinemageCommandIds.setGroup]: {
    title: 'Show or hide a kinemage group',
    effect: effect('commit'),
    icon: 'eye',
    alias: [...alias, 'group', 'subgroup'],
  },
} as const;

export const KinemageCategory = 'Kinemage';

/** The Kinemage rail tab (the package's `_spec`, Viewer part). */
export const KinemageTabId = 'kinemage.tab.kinemage';

/** A kinemage's two frame sequences: its `animate` groups and its `2animate` groups, each shown one at a time. */
export type FrameSequence = 'animate' | '2animate';

/** Which loaded kinemage: its ref, its number (from 1) or its title (any case); absent or empty, the first. */
export interface KinemageArg {
  readonly kinemage?: string;
}

export interface GoToViewArgs extends KinemageArg {
  /** A view by its key (`kinemage.list`'s), its name (any case) or its number (from 1). */
  readonly view: string;
}

export interface StepFrameArgs extends KinemageArg {
  /** Default `animate`. */
  readonly sequence?: FrameSequence;
}

export interface SetFrameArgs extends StepFrameArgs {
  /** A frame by its group's name (any case) or its number (from 1, as text). */
  readonly frame: string;
}

export interface SetMasterArgs extends KinemageArg {
  readonly name: string;
  /** Show what it masters (false: hide it). */
  readonly on: boolean;
}

export interface SetGroupArgs extends KinemageArg {
  /** A group by name, a subgroup as `Group:Subgroup` (or its own name where it is one of its name). */
  readonly name: string;
  readonly visible: boolean;
}

/** A subgroup: `key` is `Group:Subgroup` (a standalone one's its name), what `kinemage.set-group` takes. */
export interface KinemageSubgroupInfo {
  readonly key: string;
  readonly name: string;
  readonly visible: boolean;
  /** False for `nobutton` (and a dominant group's subgroups): v5's panel and KiNG list it not; a command reaches it. */
  readonly listed: boolean;
}

export interface KinemageGroupInfo {
  readonly key: string;
  readonly name: string;
  readonly visible: boolean;
  /** False for `nobutton`: v5's panel and KiNG list it not; a command reaches it. */
  readonly listed: boolean;
  /** A frame of this sequence (an `animate` or `2animate` group). */
  readonly frames?: FrameSequence;
  readonly subgroups: readonly KinemageSubgroupInfo[];
}

export interface KinemageMasterInfo {
  readonly name: string;
  readonly on: boolean;
  /** Something uses it (a list, a point, a group): v5's panel lists only those. */
  readonly listed: boolean;
  readonly indent: boolean;
}

export interface KinemageFramesInfo {
  readonly sequence: FrameSequence;
  /** The frames' groups, in order. */
  readonly groups: readonly string[];
  /** The frame shown, from 0. */
  readonly current: number;
}

export interface KinemageViewInfo {
  readonly key: string;
  readonly name: string;
}

/** A loaded kinemage as `kinemage.list` says it and the panel draws it. */
export interface KinemageInfo {
  /** Its node (the visibility controller): what `kinemage` args take. */
  readonly ref: string;
  /** From 1, in load order. */
  readonly index: number;
  /** Its `@pdbfile`, else its caption's first line, else "Kinemage". */
  readonly title: string;
  readonly views: readonly KinemageViewInfo[];
  /** Its sequences that have frames. */
  readonly frames: readonly KinemageFramesInfo[];
  readonly masters: readonly KinemageMasterInfo[];
  /** Its groups in file order, the frames' among them. */
  readonly groups: readonly KinemageGroupInfo[];
  /** Subgroups of no group. */
  readonly subgroups: readonly KinemageSubgroupInfo[];
}

/** `plugin.models.ext.kinemage` (the loaded part's). */
export interface KinemageModel {
  /** The loaded kinemages, read again at each change of the engine's tree (a load, a removal, a step, its undo). */
  readonly kinemages: ReadonlyState<readonly KinemageInfo[]>;
}

declare module '@molstar/struct-plugin/commands/table' {
  interface StructCommandTable {
    /** The loaded kinemages: their views, frames, masters and groups, what each shows. */
    'kinemage.list': { args: Record<never, never>; result: { kinemages: readonly KinemageInfo[] } };
    /**
     * A kinemage's view: the camera moved to it (no step), the clipping's radius raised first when the view's center
     * is off the scene's (with it, one step).
     */
    'kinemage.go-to-view': { args: GoToViewArgs; result: KinemageViewInfo };
    /** The next frame of a sequence shown (the last wraps to the first), the others hidden: a step. */
    'kinemage.next-frame': { args: StepFrameArgs; result: { frame: string } };
    'kinemage.previous-frame': { args: StepFrameArgs; result: { frame: string } };
    'kinemage.set-frame': { args: SetFrameArgs; result: { frame: string } };
    /** A master on or off: what it masters shown or hidden; a step. */
    'kinemage.set-master': { args: SetMasterArgs; result: void };
    /** A group or subgroup shown or hidden: a step. */
    'kinemage.set-group': { args: SetGroupArgs; result: void };
  }
}
