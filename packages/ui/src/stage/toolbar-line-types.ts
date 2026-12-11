/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ReadonlyState } from '@molstar/core/reactive';
import type { IconRef } from '../components/icon/icon.js';
import type { ToolbarItem, ToolbarMenuRow } from '../components/toolbar/toolbar.js';
import type { Items } from '../contribution-list.js';
import type { Child } from '../dom/index.js';
import type { ToolChipProps } from './stage.js';
import type { StageModel } from './stage-model.js';

// The toolbar line's types (stage §3.2): its tools, options, view items, activity and subject as an app gives them, its
// labels and its props (`ToolbarLine`, `toolbar-line.tsx`).

/** A tool of the line: a toggle of the tool group, the active one pressed. */
export interface ToolbarLineTool {
  readonly id: string;
  readonly icon: IconRef;
  /** Its name and tooltip. */
  readonly title: string;
  /** Why it cannot run now: greyed with this as its reason (still in the arrows' order); none, it can. */
  readonly refused?: string | ReadonlyState<string | undefined>;
}

/** A group of tools: drawn between separators; folded into the one menu, a section under its label. */
export interface LineToolGroup {
  readonly id: string;
  readonly label: string;
  readonly tools: readonly ToolbarLineTool[];
}

/** A field of the options segment (the active tool's, or the app's while no tool is on). */
export interface ToolbarLineOption {
  readonly id: string;
  /** Its width on the line (px), declared: the fit reads it, never measures it. */
  readonly width: number;
  /** The field on the line. */
  readonly view: () => Child;
  /** The field as a menu row, under the segment's ⋯ and in the one menu (built as the menu opens). */
  readonly row: () => ToolbarMenuRow;
  /** Higher yields later (default `LinePriority.option`, 10). */
  readonly priority?: number;
  /** Its forms (default `full`, `menu`; `['full']`: never under the ⋯). */
  readonly forms?: readonly ('full' | 'menu')[];
}

/** A button of the view segment: a toolbar item with its priority and forms on the line. */
export interface ToolbarLineViewItem extends ToolbarItem {
  /** Higher yields later (default `LinePriority.view`, 20). */
  readonly priority?: number;
  /** Its forms (default `full`, `icon`, `menu`: with its caption, its icon alone, a row of the View menu). */
  readonly forms?: readonly ('full' | 'icon' | 'menu')[];
}

/**
 * The activity (stage §3.2): what a tool left the person in, drawn after the tools while it holds something; its width
 * taken from the subject (the tools and the view keep their places as it comes and goes).
 */
export interface LineActivity {
  /** It holds something: drawn while true. */
  readonly when: ReadonlyState<boolean>;
  /** Its buttons on the line, with their words (`caption`). */
  readonly items: Items<ToolbarItem>;
  /** Its narrow form: these buttons, icon only (default its items without their words). */
  readonly narrow?: Items<ToolbarItem>;
  /** Its accessible name (default `labels.activity`). */
  readonly label?: string;
  /** Higher yields later (default `LinePriority.activity`, 40: after the tools fold); it yields only to `narrow`. */
  readonly priority?: number;
  /** Kept under compact, narrow (default `compact`). */
  readonly keep?: 'compact' | false;
}

/**
 * The subject (stage §3.2) as the line draws it: made by `lineSubject` (`toolbar-line-subject.tsx`: the selection
 * bar's content, a module an app composes when it has a subject).
 */
export interface LineSubjectPart {
  /** It shows (something is selected). */
  readonly on: ReadonlyState<boolean>;
  /** Its forms' widths (px): its own, its least (`minWidth`), its icon form's; measured once as its words change. */
  readonly widths: ReadonlyState<readonly number[]>;
  /** Higher yields later (`LinePriority.subject`, 25, by default): to its least width, then to its icon. */
  readonly priority: number;
  /** Kept under compact, in its icon form. */
  readonly keep: boolean;
  /** Its full form, the line's button height: stretching from its least width. */
  full(): Child;
  /** Its icon form: the count a badge on one button, its menu the actions. */
  icon(): Child;
}

/** The line's own text (English by default, `DefaultToolbarLineLabels`). */
export interface ToolbarLineLabels {
  /** The tool group's accessible name. */
  tools: string;
  /** The options segment's accessible name. */
  options: string;
  /** The view segment's accessible name, and its one menu's face below `viewMenuBelow`. */
  view: string;
  /** The options' ⋯: the fields under it. */
  more(n: number): string;
  /** The one menu's name (compact): the tools, the options and the view. */
  menu: string;
  /** The activity's accessible name. */
  activity: string;
}

export const DefaultToolbarLineLabels: ToolbarLineLabels = {
  tools: 'Tools',
  options: 'Options',
  view: 'View',
  more: (n) => (n === 1 ? '1 more option' : `${n} more options`),
  menu: 'Tools and options',
  activity: 'Activity',
};

export interface ToolbarLineProps {
  /** The stage it sits on (its `compact`). */
  stage: StageModel;
  /** The tool segment: the app's tools as a toggle group, flat or in groups (separators between). */
  tools?: Items<ToolbarLineTool | LineToolGroup>;
  /** The active tool's id (pressed); none: no tool is on. */
  tool?: ReadonlyState<string | undefined>;
  /** A tool chosen. */
  onTool?(id: string): void;
  /** The tools' priority (default `LinePriority.tools`, 30): they fold into one menu together. */
  toolsPriority?: number;
  /** The activity after the tools. */
  activity?: LineActivity;
  /** The subject at the start of the options segment (`lineSubject`). */
  subject?: LineSubjectPart;
  /** The options segment's fields. */
  options?: Items<ToolbarLineOption>;
  /** The view segment at the end: buttons, toggles and menus (`components/toolbar`'s items). */
  view?: Items<ToolbarLineViewItem>;
  /** Rows of the View menu only (no button on the line): with any, the View menu shows. */
  viewRows?: Items<ToolbarMenuRow>;
  /** The active tool's chip (§3.3), first on the line while a tool is on; never cut. */
  chip?: ToolChipProps;
  /** Below this free width (px) the view segment is one "View" menu (default `ToolbarLineViewMenuBelow`, 800). */
  viewMenuBelow?: number;
  /**
   * With no pointer move or key over the stage for this long (ms), the segments fade and take no pointer; any move, a
   * key or the focus in the line brings them back. Default off (a toolbar hiding by itself surprises); never under
   * reduced motion.
   */
  idleHideMs?: number;
  /**
   * The free width (px: the content's rectangle's, the line `--msui-stage-edge` in from each side), when the app knows
   * it (the shell's `contentRect`); default measured from the line once a resize.
   */
  width?: ReadonlyState<number>;
  labels?: Partial<ToolbarLineLabels>;
}
