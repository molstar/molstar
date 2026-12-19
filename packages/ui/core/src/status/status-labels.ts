/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { formatCount } from '@molstar/core/util/number';

/** The status views' own text (English by default, `DefaultStatusLabels`); parametrized ones are functions. */
export interface StatusLabels {
  /** The message's tooltip when a click opens the log at its problems (an error). */
  showProblems: string;
  /** The message's tooltip when a click opens the whole log. */
  showLog: string;
  /** A pill's ✕. */
  dismiss: string;
  /** A task's Cancel, named after its task (two running tasks are told apart). */
  cancel: (task: string) => string;
  /** A chip's ✕: its accessible name, after the chip. */
  clear: (chip: string) => string;
  /** A chip's ✕: its tooltip. */
  clearTip: string;
  /** A task's progress as a share done (0..100), and while it is indeterminate. */
  progress: (percent: number) => string;
  /** The selection bar's words for a count, when the app gives none (`SelectionBar`'s `label`): "3 items", "24,512 items". */
  count: (n: number) => string;
  /** The selection bar's name (its toolbar). */
  selection: string;
  /** The selection bar's words: their tooltip (a press runs the app's `focus`). */
  focus: string;
  /** The selection bar's ✕. */
  clearSelection: string;
  /** A Narrow to button, by its kind's words. */
  narrowTo: (kind: string) => string;
  /** The selection bar's ⋯ (the selection's menu). */
  moreSelection: string;
}

const EnglishPlural = new Intl.PluralRules('en');

export const DefaultStatusLabels: StatusLabels = {
  showProblems: 'Show the problems in the log',
  showLog: 'Show the log',
  dismiss: 'Dismiss',
  cancel: (task) => `Cancel ${task}`,
  clear: (chip) => `Clear ${chip}`,
  clearTip: 'Clear',
  progress: (p) => `${p} %`,
  count: (n) => `${formatCount(n)} ${EnglishPlural.select(n) === 'one' ? 'item' : 'items'}`,
  selection: 'Selection',
  focus: 'Focus the selection',
  clearSelection: 'Clear the selection',
  narrowTo: (kind) => `Narrow to ${kind}`,
  moreSelection: 'More for the selection',
};
