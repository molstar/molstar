/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ItemLine, type ItemLineProps } from '../components/item-line/item-line.js';
import type { StageModel } from './stage-model.js';

export { chipItem, type LineSubject, type LineSubjectEmpty, LineSubjectMinWidth, subjectItem } from './line-items.js';

export interface ToolbarLineProps extends Omit<ItemLineProps, 'compact' | 'flat' | 'sizes'> {
  /** The stage it is on: compact with it. */
  stage: StageModel;
}

/**
 * The line of a stage's `toolbar` slot (stage §3.2): a line of items (`ItemLine`), compact while the stage is. The slot
 * holds nothing while no item shows (the chrome under it takes its room back).
 */
export function ToolbarLine({ stage, ...line }: ToolbarLineProps) {
  return <ItemLine {...line} compact={stage.compact} />;
}
