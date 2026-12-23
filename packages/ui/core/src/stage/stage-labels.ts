/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type CornerStackLabels, DefaultCornerStackLabels } from '../components/corner-stack/corner-stack.js';

/** The stage's own text (English by default, `DefaultStageLabels`): its corner stacks' (§2). */
export type StageLabels = CornerStackLabels;

export const DefaultStageLabels: StageLabels = DefaultCornerStackLabels;
