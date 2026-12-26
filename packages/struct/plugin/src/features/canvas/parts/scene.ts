/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canvas parts of a scene that may draw with any of them (plugin › Canvas › Parts): smooth edges from the first
// picture, as the minimal plugin's; each other part comes when a scene draws with it.

import type { AnyCanvasPart } from '../part.js';
import { AntialiasingPart } from './antialiasing.js';
import { AllLazyCanvasParts } from './lazy.js';
import { MultiSamplePart } from './multi-sample.js';

const first: readonly AnyCanvasPart[] = [AntialiasingPart, MultiSamplePart];
export const SceneCanvasParts: readonly AnyCanvasPart[] = [
  ...first,
  ...AllLazyCanvasParts.filter((lazy) => !first.some((p) => p.id === lazy.id)),
];
