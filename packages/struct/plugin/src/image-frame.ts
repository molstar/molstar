/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `@molstar/struct-plugin/image-frame` (plugin › Names): an image's region: what a request crops to, what is drawn,
// measured. Pure over a request and a render: the Export view's preview and an animation's frames read the same.

export type { ExportPreview } from './features/export/index.js';
export { type DrawnCrop, drawnCrop, isAutoCrop } from './features/export/plan.js';
export {
  autoRegion,
  contentBox,
  drawnBox,
  drawnRegion,
  frameRegion,
  turnBox,
  withMargin,
} from './features/export/render.js';
