/** @jsxImportSource @molstar/ui/dom */
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Video export's Struct* viewer part (the package's `_spec`, Viewer part; viewer › Export, Outputs): the Export output
// Animation, its id and label only; its view a chunk (the form, the footer) loaded the first time it is shown, with
// the plugin part it runs.

import type { StructViewerExtension } from '@molstar/struct-viewer';
import { chunkView } from '@molstar/struct-viewer/places';
import { AnimationOutputId, VideoExportId } from './struct/types.js';

export { AnimationOutputId };

/** Loads the Animation side's chunk (once; a test or a host may load it ahead). */
export const loadAnimationView = () => import('./struct/viewer.js');

/** Video export's viewer part: compose it in the viewer spec's `extensions` (its plugin part `VideoExport`). */
export const VideoExportViews: StructViewerExtension = {
  id: VideoExportId,
  places: [
    {
      place: 'export-output',
      id: AnimationOutputId,
      label: 'Animation',
      view: chunkView(() => loadAnimationView().then((m) => m.AnimationView), 'Animation'),
    },
  ],
};
