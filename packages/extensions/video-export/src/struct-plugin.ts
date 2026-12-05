/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Video export's Struct* plugin part (the package's `_spec`, Plugin part; plugin › Extensions › Lazy): a stub that
// declares `video.export` and `video.encoders`; the run, the tasks and the encoder are a chunk loaded at the first
// use (the Animation side shown, a command run), the encoder library a chunk of its own (the first `video.encoders`).

import type { LazyStructExtension } from '@molstar/struct-plugin';
import type { VideoRendererBackend } from './backend.js';
import { VideoCommandIds as Ids, VideoExportId } from './struct/ids.js';

export { AnimationOutputId, VideoCommandIds, VideoExportId } from './struct/ids.js';
// the shapes only: the start carries no defaults nor labels (the chunk's)
export type * from './struct/types.js';

/** The composition's options: the encoder (the WebCodecs one by default; the H.264 WASM one where there is none). */
export interface VideoExportOptions {
  /** A backend, or its loader (kept lazy: `() => import(…).then((m) => m.H264WasmBackend)`). */
  readonly backend?: VideoRendererBackend | (() => Promise<VideoRendererBackend>);
}

/** Video export, lazy, with the composition's encoder: compose it in `extensions` (its viewer part `VideoExportViews`). */
export function videoExport(options: VideoExportOptions = {}): LazyStructExtension {
  return {
    id: VideoExportId,
    title: 'Video export',
    stub: {
      commands: [
        { id: Ids.export, title: 'Export a video', category: 'Export', effect: 'output' },
        { id: Ids.encoders, title: 'Video encoders', category: 'Export', effect: 'read' },
      ],
    },
    load: () => import('./struct/plugin.js').then((m) => m.videoExtension(options)),
  };
}

/** Video export with the WebCodecs encoder. */
export const VideoExport: LazyStructExtension = videoExport();
