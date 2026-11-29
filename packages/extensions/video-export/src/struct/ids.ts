/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Video export's ids (the package's `_spec`, Lazy): all the stubs carry at the app's start.

/** The extension's id: `plugin.models.ext[id]`, its viewer part's owner. */
export const VideoExportId = 'video-export';

/** The Export output's id (viewer › Export, Outputs): the other side of Image | Animation. */
export const AnimationOutputId = 'video-export.output.animation';

export const VideoCommandIds = { export: 'video.export', encoders: 'video.encoders' } as const;
