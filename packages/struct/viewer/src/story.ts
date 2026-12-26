/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A story told by a page of its own (viewer › Hosts › A story in a page), its own entry (`@molstar/struct-viewer/story`):
// the steps' bar and the narration's over the plugin's models, no part of the viewer's. The text is
// `@molstar/struct-viewer/markdown`'s, the picture `@molstar/struct-viewer/canvas`'s.

export { NarrationBar } from './narration-bar.js';
export {
  followReducedMotion,
  type PlaybackOptions,
  playbackFold,
  StoryPlaybackBar,
  storyPlayback,
} from './playback.js';
