/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `@molstar/struct-plugin/session-io` (plugin › The plugin, Names): a session's codecs and the v5 translation, for a
// headless converter. Apart from the root: the plugin loads them when a save or an open first runs (plugin › Session),
// so a bundle of the root never carries them.

export { sessionCodecs } from './session/codecs.js';
export { translateV5 } from './session/v5.js';
