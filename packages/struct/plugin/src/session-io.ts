/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `@molstar/struct-plugin/session-io` (plugin › The plugin, Names): a session's codecs and the v5 translation, for a
// headless converter. Apart from the root: the plugin loads them when a save or an open first runs (plugin › Session),
// so a bundle of the root never carries them.

import type { Node } from '@molstar/core/repr/tree';
import { DefaultStructPluginConfig } from './config.js';
import { readSession } from './session/io.js';

export { type SessionReads, sessionReads } from './session/addresses.js';
export { sessionCodecs } from './session/codecs.js';
export { translateV5 } from './session/v5.js';

/** The tree of a session's file, of any form and of v5 too, within the bounds an open has; throws what an open says. */
export async function sessionTree(bytes: Uint8Array): Promise<Node> {
  const read = await readSession(bytes, DefaultStructPluginConfig());
  if ('refused' in read) throw read.refused;
  return read.root;
}
