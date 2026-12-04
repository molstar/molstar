/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Debug helpers' ids, shared by the stubs and the loaded parts (the package's `_spec`, Two entries, both lazy).

export const DebugHelpersId = 'debug-helpers';

/** The command: `debug-helpers.set { <option>? }`. */
export const DebugCommandIds = { set: 'debug-helpers.set' } as const;

/** The Settings section's id (viewer › Places, Settings section). */
export const DebugSectionId = 'debug-helpers.section.helpers';
