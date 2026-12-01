/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Debug helpers' Struct* viewer part (the package's `_spec`, Viewer part; viewer › Places, Settings section): one
// folded section in Settings, its view a chunk (the form, the plugin part's types) loaded when the section is shown.

import type { StructViewerExtension } from '@molstar/struct-viewer';
import { chunkView } from '@molstar/struct-viewer/places';
import { DebugHelpersId, DebugSectionId } from './struct/ids.js';

export { DebugSectionId };

/** Loads the section's chunk (once; a test or a host may load it ahead). */
export const loadDebugSection = () => import('./struct/viewer.js');

/** Debug helpers' viewer part: compose it in the viewer spec's `extensions` (its plugin part `DebugHelpers`). */
export const DebugHelpersViews: StructViewerExtension = {
  id: DebugHelpersId,
  places: [
    {
      place: 'settings-section',
      id: DebugSectionId,
      label: 'Debug helpers',
      view: chunkView(() => loadDebugSection().then((m) => m.DebugSectionView), 'Debug helpers'),
    },
  ],
};
