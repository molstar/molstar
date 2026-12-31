/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `@molstar/app-builder-extension/struct-viewer`: the export's section in the Export view, its id and label only; the view
// is a chunk, loaded as it is first opened.

import type { StructViewerExtension } from '@molstar/struct-viewer';
import { chunkView } from '@molstar/struct-viewer/places';
import { AppExportId, AppSectionId } from './struct/ids.js';

export { AppSectionId };

/** Loads the section's chunk (a test or a host may load it ahead). */
export const loadAppView = () => import('./struct/viewer.js');

/** The viewer part of `AppExport`: compose it in the viewer spec's `extensions`. */
export const AppExportViews: StructViewerExtension = {
  id: AppExportId,
  places: [
    {
      place: 'export-section',
      id: AppSectionId,
      label: 'Web page',
      view: chunkView(() => loadAppView().then((m) => m.AppSectionView), 'Web page'),
    },
  ],
};
