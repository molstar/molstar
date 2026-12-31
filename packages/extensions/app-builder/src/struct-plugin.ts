/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `@molstar/app-builder-extension/struct-plugin`: the scene as a web page of its own (the package's `_spec`, From the
// viewer): `export.app`, declared by a stub; what makes the package is a chunk of the first run.

import type { LazyStructExtension } from '@molstar/struct-plugin';
import { AppCommandId, AppExportId } from './struct/ids.js';
import { AppExportParams } from './struct/params.js';
import type { AppExportOptions } from './struct/types.js';

export { AppCommandId, AppExportId } from './struct/ids.js';
export type * from './struct/types.js';

const appExport = (options: AppExportOptions): LazyStructExtension => ({
  id: AppExportId,
  title: 'Web page',
  stub: {
    commands: [
      {
        id: AppCommandId,
        title: 'Export a web page',
        category: 'Export',
        effect: 'read',
        params: AppExportParams,
      },
    ],
  },
  load: () => import('./struct/plugin.js').then((m) => m.appExtension(options)),
});

/**
 * The export, with Mol*'s files for a page from jsDelivr at this version, or `with` them from a folder of the host's
 * (`AppExport.with({ runtime: 'page' })`); its viewer part is `AppExportViews`.
 */
export const AppExport: LazyStructExtension & { with(options: AppExportOptions): LazyStructExtension } = {
  ...appExport({}),
  with: appExport,
};
