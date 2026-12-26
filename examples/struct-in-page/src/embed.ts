/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { createStructViewerHost } from '@molstar/struct-viewer/host';

/** The whole viewer in the element with the id `target`, its panel closed at start. */
export const embed = (target: string, file: string) =>
  createStructViewerHost(target, {
    options: { embedded: true },
    loads: [{ kind: 'url', url: file }],
  });
