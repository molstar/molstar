/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `@molstar/struct-viewer/places`: what a viewer part of an extension is made with. A module of its own, so such a part
// brings nothing of the viewer.

import type { ViewRenderer } from '@molstar/ui/dom';
import { lazyView } from '@molstar/ui/shell/view-host';
import type { StructViewContext } from './spec.js';

/**
 * A view whose code is a chunk (viewer › Places), for the parts of the viewer's extensions: the shell's `lazyView` (ui
 * shell §2, Lazy views), mounted once loaded; a failed load leaves one line, "`what` could not load", and Retry.
 */
export function chunkView<C extends object = StructViewContext>(
  load: () => Promise<ViewRenderer<C>>,
  what: string,
): ViewRenderer<C> {
  return lazyView(load, { what });
}
