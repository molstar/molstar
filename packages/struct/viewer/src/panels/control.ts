/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// One control of a page's (viewer › Hosts › Controls alone), its drawing a chunk.

import type { StructValue } from '@molstar/struct-plugin';
import type { ViewRenderer } from '@molstar/ui/dom';
import { lazyView } from '@molstar/ui/shell/view-host';

export interface ControlContext {
  readonly value: StructValue<any, any>;
  readonly label: string | undefined;
  readonly compact: boolean;
}

export const ControlView: ViewRenderer<ControlContext> = lazyView(
  () => import('./control-view.js').then((m) => m.ControlView),
  { what: 'The control' },
);
