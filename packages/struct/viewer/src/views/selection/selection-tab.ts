/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Selection tab's part view (viewer › Selection): the panel (its model, its sections' models and views) is a chunk
// loaded at its first open, mounted into the tab's host once loaded; closed before then, nothing is mounted.

import type { ViewRenderer } from '@molstar/ui/dom';
import { lazyView } from '@molstar/ui/shell/view-frame';
import type { StructViewContext } from '../../spec.js';

/** Loads the panel's chunk (once; a test or a host may load it ahead). */
export const loadSelectionPanel = () => import('./selection-view.js');

export const SelectionTabView: ViewRenderer<StructViewContext> = lazyView(
  () => loadSelectionPanel().then((m) => m.SelectionView),
  { what: 'The Selection panel' },
);
