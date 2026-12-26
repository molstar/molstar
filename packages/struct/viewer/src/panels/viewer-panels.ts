/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The viewer's tabs that are panels by a record (viewer › Hosts › Panels alone, A record). A page's list is
// its own (`ui.tsx`).

import { ExportPanel } from './export.js';
import type { PanelRecord } from './panel.js';
import { ScenePanel } from './scene.js';
import { SelectionPanel } from './selection.js';

export const ViewerPanels: readonly PanelRecord[] = [ScenePanel, SelectionPanel, ExportPanel];

/** The record of a view; none: the viewer alone has it. */
export const panelOf = (view: string | undefined): PanelRecord | undefined => ViewerPanels.find((p) => p.id === view);
