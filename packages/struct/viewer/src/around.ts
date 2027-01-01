/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import { findView } from '@molstar/ui/shell/layout';
import type { ShellModel } from '@molstar/ui/shell/shell-model';
import type { ViewSurroundings } from './spec.js';

/** What a built-in view asks of the shell it is in (`ViewSurroundings`), so none of them reads the shell itself. */
export const around = (shell: ShellModel, view: string): ViewSurroundings => ({
  inFront() {
    const found = findView(shell.layout.value, view);
    return !!found && found.group.active === view && !found.group.fold;
  },
  commands: derive(shell.railItems, (items) => items.find((i) => i.id === 'core.rail.commands')),
  mostHeight: derive([shell.area, shell.layout], () => {
    const band = shell.bands.of(view);
    return band && Math.min(band.size ?? Number.POSITIVE_INFINITY, shell.bands.capOf(view));
  }),
  changedLabel: (label) => shell.labels.changed(label),
});
