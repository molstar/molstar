/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { PluginContext } from '@molstar/engine/context';
import { PluginCommands } from '@molstar/engine/commands';

export function registerDefault(ctx: PluginContext) {
  Canvas3DSetSettings(ctx);
}

export function Canvas3DSetSettings(ctx: PluginContext) {
  PluginCommands.Canvas3D.ResetSettings.subscribe(ctx, () => {
    ctx.resetCanvas3DProps();
  });

  PluginCommands.Canvas3D.SetSettings.subscribe(ctx, (e) => {
    if (!ctx.canvas3d) return;

    ctx.canvas3d?.setProps(e.settings);
    ctx.events.canvas3d.settingsUpdated.next(void 0);
  });
}
