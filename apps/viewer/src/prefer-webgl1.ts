/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { PluginConfig } from '@molstar/engine/config';

/** 5.x's `PluginConfig.General.PreferWebGl1`, for its pages: the Viewer reads it as `graphicsBackend: 'webgl1'`. */
export const PreferWebGl1 = PluginConfig.item('plugin-config.prefer-webgl1', false);
