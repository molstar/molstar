/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The tools feature (plugin › Tools › Tool mode): `models.tool`, `tool.set`, `tool.clear`, `tool.pick` and
// `tools.behavior.canvas`, over the tools every part declares. The default spec's: the minimal plugin declares no tool,
// and the pointer input, the bindings and the dispose read `models.tool` as optional.

import type { StructFeature } from '../../spec.js';
import { ToolMode, ToolModel, toolCommands } from './tool.js';

const Models = new WeakMap<object, ToolModel>();

export const Tools: StructFeature = {
  id: 'tools',
  title: 'Tools',
  models(ctx) {
    const tools = new ToolModel(ctx.tools);
    Models.set(ctx.config, tools);
    return { tool: tools.state.asReadonly };
  },
  commands: (ctx) => toolCommands(Models.get(ctx.config)!, ctx.commands),
  behaviors: [ToolMode],
  init(ctx) {
    // the tool on ends with the plugin (its `end` runs before the runner stops: the plugin's dispose)
    return () => void Models.delete(ctx.config);
  },
};
