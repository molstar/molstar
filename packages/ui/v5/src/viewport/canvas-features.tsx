/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PassKind } from '@molstar/graphics/canvas3d/passes/pass-set';
import { getUnsupportedReasons } from '@molstar/graphics/canvas3d/passes/supported-props';
import type { PluginContext } from '@molstar/engine/context';
import { markParamDisabled } from '../controls/parameters.js';

/** The canvas settings that are optional passes, by their kinds: not shown where the context does not compose them */
const PassFields: Readonly<Record<string, PassKind>> = {
  illumination: 'illumination',
  multiSample: 'multiSample',
  volumeResolutionScale: 'volume',
};

/** The features the device may not draw (`getUnsupportedReasons`), by setting: an effect's id, a pass's kind */
function featureOf(field: string, effects: PluginContext['canvas3dEffects']) {
  if (effects.has(field)) return field;
  const pass = PassFields[field];
  return pass === 'volume' ? undefined : pass;
}

/**
 * The canvas settings of `groups` (a form's params, changed in place: copies made for it, as `getCanvas3DParams` or a
 * clone gives) as the canvas draws them: the optional passes the context does not compose
 * (`PluginContext.canvas3dPasses`) hidden, what the device can't draw shown disabled with the reason
 * (`markParamDisabled`). The same rule as Prism's Canvas card
 */
export function limitCanvasSettings(plugin: PluginContext, groups: Record<string, PD.Any>[]) {
  const passes = plugin.canvas3dPasses;
  const effects = plugin.canvas3dEffects;
  const graphics = plugin.canvas3d?.graphics;
  const reasons = graphics ? getUnsupportedReasons(graphics, effects.all, passes) : {};
  for (const group of groups) {
    for (const [field, param] of Object.entries(group)) {
      const pass = PassFields[field];
      if (pass && !passes.has(pass)) {
        group[field] = { ...param, isHidden: true };
        continue;
      }
      const feature = featureOf(field, effects);
      const reason = feature && reasons[feature];
      if (reason) group[field] = markParamDisabled({ ...param }, `${reason[0].toUpperCase()}${reason.slice(1)}.`);
    }
  }
}

/** A key of what `limitCanvasSettings` reads besides the effects listed: the passes composed, the graphics backend */
export function canvasSettingsKey(plugin: PluginContext) {
  const passes = Object.keys(PassFields).filter((f) => plugin.canvas3dPasses.has(PassFields[f]));
  return `${passes.join(',')}|${plugin.canvas3d?.graphics?.capabilities.backend ?? ''}`;
}
