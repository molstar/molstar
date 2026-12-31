/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { SsaoMultiScaleParams, SsaoParams } from '@molstar/graphics/canvas3d/passes/params';
import { PluginCommands } from '@molstar/engine/commands';
import type { PluginContext } from '@molstar/engine/context';
import { ParticlePackProvider } from '@molstar/engine/state/formats/particles/pack';

/** What dense layers of molecules hide behind them: at the canvas's default a few pixels between them show no molecule */
const OccluderOpticalDepth = 12;

/**
 * The canvas for a scene of a cell's size: occlusion at the scales from atoms to compartments, nothing clipped far away,
 * no gaps through dense layers
 */
function setParticlePackCanvas(plugin: PluginContext) {
  return PluginCommands.Canvas3D.SetSettings(plugin, {
    settings: (props) => {
      props.cameraClipping.far = false;
      props.hiZ.occluderOpticalDepth = Math.max(props.hiZ.occluderOpticalDepth, OccluderOpticalDepth);
      const { occlusion } = props.postprocessing;
      if (occlusion.name === 'on' && occlusion.params.multiScale.name === 'on') return;
      const params = occlusion.name === 'on' ? occlusion.params : PD.getDefaultValues(SsaoParams);
      props.postprocessing.occlusion = {
        name: 'on',
        params: { ...params, multiScale: { name: 'on', params: PD.getDefaultValues(SsaoMultiScaleParams) } },
      };
    },
  });
}

/** The particle pack format, its visuals with the canvas set for them (the engine's leave the canvas as it is) */
export const ViewerParticlePackProvider: typeof ParticlePackProvider = {
  ...ParticlePackProvider,
  visuals: (async (plugin, data) => {
    await setParticlePackCanvas(plugin);
    return ParticlePackProvider.visuals!(plugin, data);
  }) as typeof ParticlePackProvider.visuals,
  stream: async (plugin, asset, options) => {
    const isStreamed = await ParticlePackProvider.stream!(plugin, asset, options);
    if (isStreamed && options.visuals) await setParticlePackCanvas(plugin);
    return isStreamed;
  },
};
