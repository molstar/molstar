/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { PluginUIComponent } from '@molstar/plugin-ui-v5/base';
import { CustomStructureControls } from '@molstar/plugin-ui-v5/controls';
import { Icon, BuildSvg } from '@molstar/plugin-ui-v5/controls/icons';
import { StructureComponentControls } from '@molstar/plugin-ui-v5/structure/components';
import { StructureMeasurementsControls } from '@molstar/plugin-ui-v5/structure/measurements';
import { StructureSourceControls } from '@molstar/plugin-ui-v5/structure/source';
import { VolumeStreamingControls, VolumeSourceControls } from '@molstar/plugin-ui-v5/structure/volume';
import { ParticleSourceControls } from '@molstar/plugin-ui-v5/structure/particles';
import { PluginConfig } from '@molstar/engine/config';
import { StructureSuperpositionControls } from '@molstar/plugin-ui-v5/structure/superposition';
import { StructureQuickStylesControls } from '@molstar/plugin-ui-v5/structure/quick-styles';
import { StructureProceduralAnimationControls } from '@molstar/plugin-ui-v5/structure/procedural-animation';

export class DefaultStructureTools extends PluginUIComponent {
  render() {
    return (
      <>
        <div className="msp-section-header">
          <Icon svg={BuildSvg} />
          Structure Tools
        </div>

        <StructureSourceControls />
        <StructureMeasurementsControls />
        <StructureSuperpositionControls />
        <StructureQuickStylesControls />
        <StructureProceduralAnimationControls />
        <StructureComponentControls />
        {this.plugin.config.get(PluginConfig.VolumeStreaming.Enabled) && <VolumeStreamingControls />}
        <VolumeSourceControls />
        <ParticleSourceControls />

        <CustomStructureControls />
      </>
    );
  }
}
