/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { AssemblySymmetryConfig } from '@molstar/assembly-symmetry-extension';
import { DefaultPluginUISpec } from '@molstar/plugin-ui-v5/default-spec';
import type { PluginUISpec } from '@molstar/plugin-ui-v5/spec';
import { PluginBehaviors } from '@molstar/engine/behavior';
import { PluginConfig } from '@molstar/engine/config';
import { getGraphicsBackends } from '@molstar/engine/util/graphics-backends';
import { ExtensionMap } from '@molstar/viewer-v5/extensions';
import { DefaultViewerOptions, type ViewerOptions } from '@molstar/viewer-v5/options';
import { NoPrimaryFocusLociBindings } from '@molstar/engine/behavior/dynamic/camera';
import { ParticleTilesFollowCamera } from '@molstar/engine/behavior/dynamic/particle-tiles';
import { PluginSpec } from '@molstar/engine/spec';
import { createViewerRegistry } from '@molstar/viewer-v5/registry';
import { ViewerAutoPreset } from '@molstar/viewer-v5/presets';

export function createViewerSpec(options: Partial<ViewerOptions> = {}): PluginUISpec {
  const definedOptions = {} as any;
  // filter for defined properies only so the default values
  // are property applied
  for (const p of Object.keys(options) as (keyof ViewerOptions)[]) {
    if (options[p] !== void 0) definedOptions[p] = options[p];
  }

  const o: ViewerOptions = { ...DefaultViewerOptions, ...definedOptions };
  const defaultSpec = DefaultPluginUISpec();

  const disabledExtension = new Set(o.disabledExtensions ?? []);
  let baseBehaviors = defaultSpec.behaviors;

  if (o.viewportFocusBehavior === 'disabled') {
    baseBehaviors = baseBehaviors.filter(
      (b) =>
        b.transformer !== PluginBehaviors.Camera.FocusLoci &&
        b.transformer !== PluginBehaviors.Representation.FocusLoci,
    );
  } else if (o.viewportFocusBehavior === 'secondary-zoom') {
    baseBehaviors = baseBehaviors.filter(
      (b) =>
        b.transformer !== PluginBehaviors.Camera.FocusLoci &&
        b.transformer !== PluginBehaviors.Representation.FocusLoci,
    );

    baseBehaviors.push(
      PluginSpec.Behavior(PluginBehaviors.Camera.FocusLoci, {
        bindings: NoPrimaryFocusLociBindings,
      }),
    );
  }

  const spec: PluginUISpec = {
    canvas3d: {
      ...defaultSpec.canvas3d,
    },
    registry: createViewerRegistry(o.customFormats),
    // particle tile views by the camera following it (the Viewer reads particles: `ParticlesRegistry`)
    behaviors: [
      ...baseBehaviors,
      PluginSpec.Behavior(ParticleTilesFollowCamera),
      ...o.extensions.filter((e) => !disabledExtension.has(e)).map((e) => ExtensionMap[e]),
    ],
    customParamEditors: defaultSpec.customParamEditors,
    layout: {
      initial: {
        isExpanded: o.layoutIsExpanded,
        showControls: o.layoutShowControls,
        controlsDisplay: o.layoutControlsDisplay,
        regionState: {
          bottom: 'full',
          left: o.collapseLeftPanel ? 'collapsed' : 'full',
          right: o.collapseRightPanel ? 'hidden' : 'full',
          top: 'full',
        },
      },
    },
    components: {
      ...defaultSpec.components,
      controls: {
        ...defaultSpec.components?.controls,
        top: o.layoutShowSequence ? undefined : 'none',
        bottom: o.layoutShowLog ? undefined : 'none',
        left: o.layoutShowLeftPanel ? undefined : 'none',
      },
      remoteState: o.layoutShowRemoteState ? 'default' : 'none',
    },
    config: [
      [PluginConfig.General.DisableAntialiasing, o.disableAntialiasing],
      [PluginConfig.General.PixelScale, o.pixelScale],
      [PluginConfig.General.PickScale, o.pickScale],
      [PluginConfig.General.Transparency, o.transparency],
      [PluginConfig.General.GraphicsBackends, getGraphicsBackends(o.graphicsBackend)],
      [PluginConfig.General.AllowMajorPerformanceCaveat, o.allowMajorPerformanceCaveat],
      [PluginConfig.General.PowerPreference, o.powerPreference],
      [PluginConfig.General.ResolutionMode, o.resolutionMode],
      [PluginConfig.Viewport.ShowReset, o.viewportShowReset],
      [PluginConfig.Viewport.ShowScreenshotControls, o.viewportShowScreenshotControls],
      [PluginConfig.Viewport.ShowControls, o.viewportShowControls],
      [PluginConfig.Viewport.ShowExpand, o.viewportShowExpand],
      [PluginConfig.Viewport.ShowToggleFullscreen, o.viewportShowToggleFullscreen],
      [PluginConfig.Viewport.ShowSettings, o.viewportShowSettings],
      [PluginConfig.Viewport.ShowSelectionMode, o.viewportShowSelectionMode],
      [PluginConfig.Viewport.ShowAnimation, o.viewportShowAnimation],
      [PluginConfig.Viewport.ShowTrajectoryControls, o.viewportShowTrajectoryControls],
      [PluginConfig.State.DefaultServer, o.pluginStateServer],
      [PluginConfig.State.CurrentServer, o.pluginStateServer],
      [PluginConfig.VolumeStreaming.DefaultServer, o.volumeStreamingServer],
      [PluginConfig.VolumeStreaming.Enabled, !o.volumeStreamingDisabled],
      [PluginConfig.Download.DefaultPdbProvider, o.pdbProvider],
      [PluginConfig.Download.DefaultEmdbProvider, o.emdbProvider],
      [PluginConfig.Structure.DefaultRepresentationPreset, ViewerAutoPreset.id],
      [PluginConfig.Structure.SaccharideCompIdMapType, o.saccharideCompIdMapType],
      [AssemblySymmetryConfig.DefaultServerType, o.rcsbAssemblySymmetryDefaultServerType],
      [AssemblySymmetryConfig.DefaultServerUrl, o.rcsbAssemblySymmetryDefaultServerUrl],
      [AssemblySymmetryConfig.ApplyColors, o.rcsbAssemblySymmetryApplyColors],
      ...(o.config ?? []),
    ],
  };

  return spec;
}
