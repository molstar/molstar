/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { AssemblySymmetryConfig } from '@molstar/assembly-symmetry-extension';
import { G3dProvider } from '@molstar/g3d-extension/format';
import type { SaccharideCompIdMapType } from '@molstar/model/model/structure/structure/carbohydrates/constants';
import { DataFormatProvider } from '@molstar/engine/state/formats/provider';
import { PluginConfig, PluginConfigItem } from '@molstar/engine/config';
import type { GraphicsBackendChoice } from '@molstar/engine/util/graphics-backends';
import type { PluginLayoutControlsDisplay } from '@molstar/engine/layout';
import '@molstar/core/util/polyfill';
import { ObjectKeys } from '@molstar/core/util/type-helpers';
import { ExtensionMap } from '@molstar/viewer-v5/extensions';

const CustomFormats: [string, DataFormatProvider.Unnamed][] = [[G3dProvider.name, G3dProvider]];

export const DefaultViewerOptions = {
  customFormats: CustomFormats as [string, DataFormatProvider.Unnamed][],
  extensions: ObjectKeys(ExtensionMap),
  disabledExtensions: [] as string[],
  layoutIsExpanded: true,
  layoutShowControls: true,
  layoutShowRemoteState: true,
  layoutControlsDisplay: 'reactive' as PluginLayoutControlsDisplay,
  layoutShowSequence: true,
  layoutShowLog: true,
  layoutShowLeftPanel: true,
  collapseLeftPanel: false,
  collapseRightPanel: false,
  disableAntialiasing: PluginConfig.General.DisableAntialiasing.defaultValue,
  pixelScale: PluginConfig.General.PixelScale.defaultValue,
  pickScale: PluginConfig.General.PickScale.defaultValue,
  /** the canvas's `pickPadding`, its own default when not given */
  pickPadding: undefined as number | undefined,
  transparency: PluginConfig.General.Transparency.defaultValue,
  /** see `GraphicsBackendChoice` */
  graphicsBackend: 'auto' as GraphicsBackendChoice,
  /** 5.x's option: `graphicsBackend: 'webgl1'`, which it gives way to */
  preferWebgl1: undefined as boolean | undefined,
  allowMajorPerformanceCaveat: PluginConfig.General.AllowMajorPerformanceCaveat.defaultValue,
  powerPreference: PluginConfig.General.PowerPreference.defaultValue,
  resolutionMode: PluginConfig.General.ResolutionMode.defaultValue,
  illumination: false,
  /** the canvas's display of frame times and memory, for development (the page's `stats=1`) */
  stats: false,

  viewportShowReset: PluginConfig.Viewport.ShowReset.defaultValue,
  viewportShowScreenshotControls: PluginConfig.Viewport.ShowScreenshotControls.defaultValue,
  viewportShowControls: PluginConfig.Viewport.ShowControls.defaultValue,
  viewportShowExpand: PluginConfig.Viewport.ShowExpand.defaultValue,
  viewportShowToggleFullscreen: PluginConfig.Viewport.ShowToggleFullscreen.defaultValue,
  viewportShowSettings: PluginConfig.Viewport.ShowSettings.defaultValue,
  viewportShowSelectionMode: PluginConfig.Viewport.ShowSelectionMode.defaultValue,
  viewportShowAnimation: PluginConfig.Viewport.ShowAnimation.defaultValue,
  viewportShowTrajectoryControls: PluginConfig.Viewport.ShowTrajectoryControls.defaultValue,
  // default: zoom & show structure interaction
  // secondary-zoom: zoom only, doesn't use primary mouse button
  // disabled: no automatic zoom or interaction on focus
  viewportFocusBehavior: 'default' as 'default' | 'secondary-zoom' | 'disabled',
  viewportBackgroundColor: undefined as string | undefined,

  pluginStateServer: PluginConfig.State.DefaultServer.defaultValue,
  volumeStreamingServer: PluginConfig.VolumeStreaming.DefaultServer.defaultValue,
  volumeStreamingDisabled: !PluginConfig.VolumeStreaming.Enabled.defaultValue,
  pdbProvider: PluginConfig.Download.DefaultPdbProvider.defaultValue,
  emdbProvider: PluginConfig.Download.DefaultEmdbProvider.defaultValue,
  saccharideCompIdMapType: 'default' as SaccharideCompIdMapType,
  rcsbAssemblySymmetryDefaultServerType: AssemblySymmetryConfig.DefaultServerType.defaultValue,
  rcsbAssemblySymmetryDefaultServerUrl: AssemblySymmetryConfig.DefaultServerUrl.defaultValue,
  rcsbAssemblySymmetryApplyColors: AssemblySymmetryConfig.ApplyColors.defaultValue,

  config: [] as [PluginConfigItem, any][],
};
export type ViewerOptions = typeof DefaultViewerOptions;
