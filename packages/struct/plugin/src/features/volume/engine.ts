/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the `volume` feature registers with the engine (plugin › Volumes), from this chunk: the map formats, the volume
// representations and their themes, the volume transforms and the density streaming's. A composition without the
// feature (the minimal one) carries none of it. Streaming reads the plugin's camera model, not the canvas.

import { Camera } from '@molstar/graphics/canvas3d/camera';
import { VolumeStreaming } from '@molstar/plugin/behavior/dynamic/volume-streaming/behavior';
import type { PluginContext } from '@molstar/plugin/context';
import { UniformColorThemeProvider } from '@molstar/graphics/theme/color/uniform';
import { VolumeInstanceColorThemeProvider } from '@molstar/graphics/theme/color/volume-instance';
import { VolumeSegmentColorThemeProvider } from '@molstar/graphics/theme/color/volume-segment';
import { VolumeValueColorThemeProvider } from '@molstar/graphics/theme/color/volume-value';
import { UniformSizeThemeProvider } from '@molstar/graphics/theme/size/uniform';
import {
  CreateVolumeStreamingBehavior,
  CreateVolumeStreamingInfo,
  InitVolumeStreaming,
  VolumeStreamingVisual,
} from '@molstar/plugin/behavior/dynamic/volume-streaming/transformers';
import { DirectVolume } from '@molstar/plugin/registry/volume/direct-volume';
import { Dot } from '@molstar/plugin/registry/volume/dot';
import { Isosurface } from '@molstar/plugin/registry/volume/isosurface';
import { Segment } from '@molstar/plugin/registry/volume/segment';
import { Slice } from '@molstar/plugin/registry/volume/slice';
import type { PluginRegistryEntry } from '@molstar/plugin/spec';
import { levelOf, voxelSizeOf } from './summaries.js';
import { Ccp4 } from '@molstar/plugin/state/formats/volume/ccp4';
import { Cube } from '@molstar/plugin/state/formats/volume/cube';
import { Dscif } from '@molstar/plugin/state/formats/volume/density-server';
import { Dsn6 } from '@molstar/plugin/state/formats/volume/dsn6';
import { Dx } from '@molstar/plugin/state/formats/volume/dx';
import {
  AssignColorVolume,
  CustomVolumeProperties,
  VolumeInstances,
  VolumeTransform,
} from '@molstar/plugin/state/transforms/volume/ops';
import { VolumeRepresentation3D } from '@molstar/plugin/state/transforms/volume/representation';
import { ExternalVolumeColorThemeProvider } from '@molstar/plugin/themes/external-volume';
import { type CameraModel, fromCameraState } from '../camera/model.js';

/** The volume scope's themes: uniform, by value, segment and instance, and another volume's values (`color-from`). */
const VolumeThemes: PluginRegistryEntry = {
  volume: {
    themes: {
      color: [
        UniformColorThemeProvider,
        VolumeValueColorThemeProvider,
        VolumeSegmentColorThemeProvider,
        VolumeInstanceColorThemeProvider,
        ExternalVolumeColorThemeProvider,
      ],
      size: [UniformSizeThemeProvider],
    },
  },
};

const VolumeTransforms: PluginRegistryEntry = {
  actions: [
    VolumeRepresentation3D,
    VolumeTransform,
    VolumeInstances,
    AssignColorVolume,
    CustomVolumeProperties,
    InitVolumeStreaming,
    CreateVolumeStreamingInfo,
    CreateVolumeStreamingBehavior,
    VolumeStreamingVisual,
  ],
};

/** In registration order: themes, representations, formats (each with its readers), transforms. */
export const VolumeEngineEntries: readonly PluginRegistryEntry[] = [
  VolumeThemes,
  Isosurface,
  DirectVolume,
  Slice,
  Dot,
  Segment,
  Ccp4,
  Dsn6,
  Cube,
  Dx,
  Dscif,
  VolumeTransforms,
];

/**
 * The camera streaming's `camera-target` view reads (plugin › Volumes › Streaming): the plugin's camera model of the
 * main view, pending with no view, so streaming needs no canvas; the frame's aspect from `size` (the view's, else
 * `config.camera.headlessSize`). Returns the function that gives the engine back its canvas's.
 */
export function streamOverCamera(
  engine: PluginContext,
  camera: CameraModel,
  size: () => readonly [number, number],
): () => void {
  VolumeStreaming.setCamera(engine, {
    snapshot: () => ({ ...Camera.createDefaultSnapshot(), ...fromCameraState(camera.view().value) }),
    aspect: () => {
      const [w, h] = size();
      return h > 0 ? w / h : 1;
    },
    listen: (changed) => camera.view().listen(changed),
  });
  return () => VolumeStreaming.setCamera(engine, undefined);
}

/** `plugin.models.volumes`' summaries, loaded with the engine's entries (plugin › Volumes). */
export const Summaries = { levelOf, voxelSizeOf };
