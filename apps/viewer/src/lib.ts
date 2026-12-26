/**
 * Copyright (c) 2025-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import * as Structure from '@molstar/model/model/structure';
import { DataLoci, EveryLoci, Loci } from '@molstar/model/model/loci';
import { Volume } from '@molstar/model/model/volume';
import { Shape, ShapeGroup } from '@molstar/model/model/shape';
import * as LinearAlgebra3D from '@molstar/core/math/linear-algebra/3d';
import { PluginContext } from '@molstar/engine/context';
import { PluginUIContext } from '@molstar/plugin-ui-v5/context';
import { PluginConfig } from '@molstar/engine/config';
import { PreferWebGl1 } from '@molstar/viewer-v5/prefer-webgl1';
import { PluginBehavior } from '@molstar/engine/behavior/behavior';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { DefaultRegistry } from '@molstar/engine/default-registry';
import { PluginSpec } from '@molstar/engine/spec';
import { DefaultPluginUISpec } from '@molstar/plugin-ui-v5/default-spec';
import { PluginStateObject, PluginStateTransform } from '@molstar/engine/state/objects';
import { StateActions } from '@molstar/engine/state/actions';
import { StateTransforms } from '@molstar/viewer-v5/state-transforms';
import { PluginExtensions } from '@molstar/viewer-v5/extensions';

export const lib = {
  structure: {
    ...Structure,
  },
  volume: {
    Volume,
  },
  shape: {
    Shape,
    ShapeGroup,
  },
  loci: {
    Loci,
    DataLoci,
    EveryLoci,
  },
  math: {
    LinearAlgebra: {
      ...LinearAlgebra3D,
    },
  },
  plugin: {
    PluginContext,
    PluginUIContext,
    PluginConfig: { ...PluginConfig, General: { ...PluginConfig.General, PreferWebGl1 } },
    PluginBehavior,
    PluginSpec,
    PluginStateObject,
    PluginStateTransform,
    StateTransforms,
    StateActions,
    DefaultPluginSpec,
    DefaultPluginUISpec,
    DefaultRegistry,
  },
  extensions: {
    ...PluginExtensions,
  },
};
