/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import * as StaticState from '@molstar/engine/behavior/static/state';
import * as StaticRepresentation from '@molstar/engine/behavior/static/representation';
import * as StaticCamera from '@molstar/engine/behavior/static/camera';
import * as StaticMisc from '@molstar/engine/behavior/static/misc';

export const BuiltInPluginBehaviors = {
  State: StaticState,
  Representation: StaticRepresentation,
  Camera: StaticCamera,
  Misc: StaticMisc,
};
