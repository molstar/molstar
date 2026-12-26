/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The transformers the built-in features build cells through (plugin › Session › Data): the session language's kinds
// for them. The formats' are not here: each registered format's provider lists its own. Never read from the engine's
// process-wide registry (which holds whatever any module registered); `_test/kinds.test.ts` compares the two.
// The engine imports these modules already: listing them adds nothing to a bundle.

import type { StateTransformer } from '@molstar/core/state';
import * as Cif from '@molstar/engine/state/formats/cif';
import * as Fetch from '@molstar/engine/state/transforms/data/fetch';
import * as Json from '@molstar/engine/state/transforms/data/json';
import * as Group from '@molstar/engine/state/transforms/misc/group';
import * as Clipping from '@molstar/engine/state/transforms/structure/effects/clipping';
import * as Emissive from '@molstar/engine/state/transforms/structure/effects/emissive';
import * as Overpaint from '@molstar/engine/state/transforms/structure/effects/overpaint';
import * as Substance from '@molstar/engine/state/transforms/structure/effects/substance';
import * as Transparency from '@molstar/engine/state/transforms/structure/effects/transparency';
import * as Wiggle from '@molstar/engine/state/transforms/structure/effects/wiggle';
import * as Hierarchy from '@molstar/engine/state/transforms/structure/hierarchy';
import * as Measurement from '@molstar/engine/state/transforms/structure/measurement';
import * as StructureRepresentation from '@molstar/engine/state/transforms/structure/representation';
import * as Selection from '@molstar/engine/state/transforms/structure/selection';
import * as VolumeRepresentation from '@molstar/engine/state/transforms/volume/representation';

const isTransformer = (v: unknown): v is StateTransformer =>
  !!v &&
  typeof v === 'object' &&
  typeof (v as StateTransformer).id === 'string' &&
  typeof (v as StateTransformer).definition?.apply === 'function';

/** Every transformer a module exports (a feature's `session.transformers` from its modules). */
export function transformersOf(...modules: object[]): StateTransformer[] {
  const out = new Set<StateTransformer>();
  for (const m of modules) for (const v of Object.values(m)) if (isTransformer(v)) out.add(v);
  return [...out];
}

let builtIn: readonly StateTransformer[] | undefined;

/** The built-in features' transformers (data, structure, component, representation, volume, measurement). */
export function builtInTransformers(): readonly StateTransformer[] {
  builtIn ??= transformersOf(
    Fetch,
    Json,
    Group,
    Cif,
    Hierarchy,
    StructureRepresentation,
    Selection,
    Measurement,
    Overpaint,
    Clipping,
    Transparency,
    Substance,
    Emissive,
    Wiggle,
    VolumeRepresentation,
  );
  return builtIn;
}
