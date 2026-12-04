/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `effects` feature (plugin › Effects): v5's structure effects without a state action of their own: Explode and
// Unwind assembly (a unit-transform state of each representation), theme strength (how strongly each theme's layers
// show) and the structure's bounding box. Each a command of one step (undo takes it back); its transformer's cell is
// the document, the same cell the animations drive (plugin › Canvas › Animation). The runs are a chunk (`run.ts`).

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ColorNames } from '@molstar/core/util/color/names';
import { StructureBoundingBox3D } from '@molstar/plugin/state/transforms/structure/bounding-box';
import {
  ExplodeStructureRepresentation3D,
  UnwindStructureAssemblyRepresentation3D,
} from '@molstar/plugin/state/transforms/structure/animation';
import { ThemeStrengthRepresentation3D } from '@molstar/plugin/state/transforms/structure/effects/theme-strength';
import { lazyCommands } from '../../commands/lazy.js';
import type { Cmd } from '../../commands/table.js';
import { optional } from '../../models/scene-edit.js';
import type { StructFeature } from '../../spec.js';
import type { TargetInput } from '../component/target.js';

export interface TimeEffectArgs {
  /** The structures it applies to (their representations); default the current structures. */
  readonly target?: TargetInput;
  /** How far, 0 to 1; 0 takes the effect away. Default 1. */
  readonly t?: number;
}

export interface ThemeStrengthArgs {
  readonly target?: TargetInput;
  /** Each 0 to 1 (default 1, v5's); all 1 takes the effect away. A layer kind absent keeps its strength. */
  readonly overpaint?: number;
  readonly transparency?: number;
  readonly emissive?: number;
  readonly substance?: number;
  readonly wiggle?: number;
}

export interface BoundingBoxArgs {
  readonly target?: TargetInput;
  /** Default on; false removes the box. */
  readonly on?: boolean;
  /** The box's edges, default 0.05 (v5's). */
  readonly radius?: number;
  /** Default red (v5's). */
  readonly color?: string | number;
}

declare module '../../commands/table.js' {
  interface StructCommandTable {
    /** v5's Explode: each unit of the structures' representations moved out from the center by `t` of its radius. */
    'structure.explode': Cmd<TimeEffectArgs>;
    /** v5's Unwind assembly: each unit moved from the origin to its place in the assembly by `t`. */
    'structure.unwind': Cmd<TimeEffectArgs>;
    /** v5's theme strength: how strongly the overpaint, transparency, emissive, substance and wiggle layers show. */
    'structure.theme-strength': Cmd<ThemeStrengthArgs>;
    /** v5's bounding box: the structure's box drawn as a shape. */
    'structure.bounding-box': Cmd<BoundingBoxArgs>;
  }
}

const target = () => optional(PD.Value<TargetInput>(''));
const time = () => optional(PD.Numeric(1, { min: 0, max: 1, step: 0.01 }));
const strength = () => optional(PD.Numeric(1, { min: 0, max: 1, step: 0.01 }));

export const Effects: StructFeature = {
  id: 'effects',
  title: 'Effects',
  depends: ['scene', 'representation'],
  session: {
    transformers: [
      ExplodeStructureRepresentation3D,
      UnwindStructureAssemblyRepresentation3D,
      ThemeStrengthRepresentation3D,
      StructureBoundingBox3D,
    ],
  },
  commands: (ctx) =>
    lazyCommands(
      [
        {
          id: 'structure.explode',
          title: 'Explode',
          category: 'Structure',
          effect: 'commit',
          needs: ['loaded-structure'],
          params: () => ({ target: target(), t: time() }),
        },
        {
          id: 'structure.unwind',
          title: 'Unwind assembly',
          category: 'Structure',
          effect: 'commit',
          needs: ['loaded-structure'],
          params: () => ({ target: target(), t: time() }),
        },
        {
          id: 'structure.theme-strength',
          title: 'Theme strength',
          category: 'Structure',
          effect: 'commit',
          needs: ['loaded-structure'],
          params: () => ({
            target: target(),
            overpaint: strength(),
            transparency: strength(),
            emissive: strength(),
            substance: strength(),
            wiggle: strength(),
          }),
        },
        {
          id: 'structure.bounding-box',
          title: 'Bounding box',
          category: 'Structure',
          effect: 'commit',
          needs: ['loaded-structure'],
          params: () => ({
            target: target(),
            on: optional(PD.Boolean(true)),
            radius: optional(PD.Numeric(0.05, { min: 0.01, max: 4, step: 0.01 })),
            color: optional(PD.Value<string | number>(ColorNames.red)),
          }),
        },
      ],
      () => import('./run.js'),
      (m) => m.effectRuns(ctx),
    ),
};
