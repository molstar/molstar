/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { TubesShaderCode } from '@molstar/graphics/gl/shader-code';
import { chooseVisual } from '../../visual-factory.js';
import type { UnitsVisual } from '../units-visual.js';
import { PolymerTraceMeshVisual, PolymerTraceMeshVisualParams } from './polymer-trace-mesh.js';
import { PolymerTraceTubeParams, PolymerTraceTubeVisual } from './polymer-trace-tube.js';

// A polymer's trace: a built mesh, or (`tryUseGpu`, where the backend draws them) drawn from its control points, the
// surface made in the vertex stage (`polymer-trace-tube.ts`). One visual of one set of params: what either reads of
// them is the same (sizes, profiles, round caps, the quality's segments, `lodTolerance`); the mesh's own are its segments
// around, `detail` and its levels made on demand, the control points' the finest grid of a custom quality.

export const PolymerTraceParams = {
  ...PolymerTraceTubeParams,
  ...PolymerTraceMeshVisualParams,
  tubeLevel: PolymerTraceTubeParams.tubeLevel,
  tryUseGpu: PD.Boolean(false, {
    description:
      'Draw the trace from control points, its surface made on the GPU (WebGPU; else the built mesh): no mesh to build or hold, levels of detail without a build. Experimental.',
  }),
};
export type PolymerTraceParams = typeof PolymerTraceParams;

/** Whether `graphics` draws a trace from control points (no context: the mesh, as an export reads) */
export function canDrawPolymerTraceTube(graphics?: GraphicsContext) {
  return !!graphics && graphics.isProgramSupported(TubesShaderCode);
}

export const PolymerTraceVisual = chooseVisual(
  {
    gpu: PolymerTraceTubeVisual as unknown as (materialId: number) => UnitsVisual<PolymerTraceParams>,
    mesh: PolymerTraceMeshVisual as unknown as (materialId: number) => UnitsVisual<PolymerTraceParams>,
  },
  (props: PD.Values<PolymerTraceParams>, graphics?: GraphicsContext) =>
    props.tryUseGpu && canDrawPolymerTraceTube(graphics) ? 'gpu' : 'mesh',
);
