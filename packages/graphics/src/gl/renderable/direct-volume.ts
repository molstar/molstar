/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Tadej Satler <tadej.satler@gmail.com>
 */

import { createRenderable, type Renderable, type RenderableState, type ViewLevels } from '../renderable.js';
import type { GraphicsContext, GraphicsResources, PipelineRequest } from '../context.js';
import type { Transparency } from '../render-item.js';
import {
  AttributeSpec,
  type Values,
  UniformSpec,
  GlobalUniformSchema,
  InternalSchema,
  TextureSpec,
  ElementsSpec,
  DefineSpec,
  type InternalValues,
  GlobalTextureSchema,
  BaseSchema,
  ValueSpec,
  type GlobalDefineValues,
  type GlobalDefines,
  createGlobalDefineValues,
  GlobalDefineSchema,
} from './schema.js';
import { DirectVolumeShaderCode } from '../shader-code.js';
import { ValueCell } from '@molstar/core/util';
import {
  createDirectVolumeLevels,
  DirectVolumeLevelsSchema,
  type DirectVolumeLevelsValues,
} from './direct-volume-levels.js';

export const DirectVolumeSchema = {
  ...BaseSchema,

  aPosition: AttributeSpec('float32', 3, 0),
  elements: ElementsSpec('uint32'),

  uBboxMin: UniformSpec('v3'),
  uBboxMax: UniformSpec('v3'),
  uBboxSize: UniformSpec('v3'),
  uMaxSteps: { ...UniformSpec('i'), loopBound: true },
  uStepScale: UniformSpec('f'),
  uJumpLength: UniformSpec('f'),
  uTransform: UniformSpec('m4'),
  uGridDim: UniformSpec('v3'),
  tTransferTex: TextureSpec('image-uint8', 'r', 'ubyte', 'linear'),
  /** the transfer function's opacity between two values (`preIntegration`, `createPreIntegratedTransferTexture`) */
  tPreIntegratedTex: TextureSpec('image-uint8', 'r', 'ubyte', 'linear', undefined, { usedIf: ['dPreIntegration'] }),
  dPreIntegration: DefineSpec('boolean'),
  uTransferScale: UniformSpec('f', 'material'),
  /** the pixels a cell of a coarser level may cover, 0: no levels (`direct-volume-levels.ts`) */
  lodTolerance: ValueSpec('number'),
  /** the opacity at which the marking and pick variants put the volume's surface */
  uSurfaceOpacity: UniformSpec('f'),
  /** `renderMode`: composite blends the samples of a ray, maximum keeps its brightest one, attenuated its brightest
   * dimmed by the density in front, additive sums them */
  dRenderMode: DefineSpec('string', ['composite', 'maximum', 'attenuated', 'additive']),
  /** the value the `maximum` mode's window starts at: a sample below it adds nothing */
  uMaximumStart: UniformSpec('f'),
  /** `attenuation`: the dimming of the `attenuated` mode, the gain of the `additive` one */
  uAttenuation: UniformSpec('f'),
  /** the grid's bricks (`BrickRange`), their visibility under the transfer function per brick and the bricks per axis */
  brickRange: ValueSpec('unknown'),
  tBrickTex: TextureSpec('image-uint8', 'r', 'ubyte', 'nearest'),
  uBrickTexDim: UniformSpec('v2'),
  uBrickDim: UniformSpec('v3'),

  dGridTexType: DefineSpec('string', ['2d', '3d']),
  uGridTexDim: UniformSpec('v3'),
  tGridTex: TextureSpec('texture', 'rgba', 'ubyte', 'linear', undefined, { dimension: { define: 'dGridTexType' } }),

  uCellDim: UniformSpec('v3'),
  uCartnToUnit: UniformSpec('m4'),
  uUnitToCartn: UniformSpec('m4'),
  dPackedGroup: DefineSpec('boolean'),
  dAxisOrder: DefineSpec('string', ['012', '021', '102', '120', '201', '210']),

  dIgnoreLight: DefineSpec('boolean'),
  dCelShaded: DefineSpec('boolean'),
  dXrayShaded: DefineSpec('string', ['off', 'on', 'inverted']),

  meta: ValueSpec('unknown'),
};
export type DirectVolumeSchema = typeof DirectVolumeSchema;
export type DirectVolumeValues = Values<DirectVolumeSchema>;

/** The schema of the renderable: the object's with the global and internal ones (one object, shared by the items) */
export const DirectVolumeRenderableSchema = {
  ...GlobalUniformSchema,
  ...GlobalTextureSchema,
  ...GlobalDefineSchema,
  ...InternalSchema,
  ...DirectVolumeSchema,
  ...DirectVolumeLevelsSchema,
};

/**
 * Selects (`select`) the program of the levels or the one without, as `isWanted`, to draw `getRequests` of the selected
 * with; the other meanwhile, where that is compiled and the wanted one is not: no frame waits for it. `isDrawn`: the one
 * selected now
 */
export function selectCompiled(
  resources: GraphicsResources,
  isWanted: boolean,
  isDrawn: boolean,
  select: (levels: boolean) => void,
  getRequests: () => readonly PipelineRequest[],
) {
  const isReady = () => resources.arePipelinesReady(getRequests());
  if (isWanted === isDrawn && isReady()) return;
  let isCompiled = false;
  const plan = () => {
    select(isWanted);
    isCompiled = isReady();
    if (!isCompiled) void resources.preparePipelines(getRequests());
  };
  if (resources.isCollecting) {
    plan();
    return;
  }
  // as a job: a program made for a frame holds the frames till it is linked (WebGL)
  const jobs = resources.collectCompiles(plan);
  // (and to it again: what is made while collecting no frame is known to draw with)
  select(!isWanted);
  if (isCompiled) {
    select(isWanted);
  } else if (isReady()) {
    if (jobs.length === 0) return;
    const compiled = Promise.all(jobs.map((j) => j.start()));
    void resources.pending.track(compiled, 'levels of a direct volume', { holdsFrames: false, compiles: true });
  } else {
    for (const job of jobs) job.drop();
    select(isWanted);
    void resources.preparePipelines(getRequests());
  }
}

export function DirectVolumeRenderable(
  ctx: GraphicsContext,
  id: number,
  values: DirectVolumeValues,
  state: RenderableState,
  materialId: number,
  transparency: Transparency,
  globals: GlobalDefines,
): Renderable<DirectVolumeValues> {
  const schema = DirectVolumeRenderableSchema;
  const globalValues = createGlobalDefineValues(globals);
  const levels = createDirectVolumeLevels(ctx, values, globalValues.dLinearColor);
  const renderValues: DirectVolumeValues & DirectVolumeLevelsValues & InternalValues & GlobalDefineValues = {
    ...values,
    ...levels.values,
    uObjectId: ValueCell.create(id),
    ...globalValues,
  };
  const shaderCode = DirectVolumeShaderCode;
  const renderItem = ctx.createGraphicsRenderItem(
    'triangles',
    shaderCode,
    schema,
    renderValues,
    materialId,
    transparency,
  );
  const renderable = createRenderable(renderItem, renderValues, state, { sync: () => {}, destroy: levels.destroy });
  const setLevels = (value: boolean) => {
    if (renderValues.dLevels.ref.value === value) return;
    ValueCell.update(renderValues.dLevels, value);
    renderable.update();
  };
  const viewLevels: ViewLevels = {
    prepare: (camera, groupView, scale, isDrawing) => {
      const { isMade, isChanged } = levels.prepare(camera, groupView, scale, isDrawing);
      if (isChanged) renderable.update();
      // what is collected next is of the program the view wants
      if (!isDrawing) setLevels(levels.isWanted);
      return isMade;
    },
    selectProgram: (getRequests) => {
      const isDrawn = renderValues.dLevels.ref.value;
      if (levels.isWanted || isDrawn) selectCompiled(ctx.resources, levels.isWanted, isDrawn, setLevels, getRequests);
    },
  };
  return Object.assign(renderable, { viewLevels });
}
