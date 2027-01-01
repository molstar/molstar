/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { OcclusionPyramid } from './compute/cell-cull.js';
import { type SplatOrderGpu, updateSplatOrder } from './renderable/gaussian-splats-order.js';
import { createSplatSorter, isSplatSortSupported, SplatSortKernels } from './compute/splat-sort.js';
import type { GaussianSplatsValues } from './renderable/gaussian-splats.js';
import { updateSplatLight } from './renderable/gaussian-splats-light.js';
import { Viewport } from '@molstar/core/util/viewport';
import type { RenderCamera } from './camera.js';
import type { Scene } from './scene.js';
import type { GraphicsContext, PipelineRequest, TargetDescriptor } from './context.js';
import type { KernelRequest } from './compute.js';
import { hasPixelClip } from './clip-storage.js';
import { getSphereRasterKernels } from './compute/sphere-raster.js';
import { Mat3, Mat4, Vec3, Vec4, Vec2 } from '@molstar/core/math/linear-algebra';
import { Euler } from '@molstar/core/math/linear-algebra/3d/euler';
import { type GraphicsRenderable, type Frame, createFrame, LevelSpread, LodView } from './renderable.js';
import { getDrawnBoundingSphere } from './renderable/util.js';
import { getLodDistances } from './lod-range.js';
import { type DrawnLevels, type ObjectDraws, readDrawnLevels } from './drawn-levels.js';
import {
  DrawFact,
  DrawRow,
  DrawState,
  type DrawTable,
  getDrawFacts,
  getDrawState,
  hasCameraBounds,
} from './draw-table.js';
import { Color } from '@molstar/core/util/color';
import { ValueCell, deepEqual } from '@molstar/core/util';
import {
  type EnvironmentMode,
  GlobalUniformSchema,
  type GlobalUniformValues,
  MaxLightCount,
} from './renderable/schema.js';
import type { GraphicsRenderVariant, ProgramItem } from './render-item.js';
import type { ObjectSignature } from './precompile.js';
import { getRenderableProgramSource } from './render-object.js';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { clamp } from '@molstar/core/math/interpolate';
import { degToRad } from '@molstar/core/math/misc';
import { hasCubeLevelsTexture, type Texture, type Textures } from './texture.js';
import { arrayMapUpsert } from '@molstar/core/util/array';
import { Frustum3D } from '@molstar/core/math/geometry/primitives/frustum3d';
import { Plane3D } from '@molstar/core/math/geometry/primitives/plane3d';
import { Sphere3D } from '@molstar/core/math/geometry';
import { Clip } from '@molstar/core/util/clip';
import { RenderState } from './render-state.js';
import {
  Flag,
  getObjectFacts,
  getObjectState,
  getPassDraws,
  getSolidInteriorFillStates,
  getSolidInteriorMarkState,
  isPassDrawn,
  type Pass as PassDrawsPass,
  PassDraws,
} from './renderer/pass-draws.js';
import type { EnvironmentImage } from './renderer/environment-image.js';
import {
  type EnvironmentLight,
  EvenLight,
  type EnvironmentSourceName,
  getEnvironmentLight,
  getRoomLight,
} from './renderer/environment-light.js';
import { createRendererDrawLists, type PassPart, WholePass } from './renderer/draw-lists.js';
import { createSolidInteriorCaps } from './renderer/solid-interior-caps.js';
import { createGpuCulling, type SphereRasterOf } from './renderer/gpu-culling.js';
import { createViewNumbers } from './renderer/view-numbers.js';
import { createRenderPassAttachments } from './render-pass-attachments.js';

export interface RendererStats {
  programCount: number;
  shaderCount: number;

  attributeCount: number;
  elementsCount: number;
  framebufferCount: number;
  renderbufferCount: number;
  textureCount: number;
  vertexArrayCount: number;

  drawCount: number;
  instanceCount: number;
  instancedDrawCount: number;
}

export enum PickType {
  None = 0,
  Object = 1,
  Instance = 2,
  Group = 3,
}

export enum MarkingType {
  None = 0,
  Depth = 1,
  Mask = 2,
}

interface Renderer {
  readonly stats: RendererStats;
  readonly props: Readonly<RendererProps>;
  readonly light: Readonly<Light>;
  readonly ambientColor: Vec3;
  /** the room around the scene, a factor on the ambient light by direction; none where off */
  readonly environment: Renderer.Environment | undefined;
  /** What `environment` is lit with where it is of images (`skybox`, `image`); none: an even light, e.g. until loaded */
  setEnvironmentImage: (image: EnvironmentImage | undefined) => void;

  /**
   * Calls `draw` with the colour uniforms (background and fog, highlight, select and dim, lights, ambient) in display
   * values where the colour space is linear, restored after: what is drawn after the output step (the helpers'
   * overlay, in sRGB values)
   */
  withDisplayColors: <T>(draw: () => T) => T;

  clear: (toBackgroundColor: boolean, ignoreTransparentBackground?: boolean, forceToTransparency?: boolean) => void;
  clearDepth: (packed?: boolean) => void;
  /**
   * `tellView` (default true): the scene's objects that go by a view (their levels of detail made as one wants them) are
   * told it, and those it changes updated; false for a camera that is not the drawn one (a ray's: its view asks for
   * nothing) and for an update with a render pass open (a pick's: such an update may copy or compute, which ends the
   * pass)
   */
  update: (camera: RenderCamera, scene: Scene, frame: Frame, tellView?: boolean) => void;
  /**
   * Culls on the GPU (merged render objects, `Renderable.prepareCull`) with the planes of the last `update`: outside of
   * passes (compute), before the passes of the frame that draw with it; others draw the CPU culling's lists
   */
  /** `clipGhost`: the ghost pass draws this frame (`renderClipGhost`), its lists culled on the GPU too */
  prepareCull: (scene: Scene.Group, twoPhase?: boolean, clipGhost?: boolean) => void;
  /**
   * The gaussian splats of `scene` back to front for `camera` (their order, `tSplatOrder` or on the GPU `sSplatOrder`),
   * sorted again where the view turned: outside of passes (compute), before the passes of the view that draw them
   */
  prepareGaussianSplats: (scene: Scene, camera: RenderCamera) => void;
  /**
   * Makes the coarser levels of the direct volumes that `camera`'s view wants, drawn at `scale` of its resolution (none
   * of those it has), no pass open; where not `isDrawing` (preparing) has what makes and draws them compiled
   */
  prepareVolumes: (scene: Scene, camera: RenderCamera, scale: number, isDrawing: boolean) => void;
  /**
   * Asked of every pass that draws a view but a frame's first, whose `prepareCull` culls it (a pick, a further
   * iteration; a view of its own: a shadow map, a custom camera; marks redrawn over a frame by its `prepareCull` again),
   * after its `update`, no pass open: the objects culled on the GPU that hold no lists of the view (another was culled
   * since, or they changed) culled for it, not tested against a pyramid (`Renderable.prepareCullView`); nothing where all
   * do. They have no CPU fallback: a view not culled for them draws none of them (a warning once an object in debug
   * mode). `isWhole`: all of them, nothing left out as hidden by what is in front, split for the sphere raster (the
   * thickness: `prepareSphereRaster` of the `'back'` after it). `twoPhase`: what is hidden from behind left out, as
   * `prepareCull`'s, by `backs` (`OcclusionPyramid.isBack`), none yet: nothing
   */
  prepareCullView: (scene: Scene.Group, isWhole?: boolean, twoPhase?: boolean, backs?: OcclusionPyramid) => void;
  /** The objects whose second phase is to run after the last cull with `twoPhase` (none: no second part) */
  readonly cullSecondPending: number;
  /**
   * After the opaque pass's first part, no pass open: the second phase of GPU culling against `pyramid`, of the depth so
   * far, and of the sphere raster; none: left out. Then `renderOpaqueSecond` (the thickness' `renderDepthOpaqueBackSecond`)
   */
  prepareCullSecond: (scene: Scene.Group, pyramid: OcclusionPyramid | undefined) => void;
  /** The opaque pass's second part: what the second phase found, on the first part's target */
  renderOpaqueSecond: (group: Scene.Group, camera: RenderCamera) => void;
  /**
   * The tracing pass's second part (illumination's input), as `renderOpaqueSecond`; the passes after it draw both
   * phases
   */
  renderTracingSecond: (group: Scene.Group, camera: RenderCamera) => void;
  /**
   * Draws the small opaque spheres of `scene` by the sphere raster (`sphereRaster`, WebGPU with `atomicMinMax64`) for
   * the next `renderOpaque` or `renderTracing`, which resolves them; after `update` and `prepareCull`, no pass open
   * (compute). `of`: `'view'` (the default), or of illumination, whose image accumulates what is drawn once, so that no
   * copy may be missing till the next frame: `'input'` for `renderTracing`, `'back'` their farthest backs for the next
   * `renderDepthOpaqueBack`, after `prepareCullView` with `isWhole`
   */
  prepareSphereRaster: (scene: Scene.Group, camera: RenderCamera, of?: SphereRasterOf) => void;
  /** The objects the last `prepareCull` (or `prepareCullView` with `isWhole`) culled on the GPU */
  readonly gpuCulledCount: number;
  setTime: (time: number) => void;

  /** `occluder`: for an overlay (`dOverlay`), the scene's opaque depth its occlusion tests against */
  renderPick: (
    group: Scene.Group,
    camera: RenderCamera,
    variant: 'pick' | 'depth',
    pickType: PickType,
    occluder?: Renderer.Occluder | null,
  ) => void;
  renderDepth: (group: Scene.Group, camera: RenderCamera) => void;
  renderDepthOpaque: (group: Scene.Group, camera: RenderCamera) => void;
  renderDepthOpaqueBack: (group: Scene.Group, camera: RenderCamera) => void;
  /** Its second part, after `prepareCullView` with `twoPhase` and `prepareCullSecond` */
  renderDepthOpaqueBackSecond: (group: Scene.Group, camera: RenderCamera) => void;
  renderDepthTransparent: (group: Scene.Group, camera: RenderCamera, depthTexture: Texture) => void;
  /**
   * The ghost pass: what the clip objects remove, as depth (the `depth` variant, `uClipGhost`), of
   * the objects with a ghost (`DrawFact.ClipGhost`) the clip objects reach; `scale`: of a target at that fraction of
   * the resolution (the viewport set so), sizes in pixels scaled with it
   */
  renderClipGhost: (group: Scene.Group, camera: RenderCamera, scale?: number) => void;
  renderMarkingDepth: (group: Scene.Group, camera: RenderCamera) => void;
  /** `markInvisible`: marked fragments of opacity 0 drawn into the mask (their edge where they are), else discarded */
  renderMarkingMask: (
    group: Scene.Group,
    camera: RenderCamera,
    depthTexture: Texture | null,
    markInvisible?: boolean,
  ) => void;
  /** `depthTexture`: the transparent layer's depth and alpha, dimming emitters behind it; null without the layer */
  renderEmissiveOpaque: (
    group: Scene.Group,
    camera: RenderCamera,
    depthTexture: Texture | null,
    occludeWithOpaqueDepth: boolean,
  ) => void;
  renderEmissiveTransparent: (group: Scene.Group, camera: RenderCamera, depthTexture: Texture) => void;
  renderTracing: (group: Scene.Group, camera: RenderCamera) => void;
  renderBlended: (group: Scene, camera: RenderCamera) => void;
  /**
   * An overlay (`dOverlay`), as `renderBlended`, over the scene's opaque depth (`occluder`): the transparent pass also
   * draws the occluded parts of opaque objects (`uOccludedAlpha` < 1)
   */
  renderOverlay: (group: Scene.Group, camera: RenderCamera, occluder: Renderer.Occluder | null) => void;
  renderOpaque: (group: Scene.Group, camera: RenderCamera) => void;
  renderBlendedTransparent: (group: Scene.Group, camera: RenderCamera) => void;
  /**
   * Gaussian splats, blended over what is drawn (after the other transparency's composite), tested against the
   * attached opaque depth, not writing it
   */
  renderGaussianSplats: (group: Scene.Group, camera: RenderCamera) => void;
  /**
   * The light of Gaussian splats that add theirs (`SplatLightPass`), summed per channel onto a target without depth, in
   * any order; the scene's opaque depth in `depthTexture`
   */
  renderSplatLight: (group: Scene.Group, camera: RenderCamera, depthTexture: Texture) => void;
  renderVolume: (group: Scene.Group, camera: RenderCamera, depthTexture: Texture) => void;
  renderWboitTransparent: (group: Scene.Group, camera: RenderCamera, depthTexture: Texture) => void;
  renderDpoitTransparent: (
    group: Scene.Group,
    camera: RenderCamera,
    depthTexture: Texture,
    dpoitTextures: { depth: Texture; frontColor: Texture },
  ) => void;

  /**
   * The pipelines `pass` draws the objects of `group` with into a target like `target`, for
   * `resources.preparePipelines`: every object the pass would draw regardless of visibility and culling, and with `all`
   * also those that the objects' current state leaves out (e.g. unmarked objects for the marking passes). With
   * `kernels`, the compute kernels drawing them dispatches added to it (the GPU culling's, the sphere raster's), for
   * `ComputeContext.prepareKernels`
   */
  collect: (
    pass: Renderer.Pass,
    group: Scene.Group,
    target: TargetDescriptor,
    options?: Renderer.CollectOptions,
  ) => PipelineRequest[];
  /**
   * The pipelines `pass` draws objects of the signatures with, through their program items
   * (`createSignatureProgramItem`): what drawing those objects would request, without them, for each way they may draw
   * (`ObjectSignature.opaque`, ...); `all` and `kernels` as for `collect` (an item's own: `getSignatureKernels`)
   */
  collectSignatures: (
    pass: Renderer.Pass,
    items: readonly Renderer.SignatureItem[],
    target: TargetDescriptor,
    options?: Renderer.CollectOptions,
  ) => PipelineRequest[];

  setProps: (props: Partial<RendererProps>) => void;
  setViewport: (x: number, y: number, width: number, height: number) => void;
  setTransparentBackground: (value: boolean) => void;
  setDrawingBufferSize: (width: number, height: number) => void;
  /**
   * `value`: the pixels of the target per CSS pixel of the view (lines and points sized in pixels); `viewRatio`: those
   * of the camera's viewport (screen-sized objects: `uCssHeight`), another where the target is of another resolution (a
   * pick). Set for each frame, pick and image: the scale a view is shown at is in both, the context's ratio is not it
   */
  setPixelRatio: (value: number, viewRatio?: number) => void;
  setOcclusionTest: (f: ((s: Sphere3D) => boolean) | null) => void;
  /**
   * The views updated from here on an image's renders (`LodView.still`): they tell nothing of what they want, the
   * image's view primed before them (`primeView`); set back by the caller
   */
  setStillViews: (still: boolean) => void;
  /**
   * `camera`'s view told the objects of `scene` that make finer levels as a view wants them, nothing drawn: the
   * objects that go by the view (`Scene.tellView`), the CPU's wants of every visible object whatever the time since the
   * last (`Renderable.tellWants`), and a cull on the GPU of those culled there (`prepareCullView`: a page store's
   * records, read back for `Renderable.whenViewMade`). An image's view, before it is drawn (`levels-of-detail.md §5`)
   */
  primeView: (camera: RenderCamera, scene: Scene) => void;
  /**
   * The copies of `scene`'s objects `camera`'s view draws at each level of detail, nothing drawn: the view culled as a
   * frame's but not by what hides them (no occlusion), so their sum is of the copies in view; it tells nothing of what
   * it wants. The levels as made now (`levels-of-detail.md §9`)
   */
  readDrawnLevels: (camera: RenderCamera, scene: Scene) => Promise<DrawnLevels>;
  /** The test of `setOcclusionTest`, e.g. to draw what the scene's depth does not hide (an overlay) and restore it */
  readonly occlusionTest: ((s: Sphere3D) => boolean) | null;
  /**
   * The depth pyramid GPU culling tests occlusion against (`prepareCull`, the previous frame's), null for none (e.g.
   * where passes need what is hidden, illumination)
   */
  setOcclusionPyramid: (get: (() => OcclusionPyramid | undefined) | null) => void;

  dispose: () => void;
}

const getEnvironmentPlacement = (fixedTo: 'camera' | 'scene') => ({
  fixedTo: PD.Select(fixedTo, PD.arrayToOptions(['camera', 'scene'] as const), {
    description:
      'Camera: as the lights, the scene looks the same lit from every side. Scene: the light turns with the scene.',
  }),
  rotation: PD.Group(
    {
      x: PD.Numeric(0, { min: 0, max: 360, step: 1 }, { immediateUpdate: true }),
      y: PD.Numeric(0, { min: 0, max: 360, step: 1 }, { immediateUpdate: true }),
      z: PD.Numeric(0, { min: 0, max: 360, step: 1 }, { immediateUpdate: true }),
    },
    { isFlat: true, description: 'In degrees.' },
  ),
});
const getEnvironmentLook = (saturation: number) => ({
  saturation: PD.Numeric(
    saturation,
    { min: 0, max: 1, step: 0.01 },
    { description: 'Of its colors; 0 is gray light, which keeps the colors of the data.' },
  ),
  reflections: PD.Boolean(true, {
    description: 'Glossy and metal surfaces mirror it. Off, they only get its light by the side they face.',
  }),
});
/** The file of a picture of all directions, that lights the scene or is shown behind it */
export const PanoramaSourceParam = PD.MappedStatic(
  'url',
  { url: PD.Text(''), file: PD.File({ accept: '.hdr,image/*' }) },
  { description: 'A picture of all directions (equirectangular, twice as wide as high): HDR (.hdr), JPEG, PNG…' },
);
const RoomParams = { ...getEnvironmentPlacement('camera'), ...getEnvironmentLook(1) };
// (gray by default: the colors of an image, unlike a room's, are any)
const EnvironmentImageParams = {
  source: PanoramaSourceParam,
  ...getEnvironmentPlacement('scene'),
  ...getEnvironmentLook(0),
};

export const RendererParams = {
  backgroundColor: PD.Color(Color(0x000000), { description: 'Background color of the 3D canvas' }),

  pickingAlphaThreshold: PD.Numeric(
    0.5,
    { min: 0.0, max: 1.0, step: 0.01 },
    { description: 'The minimum opacity value needed for an object to be pickable.' },
  ),

  colorMarker: PD.Boolean(true, {
    description:
      'Tint marked and dim unmarked objects, by the marking pass when enabled, otherwise in the material color.',
  }),
  highlightColor: PD.Color(Color.fromNormalizedRgb(1.0, 0.4, 0.6)),
  // a mark's two tones (a marker's bits 8 and 4, marker-action.ts): under the highlight and the select; fuchsia and
  // brown, apart from the highlight's pink, the select's green and pLDDT's blues, yellow and orange
  markPrimaryColor: PD.Color(Color(0xc026d3)),
  markSecondaryColor: PD.Color(Color(0x8d6e63)),
  selectColor: PD.Color(Color.fromNormalizedRgb(0.2, 1.0, 0.1)),
  dimColor: PD.Color(Color.fromNormalizedRgb(1.0, 1.0, 1.0)),
  highlightStrength: PD.Numeric(0.3, { min: 0.0, max: 1.0, step: 0.1 }),
  selectStrength: PD.Numeric(0.3, { min: 0.0, max: 1.0, step: 0.1 }),
  dimStrength: PD.Numeric(0.0, { min: 0.0, max: 1.0, step: 0.1 }),
  markerPriority: PD.Select(1, [
    [1, 'Highlight'],
    [2, 'Select'],
  ]),

  xrayEdgeFalloff: PD.Numeric(1, { min: 0.0, max: 3.0, step: 0.1 }),
  celSteps: PD.Numeric(5, { min: 2, max: 16, step: 1 }),
  exposure: PD.Numeric(1, { min: 0.0, max: 3.0, step: 0.01 }),

  light: PD.ObjectList(
    {
      inclination: PD.Numeric(150, { min: 0, max: 180, step: 1 }),
      azimuth: PD.Numeric(320, { min: 0, max: 360, step: 1 }),
      color: PD.Color(Color.fromNormalizedRgb(1.0, 1.0, 1.0)),
      intensity: PD.Numeric(0.6, { min: 0.0, max: 5.0, step: 0.01 }),
    },
    (o) => Color.toHexString(o.color),
    {
      defaultValue: [
        {
          inclination: 150,
          azimuth: 320,
          color: Color.fromNormalizedRgb(1.0, 1.0, 1.0),
          intensity: 0.6,
        },
      ],
    },
  ),
  ambientColor: PD.Color(Color.fromNormalizedRgb(1.0, 1.0, 1.0)),
  ambientIntensity: PD.Numeric(0.4, { min: 0.0, max: 2.0, step: 0.01 }),
  environment: PD.MappedStatic(
    'off',
    {
      off: PD.Group({}),
      studio: PD.Group(RoomParams, { isFlat: true }),
      sky: PD.Group(RoomParams, { isFlat: true }),
      skybox: PD.Group(getEnvironmentLook(0), { isFlat: true }),
      image: PD.Group(EnvironmentImageParams, { isFlat: true }),
    },
    {
      label: 'Environment Light',
      options: [
        ['off', 'Off'],
        ['studio', 'Studio'],
        ['sky', 'Sky'],
        ['skybox', 'Background'],
        ['image', 'Image'],
      ],
      description:
        'A room around the scene that the ambient light comes from: brighter from some sides than from others, and mirrored by glossy and metal surfaces. Off, it is the same from everywhere. The ambient color and intensity scale it, the lights stay. Studio: a gray room with soft lamps, which shifts no colors. Sky: blue over brown ground. Background: the skybox or panorama shown, turned with it. Image: a file of all directions; of brighter light than white (.hdr) its lamps and sun are mirrored as such. Until an image is loaded, and without a skybox shown, the light is even.',
    },
  ),

  colorSpace: PD.Select<ColorSpace>(
    'display',
    [
      ['display', 'Display (sRGB)'],
      ['linear', 'Linear'],
    ],
    {
      description:
        'The space lighting, blending and fog work in: display, the colours as they are (sRGB values); linear, the colours decoded to linear light and encoded again at the output (physically blended: softer edges and mid-tones). Needs half-float render targets.',
    },
  ),

  enableAnimation: PD.Boolean(true, { description: 'Enable time-based animations.' }),
  drawLists: PD.Boolean(true, {
    description:
      'Replay the passes from recordings while they draw the same objects (WebGPU render bundles); objects changing every frame are drawn directly.',
  }),
  sphereRaster: PD.Select('auto', PD.arrayToOptions(['off', 'auto', 'on', 'only'] as const), {
    description:
      'Draw small opaque spheres by compute kernels instead of impostor quads (WebGPU with 64-bit atomics), what illumination traces too. "auto" draws those of objects culled on the GPU (merged, many instances: their instances split), where measured faster; "on" also those of unmerged objects (split per sphere, their quads drawn all the same: no faster); merged objects need GPU culling either way (`gpuCulling`); "only" (for testing) draws all spheres of the eligible objects by the kernels, whatever their size, and none as quads of the objects it draws whole (their spheres through the near plane are missing; an instance of a merged object through it drawn as quads).',
  }),
  levelSpread: PD.Numeric(
    LevelSpread,
    { min: 0, max: 1, step: 0.05 },
    {
      description:
        'How far the copies at one distance are apart in changing their level of detail: each at a distance of its own within this share of it (0.5: up to a quarter nearer or farther, by its placement). 0 changes them all at the same distance: no scatter of two levels, but a line across the view where they change, moving with the camera.',
    },
  ),
  freezeLevels: PD.Boolean(false, {
    isHidden: true,
    description:
      'For measurements: the levels of detail stay those of the view when this was set (its camera plane and level scales: the level of an instance, the fade of a level), while the frustum and the occlusion follow the camera (the sphere raster split by the frozen plane, within the camera near plane itself). An image drawn so against one drawn without is what the levels changed between the two views (the popping).',
  }),
  debugLevels: PD.Boolean(false, {
    label: 'Debug Levels',
    description:
      'For debugging: each draw tinted by its level of detail, red the finest (level 0) through orange, yellow, green, cyan to blue for level 5 and coarser; spheres, cylinders, meshes and tubes, the sphere raster too. A geometry that is one level of several (a surface level) by that level; points not tinted.',
  }),
  sphereRasterRadius: PD.Numeric(
    24,
    { min: 1, max: 64, step: 1 },
    {
      description:
        'The largest sphere radius on screen, in CSS pixels, the sphere raster draws; larger ones are quads.',
    },
  ),
  sphereRasterObjects: PD.Numeric(
    8,
    { min: 0, max: 256, step: 1 },
    {
      description:
        'With `sphereRaster` "auto": of the objects culled on the GPU for the raster only (many spheres, few instances), the most culled there and drawn by the raster, the largest visible ones; the others culled on the CPU and drawn as quads. Each costs its own dispatches a frame, whatever its size.',
    },
  ),
};
export type RendererProps = PD.Values<typeof RendererParams>;

/** The space colours are shaded in: `display` the sRGB values as they are, `linear` decoded to light */
export type ColorSpace = 'display' | 'linear';

/** `color` as a shader's colour in `colorSpace`: decoded to linear light where `linear` (`Color.toVec3Linear`) */
export function colorToVec3(out: Vec3, color: Color, colorSpace: ColorSpace): Vec3 {
  return colorSpace === 'linear' ? Color.toVec3Linear(out, color) : Color.toVec3Normalized(out, color);
}

/**
 * How the scene's programs are lit with `environment` (`GlobalDefines.dEnvironment`): what is mirrored needs a cube
 * texture of floats read by level (`hasCubeLevelsTexture`), else its diffuse light alone
 */
export function getEnvironmentMode(
  ctx: GraphicsContext,
  environment: RendererProps['environment'] | undefined,
): EnvironmentMode {
  if (!environment || environment.name === 'off') return 'off';
  return environment.params.reflections && hasCubeLevelsTexture(ctx.capabilities) ? 'mirrored' : 'diffuse';
}

export type Light = {
  count: number;
  direction: number[];
  color: number[];
};

/**
 * The ghost pass's levels of detail (`Renderer.renderClipGhost`), chosen as if a CSS pixel were this many times
 * larger: coarser, a removed particle as its few spheres
 */
const ClipGhostLevelScale = 4;

const tmpDir = Vec3();
const tmpColor = Vec3();
/**
 * The ambient and key light intensities in `colorSpace`: as set in display; in linear light converted so
 * that the shading looks as in display, only the mixing of light changed. Shaded in linear and encoded, the light term
 * shows about as its 1/2.2 power: the unlit side's ambient `a` becomes `a^2.2`, the fully lit side's `a + K` (K the
 * key lights' sum) becomes `(a + K)^2.2`, the key lights scaled in proportion
 */
export function getLightIntensities(
  ambientIntensity: number,
  light: RendererProps['light'],
  colorSpace: ColorSpace,
): { ambient: number; keyScale: number } {
  if (colorSpace !== 'linear') return { ambient: ambientIntensity, keyScale: 1 };
  let key = 0;
  for (let i = 0, il = Math.min(light.length, MaxLightCount); i < il; ++i) key += light[i].intensity;
  const ambient = Math.max(ambientIntensity, 0) ** 2.2;
  const lit = Math.max(ambientIntensity + key, 0) ** 2.2;
  return { ambient, keyScale: key > 0 ? Math.max(lit - ambient, 0) / key : 1 };
}

function getLight(props: RendererProps['light'], colorSpace: ColorSpace, keyScale: number, light?: Light): Light {
  const count = Math.min(props.length, MaxLightCount);
  const { direction, color } = light || {
    direction: new Array(count * 3).fill(0),
    color: new Array(count * 3).fill(0),
  };
  for (let i = 0; i < count; ++i) {
    const p = props[i];
    Vec3.directionFromSpherical(tmpDir, degToRad(p.inclination), degToRad(p.azimuth), 1);
    Vec3.toArray(tmpDir, direction, i * 3);
    Vec3.scale(tmpColor, colorToVec3(tmpColor, p.color, colorSpace), p.intensity * keyScale);
    Vec3.toArray(tmpColor, color, i * 3);
  }
  return { count, direction, color };
}

/**
 * The key lights and the ambient colour of `props` in display values (sRGB, as set, intensities applied), whatever
 * the colour space the renderer shades in: for an effect shading what it draws as the scene looks (`EffectIO.light`)
 */
export function getDisplayLight(
  light: RendererProps['light'],
  ambientColor: Color,
  ambientIntensity: number,
): Light & { ambient: Vec3 } {
  return {
    ...getLight(light, 'display', 1),
    ambient: Vec3.scale(Vec3(), Color.toVec3Normalized(Vec3(), ambientColor), ambientIntensity),
  };
}

export function getTransformedLightDirection(light: Light, t: Mat4): Light['direction'] {
  const tld = new Array(light.count * 3);
  for (let i = 0, il = light.count; i < il; ++i) {
    Vec3.fromArray(tmpDir, light.direction, i * 3);
    Vec3.transformDirection(tmpDir, tmpDir, t);
    Vec3.toArray(tmpDir, tld, i * 3);
  }
  return tld;
}

namespace Renderer {
  export type Environment = {
    /** `EnvironmentLight.diffuse`, in the colour space lit in */
    readonly light: number[];
    /** from the view space of `camera` to the room's */
    readonly getTransform: (out: Mat4, camera: RenderCamera) => Mat4;
  };

  /**
   * The scene's depth an overlay is drawn over: the opaque depth's texture (`tDepth`), the front transparent depth with
   * its alpha (`tDepthAlpha`, where the frame wrote it) and the planes they were drawn with
   */
  export type Occluder = {
    readonly depth: Texture;
    readonly depthAlpha?: Texture;
    readonly near: number;
    readonly far: number;
  };

  export type Pass = PassDrawsPass;

  export interface CollectOptions {
    /** also what the objects' current state leaves out */
    readonly all?: boolean;
    /** where the kernels drawing the objects dispatches are added */
    readonly kernels?: Set<readonly KernelRequest[]>;
  }

  /** an object of a precompile list: its signature, program item and the kernels drawing it dispatches */
  export interface SignatureItem {
    readonly signature: ObjectSignature;
    readonly item: ProgramItem;
    readonly kernels?: readonly KernelRequest[];
  }

  const enum Mask {
    All = 0,
    Opaque = 1,
    Transparent = 2,
  }

  /** 1x1 depth texture cleared to the far plane */
  function createFarDepthTexture(ctx: GraphicsContext) {
    const texture = ctx.resources.texture('image-depth', 'depth', 'ushort', 'nearest');
    texture.define(1, 1);
    const target = createRenderPassAttachments(ctx.resources, [], texture);
    ctx.beginRenderPass(target, { clear: { depth: 0 } });
    ctx.endRenderPass();
    target.destroy();
    return texture;
  }

  export function create(ctx: GraphicsContext, props: Partial<RendererProps> = {}): Renderer {
    const { stats } = ctx;
    const p = PD.merge(RendererParams, PD.getDefaultValues(RendererParams), props);
    const intensities = getLightIntensities(p.ambientIntensity, p.light, p.colorSpace);
    const light = getLight(p.light, p.colorSpace, intensities.keyScale);

    const viewport = Viewport();
    const initialDrawingBufferSize = ctx.getDrawingBufferSize();
    const drawingBufferSize = Vec2.create(initialDrawingBufferSize.width, initialDrawingBufferSize.height);
    // the colours in the shaders' space (`colorSpace`): decoded to linear light where linear
    const bgColor = colorToVec3(Vec3(), p.backgroundColor, p.colorSpace);

    let transparentBackground = false;
    let isOccluded: ((s: Sphere3D) => boolean) | null = null;

    // placeholders at the far plane (depth is reversed: 0, packed as zeros)
    const emptyDepthAlphaTexture = ctx.resources.texture('image-uint8', 'rgba', 'ubyte', 'nearest');
    emptyDepthAlphaTexture.define(1, 1);
    emptyDepthAlphaTexture.load({ array: new Uint8Array([0, 0, 0, 0]), width: 1, height: 1 });
    const emptyDepthTexture = ctx.capabilities.depthTexture ? createFarDepthTexture(ctx) : emptyDepthAlphaTexture;
    // every global texture from the start: the `dpoit` mode's programs sample the dpoit textures in all their color
    // draws, also those before the first dpoit pass sets them (the opaque pass), which would read whatever their units
    // hold, e.g. a texture attached to the target ('invalid operation' on WebGL)
    const sharedTexturesList: Textures = [
      ['tDepth', emptyDepthTexture],
      ['tDepthAlpha', emptyDepthAlphaTexture],
      ['tDpoitDepth', emptyDepthAlphaTexture],
      ['tDpoitFrontColor', emptyDepthAlphaTexture],
      // (read by programs of `dEnvironment` mirrored alone, `setEnvironment` has made it then)
      ['tEnvironment', emptyDepthAlphaTexture],
    ];

    /** The values each cell was last set to (`updateArray`) */
    const lastArrays = new Map<ValueCell<ArrayLike<number>>, Float64Array>();
    /**
     * Sets `cell` to the matrix or vector `a` (computed in place, into the arrays the cells hold) where it differs from
     * the values last set: unchanged, as at rest, no new box (`ValueCell.update` makes one) and no new version (the
     * uniform blocks' writers then write nothing)
     */
    const updateArray = <T extends ArrayLike<number>>(cell: ValueCell<T>, a: T) => {
      const n = a.length;
      let last = lastArrays.get(cell);
      if (last !== undefined && cell.ref.value === a && last.length === n) {
        let same = true;
        for (let i = 0; i < n && same; ++i) same = last[i] === a[i];
        if (same) return;
      }
      if (last === undefined || last.length !== n) lastArrays.set(cell, (last = new Float64Array(n)));
      for (let i = 0; i < n; ++i) last[i] = a[i];
      ValueCell.update(cell, a);
    };

    const model = Mat4();
    const view = Mat4();
    const invView = Mat4();
    const modelView = Mat4();
    const invModelView = Mat4();
    const invProjection = Mat4();
    const modelViewProjection = Mat4();
    const invModelViewProjection = Mat4();
    const invHeadRotation = Mat4();
    const modelViewEye = Mat4();
    const invModelViewEye = Mat4();

    const cameraDir = Vec3();
    const cameraPosition = Vec3();
    const cameraTarget = Vec3();
    const cameraPlane = Plane3D();
    const viewOffset = Vec2();
    /** the frame rect's offset `update` set: a camera drawing at its `targetScale` sets its own for its draws */
    const frameOffset = Vec2();
    const frustum = Frustum3D();
    /**
     * `cameraPlane` and `frustum` in the unscaled world (their constants over the camera scale), the instances' culling's
     * (`Renderable.cull`, the GPU's): of a point `p` the scaled planes' distances of `s p` over `s`, so culled and the
     * levels chosen as unscaled (XR's world scale); the same as them unscaled
     */
    const cullPlane = Plane3D();
    /** the camera's own plane, the levels' frozen or not (`RendererProps.freezeLevels`), and unscaled */
    const ownPlane = Plane3D();
    const cullOwnPlane = Plane3D();
    const cullFrustum = Frustum3D();
    /** a cap's surface as it cuts instances, for an object's cap (`drawObject`) */
    const capCut = {
      plane: cullPlane,
      ownPlane: cullOwnPlane,
      frustum: cullFrustum,
      distance: 0,
      clipObjects: undefined as Clip.Objects | undefined,
      clipIndex: -1,
      frame: undefined as unknown as Frame,
    };
    const lodView = LodView();
    /** the levels' spread as drawn (`levelSpread`, a share: 0 to 1): none without integers in shaders */
    const getLevelSpreadShare = () => {
      if (!ctx.capabilities.integerArithmetic) return 0;
      return Number.isFinite(p.levelSpread) ? clamp(p.levelSpread, 0, 1) : LevelSpread;
    };
    lodView.spread = getLevelSpreadShare();
    const getViewVersion = createViewNumbers();

    let modelScale = 1;
    /** an object's own range as distances (`isVisible`) */
    const ownRange: [number, number] = [0, 0];
    /** of the object being drawn, with `drawFacts` (`isVisible`, `setRowBoundingSphere`) */
    const boundingSphere = Sphere3D();
    /** the facts of the object being drawn (`DrawFact`): its render states and culling read them */
    let drawFacts = 0;
    let currentFrame: Frame = createFrame();
    /**
     * the ghost pass's culling (`renderClipGhost`), into lists of their own (the renderables' list sets): a view of its
     * own, its levels coarser (`ClipGhostLevelScale`), a version of its own
     */
    const ghostLodView = LodView();
    const updateGhostCull = () => {
      ghostLodView.depthScale = lodView.depthScale * ClipGhostLevelScale;
      ghostLodView.pixelSize = lodView.pixelSize * ClipGhostLevelScale;
      ghostLodView.layerScale = lodView.layerScale;
      ghostLodView.spread = lodView.spread;
      ghostLodView.version = LodView.getGhostVersion(lodView.version);
    };
    /** frames updated (`update` with another frame, counted): what the visible sets' changes are counted in */
    let frameCount = 0;
    /** the last frame counted (`frameCount`): one not counted (`primeView`) and back to it is one frame */
    let countedFrame: Frame | undefined;

    const environmentTransform = Mat4.identity();
    const environmentRotation = Mat4.identity();
    let environmentTexture: Texture | undefined;
    let environmentImage: EnvironmentImage | undefined;
    /** what the uniforms and the texture are of, as `setEnvironmentLight` has them */
    let environmentShown: readonly [light?: EnvironmentLight, ...of: unknown[]] = [];
    /** the room whose light is waited for */
    let roomAwaited: EnvironmentSourceName | undefined;
    /** that the context can't mirror it, said once */
    let mirroredNoted = false;
    /** How the room around the scene is turned, from the props: no other light, so none is made */
    const setEnvironmentRotation = () => {
      const { environment: e } = p;
      if (e.name === 'off') return;
      const rotation = (e.name === 'skybox' ? environmentImage?.rotation : e.params.rotation) ?? { x: 0, y: 0, z: 0 };
      // as the skybox's (`BackgroundPass`)
      const euler = Euler.create(degToRad(rotation.x), degToRad(rotation.y), degToRad(rotation.z));
      Mat4.fromMat3(environmentRotation, Mat3.fromEuler(Mat3(), euler, 'XYZ'));
    };
    /**
     * The light that `name` asks for. A room's first is made between frames (pending work that holds none): until then it
     * is the one before, an even one after none
     */
    const getLightOf = (name: Exclude<RendererProps['environment']['name'], 'off'>): EnvironmentLight => {
      if (name === 'skybox' || name === 'image') return environmentImage?.light ?? EvenLight;
      const light = getRoomLight(name);
      if (!(light instanceof Promise)) return light;
      if (roomAwaited !== name) {
        roomAwaited = name;
        const show = () => {
          if (roomAwaited !== name) return;
          roomAwaited = undefined;
          if (p.environment.name === name) setEnvironmentLight(p.colorSpace);
        };
        ctx.resources.pending.track(light.then(show), 'environment light', { holdsFrames: false });
      }
      return environmentShown[0] ?? EvenLight;
    };
    /** The room's light in `cs`, from the props; made again (some milliseconds) where it is another than shown */
    const setEnvironmentLight = (cs: ColorSpace) => {
      const { environment: e } = p;
      const isMirrored = getEnvironmentMode(ctx, e) === 'mirrored';
      if (e.name !== 'off' && e.params.reflections && !isMirrored && !mirroredNoted) {
        console.info('Not supported by the graphics backend, turned off: reflections of the environment light');
        mirroredNoted = true;
      }
      const light = e.name === 'off' ? undefined : getLightOf(e.name);
      const shown = [light, e.name === 'off' ? undefined : e.params.saturation, isMirrored, cs] as const;
      if (shown.every((v, i) => v === environmentShown[i])) return;
      environmentShown = shown;
      environmentTexture?.destroy();
      environmentTexture = undefined;
      if (light && e.name !== 'off') {
        const { diffuse, levels } = getEnvironmentLight(light, e.params.saturation, cs);
        ValueCell.update(globalUniforms.uEnvironmentLight, Array.from(diffuse));
        if (isMirrored) environmentTexture = ctx.resources.cubeLevelsTexture(levels);
      }
      arrayMapUpsert(sharedTexturesList, 'tEnvironment', environmentTexture ?? emptyDepthAlphaTexture);
    };
    const getEnvironmentTransform = (out: Mat4, camera: RenderCamera) => {
      const { environment: e } = p;
      const isInHeadset = !Mat4.isZero(camera.headRotation);
      // (in a headset the skybox turns with the head alone, `BackgroundPass`: its light comes from where it is shown)
      if (e.name === 'skybox' ? !isInHeadset : e.name !== 'off' && e.params.fixedTo === 'scene') {
        Mat4.transpose(out, Mat4.extractRotation(out, camera.view));
      } else if (!isInHeadset) {
        return Mat4.copy(out, environmentRotation);
      } else {
        Mat4.copy(out, camera.headRotation);
      }
      return Mat4.mul(out, environmentRotation, out);
    };

    const ambientColor = Vec3();
    Vec3.scale(ambientColor, colorToVec3(ambientColor, p.ambientColor, p.colorSpace), intensities.ambient);

    const globalUniforms: GlobalUniformValues = {
      uDrawId: ValueCell.create(0),

      uModel: ValueCell.create(Mat4.identity()),
      uView: ValueCell.create(view),
      uInvView: ValueCell.create(invView),
      uModelView: ValueCell.create(modelView),
      uInvModelView: ValueCell.create(invModelView),
      uInvProjection: ValueCell.create(invProjection),
      uProjection: ValueCell.create(Mat4()),
      uModelViewProjection: ValueCell.create(modelViewProjection),
      uInvModelViewProjection: ValueCell.create(invModelViewProjection),
      uHasHeadRotation: ValueCell.create(false),
      uInvHeadRotation: ValueCell.create(invHeadRotation),
      uHasEyeCamera: ValueCell.create(false),
      uModelViewEye: ValueCell.create(modelViewEye),
      uInvModelViewEye: ValueCell.create(invModelViewEye),

      uIsOrtho: ValueCell.create(1),
      uViewOffset: ValueCell.create(viewOffset),
      uModelScale: ValueCell.create(1),

      uPixelRatio: ValueCell.create(ctx.pixelRatio),
      uViewport: ValueCell.create(Viewport.toVec4(Vec4(), viewport)),
      uDrawingBufferSize: ValueCell.create(drawingBufferSize),

      uCameraPosition: ValueCell.create(cameraPosition),
      uCameraDir: ValueCell.create(cameraDir),
      uCameraPlane: ValueCell.create(Plane3D.toArray(cameraPlane, Vec4(), 0)),
      uNear: ValueCell.create(1),
      uFar: ValueCell.create(10000),
      uFog: ValueCell.create(true),
      uFogNear: ValueCell.create(1),
      uFogFar: ValueCell.create(10000),
      uFogColor: ValueCell.create(bgColor),

      uRenderMask: ValueCell.create(0),
      uMarkingDepthTest: ValueCell.create(false),
      uDepthBack: ValueCell.create(false),
      uClipGhost: ValueCell.create(false),
      uPickType: ValueCell.create(PickType.None),
      uMarkingType: ValueCell.create(MarkingType.None),
      uMarkInvisible: ValueCell.create(true),
      uLevelSpread: ValueCell.create(lodView.spread),
      uSolidInteriorPass: ValueCell.create(0),
      uSolidInteriorClip: ValueCell.create(-1),

      uTransparentBackground: ValueCell.create(false),

      uLightDirection: ValueCell.create(light.direction),
      uLightColor: ValueCell.create(light.color),
      uAmbientColor: ValueCell.create(ambientColor),

      uPickingAlphaThreshold: ValueCell.create(p.pickingAlphaThreshold),

      uHighlightColor: ValueCell.create(colorToVec3(Vec3(), p.highlightColor, p.colorSpace)),
      uMarkPrimaryColor: ValueCell.create(colorToVec3(Vec3(), p.markPrimaryColor, p.colorSpace)),
      uMarkSecondaryColor: ValueCell.create(colorToVec3(Vec3(), p.markSecondaryColor, p.colorSpace)),
      uSelectColor: ValueCell.create(colorToVec3(Vec3(), p.selectColor, p.colorSpace)),
      uDimColor: ValueCell.create(colorToVec3(Vec3(), p.dimColor, p.colorSpace)),
      uHighlightStrength: ValueCell.create(p.highlightStrength),
      uSelectStrength: ValueCell.create(p.selectStrength),
      uDimStrength: ValueCell.create(p.dimStrength),
      uMarkerPriority: ValueCell.create(p.markerPriority),
      uMarkerAverage: ValueCell.create(0),
      uDebugLevels: ValueCell.create(p.debugLevels),

      uXrayEdgeFalloff: ValueCell.create(p.xrayEdgeFalloff),
      uCssHeight: ValueCell.create(1),
      uDrawnCssHeight: ValueCell.create(1),
      uLayerScale: ValueCell.create(0),
      uFrameRect: ValueCell.create(Vec4.create(0, 0, 1, 1)),
      uOccluderNear: ValueCell.create(1),
      uOccluderFar: ValueCell.create(10000),
      uCelSteps: ValueCell.create(p.celSteps),
      uExposure: ValueCell.create(p.exposure),

      uTime: ValueCell.create(0),
      uEnableAnimation: ValueCell.create(p.enableAnimation),

      uEnvironmentLight: ValueCell.create(new Array<number>(27).fill(0)),
      uEnvironmentTransform: ValueCell.create(environmentTransform),
    };
    setEnvironmentRotation();
    setEnvironmentLight(p.colorSpace);
    const globals = ctx.createGlobalBindings(GlobalUniformSchema, Object.entries(globalUniforms), sharedTexturesList);

    /**
     * Whether clip objects remove all of `r` within `sphere` (unscaled): with clip objects and no clipping layer
     * (`DrawFact.ClipCull`), its bounding sphere clipped whole (`Clip.classifySphere`)
     */
    const clipSphere = Sphere3D();
    const isClippedWhole = (r: GraphicsRenderable, sphere: Sphere3D) => {
      const values = r.values as { dClipObjects?: ValueCell<boolean>; dClipping?: ValueCell<boolean> };
      if (!values.dClipObjects?.ref.value || values.dClipping?.ref.value) return false;
      const objects = (r.values as { clipObjects?: ValueCell<Clip.Objects> }).clipObjects?.ref.value;
      return !!objects && Clip.classifySphere(objects, sphere) === Clip.SphereClass.All;
    };

    /** drawing the ghost pass (`renderClipGhost`): what the clip objects remove, the visibility inverted */
    let clipGhost = false;
    /**
     * whether `r` has a ghost (`DrawFact.ClipGhost`) the clip objects reach: its bounding sphere clipped whole or cut
     * (`Clip.classifySphere` not none); with a clipping layer (flags exempting groups) not classified, so drawn
     */
    const isClipGhosted = (r: GraphicsRenderable, sphere: Sphere3D) => {
      const values = r.values as {
        dClipObjects?: ValueCell<boolean>;
        dClipping?: ValueCell<boolean>;
        clipGhost?: ValueCell<boolean>;
      };
      if (!values.dClipObjects?.ref.value || values.clipGhost?.ref.value === false) return false;
      if (values.dClipping?.ref.value) return true;
      const objects = (r.values as { clipObjects?: ValueCell<Clip.Objects> }).clipObjects?.ref.value;
      return !!objects && Clip.classifySphere(objects, sphere) !== Clip.SphereClass.None;
    };

    /** also sets `boundingSphere` to the scaled bounding sphere of `r`, and `drawFacts` */
    const isVisible = (r: GraphicsRenderable, variant: GraphicsRenderVariant) => {
      if (r.state.disposed || !r.state.visible || (!r.state.pickable && variant === 'pick')) {
        return false;
      }

      if (!r.values.drawCount.ref.value) {
        return false;
      }
      // the ghost pass: objects with a ghost (`DrawFact.ClipGhost`)
      if (clipGhost && (getDrawFacts(r.values) & DrawFact.ClipGhost) === 0) return false;

      // set before any `return true`: drawing reads them (culling, the render state), not the last object's
      drawFacts = getDrawFacts(r.values);
      // as drawn: moved by a transient transform
      const drawnBoundingSphere = getDrawnBoundingSphere(r.values);
      Sphere3D.scaleNX(boundingSphere, drawnBoundingSphere, modelScale);

      // its size in the world depends on the camera, its bounds don't hold
      if (hasCameraBounds(r.values)) return true;

      if (!Frustum3D.intersectsSphere3D(frustum, boundingSphere)) {
        return false;
      }
      // clipped whole (the unscaled sphere: clip objects test model space divided by the model scale); the ghost
      // pass draws what the clip objects remove
      if (clipGhost ? !isClipGhosted(r, drawnBoundingSphere) : isClippedWhole(r, drawnBoundingSphere)) return false;

      const [minDistance, maxDistance] = getLodDistances(r.values.uLod.ref.value, lodView.layerScale, ownRange);
      if (minDistance !== 0 || maxDistance !== 0) {
        const { center, radius } = boundingSphere;
        const d = Plane3D.distanceToPoint(cameraPlane, center);
        if (d + radius < minDistance * modelScale) return false;
        if (d - radius > maxDistance * modelScale) return false;
      }

      if (modelScale === 1 && isOccluded !== null && isOccluded(boundingSphere)) {
        return false;
      }

      return true;
    };

    /**
     * sets `boundingSphere` to the scaled bounding sphere of a table's row, and `drawFacts` (as `isVisible` does for an
     * object): from the row, without reading the object's values
     */
    const setRowBoundingSphere = (table: DrawTable, slot: number) => {
      const o = slot * DrawRow.Stride;
      const { floats } = table;
      const s = modelScale;
      Vec3.set(
        boundingSphere.center,
        floats[o + DrawRow.CenterX] * s,
        floats[o + DrawRow.CenterY] * s,
        floats[o + DrawRow.CenterZ] * s,
      );
      boundingSphere.radius = floats[o + DrawRow.Radius] * s;
      drawFacts = table.bits[o + DrawRow.Facts];
    };

    /**
     * What is culled by of a view, as of the last `update`: the frustum's six planes and the camera plane (normal,
     * constant), the scales levels and ranges by size on screen go by (`LodView`) and the model scale (the instances'
     * culling's planes are unscaled: `cullFrustum`). Its number (`LodView.version`) is what was made for it kept by
     */
    const viewPlanes = new Float64Array(33);
    const setViewPlane = (o: number, plane: Plane3D) => {
      const { normal, constant } = plane;
      viewPlanes[o] = normal[0];
      viewPlanes[o + 1] = normal[1];
      viewPlanes[o + 2] = normal[2];
      viewPlanes[o + 3] = constant;
    };
    const setViewPlanes = () => {
      for (let i = 0; i < 6; ++i) setViewPlane(i * 4, frustum[i as Frustum3D.PlaneIndex]);
      setViewPlane(24, cameraPlane);
      // the frustum alone is the same at another height of the viewport
      viewPlanes[28] = lodView.depthScale;
      viewPlanes[29] = lodView.pixelSize;
      viewPlanes[30] = lodView.layerScale ?? 0;
      viewPlanes[31] = lodView.spread;
      viewPlanes[32] = modelScale;
    };

    /**
     * The visibility of a table's rows for a view, by slot (1 visible): state (not disposed, visible), draw count,
     * frustum, lod, occlusion; as `isVisible` without the pass (`isPassDrawn`). Its key: the table's version, the view's
     * number, the occlusion test and with it the frame (Hi-Z changes between frames)
     */
    type RowVisibility = {
      tableVersion: number;
      view: number;
      isOccluded: ((s: Sphere3D) => boolean) | null;
      frame: Frame | undefined;
      visible: Uint8Array;
      /** as `visible` without the frustum and occlusion tests: drawn, the GPU clips what is outside */
      present: Uint8Array;
      visibleCount: number;
      presentCount: number;
      /** the `frameCount` at which `visible` last changed */
      changedAt: number;
    };
    const rowVisibilities = new WeakMap<DrawTable, RowVisibility>();
    /** the ghost pass's (`renderClipGhost`), the clip test inverted */
    const ghostRowVisibilities = new WeakMap<DrawTable, RowVisibility>();
    const occlusionSphere = Sphere3D();
    /** drawing a pass from a draw list (`RendererDrawLists.render`): its rows unculled while the view moves */
    let drawingFromList = false;
    /** frames since the visible set last changed that count as moving (a rotation changes it nearly every frame) */
    const MovingFrames = 8;
    /**
     * the share of the present rows visible from which a moving view draws them unculled: zoomed in to half of 1000
     * boxes visible, unculled replays cost less than recording per frame; to 8%, about the same
     */
    const UnculledShare = 0.15;
    /**
     * The rows to draw by the view (`getRowVisibilities`): while the visible set changed within `MovingFrames` frames
     * and at least `UnculledShare` of the present rows are visible, a pass replayed from a draw list (`drawingFromList`)
     * draws the present rows: unculled, its recording stays valid as objects enter and leave the view (re-recorded per
     * frame otherwise), the GPU drawing what is off-screen at under 1 µs a draw; at rest culled again (recorded once)
     */
    const getRowVisibility = (table: DrawTable) => {
      const v = getRowVisibilities(table);
      if (
        drawingFromList &&
        frameCount - v.changedAt <= MovingFrames &&
        v.visibleCount >= UnculledShare * v.presentCount
      ) {
        return v.present;
      }
      return v.visible;
    };
    const getRowVisibilities = (table: DrawTable) => {
      table.refresh();
      const visibilities = clipGhost ? ghostRowVisibilities : rowVisibilities;
      let v = visibilities.get(table);
      if (!v) {
        v = {
          tableVersion: -1,
          view: 0,
          isOccluded: null,
          frame: undefined,
          visible: new Uint8Array(0),
          present: new Uint8Array(0),
          visibleCount: 0,
          presentCount: 0,
          changedAt: -Infinity,
        };
        visibilities.set(table, v);
      }
      if (
        v.tableVersion === table.version &&
        v.view === lodView.version &&
        v.isOccluded === isOccluded &&
        (isOccluded === null || v.frame === currentFrame)
      ) {
        return v;
      }
      v.tableVersion = table.version;
      v.view = lodView.version;
      v.isOccluded = isOccluded;
      v.frame = currentFrame;
      if (v.visible.length < table.capacity) {
        v.visible = new Uint8Array(table.capacity);
        v.present = new Uint8Array(table.capacity);
      }
      const { visible, present } = v;
      let visibleCount = 0;
      let presentCount = 0;
      let changed = false;
      const { order, count, floats, bits } = table;
      const s = modelScale;
      const occlude = s === 1 ? isOccluded : null;
      const p = viewPlanes;
      // ranges by size on screen as distances (`getLodDistances`)
      const layerInverse = lodView.layerScale ? 1 / lodView.layerScale : 0;
      // inlined plane tests: the loop runs over every row per view
      for (let k = 0; k < count; ++k) {
        const slot = order[k];
        const o = slot * DrawRow.Stride;
        const was = visible[slot];
        visible[slot] = 0;
        present[slot] = 0;
        const drawable =
          (bits[o + DrawRow.State] & (DrawState.Disposed | DrawState.Visible)) === DrawState.Visible &&
          (bits[o + DrawRow.Facts] & DrawFact.DrawCount) !== 0 &&
          (!clipGhost || (bits[o + DrawRow.Facts] & DrawFact.ClipGhost) !== 0);
        if (drawable && (bits[o + DrawRow.Facts] & DrawFact.CameraBounds) !== 0) {
          // its size in the world depends on the camera, its bounds don't hold
          present[slot] = 1;
          presentCount += 1;
          visible[slot] = 1;
          visibleCount += 1;
        } else if (drawable) {
          const x = floats[o + DrawRow.CenterX] * s;
          const y = floats[o + DrawRow.CenterY] * s;
          const z = floats[o + DrawRow.CenterZ] * s;
          const r = floats[o + DrawRow.Radius] * s;
          let drawn = true;
          if (clipGhost) {
            // the ghost pass: objects with a ghost the clip objects reach
            if ((bits[o + DrawRow.Facts] & DrawFact.ClipGhost) === 0) {
              drawn = false;
            } else {
              Vec3.set(
                clipSphere.center,
                floats[o + DrawRow.CenterX],
                floats[o + DrawRow.CenterY],
                floats[o + DrawRow.CenterZ],
              );
              clipSphere.radius = floats[o + DrawRow.Radius];
              if (!isClipGhosted(table.objects[slot]!, clipSphere)) drawn = false;
            }
          } else if ((bits[o + DrawRow.Facts] & DrawFact.ClipCull) !== 0) {
            Vec3.set(
              clipSphere.center,
              floats[o + DrawRow.CenterX],
              floats[o + DrawRow.CenterY],
              floats[o + DrawRow.CenterZ],
            );
            clipSphere.radius = floats[o + DrawRow.Radius];
            if (isClippedWhole(table.objects[slot]!, clipSphere)) drawn = false;
          }
          const k = (bits[o + DrawRow.Facts] & DrawFact.LodScreen) !== 0 ? layerInverse : 1;
          const minDistance = floats[o + DrawRow.LodMin] * k;
          const maxDistance = floats[o + DrawRow.LodMax] * k;
          if (drawn && (minDistance !== 0 || maxDistance !== 0)) {
            const d = p[24] * x + p[25] * y + p[26] * z + p[27];
            if (d + r < minDistance * s || d - r > maxDistance * s) drawn = false;
          }
          if (drawn) {
            present[slot] = 1;
            presentCount += 1;
            let inside = true;
            for (let i = 0; i < 24; i += 4) {
              if (p[i] * x + p[i + 1] * y + p[i + 2] * z + p[i + 3] < -r) {
                inside = false;
                break;
              }
            }
            if (inside && occlude !== null) {
              Vec3.set(occlusionSphere.center, x, y, z);
              occlusionSphere.radius = r;
              if (occlude(occlusionSphere)) inside = false;
            }
            if (inside) {
              visible[slot] = 1;
              visibleCount += 1;
            }
          }
        }
        if (was !== visible[slot]) changed = true;
      }
      v.visibleCount = visibleCount;
      v.presentCount = presentCount;
      if (changed) v.changedAt = frameCount;
      return v;
    };

    /** the instances and levels of detail of `r` to draw; assumes `isVisible` returned true (`boundingSphere`) */
    const cullObject = (r: GraphicsRenderable) => {
      if (clipGhost) updateGhostCull();
      const view = clipGhost ? ghostLodView : lodView;
      const lodLevels = (drawFacts & DrawFact.LodLevels) !== 0;
      const hasInstanceGrid = (drawFacts & DrawFact.InstanceGrid) !== 0;
      const hasMultipleInstances = (drawFacts & DrawFact.MultipleInstances) !== 0;
      if (hasInstanceGrid && (hasMultipleInstances || lodLevels)) {
        // the marking mask drawing the marked instances alone needs no culling
        if (drawingMarked && r.prepareMarked?.(cullPlane, cullFrustum, lodView)) return;
        // in the unscaled world (`cullFrustum`); the occlusion pyramid's spheres scaled: not tested scaled
        const occluded = modelScale === 1 ? isOccluded : null;
        r.cull(cullPlane, cullFrustum, occluded, ctx.stats, currentFrame, view, clipGhost);
      } else {
        r.uncull(view, clipGhost);
        if (!clipGhost) r.tellWants?.(cullPlane, cullFrustum, view);
      }
    };

    /** a cap's surface (-1 the near plane's, else the clip object's index) as it cuts `r`'s instances, in this frame */
    const setCapCut = (r: GraphicsRenderable, cap: number) => {
      capCut.distance = cap === -1 ? globalUniforms.uNear.ref.value / modelScale : -1;
      capCut.clipObjects = cap === -1 ? undefined : r.getClipInfo()?.objects;
      capCut.clipIndex = cap;
      capCut.frame = currentFrame;
      return capCut;
    };

    /**
     * assumes `isVisible` returned true, which also set `boundingSphere`; `segments`: of an object drawing several, those
     * a cap cuts (`Renderable.renderSegments`), all where empty; the object whole where they are not drawn apart (the
     * cull may have changed that since they were listed)
     */
    const drawObject = (
      r: GraphicsRenderable,
      variant: GraphicsRenderVariant,
      flag: Flag,
      passState: RenderState,
      segments?: readonly number[],
      /**
       * a cap's (-1 the near plane's, else the clip object's index): of an object drawing several the instances it
       * cuts alone (`Renderable.renderSegments`)
       */
      cap?: number,
    ) => {
      // culled all the same: the views of a frame culled already draw (and raster) by its lists (`getRasterInput`)
      cullObject(r);
      // the raster draws all its objects' spheres (`sphereRaster` 'only')
      if (culling.isRasterDrawn(r)) return;
      if (drawingSecond && !r.renderSecond) return;
      const state = getObjectState(drawFacts, variant, flag, passState);
      if (!state) return;
      ctx.setRenderState(state);

      if (cap !== undefined && !drawingMarked && r.renderCut) r.renderCut(variant, globals, drawingSecond);
      else if (drawingSecond) r.renderSecond!(variant, globals);
      else if (segments && cap !== undefined && r.renderSegments) {
        r.renderSegments(variant, globals, segments, setCapCut(r, cap));
      } else if (drawingMarked && r.renderMarked) r.renderMarked(variant, globals);
      else r.render(variant, globals);
    };

    const renderObject = (
      r: GraphicsRenderable,
      variant: GraphicsRenderVariant,
      flag: Flag,
      passState: RenderState,
    ) => {
      if (isVisible(r, variant)) drawObject(r, variant, flag, passState);
    };

    const {
      supported: solidInteriorCapSupported,
      canRender: canRenderSolidInteriorCaps,
      has: hasSolidInteriorCap,
      get: getSolidInteriorCaps,
      segments: capSegments,
      draw: drawSolidInteriorCaps,
      drawAll: renderSolidInteriorCaps,
    } = createSolidInteriorCaps({
      ctx,
      globals,
      boundingSphere,
      cameraPlane: ownPlane,
      cameraPosition,
      get modelScale() {
        return modelScale;
      },
      get near() {
        return globalUniforms.uNear.ref.value;
      },
      get drawingSecond() {
        return drawingSecond;
      },
      drawObject,
      getCut: setCapCut,
      isVisible,
    });

    /** drawing the opaque pass's second part (`drawObject`) */
    let drawingSecond = false;
    /** drawing the marking mask: objects draw their marked instances (`Renderable.renderMarked`) */
    let drawingMarked = false;
    /** the level scales and the camera plane of each camera's last update not frozen (`RendererProps.freezeLevels`) */
    const levelViews = new WeakMap<
      RenderCamera,
      { depthScale: number; pixelSize: number; layerScale: number; cameraPlane: Plane3D }
    >();
    /** `setPixelRatio`'s `viewRatio`; the context's until set */
    let viewPixelRatio: number | undefined;
    const culling = createGpuCulling({
      ctx,
      props: p,
      globals,
      globalUniforms,
      viewport,
      cameraPlane: cullPlane,
      frustum: cullFrustum,
      lodView,
      get frame() {
        return currentFrame;
      },
    });
    const update = (camera: RenderCamera, scene: Scene, frame: Frame, tellView = true, isCounted = true) => {
      if (isCounted && frame !== countedFrame) {
        frameCount += 1;
        countedFrame = frame;
      }
      if (frame !== currentFrame) {
        // from a new frame on: lists culled in this one are drawn again (a pick), the shaders' spread that of the lists
        lodView.spread = getLevelSpreadShare();
        ValueCell.updateIfChanged(globalUniforms.uLevelSpread, lodView.spread);
      }
      currentFrame = frame;

      updateArray(globalUniforms.uView, camera.view);
      updateArray(globalUniforms.uInvView, Mat4.invert(invView, camera.view));
      updateArray(globalUniforms.uProjection, camera.projection);
      updateArray(globalUniforms.uInvProjection, Mat4.invert(invProjection, camera.projection));

      ValueCell.updateIfChanged(globalUniforms.uIsOrtho, camera.state.mode === 'orthographic' ? 1 : 0);
      updateArray(
        globalUniforms.uViewOffset,
        camera.viewOffset.enabled
          ? Vec2.set(viewOffset, camera.viewOffset.offsetX * 16, camera.viewOffset.offsetY * 16)
          : Vec2.set(viewOffset, 0, 0),
      );
      ValueCell.updateIfChanged(globalUniforms.uModelScale, camera.scale);

      updateArray(globalUniforms.uCameraPosition, Mat4.getTranslation(cameraPosition, invView));
      Vec3.scale(cameraTarget, camera.state.target, camera.scale);
      Vec3.normalize(cameraDir, Vec3.sub(cameraDir, cameraTarget, cameraPosition));
      updateArray(globalUniforms.uCameraDir, cameraDir);

      ValueCell.updateIfChanged(globalUniforms.uFar, camera.far);
      ValueCell.updateIfChanged(globalUniforms.uNear, camera.near);
      ValueCell.updateIfChanged(globalUniforms.uFog, camera.state.fog > 0);
      ValueCell.updateIfChanged(globalUniforms.uFogFar, camera.fogFar);
      ValueCell.updateIfChanged(globalUniforms.uFogNear, camera.fogNear);
      ValueCell.updateIfChanged(globalUniforms.uTransparentBackground, transparentBackground);

      // views drawn together culled as one (stereo's eyes): their joint frustum and camera plane (`RenderCamera.cullView`)
      const { cullView } = camera;
      if (cullView) Frustum3D.copy(frustum, cullView.frustum);
      else Frustum3D.fromProjectionMatrix(frustum, camera.projectionView);
      const drawnCssHeight = camera.viewport.height / ctx.pixelRatio;
      ValueCell.updateIfChanged(globalUniforms.uDrawnCssHeight, drawnCssHeight);
      ValueCell.updateIfChanged(globalUniforms.uCssHeight, camera.viewport.height / (viewPixelRatio ?? ctx.pixelRatio));
      // the frame a tile is part of (`RenderCamera.crop`), else the viewport its own: the tile's offset from the frame's
      // bottom-left (the crop's is from its top-left), as fragment coordinates count; in the target's pixels, scaled as
      // the renderer's viewport is to the camera's (picking at a reduced scale; the volumes' and the clip ghost's
      // offsets their camera's, `setFrameOffset`)
      const { crop } = camera;
      const frameRect = globalUniforms.uFrameRect.ref.value;
      const cropped = !!crop?.enabled;
      const s = camera.viewport.height > 0 ? viewport.height / camera.viewport.height : 1;
      const fx = cropped ? Math.round(crop.offsetX * s) : 0;
      const fy = cropped ? Math.round((crop.fullHeight - crop.offsetY - camera.viewport.height) * s) : 0;
      const fw = cropped ? crop.fullWidth * s : viewport.width;
      const fh = cropped ? crop.fullHeight * s : viewport.height;
      if (frameRect[0] !== fx || frameRect[1] !== fy || frameRect[2] !== fw || frameRect[3] !== fh) {
        ValueCell.update(globalUniforms.uFrameRect, Vec4.set(frameRect, fx, fy, fw, fh));
      }
      Vec2.set(frameOffset, fx, fy);
      // `freezeLevels`: the level scales and the camera plane (what an instance's level and a level's fade are by, on the
      // CPU, in the kernels and in the shaders: `uCameraPlane`) stay those of this camera's last update before it was
      // set (per camera: a frame updates for several, the helper's among them)
      const levelView = p.freezeLevels ? levelViews.get(camera) : undefined;
      // the camera's own, frozen or not: the raster's near test by it (`MergedRasterParams.plane`)
      if (cullView) {
        Plane3D.copy(ownPlane, cullView.cameraPlane);
      } else {
        Plane3D.copy(ownPlane, frustum[Frustum3D.PlaneIndex.Near]);
        ownPlane.constant -= Plane3D.distanceToPoint(ownPlane, cameraPosition);
      }
      if (levelView) {
        lodView.depthScale = levelView.depthScale;
        lodView.pixelSize = levelView.pixelSize;
        lodView.layerScale = levelView.layerScale;
        Plane3D.copy(cameraPlane, levelView.cameraPlane);
      } else {
        // levels of detail by size on screen: in CSS pixels, of the camera's viewport (not a pass's target), as drawn
        // whatever scale the view is shown at (canvas.md §4); of views culled as one the same for all, to the bit
        const { projection } = cullView ?? camera;
        LodView.set(lodView, projection, drawnCssHeight, camera.state.mode === 'orthographic');
        lodView.layerScale =
          camera.layerScale ??
          LodView.getLayerScale(
            camera.fullProjection ?? projection,
            drawnCssHeight,
            camera.state.mode === 'orthographic' ? Vec3.distance(cameraPosition, cameraTarget) : 0,
          );

        Plane3D.copy(cameraPlane, camera.levelPlane ?? ownPlane);
        let view = levelViews.get(camera);
        if (!view)
          levelViews.set(camera, (view = { depthScale: 0, pixelSize: 0, layerScale: 0, cameraPlane: Plane3D() }));
        view.depthScale = lodView.depthScale;
        view.pixelSize = lodView.pixelSize;
        view.layerScale = lodView.layerScale;
        Plane3D.copy(view.cameraPlane, cameraPlane);
      }
      ValueCell.updateIfChanged(globalUniforms.uLayerScale, lodView.layerScale);
      Plane3D.copy(cullPlane, cameraPlane);
      Frustum3D.copy(cullFrustum, frustum);
      if (camera.scale !== 1) {
        const s = camera.scale;
        cullPlane.constant /= s;
        for (let i = 0; i < 6; ++i) cullFrustum[i as Frustum3D.PlaneIndex].constant /= s;
      }
      // the raster's near test by the camera's own plane (unscaled, as the culls'): the raster draws by it, a sphere the
      // frozen plane puts past the near plane and the camera's own not none's
      Plane3D.copy(cullOwnPlane, ownPlane);
      cullOwnPlane.constant /= camera.scale;
      modelScale = camera.scale;
      setViewPlanes();
      lodView.version = getViewVersion(viewPlanes, frameCount);
      culling.setView(camera, cullOwnPlane);
      // before anything is culled for the view: what the objects that go by it change is drawn in its frame
      // an image's render none: its view primed before it (`primeView`)
      if (tellView && !lodView.still) scene.tellView(cullPlane, cullFrustum, lodView);
      updateArray(globalUniforms.uCameraPlane, Plane3D.toArray(cameraPlane, globalUniforms.uCameraPlane.ref.value, 0));

      ValueCell.updateIfChanged(globalUniforms.uMarkerAverage, scene.markerAverage);

      const hasHeadRotation = !Mat4.isZero(camera.headRotation);
      if (hasHeadRotation) {
        ValueCell.updateIfChanged(globalUniforms.uHasHeadRotation, true);
        updateArray(globalUniforms.uInvHeadRotation, Mat4.invert(invHeadRotation, camera.headRotation));
        updateArray(globalUniforms.uLightDirection, getTransformedLightDirection(light, invHeadRotation));
      } else {
        ValueCell.updateIfChanged(globalUniforms.uHasHeadRotation, false);
        ValueCell.updateIfChanged(globalUniforms.uInvHeadRotation, Mat4.id);
        updateArray(globalUniforms.uLightDirection, light.direction);
      }
      if (p.environment.name !== 'off') {
        updateArray(globalUniforms.uEnvironmentTransform, getEnvironmentTransform(environmentTransform, camera));
      }
    };

    const splatModelView = Mat4();
    /**
     * The gaussian splats back to front for `camera`, before any pass: a draw's order (`tSplatOrder`), sorted again where
     * the view turned (the model's uniform scale changes no order)
     */
    /** the GPU's sort where compute shaders run (WebGPU), once its kernels compiled (in the background) */
    let splatSorter: SplatOrderGpu | undefined;
    let splatKernelsPreparing = false;
    const getSplatSorter = () => {
      const { compute } = ctx;
      if (splatSorter || !compute || !isSplatSortSupported(compute)) return splatSorter;
      if (compute.hasKernels(SplatSortKernels)) {
        splatSorter = { compute, sorter: createSplatSorter(compute) };
      } else if (!splatKernelsPreparing) {
        splatKernelsPreparing = true;
        compute.prepareKernels(SplatSortKernels).finally(() => (splatKernelsPreparing = false));
      }
      return splatSorter;
    };

    const sortGaussianSplats = (scene: Scene, camera: RenderCamera) => {
      Mat4.mul(splatModelView, camera.view, scene.primitives.view);
      const gpu = scene.hasGaussianSplats ? getSplatSorter() : undefined;
      const { renderables } = scene.primitives;
      for (let i = 0, il = renderables.length; i < il; ++i) {
        const r = renderables[i];
        if (r.state.disposed || !r.state.visible || r.values.dGeometryType.ref.value !== 'gaussianSplats') continue;
        const values = r.values as unknown as GaussianSplatsValues;
        // light has no order, but a scale of its data
        if (values.dSplatLight.ref.value ? updateSplatLight(values) : updateSplatOrder(values, splatModelView, gpu)) {
          r.update();
        }
      }
    };

    const updateInternal = (
      group: Scene.Group,
      camera: RenderCamera,
      depthTexture: Texture | null,
      depthAlphaTexture: Texture | null,
      renderMask: Mask,
      markingDepthTest: boolean,
    ) => {
      arrayMapUpsert(sharedTexturesList, 'tDepth', depthTexture || emptyDepthTexture);
      arrayMapUpsert(sharedTexturesList, 'tDepthAlpha', depthAlphaTexture || emptyDepthAlphaTexture);

      updateArray(globalUniforms.uModel, Mat4.scaleUniformly(model, group.view, modelScale));
      updateArray(globalUniforms.uModelView, Mat4.mul(modelView, camera.view, model));
      updateArray(globalUniforms.uInvModelView, Mat4.invert(invModelView, modelView));
      updateArray(globalUniforms.uModelViewProjection, Mat4.mul(modelViewProjection, modelView, camera.projection));
      updateArray(globalUniforms.uInvModelViewProjection, Mat4.invert(invModelViewProjection, modelViewProjection));
      // the projection of the camera drawn with (a pass at a reduced scale has its own: `RenderCamera.targetScale`)
      if (!Mat4.areEqual(globalUniforms.uProjection.ref.value, camera.projection, 0)) {
        updateArray(globalUniforms.uProjection, camera.projection);
        updateArray(globalUniforms.uInvProjection, Mat4.invert(invProjection, camera.projection));
      }
      setFrameOffset(camera);

      ValueCell.updateIfChanged(globalUniforms.uRenderMask, renderMask);
      ValueCell.updateIfChanged(globalUniforms.uMarkingDepthTest, markingDepthTest);

      const hasEyeCamera = !Mat4.isZero(camera.viewEye);
      if (hasEyeCamera) {
        ValueCell.updateIfChanged(globalUniforms.uHasEyeCamera, true);
        updateArray(globalUniforms.uModelViewEye, Mat4.mul(modelViewEye, camera.viewEye, model));
        updateArray(globalUniforms.uInvModelViewEye, Mat4.invert(invModelViewEye, modelViewEye));
      } else {
        ValueCell.updateIfChanged(globalUniforms.uHasEyeCamera, false);
        ValueCell.updateIfChanged(globalUniforms.uModelViewEye, Mat4.id);
        ValueCell.updateIfChanged(globalUniforms.uInvModelViewEye, Mat4.id);
      }

      const { x, y, width, height } = viewport;
      ctx.setViewport(x, y, width, height);
      ctx.setScissor(x, y, width, height);

      globals.invalidate();
    };

    /**
     * The frame rect's offset for `camera`'s draws: at its `targetScale` in its target's texels (whole where a tile's
     * origin is a texel's; the frame's last row in part where rows count from the target's top, WebGPU, so up), else
     * `update`'s. Its size stays the frame's in pixels: sizes count with the pass's pixel ratio (`renderClipGhost`)
     */
    const setFrameOffset = (camera: RenderCamera) => {
      const { crop, targetScale: s } = camera;
      let fx = frameOffset[0];
      let fy = frameOffset[1];
      if (s !== undefined) {
        const cropped = !!crop?.enabled;
        fx = cropped ? Math.round(crop.offsetX * s) : 0;
        fy = cropped ? Math.ceil((crop.fullHeight - crop.offsetY - camera.viewport.height) * s) : 0;
      }
      const frameRect = globalUniforms.uFrameRect.ref.value;
      if (frameRect[0] !== fx || frameRect[1] !== fy) {
        ValueCell.update(globalUniforms.uFrameRect, Vec4.set(frameRect, fx, fy, frameRect[2], frameRect[3]));
      }
    };

    /** draws the objects of `group` as `pass` describes: from its table's rows where it has one */
    const renderPass = (pass: PassDraws, group: Scene.Group) => {
      if (group.table) renderPassRows(pass, group.table);
      else renderPassObjects(pass, group);
    };

    /** `renderPass` from a table's rows (of `part`): visibility per view, the checks on bits */
    const renderPassRows = (pass: PassDraws, table: DrawTable, part: PassPart = WholePass) => {
      const { variant, select, check, draws, caps } = pass;
      const visible = getRowVisibility(table);
      const inlineCaps = !!caps?.inline && canRenderSolidInteriorCaps();
      const { order, bits, objects } = table;
      const begin = part.begin;
      const end = Math.min(part.end, table.count);
      for (let k = part.objects ? begin : end; k < end; ++k) {
        const slot = order[k];
        if (!visible[slot]) continue;
        const o = slot * DrawRow.Stride;
        const facts = bits[o + DrawRow.Facts];
        const state = bits[o + DrawRow.State];
        if (!isPassDrawn(pass, state) || (select && !select(facts, state)) || !check(facts, state)) continue;
        const r = objects[slot]!;
        setRowBoundingSphere(table, slot);
        const objectDraws = draws(facts);
        for (let j = 0, jl = objectDraws.length; j < jl; ++j) {
          drawObject(r, variant, objectDraws[j].flag, objectDraws[j].passState);
        }
        if (inlineCaps && hasSolidInteriorCap(facts) && caps!.check(facts, state)) {
          drawSolidInteriorCaps(r, variant, caps!.mode, caps!.passState);
        }
      }
      if (part.caps && caps && !caps.inline && canRenderSolidInteriorCaps()) {
        for (let k = begin; k < end; ++k) {
          const slot = order[k];
          if (!visible[slot]) continue;
          const o = slot * DrawRow.Stride;
          const facts = bits[o + DrawRow.Facts];
          const state = bits[o + DrawRow.State];
          if (!isPassDrawn(pass, state) || !hasSolidInteriorCap(facts) || !caps.check(facts, state)) continue;
          const r = objects[slot]!;
          setRowBoundingSphere(table, slot);
          drawSolidInteriorCaps(r, variant, caps.mode, caps.passState);
        }
      }
    };

    /** `renderPass` for groups without a table (not a scene's) */
    const renderPassObjects = (pass: PassDraws, group: Scene.Group) => {
      const { variant, select, check, draws, caps } = pass;
      const inlineCaps = !!caps?.inline && canRenderSolidInteriorCaps();
      const { renderables } = group;
      for (let i = 0, il = renderables.length; i < il; ++i) {
        const r = renderables[i];
        const facts = getObjectFacts(r);
        const state = getDrawState(r.state);
        if (!isPassDrawn(pass, state) || (select && !select(facts, state)) || !check(facts, state)) continue;
        const objectDraws = draws(facts);
        for (let j = 0, jl = objectDraws.length; j < jl; ++j) {
          renderObject(r, variant, objectDraws[j].flag, objectDraws[j].passState);
        }
        if (inlineCaps && hasSolidInteriorCap(facts) && caps!.check(facts, state) && isVisible(r, variant)) {
          drawSolidInteriorCaps(r, variant, caps!.mode, caps!.passState);
        }
      }
      if (caps && !caps.inline) renderSolidInteriorCaps(renderables, caps.check, variant, caps.mode, caps.passState);
    };

    const drawLists = createRendererDrawLists({
      ctx,
      globals,
      get view() {
        return lodView.version;
      },
      capSegments,
      get modelScale() {
        return modelScale;
      },
      get near() {
        return globalUniforms.uNear.ref.value;
      },
      get cullRecords() {
        return culling.records;
      },
      get gpuCulledCount() {
        return culling.culledCount;
      },
      get occlusionTest() {
        return isOccluded !== null;
      },
      get drawingMarked() {
        return drawingMarked;
      },
      renderPassRows,
      getRowVisibility,
      setRowBoundingSphere,
      cullObject,
      isRasterDrawn: culling.isRasterDrawn,
      isCapsDrawn: () => solidInteriorCapSupported && canRenderSolidInteriorCaps(),
      hasSolidInteriorCap,
      getSolidInteriorCaps,
      getCapVersion: (r, cap, segments) => {
        // its caps then of its marked lists (`drawObject`), of this view
        if (drawingMarked && r.renderMarked) {
          cullObject(r);
          if (!r.renderSegments) return r.markedDrawVersion!;
        }
        return r.getSegmentsVersion?.(segments, setCapCut(r, cap)) ?? 0;
      },
      setDrawingFromList: (value) => {
        drawingFromList = value;
      },
    });
    const collect = (pass: Pass, group: Scene.Group, target: TargetDescriptor, options?: CollectOptions) => {
      return collectFrom(pass, group.renderables, target, !!options?.all, options?.kernels);
    };

    /**
     * stand-ins of the signatures' objects, with the values the pass draws and object states read and those the passes
     * check (alpha, transparency, emission): one per way the object may draw (`ObjectSignature.opaque`, ...), so that the
     * passes' own checks select what to request
     */
    const signatureStandIns = new WeakMap<ProgramItem, Map<string, GraphicsRenderable[]>>();
    const getSignatureStandIns = ({ signature, item, kernels }: SignatureItem) => {
      const { opaque, transparent, emissive, gpuCulled, rasterSpheres } = signature;
      const flags = `${opaque}|${transparent}|${emissive}|${gpuCulled}|${rasterSpheres}`;
      let cache = signatureStandIns.get(item);
      if (!cache) signatureStandIns.set(item, (cache = new Map()));
      let standIns = cache.get(flags);
      if (!standIns) {
        const { defines } = signature;
        const fixed: { [k: string]: unknown } = {
          dGeometryType: defines.dGeometryType,
          dSolidInterior: !!defines.dSolidInterior,
          dClipObjects: !!defines.dClipObjects,
          dClipVariant: defines.dClipVariant,
          dFlipSided: !!defines.dFlipSided,
          dTransparentBackfaces: defines.dTransparentBackfaces,
          dXrayShaded: defines.dXrayShaded,
          dPointStyle: defines.dPointStyle,
          dSplatLight: !!defines.dSplatLight,
          uDoubleSided: signature.doubleSided,
          hasReflection: signature.hasReflection,
          transparencyAverage: 0,
          markerAverage: 0,
          emissiveAverage: 0,
          uEmissive: emissive ? 1 : 0,
        };
        // only the values of the kind: the object state reads a missing one apart from a false one (`uDoubleSided`)
        const schema = getRenderableProgramSource(signature)?.schema;
        const alphas = [...(opaque ? [1] : []), ...(transparent ? [0.5] : [])];
        standIns = (alphas.length ? alphas : [0]).map((alpha) => {
          const values: { [k: string]: ValueCell<unknown> } = {
            alpha: ValueCell.create(alpha),
            uAlpha: ValueCell.create(alpha),
          };
          for (const k of Object.keys(fixed)) if (!schema || schema[k]) values[k] = ValueCell.create(fixed[k]);
          return {
            values,
            renderItem: item,
            state: { disposed: false, colorOnly: false },
            // whether the sphere raster's `auto` may draw it (`isSphereRasterCandidate`)
            gpuCulled,
            rasterSpheres,
            cullKernels: kernels,
          } as unknown as GraphicsRenderable;
        });
        cache.set(flags, standIns);
      }
      return standIns;
    };

    const collectSignatures = (
      pass: Pass,
      items: readonly SignatureItem[],
      target: TargetDescriptor,
      options?: CollectOptions,
    ) => {
      const standIns = items.flatMap(getSignatureStandIns);
      return collectFrom(pass, standIns, target, !!options?.all, options?.kernels);
    };

    const collectFrom = (
      pass: Pass,
      renderables: readonly GraphicsRenderable[],
      target: TargetDescriptor,
      all: boolean,
      kernels: Set<readonly KernelRequest[]> | undefined,
    ) => {
      const requests: PipelineRequest[] = [];
      const { variant, select, check, draws, caps, rasterState, rasterBack } = getPassDraws(
        pass,
        transparentBackground,
      );
      const capsDrawn = solidInteriorCapSupported && target.hasStencil;
      const request = (r: GraphicsRenderable, flag: Flag, passState: RenderState) => {
        const state = getObjectState(getObjectFacts(r), variant, flag, passState);
        if (state) requests.push({ item: r.renderItem, variant, state, target });
      };
      // with the raster on: the resolves of the pass's objects (`renderOpaque`), drawn before the impostors
      const resolveState = culling.isRasterAvailable() ? rasterState : undefined;
      for (const r of renderables) {
        const facts = getObjectFacts(r);
        const state = getDrawState(r.state);
        if (r.state.disposed || (select && !select(facts, state)) || (!all && !check(facts, state))) continue;
        for (const { flag, passState } of draws(facts)) request(r, flag, passState);
        if (kernels && r.cullKernels) kernels.add(r.cullKernels);
        if (resolveState && culling.isRasterCandidate(r)) {
          requests.push({ item: r.renderItem, variant, state: resolveState, target, define: 'dSphereResolve' });
          kernels?.add(getSphereRasterKernels(!!rasterBack, hasPixelClip(r.values)));
        }
        if (caps && capsDrawn && hasSolidInteriorCap(facts) && (all || caps.check(facts, state))) {
          request(r, Flag.SolidInteriorMark, getSolidInteriorMarkState(caps.passState));
          const { resolve, fill } = getSolidInteriorFillStates(caps.passState, caps.mode);
          if (resolve) request(r, Flag.SolidInteriorFill, resolve);
          request(r, Flag.SolidInteriorFill, fill);
        }
      }
      return requests;
    };

    /** `pass` replayed or recorded with the draw lists (`drawLists`) where it can be, drawn directly otherwise */
    const drawPass = (pass: PassDraws, group: Scene.Group) => {
      if (p.drawLists && drawLists.render(pass, group)) return;
      renderPass(pass, group);
    };

    const setOccluder = (occluder: Renderer.Occluder | null | undefined) => {
      if (!occluder) return null;
      ValueCell.updateIfChanged(globalUniforms.uOccluderNear, occluder.near);
      ValueCell.updateIfChanged(globalUniforms.uOccluderFar, occluder.far);
      return occluder.depth;
    };

    const renderPick = (
      group: Scene.Group,
      camera: RenderCamera,
      variant: 'pick' | 'depth',
      pickType: PickType,
      occluder?: Renderer.Occluder | null,
    ) => {
      updateInternal(group, camera, setOccluder(occluder), occluder?.depthAlpha ?? null, Mask.All, false);
      ValueCell.updateIfChanged(globalUniforms.uPickType, pickType);
      drawPass(variant === 'pick' ? PassDraws.pick : PassDraws.pickDepth, group);
    };

    const renderDepth = (group: Scene.Group, camera: RenderCamera) => {
      updateInternal(group, camera, null, null, Mask.All, false);
      drawPass(PassDraws.depth, group);
    };

    const renderDepthOpaque = (group: Scene.Group, camera: RenderCamera) => {
      updateInternal(group, camera, null, null, Mask.Opaque, false);
      drawPass(PassDraws.depthOpaque, group);
    };

    const renderDepthOpaqueBack = (group: Scene.Group, camera: RenderCamera) => {
      updateInternal(group, camera, null, null, Mask.Opaque, false);
      ValueCell.updateIfChanged(globalUniforms.uDepthBack, true);
      culling.resolveRaster(PassDraws.depthOpaqueBack);
      culling.beginRasterPass();
      renderPass(PassDraws.depthOpaqueBack, group);
      culling.endRasterPass();
      // the second part draws them too
      if (culling.secondPending === 0) culling.finishRaster();
      ValueCell.updateIfChanged(globalUniforms.uDepthBack, false);
    };

    const renderDepthOpaqueBackSecond = (group: Scene.Group, camera: RenderCamera) => {
      updateInternal(group, camera, null, null, Mask.Opaque, false);
      ValueCell.updateIfChanged(globalUniforms.uDepthBack, true);
      // the levels' passes set theirs
      ctx.setViewport(viewport.x, viewport.y, viewport.width, viewport.height);
      ctx.setScissor(viewport.x, viewport.y, viewport.width, viewport.height);
      culling.resolveRaster(PassDraws.depthOpaqueBackSecond);
      culling.beginRasterPass();
      drawingSecond = true;
      renderPass(PassDraws.depthOpaqueBackSecond, group);
      drawingSecond = false;
      culling.endRasterPass();
      culling.finishRaster();
      culling.secondDone();
      ValueCell.updateIfChanged(globalUniforms.uDepthBack, false);
    };

    const renderDepthTransparent = (group: Scene.Group, camera: RenderCamera, depthTexture: Texture) => {
      updateInternal(group, camera, depthTexture, null, Mask.Transparent, false);
      drawPass(PassDraws.depthTransparent, group);
    };

    const renderClipGhost = (group: Scene.Group, camera: RenderCamera, scale = 1) => {
      updateInternal(group, camera, null, null, Mask.All, false);
      ValueCell.updateIfChanged(globalUniforms.uClipGhost, true);
      const pixelRatio = globalUniforms.uPixelRatio.ref.value;
      ValueCell.updateIfChanged(globalUniforms.uPixelRatio, pixelRatio * scale);
      clipGhost = true;
      try {
        // not from draw lists: their recordings follow the visible pass's rows
        renderPass(PassDraws.clipGhost, group);
      } finally {
        clipGhost = false;
        ValueCell.updateIfChanged(globalUniforms.uClipGhost, false);
        ValueCell.updateIfChanged(globalUniforms.uPixelRatio, pixelRatio);
      }
    };

    const renderMarkingDepth = (group: Scene.Group, camera: RenderCamera) => {
      updateInternal(group, camera, null, null, Mask.All, false);
      ValueCell.updateIfChanged(globalUniforms.uMarkingType, MarkingType.Depth);
      drawPass(PassDraws.markingDepth, group);
    };

    const renderMarkingMask = (
      group: Scene.Group,
      camera: RenderCamera,
      depthTexture: Texture | null,
      markInvisible = true,
    ) => {
      updateInternal(group, camera, null, depthTexture, Mask.All, !!depthTexture);
      ValueCell.updateIfChanged(globalUniforms.uMarkingType, MarkingType.Mask);
      ValueCell.updateIfChanged(globalUniforms.uMarkInvisible, markInvisible);
      drawingMarked = true;
      drawPass(PassDraws.markingMask, group);
      drawingMarked = false;
    };

    const renderEmissiveOpaque = (
      group: Scene.Group,
      camera: RenderCamera,
      depthTexture: Texture | null,
      occludeWithOpaqueDepth: boolean,
    ) => {
      // tDepthAlpha = front transparent depth+alpha; emissive shader dims emitters behind it
      updateInternal(group, camera, null, depthTexture, Mask.Opaque, false);
      drawPass(occludeWithOpaqueDepth ? PassDraws.emissiveOpaqueOccluded : PassDraws.emissiveOpaque, group);
    };

    const renderEmissiveTransparent = (group: Scene.Group, camera: RenderCamera, depthTexture: Texture) => {
      // tDepthAlpha = front transparent depth+alpha; emissive shader dims emitters behind it
      updateInternal(group, camera, null, depthTexture, Mask.Transparent, false);
      drawPass(PassDraws.emissiveTransparent, group);
    };

    const renderTracing = (group: Scene.Group, camera: RenderCamera) => {
      updateInternal(group, camera, null, null, Mask.Opaque, false);
      culling.resolveRaster(PassDraws.tracing);
      culling.beginRasterPass();
      renderPass(PassDraws.tracing, group);
      culling.endRasterPass();
      // the second part draws them too
      if (culling.secondPending === 0) culling.finishRaster();
    };

    const renderTracingSecond = (group: Scene.Group, camera: RenderCamera) => {
      updateInternal(group, camera, null, null, Mask.Opaque, false);
      // the pyramid's passes set theirs
      ctx.setViewport(viewport.x, viewport.y, viewport.width, viewport.height);
      ctx.setScissor(viewport.x, viewport.y, viewport.width, viewport.height);
      culling.resolveRaster(PassDraws.tracingSecond);
      culling.beginRasterPass();
      drawingSecond = true;
      renderPass(PassDraws.tracingSecond, group);
      drawingSecond = false;
      culling.endRasterPass();
      culling.finishRaster();
      culling.secondDone();
    };

    const renderBlended = (scene: Scene, camera: RenderCamera) => {
      if (scene.hasOpaque) {
        renderOpaque(scene, camera);
      }
      if (scene.opacityAverage < 1) {
        renderBlendedTransparent(scene, camera);
      }
      if (scene.hasGaussianSplats) {
        renderGaussianSplats(scene, camera);
      }
    };

    const renderOverlay = (group: Scene.Group, camera: RenderCamera, occluder: Renderer.Occluder | null) => {
      const depth = setOccluder(occluder);
      const depthAlpha = occluder?.depthAlpha ?? null;
      updateInternal(group, camera, depth, depthAlpha, Mask.Opaque, false);
      drawPass(PassDraws.opaque, group);
      updateInternal(group, camera, depth, depthAlpha, Mask.Transparent, false);
      drawPass(transparentBackground ? PassDraws.blendedTransparentBackground : PassDraws.blendedTransparent, group);
    };

    const renderOpaque = (group: Scene.Group, camera: RenderCamera) => {
      updateInternal(group, camera, null, null, Mask.Opaque, false);
      // the raster's spheres first, the impostors leave them out (`prepareSphereRaster`)
      culling.resolveRaster(PassDraws.opaque);
      // the objects' raster values change per view (set by `prepareSphereRaster`, reset by `finish`): their draws are
      // walked and their data flushed before a recording replays (`flushDataChanges`)
      culling.beginRasterPass();
      drawPass(PassDraws.opaque, group);
      culling.endRasterPass();
      // the second part draws them too
      if (culling.secondPending === 0) culling.finishRaster();
    };

    const renderOpaqueSecond = (group: Scene.Group, camera: RenderCamera) => {
      updateInternal(group, camera, null, null, Mask.Opaque, false);
      // the pyramid's passes set theirs
      ctx.setViewport(viewport.x, viewport.y, viewport.width, viewport.height);
      ctx.setScissor(viewport.x, viewport.y, viewport.width, viewport.height);
      culling.resolveRaster(PassDraws.opaqueSecond);
      culling.beginRasterPass();
      drawingSecond = true;
      renderPass(PassDraws.opaqueSecond, group);
      drawingSecond = false;
      culling.endRasterPass();
      culling.finishRaster();
      culling.secondDone();
    };

    const renderBlendedTransparent = (group: Scene.Group, camera: RenderCamera) => {
      updateInternal(group, camera, null, null, Mask.Transparent, false);
      drawPass(transparentBackground ? PassDraws.blendedTransparentBackground : PassDraws.blendedTransparent, group);
    };

    const renderGaussianSplats = (group: Scene.Group, camera: RenderCamera) => {
      updateInternal(group, camera, null, null, Mask.Transparent, false);
      drawPass(transparentBackground ? PassDraws.gaussianSplatsBackground : PassDraws.gaussianSplats, group);
    };

    const renderSplatLight = (group: Scene.Group, camera: RenderCamera, depthTexture: Texture) => {
      updateInternal(group, camera, depthTexture, null, Mask.Transparent, false);
      renderPass(PassDraws.splatLight, group);
    };

    /** The programs `pass` draws the direct volumes of `group` with, by the view's levels (`ViewLevels`) */
    const selectVolumePrograms = (pass: Pass, group: Scene.Group) => {
      const { renderables } = group;
      // (volumes are a group of their own)
      if (!renderables[0]?.viewLevels) return;
      const target = ctx.getRenderPassTarget();
      for (let i = 0, il = renderables.length; i < il; ++i) {
        const r = renderables[i];
        if (r.state.disposed || !r.state.visible) continue;
        r.viewLevels?.selectProgram(() => collectFrom(pass, [r], target, false, undefined));
      }
    };

    const renderVolume = (group: Scene.Group, camera: RenderCamera, depthTexture: Texture) => {
      updateInternal(group, camera, depthTexture, null, Mask.Transparent, false);
      selectVolumePrograms({ name: 'volume' }, group);
      drawPass(PassDraws.volume, group);
    };

    const renderWboitTransparent = (group: Scene.Group, camera: RenderCamera, depthTexture: Texture | null) => {
      updateInternal(group, camera, depthTexture, null, Mask.Transparent, false);
      selectVolumePrograms({ name: 'wboitTransparent' }, group);
      drawPass(PassDraws.wboitTransparent, group);
    };

    const renderDpoitTransparent = (
      group: Scene.Group,
      camera: RenderCamera,
      depthTexture: Texture,
      dpoitTextures: { depth: Texture; frontColor: Texture },
    ) => {
      arrayMapUpsert(sharedTexturesList, 'tDpoitDepth', dpoitTextures.depth);
      arrayMapUpsert(sharedTexturesList, 'tDpoitFrontColor', dpoitTextures.frontColor);

      updateInternal(group, camera, depthTexture, null, Mask.Transparent, false);
      drawPass(PassDraws.dpoitTransparent, group);
    };

    /** The colour uniforms in `cs` (`colorToVec3`, `getLightIntensities`), from the props */
    function setColorUniforms(cs: ColorSpace) {
      colorToVec3(bgColor, p.backgroundColor, cs);
      ValueCell.update(globalUniforms.uFogColor, Vec3.copy(globalUniforms.uFogColor.ref.value, bgColor));
      const { uHighlightColor, uMarkPrimaryColor, uMarkSecondaryColor, uSelectColor, uDimColor } = globalUniforms;
      ValueCell.update(uHighlightColor, colorToVec3(uHighlightColor.ref.value, p.highlightColor, cs));
      ValueCell.update(uMarkPrimaryColor, colorToVec3(uMarkPrimaryColor.ref.value, p.markPrimaryColor, cs));
      ValueCell.update(uMarkSecondaryColor, colorToVec3(uMarkSecondaryColor.ref.value, p.markSecondaryColor, cs));
      ValueCell.update(uSelectColor, colorToVec3(uSelectColor.ref.value, p.selectColor, cs));
      ValueCell.update(uDimColor, colorToVec3(uDimColor.ref.value, p.dimColor, cs));
      const { ambient, keyScale } = getLightIntensities(p.ambientIntensity, p.light, cs);
      Object.assign(light, getLight(p.light, cs, keyScale, light));
      ValueCell.update(globalUniforms.uLightColor, light.color);
      Vec3.scale(ambientColor, colorToVec3(ambientColor, p.ambientColor, cs), ambient);
      ValueCell.update(globalUniforms.uAmbientColor, ambientColor);
    }

    return {
      clear: (toBackgroundColor: boolean, ignoreTransparentBackground?: boolean, forceToTransparency?: boolean) => {
        ctx.setScissor(viewport.x, viewport.y, viewport.width, viewport.height);
        if (forceToTransparency || (transparentBackground && !ignoreTransparentBackground)) {
          ctx.clear({ color: [0, 0, 0, 0], depth: 0 });
        } else if (toBackgroundColor) {
          ctx.clear({ color: [bgColor[0], bgColor[1], bgColor[2], 1], depth: 0 });
        } else {
          ctx.clear({ color: [1, 1, 1, 1], depth: 0 });
        }
      },
      clearDepth: (packed = false) => {
        ctx.setScissor(viewport.x, viewport.y, viewport.width, viewport.height);
        // the far plane: depth 0, packed as zeros
        if (packed) {
          ctx.clear({ color: [0, 0, 0, 0], depth: 0 });
        } else {
          ctx.clear({ depth: 0 });
        }
      },
      update,
      prepareCull: culling.prepare,
      prepareGaussianSplats: (scene: Scene, camera: RenderCamera) => {
        if (scene.hasGaussianSplats || scene.hasSplatLight) sortGaussianSplats(scene, camera);
      },
      prepareVolumes: (scene: Scene, camera: RenderCamera, scale: number, isDrawing: boolean) => {
        const { renderables, view } = scene.volumes;
        let isMade = false;
        for (let i = 0, il = renderables.length; i < il; ++i) {
          const r: GraphicsRenderable | undefined = renderables[i];
          // (a precompile's stand-in scene has the counts alone)
          if (!r || r.state.disposed || !r.state.visible) continue;
          if (r.viewLevels?.prepare(camera, view, scale, isDrawing)) isMade = true;
        }
        if (!isMade) return;
        // made in passes of their own viewport
        ctx.setViewport(viewport.x, viewport.y, viewport.width, viewport.height);
        ctx.setScissor(viewport.x, viewport.y, viewport.width, viewport.height);
      },
      prepareCullView: (scene: Scene.Group, isWhole?: boolean, twoPhase?: boolean, backs?: OcclusionPyramid) =>
        culling.prepareView(scene, isWhole, false, isWhole, twoPhase, backs),
      prepareSphereRaster: culling.prepareRaster,
      get cullSecondPending() {
        return culling.secondPending;
      },
      prepareCullSecond: culling.prepareSecond,
      renderOpaqueSecond,
      get gpuCulledCount() {
        return culling.culledCount;
      },

      renderPick,
      renderDepth,
      renderDepthOpaque,
      renderDepthOpaqueBack,
      renderDepthOpaqueBackSecond,
      renderClipGhost,
      renderDepthTransparent,
      renderMarkingDepth,
      renderMarkingMask,
      renderEmissiveOpaque,
      renderEmissiveTransparent,
      renderTracing,
      renderTracingSecond,
      renderBlended,
      renderOverlay,
      renderOpaque,
      renderBlendedTransparent,
      renderGaussianSplats,
      renderSplatLight,
      renderVolume,
      renderWboitTransparent,
      renderDpoitTransparent,

      collect,
      collectSignatures,

      withDisplayColors: <T>(draw: () => T): T => {
        if (p.colorSpace !== 'linear') return draw();
        setColorUniforms('display');
        try {
          return draw();
        } finally {
          setColorUniforms('linear');
        }
      },
      setTime: (time: number) => {
        ValueCell.updateIfChanged(globalUniforms.uTime, time);
      },
      setProps: (props: Partial<RendererProps>) => {
        // another space: every colour uniform again in it
        const spaceChanged = props.colorSpace !== undefined && props.colorSpace !== p.colorSpace;
        if (spaceChanged) p.colorSpace = props.colorSpace!;
        const cs = p.colorSpace;
        if (spaceChanged || (props.backgroundColor !== undefined && props.backgroundColor !== p.backgroundColor)) {
          if (props.backgroundColor !== undefined) p.backgroundColor = props.backgroundColor;
          colorToVec3(bgColor, p.backgroundColor, cs);
          ValueCell.update(globalUniforms.uFogColor, Vec3.copy(globalUniforms.uFogColor.ref.value, bgColor));
        }

        if (props.pickingAlphaThreshold !== undefined && props.pickingAlphaThreshold !== p.pickingAlphaThreshold) {
          p.pickingAlphaThreshold = props.pickingAlphaThreshold;
          ValueCell.update(globalUniforms.uPickingAlphaThreshold, p.pickingAlphaThreshold);
        }

        if (props.drawLists !== undefined && props.drawLists !== p.drawLists) {
          p.drawLists = props.drawLists;
          drawLists.reset();
        }
        if (props.sphereRaster !== undefined && props.sphereRaster !== p.sphereRaster) {
          p.sphereRaster = props.sphereRaster;
          if (p.sphereRaster === 'off') culling.rasterOff();
        }
        if (props.sphereRasterRadius !== undefined) p.sphereRasterRadius = props.sphereRasterRadius;
        if (props.freezeLevels !== undefined) p.freezeLevels = props.freezeLevels;
        // drawn from the next frame on (`update`)
        if (props.levelSpread !== undefined) p.levelSpread = props.levelSpread;
        if (props.debugLevels !== undefined && props.debugLevels !== p.debugLevels) {
          p.debugLevels = props.debugLevels;
          ValueCell.update(globalUniforms.uDebugLevels, p.debugLevels);
        }
        if (props.sphereRasterObjects !== undefined) p.sphereRasterObjects = props.sphereRasterObjects;

        if (props.colorMarker !== undefined && props.colorMarker !== p.colorMarker) {
          p.colorMarker = props.colorMarker;
        }
        if (spaceChanged || (props.highlightColor !== undefined && props.highlightColor !== p.highlightColor)) {
          if (props.highlightColor !== undefined) p.highlightColor = props.highlightColor;
          const u = globalUniforms.uHighlightColor;
          ValueCell.update(u, colorToVec3(u.ref.value, p.highlightColor, cs));
        }
        if (spaceChanged || (props.markPrimaryColor !== undefined && props.markPrimaryColor !== p.markPrimaryColor)) {
          if (props.markPrimaryColor !== undefined) p.markPrimaryColor = props.markPrimaryColor;
          const u = globalUniforms.uMarkPrimaryColor;
          ValueCell.update(u, colorToVec3(u.ref.value, p.markPrimaryColor, cs));
        }
        if (
          spaceChanged ||
          (props.markSecondaryColor !== undefined && props.markSecondaryColor !== p.markSecondaryColor)
        ) {
          if (props.markSecondaryColor !== undefined) p.markSecondaryColor = props.markSecondaryColor;
          const u = globalUniforms.uMarkSecondaryColor;
          ValueCell.update(u, colorToVec3(u.ref.value, p.markSecondaryColor, cs));
        }
        if (spaceChanged || (props.selectColor !== undefined && props.selectColor !== p.selectColor)) {
          if (props.selectColor !== undefined) p.selectColor = props.selectColor;
          const u = globalUniforms.uSelectColor;
          ValueCell.update(u, colorToVec3(u.ref.value, p.selectColor, cs));
        }
        if (spaceChanged || (props.dimColor !== undefined && props.dimColor !== p.dimColor)) {
          if (props.dimColor !== undefined) p.dimColor = props.dimColor;
          const u = globalUniforms.uDimColor;
          ValueCell.update(u, colorToVec3(u.ref.value, p.dimColor, cs));
        }
        if (props.highlightStrength !== undefined && props.highlightStrength !== p.highlightStrength) {
          p.highlightStrength = props.highlightStrength;
          ValueCell.update(globalUniforms.uHighlightStrength, p.highlightStrength);
        }
        if (props.selectStrength !== undefined && props.selectStrength !== p.selectStrength) {
          p.selectStrength = props.selectStrength;
          ValueCell.update(globalUniforms.uSelectStrength, p.selectStrength);
        }
        if (props.dimStrength !== undefined && props.dimStrength !== p.dimStrength) {
          p.dimStrength = props.dimStrength;
          ValueCell.update(globalUniforms.uDimStrength, p.dimStrength);
        }
        if (props.markerPriority !== undefined && props.markerPriority !== p.markerPriority) {
          p.markerPriority = props.markerPriority;
          ValueCell.update(globalUniforms.uMarkerPriority, p.markerPriority);
        }

        if (props.xrayEdgeFalloff !== undefined && props.xrayEdgeFalloff !== p.xrayEdgeFalloff) {
          p.xrayEdgeFalloff = props.xrayEdgeFalloff;
          ValueCell.update(globalUniforms.uXrayEdgeFalloff, p.xrayEdgeFalloff);
        }

        if (props.celSteps !== undefined && props.celSteps !== p.celSteps) {
          p.celSteps = props.celSteps;
          ValueCell.update(globalUniforms.uCelSteps, p.celSteps);
        }

        if (props.exposure !== undefined && props.exposure !== p.exposure) {
          p.exposure = props.exposure;
          ValueCell.update(globalUniforms.uExposure, p.exposure);
        }

        // the lights and the ambient together: in linear light each's intensity depends on the other's
        // (`getLightIntensities`)
        const lightChanged = props.light !== undefined && !deepEqual(props.light, p.light);
        const ambientChanged =
          (props.ambientColor !== undefined && props.ambientColor !== p.ambientColor) ||
          (props.ambientIntensity !== undefined && props.ambientIntensity !== p.ambientIntensity);
        if (spaceChanged || lightChanged || ambientChanged) {
          if (props.light !== undefined) p.light = props.light;
          if (props.ambientColor !== undefined) p.ambientColor = props.ambientColor;
          if (props.ambientIntensity !== undefined) p.ambientIntensity = props.ambientIntensity;
          const { ambient, keyScale } = getLightIntensities(p.ambientIntensity, p.light, cs);
          Object.assign(light, getLight(p.light, cs, keyScale, light));
          ValueCell.update(globalUniforms.uLightDirection, light.direction);
          ValueCell.update(globalUniforms.uLightColor, light.color);
          Vec3.scale(ambientColor, colorToVec3(ambientColor, p.ambientColor, cs), ambient);
          ValueCell.update(globalUniforms.uAmbientColor, ambientColor);
        }

        if (props.environment !== undefined && !deepEqual(props.environment, p.environment)) {
          p.environment = props.environment;
          setEnvironmentRotation();
        }
        setEnvironmentLight(cs);

        if (props.enableAnimation !== undefined && props.enableAnimation !== p.enableAnimation) {
          p.enableAnimation = props.enableAnimation;
          ValueCell.update(globalUniforms.uEnableAnimation, p.enableAnimation);
        }
      },
      setViewport: (x: number, y: number, width: number, height: number) => {
        ctx.setViewport(x, y, width, height);
        ctx.setScissor(x, y, width, height);
        if (x !== viewport.x || y !== viewport.y || width !== viewport.width || height !== viewport.height) {
          Viewport.set(viewport, x, y, width, height);
          ValueCell.update(globalUniforms.uViewport, Vec4.set(globalUniforms.uViewport.ref.value, x, y, width, height));
        }
      },
      setTransparentBackground: (value: boolean) => {
        transparentBackground = value;
      },
      setDrawingBufferSize: (width: number, height: number) => {
        if (width !== drawingBufferSize[0] || height !== drawingBufferSize[1]) {
          ValueCell.update(globalUniforms.uDrawingBufferSize, Vec2.set(drawingBufferSize, width, height));
        }
      },
      setPixelRatio: (value: number, viewRatio = value) => {
        ValueCell.update(globalUniforms.uPixelRatio, value);
        viewPixelRatio = viewRatio;
      },
      setOcclusionTest: (f: ((s: Sphere3D) => boolean) | null) => {
        isOccluded = f;
      },
      setStillViews: (still: boolean) => {
        lodView.still = still;
      },
      primeView: (camera: RenderCamera, scene: Scene) => {
        const still = lodView.still;
        lodView.still = false;
        try {
          update(camera, scene, createFrame(), true, false);
          culling.prepareView(scene.primitives, true, true);
          const { renderables } = scene.primitives;
          for (let i = 0, il = renderables.length; i < il; ++i) {
            const r = renderables[i];
            if (r.state.visible) r.tellWants?.(cullPlane, cullFrustum, lodView, true);
          }
        } finally {
          lodView.still = still;
        }
      },
      readDrawnLevels: (camera: RenderCamera, scene: Scene) => {
        const still = lodView.still;
        const occluded = isOccluded;
        lodView.still = true;
        isOccluded = null;
        const draws: ObjectDraws[] = [];
        try {
          update(camera, scene, createFrame(), false, false);
          culling.prepareView(scene.primitives, true);
          const { renderables } = scene.primitives;
          for (let i = 0, il = renderables.length; i < il; ++i) {
            const r = renderables[i];
            if (!isVisible(r, 'color')) continue;
            cullObject(r);
            const { dGeometryType, uInstanceCount } = r.values;
            draws.push({
              kind: dGeometryType.ref.value,
              lists: r.getDrawnLists?.(),
              segments: r.drawnSegments,
              instanceCount: uInstanceCount.ref.value,
            });
          }
          // its lists read before it returns: the next view's cull writes them
          return readDrawnLevels(draws);
        } finally {
          lodView.still = still;
          isOccluded = occluded;
        }
      },
      get occlusionTest() {
        return isOccluded;
      },
      setOcclusionPyramid: culling.setOcclusionPyramid,

      props: p,
      get stats(): RendererStats {
        return {
          programCount: ctx.stats.resourceCounts.program,
          shaderCount: ctx.stats.resourceCounts.shader,

          attributeCount: ctx.stats.resourceCounts.attribute,
          elementsCount: ctx.stats.resourceCounts.elements,
          framebufferCount: ctx.stats.resourceCounts.framebuffer,
          renderbufferCount: ctx.stats.resourceCounts.renderbuffer,
          textureCount: ctx.stats.resourceCounts.texture,
          vertexArrayCount: ctx.stats.resourceCounts.vertexArray,

          drawCount: stats.drawCount,
          instanceCount: stats.instanceCount,
          instancedDrawCount: stats.instancedDrawCount,
        };
      },
      get light(): Light {
        return light;
      },
      get ambientColor(): Vec3 {
        return globalUniforms.uAmbientColor.ref.value;
      },
      get environment() {
        if (p.environment.name === 'off') return undefined;
        return { light: globalUniforms.uEnvironmentLight.ref.value, getTransform: getEnvironmentTransform };
      },
      setEnvironmentImage: (image: EnvironmentImage | undefined) => {
        environmentImage = image;
        setEnvironmentRotation();
        setEnvironmentLight(p.colorSpace);
      },
      dispose: () => {
        culling.destroy();
        splatSorter?.sorter.destroy();
        globals.destroy();
        environmentTexture?.destroy();
        roomAwaited = undefined;
        if (emptyDepthTexture !== emptyDepthAlphaTexture) emptyDepthTexture.destroy();
        emptyDepthAlphaTexture.destroy();
        // TODO
      },
    };
  }
}

export { Renderer };
