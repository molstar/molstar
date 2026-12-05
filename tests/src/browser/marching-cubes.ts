/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import './index.html';
import { resizeCanvas } from '@molstar/graphics/canvas3d/util';
import { Canvas3DParams, Canvas3D } from '@molstar/graphics/canvas3d/canvas3d';
import { createWebGLCanvas3DContext } from '@molstar/graphics/canvas3d/webgl';
import { isWebGLContext } from '@molstar/graphics/gl/contexts/webgl';
import { ColorNames } from '@molstar/core/util/color/names';
import { type PositionData, Box3D, Sphere3D } from '@molstar/core/math/geometry';
import { OrderedSet } from '@molstar/core/data/int';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { computeGaussianDensity } from '@molstar/core/math/geometry/gaussian-density';
import { calcActiveVoxels } from '@molstar/graphics/gl/webgl/compute/marching-cubes/active-voxels';
import { createHistogramPyramid } from '@molstar/graphics/gl/webgl/compute/histogram-pyramid/reduction';
import { createIsosurfaceBuffers } from '@molstar/graphics/gl/webgl/compute/marching-cubes/isosurface';
import { TextureMesh } from '@molstar/graphics/geo/geometry/texture-mesh/texture-mesh';
import { Color } from '@molstar/core/util/color';
import { createRenderObject } from '@molstar/graphics/gl/render-object';
import { Representation } from '@molstar/graphics/repr/representation';
import { computeMarchingCubesMesh } from '@molstar/graphics/geo/util/marching-cubes/algorithm';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { GaussianDensityTexture2d } from '@molstar/graphics/geo/gaussian-density/gpu';
import { DefaultCanvasEffects } from '@molstar/graphics/canvas3d/effects/default';
import { DefaultPasses } from '@molstar/graphics/canvas3d/passes/default-passes';

const parent = document.getElementById('app')!;
parent.style.width = '100%';
parent.style.height = '100%';

const canvas = document.createElement('canvas');
parent.appendChild(canvas);

const assetManager = new DefaultAssetManager();

const canvas3dContext = createWebGLCanvas3DContext(canvas, assetManager, { passes: DefaultPasses });
const canvas3d = Canvas3D.create(
  canvas3dContext,
  PD.merge(Canvas3DParams, PD.getDefaultValues(Canvas3DParams), {
    renderer: { backgroundColor: ColorNames.white },
    camera: { mode: 'orthographic' },
  }),
  {},
  { effects: DefaultCanvasEffects },
);
resizeCanvas(canvas, parent, canvas3dContext.pixelScale);
canvas3dContext.syncPixelScale();
canvas3d.requestResize();
canvas3d.animate();

canvas3d.input.resize.subscribe(() => {
  resizeCanvas(canvas, parent, canvas3dContext.pixelScale);
  canvas3dContext.syncPixelScale();
  canvas3d.requestResize();
});

async function init() {
  const webgl = canvas3d.graphics;
  if (!isWebGLContext(webgl)) throw new Error('the fragment-shader marching cubes need WebGL');

  const position: PositionData = {
    x: [0, 2],
    y: [0, 2],
    z: [0, 2],
    indices: OrderedSet.ofSortedArray([0, 1]),
  };
  const box = Box3D.create(Vec3.create(0, 0, 0), Vec3.create(2, 2, 2));
  const radius = () => 1.8;
  const props = {
    resolution: 0.1,
    radiusOffset: 0,
    smoothness: 1.5,
  };
  const isoValue = Math.exp(-props.smoothness);

  console.time('gpu gaussian');
  const densityTextureData = GaussianDensityTexture2d(webgl, position, box, radius, true, props);
  webgl.waitForGpuCommandsCompleteSync();
  console.timeEnd('gpu gaussian');

  console.time('gpu mc');
  console.time('gpu mc active');
  const activeVoxelsTex = calcActiveVoxels(
    webgl,
    densityTextureData.texture,
    'alpha',
    densityTextureData.gridDim,
    densityTextureData.gridTexDim,
    isoValue,
    densityTextureData.gridTexScale,
  );
  webgl.waitForGpuCommandsCompleteSync();
  console.timeEnd('gpu mc active');

  console.time('gpu mc pyramid');
  const compacted = createHistogramPyramid(
    webgl,
    activeVoxelsTex,
    densityTextureData.gridTexScale,
    densityTextureData.gridTexDim,
  );
  webgl.waitForGpuCommandsCompleteSync();
  console.timeEnd('gpu mc pyramid');

  console.time('gpu mc vert');
  const gv = createIsosurfaceBuffers(
    webgl,
    activeVoxelsTex,
    densityTextureData.texture,
    'alpha',
    compacted,
    densityTextureData.gridDim,
    densityTextureData.gridTexDim,
    densityTextureData.gridDataDim,
    densityTextureData.transform,
    isoValue,
    false,
    true,
    Vec3.create(0, 1, 2),
    true,
  );
  webgl.waitForGpuCommandsCompleteSync();
  console.timeEnd('gpu mc vert');
  console.timeEnd('gpu mc');

  console.log({
    ...webgl.stats,
    programCount: webgl.stats.resourceCounts.program,
    shaderCount: webgl.stats.resourceCounts.shader,
  });

  const mcBoundingSphere = Sphere3D.fromBox3D(Sphere3D(), densityTextureData.bbox);
  const mcIsosurface = TextureMesh.create(
    gv.vertexCount,
    1,
    gv.vertexTexture,
    gv.groupTexture,
    gv.normalTexture,
    mcBoundingSphere,
  );
  const mcIsoSurfaceProps = {
    ...PD.getDefaultValues(TextureMesh.Params),
    doubleSided: true,
    flatShaded: true,
    alpha: 1.0,
  };
  const mcIsoSurfaceValues = TextureMesh.Utils.createValuesSimple(mcIsosurface, mcIsoSurfaceProps, Color(0x112299), 1);
  // console.log('mcIsoSurfaceValues', mcIsoSurfaceValues)
  const mcIsoSurfaceState = TextureMesh.Utils.createRenderableState(mcIsoSurfaceProps);
  const mcIsoSurfaceRenderObject = createRenderObject('texture-mesh', mcIsoSurfaceValues, mcIsoSurfaceState, -1);
  const mcIsoSurfaceRepr = Representation.fromRenderObject('texture-mesh', mcIsoSurfaceRenderObject);

  canvas3d.add(mcIsoSurfaceRepr);
  canvas3d.requestCameraReset();

  //

  console.time('cpu gaussian');
  const densityData = await computeGaussianDensity(position, box, radius, props).run();
  console.timeEnd('cpu gaussian');
  console.log({ densityData });

  const params = {
    isoLevel: isoValue,
    scalarField: densityData.field,
    idField: densityData.idField,
  };

  console.time('cpu mc');
  const surface = await computeMarchingCubesMesh(params).run();
  console.timeEnd('cpu mc');
  console.log('surface', surface);
  Mesh.transform(surface, densityData.transform);
  const meshProps = {
    ...PD.getDefaultValues(Mesh.Params),
    doubleSided: true,
    flatShaded: false,
    alpha: 1.0,
  };
  const meshValues = Mesh.Utils.createValuesSimple(surface, meshProps, Color(0x995511), 1);
  const meshState = Mesh.Utils.createRenderableState(meshProps);
  const meshRenderObject = createRenderObject('mesh', meshValues, meshState, -1);
  const meshRepr = Representation.fromRenderObject('mesh', meshRenderObject);

  canvas3d.add(meshRepr);
  canvas3d.requestCameraReset();
}

init();
