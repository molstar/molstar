/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import './index.html';
import { resizeCanvas } from '@molstar/graphics/canvas3d/util';
import { Canvas3D } from '@molstar/graphics/canvas3d/canvas3d';
import { createWebGLCanvas3DContext } from '@molstar/graphics/canvas3d/webgl';
import { LinesBuilder } from '@molstar/graphics/geo/geometry/lines/lines-builder';
import { Mat4 } from '@molstar/core/math/linear-algebra';
import { DodecahedronCage } from '@molstar/graphics/geo/primitive/dodecahedron';
import { Lines } from '@molstar/graphics/geo/geometry/lines/lines';
import { Color } from '@molstar/core/util/color';
import { createRenderObject } from '@molstar/graphics/gl/render-object';
import { Representation } from '@molstar/graphics/repr/representation';
import { ParamDefinition } from '@molstar/core/util/param-definition';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { DefaultCanvasEffects } from '@molstar/graphics/canvas3d/effects/default';
import { DefaultPasses } from '@molstar/graphics/canvas3d/passes/default-passes';

const parent = document.getElementById('app')!;
parent.style.width = '100%';
parent.style.height = '100%';

const canvas = document.createElement('canvas');
parent.appendChild(canvas);

const assetManager = new DefaultAssetManager();

const canvas3dContext = createWebGLCanvas3DContext(canvas, assetManager, { passes: DefaultPasses });
const canvas3d = Canvas3D.create(canvas3dContext, {}, {}, { effects: DefaultCanvasEffects });
resizeCanvas(canvas, parent, canvas3dContext.pixelScale);
canvas3dContext.syncPixelScale();
canvas3d.requestResize();
canvas3d.animate();

canvas3d.input.resize.subscribe(() => {
  resizeCanvas(canvas, parent, canvas3dContext.pixelScale);
  canvas3dContext.syncPixelScale();
  canvas3d.requestResize();
});

function linesRepr() {
  const linesBuilder = LinesBuilder.create();
  const t = Mat4.identity();
  const dodecahedronCage = DodecahedronCage();
  linesBuilder.addCage(t, dodecahedronCage, 0);
  const lines = linesBuilder.getLines();

  const props = ParamDefinition.getDefaultValues(Lines.Utils.Params);
  const values = Lines.Utils.createValuesSimple(lines, props, Color(0xff0000), 3);
  const state = Lines.Utils.createRenderableState(props);
  const renderObject = createRenderObject('lines', values, state, -1);
  const repr = Representation.fromRenderObject('cage-lines', renderObject);
  return repr;
}

canvas3d.add(linesRepr());
canvas3d.requestCameraReset();
