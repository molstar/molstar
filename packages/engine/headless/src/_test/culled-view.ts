/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { type GraphicsRenderable, LodView } from '@molstar/graphics/gl/renderable';

/**
 * The view a renderer culled `renderable` for on the GPU last (`Renderer.prepareCull`), which what was culled is asked by
 * (`Renderable.getRasterInput`)
 */
export function watchCulledView(renderable: GraphicsRenderable) {
  let view = LodView();
  const prepareCull = renderable.prepareCull!;
  renderable.prepareCull = (cameraPlane, frustum, frame, lod, ...rest) => {
    view = lod;
    return prepareCull(cameraPlane, frustum, frame, lod, ...rest);
  };
  return () => view;
}
