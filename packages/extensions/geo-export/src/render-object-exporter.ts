/**
 * Copyright (c) 2021-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Sukolsak Sakshuwong <sukolsak@stanford.edu>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { GraphicsRenderObject } from '@molstar/graphics/gl/render-object';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { RuntimeContext } from '@molstar/core/task';

export type RenderObjectExportData = {
  [k: string]: string | Uint8Array | ArrayBuffer | undefined;
};

export interface RenderObjectExporter<D extends RenderObjectExportData> {
  readonly fileExtension: string;
  add(renderObject: GraphicsRenderObject, graphics: GraphicsContext, ctx: RuntimeContext): Promise<void> | undefined;
  /** `renderObjects` as they are now: they may go or be made anew while they are written */
  addAll(
    renderObjects: readonly GraphicsRenderObject[],
    graphics: GraphicsContext,
    ctx: RuntimeContext,
    onObject?: (index: number, count: number) => Promise<void> | void,
  ): Promise<void>;
  getData(ctx: RuntimeContext): Promise<D>;
  getBlob(ctx: RuntimeContext): Promise<Blob>;
}
