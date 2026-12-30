/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The shapes the canvas alone takes (viewer › Composition, What an app passes): its loads, which a viewer's host takes too.

import type { StructCanvasLoad, StructCanvasOptions } from './canvas.js';
import type { StructHostLoad } from './host-loads.js';
import { any, boolean, by, choice, fields, fn, list, object, type Shape, string } from './shape.js';

/** A load of one kind, its `kind` read before. */
export type LoadOf<K extends StructHostLoad['kind']> = Omit<Extract<StructHostLoad, { kind: K }>, 'kind'>;

const hierarchy = choice({ default: 1, model: 1, 'all-models': 1 });

export const FileLoads = {
  url: fields<LoadOf<'url'>>({ url: string, format: string, binary: boolean, assembly: string, hierarchy }, { url: 1 }),
  entry: fields<LoadOf<'entry'>>(
    { source: string, ids: list(string, 1), assembly: string, hierarchy },
    { source: 1, ids: 1 },
  ),
} satisfies { readonly [K in StructCanvasLoad['kind']]: Shape<LoadOf<K>> };

export const CanvasOptionsShape = fields<StructCanvasOptions>(
  {
    loads: list(by<StructCanvasLoad>('kind', FileLoads)),
    onClick: fn,
    // read on the element, refused by its own words
    background: any,
    keys: boolean,
    tooltip: any,
    name: string,
    scroll: choice({ page: 1, picture: 1 }),
    spec: object,
    canvasHost: fn,
    assets: fn,
  },
  {},
);
