/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The shapes of what a host's one call and its methods take (viewer › Composition, What an app passes). The attributes
// and the URL's parameters read their words and ranges from the options' (`host-params.ts`).

import { FileLoads, type LoadOf } from './canvas-shapes.js';
import type { StructViewerElementOptions, StructViewerElementSpec } from './element.js';
import type { StructHostLoad } from './host-loads.js';
import type { StructHostOptions, StructViewerHostInit } from './host.js';
import {
  boolean,
  by,
  choice,
  either,
  type FieldShapes,
  fields,
  fn,
  list,
  number,
  object,
  own,
  type Shape,
  string,
} from './shape.js';
import { BackgroundShape } from './spec-shapes.js';
import { ControlsShape, PanelShape, ThemeShape, WidthShape } from './values.js';
import type { StructViewerOptions } from './viewer.js';

const none = own<null>((v) => (v === null ? undefined : 'nor null'));
const format = choice({ mvsj: 1, mvsx: 1 });

const Loads: { readonly [K in StructHostLoad['kind']]: Shape<LoadOf<K>> } = {
  ...FileLoads,
  snapshot: fields<LoadOf<'snapshot'>>({ url: string }, { url: 1 }),
  'snapshot-id': fields<LoadOf<'snapshot-id'>>({ id: string }, { id: 1 }),
  mvs: fields<LoadOf<'mvs'>>({ url: string, format }, { url: 1 }),
  'mvs-data': fields<LoadOf<'mvs-data'>>(
    {
      data: either(
        string,
        own((v) => (v instanceof Uint8Array ? undefined : 'nor bytes')),
      ),
      format,
    },
    { data: 1 },
  ),
  emdb: fields<LoadOf<'emdb'>>({ id: string, detail: number(0) }, { id: 1 }),
};
export const LoadsShape = list(by<StructHostLoad>('kind', Loads));

export const OptionShapes: FieldShapes<StructHostOptions> = {
  embedded: boolean,
  panel: PanelShape,
  view: string,
  panelWidth: WidthShape,
  controls: ControlsShape,
  expanded: boolean,
  theme: ThemeShape,
  splash: boolean,
  pdbProvider: choice({ pdbe: 1, rcsb: 1, pdbj: 1 }),
  emdbProvider: choice({ pdbe: 1, rcsb: 1 }),
  volumeStreamingServer: either(string, none),
  stateServer: string,
  pixelScale: number(0.1, 2),
  pickScale: number(0.1, 1),
  pickPadding: number(0, 10),
  transparency: choice({ blended: 1, wboit: 1, dpoit: 1 }),
  resolutionMode: choice({ auto: 1, scaled: 1, native: 1 }),
  graphicsBackend: choice({ auto: 1, webgpu: 1, webgl: 1, webgl2: 1, webgl1: 1 }),
  powerPreference: choice({ default: 1, 'high-performance': 1, 'low-power': 1 }),
  allowMajorPerformanceCaveat: boolean,
  stats: boolean,
  illumination: boolean,
  background: BackgroundShape,
  debug: boolean,
  timing: boolean,
};

const later = { field: 'loadsLater', with: 'loads', why: 'they say it themselves' } as const;
export const InitShape = fields<StructViewerHostInit>(
  {
    pluginSpec: object,
    viewerSpec: object,
    ports: object,
    options: fields<StructHostOptions>(OptionShapes, {}, [
      { field: 'controls', with: 'embedded', but: 'auto', why: 'an embedded viewer shows its panel over the canvas' },
    ]),
    loads: LoadsShape,
    loadsLater: boolean,
    canvasHost: either(fn, none),
  },
  {},
  [later],
);

/** What `createStructViewer` takes beside the spec. */
export const ViewerOptionsShape = fields<StructViewerOptions>(
  { canvasHost: fn, kept: object, loadsLater: boolean, load: fn, timers: object },
  {},
);

/** The second argument of `show`. */
export interface ShowOptions {
  readonly section?: string;
  readonly context?: object;
}
export const ShowShape = fields<ShowOptions>({ section: string, context: object }, {});
export const OriginShape = choice({ url: 1, host: 1 });

export const ElementSpecShape = fields<StructViewerElementSpec>({ plugin: object, viewer: object }, {});
export const ElementOptionsShape = fields<StructViewerElementOptions & { readonly tag?: string }>(
  { tag: string, defaultSpec: fn, create: fn },
  {},
);
