/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The shape of a viewer's spec (viewer › Composition, What an app passes); its parts are checked by their place
// (`part-shapes.ts`).

import type { PassSet } from '@molstar/graphics/canvas3d/passes/pass-set';
import type { PrintSize } from '@molstar/ui/picture/size';
import type { ViewerBackground } from './page-background.js';
import type { PlaybackOptions } from './playback.js';
import {
  any,
  boolean,
  choice,
  either,
  fields,
  list,
  map,
  number,
  object,
  oneOf,
  own,
  problemOf,
  type Shape,
  string,
  whole,
} from './shape.js';
import type { HoverLabelPlace, StructViewerCanvasSpec, StructViewerLayoutSpec, StructViewerSpec } from './spec.js';
import { LayoutModes, ThemeShape } from './values.js';
import type { ExportImageStart } from './views/export/image-start.js';
import type { StructViewerLegendsSpec } from './views/looks/legends-shown.js';
import type { MenuPlace, StructViewerMenuSpec } from './views/menu/menu-model.js';
import type { SelectionPanelOptions } from './views/selection/selection-model.js';

type Group<K extends keyof StructViewerSpec> = NonNullable<StructViewerSpec[K]>;
const color = either<number | string>(whole(0, 0xffffff), string);
/** A background; whether a string is a color is asked on the page. */
export const BackgroundShape: Shape<ViewerBackground> = either(
  whole(0, 0xffffff),
  string,
  fields<Exclude<ViewerBackground, number | string>>({ light: color, dark: color }, { light: 1, dark: 1 }),
);

/** An object of a class (an `EffectList`, a `PassRegistry`), which is its package's. */
const isInstance = (v: unknown) =>
  typeof v === 'object' && v !== null && ![Object.prototype, Array.prototype, null].includes(Object.getPrototypeOf(v));
const effects = own<any>((v) => {
  if (isInstance(v)) return undefined;
  const wrong = Array.isArray(v) ? v.findIndex((e) => typeof e?.id !== 'string') : 0;
  if (!Array.isArray(v)) return 'is no list of effects';
  return wrong < 0 ? undefined : `its item ${wrong} is no effect`;
});
const PassKinds = fields<PassSet>(
  { wboit: any, dpoit: any, volume: any, clipGhost: any, splatLight: any, illumination: any, multiSample: any },
  {},
);
const passes = own<any>((v) => {
  if (isInstance(v)) return undefined;
  const p = problemOf(PassKinds, v);
  return p && (p.at ? `there is no pass '${p.at}'${p.why}` : p.why);
});
const extension = own<any>((v) => {
  const e = v as { id?: unknown; places?: unknown; stub?: { places?: unknown } | null; load?: unknown } | null;
  if (typeof e?.id !== 'string') return "is no viewer part: it has no 'id'";
  if (Array.isArray(e.places) || (Array.isArray(e.stub?.places) && typeof e.load === 'function')) return undefined;
  return `'${e.id}' has no 'places', nor a 'stub' of them and its 'load'`;
});

export const SpecShape = fields<StructViewerSpec>(
  {
    layout: fields<StructViewerLayoutSpec>(
      { mode: oneOf(LayoutModes), start: string, compactBelowPx: number(0), cornerRowBelowPx: number(0) },
      {},
    ),
    canvas: fields<StructViewerCanvasSpec>({ effects, passes }, {}),
    theme: ThemeShape,
    backgroundFollowsTheme: boolean,
    background: BackgroundShape,
    badge: string,
    autofocus: boolean,
    splash: boolean,
    places: list(object),
    add: list(object),
    tabs: list(string),
    cards: list(string),
    toolbar: list(string),
    overrides: map(any) as Shape<any>,
    extensions: list(extension),
    playback: fields<PlaybackOptions>(
      {
        place: choice({ auto: 1, card: 1, stage: 1, off: 1 }),
        keepClip: boolean,
        expanded: boolean,
        autoplayReducedMotion: boolean,
        wrap: boolean,
        size: choice({ sm: 1, lg: 1 }),
      },
      {},
    ),
    menu: fields<StructViewerMenuSpec>(
      {
        groupMin: whole(),
        placement: choice({ centred: 1, anchored: 1 }),
        places: map(fields<MenuPlace>({ view: string, section: string, title: string }, { view: 1, title: 1 })),
        forms: map<any>(object),
      },
      {},
    ),
    selection: fields<SelectionPanelOptions>(
      {
        summary: fields<NonNullable<SelectionPanelOptions['summary']>>({ namedStructures: whole() }, {}),
        oneOpen: boolean,
        superposeReference: choice({ first: 1, 'most-atoms': 1 }),
      },
      {},
    ),
    restoreMs: number(0),
    markdown: fields<Group<'markdown'>>({ maxImageHeight: number(1) }, {}),
    legends: fields<StructViewerLegendsSpec>({ show: boolean, max: whole() }, {}),
    hoverLabel: choice<HoverLabelPlace>({ 'bottom-right': 1, 'top-right': 1, cursor: 1, auto: 1 }),
    settings: fields<Group<'settings'>>({ behaviorsFirst: list(string) }, {}),
    export: fields<Group<'export'>>(
      {
        frame: fields<NonNullable<Group<'export'>['frame']>>({ maxWaitMs: number(0) }, {}),
        image: fields<ExportImageStart>(
          {
            size: either(
              choice({ viewport: 1, hd: 1, 'full-hd': 1, uhd: 1, '8k': 1 }),
              fields<{ width: number; height: number; unit?: 'px' }>(
                { width: whole(1), height: whole(1), unit: choice({ px: 1 }) },
                { width: 1, height: 1 },
              ),
              fields<PrintSize>(
                { width: number(0), height: number(0), unit: choice({ mm: 1, in: 1 }), dpi: number(1) },
                { width: 1, height: 1, unit: 1, dpi: 1 },
              ),
            ),
            autoCrop: boolean,
            format: choice({ png: 1, jpeg: 1, 'jpeg-hdr': 1, webp: 1 }),
            transparent: boolean,
            name: string,
          },
          {},
        ),
      },
      {},
    ),
    busy: fields<Group<'busy'>>({ showAfterMs: number(0) }, {}),
    bottomRow: fields<Group<'bottomRow'>>({ scale: boolean }, {}),
    overlay: fields<Group<'overlay'>>({ maxPerCorner: whole() }, {}),
    stagePane: fields<Group<'stagePane'>>(
      {
        open: choice({ panel: 1, floating: 1 }),
        floating: fields<NonNullable<Group<'stagePane'>['floating']>>(
          { width: number(1), height: number(1), inset: number(0) },
          { width: 1, height: 1, inset: 1 },
        ),
      },
      {},
    ),
  },
  {},
);
