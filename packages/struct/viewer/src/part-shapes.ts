/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The shapes of a part by its place and of a piece by what it is (viewer › Composition, What an app passes): their
// fields but `id` and `place`, and which does nothing beside which.

import { isState } from '@molstar/core/reactive';
import type { PiecePlace, StructPieceId, StructPieces } from './pieces.js';
import { unknownKind } from './scene-kinds.js';
import {
  boolean,
  choice,
  either,
  type FieldShapes,
  fields,
  fn,
  idle,
  type Idle,
  list,
  map,
  any,
  meant,
  number,
  own,
  type Shape,
  string,
} from './shape.js';
import type { OverlayCorner, PlaceContribution, SceneOtherRowPart } from './spec.js';

export type Place = PlaceContribution['place'];
/** The part of a place; one interface may be of several (a menu's row, a section). */
type PartOf<P extends Place, C = PlaceContribution> = C extends { readonly place: infer Q }
  ? P extends Q
    ? C
    : never
  : never;
type FieldsOf<T> = FieldShapes<Omit<T, 'id' | 'place'>>;

/** Why `v` is no view; undefined: it is one. */
export const viewWhy = (v: unknown) =>
  typeof (v as { mount?: unknown } | null)?.mount === 'function'
    ? undefined
    : "has no 'mount' (make it with 'domView')";
const view: Shape<any> = own(viewWhy);
const icon: Shape<any> = either(
  string,
  own((v) => (typeof v === 'object' && v !== null ? undefined : 'is no icon: its name, or a glyph')),
);
const label = string;

const kind = (of: 'node' | 'row'): Shape<any> =>
  own((v) => {
    if (typeof v !== 'string') return `is no kind of ${of}`;
    const wrong = unknownKind([v], of);
    return wrong && `'${v}' is no kind of ${of}${meant(v, wrong.known)}`;
  });
const args = map<any>(any) as Shape<any>;
const editorKey: Shape<any> = own((v) =>
  typeof v === 'object' && v !== null && ['type', 'format', 'provider'].some((k) => typeof (v as any)[k] === 'string')
    ? undefined
    : 'is none of { type }, { format }, { provider }',
);

/** A `when`, whichever it is (`When`). */
const when: Shape<any> = own((v) =>
  typeof v === 'boolean' || typeof v === 'function' || isState(v)
    ? undefined
    : 'is neither true nor false, a function nor a state',
);
const Section = { label, view, order: number(), open: boolean, when } satisfies FieldsOf<PartOf<'home-import'>>;
const MenuRow = {
  label,
  icon,
  command: string,
  args: fn,
  when,
  run: fn,
  kinds: idle("only a row of 'node-menu' is for kinds of row"),
  common: idle("only a row of 'node-menu' is in the inspector's bar"),
} satisfies FieldsOf<PartOf<'node-menu'>>;

/** Every field a place's part has. */
export const PartShapes: { readonly [P in Place]: FieldsOf<PartOf<P>> } = {
  'rail-tab': {
    label,
    icon,
    view,
    dock: choice({ head: 1, strip: 1, foot: 1 }),
    compactBar: boolean,
    when,
    fill: boolean,
    heading: fn,
    actions: fn,
  },
  card: { label, icon, view, fill: boolean, heading: fn },
  'stage-pane': { label, icon, view, when },
  page: { label, icon, view, command: string },
  'stage-top': {
    label,
    icon,
    view,
    shown: fn,
    heightPx: number(1),
    contentHeight: fn,
    maxShare: number(0, 1),
    endInset: number(0),
  },
  'canvas-toolbar': {
    label,
    icon,
    group: string,
    where: choice({ pill: 1, more: 1 }),
    command: string,
    values: args,
    menu: fn,
    run: fn,
    on: fn,
    keys: fn,
    needs: string,
    pane: string,
    labelOf: fn,
    visible: fn,
    badge: fn,
  },
  'rail-item': {
    label,
    icon,
    corner: boolean,
    command: string,
    values: args,
    caption: string,
    run: fn,
    menu: fn,
  },
  'canvas-overlay': {
    label,
    corner: choice<OverlayCorner>({ 'top-left': 1, 'top-right': 1, 'bottom-left': 1, 'bottom-right': 1 }),
    view,
    when,
  },
  'atom-menu': MenuRow,
  'canvas-menu': MenuRow,
  'sequence-menu': MenuRow,
  'summary-menu': MenuRow,
  'node-menu': { ...MenuRow, kinds: list(kind('row'), 1), common: number() },
  editor: { key: editorKey, editor: fn },
  'scene-row-part': { label, when, view },
  'scene-other-row': {
    label,
    icon,
    when,
    unavailable: fn,
    about: either(string, fn),
    line: fn,
    eye: fields<NonNullable<SceneOtherRowPart['eye']>>(
      {
        shown: fn,
        command: string,
        working: either(string, fn),
        args: fn,
        first: fields<NonNullable<NonNullable<SceneOtherRowPart['eye']>['first']>>(
          { command: string, ready: fn },
          { command: 1 },
        ),
      },
      { command: 1 },
    ),
    node: fn,
    remove: fields<NonNullable<SceneOtherRowPart['remove']>>(
      { command: string, made: fn, args: fn },
      { command: 1, made: 1 },
    ),
    opens: fields<NonNullable<SceneOtherRowPart['opens']>>(
      { command: string, title: string, args: fn, label: fn, refused: fn },
      { command: 1, title: 1 },
    ),
    view,
  },
  'home-import': Section,
  'selection-section': Section,
  'settings-section': Section,
  'export-section': Section,
  'export-output': Section,
  'canvas-section': Section,
  'inspector-section': Section,
};

const NoValues = { field: 'values', without: 'command', why: 'they are its arguments' } as const;
const NoArgs: readonly Idle[] = [
  { field: 'args', with: 'run', why: 'a press runs that' },
  { field: 'args', without: 'command', why: 'they are its arguments' },
];
/** What a press does is one thing, and what it shows is that thing's. */
export const PartIdle: { readonly [P in Place]?: readonly Idle<keyof PartOf<P> & string>[] | readonly Idle[] } = {
  'canvas-toolbar': [
    { field: 'run', with: 'pane', why: 'a press shows the pane' },
    { field: 'on', with: 'pane', why: 'the button is on while the pane shows' },
    { field: 'keys', with: 'pane', why: "its keys are its command's" },
    { field: 'command', with: 'run', why: 'a press runs that' },
    { field: 'on', with: 'command', why: 'the command says its own' },
    { field: 'keys', with: 'command', why: 'the command has its own' },
    NoValues,
  ],
  'rail-item': [{ field: 'command', with: 'run', why: 'a press runs that' }, NoValues],
  'atom-menu': NoArgs,
  'canvas-menu': NoArgs,
  'sequence-menu': NoArgs,
  'summary-menu': NoArgs,
  'node-menu': NoArgs,
};

type PieceOf<P extends PiecePlace> = Extract<StructPieces[StructPieceId], { place: P }>;
const Action: FieldsOf<PieceOf<'action'>> = {
  label,
  short: string,
  icon,
  common: either<number | false>(
    number(),
    own((v) => (v === false ? undefined : 'false: the menus only')),
  ),
  when,
  run: fn,
};
const NotInBar = idle("only an action of a row of Scene is in the inspector's bar");
const PieceShapes: { readonly [P in PiecePlace]: Shape<any> } = {
  action: fields(Action, {}),
  frame: fields<Omit<PieceOf<'frame'>, 'id' | 'place'>>({ view }, {}),
  'built-in-section': fields<Omit<PieceOf<'built-in-section'>, 'id' | 'place'>>({ order: number() }, {}),
  'inspector-form': fields<Omit<PieceOf<'inspector-form'>, 'id' | 'place'>>(
    { kinds: list(kind('node'), 1), view },
    {},
    [{ field: 'kinds', without: 'view', why: 'there is nothing to show for them' }],
  ),
};
const CanvasAction = fields<Omit<PieceOf<'action'>, 'id' | 'place'>>(
  { ...Action, common: NotInBar, short: idle("only a button of the inspector's bar has a short text") },
  {},
);

/** The names a part of `place` is read by; without one, an override's of any part or piece. */
export const partNames = (place?: Place): readonly string[] =>
  place !== undefined && Object.hasOwn(PartShapes, place)
    ? ['id', 'place', 'after', 'before', ...Object.keys(PartShapes[place])]
    : [...new Set(['id', 'place', ...[...Object.values(PartShapes), Action].flatMap((f) => Object.keys(f)), 'order'])];

/** What the override of a piece may set. */
export const pieceShape = (id: StructPieceId, place: PiecePlace): Shape<any> =>
  /^core\.(atom|canvas|selection)\./.test(id) ? CanvasAction : PieceShapes[place];
