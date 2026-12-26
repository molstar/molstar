/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Selection panel's Clipping section, headless (viewer › Selection › Clipping): Cut (the shape chosen once, then where
// it goes: Through the middle, Around the selection, Draw on the canvas), what new cuts go through, one active cut (its
// editor open, its handles shown while the section is: the clip tool on it), each row's shape, what it cuts, drawn in
// the scene and remove; the editor (the flip, its one size, its Representations, Kept whole, Position and size, In the
// scene: an added cut keeps its shape) and the Settings. Every
// action is a `clipping.*` command; the cuts, settings and representations are read from the plugin after each step
// (their `list`, `settings` and `representations` reads).

import { leadsTo } from '../leads.js';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { OwnAction } from '@molstar/ui/components/action/action';
import { latestWins, type Transaction } from '@molstar/ui/commands/transactions';
import { through } from '../edit-through.js';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import type { Ref, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { IconName } from '@molstar/ui/components/icon/icon';
import type {
  ClippableInfo,
  ClipSettings,
  CutDrawing,
  CutField,
  CutInfo,
  CutShape,
} from '@molstar/struct-plugin/default';
import type { EditRunOptions } from '../run-options.js';
import { toolOf } from './tool-of.js';

export interface ClippingHost {
  readonly plugin: StructPlugin;
  run(id: string, args?: object, options?: EditRunOptions): Promise<StructResult>;
}

export const CutShapeLabels: Readonly<Record<CutShape, string>> = {
  plane: 'Plane',
  sphere: 'Sphere',
  cube: 'Box',
  cylinder: 'Cylinder',
  infiniteCone: 'Cone',
};
export const CutShapeIcons: Readonly<Record<CutShape, string>> = {
  plane: 'square',
  sphere: 'circle',
  cube: 'box',
  cylinder: 'cylinder',
  infiniteCone: 'cone',
};
export const CutShapeList = Object.keys(CutShapeLabels) as CutShape[];

/** What a row says it cuts: "Cartoon of Polymer, Ball & Stick of Ligand", or "4 representations" past three. */
export function cutsWhat(cut: CutInfo, names: ReadonlyMap<Ref, string>): string {
  const refs = cut.representations;
  if (refs.length > 3) return `${refs.length} representations`;
  return refs.map((r) => names.get(r) ?? r).join(', ');
}

// --- Cut: the shape chosen once, then where it goes ----------------------------------------------------------------

/** Where a new cut goes: through the middle (or the selection), around the selection, or drawn on the canvas. */
export type CutKind = 'middle' | 'around' | 'draw';

/** A Cut action: its word, icon, what it makes now for the picked shape (with or without a selection), why it cannot. */
export interface CutKindRow {
  readonly kind: CutKind;
  readonly label: string;
  readonly icon: IconName;
  readonly hint: string;
  /** Why it cannot run now; none: a press runs it. */
  readonly disabled?: string;
}

/** What Through the middle makes per shape, through the selection and with nothing selected. */
const MiddleHints: Readonly<Record<CutShape, readonly [selected: string, middle: string]>> = {
  plane: [
    'A plane through the selection facing you: the front away',
    'A plane through the middle facing you: the front away',
  ],
  sphere: ['A sphere at the selection, its inside cut away', 'A sphere at the middle, its inside cut away'],
  cube: ['A slab through the selection facing you, kept', 'A 12 Å slab through the middle facing you, kept'],
  cylinder: [
    'A shaft through the selection along your view, cut away',
    'A shaft through the middle along your view, cut away',
  ],
  infiniteCone: [
    'A cone from the selection opening toward you, cut away',
    'A cone from the middle opening toward you, cut away',
  ],
};

/** The words and icons of the three actions. */
const CutKinds: readonly (readonly [CutKind, string, IconName])[] = [
  ['middle', 'Through the middle', 'layers'],
  ['around', 'Around the selection', 'scan'],
  ['draw', 'Draw', 'pencil'],
];

// --- the editor's one size and its Position and size ----------------------------------------------------------------

/** A shape's one size, unfolded under the flip: a sphere's diameter, a box's depth, a cylinder's diameter, a cone's half-angle; a plane none. */
export function cutSizeParams(cut: CutInfo): PD.Params | undefined {
  const length = (label: string, value: number) =>
    PD.Numeric(+value.toFixed(1), { min: 0.5, max: Math.max(100, Math.ceil(3 * value)), step: 0.5 }, { label });
  switch (cut.shape) {
    case 'plane':
      return undefined;
    case 'sphere':
      return { value: length('Diameter (Å)', cut.scale[0]) };
    case 'cube':
      return { value: length('Depth (Å)', cut.scale[1]) };
    case 'cylinder':
      return { value: length('Diameter (Å)', cut.scale[0]) };
    case 'infiniteCone':
      return {
        value: PD.Numeric(+(cut.angle ?? 25).toFixed(1), { min: 1, max: 89, step: 1 }, { label: 'Half-angle (°)' }),
      };
  }
}

/** The one size as it is now. */
export function cutSizeValue(cut: CutInfo): number {
  const v =
    cut.shape === 'cube' ? cut.scale[1] : cut.shape === 'infiniteCone' ? (cut.angle ?? 25) : (cut.scale[0] ?? 0);
  return +v.toFixed(1);
}

/** The one size set as `clipping.update`'s params: the other sizes kept in proportion (an ellipsoid stays one). */
export function cutSizeUpdate(cut: CutInfo, value: number): Record<string, unknown> {
  const [x, y, z] = cut.scale;
  switch (cut.shape) {
    case 'sphere':
      return { scale: [value, (y * value) / x, (z * value) / x] };
    case 'cube':
      return { scale: [x, value, z] };
    case 'cylinder':
      return { scale: [value, y, (z * value) / x] };
    case 'infiniteCone':
      return { angle: value };
    default:
      return {};
  }
}

const Position = PD.Vec3(Vec3(), {}, { description: 'Its center (Å); a plane goes through it, a cone starts at it' });
const Direction = (description: string) => PD.Vec3(Vec3.create(0, 1, 0), {}, { description });
const Length = (label: string) => PD.Numeric(10, { min: 0.1, max: 2000, step: 0.1 }, { label });
const Twist = PD.Numeric(
  0,
  { min: -180, max: 180, step: 1 },
  { label: 'Twist (°)', description: 'Its turn about its up' },
);

/** The fields of a shape's Position and size: a box's and an ellipsoid's up, twist and three sizes; a cylinder's axis, twist, two diameters and height. */
export function cutFormParams(shape: CutShape): PD.Params {
  switch (shape) {
    case 'plane':
      return { position: Position, normal: Direction('It cuts away the side this points to') };
    case 'sphere':
      return {
        position: Position,
        up: Direction('Its second axis'),
        twist: Twist,
        size: PD.Vec3(Vec3.create(10, 10, 10), {}, { label: 'Diameters (Å)' }),
      };
    case 'cube':
      return {
        position: Position,
        up: Direction('Its height axis'),
        twist: Twist,
        size: PD.Vec3(Vec3.create(10, 10, 10), {}, { label: 'Edges (Å)' }),
      };
    case 'cylinder':
      return {
        position: Position,
        axis: Direction('Its axis'),
        twist: Twist,
        diameter: Length('Diameter (Å)'),
        across: Length('Diameter across (Å)'),
        height: Length('Height (Å)'),
      };
    case 'infiniteCone':
      return {
        position: Position,
        axis: Direction('Which way it opens'),
        angle: PD.Numeric(25, { min: 1, max: 89, step: 1 }, { label: 'Half-angle (°)' }),
      };
  }
}

const round = (v: readonly number[], digits: number) =>
  Vec3.create(...([0, 1, 2].map((i) => +v[i].toFixed(digits)) as [number, number, number]));

/** A cut as its form shows it (Å to 2 decimals, directions to 3: nothing finer is meant). */
export function cutFormValues(cut: CutInfo): Record<string, unknown> {
  const position = round(cut.position, 2);
  const up = round(cut.normal, 3);
  const twist = +cut.twist.toFixed(1);
  const scale = round(cut.scale, 2);
  switch (cut.shape) {
    case 'plane':
      return { position, normal: up };
    case 'sphere':
    case 'cube':
      return { position, up, twist, size: scale };
    case 'cylinder':
      return { position, axis: up, twist, diameter: scale[0], across: scale[2], height: scale[1] };
    case 'infiniteCone':
      return { position, axis: up, angle: +(cut.angle ?? 25).toFixed(1) };
  }
}

// --- Settings and In the scene ------------------------------------------------------------------------------------

const ghostOff = (p: { ghost?: boolean }) => !p.ghost;
export const SettingsFormParams = {
  variant: PD.Select<'pixel' | 'instance'>(
    'pixel',
    [
      ['pixel', 'Pixel'],
      ['instance', 'Instance'],
    ],
    { label: 'Cut by', description: 'Pixel: through, pixel by pixel; instance: whole copies left out by their center' },
  ),
  solidSurface: PD.Boolean(true, { label: 'Solid surface', description: 'A cut surface closed by a cap' }),
  fadeNormal: PD.Boolean(false, { label: 'Fade arrow', description: "The handles' arrow fades toward the viewer" }),
  ghost: PD.Boolean(false, { label: 'Ghost', description: 'What the cuts remove shown as a faint ghost' }),
  ghostColor: PD.Color(0x8c8c8c as never, { label: 'Ghost color', hideIf: ghostOff }),
  ghostOpacity: PD.Numeric(0.15, { min: 0, max: 1, step: 0.01 }, { label: 'Ghost opacity', hideIf: ghostOff }),
  ghostEdgeOpacity: PD.Numeric(0.5, { min: 0, max: 1, step: 0.01 }, { label: 'Ghost edges', hideIf: ghostOff }),
  ghostResolution: PD.Numeric(0.5, { min: 0.25, max: 1, step: 0.25 }, { label: 'Ghost resolution', hideIf: ghostOff }),
};

export const DrawingFormParams = {
  walls: PD.Boolean(true, { label: 'Walls' }),
  wallColor: PD.Color(0x8fb8ec as never, { label: 'Wall color', hideIf: (p: { walls?: boolean }) => !p.walls }),
  wallOpacity: PD.Numeric(
    0.15,
    { min: 0, max: 1, step: 0.01 },
    { label: 'Wall opacity', hideIf: (p: { walls?: boolean }) => !p.walls },
  ),
  edges: PD.Boolean(true, { label: 'Edges' }),
  edgeColor: PD.Color(0x9db8e0 as never, { label: 'Edge color', hideIf: (p: { edges?: boolean }) => !p.edges }),
  edgeWidth: PD.Numeric(
    0,
    { min: 0, max: 5, step: 0.05 },
    { label: 'Edge width (Å)', description: '0: in proportion', hideIf: (p: { edges?: boolean }) => !p.edges },
  ),
  extent: PD.Numeric(
    1,
    { min: 0.25, max: 4, step: 0.05 },
    { label: 'Extent', description: "How far a plane's disk and a cone reach" },
  ),
};

/**
 * A list of representations picked (params §3's checklist: All, None, a search, the summary), by their names: New
 * cuts' types by the registry's names, a cut's representations by theirs (viewer › Selection › Clipping).
 */
export const representationsParams = (options: readonly (readonly [string, string])[]) => ({
  representations: PD.MultiSelect<string>([], options),
});
export type RepresentationsParams = ReturnType<typeof representationsParams>;
/** The representations field's words: every one chosen is "All representations" (params §3: a host says what). */
export const RepresentationsWords = { everyChosen: 'All representations' };
const sameJson = (a: unknown, b: unknown) => JSON.stringify(a) === JSON.stringify(b);
/** The same set of refs, in any order. */
const sameSet = (a: readonly unknown[], b: readonly unknown[]) =>
  a.length === b.length && a.every((x) => b.includes(x));

export const NewCutsParams = {
  keepWhole: PD.Boolean(true, {
    label: 'Keep whole',
    description: 'The selection kept whole by a cut added: it goes around the selected atoms',
  }),
};

/** "· whole copies" while cuts leave out whole instances. */
export const settingsMeta = (s: ClipSettings | undefined) => (s?.variant === 'instance' ? 'whole copies' : '');

/** A cut's form path as the cut field it edits (`cut:<ref>/<field>`), and how the field's value follows the row's. */
interface CutPath {
  readonly field: CutField;
  /** The field's value for the row's (`base`: the field as the press found it, for a part of it). */
  to(value: any, base: any): unknown;
  /** The row's value in the field's. */
  from(value: any): unknown;
}

const whole: Omit<CutPath, 'field'> = { to: (v) => [...v], from: (v) => v };
const same: Omit<CutPath, 'field'> = { to: (v) => v, from: (v) => v };
/** One of a scale's three, the others as the press found them. */
const part = (i: number): Omit<CutPath, 'field'> => ({
  to: (v, base) => Object.assign([...(base as number[])], { [i]: v }),
  from: (v) => (v as number[])[i],
});

/** The Position and size form's paths by shape (`cutFormParams`): each one a cut field, or a part of one. */
function cutPath(shape: CutShape, path: string): CutPath | undefined {
  if (path === 'position') return { field: 'position', ...whole };
  if (path === 'normal' || path === 'up' || path === 'axis') return { field: 'normal', ...whole };
  if (path === 'twist') return { field: 'twist', ...same };
  if (path === 'angle') return { field: 'angle', ...same };
  if (path === 'size') return { field: 'scale', ...whole };
  // a cylinder's scale is [diameter, height, across]
  if (shape === 'cylinder' && path === 'diameter') return { field: 'scale', ...part(0) };
  if (shape === 'cylinder' && path === 'height') return { field: 'scale', ...part(1) };
  if (shape === 'cylinder' && path === 'across') return { field: 'scale', ...part(2) };
  return undefined;
}

/** A cut's editor: its forms, made once per cut and shape and loaded in place (params §4). */
interface CutForms {
  readonly cut: Ref;
  readonly shape: CutShape;
  readonly form: ParamsFormModel<PD.Params>;
  readonly drawing: ParamsFormModel<typeof DrawingFormParams>;
  /** Its one size (none for a plane). */
  readonly size?: ParamsFormModel<PD.Params>;
  /** What it cuts through (the checklist: one transaction from open to close, judged at close). */
  readonly through: ParamsFormModel<RepresentationsParams>;
}

export class ClippingSectionModel {
  readonly #host: ClippingHost;
  /**
   * The cuts, committed ⊕ pending (`models.clipping.cuts`, plugin › Models › Overlay): a value being dragged shows in
   * every reader at once. Rows are keyed by ref (viewer › Selection › Clipping).
   */
  readonly cuts: ReadonlyState<readonly CutInfo[]>;
  /** The cuts' refs, told only when one comes or goes (the rows' list: a row's own edits never remake it). */
  readonly refs: ReadonlyState<readonly Ref[]>;
  readonly settings = new State<ClipSettings | undefined>(undefined);
  /** Every representation a cut can be on (the editor's Representations), and those the selection is drawn as. */
  readonly representations = new State<readonly ClippableInfo[]>([]);
  readonly selectedRepresentations = new State<readonly ClippableInfo[]>([]);
  /** New cuts' Representations: the types new cuts leave out (a type drawn later comes in). */
  readonly excluded = new State<readonly string[]>([]);
  /**
   * Keep the selection whole for new cuts: on by default for a small selection (a ligand, a few residues: up to
   * `config.clipping.keepWholeMaxAtoms`), its pocket open; off for a larger one (a chain kept whole leaves a cut
   * nothing to cut). Set again from the selection when it changes; the switch overrides it until then.
   */
  readonly keepNew = new State(false);
  /** New cuts' Keep whole as a field (a switch on the section's value column). */
  readonly newCutsForm = new ParamsFormModel(NewCutsParams, undefined, {
    onChange: (v) => this.keepNew.set(v.keepWhole),
  });
  /** Cut's shape, chosen once (the strip under its caption): what the actions make; an added cut keeps its shape. */
  readonly shape = new State<CutShape>('plane');
  /** Cut's actions (Through the middle, Around the selection, Draw), each saying what it makes now; greyed with why. */
  readonly kinds: ReadonlyState<readonly CutKindRow[]>;
  /** Draw is armed: the draw tool (`clip-draw`) is on, the canvas's drag the gesture's. */
  readonly drawing: ReadonlyState<boolean>;
  /** The active cut: the clip tool's (its editor open, its handles shown). */
  readonly active: ReadonlyState<Ref | undefined>;
  /** The types the selection is drawn as, and those Add cuts. */
  readonly types: ReadonlyState<readonly string[]>;
  readonly chosen: ReadonlyState<readonly string[]>;
  /** New cuts' Representations (Through): the types the selection is drawn as, by their names; none past one type. */
  readonly through: ReadonlyState<ParamsFormModel<RepresentationsParams> | undefined>;
  /** The active cut's Representations (Cuts through): every one a cut can be on, by its name; judged at close. */
  readonly cutsThrough: ReadonlyState<ParamsFormModel<RepresentationsParams> | undefined>;
  readonly names: ReadonlyState<ReadonlyMap<Ref, string>>;
  /** Settings: each field's edit a transaction (a slider's drag one step). */
  readonly settingsForm: ParamsFormModel<typeof SettingsFormParams>;
  /** The active cut's editor: its forms, made once per cut and shape, loaded in place (params §4). */
  readonly editor: ReadonlyState<CutForms | undefined>;
  /** The editors made, by cut (its forms kept while the cut is: a drag never makes them again). */
  readonly #forms = new Map<Ref, CutForms>();
  readonly #options: ReadonlyState<readonly (readonly [string, string])[]>;
  readonly #rows: (shape: CutShape) => readonly CutKindRow[];
  readonly #cut = new Map<Ref, ReadonlyState<CutInfo>>();

  /** One cut, committed ⊕ pending, told when it changes (its row's; the last value kept once it is gone). Cached. */
  cut(ref: Ref): ReadonlyState<CutInfo> {
    let cut = this.#cut.get(ref);
    if (!cut) {
      let last = this.cuts.value.find((c) => c.ref === ref)!;
      cut = derive(this.cuts, (cs) => (last = cs.find((c) => c.ref === ref) ?? last));
      this.#cut.set(ref, cut);
    }
    return cut;
  }

  /**
   * Whether the section is shown (open, its panel showing, its tab on): the view's to say (`setShown`). The handles
   * show only while it is (viewer › Selection › Clipping, the handles' lifetime).
   */
  readonly shown = new State(false);
  /** The cut whose handles come back when the section is shown again (the clip tool ended by its hiding, not the person). */
  #kept: Ref | undefined;
  /** The clip tool being ended by the section's hiding (its end is not the person's). */
  #hiding = false;

  constructor(host: ClippingHost) {
    this.#host = host;
    const plugin = host.plugin;
    const tool = toolOf(plugin);
    this.cuts = plugin.models.clipping.cuts;
    this.refs = derive(this.cuts, (cs) => cs.map((c) => c.ref), sameJson);
    this.active = derive(tool, (t) => (t?.id === 'clip' ? (t.args.ref as Ref | undefined) : undefined));
    // the types by the registry's names, made again only when they change (an open checklist stays open)
    const typeOptions = derive(
      this.selectedRepresentations,
      (rs) => [...new Map(rs.map((r) => [r.type, r.typeLabel]))],
      sameJson,
    );
    this.types = derive(typeOptions, (o) => o.map(([t]) => t));
    this.chosen = derive([this.types, this.excluded], (ts, ex) => ts.filter((t) => !ex.includes(t)));
    // only New cuts' checklist sets `excluded`: the form never needs to follow it
    this.through = derive(typeOptions, (o) =>
      o.length > 1
        ? new ParamsFormModel(
            representationsParams(o),
            { representations: [...this.chosen.value] },
            { onChange: (v) => this.excluded.set(this.types.value.filter((t) => !v.representations.includes(t))) },
          )
        : undefined,
    );
    this.#options = derive(this.representations, (rs) => rs.map((r) => [r.ref, r.label] as const), sameJson);
    this.names = derive(this.representations, (rs) => new Map(rs.map((r) => [r.ref, r.label])));
    // the editor: the active cut's forms, kept per cut and shape (a shape changed makes them for it)
    this.editor = derive([this.active, this.cuts, this.#options], (ref, cuts) => {
      const cut = cuts.find((c) => c.ref === ref);
      return cut ? this.#formsOf(cut) : undefined;
    });
    this.cutsThrough = derive(this.editor, (e) => e?.through);
    const selection = plugin.models.selection.summary;
    const canAdd = plugin.commands.get('clipping.add') !== undefined;
    const aroundPast =
      (plugin.config as { clipping?: { placement?: { around?: number } } }).clipping?.placement?.around ?? 6;
    const canDraw = canAdd && plugin.models.tool !== undefined && plugin.commands.get('tool.set') !== undefined;
    this.drawing = derive(tool, (t) => t?.id === 'clip-draw');
    // the rows for a shape: the strip's (`kinds`), or the one an `add` asks for
    this.#rows = (shape) => {
      // any part places a cut (a volume's cells too: viewer › Selection › Clipping)
      const selected = !selection.value.empty;
      const types = this.types.value;
      const none = selected && types.length > 0 && this.chosen.value.length === 0 ? 'needs a type to cut' : undefined;
      const missing = !canAdd ? 'is not available here' : none;
      const kept = selected && this.keepNew.value ? ', the selection kept whole' : '';
      const name = CutShapeLabels[shape].toLowerCase();
      return CutKinds.map(([kind, label, icon]): CutKindRow => {
        let disabled = missing;
        let hint: string;
        if (kind === 'middle') hint = MiddleHints[shape][selected ? 0 : 1] + kept;
        else if (kind === 'around') {
          hint = `A ${name} around the selection, ${aroundPast} Å out: what is outside it cut away`;
          disabled ??= !selected
            ? 'needs a selection'
            : shape === 'plane'
              ? 'needs a closed shape: a plane has no inside'
              : undefined;
        } else {
          hint = `Drag on the canvas to place a ${name} · Esc stops`;
          if (!canDraw) disabled ??= 'needs a canvas tool';
          // a cone's outline on the screen would depend on the depth it opens through: placed, never drawn
          if (shape === 'infiniteCone') disabled ??= 'is not for a cone: place it through the middle or around';
        }
        return { kind, label, icon, hint, ...(disabled ? { disabled } : {}) };
      });
    };
    this.kinds = derive([selection, this.types, this.chosen, this.keepNew, this.shape], (_s, _t, _c, _k, shape) =>
      this.#rows(shape),
    );
    this.settingsForm = new ParamsFormModel(SettingsFormParams, undefined, {
      transactions: { begin: (path) => this.#settingsEdit(path as keyof ClipSettings) },
    });
    const max = (plugin.config as { clipping?: { keepWholeMaxAtoms?: number } }).clipping?.keepWholeMaxAtoms ?? 300;
    const small = selection.subscribe((s) => this.keepNew.set(s.count.atoms > 0 && s.count.atoms <= max));
    const keep = this.keepNew.subscribe((k) => {
      if (this.newCutsForm.values.value.keepWhole !== k) this.newCutsForm.load({ keepWhole: k });
    });
    // the editors' forms follow their cuts in place (an undo, a refused None, another view's edit); a row held by a
    // press keeps what is being edited (`load` leaves it); a removed cut's forms go
    const cutsSub = this.cuts.subscribe((cuts) => this.#load(cuts));
    const track = this.active.subscribe((ref) => this.#track(ref));
    this.#off = () => {
      small.unsubscribe();
      keep.unsubscribe();
      cutsSub.unsubscribe();
      track.unsubscribe();
    };
  }

  /** A cut's forms: made once per cut and shape, each row's edit one transaction on `models.clipping`. */
  #formsOf(cut: CutInfo): CutForms {
    const kept = this.#forms.get(cut.ref);
    if (kept && kept.shape === cut.shape) {
      if (sameJson(kept.through.params.representations.options, this.#options.value)) return kept;
    }
    const clipping = this.#host.plugin.models.clipping;
    const ref = cut.ref;
    const shape = cut.shape;
    const now = () => this.cuts.value.find((c) => c.ref === ref);
    const form = new ParamsFormModel(cutFormParams(shape), cutFormValues(cut) as never, {
      transactions: {
        begin: (path) => {
          const p = cutPath(shape, path);
          if (!p) throw new Error(`No cut field at '${path}'`);
          const tx = clipping.edit(ref, p.field);
          const base = tx.base;
          return through(
            tx,
            (v) => p.to(v, base),
            (f) => (f === undefined ? f : p.from(f)),
          );
        },
      },
    });
    const drawing = new ParamsFormModel(DrawingFormParams, cut.drawing as never, {
      transactions: {
        begin: (path) => {
          const tx = clipping.edit(ref, 'drawing') as Transaction<CutDrawing | undefined>;
          const base = tx.base;
          const key = path as keyof CutDrawing;
          return through(
            tx,
            (v: unknown) => ({ ...base, [key]: v }) as CutDrawing,
            (d) => d?.[key],
          );
        },
      },
    });
    const sizeParams = cutSizeParams(cut);
    const size = sizeParams
      ? new ParamsFormModel(sizeParams, { value: cutSizeValue(cut) } as never, {
          transactions: {
            begin: () => {
              // the one size: a cone's angle, else the scale with the others kept in proportion to the press's
              const at = now() ?? cut;
              const field: CutField = shape === 'infiniteCone' ? 'angle' : 'scale';
              const tx = clipping.edit(ref, field);
              return through<unknown, unknown>(
                tx,
                (v) => (cutSizeUpdate(at, v as number) as Record<string, unknown>)[field],
                (f) => (f === undefined ? f : cutSizeValue({ ...at, [field]: f } as CutInfo)),
              );
            },
          },
        })
      : undefined;
    const throughForm = new ParamsFormModel(
      representationsParams(this.#options.value),
      { representations: [...cut.representations] },
      // one transaction from open to close, judged there (an empty set refused with its reason: EC-97)
      { transactions: { begin: () => clipping.edit(ref, 'representations') } },
    );
    const forms: CutForms = { cut: ref, shape, form, drawing, ...(size ? { size } : {}), through: throughForm };
    this.#forms.set(ref, forms);
    return forms;
  }

  /** The editors loaded in place from their cuts (committed ⊕ pending: a drag loads back as itself). */
  #load(cuts: readonly CutInfo[]) {
    for (const ref of this.#cut.keys()) if (!cuts.some((c) => c.ref === ref)) this.#cut.delete(ref);
    for (const [ref, f] of this.#forms) {
      const cut = cuts.find((c) => c.ref === ref);
      if (!cut) {
        this.#forms.delete(ref);
        this.#cut.delete(ref);
        continue;
      }
      if (cut.shape !== f.shape) continue;
      f.form.load(cutFormValues(cut) as never);
      f.size?.load({ value: cutSizeValue(cut) } as never);
      if (cut.drawing) f.drawing.load(cut.drawing as never);
      if (!sameSet(f.through.values.value.representations, cut.representations))
        f.through.load({ representations: [...cut.representations] });
    }
  }

  /** A setting's edit: `clipping.settings { [field] }` with the transaction's gesture (it coalesces: one step). */
  #settingsEdit(field: keyof ClipSettings): Transaction<unknown> {
    const plugin = this.#host.plugin;
    return plugin.commands.transactions.begin<unknown>({
      key: `clipping-settings:${field}`,
      read: derive(this.settings, (s) => s?.[field]),
      label: 'Clipping settings',
      send: async (value, { gesture, signal }) => {
        const r = await this.#host.run('clipping.settings', { [field]: value }, { gesture, signal });
        // the settings as the run left them: what the form loads from
        if (r.ok && r.value) this.settings.set(r.value as ClipSettings);
        return r;
      },
    });
  }

  /**
   * The clip tool on a cut is the section's: on while hidden (a command, Clip this…), the section is opened; ended while
   * shown (Esc, Done, another tool), it is the person's end and nothing comes back on the next show.
   */
  #track(ref: Ref | undefined) {
    if (this.#disposed) return;
    if (ref !== undefined) {
      this.#kept = ref;
      if (!this.shown.value) void this.#reveal();
    } else if (this.shown.value && !this.#hiding) this.#kept = undefined;
  }

  /** The section opened, so the handles shown are its (viewer's `view.show-section`; a host without it shows none). */
  async #reveal() {
    if (!leadsTo(this.#host.plugin, 'core.tab.selection', 'clipping')) return;
    await this.#run('view.show-section', { view: 'core.tab.selection', section: 'clipping' });
  }

  /**
   * The section shown or hidden (its view's activity: folded, another section, another tab, the panel closed). Hidden,
   * the clip tool ends and the cut stays; shown again, the cut active before gets its handles back unless another tool
   * is on or the cut is gone (read again first: one removed or undone while hidden never comes back). The calls run one
   * at a time, each to the latest `shown` (a show arriving while a hide's clear is in flight is not lost).
   */
  setShown(on: boolean): Promise<void> {
    if (this.#disposed || this.shown.value === on) return this.#shownRun;
    this.shown.set(on);
    this.#shownRun = this.#shownRun.then(() => this.#reconcile()).catch(() => {});
    return this.#shownRun;
  }

  #shownRun: Promise<void> = Promise.resolve();

  /** The clip tool made what `shown` says: off while hidden, the kept cut's back while shown. */
  async #reconcile(): Promise<void> {
    if (this.#disposed) return;
    if (!this.shown.value) {
      if (this.active.value === undefined) return;
      this.#hiding = true;
      try {
        await this.#run('tool.clear');
      } finally {
        this.#hiding = false;
      }
      return;
    }
    const ref = this.#kept;
    if (ref === undefined || toolOf(this.#host.plugin).value) return;
    const cuts = await this.#read<readonly CutInfo[]>('clipping.list');
    if (this.#disposed || !this.shown.value || toolOf(this.#host.plugin).value) return;
    if (!cuts?.some((c) => c.ref === ref)) {
      this.#kept = undefined;
      return;
    }
    await this.#run('tool.set', { tool: 'clip', args: { ref } });
  }

  readonly #off: () => void;
  /** Ends it; a read in flight is awaited (it sets nothing after). */
  async dispose() {
    this.#disposed = true;
    this.#off();
    await this.#refresh.idle();
  }

  #run(id: string, args: object = {}, options?: EditRunOptions) {
    return this.#host.run(id, args, options);
  }

  async #read<T>(id: string, args: object = {}): Promise<T | undefined> {
    const { plugin } = this.#host;
    if (!plugin.commands.get(id)) return undefined;
    const r = await (plugin.commands as unknown as { run(id: string, args: object): Promise<StructResult> }).run(
      id,
      args,
    );
    return r.ok ? (r.value as T) : undefined;
  }

  readonly #refresh = latestWins(() => this.#read_());
  #disposed = false;

  /** Reads the cuts, the settings and what can be cut (after each step: an undo too); one at a time, the latest wins. */
  refresh(): Promise<void> {
    return this.#disposed ? Promise.resolve() : this.#refresh.run();
  }

  async #read_(): Promise<void> {
    // the cuts' read model reads again (`models.clipping.cuts` follows)
    if (!(await this.#read<readonly CutInfo[]>('clipping.list'))) return;
    const settings = await this.#read<ClipSettings>('clipping.get-settings');
    if (settings) {
      this.settings.set(settings);
      // a row held by a press keeps what is being edited (`load` leaves it)
      this.settingsForm.load(settings as never);
    }
    this.representations.set((await this.#read<readonly ClippableInfo[]>('clipping.representations')) ?? []);
    const selected = !this.#host.plugin.models.selection.summary.value.empty;
    this.selectedRepresentations.set(
      selected
        ? ((await this.#read<readonly ClippableInfo[]>('clipping.representations', { target: 'selection' })) ?? [])
        : [],
    );
  }

  /** What `clipping.add` takes for a new cut of `shape` placed by `kind`: through the selection when there is one. */
  #addArgs(kind: CutKind, shape: CutShape): Record<string, unknown> {
    const selected = !this.#host.plugin.models.selection.summary.value.empty;
    const all = this.chosen.value.length === this.types.value.length;
    // a box through the middle is the slab (it keeps its inside); around keeps the inside of any closed shape
    const place =
      kind === 'around' ? { place: 'around' } : kind === 'middle' && shape === 'cube' ? { place: 'slab' } : {};
    const params = shape === 'plane' && kind !== 'draw' ? {} : { params: { shape } };
    return selected
      ? {
          target: 'selection',
          ...(all ? {} : { types: this.chosen.value }),
          // around keeps its inside already: never kept whole on top
          ...(this.keepNew.value && kind !== 'around' ? { keepWhole: true } : {}),
          ...place,
          ...params,
        }
      : { everything: true, ...place, ...params };
  }

  /**
   * A cut of Cut's shape added through the middle (the selection's, else everything's) or around the selection: through
   * what the selection is drawn as (narrowed by New cuts, the selection kept whole by its choice), else through
   * everything drawn; it becomes active. Draw arms the draw tool instead (`draw`).
   */
  async add(kind: CutKind = 'middle', shape: CutShape = this.shape.value): Promise<StructResult | undefined> {
    const row = this.#rows(shape).find((k) => k.kind === kind);
    if (!row || row.disabled) return undefined;
    if (kind === 'draw') return this.arm(!this.drawing.value);
    const r = await this.#run('clipping.add', this.#addArgs(kind, shape));
    const ref = r.ok ? (r.value as { ref?: Ref } | undefined)?.ref : undefined;
    if (ref) await this.open(ref, true);
    await this.refresh();
    return r;
  }

  /**
   * Draw armed (the draw tool on with what the cut is added with) or disarmed (a second press; Esc). The canvas's
   * gesture runs `clipping.add` with its `drawn` on release (`clipDrawTool`), one step, then the cut's handles.
   */
  async arm(on: boolean): Promise<StructResult | undefined> {
    if (!on) return this.drawing.value ? this.#run('tool.clear') : undefined;
    const shape = this.shape.value;
    return this.#run('tool.set', { tool: 'clip-draw', args: { shape, add: this.#addArgs('draw', shape) } });
  }

  /** A cut's editor opened (it becomes the active cut: the clip tool on it, its handles shown) or closed. */
  async open(ref: Ref, on: boolean) {
    if (on) await this.#run('tool.set', { tool: 'clip', args: { ref } });
    else if (this.active.value === ref) await this.#run('tool.clear');
  }

  remove = async (ref: Ref) => {
    // the active cut's tool ends with it
    if (this.active.value === ref) await this.#run('tool.clear');
    await this.#run('clipping.remove', { ref });
    await this.refresh();
  };
  /** A cut's switch (ui commands §4.8): shown at once, back when refused; the list read again before it settles. */
  #switch(
    ref: Ref,
    key: 'drawn' | 'invert',
    label: string,
    send: (on: boolean, o: EditRunOptions) => Promise<StructResult>,
  ): OwnAction {
    const { commands, models } = this.#host.plugin;
    return commands.transactions.action(
      { label },
      {
        // the cuts' own keys: every reader of the cuts has it at once (plugin `ClippingModel.cuts`)
        key: `cut:${ref}/${key}`,
        read: derive(models.clipping.read.value, (cuts) => !!cuts.find((c) => c.ref === ref)?.[key]),
        send: async (on, o) => {
          const r = await send(on, o);
          await this.refresh();
          return r;
        },
      },
    );
  }
  drawn(ref: Ref): OwnAction {
    return this.#switch(ref, 'drawn', 'Drawn in the scene', (on, o) => this.#run('clipping.show-cut', { ref, on }, o));
  }
  flipped(ref: Ref): OwnAction {
    return this.#switch(ref, 'invert', 'What it cuts away', (invert, o) =>
      this.#run('clipping.update', { ref, params: { invert } }, o),
    );
  }
  /** Kept whole: the selection kept whole against the cut, or every atom it keeps cut again. */
  keep = async (ref: Ref) => {
    await this.#run('clipping.keep-whole', { ref, on: true, target: 'selection' });
    await this.refresh();
  };
  release = async (ref: Ref) => {
    await this.#run('clipping.release', { ref });
    await this.refresh();
  };
}
