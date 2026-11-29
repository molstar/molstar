/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Selection panel's Clipping section, headless (viewer › Selection › Clipping): the core tasks as kinds (Front away,
// Slab, Around it: each a press), what new cuts go through, one active cut (its editor open, its handles shown while the
// section is: the clip tool on it), each row's shape, what it cuts, drawn in the scene and remove; the editor (the shape,
// the flip, its one size, its Representations, Kept whole, Position and size, In the scene) and the Settings. Every
// action is a `clipping.*` command; the cuts, settings and representations are read from the plugin after each step
// (their `list`, `settings` and `representations` reads).

import { Vec3 } from '@molstar/core/math/linear-algebra';
import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import type { Ref, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { IconName } from '@molstar/ui/components/icon/icon';
import type { ClippableInfo, ClipSettings, CutDrawing, CutInfo, CutShape } from '@molstar/struct-plugin/default';

export interface ClippingHost {
  readonly plugin: StructPlugin;
  run(id: string, args?: object, options?: { gesture?: string }): Promise<StructResult>;
}

let gestures = 0;

/**
 * A read run one at a time, the latest wins: a call while one runs joins it and makes it read once more after, so
 * reads never interleave (two lists set out of order) and a caller awaits the state its own call asked for.
 */
export function latestWins(read: () => Promise<void>): { run(): Promise<void>; idle(): Promise<void> } {
  let running: Promise<void> | undefined;
  let again = false;
  return {
    run() {
      if (running) {
        again = true;
        return running;
      }
      const loop = async () => {
        do {
          again = false;
          await read();
        } while (again);
      };
      running = loop().finally(() => {
        running = undefined;
      });
      return running;
    },
    idle: () => running ?? Promise.resolve(),
  };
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

// --- the kinds: the core tasks, a press each ----------------------------------------------------------------------

/** What a press adds: a plane cutting the front away, a slab (a box keeping its inside), a sphere keeping what is around. */
export type CutKind = 'front' | 'slab' | 'around';

/** A kind's row: its word, icon, what it does now (with or without a selection), why it cannot. */
export interface CutKindRow {
  readonly kind: CutKind;
  readonly label: string;
  readonly icon: IconName;
  readonly hint: string;
  /** Why it cannot be added now; none: a press adds it. */
  readonly disabled?: string;
}

/** The kinds: their words and icons, what each does through the selection and with nothing selected. */
const CutKinds: readonly (readonly [CutKind, string, IconName, string, string | undefined])[] = [
  [
    'front',
    'Front away',
    'square',
    'A plane through the selection facing you',
    'A plane through the middle facing you',
  ],
  ['slab', 'Slab', 'layers', 'A slice through the selection facing you', 'A 12 Å slice through the middle facing you'],
  ['around', 'Around it', 'focus', 'Only what is within 6 Å of the selection', undefined],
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

/** The changed fields of the form as `clipping.update`'s params (only those: the others as shown are rounded). */
export function cutUpdate(
  shape: CutShape,
  v: Record<string, any>,
  fields: ReadonlySet<string>,
): Record<string, unknown> {
  const out: Record<string, unknown> = {};
  if (fields.has('position')) out.position = [...v.position];
  const direction = shape === 'plane' ? 'normal' : shape === 'sphere' || shape === 'cube' ? 'up' : 'axis';
  if (fields.has(direction)) out.normal = [...v[direction]];
  if (fields.has('twist')) out.twist = v.twist;
  if ((shape === 'sphere' || shape === 'cube') && fields.has('size')) out.scale = [...v.size];
  if (shape === 'cylinder' && (fields.has('diameter') || fields.has('across') || fields.has('height')))
    out.scale = [v.diameter, v.height, v.across];
  if (shape === 'infiniteCone' && fields.has('angle')) out.angle = v.angle;
  return out;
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

/** A form whose edits run one command each, one in flight (fields changed meanwhile go in the next, the latest win). */
function editForm<P extends PD.Params>(
  params: P,
  send: (values: PD.Values<P>, fields: ReadonlySet<string>) => Promise<unknown>,
  reload: () => PD.Values<P> | undefined,
) {
  let running = false;
  let latest: PD.Values<P> | undefined;
  const fields = new Set<string>();
  const flush = async () => {
    running = true;
    while (latest) {
      const values = latest;
      const changed = new Set(fields);
      latest = undefined;
      fields.clear();
      await send(values, changed);
    }
    running = false;
    // as it is now: an edit refused leaves nothing to follow
    const now = reload();
    if (now) form.load(now);
  };
  const form: ParamsFormModel<P> = new ParamsFormModel(params, reload(), {
    onChange: (values, name) => {
      latest = values;
      fields.add(name);
      if (!running) void flush();
    },
  });
  return { form, busy: () => running };
}

export class ClippingSectionModel {
  readonly #host: ClippingHost;
  readonly cuts = new State<readonly CutInfo[]>([]);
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
  /** The kinds (the core tasks), each saying what it does now; greyed with why. */
  readonly kinds: ReadonlyState<readonly CutKindRow[]>;
  /** The active cut: the clip tool's (its editor open, its handles shown). */
  readonly active: ReadonlyState<Ref | undefined>;
  /** The types the selection is drawn as, and those Add cuts. */
  readonly types: ReadonlyState<readonly string[]>;
  readonly chosen: ReadonlyState<readonly string[]>;
  /** New cuts' Representations (Through): the types the selection is drawn as, by their names; none past one type. */
  readonly through: ReadonlyState<ParamsFormModel<RepresentationsParams> | undefined>;
  /** The active cut's Representations (Cuts through): every one a cut can be on, by its name; a change is applied. */
  readonly cutsThrough: ReadonlyState<ParamsFormModel<RepresentationsParams> | undefined>;
  readonly names: ReadonlyState<ReadonlyMap<Ref, string>>;
  readonly settingsForm: ParamsFormModel<typeof SettingsFormParams>;
  /** The active cut's Position and size and In the scene forms (made again for another cut or shape). */
  readonly editor: ReadonlyState<
    | {
        readonly cut: Ref;
        readonly shape: CutShape;
        readonly form: ParamsFormModel<PD.Params>;
        readonly drawing: ParamsFormModel<typeof DrawingFormParams>;
        /** Its one size (none for a plane). */
        readonly size?: ParamsFormModel<PD.Params>;
      }
    | undefined
  >;
  readonly #editor = new State<
    | {
        cut: Ref;
        shape: CutShape;
        form: ParamsFormModel<PD.Params>;
        drawing: ParamsFormModel<typeof DrawingFormParams>;
        size?: ParamsFormModel<PD.Params>;
        busy: () => boolean;
      }
    | undefined
  >(undefined);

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
    const tool = host.plugin.models.tool;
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
    const options = derive(this.representations, (rs) => rs.map((r) => [r.ref, r.label] as const), sameJson);
    this.cutsThrough = derive([this.active, options], (ref, o) =>
      ref === undefined
        ? undefined
        : new ParamsFormModel(
            representationsParams(o),
            { representations: [...(this.cuts.value.find((c) => c.ref === ref)?.representations ?? [])] },
            { onChange: (v) => this.#cutThrough(ref, v.representations) },
          ),
    );
    this.names = derive(this.representations, (rs) => new Map(rs.map((r) => [r.ref, r.label])));
    const selection = host.plugin.models.selection.summary;
    const canAdd = host.plugin.commands.get('clipping.add') !== undefined;
    this.kinds = derive([selection, this.types, this.chosen, this.keepNew], (s, types, chosen, keep) => {
      // any part places a cut (a volume's cells too: viewer › Selection › Clipping)
      const selected = !s.empty;
      const none = selected && types.length > 0 && chosen.length === 0 ? 'needs a type to cut' : undefined;
      return CutKinds.map(([kind, label, icon, through, middle]): CutKindRow => {
        const disabled = !canAdd
          ? 'is not part of this viewer'
          : (none ?? (selected || middle !== undefined ? undefined : 'needs a selection'));
        const hint = selected ? through : (middle ?? through);
        const kept = selected && keep && kind !== 'around' ? ', the selection kept whole' : '';
        return { kind, label, icon, hint: hint + kept, ...(disabled ? { disabled } : {}) };
      });
    });
    const settings = editForm(
      SettingsFormParams,
      async (v, fields) => {
        const r = await this.#edit(
          'clipping.settings',
          Object.fromEntries([...fields].map((f) => [f, v[f as keyof typeof v]])),
        );
        // the settings as the run left them: what the form reloads from
        if (r.ok && r.value) this.settings.set(r.value as ClipSettings);
      },
      () => this.settings.value as PD.Values<typeof SettingsFormParams> | undefined,
    );
    this.settingsForm = settings.form;
    this.#settingsBusy = settings.busy;
    this.editor = this.#editor;
    const max =
      (host.plugin.config as { clipping?: { keepWholeMaxAtoms?: number } }).clipping?.keepWholeMaxAtoms ?? 300;
    const small = selection.subscribe((s) => this.keepNew.set(s.count.atoms > 0 && s.count.atoms <= max));
    const keep = this.keepNew.subscribe((k) => {
      if (this.newCutsForm.values.value.keepWhole !== k) this.newCutsForm.load({ keepWhole: k });
    });
    // the cut's checklist follows what it cuts (an undo, a refused None)
    const cuts = this.cuts.subscribe(() => this.#reloadThrough());
    const follow = this.active.subscribe(() => this.#follow());
    const track = this.active.subscribe((ref) => this.#track(ref));
    this.#off = () => {
      small.unsubscribe();
      keep.unsubscribe();
      cuts.unsubscribe();
      follow.unsubscribe();
      track.unsubscribe();
    };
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
    if (!this.#host.plugin.commands.get('view.show-section')) return;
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
    if (ref === undefined || this.#host.plugin.models.tool.value) return;
    const cuts = await this.#read<readonly CutInfo[]>('clipping.list');
    if (this.#disposed || !this.shown.value || this.#host.plugin.models.tool.value) return;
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

  readonly #settingsBusy: () => boolean;
  /** A press in progress (a slider's drag): the forms' runs are one gesture, one step; the forms hold. */
  #gesture: string | undefined;

  /** A press began on a form (a slider's drag): its edits are one gesture until `endGesture`. */
  beginGesture() {
    this.#gesture = `clipping-${++gestures}`;
  }
  endGesture() {
    this.#gesture = undefined;
  }

  /** A form's edit: within a press, one gesture (one step). */
  #edit(id: string, args: object) {
    return this.#host.run(id, args, this.#gesture ? { gesture: this.#gesture } : undefined);
  }

  #run(id: string, args: object = {}) {
    return this.#host.run(id, args);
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
    const cuts = await this.#read<readonly CutInfo[]>('clipping.list');
    if (!cuts) return;
    this.cuts.set(cuts);
    const settings = await this.#read<ClipSettings>('clipping.get-settings');
    if (settings) {
      this.settings.set(settings);
      // mid-edit (an update in flight, a press held) the form keeps what is being edited
      if (!this.#settingsBusy() && !this.#gesture) this.settingsForm.load(settings as never);
    }
    this.representations.set((await this.#read<readonly ClippableInfo[]>('clipping.representations')) ?? []);
    const selected = !this.#host.plugin.models.selection.summary.value.empty;
    this.selectedRepresentations.set(
      selected
        ? ((await this.#read<readonly ClippableInfo[]>('clipping.representations', { target: 'selection' })) ?? [])
        : [],
    );
    this.#follow();
  }

  /** The editor follows the active cut: made for it (its shape), reloaded when the cut changed elsewhere. */
  #follow() {
    const ref = this.active.value;
    const cut = this.cuts.value.find((c) => c.ref === ref);
    const now = this.#editor.value;
    if (!cut) {
      if (now) this.#editor.set(undefined);
      return;
    }
    if (now && now.cut === cut.ref && now.shape === cut.shape) {
      if (!now.busy() && !this.#gesture) {
        now.form.load(cutFormValues(cut) as never);
        now.size?.load({ value: cutSizeValue(cut) } as never);
        if (cut.drawing) now.drawing.load(cut.drawing as never);
      }
      return;
    }
    const shape = cut.shape;
    const current = () => this.cuts.value.find((c) => c.ref === cut.ref);
    const { form, busy } = editForm(
      cutFormParams(shape),
      async (v, fields) => {
        await this.#edit('clipping.update', { ref: cut.ref, params: cutUpdate(shape, v, fields) });
        // the cut as the run left it: what the form reloads from
        await this.refresh();
      },
      () => {
        const c = current();
        return c ? (cutFormValues(c) as never) : undefined;
      },
    );
    const drawing = editForm(
      DrawingFormParams,
      async (v, fields) => {
        await this.#edit('clipping.show-cut', {
          ref: cut.ref,
          on: true,
          options: Object.fromEntries([...fields].map((f) => [f, v[f as keyof typeof v]])) as CutDrawing,
        });
        await this.refresh();
      },
      () => current()?.drawing as never,
    ).form;
    const sizeParams = cutSizeParams(cut);
    const size = sizeParams
      ? editForm(
          sizeParams,
          async (v) => {
            const c = current();
            if (!c) return;
            await this.#edit('clipping.update', { ref: cut.ref, params: cutSizeUpdate(c, v.value as number) });
            await this.refresh();
          },
          () => {
            const c = current();
            return c ? ({ value: cutSizeValue(c) } as never) : undefined;
          },
        )
      : undefined;
    const busyAny = () => busy() || (size?.busy() ?? false);
    this.#editor.set({ cut: cut.ref, shape, form, drawing, ...(size ? { size: size.form } : {}), busy: busyAny });
  }

  /**
   * A kind added (a plane cutting the front away by default): through what the selection is drawn as (narrowed by
   * Through, the selection kept whole by New cuts' choice), else through everything drawn; it becomes active.
   */
  async add(kind: CutKind = 'front'): Promise<StructResult | undefined> {
    const row = this.kinds.value.find((k) => k.kind === kind);
    if (!row || row.disabled) return undefined;
    const selected = !this.#host.plugin.models.selection.summary.value.empty;
    const all = this.chosen.value.length === this.types.value.length;
    const place = kind === 'front' ? {} : { place: kind };
    const r = await this.#run(
      'clipping.add',
      selected
        ? {
            target: 'selection',
            ...(all ? {} : { types: this.chosen.value }),
            // around keeps its inside already: never kept whole on top
            ...(this.keepNew.value && kind !== 'around' ? { keepWhole: true } : {}),
            ...place,
          }
        : { everything: true, ...place },
    );
    const ref = r.ok ? (r.value as { ref?: Ref } | undefined)?.ref : undefined;
    if (ref) await this.open(ref, true);
    await this.refresh();
    return r;
  }

  /** Cuts through picked: the representations added put on, those left out off (never the last: refused, EC-97). */
  /** The last pick of a cut's Representations, and what the changes so far applied (none between sequences). */
  #want: { readonly ref: Ref; readonly picked: readonly Ref[] } | undefined;
  #applied: { readonly ref: Ref; readonly reps: readonly Ref[] } | undefined;
  /** Picks being applied: the field is not reloaded from a read meanwhile (it holds what is being picked). */
  #picking = 0;
  /**
   * The picks applied one at a time, each against what the one before applied (never a read that may be stale), the
   * latest pick winning: a quick double toggle ends as picked, each change its own step.
   */
  readonly #through = latestWins(async () => {
    const want = this.#want;
    if (!want) return;
    const { ref, picked } = want;
    let reps =
      this.#applied?.ref === ref
        ? this.#applied.reps
        : (this.cuts.value.find((c) => c.ref === ref)?.representations ?? []);
    const on = picked.filter((r) => !reps.includes(r));
    const off = reps.filter((r) => !picked.includes(r));
    if (on.length && (await this.#run('clipping.apply', { ref, representations: on, on: true })).ok)
      reps = [...reps, ...on];
    if (off.length && (await this.#run('clipping.apply', { ref, representations: off, on: false })).ok)
      reps = reps.filter((r) => !off.includes(r));
    this.#applied = { ref, reps };
  });

  /** Cuts through picked: the representations added put on, those left out off (never the last: refused, EC-97). */
  #cutThrough(ref: Ref, picked: readonly Ref[]) {
    this.#want = { ref, picked };
    this.#picking++;
    void this.#through
      .run()
      .then(() => this.refresh())
      .finally(() => {
        if (--this.#picking) return;
        this.#applied = undefined;
        this.#reloadThrough();
      });
  }

  /** The cut's field follows what it cuts (an undo, a refused None), unless picks are being applied. */
  #reloadThrough() {
    const form = this.cutsThrough.value;
    const now = this.cuts.value.find((c) => c.ref === this.active.value)?.representations;
    if (this.#picking || !form || !now || sameSet(form.values.value.representations, now)) return;
    form.load({ representations: [...now] });
  }

  /** A cut's editor opened (it becomes the active cut: the clip tool on it, its handles shown) or closed. */
  async open(ref: Ref, on: boolean) {
    if (on) await this.#run('tool.set', { tool: 'clip', args: { ref } });
    else if (this.active.value === ref) await this.#run('tool.clear');
    this.#follow();
  }

  remove = async (ref: Ref) => {
    // the active cut's tool ends with it
    if (this.active.value === ref) await this.#run('tool.clear');
    await this.#run('clipping.remove', { ref });
    await this.refresh();
  };
  draw = async (cut: CutInfo) => {
    await this.#run('clipping.show-cut', { ref: cut.ref, on: !cut.drawn });
    await this.refresh();
  };
  shape = async (ref: Ref, shape: CutShape) => {
    await this.#run('clipping.update', { ref, params: { shape } });
    await this.refresh();
  };
  flip = async (cut: CutInfo) => {
    await this.#run('clipping.update', { ref: cut.ref, params: { invert: !cut.invert } });
    await this.refresh();
  };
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
