/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The volume inspectors as data (viewer › Volume › Inspector), headless, in the chunk loaded on the first open: a
// representation's slice plane, level and transfer function over the Scene inspector's `NodeInspector` (its quick
// section and full form are Scene's), a map's and a channel's facts, and the structure's Density streaming form. Every
// edit is a transaction (ui commands §4.8): a level's marker and a slice's plane on the node's param (live, one step at
// the release), a curve on its own key (sent once, at the release), a channel's on `models.density`.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { IsoLevel } from '../../parts/iso-level/iso-level.js';
import { type FieldGesture, heldEdit } from '@molstar/ui/components/field/field-binding';
import { type Histogram, type ValueStats } from '@molstar/ui/components/histogram/histogram';
import { fromSigma, sigmaOf, type LevelUnit, levelText } from '../../parts/iso-level/units.js';
import type { TransferPoint, TransferPreset } from '@molstar/ui/components/transfer-function/transfer-function';
import type { Transaction } from '@molstar/ui/commands/transactions';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { restingEdit, through, topName } from '../edit-through.js';
import type { Ref, StructResult } from '@molstar/struct-plugin';
import type { DensityField, StreamingChannel, StreamingState, VolumeInfo } from '@molstar/struct-plugin/default';
import type { NodeInspector } from '../scene/scene-inspector.js';
import type { DensityRows } from './density-rows.js';
import type { VolumeRows } from './volume-rows.js';
import { hexOf, VolumeTypeWords } from './volume-words.js';
import { clamp } from '@molstar/core/math/interpolate';
import { Vec3 } from '@molstar/core/math/linear-algebra';

type Values = Record<string, unknown>;
type Run = (id: string, args?: object, options?: { gesture?: string }) => Promise<StructResult>;
type Iso = { kind: 'relative'; relativeValue: number } | { kind: 'absolute'; absoluteValue: number };
export type Axis = 'x' | 'y' | 'z';
const Axes: readonly Axis[] = ['x', 'y', 'z'];

/** A typed level in a unit to the map's own units; undefined for text that is no number. */
export function parseLevel(raw: string, unit: LevelUnit, stats: ValueStats): number | undefined {
  const n = Number.parseFloat(raw.replace('−', '-').replace(',', '.'));
  if (!Number.isFinite(n)) return undefined;
  return clamp(unit === 'sigma' ? fromSigma(n, stats) : n, stats.min, stats.max);
}

/**
 * A level as the engine's iso value in the unit shown: σ kept relative, map units absolute (v5's two kinds); `typed`,
 * the number as written in that unit, kept as is (a typed value reads back as typed).
 */
export function isoIn(unit: LevelUnit, value: number, stats: ValueStats, typed?: number): Iso {
  if (unit === 'sigma') return { kind: 'relative', relativeValue: typed ?? Number(sigmaOf(value, stats).toFixed(3)) };
  return { kind: 'absolute', absoluteValue: typed ?? Number(value.toPrecision(6)) };
}

/**
 * A level as the field writes it: σ to three decimals, map units to six significant digits, trailing zeros dropped, so
 * what was typed reads back as typed (`levelText` rounds for display: two decimals, three digits).
 */
export function levelField(unit: LevelUnit, value: number, stats: ValueStats): string {
  const n = unit === 'sigma' ? Number(sigmaOf(value, stats).toFixed(3)) : Number(value.toPrecision(6));
  return String(n).replace('-', '−');
}

/** An iso value in the map's own units. */
export function absoluteOf(iso: Iso | undefined, stats: ValueStats): number | undefined {
  if (!iso) return undefined;
  return iso.kind === 'relative' ? fromSigma(iso.relativeValue, stats) : iso.absoluteValue;
}

/** A color list's color at `t` (0 to 1): entries evenly spread, or at their own offsets. */
export function listColorAt(colors: readonly (number | readonly [number, number])[], t: number): number {
  if (!colors.length) return 0xcccccc;
  const stops = colors.map((c, i): [number, number] =>
    Array.isArray(c) ? [c[0], c[1]] : [c as number, colors.length === 1 ? 0 : i / (colors.length - 1)],
  );
  if (t <= stops[0][1]) return stops[0][0];
  for (let i = 1; i < stops.length; i++) {
    const [c1, o1] = stops[i];
    if (t > o1) continue;
    const [c0, o0] = stops[i - 1];
    const f = o1 === o0 ? 1 : (t - o0) / (o1 - o0);
    const mix = (s: number) => Math.round(((c0 >> s) & 255) * (1 - f) + ((c1 >> s) & 255) * f) << s;
    return mix(16) | mix(8) | mix(0);
  }
  return stops[stops.length - 1][0];
}

/** A map's facts on one line: grid, voxel size, σ. */
export function volumeFacts(v: VolumeInfo): string {
  return `${v.grid.join(' × ')} · ${Number(v.voxelSize.toPrecision(3))} Å · σ ${Number(v.stats.sigma.toPrecision(3))}`;
}

/** A volume representation's own controls (viewer › Volume › Inspector): its slice plane, level, transfer function. */
export class VolumeReprModel {
  readonly ref: Ref;
  readonly info: ReadonlyState<VolumeInfo | undefined>;
  readonly unit: State<LevelUnit>;
  readonly #params: ReadonlyState<Values | undefined>;
  /** A marker's drag: one transaction on the node's level from its first move to its release (one step). */
  #level: Transaction<unknown> | undefined;
  /** A curve's edit: one transaction from its first change to its release, sent once then (it makes the volume again). */
  #curve: Transaction<readonly TransferPoint[] | undefined> | undefined;
  readonly #curveKey: string;

  constructor(
    readonly i: NodeInspector,
    rows: VolumeRows,
    private readonly run: Run,
  ) {
    this.ref = i.node.value.id;
    this.info = rows.info(this.ref);
    this.unit = rows.unit;
    this.#curveKey = `volume-curve:${this.ref}`;
    // the node's params, committed ⊕ pending: an open transaction's value at a path of them laid over (its level)
    this.#params = derive([i.values, i.type, i.revision], (v, type) => {
      const own = (v?.type as { params?: Values } | undefined)?.params;
      const iso = type ? i.pending(`type:${type}/isoValue`) : undefined;
      const dimension = type ? i.pending(`type:${type}/dimension`) : undefined;
      if (iso === undefined && dimension === undefined) return own;
      return {
        ...own,
        ...(iso !== undefined ? { isoValue: iso } : {}),
        ...(dimension !== undefined ? { dimension } : {}),
      };
    });
  }

  /** A form path of the node's type params (`type:<type>/<name>`). */
  #path(name: string): string {
    return `type:${this.i.type.value}/${name}`;
  }

  // --- a slice's plane (grid mode: frame and plane slices are placed by their form) ---

  /** The slice's axis, position and the grid's planes along it; none for another type or mode. */
  get slice(): ReadonlyState<{ axis: Axis; index: number; count: number } | undefined> {
    return derive([this.i.type, this.#params, this.info], (type, p, v) => {
      if (type !== 'slice' || !p || !v || (p.mode ?? 'grid') !== 'grid') return undefined;
      const d = p.dimension as { name: string; params: number } | undefined;
      const axis = (Axes as readonly string[]).includes(d?.name ?? '') ? (d!.name as Axis) : 'x';
      const count = v.grid[Axes.indexOf(axis)];
      return { axis, index: d?.name === axis ? d.params : 0, count };
    });
  }

  /** Another axis: the same place along it, as a fraction of the grid (the middle stays the middle). */
  setAxis(axis: Axis) {
    const s = this.slice.value;
    const v = this.info.value;
    if (!s || !v || axis === s.axis) return;
    const count = v.grid[Axes.indexOf(axis)];
    const index = Math.round((s.index / Math.max(1, s.count - 1)) * (count - 1));
    this.i.set(this.#path('dimension'), { name: axis, params: index });
  }

  setPosition(index: number) {
    const s = this.slice.value;
    if (!s) return;
    const at = clamp(Math.round(index), 0, s.count - 1);
    if (at !== s.index) this.i.set(this.#path('dimension'), { name: s.axis, params: at });
  }

  /**
   * The plane's Position as a transaction (its slider's press to release, one step): the place along the axis shown,
   * as the node's `dimension`.
   */
  positionEdit(): Transaction<unknown> {
    const s = this.slice.value!;
    return through<unknown, unknown>(
      this.i.begin(this.#path('dimension')),
      (index) => ({ name: s.axis, params: clamp(Math.round(index as number), 0, s.count - 1) }),
      (d) => (d as { params?: number } | undefined)?.params,
    );
  }

  // --- the level ---

  /** The level in the map's units (committed ⊕ pending: a drag's at once); none for a type without one. */
  get level(): ReadonlyState<number | undefined> {
    return derive([this.#params, this.info], (p, v) =>
      v ? absoluteOf(p?.isoValue as Iso | undefined, v.stats) : undefined,
    );
  }

  /** The histogram's markers: this level, the volume's other levels quiet (faded). */
  get levels(): ReadonlyState<readonly IsoLevel[]> {
    return derive(
      [this.level, this.info, this.i.type, this.i.uniform, this.i.theme],
      (value, v, type, color, theme) => {
        if (value === undefined || !v) return [];
        const own: IsoLevel = {
          id: this.ref,
          label: VolumeTypeWords[type ?? ''] ?? type ?? '',
          value,
          ...(theme === 'uniform' ? { color } : {}),
        };
        const others = v.levels
          .filter((l) => l.ref !== this.ref && l.level)
          .map(
            (l): IsoLevel => ({
              id: l.ref,
              label: VolumeTypeWords[l.type] ?? l.type,
              value: l.level!.value,
              ...(l.color !== undefined ? { color: l.color } : {}),
              hidden: true,
            }),
          );
        return [own, ...others];
      },
    );
  }

  /**
   * A marker moved (pointer rate): its level transaction (begun at the first move) takes it, shown in every reader in
   * the flush, sent as the latest with one in flight (ui commands §4.8).
   */
  moveLevel(id: string, value: number) {
    const v = this.info.value;
    if (id !== this.ref || !v) return;
    this.#level ??= this.i.begin(this.#path('isoValue'));
    // a press whose transaction ended before its release (a send refused, Undo) ignores its later frames (params §4)
    if (this.#level.phase !== 'open') return;
    this.#level.update(isoIn(this.unit.value, value, v.stats));
  }

  /** The release: the level's transaction committed (one step; refused, it rolls back with its reason). */
  commitLevel(): Promise<unknown> {
    const tx = this.#level;
    this.#level = undefined;
    return tx ? tx.commit() : Promise.resolve();
  }

  /** A drag that ended without a release (a pointercancel): what it sent put back, no step. */
  cancelLevel(): Promise<unknown> {
    const tx = this.#level;
    this.#level = undefined;
    return tx ? tx.cancel() : Promise.resolve();
  }

  /** The level's field in the unit shown: its text, and the value in the other unit. */
  get levelText(): ReadonlyState<string> {
    return derive([this.level, this.info, this.unit], (value, v, unit) =>
      value === undefined || !v ? '' : levelField(unit, value, v.stats),
    );
  }

  get otherUnit(): ReadonlyState<string> {
    return derive([this.level, this.info, this.unit], (value, v, unit) =>
      value === undefined || !v ? '' : levelText(unit === 'sigma' ? 'absolute' : 'sigma', value, v.stats),
    );
  }

  /** A typed level (Enter or leaving the field): one step; text that is no number changes nothing. */
  setLevelText(raw: string): boolean {
    const v = this.info.value;
    if (!v || raw.trim() === this.levelText.value) return false;
    const value = parseLevel(raw, this.unit.value, v.stats);
    if (value === undefined) return false;
    // within the map's range, the number kept as typed
    const typed = Number.parseFloat(raw.replace('−', '-').replace(',', '.'));
    const exact = (this.unit.value === 'sigma' ? fromSigma(typed, v.stats) : typed) === value ? typed : undefined;
    this.i.set(this.#path('isoValue'), isoIn(this.unit.value, value, v.stats, exact));
    return true;
  }

  /** The level's tile: its uniform color, else its theme's tiles. */
  get tile(): ReadonlyState<readonly string[]> {
    return derive([this.i.theme, this.i.uniform, this.i.swatches], (theme, color, swatches) =>
      theme === 'uniform' ? [hexOf(color)] : (swatches.find((s) => s.value === theme)?.colors ?? [hexOf(color)]),
    );
  }

  setColor(color: number) {
    this.i.setUniform(color);
  }

  // --- a direct volume's transfer function ---

  get isCurve(): ReadonlyState<boolean> {
    return derive(this.i.type, (t) => t === 'direct-volume');
  }

  /** The curve's points in the map's units: its control points, colored by its Volume Value theme. */
  get points(): ReadonlyState<readonly TransferPoint[]> {
    const edited = this.i.transactionValue(this.#curveKey);
    return derive([this.#params, this.i.values, this.info, edited], (p, values, v, e) => {
      if (e) return e as readonly TransferPoint[];
      if (!p || !v) return [];
      const cps = (p.controlPoints ?? []) as readonly (readonly number[])[];
      const theme = values?.colorTheme as { name: string; params?: Values } | undefined;
      const list =
        theme?.name === 'volume-value'
          ? ((theme.params?.colorList as { colors?: (number | [number, number])[] } | undefined)?.colors ?? [])
          : [];
      const span = v.stats.max - v.stats.min || 1;
      return cps.map((c) => ({
        x: v.stats.min + c[0] * span,
        alpha: c[1],
        color: list.length ? listColorAt(list, c[0]) : 0xcccccc,
      }));
    });
  }

  /** The curves to start from: the engine's presets for this map (ramp, contours, projections). */
  get presets(): readonly TransferPreset[] {
    const v = this.info.value;
    const def = this.i.inspection.definition?.type as PD.Mapped<PD.NamedParams> | undefined;
    const choice = def?.type === 'mapped' ? def.map('direct-volume') : undefined;
    const cps = choice?.type === 'group' ? (choice.params.controlPoints as { getPresets?(): unknown }) : undefined;
    const presets = (cps?.getPresets?.() ?? []) as [readonly (readonly number[])[], string][];
    if (!v) return [];
    const span = v.stats.max - v.stats.min || 1;
    return presets.map(([points, label]) => ({
      label,
      points: points.map((c) => ({ x: v.stats.min + c[0] * span, alpha: c[1] })),
    }));
  }

  /** The curve changed (pointer rate): its transaction (begun at the first change) shows it at once. */
  changePoints(points: readonly TransferPoint[]) {
    this.#curve ??= this.#curveEdit();
    // spent (ended before its release: Undo, a refusal): the rest of the press ignored (params §4)
    if (this.#curve.phase !== 'open') return;
    this.#curve.update(points);
  }

  /**
   * The end of a curve's gesture: its transaction committed, one step, its points and colors (the Volume Value theme
   * over the map's range, so the colors are the curve's), kept inline in the node's params and so in a session.
   */
  async commitPoints(): Promise<void> {
    const tx = this.#curve;
    this.#curve = undefined;
    await tx?.commit();
  }

  /** A curve's gesture that ended without a release: nothing sent, the curve of the node's params shown again. */
  async cancelPoints(): Promise<void> {
    const tx = this.#curve;
    this.#curve = undefined;
    await tx?.cancel();
  }

  /**
   * The curve's transaction: the volume follows once the drag rests (a direct volume is made again for a curve), and at
   * the release; one step.
   */
  #curveEdit(): Transaction<readonly TransferPoint[] | undefined> {
    const read = new State<readonly TransferPoint[] | undefined>(undefined);
    // what a cancel puts back (no points: the node's own curve and theme)
    const params = this.#params.value;
    const was = { controlPoints: params?.controlPoints, colorTheme: this.i.values.value?.colorTheme };
    return restingEdit<readonly TransferPoint[] | undefined>(this.i.transactions, {
      key: this.#curveKey,
      read,
      label: 'Change the transfer function',
      send: async (points, { gesture }) => {
        const v = this.info.value;
        if (!points) return this.run('volume.set-representation', { ref: this.ref, params: was }, { gesture });
        if (!v) return { ok: true };
        const span = v.stats.max - v.stats.min || 1;
        const at = (x: number) => Number(clamp((x - v.stats.min) / span, 0, 1).toFixed(4));
        const def = this.i.inspection.definition?.colorTheme as PD.Mapped<PD.NamedParams> | undefined;
        const choice = def?.type === 'mapped' ? def.map('volume-value') : undefined;
        const theme = this.i.values.value?.colorTheme as { name: string; params?: Values } | undefined;
        const base =
          theme?.name === 'volume-value'
            ? theme.params
            : choice?.type === 'group'
              ? (PD.getDefaultValues(choice.params) as Values)
              : {};
        const sorted = [...points].sort((a, b) => a.x - b.x);
        return this.run(
          'volume.set-representation',
          {
            ref: this.ref,
            params: {
              controlPoints: sorted.map((p) => [at(p.x), Number(p.alpha.toFixed(4))]),
              colorTheme: {
                name: 'volume-value',
                params: {
                  ...base,
                  colorList: { kind: 'interpolate', colors: sorted.map((p) => [p.color, at(p.x)]) },
                  domain: { name: 'custom', params: [v.stats.min, v.stats.max] },
                },
              },
            },
          },
          { gesture },
        );
      },
    });
  }

  dispose() {
    void this.#level?.cancel();
    void this.#curve?.cancel();
  }
}

/** A channel's histogram group: Fo-Fc's two levels share one (its values' statistics). */
const groupOf = (name: string) => (name.startsWith('fo-fc') ? 'fo-fc' : name);
const GroupWords: Readonly<Record<string, string>> = { '2fo-fc': '2Fo-Fc', 'fo-fc': 'Fo-Fc', em: 'EM' };

export interface DensityGroup {
  readonly id: string;
  readonly label: string;
  readonly stats: ValueStats;
  /** The region read now: its values' counts over `stats`' range (none before it arrives). */
  readonly histogram?: readonly number[];
  readonly channels: readonly StreamingChannel[];
}

/**
 * A structure's Density (viewer › Volume › Density): the streaming form (view, radius, detail), each channel's levels
 * over its values' histogram axis and its params (v5's: shown, level in σ, color, opacity, wireframe), every change a
 * `volume.set-streaming`; the eye on and off, Retry after a failure.
 */
/** A channel's form values: its level to the form's step. */
function channelValues(c: StreamingChannel) {
  return { on: c.on, level: Number(c.level.toFixed(2)), color: c.color, opacity: c.opacity, wireframe: c.wireframe };
}

const groupKey = (g: DensityGroup) => `${g.id}:${g.channels.map((c) => c.name).join()}`;
const sameNames = (a: readonly string[], b: readonly string[]) =>
  a.length === b.length && a.every((x, i) => x === b[i]);

export class DensityModel {
  /** The structure's streaming, committed ⊕ pending: an edit here shows at once, in every reader (plugin › Models). */
  readonly state: ReadonlyState<StreamingState | undefined>;
  readonly failure: ReadonlyState<string | undefined>;
  readonly unit: State<LevelUnit>;
  /** Each channel's form, made once and loaded in place (viewer › Volume › Density: the control under a drag stays). */
  readonly #forms = new Map<string, ParamsFormModel>();
  /** A marker's drag, by channel: one level transaction from its press to its release (one step). */
  readonly #levels = new Map<string, Transaction<unknown>>();

  constructor(
    private readonly rows: DensityRows,
    readonly structure: Ref,
  ) {
    this.state = derive(rows.streamState, (s) => s.get(structure));
    this.failure = derive([rows.failures, this.state], (f, s) =>
      s?.state === 'failed' ? (s.message ?? 'failed') : s?.on ? undefined : f.get(structure),
    );
    this.unit = rows.unit;
    void rows.read(structure);
  }

  /** The form's params for this state: the server's detail levels by their words. */
  formFor(s: StreamingState): ParamsFormModel {
    const params: PD.Params = {
      view: PD.Select<string>(
        'auto',
        [
          ['auto', 'Auto'],
          ['selection', 'Around the focus'],
          ['camera-target', 'Around the camera'],
          ['cell', 'Whole cell'],
          // the box a Make permanent fixed (choosing it makes the focus's box permanent: `volume.boxify-streaming`)
          ['box', 'Fixed box'],
        ],
        { label: 'View', description: 'Which region is streamed.' },
      ),
      // a radius bounds the box around the focus: the other views have none
      radius: PD.Numeric(
        5,
        { min: 0, max: 50, step: 0.5 },
        {
          label: 'Radius',
          description: 'Å around the focus.',
          hideIf: (p: Values) => p.view !== 'auto' && p.view !== 'selection',
        },
      ),
      // v5's radius around the camera: a fraction of the field of view
      cameraRadius: PD.Numeric(
        0.5,
        { min: 0, max: 1, step: 0.05 },
        {
          label: 'Radius',
          description: 'Of the field of view, around the camera’s target.',
          hideIf: (p: Values) => p.view !== 'camera-target',
        },
      ),
      detail: PD.Select<number>(
        s.detail ?? 0,
        s.details.map((d, i): [number, string] => [i, d]),
        { label: 'Detail' },
      ),
      // v5's view params: the least detail inside the region around the camera, auto's detail around a selection
      dynamicDetail: PD.Select<number>(
        s.dynamicDetail ?? 0,
        s.details.map((d, i): [number, string] => [i, d]),
        { label: 'Dynamic detail', hideIf: (p: Values) => p.view !== 'camera-target' },
      ),
      selectionDetail: PD.Select<number>(
        s.selectionDetail ?? 0,
        s.details.map((d, i): [number, string] => [i, d]),
        { label: 'Selection detail', hideIf: (p: Values) => p.view !== 'auto' },
      ),
      // v5's static box by its corners
      bottomLeft: PD.Vec3(Vec3.create(0, 0, 0), {}, { label: 'Bottom left', hideIf: (p: Values) => p.view !== 'box' }),
      topRight: PD.Vec3(Vec3.create(0, 0, 0), {}, { label: 'Top right', hideIf: (p: Values) => p.view !== 'box' }),
    };
    const values = {
      view: s.view ?? 'auto',
      radius: s.view === 'camera-target' ? 5 : (s.radius ?? 5),
      cameraRadius: s.view === 'camera-target' ? (s.radius ?? 0.5) : 0.5,
      detail: s.detail ?? 0,
      dynamicDetail: s.dynamicDetail ?? 0,
      selectionDetail: s.selectionDetail ?? 0,
      bottomLeft: Vec3.create(...((s.box?.min ?? [0, 0, 0]) as [number, number, number])),
      topRight: Vec3.create(...((s.box?.max ?? [0, 0, 0]) as [number, number, number])),
    };
    const form: ParamsFormModel = new ParamsFormModel(params, values as never, {
      transactions: { begin: (path) => this.#viewEdit(path, () => form.values.value as Values) },
    });
    return form;
  }

  /**
   * A row of the stream's view as a transaction (`volume.set-streaming`): each value asks for another region, the
   * latest while one is on its way; one step.
   */
  #viewEdit(path: string, values: () => Values): Transaction<unknown> {
    const name = topName(path);
    const corner = name === 'bottomLeft' ? 'min' : name === 'topRight' ? 'max' : undefined;
    const read = (s: StreamingState | undefined): unknown =>
      !s
        ? undefined
        : corner
          ? Vec3.create(...((s.box?.[corner] ?? [0, 0, 0]) as [number, number, number]))
          : name === 'cameraRadius'
            ? s.radius
            : name === 'view'
              ? (s.view ?? 'auto')
              : (s as unknown as Values)[name];
    return this.rows.transactions.begin<unknown>({
      key: `density-view:${this.structure}/${name}`,
      read: derive(this.state, read),
      equals: (a, b) => a === b || JSON.stringify(a) === JSON.stringify(b),
      label: 'Density streaming',
      send: (value, { gesture }) => {
        // Fixed box is the box around the focus made permanent, never a view to set
        if (name === 'view' && value === 'box')
          return this.state.value?.view === 'box' ? Promise.resolve({ ok: true }) : this.boxify();
        const structure = this.structure;
        if (corner) {
          const v = values();
          const box = { min: [...(v.bottomLeft as number[])], max: [...(v.topRight as number[])] };
          box[corner] = [...(value as number[])];
          return this.rows.setStreaming({ structure, box }, gesture);
        }
        return this.rows.setStreaming({ structure, [name === 'cameraRadius' ? 'radius' : name]: value }, gesture);
      },
    });
  }

  /** Whether the box around the focus can be made permanent (v5's Boxify): the stream is around the focus. */
  get canBoxify(): ReadonlyState<boolean> {
    return derive(this.state, (s) => s?.on === true && s.view === 'selection');
  }

  /** Makes the box around the focus permanent (`volume.boxify-streaming`). */
  boxify(): Promise<StructResult> {
    return this.rows.boxify(this.structure);
  }

  /** The channels by their values' histogram (2Fo-Fc; Fo-Fc's two levels; EM), with the server's statistics. */
  get groups(): ReadonlyState<readonly DensityGroup[]> {
    return derive(this.state, (s) => {
      const out: DensityGroup[] = [];
      for (const c of s?.channels ?? []) {
        if (!c.stats) continue;
        const id = groupOf(c.name);
        const g = out.find((x) => x.id === id);
        if (g) (g.channels as StreamingChannel[]).push(c);
        else
          out.push({
            id,
            label: GroupWords[id] ?? c.label,
            stats: c.stats,
            ...(c.histogram ? { histogram: c.histogram } : {}),
            channels: [c],
          });
      }
      return out;
    });
  }

  /** A group's histogram as the control draws it: the region read now, kept as each new region arrives. */
  histogramOf(group: DensityGroup): ReadonlyState<Histogram | undefined> {
    return derive(this.groups, (gs) => {
      const counts = gs.find((g) => g.id === group.id)?.histogram;
      return counts ? { min: group.stats.min, max: group.stats.max, counts } : undefined;
    });
  }

  /** The channels' names, told only when they change: what the views key their rows by (never a value they edit). */
  get channelNames(): ReadonlyState<readonly string[]> {
    return derive(this.state, (s) => (s?.channels ?? []).map((c) => c.name), sameNames);
  }

  /** The groups' keys (the group and its channels), told only when they change: the level rows' identities. */
  get groupKeys(): ReadonlyState<readonly string[]> {
    return derive(this.groups, (gs) => gs.map(groupKey), sameNames);
  }

  /** A group by its key, as it is now. */
  groupOf(key: string): DensityGroup | undefined {
    return this.groups.value.find((g) => groupKey(g) === key);
  }

  /** A channel by name (committed ⊕ pending). */
  channel(name: string): ReadonlyState<StreamingChannel | undefined> {
    let c = this.#channels.get(name);
    if (!c) {
      c = derive(this.state, (s) => s?.channels.find((x) => x.name === name));
      this.#channels.set(name, c);
    }
    return c;
  }

  /** One state per channel (its form's load and its rows read it). */
  readonly #channels = new Map<string, ReadonlyState<StreamingChannel | undefined>>();

  /** A channel's level in the map's units (dragged: the overlay's) and its values' statistics. */
  #levelOf(name: string): ReadonlyState<{ value: number; stats: ValueStats } | undefined> {
    return derive(this.state, (s) => {
      const c = s?.channels.find((x) => x.name === name);
      return c?.stats ? { value: fromSigma(c.level, c.stats), stats: c.stats } : undefined;
    });
  }

  /** A channel's level field in the unit shown, moving with its marker (a drag shown at once). */
  levelText(name: string): ReadonlyState<string> {
    return derive([this.#levelOf(name), this.unit], (l, unit) => (l ? levelField(unit, l.value, l.stats) : ''));
  }

  /** A channel's level in the other unit. */
  otherUnit(name: string): ReadonlyState<string> {
    return derive([this.#levelOf(name), this.unit], (l, unit) =>
      l ? levelText(unit === 'sigma' ? 'absolute' : 'sigma', l.value, l.stats) : '',
    );
  }

  /**
   * A typed level (Enter or leaving the field): one run, one step, written in σ (the stream's unit; a σ typed within the
   * range kept as typed); text that is no number changes nothing.
   */
  setLevelText(name: string, raw: string): boolean {
    const c = this.state.value?.channels.find((x) => x.name === name);
    if (!c?.stats || raw.trim() === this.levelText(name).value) return false;
    const value = parseLevel(raw, this.unit.value, c.stats);
    if (value === undefined) return false;
    const typed = Number.parseFloat(raw.replace('−', '-').replace(',', '.'));
    const level =
      this.unit.value === 'sigma' && fromSigma(typed, c.stats) === value
        ? typed
        : Number(sigmaOf(value, c.stats).toFixed(3));
    void this.#edit(name, 'level', level);
    return true;
  }

  /** A one-shot edit of a channel's field (a typed level): one transaction, one step. */
  #edit(name: string, field: DensityField, value: unknown) {
    const tx = this.rows.density.edit(this.structure, name, field);
    tx.update(value);
    return tx.commit();
  }

  /** A channel's color tile: its color. */
  colorOf(name: string): ReadonlyState<number | undefined> {
    return derive(this.state, (s) => s?.channels.find((x) => x.name === name)?.color);
  }

  /** A channel's color as its picker takes it: a drag across it one transaction, one step. */
  colorEdit(name: string): { readonly gesture: FieldGesture; set(color: number): void } {
    return heldEdit<number>(() => this.rows.density.edit(this.structure, name, 'color') as Transaction<number>);
  }

  /** A group's markers: each channel's level (negative ones enclose below, EC-115), its color, hidden when off. */
  levelsOf(group: DensityGroup): ReadonlyState<readonly IsoLevel[]> {
    return derive(this.state, (s) =>
      (s?.channels ?? [])
        .filter((c) => groupOf(c.name) === group.id)
        .map((c) => ({
          id: c.name,
          label: c.label,
          value: fromSigma(c.level, group.stats),
          color: c.color,
          hidden: !c.on,
        })),
    );
  }

  /** A marker dragged: its channel's level transaction (begun at the first move), the level in σ shown everywhere. */
  moveLevel(name: string, value: number) {
    const c = this.state.value?.channels.find((x) => x.name === name);
    if (!c?.stats) return;
    let tx = this.#levels.get(name);
    if (!tx) {
      tx = this.rows.density.edit(this.structure, name, 'level');
      this.#levels.set(name, tx);
    }
    // spent (ended before the release: a refusal, Undo): the press's later frames ignored (params §4)
    if (tx.phase !== 'open') return;
    tx.update(Number(sigmaOf(value, c.stats).toFixed(2)));
  }

  /** The release: the dragged levels committed, one step each (the command coalesces their gesture). */
  async commitLevels(group: DensityGroup): Promise<void> {
    const open = [...this.#levels].filter(([name]) => groupOf(name) === group.id);
    for (const [name] of open) this.#levels.delete(name);
    await Promise.all(open.map(([, tx]) => tx.commit()));
  }

  /** A drag that ended without a release (a pointercancel): its levels' transactions cancelled, nothing kept. */
  async cancelLevels(group: DensityGroup): Promise<void> {
    const open = [...this.#levels].filter(([name]) => groupOf(name) === group.id);
    for (const [name] of open) this.#levels.delete(name);
    await Promise.all(open.map(([, tx]) => tx.cancel()));
  }

  /**
   * A channel's params (v5's): shown, level in σ, color, opacity, wireframe. Made once per channel and loaded in place
   * by its view (`loadChannel`); each path's edit one transaction on `models.density` (a drag live, one step).
   */
  channelForm(name: string): ParamsFormModel {
    let form = this.#forms.get(name);
    if (form) return form;
    const params: PD.Params = {
      on: PD.Boolean(true, { label: 'Shown' }),
      level: PD.Numeric(1.5, { min: -10, max: 10, step: 0.1 }, { label: 'Level' }),
      color: PD.Color(0x3362b2 as never, { label: 'Color' }),
      opacity: PD.Numeric(0.3, { min: 0, max: 1, step: 0.01 }, { label: 'Opacity' }),
      wireframe: PD.Boolean(false, { label: 'Wireframe' }),
    };
    const c = this.channel(name).value;
    form = new ParamsFormModel(params, (c ? channelValues(c) : {}) as never, {
      transactions: { begin: (path) => this.rows.density.edit(this.structure, name, path as DensityField) },
    });
    this.#forms.set(name, form);
    return form;
  }

  /** A channel's form loaded with what the stream holds now (committed ⊕ pending: its own drag loads back as itself). */
  loadChannel(name: string) {
    const c = this.channel(name).value;
    if (c) this.channelForm(name).load(channelValues(c) as never);
  }

  /** The eye (on, off; Retry after a failure). */
  toggle(): Promise<StructResult> {
    return this.rows.toggle(this.structure);
  }

  retry(): Promise<StructResult> {
    return this.rows.setStreaming({ structure: this.structure, retry: true });
  }
}
