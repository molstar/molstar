/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Measure and label's state, with no DOM (viewer › Selection › Panel, Measure and label): the points (the selection's
// additions, in the order picked, each named), the kinds (each saying what it takes, a click adds it), the
// measurements made (`measurement.list`: value, points, shown, their own options) and each one's "…" menu. Every
// action is a command run as the person's.

import { derive, listen, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { MenuItem } from '@molstar/ui/components/context-menu/context-menu';
import type { IconName } from '@molstar/ui/components/icon/icon';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { noAtomsReason, type Ref, type StructPlugin, type StructResult } from '@molstar/struct-plugin';
import type { MeasureKind, MeasurementInfo } from '@molstar/struct-plugin/default';
import type { KeyChord } from '@molstar/ui/keys/keys';
import { commandKey } from '../../keys.js';
import { measurementWanted, pointsTarget, readMeasurements } from './measure-points.js';
import { latestWins } from '@molstar/ui/commands/transactions';
import { topName } from '../edit-through.js';
import type { EditRunOptions } from '../run-options.js';
import { toolOf } from './tool-of.js';

export interface MeasureHost {
  readonly plugin: StructPlugin;
  run(id: string, args?: object, options?: EditRunOptions): Promise<StructResult>;
  /** A structure's label ("1CBS", "1CBS (2)"). */
  label(ref: Ref): string;
}

/** The kinds, each its word, icon and the points it takes (0: the whole selection). */
export const MeasureKinds: readonly (readonly [MeasureKind, string, IconName, number])[] = [
  ['distance', 'Distance', 'ruler', 2],
  ['angle', 'Angle', 'chevron-up', 3],
  ['dihedral', 'Dihedral', 'rotate-3d', 4],
  ['label', 'Label', 'tag', 0],
  ['orientation', 'Orientation', 'axis-3d', 0],
  ['plane', 'Plane', 'square', 0],
];

/** A point: the selection's addition at `index` (in the order picked), its name and structure. */
export interface MeasurePick {
  readonly index: number;
  /** "CA · ARG 111 [108 sequence] · A", "REA 200 · A [B in the file]" (`nameOf`). */
  readonly name: string;
  readonly structure: string;
}

/** A kind's row: what it takes ("points 2–3", "of the selection") or, greyed, why it cannot be added yet. */
export interface MeasureKindRow {
  readonly kind: MeasureKind;
  readonly label: string;
  readonly icon: IconName;
  readonly hint: string;
  /** Why it cannot be added now ("needs 4 points, 2 picked"); none: a click adds it. */
  readonly disabled?: string;
}

/** The measurements' options for every one (`measurement.set-options`, v5's Measurements › Options). */
const OptionParams = {
  distanceUnitLabel: PD.Text('Å', { label: 'Distance unit' }),
  textColor: PD.Color(0x000000 as never, { label: 'Text color' }),
};

export class MeasureSectionModel {
  readonly #host: MeasureHost;
  readonly #off: (() => void)[] = [];
  #disposed = false;
  /** Every measurement's options as last set (what their transactions start from: there is no read of them). */
  readonly #options = new State<Record<string, unknown>>({});

  /** The points, in the order picked: the last ones are what a kind measures (F-SEL-12, F-MEAS-1). */
  readonly picks: ReadonlyState<readonly MeasurePick[]>;
  /** The kinds, each saying what it takes; greyed with the reason (EC-90). */
  readonly kinds: ReadonlyState<readonly MeasureKindRow[]>;
  /** The measurements made (`measurement.list`), oldest first. */
  readonly added = new State<readonly MeasurementInfo[]>([]);
  /** The measure tool is on (`models.tool`): the Points header's toggle pressed. */
  readonly toolOn: ReadonlyState<boolean>;
  /** Every measurement's options (a fold): each row's edit a transaction, `measurement.set-options` (a drag one step). */
  readonly options: ParamsFormModel<typeof OptionParams>;
  /** The measurement whose options are open (its "…" › Options), and their form. */
  readonly editing = new State<{ readonly ref: Ref; readonly form: ParamsFormModel } | undefined>(undefined);

  /** The key that turns the measure tool on, as the keymap has it. */
  readonly toolKey: ReadonlyState<KeyChord | undefined>;

  constructor(host: MeasureHost) {
    this.#host = host;
    const { plugin } = host;
    const selection = plugin.models.selection;
    this.#options.set({ ...PD.getDefaultValues(OptionParams) });
    this.options = new ParamsFormModel(OptionParams, undefined, {
      transactions: {
        begin: (path) => {
          const key = topName(path);
          return this.#edit(
            `measure-options:${key}`,
            derive(this.#options, (o) => o[key]),
            async (value, o) => {
              const r = await this.#host.run('measurement.set-options', { values: { [key]: value } }, o);
              if (r.ok) this.#options.set({ ...this.#options.value, [key]: value });
              return r;
            },
          );
        },
      },
    });
    this.toolKey = commandKey(plugin, 'measurement.tool');
    this.picks = derive(selection.additions, () =>
      selection.additionLoci().map((a, index) => ({
        index,
        name: selection.nameOf(a.loci),
        structure: host.label(a.ref),
      })),
    );
    this.kinds = derive([this.picks, selection.summary], (picks, s) =>
      MeasureKinds.map(([kind, label, icon, need]): MeasureKindRow => {
        const n = picks.length;
        if (!plugin.commands.get('measurement.add'))
          return {
            kind,
            label,
            icon,
            hint: 'not available here',
            disabled: 'Measuring is not available here',
          };
        if (need === 0) {
          // a label reads atoms: over other kinds only it says so (plugin › Selection › A selection of any kind)
          if (s.count.atoms > 0) return { kind, label, icon, hint: 'of the selection' };
          return s.empty
            ? { kind, label, icon, hint: 'needs a selection', disabled: 'Select something first' }
            : { kind, label, icon, hint: 'needs atoms', disabled: noAtomsReason(s.others!) };
        }
        if (n < need) {
          return { kind, label, icon, hint: `needs ${need} points`, disabled: `needs ${need} points, ${n} picked` };
        }
        return { kind, label, icon, hint: n === need ? `points 1–${need}` : `points ${n - need + 1}–${n}` };
      }),
    );
    this.toolOn = derive(toolOf(plugin), (t) => t?.id === 'measure');
    // the measurements are read by `measurement.list`: again when the scene's roots change and after each step (undo)
    const reread = () => void this.refresh();
    const roots = plugin.models.scene.roots.subscribe(reread);
    this.#off.push(() => roots.unsubscribe(), plugin.on('history', reread));
    // one asked for from its row in Scene (Edit in Selection): its options open, once it is read
    const wanted = measurementWanted(plugin);
    const open = () => {
      const m = wanted.value && this.added.value.find((x) => x.ref === wanted.value);
      if (!m) return;
      wanted.set(undefined);
      if (this.editing.value?.ref !== m.ref) this.edit(m);
    };
    this.#off.push(listen(wanted, open), listen(this.added, open));
    open();
  }

  readonly #refresh = latestWins(() => this.#reread());

  /** Reads the measurements made (quietly nothing without `measurement.list`). */
  refresh(): Promise<void> {
    return this.#disposed ? Promise.resolve() : this.#refresh.run();
  }

  async #reread(): Promise<void> {
    const { plugin } = this.#host;
    const list = await readMeasurements(plugin);
    if (!list || this.#disposed) return;
    this.added.set(list);
    // an open options form follows its measurement in place (an undo; a row held by its press keeps what is being
    // edited); gone, it closes
    const e = this.editing.value;
    if (!e) return;
    const now = list.find((m) => m.ref === e.ref);
    if (!now) this.editing.set(undefined);
    else e.form.load(now.style.values as never);
  }

  #run(id: string, args: object = {}) {
    return this.#host.run(id, args);
  }

  /** An option's edit as a transaction (ui commands §4.8): a slider's drag live, one step. */
  #edit(
    key: string,
    read: ReadonlyState<unknown>,
    send: (value: unknown, options: EditRunOptions) => Promise<StructResult>,
  ) {
    return this.#host.plugin.commands.transactions.begin<unknown>({
      key,
      read,
      equals: (a, b) => a === b || JSON.stringify(a) === JSON.stringify(b),
      label: 'Measurement options',
      send,
    });
  }

  /** A kind's row pressed: `measurement.add` of the last points (or the selection): one step. */
  async add(kind: MeasureKind): Promise<StructResult | undefined> {
    if (this.kinds.value.find((k) => k.kind === kind)?.disabled) return undefined;
    const r = await this.#run('measurement.add', { kind });
    await this.refresh();
    return r;
  }

  /** A point out of the picks only: what is selected stays (`selection.remove-addition`). */
  removePick = (index: number) => this.#run('selection.remove-addition', { index });
  /** A point to another place (a drag, or the grip's arrows): `selection.move-addition`. */
  movePick = (index: number, to: number) => this.#run('selection.move-addition', { index, to });
  /** The Points header's toggle: the measure tool on at its last kind, or off (the toolbar's More › Measure). */
  toggleTool = () => (this.toolOn.value ? this.#run('tool.clear') : this.#run('tool.set', { tool: 'measure' }));

  /** A measurement's "…": Options (its form under the row), Show or Hide, Focus, Select its points (v5's), Remove. */
  menu(m: MeasurementInfo): MenuItem[] {
    const open = this.editing.value?.ref === m.ref;
    return [
      {
        id: 'options',
        label: open ? 'Close options' : 'Options',
        icon: 'sliders-horizontal',
        ...(Object.keys(m.style.params).length ? {} : { reason: 'It has no options' }),
        run: () => this.edit(open ? undefined : m),
      },
      {
        id: 'visibility',
        label: m.visible ? 'Hide' : 'Show',
        icon: m.visible ? 'eye-off' : 'eye',
        run: () => void this.setVisible(m, !m.visible),
      },
      {
        id: 'focus',
        label: 'Focus',
        icon: 'focus',
        ...(m.points.length ? {} : { reason: m.madeOn ? `Not measured here: ${m.why}` : 'It has no points' }),
        run: () => void this.focus(m),
      },
      {
        id: 'select',
        label: 'Select its points',
        icon: 'mouse-pointer-click',
        ...(m.points.length ? {} : { reason: m.madeOn ? `Not measured here: ${m.why}` : 'It has no points' }),
        // its exact atoms, not widened to the picking level
        run: () => void this.#run('selection.set', { target: pointsTarget(m), granularity: 'element' }),
      },
      { id: 'remove', label: 'Remove', icon: 'trash-2', separated: true, run: () => void this.remove(m.ref) },
    ];
  }

  /**
   * Opens a measurement's options (its own form: each row's edit a transaction on `measurement:<ref>/<key>`,
   * `measurement.set-options { ref }`), or closes.
   */
  edit(m: MeasurementInfo | undefined): void {
    if (!m) return this.editing.set(undefined);
    const ref = m.ref;
    const form = new ParamsFormModel(m.style.params, m.style.values as never, {
      transactions: {
        begin: (path) => {
          const key = topName(path);
          return this.#edit(
            `measurement:${ref}/${key}`,
            derive(this.added, (l) => (l.find((x) => x.ref === ref)?.style.values as Record<string, unknown>)?.[key]),
            async (value, o) => {
              const r = await this.#host.run('measurement.set-options', { ref, values: { [key]: value } }, o);
              await this.refresh();
              return r;
            },
          );
        },
      },
    });
    this.editing.set({ ref, form });
  }

  async setVisible(m: MeasurementInfo, visible: boolean): Promise<StructResult> {
    const r = await this.#run('measurement.set-visibility', { ref: m.ref, visible });
    await this.refresh();
    return r;
  }

  /** The camera on its points (`camera.frame` of their atoms). */
  focus(m: MeasurementInfo): Promise<StructResult> {
    return this.#run('camera.frame', { target: pointsTarget(m) });
  }

  async remove(ref: Ref): Promise<StructResult> {
    if (this.editing.value?.ref === ref) this.editing.set(undefined);
    const r = await this.#run('measurement.remove', { ref });
    await this.refresh();
    return r;
  }

  async dispose(): Promise<void> {
    this.#disposed = true;
    for (const off of this.#off.splice(0)) off();
    await this.#refresh.idle();
  }
}
