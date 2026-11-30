/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Measure and label's state, with no DOM (viewer › Selection › Panel, Measure and label): the points (the selection's
// additions, in the order picked, each named), the kinds (each saying what it takes, a click adds it), the
// measurements made (`measurement.list`: value, points, shown, their own options) and each one's "…" menu. Every
// action is a command run as the person's.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ContextMenuItem } from '@molstar/ui/components/context-menu/context-menu';
import type { IconName } from '@molstar/ui/components/icon/icon';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { noAtomsReason, type Ref, type StructPlugin, type StructResult, type Target } from '@molstar/struct-plugin';
import type { MeasureKind, MeasurementInfo } from '@molstar/struct-plugin/default';
import { latestWins } from '@molstar/ui/commands/transactions';

export interface MeasureHost {
  readonly plugin: StructPlugin;
  run(id: string, args?: object, options?: { gesture?: string }): Promise<StructResult>;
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
  /** "CA · ARG 108 [auth 111] · A", "REA 200 · B [auth A]" (v5's form). */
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

let gestures = 0;

export class MeasureSectionModel {
  readonly #host: MeasureHost;
  readonly #off: (() => void)[] = [];
  #disposed = false;
  /** A press in progress on a form (a slider's drag): its runs are one gesture, one step. */
  #gesture: string | undefined;

  /** The points, in the order picked: the last ones are what a kind measures (F-SEL-12, F-MEAS-1). */
  readonly picks: ReadonlyState<readonly MeasurePick[]>;
  /** The kinds, each saying what it takes; greyed with the reason (EC-90). */
  readonly kinds: ReadonlyState<readonly MeasureKindRow[]>;
  /** The measurements made (`measurement.list`), oldest first. */
  readonly added = new State<readonly MeasurementInfo[]>([]);
  /** The measure tool is on (`models.tool`): the Points header's toggle pressed. */
  readonly toolOn: ReadonlyState<boolean>;
  /** Every measurement's options (a fold): each change one `measurement.set-options`. */
  readonly options: ParamsFormModel<typeof OptionParams>;
  /** The measurement whose options are open (its "…" › Options), and their form. */
  readonly editing = new State<{ readonly ref: Ref; readonly form: ParamsFormModel } | undefined>(undefined);

  constructor(host: MeasureHost) {
    this.#host = host;
    const { plugin } = host;
    const selection = plugin.models.selection;
    this.options = new ParamsFormModel(OptionParams, undefined, {
      onChange: (next, changed) => void this.#run('measurement.set-options', { values: { [changed]: next[changed] } }),
    });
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
            hint: 'not part of this viewer',
            disabled: 'Measuring is not part of this viewer',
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
    this.toolOn = derive(plugin.models.tool, (t) => t?.id === 'measure');
    // the measurements are read by `measurement.list`: again when the scene's roots change and after each step (undo)
    const reread = () => void this.refresh();
    const roots = plugin.models.scene.roots.subscribe(reread);
    this.#off.push(() => roots.unsubscribe(), plugin.on('history', reread));
  }

  readonly #refresh = latestWins(() => this.#reread());

  /** Reads the measurements made (quietly nothing without `measurement.list`). */
  refresh(): Promise<void> {
    return this.#disposed ? Promise.resolve() : this.#refresh.run();
  }

  async #reread(): Promise<void> {
    const { plugin } = this.#host;
    if (!plugin.commands.get('measurement.list')) return;
    const r = await (plugin.commands as unknown as Untyped).run('measurement.list', {});
    if (!r.ok || this.#disposed) return;
    const list = r.value as readonly MeasurementInfo[];
    this.added.set(list);
    // an open options form follows its measurement (an undo), unless a press holds it; gone, it closes
    const e = this.editing.value;
    if (!e) return;
    const now = list.find((m) => m.ref === e.ref);
    if (!now) this.editing.set(undefined);
    else if (!this.#gesture) e.form.load(now.style.values as never);
  }

  #run(id: string, args: object = {}) {
    return this.#host.run(id, args, this.#gesture ? { gesture: this.#gesture } : undefined);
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
  menu(m: MeasurementInfo): ContextMenuItem[] {
    const open = this.editing.value?.ref === m.ref;
    return [
      {
        id: 'options',
        label: open ? 'Close options' : 'Options',
        icon: 'sliders-horizontal',
        ...(Object.keys(m.style.params).length ? {} : { disabled: 'It has no options' }),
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
        ...(m.points.length ? {} : { disabled: 'It has no points' }),
        run: () => void this.focus(m),
      },
      {
        id: 'select',
        label: 'Select its points',
        icon: 'mouse-pointer-click',
        ...(m.points.length ? {} : { disabled: 'It has no points' }),
        // its exact atoms, not widened to the picking level
        run: () => void this.#run('selection.set', { target: pointsTarget(m), granularity: 'element' }),
      },
      { id: 'remove', label: 'Remove', icon: 'trash-2', separated: true, run: () => void this.remove(m.ref) },
    ];
  }

  /** Opens a measurement's options (its own form: each change one `measurement.set-options { ref }`), or closes. */
  edit(m: MeasurementInfo | undefined): void {
    if (!m) return this.editing.set(undefined);
    const ref = m.ref;
    const form = new ParamsFormModel(m.style.params, m.style.values as never, {
      onChange: (next, changed) =>
        void this.#run('measurement.set-options', {
          ref,
          values: { [changed]: (next as Record<string, unknown>)[changed] },
        }),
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

  /** A press began on a form (a slider's drag): its edits are one gesture until `endGesture`. */
  beginGesture(): void {
    this.#gesture = `measure-${++gestures}`;
  }
  endGesture(): void {
    this.#gesture = undefined;
  }

  async dispose(): Promise<void> {
    this.#disposed = true;
    for (const off of this.#off.splice(0)) off();
    await this.#refresh.idle();
  }
}

/** A measurement's points' atoms as one target (Focus, Select its points). */
function pointsTarget(m: MeasurementInfo): Target {
  return {
    structures: [...new Set(m.points.map((p) => p.structure))],
    select: { combine: 'union', of: m.points.map((p) => p.target.select) },
  };
}

interface Untyped {
  run(id: string, args: object): Promise<StructResult>;
}
