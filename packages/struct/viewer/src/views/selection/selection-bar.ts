/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection's chrome over the canvas, with no DOM (viewer › Selection › Bar, menus): the selection bar (its words
// focus it, Clear, Color, Show as, Hide, the selection's menu on ⋯), "Selection cleared" with Restore in its place after
// a clear (a toast, its time held on hover and focus), the tool's hint while a tool is on, the atom menu, the selection's
// menu on a thing in it and the canvas menu. Every entry runs its command; the views draw.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { MenuItem } from '@molstar/ui/components/context-menu/context-menu';
import type { StageTool } from '@molstar/ui/stage/stage';
import {
  noAtomsReason,
  type StructPlugin,
  type StructResult,
  type Target,
  type TargetInput,
} from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import { LayerColors, ShowTypes } from './selection-words.js';
import { hexOf as hex } from '../volume/volume-words.js';

/** What the bar reads of the selection's summary. */
export type SelectionSummaryLike = StructPlugin['models']['selection']['summary']['value'];

/** What the bar shows: the selection's actions, Restore after a clear, or nothing. */
export type BarState = { readonly kind: 'bar'; readonly label: string } | { readonly kind: 'restore' } | undefined;

export interface SelectionBarHost {
  readonly plugin: StructPlugin;
  run(id: string, args?: object): Promise<StructResult>;
  /** Whether the legends show over the canvas (viewer › Looks): the canvas menu's Hide or Show legends. */
  readonly legends?: ReadonlyState<boolean>;
  /** How long Restore stays after a clear (ms; `viewerSpec.restoreMs`). */
  readonly restoreMs?: number;
  /** The timers and their clock (`now`, ms), one pair: a test's fake timers come with their own clock. */
  readonly timers?: {
    setTimeout(fn: () => void, ms: number): unknown;
    clearTimeout(id: unknown): void;
    now?(): number;
  };
  /** Extensions' rows (viewer › Places, Menu rows): the atom menu's after its own, the summary's before More. */
  rows?(place: 'atom-menu' | 'summary-menu', target: TargetInput): MenuItem[];
}

const SelectionView = 'core.tab.selection';

/** What a row runs, wrapped: the selection's menu checks the selection is still there first. */
type Guard = (f: () => unknown) => () => void;
const run: Guard = (f) => () => void f();

/** A target's resolution failing with these is a real "not in it": a pick of no structure, a node gone. */
const NotThere = new Set(['struct.target.no-structure', 'struct.scene.not-found']);

/**
 * Whether a target has atoms in the selection (viewer › Selection › Menus): the selection's menu on the canvas, a
 * scene node's Focus. Any other failure of the check is false too, but said in the log
 * (`struct.viewer.selection-check-failed`, a warning): never hidden.
 */
export function holdsSelection(plugin: StructPlugin, target: Target): boolean {
  const summary = plugin.models.selection.summary.value;
  if (summary.empty || summary.count.atoms === 0) return false;
  try {
    const both = plugin.targets.resolve({
      ...(target.structures ? { structures: target.structures } : {}),
      select: { combine: 'intersect', of: [target.select, { selection: true }] },
    });
    return both.count.atoms > 0;
  } catch (e) {
    const code = (e as { code?: unknown } | undefined)?.code;
    if (typeof code === 'string' && NotThere.has(code)) return false;
    plugin.models.log.write({
      text: `Could not tell whether it is in the selection: ${e instanceof Error ? e.message : String(e)}`,
      kind: 'warning',
      code: 'struct.viewer.selection-check-failed',
    });
    return false;
  }
}

export class SelectionBarModel {
  readonly #host: SelectionBarHost;
  readonly #restore = new State(false);
  readonly #off: (() => void)[] = [];
  #timer: unknown;
  /** Restore's time left (ms) while held; when its timer started. */
  #left = 0;
  #since = 0;
  #held = false;
  #timers: NonNullable<SelectionBarHost['timers']>;
  #now: () => number;
  readonly state: ReadonlyState<BarState>;
  /** The selection's summary (any kind): the bar's words and its count. */
  readonly summary: ReadonlyState<SelectionSummaryLike>;
  /** How long Restore stays after a clear (ms): its toast's band drains over it (styles §8.5). */
  readonly restoreMs: number;
  /** The tool on, as its chip says it (plugin › Tools › Tool mode): name, what to click, what it has so far. */
  readonly tool: ReadonlyState<StageTool | undefined>;
  /**
   * Color, Show as and Hide read atoms (plugin › Selection › A selection of any kind, Consumers): greyed with why over
   * other kinds only (`disabled`), saying what they act on beside other kinds (`uses`: "the 1 residue; leaves 14 volume
   * cells as is").
   */
  readonly atoms: ReadonlyState<{ readonly disabled?: string; readonly uses?: string }>;

  constructor(host: SelectionBarHost) {
    this.#host = host;
    const { plugin } = host;
    const summary = plugin.models.selection.summary;
    this.summary = summary;
    const timers = host.timers ?? {
      setTimeout: (f, ms) => setTimeout(f, ms),
      clearTimeout: (id) => clearTimeout(id as never),
    };
    this.#timers = timers;
    this.#now = timers.now ? () => timers.now!() : () => Date.now();
    this.restoreMs = host.restoreMs ?? 8000;
    // any kind: atoms, a volume's cells, a shape (viewer › Selection, the chip by kind)
    let had = !summary.value.empty;
    const s = summary.subscribe((v) => {
      const has = !v.empty;
      // a clear of a selection: Restore in the bar's place for a while (A5); a new selection ends it
      if (had && !has && plugin.models.selection.previous.value.length) {
        this.#restore.set(true);
        this.#held = false;
        this.#startRestore(this.restoreMs);
      } else if (has) this.#restore.set(false);
      had = has;
    });
    this.#off.push(
      () => s.unsubscribe(),
      () => {
        if (this.#timer !== undefined) timers.clearTimeout(this.#timer);
      },
    );
    // the words read only by what draws them (a getter: plugin › Selection, Words)
    this.state = derive([summary, this.#restore], (v, restore) =>
      !v.empty
        ? {
            kind: 'bar',
            get label() {
              return v.label;
            },
          }
        : restore
          ? { kind: 'restore' }
          : undefined,
    );
    this.atoms = derive(summary, (v) =>
      v.empty || (v.atoms && !v.others)
        ? {}
        : !v.atoms
          ? { disabled: noAtomsReason(v.others!) }
          : { uses: `the ${v.atoms}; leaves ${v.others} as is` },
    );
    this.tool = derive(plugin.models.tool, (t) =>
      t
        ? {
            title: t.title,
            hint: t.hint,
            ...(t.status ? { status: t.status } : {}),
            ...(t.modes
              ? {
                  modes: {
                    options: t.modes.options.map(([value, label]) => ({ value, label })),
                    value: String(t.args[t.modes.arg] ?? t.modes.options[0][0]),
                  },
                }
              : {}),
          }
        : undefined,
    );
  }

  #run(id: string, args: object = {}) {
    return this.#host.run(id, args);
  }

  /** Color: the Selection panel at its Color section (the one exception to the command-menu rule). */
  color = () => this.#run('view.show-section', { view: SelectionView, section: 'color' });
  /** Show as: the Selection panel at its Show as card (as Color opens Color's), not the command menu. */
  showAs = () => this.#run('view.show-section', { view: SelectionView, section: 'show-as' });
  hide = () => this.#run('representation.hide', { target: 'selection' });
  /** A press on the bar's words: the camera to the selection (the menu's Focus). */
  focus = () => this.#run('focus.set', { target: 'selection' });
  clear = () => this.#run('selection.clear');
  /**
   * The pointer or the focus on Restore's toast (true) holds its time; leaving (false) runs the rest (styles §8.5, the
   * toast: held on hover and focus).
   */
  holdRestore(on: boolean) {
    if (on === this.#held || !this.#restore.value) return;
    this.#held = on;
    if (on) {
      if (this.#timer === undefined) return;
      this.#timers.clearTimeout(this.#timer);
      this.#timer = undefined;
      this.#left = Math.max(0, this.#left - (this.#now() - this.#since));
    } else this.#startRestore(this.#left);
  }

  #startRestore(ms: number) {
    if (this.#timer !== undefined) this.#timers.clearTimeout(this.#timer);
    this.#left = ms;
    this.#since = this.#now();
    this.#timer = this.#timers.setTimeout(() => {
      this.#timer = undefined;
      this.#restore.set(false);
    }, ms);
  }

  restore = () => this.#run('selection.previous');
  /** Restore's ✕ (status §1: a notice with an action has one): the toast goes now, its time with it. */
  dismissRestore() {
    if (this.#timer !== undefined) this.#timers.clearTimeout(this.#timer);
    this.#timer = undefined;
    this.#held = false;
    this.#restore.set(false);
  }
  endTool = () => this.#run('tool.clear');
  /** Another mode of the tool on (its kind): the tool again in that mode. */
  toolMode = (value: string) => {
    const t = this.#host.plugin.models.tool.value;
    if (t?.modes) return this.#run('tool.set', { tool: t.id, args: { ...t.args, [t.modes.arg]: value } });
    return undefined;
  };

  /** The selection's menu (the bar's ⋯): Focus, then rows that open their section in Selection, then More in Selection. */
  menu(): MenuItem[] {
    const section = (id: string, label: string, s: string, icon: MenuItem['icon']): MenuItem => ({
      id,
      label,
      icon,
      command: 'view.show-section',
      values: { view: SelectionView, section: s },
    });
    return [
      { id: 'focus', label: 'Focus', icon: 'focus', command: 'focus.set', values: { target: 'selection' } },
      // Make a component is Show as's New component (one card, the author, 2026-11-30)
      section('component', 'Make a component…', 'show-as', 'layers'),
      section('measure', 'Measure…', 'measure', 'ruler'),
      section('clip', 'Clip…', 'clipping', 'scissors'),
      ...(this.#host.rows?.('summary-menu', 'selection') ?? []),
      {
        id: 'more',
        label: 'More in Selection',
        icon: 'mouse-pointer-click',
        separated: true,
        command: 'view.open',
        values: { view: SelectionView },
      },
    ];
  }

  /**
   * Color…: a swatch per color, `representation.color` on the target (an atom's, the selection); `on` wraps each run
   * (the selection's menu: `#ifSelected`).
   */
  #colorRow(target: TargetInput, on: Guard = run): MenuItem {
    return {
      id: 'color',
      label: 'Color…',
      icon: 'palette',
      items: LayerColors.map(([color, label]) => ({
        id: `c${color}`,
        label,
        picture: { color: hex(color) },
        run: on(() => this.#run('representation.color', { target, color })),
      })),
      run() {},
    };
  }

  /** Show as…: a row per representation type, `representation.set` on the target. */
  #showAsRow(target: TargetInput, on: Guard = run): MenuItem {
    return {
      id: 'show-as',
      label: 'Show as…',
      icon: 'shapes',
      items: ShowTypes.map(([type, label]) => ({
        id: type,
        label,
        run: on(() => this.#run('representation.set', { target, type })),
      })),
      run() {},
    };
  }

  /**
   * Whether the atom under the pointer is in the selection: a right-click there opens the selection's menu (viewer ›
   * Selection › Menus). The picked atom, never the whole pick (a residue sharing one selected atom, a chain with one
   * selected residue: their Color… would color something else than what was pointed at).
   */
  holds(atom: Target): boolean {
    return holdsSelection(this.#host.plugin, atom);
  }

  /**
   * A row of the selection's menu runs only while the selection has atoms: cleared while the menu was open, it says so
   * in the log (`struct.selection.empty`, the selection's own words) rather than failing in its command.
   */
  #ifSelected: Guard = (f) => () => {
    const { plugin } = this.#host;
    const selection = plugin.models.selection;
    if (selection.summary.value.empty || selection.summary.value.count.atoms === 0) {
      plugin.models.log.write({
        text: selection.noAtoms() ?? 'The selection is empty: select something first',
        kind: 'warning',
        code: 'struct.selection.empty',
      });
      return;
    }
    void f();
  };

  /** The selection in the bar's words ("3 residues"): the selection's menu's title. */
  get label(): string {
    return this.#host.plugin.models.selection.summary.value.label;
  }

  /**
   * The selection's menu on a thing in it (viewer › Selection › Menus, context-menu §3 `inSelection`): every row acts on
   * the set (`target: 'selection'`): Focus, Color…, Show as…, Hide, then the summary's rows after its Focus.
   */
  selectionMenu(): MenuItem[] {
    const has = (id: string) => this.#host.plugin.commands.get(id) !== undefined;
    const on = this.#ifSelected;
    const [, ...rest] = this.menu();
    const rows: (MenuItem | false)[] = [
      { id: 'focus', label: 'Focus', icon: 'focus', run: on(() => this.#run('focus.set', { target: 'selection' })) },
      has('representation.color') && this.#colorRow('selection', on),
      has('representation.set') && this.#showAsRow('selection', on),
      has('representation.hide') && { id: 'hide', label: 'Hide', icon: 'eye-off', run: on(() => this.hide()) },
      ...rest,
    ];
    return rows.filter((r): r is MenuItem => !!r);
  }

  /**
   * The atom menu (right-click on an atom or residue, a long press on touch; ux-principles' matrix): Select, Add to
   * selection, Focus, Show surroundings, Color…, Show as…, Measure from here (its `atom`: the pick at the measure
   * level), Make a component, Copy address.
   */
  atomMenu(target: Target, options: { atom?: Target; copy?: (text: string) => void } = {}): MenuItem[] {
    const { atom, copy } = options;
    const has = (id: string) => this.#host.plugin.commands.get(id) !== undefined;
    const rows: (MenuItem | false)[] = [
      has('selection.set') && {
        id: 'select',
        label: 'Select',
        icon: 'mouse-pointer-click',
        command: 'selection.set',
        values: { target },
      },
      has('selection.add') && {
        id: 'add',
        label: 'Add to selection',
        icon: 'plus',
        // with nothing to add to it would be Select, the row above
        ...(this.#host.plugin.models.selection.summary.value.empty
          ? { reason: 'Nothing is selected', run: () => {} }
          : { command: 'selection.add', values: { target } }),
      },
      has('focus.set') && { id: 'focus', label: 'Focus', icon: 'focus', command: 'focus.set', values: { target } },
      has('focus.set') && {
        id: 'surroundings',
        label: 'Show surroundings',
        icon: 'locate',
        command: 'focus.set',
        values: { target, frame: false },
      },
      has('representation.color') && this.#colorRow(target),
      has('representation.set') && this.#showAsRow(target),
      has('tool.set') &&
        has('measurement.start') &&
        atom !== undefined && {
          id: 'measure',
          label: 'Measure from here',
          icon: 'ruler',
          // this atom a pick of the measurement running (its kind kept); else the tool on at its last kind, this its first
          run: () =>
            void (
              this.#host.plugin.models.tool.value?.id === 'measure'
                ? Promise.resolve({ ok: true })
                : this.#run('tool.set', { tool: 'measure' })
            ).then((r) => {
              if (r.ok) void this.#run('tool.pick', { target: atom });
            }),
        },
      has('component.add') && {
        id: 'component',
        label: 'Make a component',
        icon: 'layers',
        command: 'component.add',
        values: { target },
      },
      {
        id: 'copy',
        label: 'Copy address',
        icon: 'copy',
        separated: true,
        ...(copy ? {} : { reason: 'No clipboard here' }),
        run: () => copy?.(this.#host.plugin.targets.print(target) ?? ''),
      },
      ...(this.#host.rows?.('atom-menu', target) ?? []),
    ];
    return rows.filter((r): r is MenuItem => !!r);
  }

  /**
   * The canvas menu (right-click on empty canvas): Reset camera, Back, Select all, Clear selection, Hide (or Show)
   * legends, Screenshot.
   */
  canvasMenu(): MenuItem[] {
    const has = (id: string) => this.#host.plugin.commands.get(id) !== undefined;
    const empty = this.#host.plugin.models.selection.summary.value.empty;
    const run =
      (id: string, args: object = {}) =>
      () =>
        void this.#run(id, args);
    const rows: (MenuItem | false)[] = [
      has('camera.reset') && { id: 'reset', label: 'Reset camera', icon: 'refresh-cw', command: 'camera.reset' },
      has('camera.back') && { id: 'back', label: 'Back', icon: 'undo-2', command: 'camera.back' },
      has('selection.all') && {
        id: 'all',
        label: 'Select all',
        icon: 'scan',
        separated: true,
        command: 'selection.all',
      },
      has('selection.clear') && {
        id: 'clear',
        label: 'Clear selection',
        icon: 'square-dashed-x',
        ...(empty ? { reason: 'Nothing is selected' } : {}),
        run: run('selection.clear'),
      },
      has('view.legends') &&
        this.#host.legends !== undefined && {
          id: 'legends',
          label: this.#host.legends.value ? 'Hide legends' : 'Show legends',
          icon: 'swatch-book',
          separated: true,
          run: run('view.legends', { show: !this.#host.legends.value }),
        },
      has('view.export') && {
        id: 'screenshot',
        label: 'Screenshot',
        icon: 'image',
        separated: true,
        command: 'view.export',
      },
    ];
    return rows.filter((r): r is MenuItem => !!r);
  }

  dispose(): void {
    for (const off of this.#off.splice(0)) off();
  }
}
