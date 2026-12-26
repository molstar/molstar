/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection's chrome over the canvas, with no DOM (viewer › Selection › Bar, menus): the selection bar (its words
// focus it, Clear, Color, Show as, Hide, the selection's menu on ⋯), "Selection cleared" with Restore in its place after
// a clear (a toast, its time held on hover and focus), the tool's hint while a tool is on. The canvas's menus are
// `stage-menus.ts`'s. Every entry runs its command; the views draw.

import { DefaultPieces } from '../../pieces.js';
import { leadsTo } from '../leads.js';
import { derive, listen, type ReadonlyState, State } from '@molstar/core/reactive';
import type { MenuItem } from '@molstar/ui/components/context-menu/context-menu';
import type { StageTool } from '@molstar/ui/stage/stage';
import { noAtomsReason, type StructPlugin } from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import { keptRows, type MenuRow, SelectionView, type StageMenuHost, StageMenuRows, type Watch } from './stage-menus.js';
import { toolOf } from './tool-of.js';

/** What the bar reads of the selection's summary. */
export type SelectionSummaryLike = StructPlugin['models']['selection']['summary']['value'];

/** What the bar shows: the selection's actions, Restore after a clear, or nothing. */
export type BarState = { readonly kind: 'bar'; readonly label: string } | { readonly kind: 'restore' } | undefined;

export interface SelectionBarHost extends StageMenuHost {
  /** How long Restore stays after a clear (ms; `viewerSpec.restoreMs`). */
  readonly restoreMs?: number;
  /** The timers and their clock (`now`, ms), one pair: a test's fake timers come with their own clock. */
  readonly timers?: {
    setTimeout(fn: () => void, ms: number): unknown;
    clearTimeout(id: unknown): void;
    now?(): number;
  };
}

/** What the bar presses: its words' action, its buttons. */
export interface BarPresses {
  readonly focus?: MenuItem;
  readonly buttons: readonly MenuItem[];
}

/** How long after a run ended its occurrence may be heard (ms). */
const ToldWithin = 100;

export class SelectionBarModel {
  readonly #host: SelectionBarHost;
  /** The canvas's menus over the same host. */
  readonly menus: StageMenuRows;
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
    this.menus = new StageMenuRows(host);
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
    let emptied: number | undefined;
    const s = summary.subscribe((v) => {
      const has = !v.empty;
      if (had && !has && plugin.models.selection.previous.value.length) emptied = performance.now();
      else if (has) {
        emptied = undefined;
        this.#restore.set(false);
      }
      had = has;
    });
    // a clear of a selection: Restore in the bar's place for a while (A5); a new selection ends it. As the run that
    // cleared it ends, and none after a quiet one (a double click's second click, taking back what its first toggled)
    const ran = plugin.events.command.subscribe((e) => {
      if (emptied === undefined || e.within !== undefined) return;
      // cleared before this run (by no command): not its to say
      const before = emptied < performance.now() - e.durationMs - ToldWithin;
      emptied = undefined;
      if (e.quiet || before) return;
      this.#restore.set(true);
      this.#held = false;
      this.#startRestore(this.restoreMs);
    });
    this.#off.push(
      () => s.unsubscribe(),
      () => ran.unsubscribe(),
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
    this.tool = derive(toolOf(plugin), (t) =>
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

  #kept(rows: readonly MenuRow[], watch?: Watch): MenuItem[] {
    return keptRows(this.#host, 'core.selection', rows, 'selection', watch);
  }

  /** Hides the selected atoms: a drawn bar's own call (`FrameModels`); this bar's button names the command. */
  hide = () => this.#run('representation.hide', { target: 'selection' });
  /** Color: the Selection panel at its Color section (the one exception to the command-menu rule). */
  color = () => this.#run('view.show-section', { view: SelectionView, section: 'color' });
  /** Show as: the Selection panel at its Show as card (as Color opens Color's), not the command menu. */
  showAs = () => this.#run('view.show-section', { view: SelectionView, section: 'show-as' });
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
    const t = toolOf(this.#host.plugin).value;
    if (t?.modes) return this.#run('tool.set', { tool: t.id, args: { ...t.args, [t.modes.arg]: value } });
    return undefined;
  };

  /**
   * What the bar presses, now and as it changes: its words' action (Focus) and its buttons, each `when` asked again as
   * the selection changes and as a state it gave does, until `stop`.
   */
  presses(): { readonly state: ReadonlyState<BarPresses>; stop(): void } {
    const off: (() => void)[] = [];
    const read = (): BarPresses => {
      for (const f of off.splice(0)) f();
      const watch: Watch = (s) => off.push(listen(s, () => out.set(read())));
      return { focus: this.focusRow(watch), buttons: this.buttons(watch) };
    };
    const out = new State<BarPresses>({ buttons: [] });
    out.set(read());
    const summary = listen(this.summary, () => out.set(read()));
    return {
      state: out.asReadonly,
      stop() {
        summary();
        for (const f of off.splice(0)) f();
      },
    };
  }

  /** What a host changes of the bar's words' press (Focus), `{}` nothing; undefined where there is none. */
  get wordsPress(): { readonly label?: string } | undefined {
    const { pieces = DefaultPieces } = this.#host;
    if (pieces.out('core.selection.focus')) return undefined;
    const own = pieces.of('core.selection.focus');
    return own?.run || this.focusRow() ? (own ?? {}) : undefined;
  }

  /** The action of the bar's words, Focus: none where it is left out, a host's own press in its place. */
  focusRow(watch?: Watch): MenuItem | undefined {
    const row: MenuItem = { id: 'focus', label: 'Focus', icon: 'focus', run: () => void this.focus() };
    return this.#kept([['focus.set', row]], watch)[0];
  }

  /** The bar's own buttons, by action: those that are there. */
  buttons(watch?: Watch): MenuItem[] {
    const { plugin } = this.#host;
    const leads = (section: string) => leadsTo(plugin, SelectionView, section);
    // a click on the canvas focuses while it is on Interact: the way to go on selecting is here
    const { mode } = plugin.models.selection;
    watch?.(mode);
    // a panel mounted or taken away: what its Color and Show as lead to
    const { whenChanged } = plugin.commands.get('view.open') ?? {};
    if (whenChanged) watch?.(whenChanged);
    return this.#kept(
      [
        [leads('color'), { id: 'color', icon: 'palette', label: 'Color', run: () => void this.color() }],
        [leads('show-as'), { id: 'show-as', icon: 'shapes', label: 'Show as', run: () => void this.showAs() }],
        {
          id: 'hide',
          icon: 'eye-off',
          label: 'Hide',
          command: 'representation.hide',
          values: { target: 'selection' },
        },
        mode.value === 'interact' && [
          'selection.set-mode',
          {
            id: 'mode',
            icon: 'mouse-pointer-click',
            label: 'Select mode',
            run: () => void this.#run('selection.set-mode', { mode: 'select' }),
          },
        ],
      ],
      watch,
    );
  }

  /** The bar's ⋯: Focus, then what the selection's menu has after its own rows (`StageMenuRows.sections`). */
  menu(): MenuItem[] {
    const focus: MenuRow = {
      id: 'focus',
      label: 'Focus',
      icon: 'focus',
      command: 'focus.set',
      values: { target: 'selection' },
    };
    return [...this.#kept([focus]), ...this.menus.sections()];
  }

  dispose(): void {
    for (const off of this.#off.splice(0)) off();
  }
}
