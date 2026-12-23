/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stage panes (viewer › Layout › Stage panes; F-SHELL-17): plots beside the structure, each docked in the panel
// as every side panel (an on-demand view, shell §2: on the rail while open, ✕ back to the panel it was opened over) or
// a window floating over the canvas, opened where the person left it (the shell's: ui shell §2, A place kept), else at
// `stagePane.open`. Their chrome is a chunk loaded at the first open (`pane-view.tsx`). A pane whose `when` turns false
// closes, and one that does not hold cannot open; a pane leaving the open list clears the marks it owns (EC-226).

import { State } from '@molstar/core/reactive';
import type { ReadonlyState } from '@molstar/core/reactive';
import type { ViewRenderer } from '@molstar/ui/dom';
import type { ActOptions, ShellModel, ShellViewContext, ShellViewDef } from '@molstar/ui/shell/shell-model';
import { codedError } from '@molstar/struct-plugin';
import { findView } from '@molstar/ui/shell/layout';
import { lazyView } from '@molstar/ui/shell/view-frame';
import type { StagePanePart, StructViewContext } from './spec.js';

export interface StagePanesOptions {
  readonly shell: ShellModel;
  readonly parts: readonly StagePanePart[];
  /** `stagePane.open`: where a pane with no kept place opens. */
  readonly fallback: 'panel' | 'floating';
  readonly box: { readonly width: number; readonly height: number };
  /** A command, as the person runs it. */
  run(id: string, args: object): void;
  /** The part's view context (the shell's, with the plugin and the viewer). */
  context(ctx: ShellViewContext): StructViewContext;
  /** The part's `when`, given the viewer; none: always. */
  when(part: StagePanePart): ReadonlyState<boolean> | undefined;
  /** Clears the marks a pane owns (`highlight.unmark` with its id as the owner), when it has any. */
  unmark(id: string): void;
  /** Their place among the rail's views (after the tabs). */
  readonly order?: number;
}

type PaneChrome = typeof import('./pane-view.js');
let chrome: PaneChrome | undefined;

/** Loads the panes' chrome (once; a test or a host may load it ahead). */
export const loadPaneChrome = (): Promise<PaneChrome> => import('./pane-view.js').then((m) => (chrome = m));

/** A renderer whose code is the chunk: mounted at once when it is loaded, else once it loads (`lazyView`). */
function lazy(make: (m: PaneChrome) => ViewRenderer<ShellViewContext>): ViewRenderer<ShellViewContext> {
  const later = lazyView(() => loadPaneChrome().then(make), { what: 'The plot' });
  return { mount: (host, ctx, scope) => (chrome ? make(chrome) : later).mount(host, ctx, scope) };
}

export class StagePanes {
  /** The panes opened (by command), in order; each docked (on the rail) or in a window. */
  readonly open = new State<readonly string[]>([]);
  readonly #o: StagePanesOptions;
  readonly #ids: ReadonlySet<string>;
  readonly #when = new Map<string, ReadonlyState<boolean>>();
  readonly #subs: { unsubscribe(): void }[] = [];
  /** The panes showing at the last sync. */
  #shown = new Set<string>();

  constructor(options: StagePanesOptions) {
    this.#o = options;
    this.#ids = new Set(options.parts.map((p) => p.id));
    for (const p of options.parts) {
      const w = options.when(p);
      if (!w) continue;
      this.#when.set(p.id, w);
      // closed when its `when` turns false (viewer › Layout › Stage panes)
      this.#subs.push(w.subscribe((on) => !on && this.open.value.includes(p.id) && this.close(p.id)));
    }
  }

  isPane(id: string): boolean {
    return this.#ids.has(id);
  }

  /** Opens a pane where the person left it (floating stays floating); one whose `when` does not hold fails. */
  show(id: string, act?: ActOptions): void {
    if (this.#when.get(id)?.value === false)
      throw codedError('struct.viewer.view-unavailable', `'${id}' is not available now.`, undefined, undefined, {
        view: id,
      });
    if (!this.open.value.includes(id)) this.open.set([...this.open.value, id]);
    this.#o.shell.show(id, act);
    this.sync();
  }

  /** Floats a pane over the canvas: at its last box, else in a free corner (ui shell §2, Window geometry). */
  popOut(id: string, act?: ActOptions): void {
    // refused (it floats already): shown there
    if (this.#o.shell.float(id, undefined, act)) this.#o.shell.show(id, act);
  }

  /** Docks a pane in the panel's place, shown there: one act, its readers told once. */
  dock(id: string, act?: ActOptions): void {
    const { shell } = this.#o;
    shell.act(act ?? {}, () => {
      shell.dock(id, undefined, act);
      shell.show(id, act);
    });
  }

  /** Whether a pane is open now: placed and not hidden. One a hold hides for a while is open: it comes back. */
  #shows(id: string): boolean {
    const l = this.#o.shell.unheld;
    return !!findView(l, id) && !l.hidden.includes(id);
  }

  /** Closes a pane; the list empties when none shows. */
  close(id: string, act?: ActOptions): void {
    this.open.set(this.open.value.filter((x) => x !== id));
    this.#o.shell.close(id, act);
    this.#o.unmark(id);
  }

  /**
   * Follows what the shell shows (✕, Escape, a window closed): a pane that stopped showing (hidden, its window closed)
   * leaves the open list with its marks; none showing empties the list (EC-226). Another panel shown over a docked pane
   * leaves it open (on the rail). Asked once an act of the shell's (`ShellModel.onChange`): a move's own steps are no close.
   */
  sync(): void {
    const open = this.open.value;
    const now = new Set(open.filter((id) => this.#shows(id)));
    const gone = now.size === 0 ? open : open.filter((id) => this.#shown.has(id) && !now.has(id));
    this.#shown = now;
    if (!gone.length) return;
    this.open.set(open.filter((id) => !gone.includes(id)));
    for (const id of gone) this.#o.unmark(id);
  }

  /** The shell's views of the panes; their chrome loads at the first open. */
  defs(): ShellViewDef[] {
    const host = {
      open: this.open,
      labels: new Map(this.#o.parts.map((x) => [x.id, x.label])),
      run: this.#o.run,
      context: this.#o.context,
    };
    return this.#o.parts.map((p) => ({
      id: p.id,
      title: p.label,
      icon: p.icon,
      // docked in the panel as every side panel, hidden until opened (viewer › Layout › Stage panes)
      onDemand: true,
      ...(this.#o.fallback === 'floating' ? { home: 'float' } : {}),
      order: this.#o.order,
      size: { width: this.#o.box.width, height: this.#o.box.height },
      minSize: { width: 280, height: 240 },
      actions: lazy((m) => m.paneActions(host, p)),
      render: lazy((m) => m.paneBody(host, p)),
    }));
  }

  /** Stops following the `when`s; the open panes' marks go with the viewer. */
  dispose(): void {
    for (const s of this.#subs) s.unsubscribe();
    for (const id of this.open.value) this.#o.unmark(id);
    this.open.set([]);
  }
}
