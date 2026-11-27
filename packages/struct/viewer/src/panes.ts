/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stage panes (viewer › Layout › Stage panes; F-SHELL-17): plots beside the structure, each a card in the panel's
// place or a window floating over the canvas, opened where the person left it (the `LayoutKeeper`'s kept place, else
// `stagePane.open`). Their chrome is a chunk loaded at the first open (`pane-view.tsx`). A pane whose `when` turns false
// closes, and one that does not hold cannot open; a pane leaving the open list clears the marks it owns (EC-226).

import { State } from '@molstar/core/reactive';
import type { ReadonlyState } from '@molstar/core/reactive';
import type { ViewRenderer } from '@molstar/ui/dom';
import type { ShellModel, ShellViewContext, ShellViewDef } from '@molstar/ui/shell/shell-model';
import { codedError } from '@molstar/struct-plugin';
import type { LayoutKeeper } from './layout.js';
import type { StagePanePart, StructViewContext } from './spec.js';

export interface StagePanesOptions {
  readonly shell: ShellModel;
  readonly keeper: LayoutKeeper;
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
}

type PaneChrome = typeof import('./pane-view.js');
let chrome: PaneChrome | undefined;

/** Loads the panes' chrome (once; a test or a host may load it ahead). */
export const loadPaneChrome = (): Promise<PaneChrome> => import('./pane-view.js').then((m) => (chrome = m));

/** A renderer whose code is the chunk: mounted at once when it is loaded, else once it loads (nothing if gone). */
function lazy(make: (m: PaneChrome) => ViewRenderer<ShellViewContext>): ViewRenderer<ShellViewContext> {
  return {
    mount(host, ctx, scope) {
      if (chrome) return make(chrome).mount(host, ctx, scope);
      let gone = false;
      let unmount: (() => void) | undefined;
      void loadPaneChrome().then((m) => {
        if (!gone) unmount = make(m).mount(host, ctx, scope);
      });
      return () => {
        gone = true;
        unmount?.();
      };
    },
  };
}

export class StagePanes {
  /** The panes opened (by command), in order; the one showing is the shell's card or window. */
  readonly open = new State<readonly string[]>([]);
  readonly #o: StagePanesOptions;
  readonly #ids: ReadonlySet<string>;
  readonly #when = new Map<string, ReadonlyState<boolean>>();
  readonly #subs: { unsubscribe(): void }[] = [];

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
  show(id: string): void {
    if (this.#when.get(id)?.value === false)
      throw codedError('struct.viewer.view-unavailable', `'${id}' is not available now.`, undefined, undefined, {
        view: id,
      });
    if (!this.open.value.includes(id)) this.open.set([...this.open.value, id]);
    this.#o.keeper.open(id, this.#o.fallback);
  }

  /** Closes a pane; the list empties when none shows. */
  close(id: string): void {
    this.open.set(this.open.value.filter((x) => x !== id));
    this.#o.shell.close(id);
    this.#o.unmark(id);
  }

  /** Forgets the open panes whenever none shows (✕ or Escape on the last one), and their marks. */
  sync(): void {
    const open = this.open.value;
    if (!open.length || open.some((id) => this.#o.keeper.shows(id))) return;
    this.open.set([]);
    for (const id of open) this.#o.unmark(id);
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
      home: 'card',
      persistent: true,
      size: { width: this.#o.box.width, height: this.#o.box.height },
      minSize: { width: 280, height: 240 },
      actions: lazy((m) => m.paneActions(host, p)),
      render: lazy((m) => m.paneBody(host, p)),
    }));
  }

  dispose(): void {
    for (const s of this.#subs) s.unsubscribe();
  }
}
