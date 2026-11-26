/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stage panes (viewer › Layout › Stage panes; F-SHELL-17): plots beside the structure, each a card in the panel's
// place or a window floating over the canvas, opened where the person left it (the `LayoutKeeper`'s kept place, else
// `stagePane.open`). Their title bar has Pop out or Dock, and Back to the panel; one open pane shows its title only, two
// or more a strip of their names over the body (a `Segmented`, never a second tab strip), switching keeps the others
// open; closing the last one clears the list.

import { derive, State } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { Icon } from '@molstar/ui/components/icon/icon';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { domView, getScope, onCleanup, Show, type ViewRenderer } from '@molstar/ui/dom';
import type { ShellModel, ShellViewContext, ShellViewDef } from '@molstar/ui/shell/shell-model';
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
}

export class StagePanes {
  /** The panes opened (by command), in order; the one showing is the shell's card or window. */
  readonly open = new State<readonly string[]>([]);
  readonly #o: StagePanesOptions;
  readonly #ids: ReadonlySet<string>;

  constructor(options: StagePanesOptions) {
    this.#o = options;
    this.#ids = new Set(options.parts.map((p) => p.id));
  }

  isPane(id: string): boolean {
    return this.#ids.has(id);
  }

  /** Opens a pane where the person left it (floating stays floating). */
  show(id: string): void {
    if (!this.open.value.includes(id)) this.open.set([...this.open.value, id]);
    this.#o.keeper.open(id, this.#o.fallback);
  }

  /** Closes a pane; the list empties when none shows. */
  close(id: string): void {
    this.open.set(this.open.value.filter((x) => x !== id));
    this.#o.shell.close(id);
  }

  /** Forgets the open panes whenever none shows (✕ or Escape on the last one). */
  sync(): void {
    if (this.open.value.length && !this.open.value.some((id) => this.#o.keeper.shows(id))) this.open.set([]);
  }

  /** The shell's views of the panes. */
  defs(): ShellViewDef[] {
    return this.#o.parts.map((p) => ({
      id: p.id,
      title: p.label,
      icon: p.icon,
      home: 'card',
      persistent: true,
      size: { width: this.#o.box.width, height: this.#o.box.height },
      minSize: { width: 280, height: 240 },
      actions: this.#actions(p),
      render: this.#body(p),
    }));
  }

  /** The title bar: Pop out (docked) or Dock (floating), and Back to the panel (docked). */
  #actions(p: StagePanePart): ViewRenderer<ShellViewContext> {
    const run = this.#o.run;
    return domView(({ ctx }) =>
      ctx.placement === 'window' ? (
        <Button
          variant="ghost"
          size="sm"
          icon={<Icon name="panel-right" />}
          title="Dock in the panel's place"
          onClick={() => run('view.dock', { pane: p.id })}
        />
      ) : (
        <>
          <Button
            variant="ghost"
            size="sm"
            icon={<Icon name="app-window" />}
            title="Pop out over the canvas"
            onClick={() => run('view.pop-out', { pane: p.id })}
          />
          <Button
            variant="ghost"
            size="sm"
            icon={<Icon name="chevron-left" />}
            title="Back to the panel"
            onClick={() => run('view.close', { pane: p.id })}
          />
        </>
      ),
    );
  }

  /** The body: the open panes' names from two on, then the part's own view. */
  #body(p: StagePanePart): ViewRenderer<ShellViewContext> {
    const labels = new Map(this.#o.parts.map((x) => [x.id, x.label]));
    const many = derive(this.open, (ids) => (ids.length > 1 ? ids : undefined));
    return domView(({ ctx }) => {
      const host = document.createElement('div');
      const stop = p.view.mount(host, this.#o.context(ctx), getScope()!);
      onCleanup(stop);
      return (
        <>
          <Show when={many}>
            {(ids) => (
              <div class="msui-block" data-struct-pane-tabs="">
                <Segmented
                  options={ids.map((id) => ({ value: id, label: labels.get(id) ?? id }))}
                  value={p.id}
                  label="Plot"
                  onChange={(id) => this.#o.run('view.open', { view: id })}
                />
              </div>
            )}
          </Show>
          {host}
        </>
      );
    });
  }
}
