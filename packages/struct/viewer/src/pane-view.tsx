/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stage panes' chrome (viewer › Layout › Stage panes), a chunk loaded at the first pane's open: the title bar's
// Pop out or Dock and Back to the panel, and the body (the open panes' names from two on, then the part's own view).

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { Icon } from '@molstar/ui/components/icon/icon';
import { FormGroup } from '@molstar/ui/components/params/params-form';
import { segmentedFits } from '@molstar/ui/components/segmented/fits';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { domView, getScope, onCleanup, Show, type ViewRenderer } from '@molstar/ui/dom';
import type { ShellViewContext } from '@molstar/ui/shell/shell-model';
import { mountPlace } from './places.js';
import type { StagePanePart, StructViewContext } from './spec.js';
import { Choice } from './views/field-row.js';

/** What the chrome reads of the panes: the open list, the parts' names, a command run, a part's view context. */
export interface PaneChromeHost {
  readonly open: ReadonlyState<readonly string[]>;
  readonly labels: ReadonlyMap<string, string>;
  run(id: string, args: object): void;
  context(ctx: ShellViewContext): StructViewContext;
}

/** The title bar: Pop out (docked) or Dock (floating), and Back to the panel (docked). */
export function paneActions(host: PaneChromeHost, p: StagePanePart): ViewRenderer<ShellViewContext> {
  return domView(({ ctx }) =>
    ctx.placement === 'window' ? (
      <Button
        variant="ghost"
        size="sm"
        icon={<Icon name="panel-right" />}
        title="Dock in the panel's place"
        onClick={() => host.run('view.dock', { pane: p.id })}
      />
    ) : (
      <>
        <Button
          variant="ghost"
          size="sm"
          icon={<Icon name="app-window" />}
          title="Pop out over the canvas"
          onClick={() => host.run('view.pop-out', { pane: p.id })}
        />
        <Button
          variant="ghost"
          size="sm"
          icon={<Icon name="chevron-left" />}
          title="Back to the panel"
          onClick={() => host.run('view.close', { pane: p.id })}
        />
      </>
    ),
  );
}

/** The body: the open panes' names from two on (a `Segmented`, never a second tab strip), then the part's view. */
export function paneBody(host: PaneChromeHost, p: StagePanePart): ViewRenderer<ShellViewContext> {
  const many = derive(host.open, (ids) => (ids.length > 1 ? ids : undefined));
  return domView(({ ctx }) => {
    const el = document.createElement('div');
    const context = host.context(ctx);
    const stop = mountPlace(context.plugin, p.id, p.view, el, context, getScope()!);
    onCleanup(stop);
    return (
      <>
        <Show when={many}>
          {(ids) => {
            const options = ids.map((id) => ({ value: id, label: host.labels.get(id) ?? id }));
            const open = (id: string) => host.run('view.open', { view: id });
            // a strip while the names fit, else a select (ui styles §5, when a strip fits)
            return segmentedFits(options) ? (
              <div class="msui-block" data-struct-pane-tabs="">
                <Segmented options={options} value={p.id} label="Plot" onChange={open} />
              </div>
            ) : (
              <div data-struct-pane-tabs="">
                <FormGroup>
                  <Choice
                    label="Plot"
                    options={options.map((o) => [o.value, o.label] as const)}
                    // read-only: this body's own pane while it is open; a pick runs `view.open`, whose body shows
                    // the other pane (never a local value that could say a pane is shown when the run failed)
                    value={derive(host.open, (ids) => (ids.includes(p.id) ? p.id : undefined))}
                    onChange={open}
                  />
                </FormGroup>
              </div>
            );
          }}
        </Show>
        {el}
      </>
    );
  });
}
