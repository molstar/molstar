/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, listen, State } from '@molstar/core/reactive';
import { domView, onCleanup } from '../../dom/index.js';
import { ShellModel, type ShellViewDef } from '../shell-model.js';
import { ShellView } from '../shell-view.js';
import { standardParts } from '../standard-parts.js';

// The Contributions stories' shells (shell §2, Contributions by state, Contributions that come and go): views whose
// order is a state; a module whose view, band and rail item come and go with it.

const body = (text: string) => domView(() => <div style="padding: 8px;">{text}</div>);

export interface OrderDemoOptions {
  readonly setup?: (shell: ShellModel, order: State<number>) => void;
  readonly height?: string;
}

/**
 * Order by state: Layers, Inspect and Notes in the right group, Inspect's order a state the toolbar moves (first, between,
 * last): its tab and rail button move, the open view, the fold and the column's width stay.
 */
export function OrderDemo(props: OrderDemoOptions = {}) {
  const order = new State(2);
  const shell = new ShellModel({ parts: standardParts(), mode: 'desktop' });
  const views: ShellViewDef[] = [
    { id: 'layers', title: 'Layers', icon: 'layers', order: 1, render: body('Layers') },
    { id: 'inspect', title: 'Inspect', icon: 'search', order, render: body('Inspect') },
    { id: 'notes', title: 'Notes', icon: 'scroll-text', order: 3, render: body('Notes') },
  ];
  shell.registerViews(views);
  shell.show('notes');
  props.setup?.(shell, order);
  const choice = (label: string, value: number) => (
    <button
      type="button"
      data-order={value}
      aria-pressed={derive(order, (o) => String(o === value))}
      onClick={() => order.set(value)}
    >
      {label}
    </button>
  );
  return (
    <div style={`display: grid; grid-template-rows: auto 1fr; height: ${props.height ?? '100%'}; min-height: 0;`}>
      <div style="display: flex; gap: 8px; align-items: center; padding: 8px;">
        <span>Inspect:</span>
        {choice('First', 0)}
        {choice('Between', 2)}
        {choice('Last', 4)}
      </div>
      <div style="position: relative; display: flex; min-height: 0; border-top: 1px solid var(--msui-line);">
        <ShellView shell={shell} main={() => <div data-app-main="">content</div>} />
      </div>
    </div>
  );
}

export interface ModuleDemoOptions {
  readonly setup?: (shell: ShellModel, loaded: State<boolean>) => void;
  readonly height?: string;
}

/**
 * A module that comes and goes: Layers always; the module's Plot view, its Ruler band (with a header) at the top and its
 * Tool rail item only while it is loaded. Unloaded, nothing of it is drawn (no greyed control); the Plot open, its
 * group shows the view before it.
 */
export function ModuleDemo(props: ModuleDemoOptions = {}) {
  const loaded = new State(false);
  const shell = new ShellModel({ parts: standardParts(), mode: 'desktop' });
  shell.registerViews([{ id: 'layers', title: 'Layers', icon: 'layers', render: body('Layers') }]);
  shell.show('layers');
  let unload: (() => void) | undefined;
  const load = (on: boolean) => {
    unload?.();
    unload = undefined;
    if (!on) return;
    const views = shell.registerViews([
      { id: 'plot', title: 'Plot', icon: 'chart-gantt', render: body('Plot') },
      {
        id: 'ruler',
        title: 'Ruler',
        icon: 'ruler',
        home: 'band',
        region: { size: 32 },
        band: { header: { subtitle: 'from the module' } },
        render: body('Ruler'),
      },
    ]);
    const items = shell.registerRailItems([
      { id: 'tool', icon: 'wrench', label: 'Tool', group: 'module', run: () => shell.show('plot') },
    ]);
    shell.show('ruler');
    unload = () => {
      views();
      items();
    };
  };
  onCleanup(listen(loaded, () => load(loaded.value)));
  onCleanup(() => unload?.());
  props.setup?.(shell, loaded);
  return (
    <div style={`display: grid; grid-template-rows: auto 1fr; height: ${props.height ?? '100%'}; min-height: 0;`}>
      <div style="display: flex; gap: 8px; align-items: center; padding: 8px;">
        <button type="button" data-module="" onClick={() => loaded.set(!loaded.value)}>
          {derive(loaded, (l) => (l ? 'Unload the module' : 'Load the module'))}
        </button>
      </div>
      <div style="position: relative; display: flex; min-height: 0; border-top: 1px solid var(--msui-line);">
        <ShellView shell={shell} main={() => <div data-app-main="">content</div>} />
      </div>
    </div>
  );
}
