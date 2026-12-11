/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { domView } from '../../dom/index.js';
import { ShellModel, type ShellViewDef } from '../shell-model.js';
import { ShellView } from '../shell-view.js';

// The Contributions stories' shells (shell §2, Contributions by state): views whose order is a state.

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
  const shell = new ShellModel({ mode: 'desktop' });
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
