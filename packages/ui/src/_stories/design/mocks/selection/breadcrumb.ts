/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The breadcrumb (draft M5): the path's steps as buttons, the last the current page, cut from the middle with an
// ellipsis menu when it does not fit; the full label on hover.

import { openContextMenu } from '../../../../components/context-menu/context-menu.js';
import { Css, h } from './dom.js';

export interface Step {
  readonly id: string;
  readonly label: string;
}

export interface Breadcrumb {
  readonly el: HTMLElement;
  /** Fits it again (after the width changed outside a resize observer's reach). */
  fit(): void;
  dispose(): void;
}

export function createBreadcrumb(steps: readonly Step[], go: (step: Step) => void): Breadcrumb {
  const nav = h('nav', { class: 'mk-crumbs', 'aria-label': 'Path' });
  const wrap = h('div', { class: 'mk', style: 'width: auto; display: block;' }, h('style', {}, Css), nav);

  /** Steps hidden: the middle ones, `from` .. `from + count`. */
  const build = (from: number, count: number) => {
    const out: Node[] = [];
    const sep = () => h('span', { class: 'mk-sep', 'aria-hidden': 'true' }, '›');
    steps.forEach((s, i) => {
      if (i >= from && i < from + count) {
        if (i === from) {
          out.push(
            h(
              'button',
              {
                type: 'button',
                'data-ellipsis': '',
                'aria-haspopup': 'menu',
                'aria-label': `${count} more steps`,
                title: steps
                  .slice(from, from + count)
                  .map((x) => x.label)
                  .join(' › '),
                onclick: (e: Event) => {
                  const r = (e.currentTarget as HTMLElement).getBoundingClientRect();
                  openContextMenu(
                    wrap,
                    { x: r.left, y: r.bottom + 2 },
                    steps.slice(from, from + count).map((x) => ({ id: x.id, label: x.label, run: () => go(x) })),
                  );
                },
              },
              '…',
            ),
            sep(),
          );
        }
        return;
      }
      const last = i === steps.length - 1;
      out.push(
        h(
          'button',
          { type: 'button', title: s.label, 'aria-current': last ? 'page' : undefined, onclick: () => go(s) },
          s.label,
        ),
      );
      if (!last) out.push(sep());
    });
    nav.replaceChildren(...out);
  };

  /** Cut from the middle, one step more at a time, until the line fits (the first and the last stay). */
  const fit = () => {
    build(0, 0);
    const middle = steps.length - 2;
    for (let n = 1; n <= middle && nav.scrollWidth > nav.clientWidth + 1; n++) {
      // the hidden run grows around the middle
      build(1 + Math.floor((middle - n) / 2), n);
    }
  };
  const ro = typeof ResizeObserver === 'undefined' ? undefined : new ResizeObserver(fit);
  ro?.observe(nav);
  queueMicrotask(fit);
  return { el: wrap, fit, dispose: () => ro?.disconnect() };
}
