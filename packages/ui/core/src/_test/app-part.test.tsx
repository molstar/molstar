/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { domView, flush, render, Show } from '../dom/index.js';
import { KeptFrame } from '../shell/kept-frame.js';
import { findView, setHidden, type ViewRef } from '../shell/layout.js';
import { NoPartInsets } from '../shell/part-insets.js';
import { ShellModel, type ShellViewDef } from '../shell/shell-model.js';
import type { ShellPart } from '../shell/shell-part.js';
import { ShellView } from '../shell/shell-view.js';
import { standardParts } from '../shell/standard-parts.js';

// A part an app writes (shell §2.2), as it would: outside the shell's folder, by its public files alone. A drawer: one view
// at a time slides over the content's bottom, 200 px of it, outside the layout.

interface Drawer {
  readonly open: State<ViewRef | undefined>;
}

function drawer(height = 200): ShellPart {
  return {
    id: 'drawer',
    model({ shell, forget }) {
      const open = new State<ViewRef | undefined>(undefined);
      const leave = () => {
        const ref = open.value;
        open.set(undefined);
        if (ref && !findView(shell.layout.value, ref)) forget(ref);
      };
      return {
        api: { open } satisfies Drawer,
        insets: derive(open, (o) =>
          o ? { ...NoPartInsets, over: { top: 0, right: 0, bottom: height, left: 0 } } : NoPartInsets,
        ),
        homes: { drawer: { open: (ref) => open.set(ref) } },
        draws: (ref) => open.value === ref,
        drawn: [open],
        close: (ref) => (open.value === ref ? (leave(), true) : false),
        shown: leave,
        // the drawer's view is never kept docked
        saved: (l) => (open.value && findView(l, open.value) ? setHidden(l, open.value, true) : l),
      };
    },
    view: {
      main: ({ shell, bodies }) => (
        <Show when={shell.part<Drawer>('drawer')!.open}>
          {(ref) => (
            <div data-drawer="" style={`position: absolute; inset: auto 0 0; height: ${height}px`}>
              <KeptFrame shell={shell} bodies={bodies} ref={ref} placement="stage" onClose={() => shell.close(ref)} />
            </div>
          )}
        </Show>
      ),
      escape: (shell) => {
        const { open } = shell.part<Drawer>('drawer')!;
        return { id: 'drawer', active: () => !!open.value, run: () => shell.close(open.value!, { by: 'person' }) };
      },
    },
  };
}

let cleanup = () => {};
afterEach(() => cleanup());

const view = (id: string, home?: string): ShellViewDef => ({
  id,
  title: id,
  icon: 'file',
  home,
  render: domView(() => <input aria-label={id} />),
});

describe.each([
  ['alone', []],
  ['with every part of the shell', standardParts()],
] as const)('an app’s own part, %s', (_, others) => {
  const make = () => {
    const s = new ShellModel({ parts: [...others, drawer()] });
    s.setArea(1000, 700);
    s.registerViews([view('notes', 'right'), view('console', 'drawer')]);
    return { s, open: s.part<Drawer>('drawer')!.open };
  };

  it('shows a view of its home, takes its share of the content and gives it back', () => {
    const { s, open } = make();
    expect(findView(s.layout.value, 'console')).toBeUndefined();
    s.show('console', { subject: 'a run' });
    expect(open.value).toBe('console');
    expect(s.contentRect.value.height).toBe(500);
    expect(s.contentInsets.value.bottom).toBe(200);
    expect(s.subject('console').value).toBe('a run');
    s.close('console', { by: 'person' });
    expect(open.value).toBeUndefined();
    expect(s.contentRect.value.height).toBe(700);
    expect(s.subject('console').value).toBeUndefined();
  });

  it('gives way to a docked view, owns a hold, and is not in the layout kept', () => {
    const { s, open } = make();
    const kept = s.save();
    s.show('console');
    const h = s.hold('quiet', (l) => setHidden(l, 'notes', true), { owner: 'console' });
    expect(h.active).toBe(true);
    expect(s.save()).toEqual(kept);
    s.show('notes');
    expect(open.value).toBeUndefined();
    expect(h.active).toBe(false);
  });

  it('is drawn by the shell, its view’s body kept as it docks; Escape ends it', () => {
    vi.stubGlobal('matchMedia', () => ({ matches: false, addEventListener() {}, removeEventListener() {} }));
    const { s, open } = make();
    const root = document.createElement('div');
    document.body.append(root);
    const dispose = render(() => <ShellView shell={s} main={() => 'content'} />, root);
    cleanup = () => (dispose(), root.remove());
    s.show('console');
    flush();
    const input = root.querySelector<HTMLInputElement>('[data-drawer] input')!;
    input.value = 'typed';
    s.dock('console');
    open.set(undefined);
    flush();
    expect(root.querySelector('[data-drawer]')).toBeNull();
    expect(root.querySelector('[data-group] input[aria-label="console"]')).toBe(input);
    s.close('console');
    s.show('console');
    flush();
    const again = root.querySelector<HTMLInputElement>('[data-drawer] input')!;
    again.focus();
    again.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    flush();
    expect(open.value).toBeUndefined();
    expect(document.activeElement).toBe(root.querySelector('[data-msui-shell-main]'));
  });
});
