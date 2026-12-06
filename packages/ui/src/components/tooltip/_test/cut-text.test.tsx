/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Cut text (styles §10, shared patterns): a row's, a caption's, a toolbar's and a selection bar's words show their whole
// text on hover only while they are cut, through the tooltip layer's one rule. jsdom lays nothing out: each case gives
// the part both its boxes (the text's width and the room it has), and the generated CSS is read to hold that the part
// clips there (one line, overflow hidden), so the given box is one the styles can draw.

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { createRoot, flush, render } from '../../../dom/index.js';
import { ViewRow } from '../../../shell/view-frame.js';
import { state } from '../../../state.js';
import { Tree } from '../../tree/tree.js';
import { installTooltips } from '../tooltip.js';

const generated = (dir: string, file: string) =>
  readFileSync(path.resolve(import.meta.dirname, '../../..', dir, '_generated', file), 'utf8');
/** The declarations of a rule in a generated module (`selector {` up to its closing brace). */
const rule = (css: string, selector: string) => {
  const at = css.indexOf(`${selector} {`);
  return at < 0 ? '' : css.slice(at, css.indexOf('}', at));
};

/** A laid-out box: the text's own width and the room the part has (px). */
function box(el: Element, text: number, room: number) {
  Object.defineProperty(el, 'scrollWidth', { configurable: true, value: Math.max(text, room) });
  Object.defineProperty(el, 'clientWidth', { configurable: true, value: room });
}

let root: HTMLElement;
let uninstall: () => void;
let disposers: (() => void)[] = [];
beforeEach(() => {
  vi.useFakeTimers();
  root = document.createElement('div');
  document.body.append(root);
  uninstall = createRoot((dispose) => {
    const off = installTooltips(root);
    return () => {
      off();
      dispose();
    };
  });
});
afterEach(() => {
  for (const d of disposers) d();
  disposers = [];
  uninstall();
  root.remove();
  vi.useRealTimers();
});

const mount = (view: () => any) => {
  const host = document.createElement('div');
  root.append(host);
  disposers.push(render(view, host));
  flush();
  return host;
};
const tip = () => root.querySelector<HTMLElement>('[role="tooltip"]')!;
const hover = (el: Element) => {
  el.dispatchEvent(new PointerEvent('pointerover', { bubbles: true }));
  vi.advanceTimersByTime(400);
};
const leave = (el: Element) => el.dispatchEvent(new PointerEvent('pointerout', { bubbles: true }));
/** The tip's text, or undefined while none shows. */
const shown = () => (tip().hidden ? undefined : tip().textContent);

describe('a row (ViewRow)', () => {
  const css = generated('shell', 'view.module.css.ts');

  it('its label and description clip on one line (the styles a cut needs)', () => {
    expect(rule(css, '.msui-shell-view-rowText')).toContain('white-space: nowrap');
    const part = rule(css, '.msui-shell-view-rowLabel, .msui-shell-view-rowDescription');
    expect(part).toContain('overflow: hidden');
    expect(part).toContain('min-width: 0');
  });

  it('shows its parts whole beside it while one is cut, none while both fit', () => {
    const host = mount(() => <ViewRow label="A long name of a thing" description="what it holds" />);
    const row = host.querySelector<HTMLElement>('[data-tip-row]')!;
    const [label, description] = row.querySelectorAll<HTMLElement>('[data-tip-part]');
    box(label, 80, 80);
    box(description, 40, 60);
    hover(label);
    expect(shown()).toBeUndefined();
    leave(label);
    box(label, 140, 80);
    hover(label);
    expect(shown()).toContain('A long name of a thing');
    expect(shown()).toContain('what it holds');
  });
});

describe("a tree's row (TreeRowView)", () => {
  it('is a ViewRow: its label and description the row tip’s parts, whole while cut', () => {
    const rows = state([{ id: 'a' }]);
    const host = mount(() => (
      <Tree
        rows={rows}
        rowKey={(r) => r.id}
        level={() => 0}
        render={() => ({ label: 'A long name of a thing', description: 'what it holds' })}
      />
    ));
    const row = host.querySelector<HTMLElement>('[role="treeitem"]')!;
    expect(row.hasAttribute('data-tip-row')).toBe(true);
    const [label, description] = row.querySelectorAll<HTMLElement>('[data-tip-part]');
    expect([label.textContent, description.textContent]).toEqual(['A long name of a thing', 'what it holds']);
    box(label, 60, 80);
    box(description, 30, 40);
    hover(label);
    expect(shown()).toBeUndefined();
    leave(label);
    box(description, 90, 40);
    hover(description);
    expect(shown()).toContain('what it holds');
  });
});

describe('an element that takes `data-tip-overflow`', () => {
  it('shows its own text only while cut', () => {
    const host = mount(() => <span data-tip-overflow="">A caption’s long value</span>);
    const el = host.firstElementChild!;
    box(el, 50, 80);
    hover(el);
    expect(shown()).toBeUndefined();
    leave(el);
    box(el, 120, 80);
    hover(el);
    expect(shown()).toBe('A caption’s long value');
  });
});
