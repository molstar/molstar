/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it } from 'vitest';
import { dismissable } from '../../components/popover/dismiss.js';
import { flush, on, render, runInScope, Show, ViewScope } from '../../dom/index.js';
import { type EscapeLadder, type EscapeRung, escapeLadder } from '../escape.js';

// The Escape ladder (shell §4): the first active rung a press, after the dismissal rule and a field's own Escape; `say`
// names the rung run; an `unfocused` rung heard at the document with the focus on nothing.

let ladder: EscapeLadder | undefined;
let dispose: (() => void) | undefined;
afterEach(() => {
  ladder?.dispose();
  ladder = undefined;
  dispose?.();
  dispose = undefined;
  document.body.innerHTML = '';
});

const key = (target: EventTarget) => {
  const e = new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true });
  target.dispatchEvent(e);
  return e;
};

function rungs() {
  const on = { draft: new State(false), tool: new State(false), selection: new State(false) };
  const list: EscapeRung[] = (['draft', 'tool', 'selection'] as const).map((id) => ({
    id,
    title: id[0]!.toUpperCase() + id.slice(1),
    active: () => on[id].value,
    run: () => on[id].set(false),
  }));
  return { on, list };
}

/** A press: what the ladder reads as the person using a UI (a pointerdown on it). */
const press = (el: Element) => el.dispatchEvent(new Event('pointerdown', { bubbles: true, composed: true }));

function mountRoot() {
  const root = document.createElement('div');
  root.tabIndex = 0;
  document.body.append(root);
  return root;
}

describe('the Escape ladder', () => {
  it('runs the first active rung per Escape and says it; none active, the key goes on', () => {
    const root = mountRoot();
    const { on, list } = rungs();
    ladder = escapeLadder(root, list);
    on.tool.set(true);
    on.selection.set(true);
    expect(key(root).defaultPrevented).toBe(true);
    expect(ladder.ran.value).toBe('tool');
    expect(ladder.say.value).toBe('Tool');
    expect(on.selection.value).toBe(true);
    key(root);
    expect(ladder.ran.value).toBe('selection');
    expect(key(root).defaultPrevented).toBe(false);
    expect(ladder.say.value).toBe('Selection');
    on.selection.set(true);
    key(root);
    // the same rung again: said again
    expect(ladder.say.value).toBe('Selection ');
  });

  it('an open menu takes the Escape first; a field that claims it keeps its own', () => {
    const root = mountRoot();
    const { on, list } = rungs();
    ladder = escapeLadder(root, list);
    on.draft.set(true);
    const open = new State(true);
    const anchor = document.createElement('button');
    root.append(anchor);
    const host = document.createElement('div');
    root.append(host);
    dispose = render(
      () => (
        <Show when={open}>
          {() => {
            let layer: HTMLElement | undefined;
            dismissable({ layer: () => layer, anchor, close: () => open.set(false) });
            return <div role="menu" ref={(el: HTMLElement) => (layer = el)} />;
          }}
        </Show>
      ),
      host,
    );
    flush();
    expect(root.querySelector('[role="menu"]')).not.toBeNull();
    key(anchor);
    flush();
    expect(root.querySelector('[role="menu"]')).toBeNull();
    expect(on.draft.value).toBe(true);
    const field = document.createElement('input');
    field.setAttribute('data-msui-escape', 'own');
    root.append(field);
    expect(key(field).defaultPrevented).toBe(false);
    expect(on.draft.value).toBe(true);
    field.removeAttribute('data-msui-escape');
    key(field);
    expect(ladder.ran.value).toBe('draft');
  });

  it('with the focus on nothing, only the ladder last used acts', () => {
    const one = mountRoot();
    const two = mountRoot();
    const a = rungs();
    const b = rungs();
    const unfocused = (list: EscapeRung[]) => [{ ...list[0]!, unfocused: true }];
    ladder = escapeLadder(one, unfocused(a.list), { unfocused: true });
    const second = escapeLadder(two, unfocused(b.list), { unfocused: true });
    try {
      a.on.draft.set(true);
      b.on.draft.set(true);
      // nothing used yet (keyboard only): no ladder takes it
      expect(key(document.body).defaultPrevented).toBe(false);
      press(one);
      expect(key(document.body).defaultPrevented).toBe(true);
      expect([a.on.draft.value, b.on.draft.value]).toEqual([false, true]);
      a.on.draft.set(true);
      press(two);
      key(document.body);
      expect([a.on.draft.value, b.on.draft.value]).toEqual([true, false]);
    } finally {
      second.dispose();
    }
  });

  it('a press or a focus on the host page clears it: nothing taken, the focus not moved', () => {
    const root = mountRoot();
    const { on, list } = rungs();
    ladder = escapeLadder(root, [{ ...list[0]!, unfocused: true }], { unfocused: true });
    on.draft.set(true);
    press(root);
    const page = document.createElement('div');
    document.body.append(page);
    press(page);
    expect(key(document.body).defaultPrevented).toBe(false);
    expect(on.draft.value).toBe(true);
    expect(document.activeElement).toBe(document.body);
    // a focus inside, then on the page: the same
    const inside = document.createElement('button');
    root.append(inside);
    inside.focus();
    const outside = document.createElement('button');
    document.body.append(outside);
    outside.focus();
    outside.blur();
    expect(key(document.body).defaultPrevented).toBe(false);
    expect(on.draft.value).toBe(true);
  });

  it('the focus left on the body after the ladder’s UI removed what had it: that ladder acts', () => {
    const root = mountRoot();
    const { on, list } = rungs();
    ladder = escapeLadder(root, [{ ...list[0]!, unfocused: true }, list[1]!], { unfocused: true });
    const field = document.createElement('input');
    root.append(field);
    field.focus();
    field.remove();
    expect(document.activeElement).toBe(document.body);
    on.draft.set(true);
    expect(key(document.body).defaultPrevented).toBe(true);
    expect(ladder.ran.value).toBe('draft');
    // the first active rung not heard unfocused: nothing runs (the order holds)
    on.draft.set(false);
    on.tool.set(true);
    expect(key(document.body).defaultPrevented).toBe(false);
    expect(on.tool.value).toBe(true);
  });

  it('a paused scope hears nothing, its root’s Escape nor the body’s', () => {
    const root = mountRoot();
    const { on: active, list } = rungs();
    const scope = new ViewScope();
    runInScope(scope, () => {
      ladder = escapeLadder(root, [{ ...list[0]!, unfocused: true }], { unfocused: true, listen: on });
    });
    active.draft.set(true);
    press(root);
    scope.setActive(false);
    expect(key(root).defaultPrevented).toBe(false);
    expect(key(document.body).defaultPrevented).toBe(false);
    expect(active.draft.value).toBe(true);
    scope.setActive(true);
    expect(key(document.body).defaultPrevented).toBe(true);
    scope.dispose();
  });
  it('a press where the ladder leaves the body’s keys (an app’s canvas) gives them away', () => {
    const root = mountRoot();
    const canvas = document.createElement('div');
    canvas.setAttribute('data-canvas', '');
    const panel = document.createElement('div');
    root.append(canvas, panel);
    const { on, list } = rungs();
    ladder = escapeLadder(root, [{ ...list[0]!, unfocused: true }], { unfocused: { leaves: '[data-canvas]' } });
    on.draft.set(true);
    press(canvas);
    expect(key(document.body).defaultPrevented).toBe(false);
    expect(on.draft.value).toBe(true);
    press(panel);
    expect(key(document.body).defaultPrevented).toBe(true);
  });
});
