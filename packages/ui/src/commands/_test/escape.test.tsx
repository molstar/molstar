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
import { flush, render, Show } from '../../dom/index.js';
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

  it('hears the document’s Escape with the focus on nothing for an unfocused rung, when its UI takes it', () => {
    const root = mountRoot();
    const { on, list } = rungs();
    let mine = true;
    ladder = escapeLadder(root, [{ ...list[0]!, unfocused: true }, list[1]!], { unfocused: () => mine });
    on.draft.set(true);
    on.tool.set(true);
    mine = false;
    expect(key(document.body).defaultPrevented).toBe(false);
    mine = true;
    expect(key(document.body).defaultPrevented).toBe(true);
    expect(ladder.ran.value).toBe('draft');
    // the first active rung is not heard unfocused: nothing runs (the order holds)
    expect(key(document.body).defaultPrevented).toBe(false);
    expect(on.tool.value).toBe(true);
    // an Escape elsewhere on the page (a focused control outside the root) is not the ladder's
    on.draft.set(true);
    const outside = document.createElement('button');
    document.body.append(outside);
    expect(key(outside).defaultPrevented).toBe(false);
  });
});
