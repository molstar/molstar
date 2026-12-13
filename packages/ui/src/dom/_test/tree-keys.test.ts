/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { DomHost } from '../host.js';
import { runInScope, ViewScope } from '../scope.js';
import { TreeNavigation } from '../tree-keys.js';

// `TreeNavigation`'s `inFrame` (dom §7): a key that lands a move is read as the row moved to's (`keyRow`), and that
// redirect never outlives the row or the move.

const host = DomHost.requestAnimationFrame;
let frames: ((t: number) => void)[] = [];
beforeEach(() => {
  frames = [];
  DomHost.requestAnimationFrame = (f) => {
    frames.push(f);
  };
});
afterEach(() => {
  DomHost.requestAnimationFrame = host;
  document.body.innerHTML = '';
});

function mount() {
  const rows = ['r0', 'r1', 'r2', 'r3'];
  const root = new ViewScope();
  const tree = document.createElement('div');
  tree.setAttribute('role', 'tree');
  document.body.append(tree);
  const nav = new TreeNavigation<string>({
    rows: () => rows,
    key: (r) => r,
    level: () => 1,
    scrollTo: () => {},
    inFrame: true,
  });
  const scopes = new Map<string, ViewScope>();
  const els = new Map<string, HTMLElement>();
  runInScope(root, () => nav.tree(tree));
  for (const r of rows) {
    const el = document.createElement('div');
    el.setAttribute('role', 'treeitem');
    tree.append(el);
    const scope = root.child();
    runInScope(scope, () => nav.row(r)(el));
    scopes.set(r, scope);
    els.set(r, el);
  }
  const send = (k: string) => {
    const e = new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true });
    (document.activeElement as HTMLElement).dispatchEvent(e);
    return e;
  };
  return { nav, tree, els, scopes, send, dispose: () => root.dispose() };
}

describe('TreeNavigation in the frame lane', () => {
  it('a key that landed a move is the row moved to’s, until that row goes', () => {
    const t = mount();
    t.nav.focusIndex(0);
    t.send('ArrowDown');
    const enter = t.send('Enter');
    expect(document.activeElement).toBe(t.els.get('r1'));
    expect(t.nav.keyRow(enter)).toBe(t.els.get('r1'));
    // the row moved to leaves: the key is read as its own target's again, and no removed element is held
    t.scopes.get('r1')!.dispose();
    t.els.get('r1')!.remove();
    expect(t.nav.keyRow(enter)).toBe(enter.target);
    expect(t.nav.keyRow(enter)).not.toBe(t.els.get('r1'));
    t.dispose();
  });

  it('a move dropped (a press) leaves no redirect behind', () => {
    const t = mount();
    t.nav.focusIndex(0);
    t.send('ArrowDown');
    const space = t.send(' ');
    expect(t.nav.keyRow(space)).toBe(t.els.get('r1'));
    t.send('ArrowDown');
    t.tree.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true }));
    expect(t.nav.keyRow(space)).toBe(space.target);
    expect(t.nav.keyRow(space)).not.toBe(t.els.get('r1'));
    t.dispose();
  });
});
