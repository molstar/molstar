/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it, onTestFinished, vi } from 'vitest';
import { DomHost, domView, flush } from '../../../dom/index.js';
import { FrameCounts } from '../../../dom/frame.js';
import { type Mounted, microtasks, mountShell } from '../../../shell/_test/fixture.js';
import { state } from '../../../state.js';
import { Tree } from '../tree.js';

// A row's focus (tree §1): a key moves the focus to the next row, and what follows a focus follows it: the pane it is
// in is focused and active, its window raised, a row cut short says its whole text (the tooltip's keyboard show). A
// key's move is one frame write: nothing is written before the frame, and a frame's moves land as one focus. Frames
// are run by hand (a stub `DomHost.requestAnimationFrame`).

interface Row {
  readonly id: string;
}

const host = DomHost.requestAnimationFrame;
let frames: ((t: number) => void)[] = [];
/** Runs the frames asked for, and those they ask for, then the microtasks. */
const runFrames = async () => {
  for (let i = 0; i < 10 && frames.length; i++) for (const f of frames.splice(0)) f(0);
  await microtasks();
};
let m: Mounted | undefined;
beforeEach(() => {
  frames = [];
  DomHost.requestAnimationFrame = (f) => {
    frames.push(f);
  };
});
afterEach(() => {
  m?.dispose();
  m = undefined;
  DomHost.requestAnimationFrame = host;
  document.body.innerHTML = '';
});

/** A tree of `n` rows in a view `layers`, in a window; every row's label cut (its box narrower than its text). */
async function mount(n = 30, onPick?: (row: Row) => void, trailing = false) {
  const rows = state<readonly Row[]>(Array.from({ length: n }, (_, i) => ({ id: `r${i}` })));
  const def = {
    id: 'layers',
    title: 'Layers',
    icon: 'file' as const,
    render: domView(() => (
      <Tree
        rows={rows}
        rowKey={(r) => r.id}
        level={() => 0}
        aria-label="Layers"
        onPick={onPick}
        render={(r) => ({
          label: `Item ${r.id} with a label longer than its row`,
          trailing: trailing ? (
            <button type="button" aria-label={`Act on ${r.id}`} onClick={(e: MouseEvent) => e.stopPropagation()} />
          ) : undefined,
        })}
      />
    )),
  };
  m = mountShell([{ def, probe: { mounts: 0, cleanups: 0 } }], { moves: 'all' });
  m.shell.show('layers');
  m.shell.float('layers');
  flush();
  await runFrames();
  const tree = m.root.querySelector<HTMLElement>('[role="tree"]')!;
  const item = (id: string) => tree.querySelector<HTMLElement>(`[data-tree-key="${id}"] [role="treeitem"]`)!;
  const cut = () => {
    for (const part of tree.querySelectorAll('[data-tip-part]')) {
      Object.defineProperty(part, 'scrollWidth', { configurable: true, value: 300 });
      Object.defineProperty(part, 'clientWidth', { configurable: true, value: 100 });
    }
  };
  const focused = () => document.activeElement?.closest<HTMLElement>('[data-tree-key]')?.dataset.treeKey;
  const tip = () => {
    const t = m!.root.querySelector<HTMLElement>('[role="tooltip"]');
    return t && !t.hidden ? t.textContent : undefined;
  };
  const key = async (k: string) => {
    (document.activeElement as HTMLElement).dispatchEvent(
      new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true }),
    );
    flush();
    await runFrames();
    cut();
  };
  /** A key sent to the focused element, no frame run. */
  const send = (k: string) => {
    const e = new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true });
    (document.activeElement as HTMLElement).dispatchEvent(e);
    flush();
    return e;
  };
  return { shell: m.shell, rows, tree, item, cut, focused, tip, key, send };
}

describe('a row’s focus', () => {
  it('a key moves it to the next row; the pane is focused and active, its window raised', async () => {
    const t = await mount();
    const other = await (async () => {
      // another window over it: the focus in the tree raises the tree's
      t.shell.registerViews([{ id: 'notes', title: 'Notes', icon: 'file', render: domView(() => <p>notes</p>) }]);
      t.shell.show('notes');
      t.shell.float('notes');
      flush();
      await runFrames();
      return t.shell.layout.value.windows.find((w) => w.group.views.includes('notes'))!;
    })();
    const z = () => {
      const ws = t.shell.layout.value.windows;
      return ws.find((w) => w.group.views.includes('layers'))!.z > ws.find((w) => w.group.id === other.group.id)!.z;
    };
    expect(z()).toBe(false);
    t.cut();
    t.item('r0').focus();
    flush();
    await runFrames();
    expect(t.focused()).toBe('r0');
    expect(z()).toBe(true);
    await t.key('ArrowDown');
    expect(t.focused()).toBe('r1');
    await t.key('ArrowDown');
    await t.key('ArrowDown');
    expect(t.focused()).toBe('r3');
    expect(t.item('r3').tabIndex).toBe(0);
    expect(t.item('r0').tabIndex).toBe(-1);
    expect(t.shell.paneStatus('layers').value).toMatchObject({ active: true, focused: true });
    await t.key('End');
    expect(t.focused()).toBe('r29');
    await t.key('Home');
    expect(t.focused()).toBe('r0');
  });

  it('three keys before a frame write nothing until it; the frame lands one focus, on the last row moved to', async () => {
    const t = await mount();
    t.cut();
    t.item('r0').focus();
    flush();
    await runFrames();
    const writes: MutationRecord[] = [];
    const seen = new MutationObserver((rs) => writes.push(...rs));
    seen.observe(document.body, { attributes: true, childList: true, subtree: true, characterData: true });
    onTestFinished(() => seen.disconnect());
    let focusins = 0;
    t.tree.addEventListener('focusin', () => focusins++);
    const pane = vi.spyOn(t.shell, 'setPaneFocused');
    const raise = vi.spyOn(t.shell, 'raise');
    const asked = FrameCounts.requested;
    for (let i = 0; i < 3; i++) {
      (document.activeElement as HTMLElement).dispatchEvent(
        new KeyboardEvent('keydown', { key: 'ArrowDown', bubbles: true, cancelable: true }),
      );
      flush();
    }
    await microtasks();
    writes.push(...seen.takeRecords());
    // Before the frame: the focus where it was, no attribute or node written, nothing the focus sets off called
    expect(t.focused()).toBe('r0');
    expect(writes.filter((w) => w.target !== m!.root.querySelector('[role="tooltip"]'))).toEqual([]);
    expect(focusins).toBe(0);
    expect(pane).not.toHaveBeenCalled();
    expect(FrameCounts.requested - asked).toBe(1);
    expect(frames).toHaveLength(1);
    await runFrames();
    expect(t.focused()).toBe('r3');
    expect(t.item('r3').tabIndex).toBe(0);
    expect(t.item('r0').tabIndex).toBe(-1);
    expect(focusins).toBe(1);
    expect(pane).toHaveBeenCalledTimes(1);
    expect(raise).toHaveBeenCalledTimes(1);
    // A key back up goes from the row landed on
    await t.key('ArrowUp');
    expect(t.focused()).toBe('r2');
  });

  it('a row cut short says its whole text on a key’s focus, and keeps saying it after the key', async () => {
    // jsdom matches no `:focus-visible`: the focused element is the keyboard's here
    const matches = Element.prototype.matches;
    Element.prototype.matches = function (this: Element, s: string) {
      return s === ':focus-visible' ? this === document.activeElement : matches.call(this, s);
    } as typeof matches;
    onTestFinished(() => {
      Element.prototype.matches = matches;
    });
    const t = await mount();
    t.cut();
    t.item('r0').focus();
    flush();
    await runFrames();
    await t.key('ArrowDown');
    expect(t.tip()).toBe('Item r1 with a label longer than its row');
    await t.key('ArrowDown');
    expect(t.tip()).toBe('Item r2 with a label longer than its row');
  });

  it('a key other than a move acts on the row moved to; a press before the frame drops the move', async () => {
    const picked: string[] = [];
    const t = await mount(30, (r) => picked.push(r.id));
    t.item('r0').focus();
    flush();
    await runFrames();
    const send = (k: string) =>
      (document.activeElement as HTMLElement).dispatchEvent(
        new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true }),
      );
    send('ArrowDown');
    send('ArrowDown');
    const enter = new KeyboardEvent('keydown', { key: 'Enter', bubbles: true, cancelable: true });
    (document.activeElement as HTMLElement).dispatchEvent(enter);
    flush();
    // Enter lands the move at once and is the row moved to's (its pick), not the row the focus had not left
    expect(t.focused()).toBe('r2');
    expect(picked).toEqual(['r2']);
    expect(enter.defaultPrevented).toBe(true);
    await runFrames();
    expect(t.focused()).toBe('r2');
    // A move, then a press on another row before the frame: the press's row keeps the focus
    send('ArrowDown');
    t.item('r6').dispatchEvent(new PointerEvent('pointerdown', { bubbles: true }));
    t.item('r6').focus();
    flush();
    await runFrames();
    expect(t.focused()).toBe('r6');
    // A move, then Tab before the frame: the move lands first (Tab goes on from the row moved to)
    send('ArrowUp');
    send('Tab');
    expect(t.focused()).toBe('r5');
    await runFrames();
    expect(t.focused()).toBe('r5');
  });

  it('a move survives its row made again before the frame (a new record under its key)', async () => {
    const t = await mount();
    t.item('r0').focus();
    flush();
    await runFrames();
    t.send('ArrowDown');
    // the app writes a new record for the focused row: the tree makes it again and puts the focus back on it
    t.rows.set(t.rows.value.map((r) => (r.id === 'r0' ? { id: 'r0' } : r)));
    flush();
    await microtasks();
    expect(t.focused()).toBe('r0');
    await runFrames();
    expect(t.focused()).toBe('r1');
  });

  it('a move lands on the row moved to though rows come or go above it before the frame', async () => {
    const t = await mount();
    t.item('r2').focus();
    flush();
    await runFrames();
    t.send('ArrowDown');
    // two rows above it go before the frame: the row moved to (r3) is now at index 1
    t.rows.set(t.rows.value.filter((r) => r.id !== 'r0' && r.id !== 'r1'));
    flush();
    await runFrames();
    expect(t.focused()).toBe('r3');
    t.send('ArrowDown');
    t.rows.set([{ id: 'new' }, ...t.rows.value]);
    flush();
    // a move goes on from the row moved to, wherever it now is
    t.send('ArrowDown');
    await runFrames();
    expect(t.focused()).toBe('r5');
  });

  it('a focus that leaves the tree before the frame drops the move: the frame pulls nothing back', async () => {
    const t = await mount();
    const outside = document.createElement('button');
    outside.textContent = 'Elsewhere';
    document.body.append(outside);
    t.item('r0').focus();
    flush();
    await runFrames();
    t.send('ArrowDown');
    outside.focus();
    await runFrames();
    expect(document.activeElement).toBe(outside);
    // and a blur to the page (no element takes it)
    t.item('r4').focus();
    flush();
    await runFrames();
    t.send('ArrowDown');
    (document.activeElement as HTMLElement).blur();
    await runFrames();
    expect(document.activeElement).toBe(document.body);
  });

  it('a key that lands a move reaches every listener once, and acts on the row moved to', async () => {
    const picked: string[] = [];
    const t = await mount(30, (r) => picked.push(r.id));
    t.item('r0').focus();
    flush();
    await runFrames();
    const seen: string[] = [];
    const capture = (e: KeyboardEvent) => seen.push(`capture ${e.key}`);
    const bubble = (e: KeyboardEvent) => seen.push(`bubble ${e.key}`);
    document.addEventListener('keydown', capture, true);
    document.addEventListener('keydown', bubble);
    onTestFinished(() => {
      document.removeEventListener('keydown', capture, true);
      document.removeEventListener('keydown', bubble);
    });
    t.send('ArrowDown');
    t.send('ArrowDown');
    seen.length = 0;
    const enter = t.send('Enter');
    expect(seen).toEqual(['capture Enter', 'bubble Enter']);
    expect(picked).toEqual(['r2']);
    expect(enter.defaultPrevented).toBe(true);
    expect(t.focused()).toBe('r2');
    // Space too (the row's pick, without `onShowHide`), once
    t.send('ArrowDown');
    seen.length = 0;
    t.send(' ');
    expect(seen).toEqual(['capture  ', 'bubble  ']);
    expect(picked).toEqual(['r2', 'r3']);
  });

  it('the app’s focus on a control in the row before the frame drops the move: the control keeps it', async () => {
    const t = await mount(30, undefined, true);
    t.item('r0').focus();
    flush();
    await runFrames();
    t.send('ArrowDown');
    const act = t.item('r0').querySelector<HTMLElement>('[aria-label="Act on r0"]')!;
    act.focus();
    flush();
    await runFrames();
    expect(document.activeElement).toBe(act);
  });

  it('the tree moving its focused row in the DOM (Chrome blurs it) keeps a pending move', async () => {
    const t = await mount();
    t.item('r2').focus();
    flush();
    await runFrames();
    // Chrome sends `blur` and a `focusout` with no related target when it moves a focused element: as it does here
    const insert = Node.prototype.insertBefore;
    const append = Element.prototype.append;
    const blurIfFocused = (n: unknown) => {
      const a = document.activeElement;
      if (n instanceof Node && a && n.contains(a)) {
        a.dispatchEvent(new FocusEvent('blur', { relatedTarget: null }));
        a.dispatchEvent(new FocusEvent('focusout', { bubbles: true, relatedTarget: null }));
      }
    };
    Node.prototype.insertBefore = function <T extends Node>(this: Node, n: T, ref: Node | null): T {
      blurIfFocused(n);
      return insert.call(this, n, ref) as T;
    };
    Element.prototype.append = function (this: Element, ...ns: (Node | string)[]) {
      for (const n of ns) blurIfFocused(n);
      return append.apply(this, ns);
    };
    onTestFinished(() => {
      Node.prototype.insertBefore = insert;
      Element.prototype.append = append;
    });
    t.send('ArrowDown');
    // r1 and r2 swap places: the tree puts r2's element in screen order (a move of the focused row)
    const v = t.rows.value;
    t.rows.set([v[0], v[2], v[1], ...v.slice(3)]);
    flush();
    await runFrames();
    expect(t.focused()).toBe('r3');
  });
});
