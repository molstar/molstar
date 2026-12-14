/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { DomHost, flush, render } from '../../../dom/index.js';
import { KeyPlatform } from '../../../commands/keys.js';
import { ListSelection } from '../../../selection/list-selection.js';
import { state } from '../../../state.js';
import { openContextMenu } from '../../context-menu/context-menu.js';
import { selectionOfOne, Tree, type TreeProps } from '../tree.js';

// The tree's selection (tree §1, selection §1): every member lit (`aria-selected`), a press and the list's keys through
// the grammar, an Escape with nothing selected handed on; one picked row is a selection of one.

interface Row {
  readonly id: string;
}

const ids = ['a', 'b', 'c', 'd', 'e'];
let mac: boolean;

beforeEach(() => {
  mac = KeyPlatform.mac;
  KeyPlatform.mac = false;
});

afterEach(() => {
  KeyPlatform.mac = mac;
  document.body.innerHTML = '';
});

function mount(extra: Partial<TreeProps<Row>> = {}, members: string[] = []) {
  const rows = state<readonly Row[]>(ids.map((id) => ({ id })));
  const selected = state<ReadonlySet<string>>(new Set(members));
  const selection = new ListSelection<string>({
    port: { value: selected, set: (keys) => selected.set(new Set(keys)), clear: () => selected.set(new Set()) },
    rows: () => rows.value.map((r) => r.id),
  });
  const outside: KeyboardEvent[] = [];
  const container = document.createElement('div');
  container.addEventListener('keydown', (e) => outside.push(e));
  document.body.append(container);
  const dispose = render(
    () => (
      <Tree
        rows={rows}
        rowKey={(r) => r.id}
        level={() => 0}
        selection={selection}
        render={(r) => ({ label: r.id })}
        aria-label="Test tree"
        {...extra}
      />
    ),
    container,
  );
  flush();
  const tree = container.querySelector<HTMLElement>('[role="tree"]')!;
  const item = (id: string) => container.querySelector<HTMLElement>(`[data-tree-key="${id}"] [role="treeitem"]`)!;
  const lit = () => ids.filter((id) => item(id).getAttribute('aria-selected') === 'true');
  const click = (id: string, init: MouseEventInit = {}) => {
    item(id).dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true, ...init }));
    flush();
  };
  const key = (id: string, init: KeyboardEventInit) => {
    const e = new KeyboardEvent('keydown', { bubbles: true, cancelable: true, ...init });
    item(id).dispatchEvent(e);
    flush();
    return e;
  };
  return { selected, selection, tree, item, lit, click, key, outside, dispose };
}

describe('Tree selection', () => {
  it('is multiselectable; each row says whether it is a member', () => {
    const t = mount({}, ['b', 'd']);
    expect(t.tree.getAttribute('aria-multiselectable')).toBe('true');
    for (const id of ids) expect(t.item(id).getAttribute('aria-selected')).toBe(String(id === 'b' || id === 'd'));
    expect(t.lit()).toEqual(['b', 'd']);
    t.dispose();
  });

  it('a click selects the row alone; Shift ranges from the anchor; Mod toggles', () => {
    const t = mount();
    t.click('b');
    expect(t.lit()).toEqual(['b']);
    t.click('d', { shiftKey: true });
    expect(t.lit()).toEqual(['b', 'c', 'd']);
    // the anchor kept: a second Shift ranges from the same row
    t.click('a', { shiftKey: true });
    expect(t.lit()).toEqual(['a', 'b']);
    t.click('e', { ctrlKey: true });
    expect(t.lit()).toEqual(['a', 'b', 'e']);
    t.click('a', { ctrlKey: true });
    expect(t.lit()).toEqual(['b', 'e']);
    t.click('c');
    expect(t.lit()).toEqual(['c']);
    t.dispose();
  });

  it('a press keeps the scroll where it began unless the focused row is out of view there (tree §1)', () => {
    const t = mount({ rowHeight: 24 });
    const box =
      t.tree.querySelector<HTMLElement>('[class*="viewport"]') ?? t.tree.closest<HTMLElement>('[class*="viewport"]');
    expect(box).not.toBeNull();
    const viewport = box as HTMLElement;
    // jsdom lays nothing out: a viewport two rows high, its scroll a plain value; a row's box by its place (`moved`:
    // a fold playing puts it elsewhere than its index says)
    let top = 0;
    const moved = new Map<string, number>();
    Object.defineProperty(viewport, 'scrollTop', { configurable: true, get: () => top, set: (v: number) => (top = v) });
    Object.defineProperty(viewport, 'clientHeight', { configurable: true, get: () => 48 });
    for (const id of ids) {
      const row = t.item(id).closest<HTMLElement>('[data-tree-key]')!;
      row.getBoundingClientRect = () => {
        const y = (moved.get(id) ?? ids.indexOf(id) * 24) - top;
        return { top: y, bottom: y + 24, height: 24, left: 0, right: 100, width: 100, x: 0, y } as DOMRect;
      };
    }
    // the press's end: its click now, its pick's frame next (the timers and the frame run by hand)
    const later: (() => void)[] = [];
    vi.spyOn(DomHost, 'setTimeout').mockImplementation((fn) => later.push(fn));
    vi.spyOn(DomHost, 'requestAnimationFrame').mockImplementation((fn) => later.push(() => fn(0)));
    const run = () => {
      while (later.length) later.shift()!();
    };
    // the browser's focus on the press scrolls its row (`scrollTo`) into view
    const press = (id: string, scrollTo: number, init: MouseEventInit = {}, on: Element = t.item(id)) => {
      on.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true }));
      top = scrollTo;
      t.item(id).focus();
      document.dispatchEvent(new PointerEvent('pointerup', { bubbles: true }));
      t.click(id, init);
    };
    press('a', 0);
    run();
    press('b', 30, { shiftKey: true });
    expect(top).toBe(0);
    expect(t.lit()).toEqual(['a', 'b']);
    // the pick scrolls a frame later: undone at the frame
    top = 30;
    run();
    expect(top).toBe(0);
    // a row out of view at the old scroll (e at 96..120, the view 0..48): the new scroll stays
    press('e', 80, { shiftKey: true });
    run();
    expect(top).toBe(80);
    // a fold playing: c's index says 48..72 (out of a 0..48 view at 0) but it is at 24..48 (in view): kept
    top = 0;
    moved.set('c', 24);
    press('c', 40);
    run();
    expect(top).toBe(0);
    // a press on the scrollbar (the viewport, no row) restores nothing: the keyboard's focus later keeps its scroll
    viewport.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true }));
    top = 60;
    t.item('d').focus();
    expect(top).toBe(60);
    document.dispatchEvent(new PointerEvent('pointerup', { bubbles: true }));
    run();
    t.dispose();
  });

  it('Mod toggles by the platform: ⌘ on a Mac, where a ⌃-press is the context menu’s', () => {
    KeyPlatform.mac = true;
    const t = mount({}, ['a']);
    t.click('c', { metaKey: true });
    expect(t.lit()).toEqual(['a', 'c']);
    t.click('e', { ctrlKey: true });
    expect(t.lit()).toEqual(['a', 'c']);
    t.dispose();
  });

  it('Mod+A selects every shown row; Escape clears, and with nothing selected goes on', () => {
    const t = mount();
    const all = t.key('c', { key: 'a', ctrlKey: true });
    expect(all.defaultPrevented).toBe(true);
    expect(t.lit()).toEqual(ids);
    const esc = t.key('c', { key: 'Escape' });
    expect(esc.defaultPrevented).toBe(true);
    expect(t.lit()).toEqual([]);
    // taken: it went no further
    expect(t.outside.map((e) => e.key)).toEqual([]);
    const again = t.key('c', { key: 'Escape' });
    expect(again.defaultPrevented).toBe(false);
    expect(t.outside.map((e) => e.key)).toEqual(['Escape']);
    t.dispose();
  });

  it('Enter and Space press the row as a click, with its modifiers', () => {
    const t = mount();
    t.key('b', { key: 'Enter' });
    expect(t.lit()).toEqual(['b']);
    t.key('d', { key: ' ', shiftKey: true });
    expect(t.lit()).toEqual(['b', 'c', 'd']);
    t.dispose();
  });

  it('the host’s own press (`onPick`) takes the place of the grammar; the keys stay the selection’s', () => {
    const pressed: string[] = [];
    const t = mount({ onPick: (r) => pressed.push(r.id) });
    t.click('b', { shiftKey: true });
    expect(pressed).toEqual(['b']);
    expect(t.lit()).toEqual([]);
    t.key('b', { key: 'a', ctrlKey: true });
    expect(t.lit()).toEqual(ids);
    t.dispose();
  });
});

describe('selectionOfOne', () => {
  it('one picked key as a selection: a click picks; the list keys are not taken; not multiselectable', () => {
    const picked = state<string | undefined>('c');
    const rows = state<readonly Row[]>(ids.map((id) => ({ id })));
    const selection = selectionOfOne(picked, {
      rows: () => rows.value.map((r) => r.id),
      pick: (k) => picked.set(k),
      unpick: () => picked.set(undefined),
    });
    const container = document.createElement('div');
    const outside: KeyboardEvent[] = [];
    container.addEventListener('keydown', (e) => outside.push(e));
    document.body.append(container);
    const dispose = render(
      () => (
        <Tree
          rows={rows}
          rowKey={(r) => r.id}
          level={() => 0}
          selection={selection}
          render={(r) => ({ label: r.id })}
        />
      ),
      container,
    );
    flush();
    const item = (id: string) => container.querySelector<HTMLElement>(`[data-tree-key="${id}"] [role="treeitem"]`)!;
    expect(container.querySelector('[role="tree"]')!.hasAttribute('aria-multiselectable')).toBe(false);
    expect(item('c').getAttribute('aria-selected')).toBe('true');
    item('a').click();
    flush();
    expect(picked.value).toBe('a');
    expect(item('a').getAttribute('aria-selected')).toBe('true');
    expect(item('c').getAttribute('aria-selected')).toBe('false');
    // Mod+A and Escape reach what handled them before, untouched; the pick stays
    const keys = [
      new KeyboardEvent('keydown', { key: 'a', ctrlKey: true, bubbles: true, cancelable: true }),
      new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }),
    ];
    for (const e of keys) item('a').dispatchEvent(e);
    flush();
    expect(keys.map((e) => e.defaultPrevented)).toEqual([false, false]);
    expect(outside).toEqual(keys);
    expect(picked.value).toBe('a');
    dispose();
  });

  it("a Shift press on a row selects no text (the browser's extend of the text selection not done); a plain one does", () => {
    const t = mount();
    const down = (id: string, init: MouseEventInit = {}) => {
      const e = new MouseEvent('mousedown', { bubbles: true, cancelable: true, ...init });
      t.item(id).querySelector('*')!.dispatchEvent(e);
      return e.defaultPrevented;
    };
    expect(down('b')).toBe(false);
    expect(down('d', { shiftKey: true })).toBe(true);
    // a control in a row keeps its own press (a field its caret and Shift selection, a button its focus)
    const field = document.createElement('input');
    t.item('c').append(field);
    const inField = new MouseEvent('mousedown', { bubbles: true, cancelable: true, shiftKey: true });
    field.dispatchEvent(inField);
    expect(inField.defaultPrevented).toBe(false);
    // a selection of one too
    t.dispose();
    const picked = state<string | undefined>(undefined);
    const one = mount({
      selection: selectionOfOne(picked, {
        rows: () => ids,
        pick: (k) => picked.set(k),
        unpick: () => picked.set(undefined),
      }),
    });
    const e = new MouseEvent('mousedown', { bubbles: true, cancelable: true, shiftKey: true });
    one.item('c').dispatchEvent(e);
    expect(e.defaultPrevented).toBe(true);
    one.dispose();
  });
});

describe('a focus a layer gives back', () => {
  const at = () => document.activeElement?.closest<HTMLElement>('[data-tree-key]')?.dataset.treeKey;

  it('stays on its row, not the last member, the layer still there or gone; Tab into the tree rings the member', () => {
    const t = mount({}, ['a']);
    const before = document.createElement('button');
    document.body.append(before);
    for (const gone of [false, true]) {
      before.focus();
      // the runtime has no Tab of its own in jsdom: the browser's is a focus from outside
      t.item('c').focus();
      flush();
      expect(at()).toBe('a');
      t.item('d').focus();
      const menu = document.createElement('div');
      menu.setAttribute('role', 'menu');
      menu.tabIndex = -1;
      document.body.append(menu);
      menu.focus();
      if (gone) menu.remove();
      t.item('d').focus();
      menu.remove();
      flush();
      expect(at()).toBe('d');
    }
    // the layer is behind it: the next one in from outside is a Tab again
    before.focus();
    t.item('d').focus();
    flush();
    expect(at()).toBe('a');
    t.dispose();
  });

  it('a real Tab rings the last member: out of a dialog that stays, and after a layer closed elsewhere', () => {
    const t = mount({}, ['a']);
    const dialog = document.createElement('div');
    dialog.setAttribute('role', 'dialog');
    const inside = document.createElement('button');
    dialog.append(inside);
    document.body.append(dialog);
    // the browser's: the key, then, its handlers done, the focus
    const tabTo = (row: string, from: Element) => {
      from.dispatchEvent(new KeyboardEvent('keydown', { key: 'Tab', bubbles: true, cancelable: true }));
      t.item(row).focus();
      flush();
    };
    inside.focus();
    tabTo('d', inside);
    expect(at()).toBe('a');
    // to the layer from a row, the layer closed with the focus lost, then a Tab from nothing
    t.item('d').focus();
    inside.focus();
    dialog.remove();
    tabTo('d', document.body);
    expect(at()).toBe('a');
    // a layer that closes on Tab gives the focus back during the key: its row
    t.item('d').focus();
    document.body.append(dialog);
    inside.focus();
    inside.addEventListener('keydown', () => t.item('d').focus());
    inside.dispatchEvent(new KeyboardEvent('keydown', { key: 'Tab', bubbles: true, cancelable: true }));
    flush();
    expect(at()).toBe('d');
    dialog.remove();
    t.dispose();
  });

  it('a row’s context menu closed by Escape leaves the focus on its row', async () => {
    const t = mount({}, ['a']);
    t.item('a').focus();
    t.item('e').focus();
    openContextMenu(t.tree.parentElement!, { x: 4, y: 4 }, [{ id: 'rename', label: 'Rename', run: () => {} }]);
    await new Promise((r) => setTimeout(r, 40));
    expect(document.activeElement?.closest('[role="menu"]')).not.toBeNull();
    document.activeElement!.dispatchEvent(
      new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }),
    );
    flush();
    expect(document.querySelector('[role="menu"]')).toBeNull();
    expect(at()).toBe('e');
    t.dispose();
  });
});
