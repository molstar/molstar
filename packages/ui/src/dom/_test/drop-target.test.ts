// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { createRoot, dragHasFiles, dropTarget } from '../index.js';

// The per-element drop target (dom §6): files only, one call a gesture, the shell's drop left alone.

/** A drag event as a browser makes one (jsdom has none): its `dataTransfer` the given types, files and effect. */
function drag(type: string, types: string[] = ['Files'], files: File[] = []) {
  const e = new Event(type, { bubbles: true, cancelable: true }) as DragEvent;
  Object.defineProperty(e, 'dataTransfer', { value: { types, files, dropEffect: 'none' } });
  return e;
}

function target() {
  const el = document.createElement('div');
  const child = document.createElement('span');
  el.append(child);
  document.body.append(el);
  const dropped: File[][] = [];
  const over: boolean[] = [];
  const stop = createRoot((dispose) => {
    dropTarget(el, { onDrop: (f) => dropped.push(f), onOver: (o) => over.push(o) });
    return dispose;
  });
  return {
    el,
    child,
    dropped,
    over,
    dispose() {
      stop();
      el.remove();
    },
  };
}

describe('dropTarget', () => {
  it('reacts to a drag carrying files only', () => {
    const t = target();
    const text = drag('dragenter', ['text/plain']);
    t.el.dispatchEvent(text);
    expect(t.el.hasAttribute('data-dragging')).toBe(false);
    const over = drag('dragover', ['text/plain']);
    t.el.dispatchEvent(over);
    expect(over.defaultPrevented).toBe(false);
    const drop = drag('drop', ['text/plain']);
    t.el.dispatchEvent(drop);
    expect(drop.defaultPrevented).toBe(false);
    expect(t.dropped).toEqual([]);
    t.dispose();
  });

  it('marks the element while a drag is over it or what it holds, once however many children it crosses', () => {
    const t = target();
    t.el.dispatchEvent(drag('dragenter'));
    t.child.dispatchEvent(drag('dragenter'));
    expect(t.el.hasAttribute('data-dragging')).toBe(true);
    // leaving the element for its child is not leaving
    t.el.dispatchEvent(drag('dragleave'));
    expect(t.el.hasAttribute('data-dragging')).toBe(true);
    t.child.dispatchEvent(drag('dragleave'));
    expect(t.el.hasAttribute('data-dragging')).toBe(false);
    expect(t.over).toEqual([true, false]);
    t.dispose();
  });

  it('says copy over it and takes the drop: one call with every file, the default prevented', () => {
    const t = target();
    t.el.dispatchEvent(drag('dragenter'));
    const over = drag('dragover');
    t.child.dispatchEvent(over);
    expect(over.defaultPrevented).toBe(true);
    expect((over.dataTransfer as unknown as { dropEffect: string }).dropEffect).toBe('copy');
    const files = Array.from({ length: 10 }, (_, i) => new File(['x'], `f${i}.cif`));
    const drop = drag('drop', ['Files'], files);
    t.child.dispatchEvent(drop);
    expect(drop.defaultPrevented).toBe(true);
    expect(t.dropped).toHaveLength(1);
    expect(t.dropped[0].map((f) => f.name)).toEqual(files.map((f) => f.name));
    expect(t.el.hasAttribute('data-dragging')).toBe(false);
    t.dispose();
  });

  it('lets the drop bubble on (the shell clears its overlay), and stops with its scope', () => {
    const t = target();
    let seen = 0;
    document.body.addEventListener('drop', () => seen++, { once: true });
    t.el.dispatchEvent(drag('drop', ['Files'], [new File(['x'], 'a.cif')]));
    expect(seen).toBe(1);
    t.dispose();
    const after = drag('drop', ['Files'], [new File(['x'], 'b.cif')]);
    const el = document.createElement('div');
    el.dispatchEvent(after);
    expect(t.dropped).toHaveLength(1);
  });

  it('the innermost target takes a drop, an outer one around it does not take it again', () => {
    const outer = document.createElement('div');
    const inner = document.createElement('div');
    outer.append(inner);
    document.body.append(outer);
    const seen: string[] = [];
    const stop = createRoot((dispose) => {
      dropTarget(outer, { onDrop: () => seen.push('outer') });
      dropTarget(inner, { onDrop: () => seen.push('inner') });
      return dispose;
    });
    const file = new File(['x'], 'a.cif');
    inner.dispatchEvent(drag('drop', ['Files'], [file]));
    expect(seen).toEqual(['inner']);
    outer.dispatchEvent(drag('drop', ['Files'], [file]));
    expect(seen).toEqual(['inner', 'outer']);
    stop();
    outer.remove();
  });

  it('dragHasFiles reads the types', () => {
    expect(dragHasFiles(drag('dragover'))).toBe(true);
    expect(dragHasFiles(drag('dragover', ['text/uri-list']))).toBe(false);
    expect(dragHasFiles(new Event('dragover') as DragEvent)).toBe(false);
  });
});
