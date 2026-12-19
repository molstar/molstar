// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The quick allocation tier (`test:perf`) of the drop target (dom §6): a drag held over an element, one event after
// another, allocates nothing. The events are made once; each step runs the element's own listeners on them (jsdom's
// dispatch allocates by itself: the case measures the target's handlers, not the DOM's). With its positive control.

import { quickCase } from '@molstar/test-harness/quick';
import { expect, it } from 'vitest';
import { createRoot, dropTarget } from '../index.js';

it('dragOver', ({ task }) => {
  const el = document.createElement('div');
  document.body.append(el);
  let taken = 0;
  const listeners = new Map<string, EventListener>();
  el.addEventListener = ((type: string, fn: EventListener) => void listeners.set(type, fn)) as never;
  createRoot(() => {
    dropTarget(el, { onDrop: () => taken++ });
  });
  const dataTransfer = { types: ['Files'], files: [], dropEffect: 'none' };
  const make = (type: string) => {
    const e = new Event(type, { bubbles: true, cancelable: true }) as DragEvent;
    Object.defineProperty(e, 'dataTransfer', { value: dataTransfer });
    return e;
  };
  const enter = make('dragenter');
  const over = make('dragover');
  const dragenter = listeners.get('dragenter')!;
  const dragover = listeners.get('dragover')!;
  dragenter(enter);
  quickCase(task, 'drop target: dragOver', () => {
    dragover(over);
  });
  expect(taken).toBe(0);
  expect(over.defaultPrevented).toBe(true);
});
