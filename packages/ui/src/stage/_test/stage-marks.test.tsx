/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stage's chrome told out, its marks layer and a press on its canvas (stage §2, A marks layer).

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { type Child, flush, render } from '../../dom/index.js';
import { Stage, type StageChrome, type StageProps } from '../stage.js';
import { StageModel } from '../stage-model.js';

/** jsdom has no ResizeObserver: a stub keeping the observers by element. */
const observers = new Map<Element, Set<ResizeObserverCallback>>();
function resize(el: Element, height: number, width = 800) {
  const entry = { target: el, contentRect: { width, height } } as unknown as ResizeObserverEntry;
  for (const fn of [...(observers.get(el) ?? [])]) fn([entry], {} as ResizeObserver);
  flush();
}
beforeEach(() => {
  observers.clear();
  class Stub {
    readonly #fn: ResizeObserverCallback;
    constructor(fn: ResizeObserverCallback) {
      this.#fn = fn;
    }
    observe(el: Element) {
      let s = observers.get(el);
      if (!s) observers.set(el, (s = new Set()));
      s.add(this.#fn);
    }
    unobserve() {}
    disconnect() {
      for (const s of observers.values()) s.delete(this.#fn);
    }
  }
  vi.stubGlobal('ResizeObserver', Stub);
});

let dispose: (() => void) | undefined;
afterEach(() => {
  dispose?.();
  dispose = undefined;
  document.body.replaceChildren();
});

function mount(props: Partial<StageProps> & { extra?: Child } = {}) {
  const model = new StageModel();
  const el = document.createElement('div');
  document.body.append(el);
  dispose = render(() => <Stage model={model} canvas={<canvas data-test-canvas="" />} {...props} />, el);
  flush();
  return { model, el, q: <T extends Element = HTMLElement>(s: string) => el.querySelector<T>(s) };
}

/** The bottom row: the status slot's parent (the status a `data-status` span). */
const bottomRow = (q: (s: string) => HTMLElement | null) => q('[data-status]')!.parentElement!.parentElement!;

describe('the stage’s chrome told out', () => {
  it('its line and its bottom row, each with its edge; 0 while one draws nothing; told when it changed', () => {
    const told: StageChrome[] = [];
    const { q } = mount({ toolbar: <div data-line="">line</div>, onChrome: (c) => told.push(c) });
    resize(q('[data-msui-stage-toolbar]')!, 36);
    expect(told.at(-1)).toEqual({ top: 44, bottom: 0 });
    const n = told.length;
    resize(q('[data-msui-stage-toolbar]')!, 36);
    expect(told.length).toBe(n);
  });

  it('the bottom row’s height with its edge; a line that draws nothing takes none', () => {
    const told: StageChrome[] = [];
    const { q } = mount({ toolbar: [], status: <span data-status="">Ready</span>, onChrome: (c) => told.push(c) });
    resize(q('[data-msui-stage-toolbar]')!, 36);
    resize(bottomRow(q), 28);
    expect(told.at(-1)).toEqual({ top: 0, bottom: 36 });
  });
});
