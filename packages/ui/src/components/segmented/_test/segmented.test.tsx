/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import path from 'node:path';
import { BehaviorSubject, State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { applyGeneratedSheet } from '../../../testing/sheet.js';
import { Segmented, type SegmentedOption } from '../segmented.js';
import { selectLoader } from '../select-load.js';

afterEach(() => {
  document.body.innerHTML = '';
});

const types: SegmentedOption<string>[] = [
  { value: 'cartoon', label: 'Cartoon', icon: 'cartoon' },
  { value: 'ball-and-stick', label: 'Ball & stick', icon: 'ball-and-stick' },
  { value: 'spacefill', label: 'Spacefill', icon: 'spacefill', disabled: 'Too many atoms' },
  { value: 'surface', label: 'Surface', icon: 'surface' },
];

let disposeLast: () => void = () => {};

function mount(content: () => Node) {
  const container = document.createElement('div');
  document.body.append(container);
  disposeLast = render(content, container);
  return container;
}

const key = (el: Element, k: string) => el.dispatchEvent(new KeyboardEvent('keydown', { key: k, bubbles: true }));

function setup(value: State<string> = state('ball-and-stick'), onChange = vi.fn()) {
  const container = mount(() => <Segmented label="Type" options={types} value={value} onChange={onChange} iconOnly />);
  const radios = [...container.querySelectorAll<HTMLButtonElement>('[role=radio]')];
  const checked = () => radios.map((r) => r.getAttribute('aria-checked'));
  const stops = () => radios.map((r) => r.tabIndex);
  const heading = () =>
    container.querySelector('[role=radiogroup]')!.previousElementSibling!.lastElementChild!.textContent;
  return { value, onChange, container, radios, checked, stops, heading };
}

describe('Segmented', () => {
  it('is a radio group named by its heading label; icon-only segments are named by their labels', () => {
    const { container, radios, checked, stops } = setup();
    const group = container.querySelector('[role=radiogroup]')!;
    expect(document.getElementById(group.getAttribute('aria-labelledby')!)?.textContent).toBe('Type');
    expect(radios.map((r) => r.getAttribute('aria-label'))).toEqual([
      'Cartoon',
      'Ball & stick',
      'Spacefill',
      'Surface',
    ]);
    expect(radios[0].dataset.tip).toBe('Cartoon');
    expect(radios[0].querySelector('svg')).not.toBeNull();
    expect(radios[0].textContent).toBe('');
    expect(checked()).toEqual(['false', 'true', 'false', 'false']);
    expect(stops()).toEqual([-1, 0, -1, -1]);
  });

  it('a click sets the state and tells onChange; the marks and the heading follow', () => {
    const { value, onChange, radios, checked, stops, heading } = setup();
    expect(heading()).toBe('Ball & stick');
    radios[3].click();
    expect(value.value).toBe('surface');
    expect(onChange).toHaveBeenCalledWith('surface');
    expect(checked()).toEqual(['false', 'false', 'false', 'true']);
    expect(stops()).toEqual([-1, -1, -1, 0]);
    expect(heading()).toBe('Surface');
  });

  it('the heading and the marks follow a value set from outside', () => {
    const { value, checked, heading } = setup();
    value.set('cartoon');
    flush();
    expect(heading()).toBe('Cartoon');
    expect(checked()).toEqual(['true', 'false', 'false', 'false']);
  });

  it('the arrows, Home and End move and pick, wrapping and skipping a disabled segment', () => {
    const { value, radios } = setup();
    key(radios[1], 'ArrowRight');
    expect(value.value).toBe('surface');
    expect(document.activeElement).toBe(radios[3]);
    key(radios[3], 'ArrowDown');
    expect(value.value).toBe('cartoon');
    key(radios[0], 'ArrowLeft');
    expect(value.value).toBe('surface');
    key(radios[3], 'ArrowUp');
    expect(value.value).toBe('ball-and-stick');
    key(radios[1], 'Home');
    expect(value.value).toBe('cartoon');
    key(radios[0], 'End');
    expect(value.value).toBe('surface');
  });

  it('a disabled segment is greyed, says why, and is never picked', () => {
    const { value, onChange, radios } = setup();
    expect(radios[2].getAttribute('aria-disabled')).toBe('true');
    expect(radios[2].dataset.tip).toBe('Too many atoms');
    radios[2].click();
    expect(value.value).toBe('ball-and-stick');
    expect(onChange).not.toHaveBeenCalled();
  });

  it('with no enabled segment checked, the first enabled one is the tab stop', () => {
    const { value, stops } = setup(state('spacefill'));
    expect(stops()).toEqual([0, -1, -1, -1]);
    value.set('surface');
    flush();
    expect(stops()).toEqual([-1, -1, -1, 0]);
  });

  it('a plain value is where it starts and it keeps the pick; a stream is followed, onChange updates its source', () => {
    const plain = vi.fn();
    const c1 = mount(() => <Segmented label="Type" options={types} value="cartoon" onChange={plain} />);
    const r1 = [...c1.querySelectorAll<HTMLButtonElement>('[role=radio]')];
    expect(r1[0].textContent).toBe('Cartoon');
    r1[1].click();
    expect(plain).toHaveBeenCalledWith('ball-and-stick');
    expect(r1[1].getAttribute('aria-checked')).toBe('true');

    const source = new BehaviorSubject('cartoon');
    const c2 = mount(() => (
      <Segmented aria-label="Type" options={types} value={source} onChange={(v) => source.next(v)} />
    ));
    const r2 = [...c2.querySelectorAll<HTMLButtonElement>('[role=radio]')];
    expect(c2.querySelector('[role=radiogroup]')!.getAttribute('aria-label')).toBe('Type');
    r2[3].click();
    flush();
    expect(source.value).toBe('surface');
    expect(r2[3].getAttribute('aria-checked')).toBe('true');
    expect(r2[0].getAttribute('aria-checked')).toBe('false');
  });

  it('a read-only state is not set by a pick', () => {
    const source = new State('cartoon');
    const onChange = vi.fn();
    const c = mount(() => (
      <Segmented aria-label="Type" options={types} value={source.asReadonly} onChange={onChange} />
    ));
    c.querySelectorAll<HTMLButtonElement>('[role=radio]')[3].click();
    expect(onChange).toHaveBeenCalledWith('surface');
    expect(source.value).toBe('cartoon');
  });
});

describe('Segmented in a narrow container (styles §5)', () => {
  const names = [
    { value: 'a', label: 'Alpha' },
    { value: 'b', label: 'Beta' },
    { value: 'c', label: 'Gamma' },
  ];

  const nextFrame = () => new Promise((r) => setTimeout(r, 50));

  /** A strip whose resize callbacks the test fires, the segments measured at 80px each (a line of 240). */
  function narrowable(options: { value?: State<string>; parent?: string } = {}) {
    const callbacks: ResizeObserverCallback[] = [];
    vi.stubGlobal(
      'ResizeObserver',
      class {
        constructor(fn: ResizeObserverCallback) {
          callbacks.push(fn);
        }
        observe() {}
        unobserve() {}
        disconnect() {}
      },
    );
    const value = options.value ?? state('b');
    const onChange = vi.fn();
    const container = mount(() =>
      options.parent ? (
        <div role={options.parent}>
          <Segmented label="Kind" options={names} value={value} onChange={onChange} />
        </div>
      ) : (
        <Segmented label="Kind" options={names} value={value} onChange={onChange} />
      ),
    );
    flush();
    const strip = container.querySelector<HTMLElement>('[data-strip]')!;
    const well = strip.querySelector<HTMLElement>('[role=radiogroup]')!;
    for (const c of well.querySelectorAll<HTMLElement>('[role=radio] > span'))
      c.getBoundingClientRect = () => ({ width: 80 }) as DOMRect;
    /** The well's own width; the strip's is wider by its padding (a strip in a block has 8px a side). */
    const resize = async (width: number, frame = true) => {
      Object.defineProperty(well, 'clientWidth', { configurable: true, value: width });
      Object.defineProperty(strip, 'clientWidth', { configurable: true, value: width + 16 });
      for (const fn of callbacks) fn([], {} as ResizeObserver);
      if (frame) await nextFrame();
    };
    return { container, strip, well, resize, value, onChange, dispose: disposeLast };
  }

  it('keeps the label above the strip at every width, never beside it', async () => {
    await selectLoader.load();
    const { strip, resize } = narrowable();
    for (const width of [400, 250, 100]) {
      await resize(width);
      expect(strip.firstElementChild!.textContent).toContain('Kind');
      expect(strip.firstElementChild!.querySelector('[role=radiogroup]')).toBeNull();
      expect(strip.hasAttribute('data-labelled')).toBe(true);
    }
  });

  it('is a strip while its line (three 80px segments) fits the well, a Select named by the label below it', async () => {
    await selectLoader.load();
    const { strip, well, resize, value, onChange } = narrowable();
    await resize(300);
    expect(strip.hasAttribute('data-narrow')).toBe(false);
    expect(strip.querySelector('[aria-haspopup]')).toBeNull();
    await resize(238);
    expect(strip.hasAttribute('data-narrow')).toBe(true);
    const button = strip.querySelector<HTMLButtonElement>('[aria-haspopup]')!;
    expect(button.getAttribute('aria-label')).toBe('Kind');
    expect(button.textContent).toContain('Beta');
    expect(well.parentElement).toBe(strip);
    // a pick in the select is the strip's pick
    button.click();
    flush();
    const option = [...document.querySelectorAll<HTMLElement>('[role=option]')].find((o) => o.textContent === 'Gamma')!;
    option.click();
    flush();
    expect(value.value).toBe('c');
    expect(onChange).toHaveBeenCalledWith('c');
    await resize(300);
    expect(strip.hasAttribute('data-narrow')).toBe(false);
  });

  it('reads the well’s own width, not the strip’s: its padding does not count', async () => {
    await selectLoader.load();
    const { strip, resize } = narrowable();
    // the strip is 16px wider than the well (padding): 250 against a line of 240 is a strip, 230 is not
    await resize(230);
    expect(strip.clientWidth).toBe(246);
    expect(strip.hasAttribute('data-narrow')).toBe(true);
  });

  it('decides nothing at no width: a hidden strip builds no select and starts no load', async () => {
    selectLoader.reset();
    const { strip, resize } = narrowable();
    await resize(0);
    expect(strip.hasAttribute('data-narrow')).toBe(false);
    expect(strip.querySelector('[aria-haspopup]')).toBeNull();
    expect(selectLoader.loads).toBe(0);
  });

  it('loads the select only near its width, and is narrow once it is there; not if the strip has left', async () => {
    selectLoader.reset();
    const { strip, well, resize } = narrowable();
    await resize(400);
    expect(selectLoader.loads).toBe(0);
    expect(strip.hasAttribute('data-narrow-pending')).toBe(false);
    await resize(200, false);
    // the module is on its way: the strip stays as it is, its line clipped to the well, never past its box
    expect(selectLoader.loads).toBe(1);
    expect(strip.hasAttribute('data-narrow')).toBe(false);
    expect(strip.hasAttribute('data-narrow-pending')).toBe(true);
    const remove = applyGeneratedSheet(path.resolve(import.meta.dirname, '../_generated/segmented.module.css.ts'));
    try {
      expect(getComputedStyle(well).overflow).toBe('hidden');
    } finally {
      remove();
    }
    await selectLoader.load();
    // the module there, the swap in the next frame: still clipped until it
    await Promise.resolve();
    expect(strip.hasAttribute('data-narrow')).toBe(false);
    expect(strip.hasAttribute('data-narrow-pending')).toBe(true);
    await nextFrame();
    expect(strip.hasAttribute('data-narrow')).toBe(true);
    expect(strip.hasAttribute('data-narrow-pending')).toBe(false);
    // one that left the document while the module loaded is left alone
    selectLoader.reset();
    const other = narrowable();
    await other.resize(200, false);
    other.strip.remove();
    await selectLoader.load();
    await Promise.resolve();
    await nextFrame();
    expect(other.strip.hasAttribute('data-narrow')).toBe(false);
  });

  it('swaps in the next frame, not inside the observer’s callback (the well’s height changes with it)', async () => {
    await selectLoader.load();
    const { strip, resize } = narrowable();
    await resize(100, false);
    expect(strip.hasAttribute('data-narrow')).toBe(false);
    await nextFrame();
    expect(strip.hasAttribute('data-narrow')).toBe(true);
  });

  it('moves the focus with the strip: a segment’s to the select’s button after a key press, and back', async () => {
    await selectLoader.load();
    const { strip, well, resize } = narrowable();
    await resize(300);
    const radios = [...well.querySelectorAll<HTMLButtonElement>('[role=radio]')];
    radios[1].focus();
    key(radios[1], 'ArrowRight');
    flush();
    expect(document.activeElement).toBe(radios[2]);
    await resize(100);
    expect(document.activeElement).toBe(strip.querySelector('[aria-haspopup]'));
    await resize(300);
    expect(document.activeElement).toBe(radios[2]);
  });

  it('is never a select in a toolbar (one line by its role), at any width', async () => {
    await selectLoader.load();
    const { strip, resize } = narrowable({ parent: 'toolbar' });
    expect(strip.parentElement!.getAttribute('role')).toBe('toolbar');
    await resize(100);
    expect(strip.hasAttribute('data-narrow')).toBe(false);
    expect(strip.hasAttribute('data-narrow-pending')).toBe(false);
    expect(strip.querySelector('[aria-haspopup]')).toBeNull();
  });

  it('drops a swap still waiting when the width comes back before the frame', async () => {
    await selectLoader.load();
    const { strip, resize } = narrowable();
    await resize(300);
    const radios = [...strip.querySelectorAll<HTMLButtonElement>('[role=radio]')];
    radios[0].focus();
    // narrow, then wide again, both inside one frame: nothing swaps and the focus stays where it is
    await resize(100, false);
    expect(strip.hasAttribute('data-narrow-pending')).toBe(true);
    await resize(300, false);
    // the line fits again: no longer clipped
    expect(strip.hasAttribute('data-narrow-pending')).toBe(false);
    await nextFrame();
    expect(strip.hasAttribute('data-narrow')).toBe(false);
    expect(strip.querySelector('[aria-haspopup]')).toBeNull();
    expect(document.activeElement).toBe(radios[0]);
  });

  it('leaves the focus where it moved before the frame, and a disposed or removed strip alone', async () => {
    await selectLoader.load();
    const a = narrowable();
    const other = document.createElement('input');
    document.body.append(other);
    const radio = a.strip.querySelector<HTMLButtonElement>('[role=radio]')!;
    radio.focus();
    await a.resize(100, false);
    other.focus();
    await nextFrame();
    expect(a.strip.hasAttribute('data-narrow')).toBe(true);
    expect(document.activeElement).toBe(other);
    const b = narrowable();
    await b.resize(100, false);
    b.dispose();
    await nextFrame();
    expect(b.strip.hasAttribute('data-narrow')).toBe(false);
    expect(b.strip.querySelector('[aria-haspopup]')).toBeNull();
  });

  it('tries a failed load again in the next frame, once, then at the next resize', async () => {
    selectLoader.reset();
    const load = vi.spyOn(selectLoader, 'load');
    load.mockRejectedValueOnce(new Error('network')).mockRejectedValueOnce(new Error('network'));
    const { strip, resize } = narrowable();
    await resize(100, false);
    expect(load).toHaveBeenCalledTimes(1);
    // clipped while the select may still come
    expect(strip.hasAttribute('data-narrow-pending')).toBe(true);
    await nextFrame();
    // the one retry, in the next frame
    expect(load).toHaveBeenCalledTimes(2);
    await nextFrame();
    expect(load).toHaveBeenCalledTimes(2);
    expect(strip.hasAttribute('data-narrow')).toBe(false);
    // the last retry failed: no select is coming, so the strip is no longer clipped (its focus ring whole)
    expect(strip.hasAttribute('data-narrow-pending')).toBe(false);
    // the next resize asks again (the real load now) and the strip is narrow
    load.mockRestore();
    await resize(100, false);
    await nextFrame();
    await nextFrame();
    expect(strip.hasAttribute('data-narrow')).toBe(true);
  });

  it('closes an open list when the strip returns: no list outlives its select', async () => {
    await selectLoader.load();
    const { strip, well, resize } = narrowable();
    await resize(100);
    const button = strip.querySelector<HTMLButtonElement>('[aria-haspopup]')!;
    button.click();
    flush();
    expect(document.querySelector('[role=option]')).not.toBeNull();
    await resize(300);
    flush();
    expect(strip.hasAttribute('data-narrow')).toBe(false);
    expect(document.querySelector('[role=option]')).toBeNull();
    expect(well.contains(document.activeElement)).toBe(true);
  });
});
