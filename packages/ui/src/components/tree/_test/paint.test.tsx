/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import { afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { lostReleases, pointer, stubPointerCapture } from '../../../testing/gestures.js';
import { ViewRow } from '../../../shell/view-frame.js';
import { Button } from '../../button/button.js';
import { paintToggles, Tree } from '../tree.js';

// A toggle column painted by a drag (tree §6): over a tree's eyes.

beforeAll(stubPointerCapture);
afterEach(() => {
  document.body.innerHTML = '';
});

const Ids = ['r0', 'r1', 'r2', 'r3', 'r4', 'r5'];

function mount() {
  const shown = state<ReadonlySet<string>>(new Set(['r0', 'r1', 'r2', 'r3']));
  const set = vi.fn((keys: readonly string[], on: boolean) => {
    const next = new Set(shown.value);
    for (const k of keys) {
      if (on) next.add(k);
      else next.delete(k);
    }
    shown.set(next);
  });
  const presses: string[] = [];
  const container = document.createElement('div');
  document.body.append(container);
  const dispose = render(
    () => (
      <div ref={(el: HTMLElement) => paintToggles(el, { cell: '[data-eye]', valueOf: (k) => shown.value.has(k), set })}>
        <Tree
          rows={state(Ids.map((id) => ({ id })))}
          rowKey={(r) => r.id}
          level={() => 0}
          aria-label="Layers"
          render={(r) => ({
            label: r.id,
            trailing: (
              <Button
                variant="ghost"
                size="xs"
                title={`Visibility of ${r.id}`}
                data-eye=""
                pressed={derive(shown, (s) => s.has(r.id))}
                onClick={(e: MouseEvent) => {
                  e.stopPropagation();
                  presses.push(r.id);
                  set([r.id], !shown.value.has(r.id));
                }}
              />
            ),
          })}
        />
      </div>
    ),
    container,
  );
  flush();
  const eye = (id: string) => container.querySelector<HTMLElement>(`[data-tree-key="${id}"] [data-eye]`)!;
  // rows 24 px tall from y = 0 (jsdom lays nothing out)
  Ids.forEach((id, i) => {
    eye(id).getBoundingClientRect = () =>
      ({ top: i * 24, bottom: i * 24 + 24, height: 24, left: 170, right: 194, width: 24 }) as DOMRect;
  });
  const painted = () =>
    Ids.filter((id) => eye(id).hasAttribute('data-paint')).map((id) => `${id}:${eye(id).dataset.paint}`);
  const at = (i: number) => ({ x: 180, y: i * 24 + 12 });
  return { shown, set, presses, eye, painted, at, dispose };
}

describe('paintToggles over a tree’s eyes', () => {
  it('a drag down the column sets every row crossed to the pressed row’s new value, drawn as it goes, `set` once at the release', () => {
    const t = mount();
    t.eye('r1').dispatchEvent(pointer('pointerdown', t.at(1)));
    document.dispatchEvent(pointer('pointermove', t.at(2)));
    expect(t.painted()).toEqual(['r1:off', 'r2:off']);
    // a fast move skips no row: r3 and r4 are crossed on the way to r5
    document.dispatchEvent(pointer('pointermove', t.at(5)));
    expect(t.painted()).toEqual(['r1:off', 'r2:off', 'r3:off', 'r4:off', 'r5:off']);
    expect(t.set).not.toHaveBeenCalled();
    document.dispatchEvent(pointer('pointerup', t.at(5)));
    // the release's click is the drag's: no press on the cell under it
    t.eye('r5').dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true }));
    flush();
    expect(t.set).toHaveBeenCalledTimes(1);
    expect(t.set).toHaveBeenCalledWith(['r1', 'r2', 'r3', 'r4', 'r5'], false);
    expect(t.presses).toEqual([]);
    expect(t.painted()).toEqual([]);
    expect([...t.shown.value]).toEqual(['r0']);
    t.dispose();
  });

  it('upward too, from a row that is off: on, in the order crossed', () => {
    const t = mount();
    t.eye('r5').dispatchEvent(pointer('pointerdown', t.at(5)));
    document.dispatchEvent(pointer('pointermove', t.at(3)));
    expect(t.painted()).toEqual(['r3:on', 'r4:on', 'r5:on']);
    document.dispatchEvent(pointer('pointerup', t.at(3)));
    expect(t.set).toHaveBeenCalledWith(['r5', 'r4', 'r3'], true);
    t.dispose();
  });

  it('Escape during the drag puts them back: nothing set, the release’s click no press', () => {
    const t = mount();
    t.eye('r0').dispatchEvent(pointer('pointerdown', t.at(0)));
    document.dispatchEvent(pointer('pointermove', t.at(2)));
    expect(t.painted()).toHaveLength(3);
    const esc = new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true });
    t.eye('r0').dispatchEvent(esc);
    expect(esc.defaultPrevented).toBe(true);
    expect(t.painted()).toEqual([]);
    document.dispatchEvent(pointer('pointerup', t.at(0)));
    t.eye('r0').dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true }));
    flush();
    expect(t.set).not.toHaveBeenCalled();
    expect(t.presses).toEqual([]);
    t.dispose();
  });

  it('a press without a move is a press: the cell’s own click', () => {
    const t = mount();
    t.eye('r2').dispatchEvent(pointer('pointerdown', t.at(2)));
    document.dispatchEvent(pointer('pointermove', { x: 182, y: 2 * 24 + 14 }));
    document.dispatchEvent(pointer('pointerup', { x: 182, y: 2 * 24 + 14 }));
    t.eye('r2').dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true }));
    flush();
    expect(t.painted()).toEqual([]);
    expect(t.presses).toEqual(['r2']);
    expect(t.set).toHaveBeenCalledTimes(1);
    expect([...t.shown.value]).toEqual(['r0', 'r1', 'r3']);
    t.dispose();
  });

  it('lost releases leave no listener behind, and the next whole drag sets the rows (dom §6)', () => {
    const t = mount();
    const r = lostReleases({
      target: () => t.eye('r0'),
      from: t.at(0),
      to: t.at(1),
      reset: () => t.set.mockClear(),
      worked: () => t.set.mock.calls.length === 1 && t.painted().length === 0,
    });
    expect(r.grown).toBe(0);
    expect(r.worked).toBe(true);
    t.dispose();
  });
});

describe('paintToggles over a plain list of `ViewRow`s with eyes', () => {
  it('a drag down the eyes sets each row crossed, keyed by its `data-key`; `set` once at the release', () => {
    const shown = state<ReadonlySet<string>>(new Set());
    const set = vi.fn((keys: readonly string[], on: boolean) => {
      const next = new Set(shown.value);
      for (const k of keys) {
        if (on) next.add(k);
        else next.delete(k);
      }
      shown.set(next);
    });
    const container = document.createElement('div');
    document.body.append(container);
    const ids = ['x', 'y', 'z'];
    const dispose = render(
      () => (
        <div
          role="list"
          ref={(el: HTMLElement) =>
            paintToggles(el, {
              cell: '[data-eye]',
              valueOf: (k) => shown.value.has(k),
              set,
              labels: { painted: (n, on) => `${on ? 'Shown' : 'Hidden'}: ${n}` },
            })
          }
        >
          {ids.map((id) => (
            <ViewRow
              role="listitem"
              data-key={id}
              label={`Layer ${id}`}
              trailing={
                <Button
                  variant="ghost"
                  size="xs"
                  title={`Visibility of ${id}`}
                  data-eye=""
                  pressed={derive(shown, (s) => s.has(id))}
                  onClick={() => set([id], !shown.value.has(id))}
                />
              }
            />
          ))}
        </div>
      ),
      container,
    );
    flush();
    const eyes = [...container.querySelectorAll<HTMLElement>('[data-eye]')];
    eyes.forEach((eye, i) => {
      eye.getBoundingClientRect = () =>
        ({ top: i * 24, bottom: i * 24 + 24, height: 24, left: 170, right: 194, width: 24 }) as DOMRect;
    });
    eyes[0].dispatchEvent(pointer('pointerdown', { x: 180, y: 12 }));
    document.dispatchEvent(pointer('pointermove', { x: 180, y: 60 }));
    expect(eyes.map((e) => e.dataset.paint ?? '')).toEqual(['on', 'on', 'on']);
    document.dispatchEvent(pointer('pointerup', { x: 180, y: 60 }));
    flush();
    expect(set).toHaveBeenCalledTimes(1);
    expect(set).toHaveBeenCalledWith(['x', 'y', 'z'], true);
    expect(eyes.map((e) => e.getAttribute('aria-pressed'))).toEqual(['true', 'true', 'true']);
    dispose();
  });
});
