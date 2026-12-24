/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush, render } from '../../dom/index.js';
import { stubPointerCapture } from '../../testing/gestures.js';
import { Stage } from '../stage.js';
import { FloatingCard } from '../../components/card/floating-card.js';
import { staysWhileIdle } from '../stage-idle.js';
import { StageModel } from '../stage-model.js';

// The idle chrome (stage §2, Idle): the model's wait, and what the stage tells it. How it looks is
// `stage-idle.browser.ts`'s.

const css = readFileSync(path.resolve(import.meta.dirname, '../_generated/stage.module.css.ts'), 'utf8');

beforeAll(stubPointerCapture);
beforeEach(() => {
  vi.stubGlobal('matchMedia', () => ({ matches: false }));
  vi.useFakeTimers();
});
let disposers: (() => void)[] = [];
afterEach(() => {
  for (const d of disposers) d();
  disposers = [];
  vi.useRealTimers();
  document.body.innerHTML = '';
});

describe('StageModel.idle', () => {
  const made = () => {
    const m = new StageModel({ empty: false, idleMs: 3000 });
    disposers.push(() => m.dispose());
    return m;
  };

  it('never unless the app lets it; then after `idleMs` (a quarter more at most) with nothing; anything ends it', () => {
    const m = made();
    vi.advanceTimersByTime(60_000);
    expect(m.idle.value).toBe(false);
    m.setMayIdle(true);
    vi.advanceTimersByTime(2999);
    expect(m.idle.value).toBe(false);
    vi.advanceTimersByTime(3750 - 2999);
    expect(m.idle.value).toBe(true);
    m.activity();
    expect(m.idle.value).toBe(false);
    // moves keep it shown, one timer at a time
    for (let i = 0; i < 5; i++) {
      vi.advanceTimersByTime(2000);
      m.activity();
    }
    expect([m.idle.value, vi.getTimerCount()]).toEqual([false, 1]);
    m.setMayIdle(false);
    expect([m.idle.value, vi.getTimerCount()]).toEqual([false, 0]);
  });

  it('kept awake by what the view says as the wait ends; never under reduced motion', () => {
    const m = made();
    let awake = true;
    m.setAwake(() => awake);
    m.setMayIdle(true);
    vi.advanceTimersByTime(10_000);
    expect(m.idle.value).toBe(false);
    awake = false;
    vi.advanceTimersByTime(3750);
    expect(m.idle.value).toBe(true);
    m.setReducedMotion(true);
    expect(m.idle.value).toBe(false);
    vi.advanceTimersByTime(10_000);
    expect([m.idle.value, vi.getTimerCount()]).toEqual([false, 0]);
    m.setReducedMotion(false);
    vi.advanceTimersByTime(3750);
    expect(m.idle.value).toBe(true);
  });
});

describe('the stage idle', () => {
  function mount() {
    const model = new StageModel({ empty: false, idleMs: 2000 });
    model.setSize(900, 500);
    const box = document.createElement('div');
    document.body.append(box);
    const heard: string[] = [];
    const canvas = <canvas />;
    for (const type of ['pointerdown', 'touchstart', 'click']) canvas.addEventListener(type, () => heard.push(type));
    disposers.push(
      render(
        () => (
          <Stage
            model={model}
            canvas={canvas}
            canvasLabel="Drawing"
            toolbar={<button type="button">Tool</button>}
            lead={
              <FloatingCard title="Step" ref={staysWhileIdle}>
                <button type="button">In the card</button>
              </FloatingCard>
            }
            status={<span data-notice="">A notice</span>}
            corner={<button type="button">Corner</button>}
          />
        ),
        box,
      ),
      () => model.dispose(),
    );
    flush();
    model.setMayIdle(true);
    const root = box.querySelector<HTMLElement>('[data-msui-stage]')!;
    const idle = () => {
      vi.advanceTimersByTime(2500);
      flush();
      return root.hasAttribute('data-idle');
    };
    return { model, root, canvas, heard, idle, box };
  }
  const pointer = (type: string, pointerType = 'mouse') => {
    const e = new PointerEvent(type, { bubbles: true, cancelable: true, composed: true, pointerId: 3, buttons: 1 });
    Object.defineProperty(e, 'pointerType', { value: pointerType });
    return e;
  };

  it('a move, a key, a focus over the stage end it; the stage says it as `data-idle`', () => {
    const s = mount();
    expect(s.idle()).toBe(true);
    s.root.dispatchEvent(pointer('pointermove'));
    flush();
    expect(s.root.hasAttribute('data-idle')).toBe(false);
    expect(s.idle()).toBe(true);
    s.canvas.dispatchEvent(new KeyboardEvent('keydown', { bubbles: true, key: 'a' }));
    flush();
    expect(s.root.hasAttribute('data-idle')).toBe(false);
    expect(s.idle()).toBe(true);
    s.box.querySelector('button')!.focus();
    flush();
    expect(s.root.hasAttribute('data-idle')).toBe(false);
  });

  it('a touch that ends it does only that; a mouse press goes on', () => {
    const s = mount();
    expect(s.idle()).toBe(true);
    s.canvas.dispatchEvent(pointer('pointerdown', 'touch'));
    s.canvas.dispatchEvent(new Event('touchstart', { bubbles: true, cancelable: true }));
    window.dispatchEvent(pointer('pointerup', 'touch'));
    s.canvas.dispatchEvent(new MouseEvent('click', { bubbles: true }));
    expect([s.heard, s.root.hasAttribute('data-idle')]).toEqual([[], false]);
    vi.advanceTimersByTime(1);
    expect(s.idle()).toBe(true);
    s.canvas.dispatchEvent(pointer('pointerdown'));
    expect(s.heard).toEqual(['pointerdown']);
  });

  it('kept awake by a held press, the pointer on the chrome, a notice with an action, the keyboard’s focus in it', async () => {
    const s = mount();
    s.canvas.dispatchEvent(pointer('pointerdown'));
    expect(s.idle()).toBe(false);
    window.dispatchEvent(pointer('pointerup'));
    expect(s.idle()).toBe(true);
    s.box.querySelector('[data-msui-card] button')!.dispatchEvent(pointer('pointermove'));
    expect(s.idle()).toBe(false);
    s.canvas.dispatchEvent(pointer('pointermove'));
    expect(s.idle()).toBe(true);
    // a notice with an action comes: shown, and kept so
    s.box.querySelector('[data-notice]')!.setAttribute('data-msui-stage-awake', '');
    await Promise.resolve();
    flush();
    expect(s.root.hasAttribute('data-idle')).toBe(false);
    expect(s.idle()).toBe(false);
  });

  it('a menu open outside the chrome (opened from the canvas) keeps it awake too', () => {
    const s = mount();
    const menu = document.createElement('div');
    menu.setAttribute('role', 'menu');
    document.body.append(menu);
    expect(s.idle()).toBe(false);
    menu.remove();
    expect(s.idle()).toBe(true);
  });

  it('nothing listens while the app does not let it idle; the view gone, the model keeps none of it', () => {
    // the notices' observer, the idle view's: one that watches the awake mark (spied, not replaced: an observer made
    // meanwhile elsewhere stays a real one)
    const ours = new WeakSet<MutationObserver>();
    let made = 0;
    let gone = 0;
    const observe = MutationObserver.prototype.observe;
    const disconnect = MutationObserver.prototype.disconnect;
    vi.spyOn(MutationObserver.prototype, 'observe').mockImplementation(function (
      this: MutationObserver,
      node: Node,
      o?: MutationObserverInit,
    ) {
      if (o?.attributeFilter?.includes('data-msui-stage-awake')) {
        ours.add(this);
        made++;
      }
      observe.call(this, node, o);
    });
    vi.spyOn(MutationObserver.prototype, 'disconnect').mockImplementation(function (this: MutationObserver) {
      if (ours.has(this)) gone++;
      disconnect.call(this);
    });
    const s = mount();
    expect([made, gone]).toEqual([1, 0]);
    s.model.setMayIdle(false);
    expect([made, gone]).toEqual([1, 1]);
    s.model.setMayIdle(true);
    // a press held over the stage keeps it awake while the view is there
    s.canvas.dispatchEvent(pointer('pointerdown'));
    expect(s.idle()).toBe(false);
    for (const d of disposers.splice(0, 1)) d();
    expect(gone).toBe(2);
    // the model is the app's: it outlives the view, and the view's press no longer holds it
    vi.advanceTimersByTime(2500);
    expect(s.model.idle.value).toBe(true);
  });

  it('fades the line, the lead, the bottom row and the corner by opacity alone; a staying item stays', () => {
    const rule = /\.msui-stage-stage\[data-idle\] [^{]*\{[^}]*opacity: 0/.exec(css)?.[0] ?? '';
    for (const part of ['toolbar', 'lead', 'status', 'chips', 'row', 'tools'])
      expect(rule).toContain(`msui-stage-${part}`);
    expect(rule).toContain(':not([data-msui-stage-stays])');
    expect(css).not.toMatch(/\[data-idle\][^{]*\{[^}]*(visibility|inert|display)/);
    const s = mount();
    expect(s.box.querySelector('[data-msui-card]')!.hasAttribute('data-msui-stage-stays')).toBe(true);
  });
});
