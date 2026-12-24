/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { DomHost, flush, render } from '../../dom/index.js';
import { relayHover } from '../../components/hover-label/hover-label.js';
import { Stage } from '../stage.js';
import { StageModel } from '../stage-model.js';

// The hover relay (hover-label §2): the pointer over an element outside the stage drives the stage's hover label as a hover
// source inside it does, at most once a frame; disposal removes its listeners.

const host = DomHost.requestAnimationFrame;
let queue: ((t: number) => void)[] = [];
let now = 0;
const frame = () => {
  now += 16;
  const run = queue;
  queue = [];
  for (const f of run) f(now);
};

beforeEach(() => {
  vi.stubGlobal('matchMedia', () => ({ matches: false }));
  DomHost.requestAnimationFrame = (f) => {
    queue.push(f);
  };
});

let disposers: (() => void)[] = [];
afterEach(() => {
  for (const d of disposers) d();
  disposers = [];
  document.body.innerHTML = '';
  for (let i = 0; i < 10 && queue.length; i++) frame();
  DomHost.requestAnimationFrame = host;
  queue = [];
});

async function mount() {
  const model = new StageModel({ empty: false, hoverPlacement: 'corner' });
  const band = document.createElement('div');
  band.setAttribute('data-band', '');
  document.body.append(band);
  const container = document.createElement('div');
  document.body.append(container);
  disposers.push(render(() => <Stage model={model} canvas={<div />} corner={<span>tools</span>} />, container));
  disposers.push(() => model.dispose());
  flush();
  // the label's listeners attach once it is in the page
  await Promise.resolve();
  const root = container.querySelector<HTMLElement>('[data-msui-stage]')!;
  const label = root.querySelector<HTMLElement>('[data-placement="corner"]')!;
  const moves: PointerEvent[] = [];
  root.addEventListener('pointermove', (e) => moves.push(e as PointerEvent));
  return { model, band, root, label, moves };
}

const move = (el: Element, x: number, y: number) =>
  el.dispatchEvent(new MouseEvent('pointermove', { bubbles: true, clientX: x, clientY: y }));
const shown = (label: HTMLElement) => !label.hasAttribute('aria-hidden');

describe('relayHover', () => {
  it('drives the stage’s hover label from outside it, at most once a frame (the last move)', async () => {
    const { model, band, root, label, moves } = await mount();
    model.setHover(['Hovered thing']);
    flush();
    disposers.push(relayHover(band, root));
    move(band, 10, 20);
    move(band, 11, 21);
    move(band, 12, 22);
    expect(moves).toHaveLength(0);
    expect(shown(label)).toBe(false);
    frame();
    expect(moves).toHaveLength(1);
    expect([moves[0].clientX, moves[0].clientY]).toEqual([12, 22]);
    // as a hover source inside the stage: the label shows
    expect((moves[0].target as Element).hasAttribute('data-msui-hover-source')).toBe(true);
    expect(shown(label)).toBe(true);
    // no move, no frame's event
    frame();
    expect(moves).toHaveLength(1);
  });

  it('relays the pointer leaving at once: the label goes as it does for the stage’s own leave', async () => {
    const { model, band, root, label } = await mount();
    model.setHover(['Hovered thing']);
    flush();
    disposers.push(relayHover(band, root));
    move(band, 10, 20);
    frame();
    expect(shown(label)).toBe(true);
    band.dispatchEvent(new MouseEvent('pointerleave'));
    // the label waits a frame after a leave (out and back keeps it)
    frame();
    expect(shown(label)).toBe(false);
  });

  it('disposal removes its listeners and its source; a pending move is dropped', async () => {
    const { model, band, root, moves } = await mount();
    model.setHover(['Hovered thing']);
    flush();
    const remove = vi.spyOn(band, 'removeEventListener');
    const dispose = relayHover(band, root);
    move(band, 10, 20);
    frame();
    expect(root.querySelector('[data-msui-hover-relay]')).not.toBeNull();
    move(band, 30, 40);
    dispose();
    expect(remove.mock.calls.map((c) => c[0]).sort()).toEqual(['pointerleave', 'pointermove']);
    expect(root.querySelector('[data-msui-hover-relay]')).toBeNull();
    frame();
    move(band, 50, 60);
    frame();
    expect(moves.map((m) => m.clientX)).toEqual([10]);
  });
});
