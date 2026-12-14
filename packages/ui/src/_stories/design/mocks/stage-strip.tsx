/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { drag, For, on } from '../../../dom/index.js';
import { Note, page } from '../../support.js';
import { colorOf } from './stage-support.js';

// `reorder` along a horizontal axis, mocked with the marks the vertical one sets.

interface Stop {
  readonly id: string;
  readonly title: string;
}
const Stops: readonly Stop[] = [
  'Overview',
  'The long caption of a stop that does not fit',
  'Left half',
  'Both groups',
  'Close up',
  'Overlaps',
  'Colours',
  'From the side',
  'All together',
  'End',
].map((title, i) => ({ id: `s${i}`, title }));

const css = `
.mock-strip { display: flex; gap: 8px; padding: 8px; overflow-x: auto; width: 640px; max-width: 100%; box-sizing: border-box; border-radius: var(--msui-radius-md); background: var(--msui-surface-sunken); }
.mock-stop { position: relative; flex: none; width: 112px; display: grid; gap: 4px; padding: 4px; border: 0; border-radius: var(--msui-radius-md); background: var(--msui-surface-raised); color: inherit; font: inherit; text-align: start; cursor: grab; touch-action: pan-y; box-shadow: inset 0 0 0 1px var(--msui-line); }
.mock-stop[aria-pressed="true"] { box-shadow: inset 0 0 0 2px var(--msui-accent); }
.mock-stop:focus-visible { outline: 2px solid var(--msui-accent); outline-offset: 2px; }
.mock-stop[data-dragging] { opacity: 0.4; cursor: grabbing; }
.mock-stop[data-drop]::after { content: ''; position: absolute; top: 0; bottom: 0; width: 2px; background: var(--msui-accent); }
.mock-stop[data-drop="before"]::after { left: -5px; }
.mock-stop[data-drop="after"]::after { right: -5px; }
.mock-stop > span { overflow: hidden; text-overflow: ellipsis; white-space: nowrap; }
`;

export function StripMock() {
  const stops = new State(Stops);
  const at = new State('s0');
  const move = (id: string, to: number) => {
    const rest = stops.value.filter((s) => s.id !== id);
    rest.splice(Math.max(0, Math.min(rest.length, to)), 0, stops.value.find((s) => s.id === id)!);
    stops.set(rest);
  };
  const attach = (list: HTMLElement) => {
    let target = -1;
    const items = () => [...list.querySelectorAll<HTMLElement>(':scope > [data-id]')];
    const mark = (to: number) => {
      for (const el of items()) el.removeAttribute('data-drop');
      target = to;
      const all = items();
      if (to < 0) return;
      (all[to] ?? all[all.length - 1]).setAttribute('data-drop', to < all.length ? 'before' : 'after');
    };
    let cancel: (() => void) | undefined;
    let pointer = 0;
    let frame = 0;
    drag<{ self: HTMLElement; x: number; moved: boolean; off: boolean }>(list, {
      start(e) {
        const self = (e.target as Element).closest<HTMLElement>('[data-id]');
        if (e.button !== 0 || !self) return undefined;
        const s = { self, x: e.clientX, moved: false, off: false };
        cancel = () => {
          s.off = true;
          self.removeAttribute('data-dragging');
          mark(-1);
        };
        return s;
      },
      move(e, s) {
        if (s.off || (!s.moved && Math.abs(e.clientX - s.x) <= 4)) return;
        s.moved = true;
        s.self.setAttribute('data-dragging', '');
        pointer = e.clientX;
        const place = () => {
          const all = items();
          const i = all.findIndex((el) => {
            const r = el.getBoundingClientRect();
            return pointer < r.left + r.width / 2;
          });
          mark(i < 0 ? all.length : i);
        };
        place();
        // past the strip's ends it scrolls, the mark following
        cancelAnimationFrame(frame);
        const scroll = () => {
          const r = list.getBoundingClientRect();
          const by = pointer > r.right - 24 ? 8 : pointer < r.left + 24 ? -8 : 0;
          if (!by || s.off || !s.self.hasAttribute('data-dragging')) return;
          list.scrollLeft += by;
          place();
          frame = requestAnimationFrame(scroll);
        };
        frame = requestAnimationFrame(scroll);
      },
      end(s, how) {
        cancelAnimationFrame(frame);
        cancel = undefined;
        const to = target;
        s.self.removeAttribute('data-dragging');
        mark(-1);
        if (s.off || how !== 'up') return;
        const id = s.self.dataset.id!;
        if (!s.moved) at.set(id);
        // after the move: a card put elsewhere in the page has lost its focus
        requestAnimationFrame(() =>
          items()
            .find((x) => x.dataset.id === id)
            ?.focus({ preventScroll: true }),
        );
        if (!s.moved) return;
        const from = items().indexOf(s.self);
        if (to >= 0 && to !== from && to !== from + 1) move(id, to > from ? to - 1 : to);
      },
    });
    on(list.ownerDocument, 'keydown', (e: KeyboardEvent) => {
      if (e.key === 'Escape') cancel?.();
    });
    on(list, 'keydown', (e: KeyboardEvent) => {
      const id = (e.target as HTMLElement).dataset.id;
      if (!id || (e.key !== 'ArrowLeft' && e.key !== 'ArrowRight')) return;
      e.preventDefault();
      const i = stops.value.findIndex((s) => s.id === id);
      const by = e.key === 'ArrowLeft' ? -1 : 1;
      if (e.altKey) move(id, i + by);
      const to = e.altKey ? id : stops.value[Math.max(0, Math.min(stops.value.length - 1, i + by))].id;
      requestAnimationFrame(() => {
        const el = items().find((x) => x.dataset.id === to);
        el?.focus();
        el?.scrollIntoView({ block: 'nearest', inline: 'nearest' });
      });
    });
  };
  return (
    <div style={page}>
      <style>{css}</style>
      <div class="mock-strip" role="group" aria-label="Stops" ref={attach}>
        <For each={stops} by={(s) => s.id}>
          {(s) => (
            <button
              type="button"
              class="mock-stop"
              data-id={s.id}
              aria-pressed={derive(at, (a) => String(a === s.id))}
              title={s.title}
            >
              <div style={`height: 56px; border-radius: 4px; background: ${colorOf(Number(s.id.slice(1)))};`} />
              <span>{s.title}</span>
            </button>
          )}
        </For>
      </div>
      <Note>order: {derive(stops, (l) => l.map((s) => s.title.split(' ').slice(0, 2).join(' ')).join(' · '))}</Note>
    </div>
  );
}
