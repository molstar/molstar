/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { Note } from '../../../_stories/support.js';
import { For, onCleanup, rovingFocus } from '../../../dom/index.js';
import { reorderRows } from '../drag-to-reorder.js';

// A strip of cards reordered along it (`axis: 'x'`), for its story and its browser case.

const Titles = [
  'Overview',
  'A long caption that does not fit',
  'Left half',
  'Both groups',
  'Close up',
  'Overlaps',
  'Colors',
  'From the side',
  'All together',
  'End',
];
const Pictures = ['#f3a712', '#4f9dde', '#57b894', '#d9668f', '#9a7fd1'];

const css = `
.story-strip { display: flex; gap: 8px; padding: 8px; overflow-x: auto; width: 640px; max-width: 100%; box-sizing: border-box; border-radius: var(--msui-radius-md); background: var(--msui-surface-sunken); }
.story-strip-card { flex: none; width: 112px; display: grid; gap: 4px; padding: 4px; border: 0; border-radius: var(--msui-radius-md); background: var(--msui-surface-raised); color: inherit; font: inherit; text-align: start; cursor: grab; box-shadow: inset 0 0 0 1px var(--msui-line); }
.story-strip-card[aria-pressed="true"] { box-shadow: inset 0 0 0 2px var(--msui-accent); }
.story-strip-card:focus-visible { outline: var(--msui-picked-ring); outline-offset: 2px; }
.story-strip-card > span { overflow: hidden; text-overflow: ellipsis; white-space: nowrap; }
`;

export function StripDemo() {
  const cards = new State<readonly string[]>(Titles.map((_, i) => `c${i}`));
  const at = new State('c0');
  const title = (id: string) => Titles[Number(id.slice(1))];
  return (
    <>
      <style>{css}</style>
      <div
        class="story-strip"
        role="group"
        aria-label="Cards"
        ref={(el: HTMLElement) => {
          reorderRows(
            el,
            '[data-id]',
            (id, to) => {
              const rest = cards.value.filter((c) => c !== id);
              rest.splice(to, 0, id);
              cards.set(rest);
            },
            { axis: 'x' },
          );
          onCleanup(rovingFocus(el, { items: '[data-id]', axis: 'horizontal', wrap: false }));
        }}
      >
        <For each={cards} by={(c) => c}>
          {(id) => (
            <button
              type="button"
              class="story-strip-card"
              data-id={id}
              aria-pressed={derive(at, (a) => String(a === id))}
              aria-keyshortcuts="Alt+ArrowLeft Alt+ArrowRight"
              onClick={() => at.set(id)}
            >
              <div
                style={`height: 56px; border-radius: var(--msui-radius-sm); background: ${Pictures[Number(id.slice(1)) % Pictures.length]};`}
              />
              <span>{title(id)}</span>
            </button>
          )}
        </For>
      </div>
      <Note>
        order:{' '}
        <span data-order="">
          {derive(cards, (c) => c.map((id) => title(id).split(' ').slice(0, 2).join(' ')).join(', '))}
        </span>
      </Note>
    </>
  );
}
