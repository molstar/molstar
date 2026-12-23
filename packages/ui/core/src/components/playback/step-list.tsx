/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The steps' list (playback §3, §4): the stepper's and the bar's, their titles to go straight to any step.

import { derive, KeyedSelector, type ReadonlyState } from '@molstar/core/reactive';
import { For, frame, rovingFocus, Show } from '../../dom/index.js';
import { state } from '../../state.js';
import { ScrollArea } from '../scroll-area/scroll-area.js';
import { TextInput } from '../text-input/text-input.js';
import { classes } from './_generated/step-list.module.css.js';
import type { PlaybackLabels } from './labels.js';
import type { StepperModel } from './stepper-model.js';
import { CutText } from '../cut-text/cut-text.js';

/** From this many steps, the list has a filter. */
export const FilterFrom = 12;

/** A step's row (what the list's Tab stop and arrows move over). */
const Row = '[data-step-row]';

/**
 * Many steps: their titles (under the card's bar, or in the bar's position's popover), filterable when long (by title,
 * or by a step's number), the current one marked; a pick or Esc closes it. It opens with the current step in view (the
 * focus on the filter when there is one, else on the current step). The rows are one Tab stop, the current step's (else
 * the first shown); ↑↓ move between them, Home and End to the ends; ↓ or ↑ in the filter goes into the rows, at the
 * current step when it shows (else the first, or for ↑ the last), and ↑ on the first row back to the filter.
 */
export function StepList(props: {
  model: Pick<StepperModel, 'count' | 'index' | 'titles' | 'goTo'>;
  label: ReadonlyState<string>;
  labels: PlaybackLabels;
  onClose(): void;
}) {
  const { model, labels } = props;
  const filter = state('');
  const rows = derive([model.titles, filter], (titles, f) => {
    const q = f.trim().toLowerCase();
    const out: { title: string; index: number }[] = [];
    for (let index = 0; index < titles.length; index++)
      // a number is its step too ("12": the twelfth, with the titles that say 12)
      if (!q || titles[index].toLowerCase().includes(q) || String(index + 1) === q)
        out.push({ title: titles[index], index });
    return out;
  });
  const current = new KeyedSelector(model.index);
  let field: HTMLInputElement | undefined;
  let list!: HTMLElement;
  let viewport: HTMLElement | undefined;
  const shown = () => [...list.querySelectorAll<HTMLElement>(Row)];
  const currentRow = () => list.querySelector<HTMLElement>(`${Row}[aria-current]`) ?? undefined;
  // Opened: the focus on the filter, else on the current step; once laid out, the current step centred in the rows
  queueMicrotask(() => (field ?? currentRow() ?? shown()[0])?.focus({ preventScroll: true }));
  frame(() => {
    const row = currentRow();
    if (!row || !viewport) return;
    const box = row.getBoundingClientRect();
    const top = box.top - viewport.getBoundingClientRect().top + viewport.scrollTop;
    viewport.scrollTop = Math.max(0, top - (viewport.clientHeight - box.height) / 2);
  });
  return (
    <div
      class={classes.list}
      onKeyDown={(e: KeyboardEvent) => {
        // a key another handler took, or an IME's (composing), is not the list's
        if (e.defaultPrevented || e.isComposing || e.key === 'Process') return;
        if (e.key === 'Escape') {
          e.preventDefault();
          e.stopPropagation();
          props.onClose();
          return;
        }
        // from the filter into the rows (as a select's search), at the current step when it shows
        const into = (e.key === 'ArrowDown' || e.key === 'ArrowUp') && e.target === field;
        if (!into || e.shiftKey || e.altKey || e.ctrlKey || e.metaKey) return;
        const all = shown();
        const to = currentRow() ?? (e.key === 'ArrowDown' ? all[0] : all[all.length - 1]);
        if (!to) return;
        e.preventDefault();
        to.focus();
      }}
    >
      <Show when={derive(model.count, (c) => c >= FilterFrom)}>
        {() => (
          <span
            ref={(el: HTMLElement) => {
              field = el.querySelector('input') ?? undefined;
            }}
          >
            <TextInput
              search
              size="sm"
              aria-label={labels.filterSteps(props.label.value)}
              placeholder={labels.filter}
              value={filter}
              onInput={(v) => filter.set(v)}
            />
          </span>
        )}
      </Show>
      <ScrollArea
        class={classes.listRows}
        contentClass={classes.listRowsContent}
        viewportRef={(el) => {
          viewport = el;
        }}
      >
        <ul
          class={classes.listItems}
          aria-label={props.label}
          ref={(el: HTMLElement) => {
            list = el;
            // one Tab stop, the current step's (else the first shown); the arrows stop at the ends
            rovingFocus(el, {
              items: Row,
              axis: 'vertical',
              wrap: false,
              preferred: (all) => all.find((b) => b.hasAttribute('aria-current')),
              attributes: ['aria-current'],
            });
          }}
        >
          <For each={rows} by={(r) => r.index}>
            {(r) => (
              <li>
                <button
                  type="button"
                  class={classes.listRow}
                  data-step-row=""
                  tabIndex={-1}
                  aria-current={derive(current.key(r.index), (c) => (c ? 'step' : undefined))}
                  onKeyDown={(e: KeyboardEvent) => {
                    // ↑ on the first row: back to the filter
                    if (e.key !== 'ArrowUp' || !field || e.shiftKey || e.altKey || e.ctrlKey || e.metaKey) return;
                    if (shown()[0] !== e.currentTarget) return;
                    e.preventDefault();
                    field.focus();
                  }}
                  onClick={() => {
                    model.goTo(r.index);
                    props.onClose();
                  }}
                >
                  <span class={classes.listIndex}>{String(r.index + 1)}</span>
                  <CutText text={r.title} />
                </button>
              </li>
            )}
          </For>
        </ul>
      </ScrollArea>
    </div>
  );
}
