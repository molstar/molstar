/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { CommandItem } from '../commands/items.js';
import { Button } from '../components/button/button.js';
import { Icon } from '../components/icon/icon.js';
import { For, rovingFocus, Show, setAttr, setText, watch } from '../dom/index.js';
import { classes } from './_generated/selection-bar.module.css.js';
import { DefaultStatusLabels, type StatusLabels } from './status-line.js';

/** One kind in a mixed selection (`SelectionBar`'s `kinds`): its id, its words, how many of it are selected. */
export interface SelectionKindCount {
  readonly id: string;
  readonly label: string;
  readonly count: number;
}

export interface SelectionBarProps {
  /** How many are selected; the bar is hidden at 0. */
  count: ReadonlyState<number>;
  /** The selection in the app's words, its count in them ("2 files"); empty or none: `labels.count(n)`. */
  label?: ReadonlyState<string>;
  /** A press on the words: the app shows the selection (flies to it). */
  focus?(): void;
  /** Its ✕. */
  clear(): void;
  /** The kinds in the selection: past one, a Narrow to button each, with its count. */
  kinds?: ReadonlyState<readonly SelectionKindCount[]>;
  /** A Narrow to button: the app keeps that kind only. */
  narrow?(id: string): void;
  /** The app's first actions on the selection (`commandItem`s: greyed with their reason while blocked). */
  actions?: ReadonlyState<readonly CommandItem[]>;
  /**
   * Its ⋯: the app opens the selection's menu by `anchor`, on `options.side`, its first row ringed when
   * `options.keyboard` (context-menu §3, Its first focus). None: no ⋯.
   */
  onMore?(anchor: HTMLElement, options: SelectionMoreOptions): void;
  /** The side ⋯'s menu opens on; default by the slot: `above` in a stage's bottom row, else `below`. */
  menuSide?: 'above' | 'below';
  labels?: Partial<StatusLabels>;
  class?: string;
}

/** How the app opens the selection's menu from ⋯ (`SelectionBar`'s `onMore`). */
export interface SelectionMoreOptions {
  /** Above or below ⋯ (`menuSide`, else by the slot). */
  readonly side: 'above' | 'below';
  /** Pressed from the keyboard (a key's click): the menu rings its first row. */
  readonly keyboard: boolean;
}

const NoKinds: readonly SelectionKindCount[] = [];

/** The bar's buttons, one Tab stop (status §2): its own children, not a button inside one. */
const BarItems = ':scope > button';

/**
 * The selection bar (status §2), for a stage's `row` slot: the selection's words with its count (a press: `focus`), its
 * ✕, Narrow to per kind for a mixed set, the app's first actions, ⋯ for the selection's menu. One line: its words cut
 * first. A toolbar: one Tab stop, ← → (Home, End) between its buttons. Nothing is drawn while nothing is selected (the
 * stage's row then holds no bar).
 */
export function SelectionBar(props: SelectionBarProps) {
  const labels = { ...DefaultStatusLabels, ...props.labels };
  return <Show when={derive(props.count, (n) => n > 0)}>{() => <Bar {...props} labels={labels} />}</Show>;
}

function Bar(props: SelectionBarProps & { labels: StatusLabels }) {
  const { labels } = props;
  const label = props.label;
  const words = label
    ? derive([props.count, label], (n, l) => l || labels.count(n))
    : derive(props.count, (n) => labels.count(n));
  const text = document.createTextNode('');
  const focus = (
    <button
      type="button"
      class={classes.words}
      data-part="focus"
      // without a focus nothing to press, but still hovered for its whole words (a disabled button takes no pointer)
      aria-disabled={props.focus ? undefined : 'true'}
      onClick={() => props.focus?.()}
    >
      <span class={classes.text}>{text}</span>
    </button>
  ) as HTMLElement;
  // the words whole on hover (cut on a narrow stage), and what a press does
  watch([words], () => {
    setText(text, words.value);
    setAttr(focus, 'data-tip', props.focus ? `${words.value}: ${labels.focus}` : words.value);
  });
  // past one kind, a Narrow to each (one kind needs none)
  const kinds = props.kinds ? derive(props.kinds, (k) => (k.length > 1 ? k : NoKinds)) : undefined;
  const kindIds = kinds ? derive(kinds, (k) => k.map((x) => x.id), sameIds) : undefined;
  const actions = props.actions;
  const actionIds = actions ? derive(actions, (a) => a.map((x) => x.id), sameIds) : undefined;
  const bar = (
    <div
      class={props.class ? `${classes.bar} ${props.class}` : classes.bar}
      role="toolbar"
      aria-label={labels.selection}
      data-selection-bar=""
    >
      {focus}
      <Button
        variant="ghost"
        icon="x"
        title={labels.clearSelection}
        class={classes.fixed}
        onClick={() => props.clear()}
      />
      {kinds && kindIds ? (
        <For each={kindIds}>
          {(id) => {
            const kind = derive(kinds, (k) => k.find((x) => x.id === id));
            const name = document.createTextNode('');
            const count = document.createTextNode('');
            const el = (
              <button type="button" class={classes.narrow} data-narrow={id} onClick={() => props.narrow?.(id)}>
                <span class={classes.text}>{name}</span>
                <span class={classes.count}>{count}</span>
              </button>
            ) as HTMLElement;
            watch([kind], () => {
              const k = kind.value;
              if (!k) return;
              setText(name, labels.narrowTo(k.label));
              setText(count, String(k.count));
              setAttr(el, 'data-tip', `${labels.narrowTo(k.label)} (${k.count})`);
            });
            return el;
          }}
        </For>
      ) : null}
      {actions && actionIds ? (
        <For each={actionIds}>
          {(id) => {
            const item = derive(actions, (a) => a.find((x) => x.id === id));
            return (
              <Button
                variant="ghost"
                class={classes.fixed}
                // its icon follows the item as its label does (made once per id)
                icon={<Show when={derive(item, (a) => a?.icon)}>{(name) => <Icon name={name} />}</Show>}
                reason={derive(item, (a) => a?.disabled)}
                // its sentence read after its name (the reason while blocked, else the hint), the tip kept
                aria-description={derive(item, (a) => a?.hint)}
                title={derive(item, (a) => (a?.shortcut ? `${a.label} (${a.shortcut})` : a?.hint))}
                onClick={() => {
                  const a = item.value;
                  if (a && !a.disabled) a.run();
                }}
              >
                {derive(item, (a) => a?.label ?? '')}
              </Button>
            );
          }}
        </For>
      ) : null}
      {props.onMore ? (
        <button
          type="button"
          class={classes.more}
          data-part="more"
          aria-haspopup="menu"
          aria-label={labels.moreSelection}
          data-tip={labels.moreSelection}
          onClick={(e) => {
            const anchor = e.currentTarget as HTMLElement;
            const side = props.menuSide ?? (anchor.closest('[data-msui-stage-row]') ? 'above' : 'below');
            // a key's click (Enter, Space) has no press count (context-menu §3)
            props.onMore?.(anchor, { side, keyboard: e.detail === 0 });
          }}
        >
          <Icon name="ellipsis" />
        </button>
      ) : null}
    </div>
  ) as HTMLElement;
  // One Tab stop (dom §7, `rovingFocus`): the arrows move between the bar's buttons, wrapping
  rovingFocus(bar, { items: BarItems, axis: 'horizontal' });
  return bar;
}

const sameIds = (a: readonly string[], b: readonly string[]) => a.length === b.length && a.every((x, i) => x === b[i]);
