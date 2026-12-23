/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, listen, type ReadonlyState, State } from '@molstar/core/reactive';
import { Button } from '../components/button/button.js';
import { Icon } from '../components/icon/icon.js';
import {
  createRoot,
  DomHost,
  deepActiveElement,
  For,
  on,
  onCleanup,
  rovingFocus,
  setAttr,
  setText,
  watch,
} from '../dom/index.js';
import {
  type Action,
  type ActionNow,
  type ActionReader,
  type ActionSource,
  readAction,
} from '../components/action/action.js';
import { CutText } from '../components/cut-text/cut-text.js';
import { state } from '../state.js';
import { classes } from './_generated/selection-bar.module.css.js';
import { fitCompact, isCut } from './fit-compact.js';
import { DefaultStatusLabels, type StatusLabels } from './status-labels.js';

/** One kind in a mixed selection (`SelectionBar`'s `kinds`): its id, its words, how many of it are selected. */
export interface SelectionKindCount {
  readonly id: string;
  readonly label: string;
  readonly count: number;
}

/** One of the app's first actions on the selection: an action (action §1) and what it says of itself. */
export type SelectionAction = Action & {
  readonly id: string;
  /** What it does, in its tip and its description ("the 1 residue; leaves the volume"). */
  readonly hint?: string;
};

/** The actions of a list as they are now, those that name a command nobody registered left out. */
export interface SelectionActionNow {
  readonly id: string;
  readonly hint?: string;
  readonly now: ActionNow;
  readonly press: ActionReader['press'];
}

/** A list of actions followed, the list and what each says, in the current scope. */
export function followActions(
  actions: ReadonlyState<readonly SelectionAction[]>,
  source: ActionSource | undefined,
): ReadonlyState<readonly SelectionActionNow[]> {
  const out = new State<readonly SelectionActionNow[]>([]);
  let stop = () => {};
  const read = (list: readonly SelectionAction[]) => {
    stop();
    createRoot((dispose) => {
      stop = dispose;
      const readers = list.map((a) => readAction(a, source));
      const tell = () =>
        out.set(
          list.flatMap(({ id, hint }, i) => {
            const now = readers[i].now();
            return now ? [{ id, ...(hint ? { hint } : {}), now, press: readers[i].press }] : [];
          }),
        );
      for (const s of new Set(readers.flatMap((r) => r.sources))) onCleanup(listen(s, tell));
      tell();
    });
  };
  read(actions.value);
  const off = listen(actions, () => read(actions.value));
  onCleanup(() => {
    off();
    stop();
  });
  return out.asReadonly;
}

export interface SelectionSummaryProps {
  /** How many are selected (the selection bar is hidden at 0). */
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
  /** The app's first actions on the selection, greyed with their reason while they cannot run. */
  actions?: ReadonlyState<readonly SelectionAction[]>;
  /** Reads the actions that name a command (action §2): the app's command manager. */
  source?: ActionSource;
  /**
   * Its ⋯: the app opens the selection's menu by `anchor`, on `options.side`, its first row ringed when
   * `options.keyboard` (context-menu §3, Its first focus). None: no ⋯.
   */
  onMore?(anchor: HTMLElement, options: SelectionMoreOptions): void;
  /** The side ⋯'s menu opens on; default `below` (`above` where the bar lies at the bottom, a stage's row). */
  menuSide?: 'above' | 'below';
  /**
   * Where the focus goes when the bar goes while it held it (its ✕ cleared the selection): the app's (the list the
   * selection is in). None: left where the browser puts it.
   */
  returnFocus?(): HTMLElement | null | undefined;
  labels?: Partial<StatusLabels>;
  /**
   * How its words cut short of room: `end` (default, an ellipsis) or `middle` (their head, the count, and their tail
   * kept: `CutText`'s middle cut).
   */
  cut?: 'end' | 'middle';
  /** Its words' type size: `md` (default, the selection bar's) or `sm` (a toolbar's, as its other buttons). */
  size?: 'sm' | 'md';
  /**
   * Where its Tab stop is (the index of its button), kept by a host that hides and shows it again (the selection bar,
   * a toolbar line): it comes back where the person left it. Default its own.
   */
  stop?: { at: number };
  class?: string;
}

/** How the app opens the selection's menu from ⋯ (`SelectionBar`'s `onMore`). */
export interface SelectionMoreOptions {
  /** Above or below ⋯ (`menuSide`; `below` by default). */
  readonly side: 'above' | 'below';
  /** Pressed from the keyboard (a key's click): the menu rings its first row. */
  readonly keyboard: boolean;
}

const NoKinds: readonly SelectionKindCount[] = [];

/** The bar's buttons, one Tab stop (status §2): its own children, not a button inside one. */
const BarItems = ':scope > button';

/** The count at the head of the words ("1,204 atoms"): kept whole by a middle cut. */
const countLength = (words: string) => /^[\d.,\s\u00a0]*\d/.exec(words)?.[0].length ?? 0;

/**
 * The selection's summary (status §2, SelectionSummary): the selection bar's content with no surface of its own (its
 * host's), its buttons its host's button height (`--msui-button-height`): the selection's words with its count (a
 * press: `focus`), its ✕, Narrow to per kind for a mixed set, the app's first actions, ⋯ for the selection's menu. One
 * line: its actions drop their words first (icon only), then its words cut (at their end, or in their middle), then a
 * Narrow to. A toolbar: one Tab stop, ← → (Home, End) between its buttons.
 */
export function SelectionSummary(props: SelectionSummaryProps) {
  const stop = props.stop ?? { at: 0 };
  const labels = { ...DefaultStatusLabels, ...props.labels };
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
      // its tip what a press does; the words whole on hover only while cut (styles §10, cut text: before the title)
      data-tip={props.focus ? labels.focus : undefined}
      data-tip-overflow={props.focus ? undefined : ''}
      onClick={() => props.focus?.()}
    >
      {props.cut === 'middle' ? (
        <CutText
          text={words}
          cut="middle"
          keep={derive(words, countLength)}
          size={props.size ?? 'md'}
          part
          class={classes.text}
        />
      ) : (
        <span class={classes.text} data-tip-part="">
          {text}
        </span>
      )}
    </button>
  ) as HTMLElement;
  if (props.cut !== 'middle') watch([words], () => setText(text, words.value));
  // past one kind, a Narrow to each (one kind needs none)
  const kinds = props.kinds ? derive(props.kinds, (k) => (k.length > 1 ? k : NoKinds)) : undefined;
  const kindIds = kinds ? derive(kinds, (k) => k.map((x) => x.id), sameIds) : undefined;
  const actions = props.actions && followActions(props.actions, props.source);
  const actionIds = actions ? derive(actions, (a) => a.map((x) => x.id), sameIds) : undefined;
  // the actions icon only (status §2, One line): the first to yield, before the words that carry the count
  const compact = state(false);
  const bar = (
    <div
      class={props.class ? `${classes.summary} ${props.class}` : classes.summary}
      data-size={props.size === 'sm' ? 'sm' : undefined}
      role="toolbar"
      aria-label={labels.selection}
      data-selection-bar=""
    >
      {focus}
      <Button
        variant="ghost"
        icon="square-dashed-x"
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
            const reader: ActionReader = {
              sources: [item],
              now: () => item.value?.now,
              press: (at) => item.value?.press(at),
            };
            const label = derive(item, (a) => a?.now.label ?? '');
            const el = (
              <Button
                action={reader}
                variant="ghost"
                class={`${classes.fixed} ${classes.action}`}
                // its name the label, also while icon only (its words hidden)
                aria-label={label}
                // its sentence read after its name (the reason while it cannot run), the tip kept
                aria-description={derive(item, (a) => a?.hint)}
                // icon only, or with a key, the tip says its label
                title={derive([item, compact], (a, c) => (c ? undefined : a?.now.keys ? '' : (a?.hint ?? '')))}
              >
                <span class={classes.label}>{label}</span>
              </Button>
            ) as HTMLElement;
            // only an action with an icon drops its words
            watch([item], () => setAttr(el, 'data-has-icon', item.value?.now.icon ? '' : false));
            return el;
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
            const side = props.menuSide ?? 'below';
            // a key's click (Enter, Space) has no press count (context-menu §3)
            props.onMore?.(anchor, { side, keyboard: e.detail === 0 });
          }}
        >
          <Icon name="ellipsis" />
        </button>
      ) : null}
    </div>
  ) as HTMLElement;
  // One line (status §2): the actions keep their words while everything fits whole, else drop them (icon only); the
  // words and a Narrow to then cut by their flex. Measured, not estimated: the words are the app's, the font the theme's.
  const whole = () => !isCut(bar) && ![...bar.querySelectorAll(`.${classes.text}`)].some(isCut);
  const refit = fitCompact(bar, whole, compact);
  // again when what it shows changes, and when the room it has does (`fitCompact`)
  watch([words, ...(kinds ? [kinds] : []), ...(actions ? [actions] : [])], refit);
  // One Tab stop (dom §7, `rovingFocus`): the arrows move between the bar's buttons, wrapping; a press that removes
  // its own button (a Narrow to that leaves one kind, an action gone) gives the focus to the next, else the previous
  let last: HTMLElement | undefined;
  rovingFocus(bar, {
    items: BarItems,
    axis: 'horizontal',
    keepFocus: true,
    preferred: (all) => (last && all.includes(last) ? last : all[Math.min(stop.at, all.length - 1)]),
  });
  // the bar held the focus (status §2): kept until it moves out of the bar, not when it goes with a removed button
  let held = false;
  on<FocusEvent>(bar, 'focusin', (e) => {
    held = true;
    last = e.target as HTMLElement;
    const at = [...bar.querySelectorAll(BarItems)].indexOf(last);
    if (at >= 0) stop.at = at;
  });
  on<FocusEvent>(bar, 'focusout', (e) => {
    const from = e.target as HTMLElement;
    if (e.relatedTarget instanceof Node) {
      if (!bar.contains(e.relatedTarget)) held = false;
      return;
    }
    // to nothing: a press outside (its button still there) lets it go; a button removed under it does not
    DomHost.queueMicrotask(() => {
      if (from.isConnected && !bar.contains(deepActiveElement(bar.ownerDocument) ?? null)) held = false;
    });
  });
  // gone (✕: nothing selected) while it held the focus, lost on the body: the app's place for it
  onCleanup(() => {
    const had = held || bar.contains(deepActiveElement(bar.ownerDocument) ?? null);
    if (!had || !props.returnFocus) return;
    DomHost.queueMicrotask(() => {
      if (deepActiveElement(bar.ownerDocument) && !bar.contains(deepActiveElement(bar.ownerDocument) ?? null)) return;
      props.returnFocus?.()?.focus({ preventScroll: true });
    });
  });
  return bar;
}

/** The box an element sits in: its parent, across a shadow root to its host. */
const sameIds = (a: readonly string[], b: readonly string[]) => a.length === b.length && a.every((x, i) => x === b[i]);
