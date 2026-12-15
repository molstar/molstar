/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, isState, type ReadonlyState, State } from '@molstar/core/reactive';
import { formatCount } from '@molstar/core/util/number';
import type { CommandItem } from '../commands/items.js';
import type { IconRef } from '../components/icon/icon.js';
import { Toolbar, type ToolbarItem, type ToolbarMenuRow } from '../components/toolbar/toolbar.js';
import { type Child, on, Show } from '../dom/index.js';
import { SelectionSummary, type SelectionSummaryProps } from '../status/selection-summary.js';
import { DefaultStatusLabels } from '../status/status-labels.js';
import { forgetFonts, measureText } from '../styles/measure.js';
import { classes } from './_generated/toolbar-line.module.css.js';
import { lineButtonWidth } from './toolbar-line-parts.js';
import { LinePriority, LineSizes } from './toolbar-line-model.js';

// The toolbar line's subject (stage §3.2): the selection bar's content (`SelectionSummary`) as an item of the line,
// drawn by the line from its `subject` prop.

/**
 * What the line draws where its subject is while nothing is selected (a path of what is worked in): bare, in the
 * options' block, its buttons the line's height. Its widths are declared: the fit never reads the page.
 */
export interface LineSubjectEmpty {
  /** Its content on the line; it cuts itself between `minWidth` and `width` (a `Breadcrumb` does). */
  view(): Child;
  /** The width its content wants (px; the pad around it is the line's). */
  readonly width: number | ReadonlyState<number>;
  /** Its least (px, default the subject's `minWidth`, and no more than `width`). */
  readonly minWidth?: number;
  /** Its icon form: one button, its `menu` what the view holds. */
  readonly icon: ToolbarItem;
}

/** The subject's content and its place on the line. */
export interface LineSubject
  extends Pick<SelectionSummaryProps, 'count' | 'label' | 'focus' | 'clear' | 'actions' | 'onMore' | 'labels'> {
  /** Its least width on the line (px, default `LineSubjectMinWidth`, 120). */
  readonly minWidth?: number;
  /** Its icon form's icon (default `scan`): the count a badge on it, its menu the actions. */
  readonly icon?: IconRef;
  /** Higher yields later (default `LinePriority.subject`, 25): to `minWidth`, then to its icon. */
  readonly priority?: number;
  /** Kept under compact, in its icon form (default `compact`). */
  readonly keep?: 'compact' | false;
  /** Drawn while nothing is selected, in the subject's place and under its priority; none, nothing is. */
  readonly empty?: LineSubjectEmpty;
}

/** The subject's least width (px): a count and a few characters each side of a middle cut. */
export const LineSubjectMinWidth = 120;

/** The subject as the line draws it (`subjectPart`): its forms, their widths, its priority. */
export interface LineSubjectPart {
  /** It shows (something is selected, or it has an `empty` form). */
  readonly on: ReadonlyState<boolean>;
  /** Something is selected: the summary, which stretches; else the `empty` form, its own width at most. */
  readonly selected: ReadonlyState<boolean>;
  /** Its forms' widths (px): its own, its least (`minWidth`), its icon form's; measured once as its words change. */
  readonly widths: ReadonlyState<readonly number[]>;
  /** Higher yields later (`LinePriority.subject`, 25, by default): to its least width, then to its icon. */
  readonly priority: number;
  /** Kept under compact, in its icon form. */
  readonly keep: boolean;
  /** Its full form, the line's button height: stretching from its least width. */
  full(): Child;
  /** Its icon form: the count a badge on one button, its menu the actions. */
  icon(): Child;
}

const NoActions = new State<readonly CommandItem[]>([]);
const NoElement = new State<Element | undefined>(undefined);
const NoWidths: readonly number[] = Object.freeze([]);

/**
 * The line's subject from `ToolbarLine.subject` (stage §3.2; the line makes it, an app gives the prop): shown while something is selected; full, the selection's summary
 * stretching from `minWidth` (its words cut in their middle, its buttons the line's); its icon form, one button with
 * the count a badge (`formatCount`, short) whose menu is the actions and Clear, and its ⋯. With nothing selected, its
 * `empty` form in the same forms, where it has one. Its own width (its words and
 * its actions' with theirs, `measureText`) is measured as they change, never read from the page: at `at` (the line once
 * in the page, its theme's fonts; nothing measured before it is), without it at the page's root.
 */
export function subjectPart(props: LineSubject, at?: ReadonlyState<Element | undefined>): LineSubjectPart {
  const labels = { ...DefaultStatusLabels, ...props.labels };
  const min = props.minWidth ?? LineSubjectMinWidth;
  const icon = props.icon ?? 'scan';
  const actions = props.actions ?? NoActions;
  const label = props.label ?? new State('');
  const words = derive([props.count, label], (n, l) => l || labels.count(n));
  const short = (n: number) => formatCount(n, { style: 'short' });
  const s = LineSizes;
  const more = props.onMore ? s.button : 0;
  const empty = props.empty;
  const emptyWidth = isState(empty?.width)
    ? (empty.width as ReadonlyState<number>)
    : new State((empty?.width as number | undefined) ?? 0);
  const selected = derive(props.count, (n) => n > 0);
  const widths = derive([props.count, words, actions, at ?? NoElement, emptyWidth], (n, w, list, el, wide) => {
    // the line not in the page yet: its theme not known, nothing measured (the line fits nothing before it is)
    if (at && !el) return NoWidths;
    if (empty && n <= 0) {
      const caption = isState(empty.icon.caption) ? empty.icon.caption.value : (empty.icon.caption as string);
      const pad = 2 * s.fieldGap;
      return [wide + pad, Math.min(wide, empty.minWidth ?? min) + pad, lineButtonWidth(caption, el)];
    }
    // a layout write: the theme's fonts read again (a theme switch), once
    forgetFonts(el);
    // its words (a button's pad each side), its ✕, its actions with their words, its ⋯, a gap between
    let own = measureText(w, 'md', el) + 4 * s.fieldGap + s.button + (more && s.fieldGap + more);
    for (const a of list) own += s.fieldGap + s.button + (a.icon ? 2 * s.fieldGap : 0) + measureText(a.label, 'sm', el);
    return [Math.max(own, min), min, lineButtonWidth(short(n), el) + more];
  });
  const stop = { at: 0 };
  /** The summary's form while something is selected, else the empty one's. */
  const either = (full: () => Child, none: (e: LineSubjectEmpty) => Child) =>
    empty ? (
      <>
        <Show when={selected}>{full}</Show>
        <Show when={derive(selected, (s) => !s)}>{() => none(empty)}</Show>
      </>
    ) : (
      full()
    );
  return {
    on: empty ? new State(true) : selected,
    selected,
    widths,
    priority: props.priority ?? LinePriority.subject,
    keep: props.keep !== false,
    full: () =>
      either(
        () => <SelectionSummary {...props} cut="middle" size="sm" stop={stop} class={classes.summary} />,
        (e) => <div class={classes.empty}>{e.view()}</div>,
      ),
    icon: () => {
      const none = (e: LineSubjectEmpty) => (
        <Toolbar groups={[{ id: 'empty', items: [e.icon] }]} aria-label={e.icon.title} />
      );
      // its rows built as its menu is about to open (the actions' states now), then Clear
      const rows = new State<readonly ToolbarMenuRow[]>([], Object.is);
      const fill = () =>
        rows.set([
          ...actions.value.map((a) => ({
            id: a.id,
            label: a.label,
            ...(a.icon ? { icon: a.icon } : {}),
            ...(a.disabled ? { disabled: a.disabled } : {}),
            run: () => a.run(),
          })),
          {
            id: '\u0000clear',
            label: labels.clearSelection,
            icon: 'square-dashed-x',
            group: '\u0000clear',
            run: props.clear,
          },
        ]);
      const items: ToolbarItem[] = [
        {
          id: 'subject',
          icon,
          title: words.value,
          face: derive(words, (title) => ({ icon, title })),
          caption: derive(props.count, short),
          menu: rows,
        },
      ];
      if (props.onMore)
        items.push({
          id: 'subject-more',
          icon: 'ellipsis',
          title: labels.moreSelection,
          run: (anchor) => props.onMore?.(anchor, { side: 'below', keyboard: false }),
        });
      const bar = (<Toolbar groups={[{ id: 'subject', items }]} aria-label={labels.selection} />) as HTMLElement;
      const opening = (e: Event) => {
        const target = e.target as Element;
        if (!target.closest || target.closest('[role="menu"]')) return;
        const button = target.closest('[aria-haspopup="menu"]');
        if (button && button.getAttribute('aria-expanded') !== 'true') fill();
      };
      for (const type of ['pointerover', 'pointerdown', 'focusin', 'keydown'])
        on(bar, type, opening, { capture: true });
      return either(() => bar, none);
    },
  };
}
