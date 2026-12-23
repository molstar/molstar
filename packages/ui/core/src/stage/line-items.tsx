/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, isState, type ReadonlyState, State } from '@molstar/core/reactive';
import { formatCount } from '@molstar/core/util/number';
import type { IconRef } from '../components/icon/icon.js';
import type { MenuItem } from '../components/context-menu/menu-level.js';
import { Toolbar, type ToolbarItem } from '../components/toolbar/toolbar.js';
import { type Child, on, Show } from '../dom/index.js';
import {
  followActions,
  type SelectionAction,
  SelectionSummary,
  type SelectionSummaryProps,
} from '../status/selection-summary.js';
import { DefaultStatusLabels } from '../status/status-labels.js';
import { forgetFonts, measureText } from '../styles/measure.js';
import { classes } from './_generated/line-items.module.css.js';
import {
  DefaultLineSizes,
  lineButtonWidth,
  type LineContent,
  type LineForm,
  type LinePlace,
} from '../components/item-line/item-line.js';
import { ToolChip, type ToolChipProps } from './stage.js';

// Items of a stage's line (stage §3.2) that the library draws: the selection (`SelectionSummary`) and the chip of the
// tool that is on.

/** The chip (§3.3) of the tool that is on, for a stage's line: it draws its own surface, and never yields. */
export const chipItem = (chip: ToolChipProps, place: Partial<LinePlace> = {}): LineContent => ({
  id: 'chip',
  block: 'chip',
  ...place,
  bare: true,
  visible: derive(chip.tool, (t) => t !== undefined),
  view: () => <ToolChip {...chip} placement="line" />,
});

/**
 * What the line draws where its subject is while nothing is selected (a path of what is worked in): bare, in the
 * block of its own, its buttons the line's height. Its widths are declared: the fit never reads the page.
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

/** The selection on a line: its content and its place. */
export interface LineSubject
  extends Pick<
    SelectionSummaryProps,
    'count' | 'label' | 'focus' | 'clear' | 'actions' | 'source' | 'onMore' | 'labels'
  > {
  /** Its least width on the line (px, default `LineSubjectMinWidth`, 120). */
  readonly minWidth?: number;
  /** Its icon form's icon (default `scan`): the count a badge on it, its menu the actions. */
  readonly icon?: IconRef;
  /** Drawn while nothing is selected, in its place and under its priority; none, nothing is. */
  readonly empty?: LineSubjectEmpty;
}

/** The subject's least width (px): a count and a few characters each side of a middle cut. */
export const LineSubjectMinWidth = 120;

const NoActions = new State<readonly SelectionAction[]>([]);
const SubjectForms: readonly LineForm[] = ['full', 'min', 'icon'];
const NoWidths: readonly number[] = Object.freeze([]);

/**
 * The selection as an item of a line (stage §3.2), shown while something is selected: full, its summary stretching from
 * `minWidth` (its words cut in their middle, its buttons the line's); its icon, one button with the count beside it
 * (`formatCount`, short) whose menu is the actions and Clear, and its ⋯. With nothing selected, its `empty` in the same
 * forms, where it has one. It never leaves the line. Its own width (its words and its actions' with theirs,
 * `measureText`) is measured as they change, at the line once it is in the page (its theme's fonts), never read from it.
 */
export function subjectItem(props: LineSubject, place: Partial<LinePlace> = {}): LineContent {
  const labels = { ...DefaultStatusLabels, ...props.labels };
  const min = props.minWidth ?? LineSubjectMinWidth;
  const face = props.icon ?? 'scan';
  const actions = props.actions ?? NoActions;
  const label = props.label ?? new State('');
  const words = derive([props.count, label], (n, l) => l || labels.count(n));
  const short = (n: number) => formatCount(n, { style: 'short' });
  const s = DefaultLineSizes;
  const more = props.onMore ? s.button : 0;
  const empty = props.empty;
  const emptyWidth = isState(empty?.width)
    ? (empty.width as ReadonlyState<number>)
    : new State((empty?.width as number | undefined) ?? 0);
  const selected = derive(props.count, (n) => n > 0);
  const measure = (at: ReadonlyState<Element | undefined>) =>
    derive([props.count, words, followActions(actions, props.source), at, emptyWidth], (n, w, list, el, wide) => {
      // the line not in the page yet: its theme not known, nothing measured (the line fits nothing before it is)
      if (!el) return NoWidths;
      if (empty && n <= 0) {
        const caption = isState(empty.icon.caption) ? empty.icon.caption.value : (empty.icon.caption as string);
        const pad = 2 * s.itemGap;
        return [wide + pad, Math.min(wide, empty.minWidth ?? min) + pad, lineButtonWidth(caption, el)];
      }
      // a layout write: the theme's fonts read again (a theme switch), once
      forgetFonts(el);
      // its words (a button's pad each side), its ✕, its actions with their words, its ⋯, a gap between
      let own = measureText(w, 'md', el) + 4 * s.itemGap + s.button + (more && s.itemGap + more);
      for (const a of list)
        own += s.itemGap + s.button + (a.now.icon ? 2 * s.itemGap : 0) + measureText(a.now.label, 'sm', el);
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
  const full = () =>
    either(
      () => <SelectionSummary {...props} cut="middle" size="sm" stop={stop} class={classes.summary} />,
      (e) => <div class={classes.empty}>{e.view()}</div>,
    );
  const icon = () => {
    const none = (e: LineSubjectEmpty) => (
      <Toolbar groups={[{ id: 'empty', items: [e.icon] }]} aria-label={labels.selection} source={props.source} />
    );
    // its rows built as its menu is about to open (the actions' states now), then Clear
    const rows = new State<readonly MenuItem[]>([], Object.is);
    const fill = () =>
      rows.set([
        ...actions.value.map(({ hint, ...a }) => a),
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
        icon: face,
        label: words,
        caption: derive(props.count, short),
        menu: rows,
      },
    ];
    if (props.onMore)
      items.push({
        id: 'subject-more',
        icon: 'ellipsis',
        label: labels.moreSelection,
        run: (anchor) => props.onMore?.(anchor!, { side: 'below', keyboard: false }),
      });
    const bar = (
      <Toolbar source={props.source} groups={[{ id: 'subject', items }]} aria-label={labels.selection} />
    ) as HTMLElement;
    const opening = (e: Event) => {
      const target = e.target as Element;
      if (!target.closest || target.closest('[role="menu"]')) return;
      const button = target.closest('[aria-haspopup="menu"]');
      if (button && button.getAttribute('aria-expanded') !== 'true') fill();
    };
    for (const type of ['pointerover', 'pointerdown', 'focusin', 'keydown']) on(bar, type, opening, { capture: true });
    return either(() => bar, none);
  };
  return {
    id: 'subject',
    group: { id: 'subject' },
    forms: SubjectForms,
    keep: true,
    ...place,
    ...(empty ? {} : { visible: selected }),
    stretch: selected,
    measure,
    view: (form) => {
      const small = derive(form, (f) => f === 'icon');
      const part = (name: string, on: ReadonlyState<boolean>, child: Child) => (
        <div class={classes.form} data-subject-form={name} hidden={derive(on, (x) => !x)} inert={derive(on, (x) => !x)}>
          {child}
        </div>
      );
      return (
        <>
          {part(
            'full',
            derive(small, (x) => !x),
            full(),
          )}
          {part('icon', small, icon())}
        </>
      );
    },
  };
}
