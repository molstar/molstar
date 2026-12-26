/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { type Child, type ElementProps, type MaybeReactive, on, setAttr, watch } from '../../dom/index.js';
import type { IconOrNode } from '../icon/icon.js';
import { iconOf } from '../icon/icon-on-demand.js';
import { classes } from './_generated/row.module.css.js';
import { CutLine, CutText } from '../cut-text/cut-text.js';
import { held } from '../../state.js';

/**
 * A list or tree row (styles §8.5): an icon slot (kept when empty), the label, then a muted description on the same line,
 * what trails (a count, an action). The description goes before the label is cut (`CutLine`, styles §10), and the row
 * carries the shell's side tooltip: while either is cut off, a card beside the view shows both whole (`data-tip-row`, from a pointer
 * over the text or the keyboard's focus on the row). `level` indents it a step per level (a tree: `--msui-tree-indent`).
 * `size: 'lg'` is a list's expanded view: a picture and two lines.
 */
export function ViewRow(
  props: {
    icon?: IconOrNode;
    label: MaybeReactive<string>;
    description?: MaybeReactive<string>;
    trailing?: Child;
    /**
     * Content of the host's own in place of the label and description (a playback row in a tree): it fills the text
     * column and shrinks with it, its own sides the row's; `label` still names the row for a reader.
     */
    content?: Child;
    /** On its way out (its removal sent, not done; commands §4.8): dimmed and inert until it goes, or is back. */
    removed?: ReadonlyState<boolean>;
    /**
     * No icon slot (`.msui-row-plain`): a list of facts, its text on the column; a list of things keeps the slot. A state
     * switches it in place (`data-plain`: a list whose compact view has no icons, its expanded view a picture).
     */
    plain?: boolean | ReadonlyState<boolean>;
    /**
     * `md` (default): one line, a row high (24). `lg`: a list's expanded view (styles §8.5), two rows high (48): a media
     * slot (64 × 44, a picture at its aspect, clipped to the small radius; kept when empty) in place of the icon slot,
     * the label over the description, each one line; what trails centred on the trailing column. A state switches it in
     * place (a list's view switch: no row is made again, the focus stays).
     */
    size?: MaybeReactive<'md' | 'lg'>;
    level?: number;
    class?: string;
  } & Omit<ElementProps<HTMLDivElement>, 'class' | 'children'>,
) {
  const { icon, label, description, trailing, content, removed, plain, size, level, class: cls, ...rest } = props;
  const fixedPlain = plain === true;
  const base = fixedPlain ? `msui-row msui-row-plain ${classes.row}` : `msui-row ${classes.row}`;
  const row = (
    <div
      {...rest}
      class={cls ? `${base} ${cls}` : base}
      data-tip-row=""
      data-size={size === 'md' ? undefined : size}
      data-plain={typeof plain === 'object' ? derive(plain, (p) => (p ? '' : undefined)) : undefined}
      style={level ? `--msui-level: ${level}` : undefined}
    >
      {fixedPlain ? null : <span class="msui-slot">{iconOf(icon ?? null)}</span>}
      {content !== undefined ? (
        <span class={classes.rowContent} aria-label={label}>
          {content}
        </span>
      ) : (
        <CutLine tip={false} class={classes.rowText}>
          <CutText text={label} part class={classes.rowLabel} />
          {description !== undefined ? (
            // under the label in an expanded row, a line of its own
            <CutText
              text={description}
              part
              trails={typeof size === 'object' ? derive(held(size, 'md'), (s) => s !== 'lg') : size !== 'lg'}
              class={classes.rowDescription}
            />
          ) : null}
        </CutLine>
      )}
      {trailing !== undefined ? <span class={classes.rowTrailing}>{trailing}</span> : null}
    </div>
  ) as HTMLElement;
  if (removed) {
    watch([removed], () => {
      setAttr(row, 'data-removed', removed.value);
      setAttr(row, 'aria-disabled', removed.value ? 'true' : undefined);
    });
    // its controls too, a key's press on them included; the focus stays where it is (not `inert`, which drops it)
    on(row, 'click', (e) => removed.value && e.stopPropagation(), { capture: true });
  }
  return row;
}

/**
 * A row's own options unfolded under it (styles §8.5, the row pattern): a well a form level in from the row's start
 * (under its icon), its content at the normal inner padding; a form in it keeps its section's value column (its box at
 * the section's edge, its labels a level in), so options and the section's forms read as one form. Opened by the row's
 * options toggle (pressed while open); mirrored right to left (logical sides).
 */
export function RowOptions(props: { children: Child; label?: string; id?: string }) {
  return (
    <div class={classes.rowOptions} role="group" aria-label={props.label} id={props.id} data-row-options="">
      {props.children}
    </div>
  );
}
