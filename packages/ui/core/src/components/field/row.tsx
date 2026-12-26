/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, isState, type ReadonlyState } from '@molstar/core/reactive';
import { type Child, type MaybeReactive, onCleanup, uniqueId } from '../../dom/index.js';
import { classes } from './_generated/field.module.css.js';

/** What every row of a form takes (field §1). */
export interface RowFrame {
  /**
   * A muted line under the value, never beside it; it describes the row's controls for a reader (`aria-describedby`, as
   * a generated row's reason does). A state of it may come, change and go: empty, there is no line.
   */
  note?: Child | ReadonlyState<string | undefined>;
  /** Hidden (a search with no match, a choice that has none): the row goes, its place in the grid with it. */
  hidden?: MaybeReactive<boolean>;
  /** A host's handle on the row (`data-*`: a test's, a story's). */
  data?: Readonly<Record<string, string>>;
  /** On the section's inset by itself: a row that is not among the direct children of a `FormGroup` or its section. */
  inset?: boolean;
}

export interface RowProps extends RowFrame {
  /** The label: its text and help. */
  head: Child;
  /** The control. */
  children: Child;
  /** After the value, in the value column at the row's end, never shrunk (a reset, an option's toggle). */
  end?: Child;
}

/** `data-*` attributes from a host's handle. */
export function dataAttributes(data: Readonly<Record<string, string>> | undefined): Record<string, string> {
  return Object.fromEntries(Object.entries(data ?? {}).map(([k, v]) => [`data-${k}`, v]));
}

/**
 * A form row: the label (its text and help) on the label column, the control on the value column (styles §5), `end`
 * after it, a `note` under it. An app's own row goes in a `FormGroup`, among the forms there: on their columns and
 * inset.
 */
export function Row(props: RowProps) {
  const control = (
    <div class={classes.control}>
      {props.children}
      {props.end === undefined ? null : (
        <span class={classes.rowEnd} data-row-end="">
          {props.end}
        </span>
      )}
    </div>
  ) as HTMLElement;
  const { note } = props;
  const noteId = note === undefined ? undefined : uniqueId('msui-row-note');
  if (noteId) describeControls(control, noteId);
  return (
    <div
      class={props.inset ? `${classes.row} msui-block` : classes.row}
      data-field=""
      hidden={props.hidden}
      {...dataAttributes(props.data)}
    >
      <span class={classes.label}>{props.head}</span>
      {control}
      {noteId === undefined ? null : (
        <div class={classes.fieldNote} id={noteId} hidden={isState(note) ? derive(note, (n) => !n) : undefined}>
          {note as Child}
        </div>
      )}
    </div>
  );
}

/** The controls of `el`, now and as they are drawn, described by `id`; not what one floats (a select's options). */
function describeControls(el: HTMLElement, id: string) {
  const apply = () => {
    for (const c of el.querySelectorAll('button, input, textarea, select, [tabindex]')) {
      const floats = c.closest('[popover], [role="listbox"]');
      if (!floats || !el.contains(floats)) describeBy(c, id, true);
    }
  };
  apply();
  if (typeof MutationObserver === 'undefined') return;
  const observer = new MutationObserver(apply);
  observer.observe(el, { childList: true, subtree: true });
  onCleanup(() => observer.disconnect());
}

/** Adds or removes an id from an element's `aria-describedby`. */
export function describeBy(el: Element, id: string | undefined, on: boolean) {
  if (!id) return;
  const ids = (el.getAttribute('aria-describedby') ?? '').split(/\s+/).filter((i) => i && i !== id);
  if (on) ids.push(id);
  if (ids.length) el.setAttribute('aria-describedby', ids.join(' '));
  else el.removeAttribute('aria-describedby');
}

/**
 * Several forms of one section on one pair of columns (styles §5, one label column): each `ParamsForm` among its
 * children a subgrid of the group's label and value columns, so the label column fits the widest label of them all and
 * every value starts on one column; any other child (a `ViewHeading`, a note) spans both. Use it where a section holds
 * more than one form (the canvas card's look groups), never a form of its own. `values="end"`: each control at the
 * trailing edge, for a few choices among switch rows, whose switches stand there.
 */
export function FormGroup(props: { children: Child; values?: 'end' }) {
  return (
    <div class={classes.group} data-values={props.values}>
      {props.children}
    </div>
  );
}

/**
 * A part of a `FormGroup`: a section of its own (named, `aria-label`), its forms still on the group's columns and any
 * other child (a row, a note) across both (styles §5, one label column). Use it for a section that holds a form among
 * others of one view (the focus's options and its surroundings' params).
 */
export function FormGroupSection(props: {
  label: string;
  children: Child;
  /** Hidden (a search with no match in it): the part goes, its place in the grid with it. */
  hidden?: MaybeReactive<boolean>;
  /** A host's handle on the part (`data-*`: a test's, a story's). */
  data?: Readonly<Record<string, string>>;
}) {
  return (
    <section class={classes.part} aria-label={props.label} hidden={props.hidden} {...dataAttributes(props.data)}>
      {props.children}
    </section>
  );
}
