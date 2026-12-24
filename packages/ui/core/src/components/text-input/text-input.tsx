/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type MaybeReactive, setAttr, watch } from '../../dom/index.js';
import { held } from '../../state.js';
import type { FieldGesture } from '../field/field-binding.js';
import { fieldEdit } from '../field/field-edit.js';
import { EscapeClaim } from '../popover/dismiss.js';
import { classes } from './_generated/text-input.module.css.js';

export interface TextInputProps {
  value?: MaybeReactive<string>;
  onInput?(value: string): void;
  /**
   * The host's edit around what is typed (field §3), one undo step: the first letter begins it, Enter or leaving the
   * field commits it, Escape gives the text back; text that is as it was is no step. Not a search's, whose Escape
   * empties it.
   */
  gesture?: FieldGesture;
  /** Enter pressed. */
  onSubmit?(value: string): void;
  placeholder?: MaybeReactive<string>;
  /** A secret (an API key): its characters hidden. */
  type?: 'text' | 'password';
  /**
   * A search or filter field: Escape empties it (then, empty, lets Escape through to close what it is in). While it holds
   * text it claims Escape (`data-msui-escape="own"`), so an overlay it is in waits for the next one (shell §4).
   */
  search?: boolean;
  /**
   * As `Button`'s sizes: `md` (default) a row's height (24px), for a field on its own (a toolbar's filter); `sm` a
   * control (`--msui-control-height`, 20px), centered in a form row (styles §4).
   */
  size?: 'sm' | 'md';
  disabled?: MaybeReactive<boolean | undefined>;
  /** Tooltip (`data-tip`, the app's tooltips). */
  title?: string;
  class?: string;
  'aria-label'?: string;
}

/**
 * A one-line text field in the theme's control style (no border: the control color sets it apart), like `Select`; its
 * text starts at the control inset (styles §5). The value is written by a watch of its own (only when it changes), the
 * placeholder and `disabled` by another.
 */
export function TextInput(props: TextInputProps) {
  const value = held(props.value, '');
  const placeholder = held(props.placeholder, '');
  const disabled = held(props.disabled, false);
  const { gesture } = props;
  const edit =
    gesture && !props.search
      ? fieldEdit<string>({
          value: () => value.value ?? '',
          set: (v) => props.onInput?.(v),
          gesture: {
            begin: () => gesture.begin(),
            commit: () => (edit!.differs ? gesture.commit() : gesture.cancel()),
            cancel: () => gesture.cancel(),
          },
          show: () => write(),
        })
      : undefined;
  const input = (
    <input
      type={props.type ?? 'text'}
      class={props.class ? `${classes.input} ${props.class}` : classes.input}
      data-size={props.size ?? 'md'}
      data-tip={props.title}
      aria-label={props['aria-label']}
      spellcheck={false}
      onInput={(e) => {
        const text = (e.currentTarget as HTMLInputElement).value;
        if (!edit) {
          claim();
          props.onInput?.(text);
          return;
        }
        // (text dropped or filled in without the focus: an edit of its own, since no blur would end it)
        if (input.matches(':focus')) edit.begin('text');
        edit.change(text);
        // as it was again: nothing to give back, so Escape is not the field's
        if (edit.by && !edit.differs) edit.end('commit');
      }}
      onBlur={edit && (() => edit.end('commit'))}
    />
  ) as HTMLInputElement;
  // On the field itself, not delegated: a search's Escape taken (prevented) before a listener between the field and
  // the document hears it (an app's Escape order on its root), so one Escape does one thing.
  // (the element's own listener: a field may be made outside a view's scope, and it goes with the element)
  input.addEventListener('keydown', (e) => {
    // A key that ends an IME composition (Enter, Escape) is the composition's, not the field's.
    if (e.isComposing) return;
    if (e.key === 'Enter') {
      edit?.end('commit');
      props.onSubmit?.(input.value);
    } else if (e.key === 'Escape' && props.search && input.value) {
      input.value = '';
      claim();
      props.onInput?.('');
      e.preventDefault();
      e.stopPropagation();
    }
  });
  // A search with text has an Escape of its own to run first: the overlays' rule leaves it to the field (dismiss.ts).
  function claim() {
    if (props.search) setAttr(input, EscapeClaim, input.value ? 'own' : false);
  }
  // The value by itself: written only when it changes, so a change of the placeholder or `disabled` leaves what was
  // typed in a field the host does not echo; and only when it differs, so an echo leaves the caret where it is.
  function write() {
    const v = edit ? edit.value() : (value.value ?? '');
    if (input.value !== v) input.value = v;
    claim();
  }
  watch([value], write);
  watch([placeholder, disabled], () => {
    setAttr(input, 'placeholder', placeholder.value || undefined);
    // (a field disabled loses the focus without a blur in some browsers)
    if (disabled.value) edit?.end('commit');
    input.disabled = !!disabled.value;
  });
  return input;
}
