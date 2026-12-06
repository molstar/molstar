/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type MaybeReactive, setAttr, watch } from '../../dom/index.js';
import { held } from '../../state.js';
import { EscapeClaim } from '../popover/dismiss.js';
import { classes } from './_generated/text-input.module.css.js';

export interface TextInputProps {
  value?: MaybeReactive<string>;
  onInput?(value: string): void;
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
  const input = (
    <input
      type={props.type ?? 'text'}
      class={props.class ? `${classes.input} ${props.class}` : classes.input}
      data-size={props.size ?? 'md'}
      data-tip={props.title}
      aria-label={props['aria-label']}
      spellcheck={false}
      onInput={(e) => {
        claim();
        props.onInput?.((e.currentTarget as HTMLInputElement).value);
      }}
    />
  ) as HTMLInputElement;
  // On the field itself, not delegated: a search's Escape taken (prevented) before a listener between the field and
  // the document hears it (an app's Escape order on its root), so one Escape does one thing.
  // (the element's own listener: a field may be made outside a view's scope, and it goes with the element)
  input.addEventListener('keydown', (e) => {
    // A key that ends an IME composition (Enter, Escape) is the composition's, not the field's.
    if (e.isComposing) return;
    if (e.key === 'Enter') props.onSubmit?.(input.value);
    else if (e.key === 'Escape' && props.search && input.value) {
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
  watch([value], () => {
    const v = value.value ?? '';
    if (input.value !== v) input.value = v;
    claim();
  });
  watch([placeholder, disabled], () => {
    setAttr(input, 'placeholder', placeholder.value || undefined);
    input.disabled = !!disabled.value;
  });
  return input;
}
