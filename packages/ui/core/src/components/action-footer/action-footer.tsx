/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import { type MaybeReactive, on, requireScope, runInScope, Show, uniqueId } from '../../dom/index.js';
import { held } from '../../state.js';
import { Icon } from '../icon/icon.js';
import { classes } from './_generated/action-footer.module.css.js';

export interface ActionFooterProps {
  /** What applying does ("Download", "Create"). Needed with `onApply`. */
  label?: MaybeReactive<string>;
  /** Running: the action shows progress and is disabled. */
  busy?: MaybeReactive<boolean>;
  /** Not possible yet (not enough selected): the action is disabled, no progress. */
  disabled?: MaybeReactive<boolean>;
  /**
   * Why it is disabled ("Select something first"): while `disabled`, the action says it in its tooltip, on hover and
   * on focus (it stays focusable: `aria-disabled`), and as its accessible description.
   */
  reason?: MaybeReactive<string | undefined>;
  /** The action's tooltip while it can run (what it reads, the formats it takes). */
  title?: MaybeReactive<string | undefined>;
  /** Applies; without it the footer has no apply action (a block that applies as it is edited: set defaults only). */
  onApply?(): void;
  /** Set defaults (the form's reset); without it, no reset button. */
  onReset?(): void;
  /** A quiet line after the reset (the output's size). */
  info?: MaybeReactive<string>;
  /**
   * A second, lesser action before the main one (Copy, Clear): in the muted text color; `reason` while it cannot run
   * (Clear all with nothing to clear): `aria-disabled`, said as its tooltip and description, a press does nothing. The
   * main one busy, it works still (Copy a result while the next one is made): one that cannot then gives its `reason`.
   */
  secondary?: {
    label: string;
    onClick(): void;
    reason?: MaybeReactive<string | undefined>;
    /** While false, not drawn (an action on a result, only while there is one); default true. */
    shown?: MaybeReactive<boolean>;
  };
  /**
   * An icon button (an `x`, ghost) that ends the info line and clears what it says (a result kept, dropped), `label`
   * its name and tooltip; `shown` while false, not drawn. Pressed, it goes: the focus moves to the action.
   */
  dismiss?: { label: string; onClick(): void; shown?: MaybeReactive<boolean> };
}

/**
 * The last row of a block with a form: set defaults at the start, the action at the end (its label in the accent
 * color, only it is the button); optionally a quiet info line and a lesser action before the main one. A row (styles
 * §4, §5): as tall as one and padded as one, so the reset sits in the icon slot and the info line starts at the text
 * column of the rows above it, and the action's label ends at the inset. No lines or fills; hovering underlines.
 *
 * Enter in a one-line field of the block it ends applies it (a code typed, Enter: it loads).
 */
export function ActionFooter(props: ActionFooterProps) {
  const busy = held(props.busy, false);
  const off = held(props.disabled, false);
  const disabled = derive([busy, off], (b, d) => b || d);
  // Disabled with a reason: `aria-disabled`, so it keeps the focus and the pointer and says why (its tooltip, its
  // description); busy or without a reason, `disabled` as before.
  const reason = derive([busy, off, held(props.reason, undefined)], (b, d, r) => (!b && d && r ? r : undefined));
  const tip = derive([reason, held(props.title, undefined)], (r, t) => r ?? t);
  const reasonId = uniqueId('msui-action-reason');
  const scope = requireScope('ActionFooter');
  const onKey = (e: KeyboardEvent) => {
    if (e.key !== 'Enter' || e.defaultPrevented || e.isComposing || e.altKey || e.ctrlKey || e.metaKey) return;
    const field = e.target as HTMLElement;
    if (!submitsOnEnter(field) || disabled.value) return;
    e.preventDefault();
    // The field's value first (forms commit text and numbers on `change`, which a browser may send after the key).
    field.dispatchEvent(new Event('change', { bubbles: true }));
    queueMicrotask(() => {
      if (!disabled.value) props.onApply?.();
    });
  };
  const { secondary, dismiss: clear } = props;
  // The dismiss button goes once pressed: the focus it had moves to the action (else the footer's first button).
  const dismiss = (button: HTMLElement) => {
    const footer = button.parentElement;
    const focused = button === document.activeElement;
    clear?.onClick();
    if (!focused || !footer) return;
    queueMicrotask(() => {
      if (button.isConnected && button === document.activeElement) return;
      (footer.querySelector<HTMLElement>(`.${classes.apply}`) ?? footer.querySelector<HTMLElement>('button'))?.focus();
    });
  };
  const listen = (footer: HTMLElement) =>
    // The block is its parent, there once the footer is placed in it. No apply action: nothing for Enter to do.
    props.onApply &&
    queueMicrotask(() => {
      const block = footer.parentElement;
      if (block && !scope.disposed) runInScope(scope, () => on(block, 'keydown', onKey));
    });
  return (
    <div class={classes.footer} ref={(el: HTMLElement) => listen(el)}>
      {props.onReset ? (
        <button
          type="button"
          class={classes.reset}
          data-tip="Set defaults"
          aria-label="Set defaults"
          onClick={() => props.onReset?.()}
        >
          {/* Not the refresh arrow: back to the defaults (a list, reset). */}
          <Icon name="list-restart" />
        </button>
      ) : null}
      {props.info !== undefined ? <span class={classes.info}>{props.info}</span> : null}
      {clear ? (
        <Show when={held(clear.shown, true)}>
          {() => (
            <button
              type="button"
              class={classes.dismiss}
              data-tip={clear.label}
              aria-label={clear.label}
              onClick={(e: MouseEvent) => dismiss(e.currentTarget as HTMLElement)}
            >
              <Icon name="x" />
            </button>
          )}
        </Show>
      ) : null}
      {secondary ? (
        <Show when={held(secondary.shown, true)}>
          {() => {
            const why = held(secondary.reason, undefined);
            return (
              <button
                type="button"
                class={classes.secondary}
                aria-disabled={derive(why, (r) => (r ? 'true' : undefined))}
                aria-description={derive(why, (r) => r || undefined)}
                data-tip={derive(why, (r) => r || undefined)}
                onClick={() => {
                  if (!why.value) secondary.onClick();
                }}
              >
                <span class={classes.secondaryLabel}>{secondary.label}</span>
              </button>
            );
          }}
        </Show>
      ) : null}
      {props.onApply ? (
        <button
          type="button"
          class={classes.apply}
          disabled={derive([disabled, reason], (d, r) => d && !r)}
          aria-disabled={derive(reason, (r) => (r ? 'true' : undefined))}
          aria-describedby={derive(reason, (r) => (r ? reasonId : undefined))}
          data-tip={tip}
          onClick={() => {
            if (!disabled.value) props.onApply?.();
          }}
        >
          {/* No icon: the label says it; a spinner only while it runs. */}
          <Show when={busy}>{() => <Icon name="loader-circle" class={classes.spin} />}</Show>
          <span>{props.label}</span>
        </button>
      ) : null}
      {/* Its reason, read as its description (`aria-describedby`), not shown: the tooltip shows it. */}
      {props.onApply ? (
        <span class={classes.reason} id={reasonId}>
          {derive(reason, (r) => r ?? '')}
        </span>
      ) : null}
    </div>
  );
}

/**
 * A one-line field whose Enter applies: text, number and the like; not a text area, a list box, a check or a slider.
 */
function submitsOnEnter(el: HTMLElement): boolean {
  if (!(el instanceof HTMLInputElement)) return false;
  if (el.getAttribute('role') === 'combobox' || el.getAttribute('aria-expanded') === 'true') return false;
  return ['text', 'number', 'search', 'url', 'email', 'tel', ''].includes(el.type);
}
