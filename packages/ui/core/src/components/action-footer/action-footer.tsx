/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { type MaybeReactive, on, requireScope, runInScope, Show, uniqueId } from '../../dom/index.js';
import { held } from '../../state.js';
import {
  type Action,
  type ActionNow,
  type ActionSource,
  actionKeys,
  actionTip,
  type OwnAction,
  readAction,
} from '../action/action.js';
import { Icon } from '../icon/icon.js';
import { classes } from './_generated/action-footer.module.css.js';

/** A lesser action beside the footer's own: an action (action §1), drawn while `shown`. */
export type FooterAction = Action & {
  /** While false, not drawn (an action on a result, only while there is one); default true. */
  shown?: MaybeReactive<boolean>;
};

/** An action's words apart, read as the action they are: what the export view still gives. */
interface FooterWords {
  label?: MaybeReactive<string>;
  disabled?: MaybeReactive<boolean>;
  reason?: MaybeReactive<string | undefined>;
  onApply?(): void;
}

export interface ActionFooterProps extends FooterWords {
  /**
   * What applying does (action §1: "Download", "Create"); its `reason` said in its tooltip, on hover and on focus (it
   * stays focusable: `aria-disabled`), and as its accessible description. None: the footer has no apply action (a block
   * that applies as it is edited: set defaults only).
   */
  action?: Action;
  /** Reads the actions that name a command (action §2). */
  source?: ActionSource;
  /** Running: the action shows progress and is disabled. */
  busy?: MaybeReactive<boolean>;
  /** The action's tooltip while it can run (what it reads, the formats it takes). */
  title?: MaybeReactive<string | undefined>;
  /** Set defaults (the form's reset); without it, no reset button. */
  onReset?(): void;
  /** A quiet line after the reset (the output's size). */
  info?: MaybeReactive<string>;
  /**
   * A second, lesser action before the main one (Copy, Clear): in the muted text color; its `reason` while it cannot run
   * (Clear all with nothing to clear). The main one busy, it works still (Copy a result while the next one is made): one
   * that cannot then gives its `reason`.
   */
  secondary?: FooterAction | (Omit<FooterWords, 'onApply'> & { shown?: MaybeReactive<boolean>; onClick(): void });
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
  const own = props.action ?? (props.onApply && inWords(props, props.onApply));
  const main = own && readAction(own, props.source);
  // as it is now; none: no such command, or a footer without an action
  const now = main ? derive([...main.sources], () => main.now()) : new State<ActionNow | undefined>(undefined);
  const disabled = derive([busy, now], (b, n) => b || !!n?.reason);
  // Disabled with a reason: `aria-disabled`, so it keeps the focus and the pointer and says why (its tooltip, its
  // description); busy, `disabled`.
  const reason = derive([busy, now], (b, n) => (b ? undefined : n?.reason));
  const tip = derive([now, reason, held(props.title, undefined)], (n, r, t) => {
    const keys = actionKeys(n);
    return r || (keys && n ? actionTip(n, t) : t);
  });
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
      if (!disabled.value) main?.press();
    });
  };
  const { secondary: second, dismiss: clear } = props;
  const secondary = second && ('onClick' in second ? inWords(second, second.onClick) : second);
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
    main &&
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
        <Show when={held(second!.shown, true)}>{() => <Lesser action={secondary} source={props.source} />}</Show>
      ) : null}
      {main ? (
        <Show when={derive(now, (n) => !!n)}>
          {() => (
            <>
              <button
                type="button"
                class={classes.apply}
                disabled={busy}
                aria-disabled={derive(reason, (r) => (r ? 'true' : undefined))}
                aria-describedby={derive(reason, (r) => (r ? reasonId : undefined))}
                aria-keyshortcuts={derive(now, (n) => actionKeys(n)?.aria)}
                data-tip={tip}
                onClick={(e: MouseEvent) => {
                  if (!busy.value) main.press(e.currentTarget as HTMLElement);
                }}
              >
                {/* No icon: the label says it; a spinner only while it runs. */}
                <Show when={busy}>{() => <Icon name="loader-circle" class={classes.spin} />}</Show>
                <span>{derive(now, (n) => n?.label ?? '')}</span>
              </button>
              {/* Its reason, read as its description (`aria-describedby`), not shown: the tooltip shows it. */}
              <span class={classes.reason} id={reasonId}>
                {derive(reason, (r) => r ?? '')}
              </span>
            </>
          )}
        </Show>
      ) : null}
    </div>
  );
}

/** The lesser action's button. */
function Lesser(props: { action: Action; source: ActionSource | undefined }) {
  const reader = readAction(props.action, props.source);
  const now = derive([...reader.sources], () => reader.now());
  const why = derive(now, (n) => n?.reason);
  return (
    <button
      type="button"
      class={classes.secondary}
      hidden={derive(now, (n) => !n)}
      aria-disabled={derive(why, (r) => (r ? 'true' : undefined))}
      aria-description={why}
      aria-keyshortcuts={derive(now, (n) => actionKeys(n)?.aria)}
      data-tip={derive(now, (n) => (n?.reason || n?.keys ? actionTip(n) : undefined))}
      onClick={(e: MouseEvent) => reader.press(e.currentTarget as HTMLElement)}
    >
      <span class={classes.secondaryLabel}>{derive(now, (n) => n?.label ?? '')}</span>
    </button>
  );
}

/** The words apart as an action. */
const inWords = (words: FooterWords, run: () => void): OwnAction => ({
  label: held(words.label, ''),
  reason: derive([held(words.disabled, undefined), held(words.reason, undefined)], (off, why) =>
    off === false ? undefined : why || (off ? 'Not possible now' : undefined),
  ),
  run,
});

/**
 * A one-line field whose Enter applies: text, number and the like; not a text area, a list box, a check or a slider.
 */
function submitsOnEnter(el: HTMLElement): boolean {
  if (!(el instanceof HTMLInputElement)) return false;
  if (el.getAttribute('role') === 'combobox' || el.getAttribute('aria-expanded') === 'true') return false;
  return ['text', 'number', 'search', 'url', 'email', 'tel', ''].includes(el.type);
}
