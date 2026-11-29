/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, isState } from '@molstar/core/reactive';
import type { Child } from '../../dom/index.js';
import type { MaybeReactive } from '../../dom/index.js';
import { held } from '../../state.js';
import { Icon, type IconRef } from '../icon/icon.js';
import { classes } from './_generated/button.module.css.js';

export interface ButtonProps {
  /** A state switches it in place (the button stays, so the focus does). */
  variant?: MaybeReactive<'default' | 'primary' | 'ghost' | 'danger'>;
  /**
   * `md` (default): a row's height (24px), a 16px icon; `sm`: a control's height (20px), a 12px icon, for a form row;
   * `xs`: 20px with small text, a 12px icon and a tighter padding, next to captions and counts.
   */
  size?: 'md' | 'sm' | 'xs';
  /**
   * An icon before the label: a registered icon's name (drawn as its `Icon`, as `ViewRow`'s) or a node; without a label
   * the button is square and needs a `title`. Why a name is drawn: a name passed as a node rendered as text over the
   * row (Settings' Options showed "sliders-horizontal").
   */
  icon?: IconRef | Child;
  children?: Child;
  /**
   * Tooltip (the app's, `data-tip`: no native `title`) and, without an `aria-label`, an icon-only button's accessible
   * name (required for icon-only buttons).
   */
  title?: MaybeReactive<string | undefined>;
  /** The accessible name when it is not the `title` (a tooltip that says more than the name: a reason, a key). */
  'aria-label'?: MaybeReactive<string | undefined>;
  /** What more to announce after the name (why it is disabled). */
  'aria-description'?: MaybeReactive<string | undefined>;
  /** The key that does the same (`aria-keyshortcuts`, ARIA's syntax: `Control+K`). */
  'aria-keyshortcuts'?: MaybeReactive<string | undefined>;
  disabled?: MaybeReactive<boolean | undefined>;
  /** A toggle button's state (`aria-pressed`). */
  pressed?: MaybeReactive<boolean | undefined>;
  /** A disclosure's state (`aria-expanded`): it shows or hides what `aria-controls` names. */
  'aria-expanded'?: MaybeReactive<boolean | undefined>;
  /** The id of what it shows or hides. */
  'aria-controls'?: MaybeReactive<string | undefined>;
  /**
   * In a row's trailing actions: the button says a state of the row (an eye showing it is hidden), so it shows while the
   * row is idle; the others show on the row's hover (`data-row-state`, styles §8.5).
   */
  rowState?: MaybeReactive<boolean | undefined>;
  /** Stretches across its container (the apply button ending a form). */
  block?: boolean;
  class?: string;
  onClick?: (e: MouseEvent) => void;
}

export function Button(props: ButtonProps) {
  // a state of the variant is classes that switch; a plain one is written once
  const live = isState(props.variant);
  const variant = live
    ? 'default'
    : ((props.variant as 'default' | 'primary' | 'ghost' | 'danger' | undefined) ?? 'default');
  const iconOnly = props.icon !== undefined && props.children === undefined;
  const className = [
    classes.button,
    variant !== 'default' ? classes[variant] : '',
    props.size === 'sm' ? classes.small : props.size === 'xs' ? classes.tiny : '',
    iconOnly ? classes.iconOnly : '',
    props.block ? classes.block : '',
    props.class ?? '',
  ]
    .filter(Boolean)
    .join(' ');
  return (
    <button
      type="button"
      class={className}
      classList={
        live
          ? Object.fromEntries(
              (['primary', 'ghost', 'danger'] as const).map((v) => [
                classes[v],
                derive(props.variant as never, (x: string) => x === v),
              ]),
            )
          : undefined
      }
      data-tip={props.title}
      data-icon-only={iconOnly ? '' : undefined}
      aria-label={props['aria-label'] ?? (iconOnly ? props.title : undefined)}
      aria-description={props['aria-description']}
      aria-keyshortcuts={props['aria-keyshortcuts']}
      disabled={props.disabled}
      aria-pressed={props.pressed}
      aria-expanded={props['aria-expanded']}
      aria-controls={props['aria-controls']}
      data-row-state={
        props.rowState === undefined ? undefined : derive(held(props.rowState, false), (v) => (v ? '' : undefined))
      }
      onClick={props.onClick}
    >
      {props.icon !== undefined ? (
        <span class={classes.icon}>
          {typeof props.icon === 'string' ? <Icon name={props.icon as IconRef} /> : props.icon}
        </span>
      ) : null}
      {props.children}
    </button>
  );
}

export interface OverlayButtonProps {
  /** The accessible name and the tooltip (required: the chip shows an icon only). */
  label: string;
  /** A registered icon's name or a glyph (`x` by default). */
  icon?: IconRef;
  /** Where it sits on the drawing (`left`, `top`, `display`): the caller places it, the pattern draws it. */
  style?: MaybeReactive<string>;
  class?: string;
  onClick?: (e: MouseEvent) => void;
}

/**
 * A control on a drawing (styles §8.5): a small round chip over a plot or a canvas (a box's ✕ at its corner), drawn to
 * read over any pixels (a dark fill, a light ring); focusable, named, its press never reaching the drawing under it (a
 * drag there does not start). Positioned absolutely by the caller.
 */
export function OverlayButton(props: OverlayButtonProps) {
  const el = (
    <button
      type="button"
      class={[classes.overlay, props.class ?? ''].filter(Boolean).join(' ')}
      style={props.style}
      data-tip={props.label}
      aria-label={props.label}
      onClick={props.onClick}
    >
      <Icon name={props.icon ?? 'x'} />
    </button>
  ) as HTMLButtonElement;
  // on the element itself (not delegated): a drawing's own listener under it never sees the press
  el.addEventListener('pointerdown', (e) => e.stopPropagation());
  return el;
}
