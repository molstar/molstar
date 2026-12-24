/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, isState, type ReadonlyState } from '@molstar/core/reactive';
import { type Child, type MaybeReactive, Show } from '../../dom/index.js';
import { held } from '../../state.js';
import {
  type Action,
  type ActionNow,
  type ActionReader,
  type ActionSource,
  actionKeys,
  actionName,
  actionTip,
  isCommandAction,
  readAction,
} from '../action/action.js';
import type { IconOrNode, IconRef } from '../icon/icon.js';
import { IconOnDemand as Icon } from '../icon/icon-on-demand.js';
import { lucideChevronDown } from '../icon/_generated/lucide/chevron-down.js';
import { lucideLoaderCircle } from '../icon/_generated/lucide/loader-circle.js';
import { lucideX } from '../icon/_generated/lucide/x.js';
import { classes } from './_generated/button.module.css.js';

/**
 * The `data-*` attributes an app gives a part (a test id, a key for its own delegation), to pass on to its element: each
 * written as an attribute, a reactive one followed, `undefined` removing it (the JSX runtime's attribute binding).
 */
function dataAttributes(props: object): Record<`data-${string}`, MaybeReactive<string | undefined>> {
  const out: Record<string, MaybeReactive<string | undefined>> = {};
  for (const key in props) if (key.startsWith('data-')) out[key] = (props as Record<string, never>)[key];
  return out;
}

/** What any button takes. */
interface ButtonLook {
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
  icon?: IconOrNode;
  children?: Child;
  /**
   * Tooltip (`data-tip`: no native `title`), shown where the page installs the tips (`mountUi`, `installTooltips`), and, without an `aria-label`, an icon-only button's accessible
   * name (required for icon-only buttons). With an `action`: what it says of itself in its tip, in place of its name.
   */
  title?: MaybeReactive<string | undefined>;
  /** The accessible name when it is not the `title` (a tooltip that says more than the name: a reason, a key). */
  'aria-label'?: MaybeReactive<string | undefined>;
  /** What more to announce after the name (what it does); while a `reason` is set, the reason in its place. */
  'aria-description'?: MaybeReactive<string | undefined>;
  disabled?: MaybeReactive<boolean | undefined>;
  /** A disclosure's state (`aria-expanded`): it shows or hides what `aria-controls` names. */
  'aria-expanded'?: MaybeReactive<boolean | undefined>;
  /** The id of what it shows or hides. */
  'aria-controls'?: MaybeReactive<string | undefined>;
  /** It opens a menu (`aria-haspopup`), its `aria-expanded` saying whether it is open. */
  'aria-haspopup'?: 'menu' | 'dialog' | 'listbox';
  /**
   * In a row's trailing actions: the button says a state of the row (an eye showing it is hidden), so it shows while the
   * row is idle; the others show on the row's hover (`data-row-state`, styles §8.5).
   */
  rowState?: MaybeReactive<boolean | undefined>;
  /**
   * A row's async state (styles §8.5): from the press until its work settles (`Pending`), a spinner in place of its
   * icon, inert to a press but focusable (`aria-disabled`), `aria-busy`, and shown in a row while idle (a state of the
   * row, `data-row-state`).
   */
  busy?: MaybeReactive<boolean | undefined>;
  /** Stretches across its container (the apply button ending a form). */
  block?: boolean;
  class?: string;
  /** A press. With an `action`: the event before it runs, for the page (a row's `stopPropagation`). */
  onClick?: (e: MouseEvent) => void;
  /**
   * The app's `data-*` attributes (a test id, a key for its own delegation): written on the button, a reactive one
   * followed, `undefined` removing it. The button's own (`data-tip`, `data-icon-only`, `data-row-state`) stay its.
   */
  [key: `data-${string}`]: MaybeReactive<string | undefined>;
}

/** What a press does as an action, which says its own key, state and reason. */
interface ButtonAction {
  /**
   * What a press does (action §1), in place of `onClick`: the button says the action's name, icon, key, state and reason,
   * always as they are; what is given beside it (an `icon`, a `variant`, children in place of its words) is shown
   * instead. One that names a command nobody registered draws nothing. A part that read its action gives what it read.
   */
  action: Action | ActionReader;
  /** Reads an `action` that names a command (the app's command manager). */
  source?: ActionSource;
  /** Shows the action's words beside its icon; without it (and without children) the icon alone. */
  labelled?: boolean;
  'aria-keyshortcuts'?: undefined;
  reason?: undefined;
  pressed?: undefined;
}

/** A button of its own (`onClick`), with what it says given beside it. */
interface ButtonPress {
  action?: undefined;
  source?: undefined;
  labelled?: undefined;
  /** The key that does the same (`aria-keyshortcuts`, ARIA's syntax: `Control+K`). */
  'aria-keyshortcuts'?: MaybeReactive<string | undefined>;
  /**
   * Why it cannot run now (styles §8.5, actions): while set, greyed and inert to a press but still focusable
   * (`aria-disabled`), the reason its tooltip and its accessible description, so a pointer and a reader both learn why.
   * Preferred over `disabled` for an action a person expects to press.
   */
  reason?: MaybeReactive<string | undefined>;
  /** A toggle button's state (`aria-pressed`). */
  pressed?: MaybeReactive<boolean | undefined>;
}

export type ButtonProps = ButtonLook & (ButtonAction | ButtonPress);

export function Button(props: ButtonProps) {
  return props.action ? actionButton(props) : draw(props);
}

/** A button of an action (action §4): what it says is the action's, as it is now. */
function actionButton(props: ButtonLook & ButtonAction): Child {
  const { action, source, labelled, title, ...given } = props;
  const reader = 'now' in action ? action : readAction(action, source);
  // an icon may come and go: its slot is there, hidden without one
  const live = reader.sources.length > 0;
  const says = title === undefined ? undefined : held(title, undefined);
  const now = derive([...reader.sources], () => reader.now());
  const of = <T,>(f: (now: ActionNow) => T) => derive(now, (n) => n && f(n));
  const button = () => {
    const first = now.value;
    const words = props.children ?? (labelled ? of((n) => n.label) : undefined);
    return draw(
      {
        ...(first?.danger ? { variant: 'danger' } : {}),
        ...(first?.icon || live
          ? { icon: <Show when={of((n) => n.icon)}>{(name: IconRef) => <Icon name={name} />}</Show> }
          : {}),
        ...given,
        ...(words === undefined ? {} : { children: words }),
        title: says ? derive([now, says], (n, t) => n && actionTip(n, t)) : of((n) => actionTip(n)),
        ...(words === undefined && !given['aria-label'] ? { 'aria-label': of(actionName) } : {}),
        'aria-keyshortcuts': of((n) => actionKeys(n)?.aria),
        reason: of((n) => n.reason),
        pressed: of((n) => n.on),
      },
      (at) => reader.press(at),
      live && !given.icon ? derive(now, (n) => !n?.icon) : undefined,
    );
  };
  // one that may read as none (a command's, or what a part read of one) is drawn while it is there (action §2)
  return 'now' in action || isCommandAction(action) ? <Show when={derive(now, (n) => !!n)}>{button}</Show> : button();
}

/** The button; `press`: its action's (it knows whether it runs), after `onClick`; `iconless`: its icon's slot is empty. */
function draw(props: ButtonLook & ButtonPress, press?: (at: HTMLElement) => void, iconless?: ReadonlyState<boolean>) {
  const reason = props.reason;
  const busy = props.busy === undefined ? undefined : held(props.busy, false);
  const rowState =
    busy === undefined
      ? props.rowState
      : props.rowState === undefined
        ? busy
        : derive([busy, held(props.rowState, false)], (b, r) => !!(b || r));
  // greyed and inert to a press, but focusable (`aria-disabled`): a reason, or busy (a keyboard's press keeps its focus
  // through the work; native `disabled` would drop it to the page's body)
  const blocked =
    reason === undefined && busy === undefined
      ? undefined
      : derive([held(reason, undefined), busy ?? held(false, false)], (r, b) => (r || b ? 'true' : undefined));
  const tip =
    reason === undefined
      ? props.title
      : derive([held(reason, undefined), held(props.title, undefined)], (r, t) => r || t);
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
      {...dataAttributes(props)}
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
      data-tip={tip}
      data-icon-only={iconOnly ? '' : undefined}
      aria-label={props['aria-label'] ?? (iconOnly ? props.title : undefined)}
      aria-description={
        reason === undefined
          ? props['aria-description']
          : derive([held(reason, undefined), held(props['aria-description'], undefined)], (r, d) => r || d || undefined)
      }
      aria-disabled={blocked}
      aria-keyshortcuts={props['aria-keyshortcuts']}
      disabled={props.disabled}
      aria-busy={busy === undefined ? undefined : derive(busy, (b) => (b ? 'true' : undefined))}
      aria-pressed={props.pressed}
      aria-expanded={props['aria-expanded']}
      aria-controls={props['aria-controls']}
      aria-haspopup={props['aria-haspopup']}
      data-row-state={rowState === undefined ? undefined : derive(held(rowState, false), (v) => (v ? '' : undefined))}
      onClick={(e: MouseEvent) => {
        if (busy?.value) return;
        if (press) {
          props.onClick?.(e);
          return press(e.currentTarget as HTMLElement);
        }
        if (reason !== undefined && held(reason, undefined).value) return;
        props.onClick?.(e);
      }}
    >
      {props.icon !== undefined ? (
        <span class={classes.icon} hidden={iconless}>
          {busy === undefined ? (
            iconOf(props.icon)
          ) : (
            // the spinner in the icon's place while busy, the same box (nothing moves); the icon kept, only hidden
            // (a node made once, a region of the host's: drawn again, it would be empty)
            <>
              <span class={classes.iconPart} hidden={busy}>
                {iconOf(props.icon)}
              </span>
              <Show when={busy}>{() => <Icon name={lucideLoaderCircle} class={classes.spin} />}</Show>
            </>
          )}
        </span>
      ) : null}
      {props.children}
    </button>
  );
}

/** A registered icon's name drawn as its `Icon`, a node as it is. */
const iconOf = (icon: IconOrNode): Child => (typeof icon === 'string' ? <Icon name={icon as IconRef} /> : icon);

export interface OverlayButtonProps {
  /** The accessible name and the tooltip (required: the chip shows an icon only). */
  label: string;
  /** A registered icon's name or a glyph (`x` by default). */
  icon?: IconRef;
  /** Where it sits on the drawing (`left`, `top`, `display`): the caller places it, the pattern draws it. */
  style?: MaybeReactive<string>;
  class?: string;
  onClick?: (e: MouseEvent) => void;
  /** The app's `data-*` attributes, as `Button`'s: written, a reactive one followed, `undefined` removing it. */
  [key: `data-${string}`]: MaybeReactive<string | undefined>;
}

/**
 * A control on a drawing (styles §8.5): a small round chip over a plot or a canvas (a box's ✕ at its corner), drawn to
 * read over any pixels (a dark fill, a light ring); focusable, named. Positioned absolutely by the caller, beside the
 * drawing (not in it), so the drawing's own listeners never see its press; the press still bubbles (a tooltip hides).
 */
export function OverlayButton(props: OverlayButtonProps) {
  return (
    <button
      {...dataAttributes(props)}
      type="button"
      class={[classes.overlay, props.class ?? ''].filter(Boolean).join(' ')}
      style={props.style}
      data-tip={props.label}
      aria-label={props.label}
      onClick={props.onClick}
    >
      <Icon name={props.icon ?? lucideX} />
    </button>
  ) as HTMLButtonElement;
}

/**
 * A button about to go (it ends the state that shows it: a Reset once nothing differs, a Done that stops a mode): when it
 * holds the focus, the focus moves to `to` first, a stable place beside it (the eye, the mode's own toggle), never to
 * the page's body (styles §8.5, the shared rule for a control that removes itself).
 */
export function passFocus(from: Element | null | undefined, to: () => HTMLElement | null | undefined): void {
  if (!from?.contains(from.ownerDocument.activeElement)) return;
  to()?.focus();
}

/** Where an action stands in an `ActionToolbar`, and how much of it shows. */
export interface ActionToolbarPlace {
  readonly id: string;
  /** A menu's shorter label ("Expand" for "Expand to"); the full one stays its name and tooltip. */
  readonly short?: string;
  /** It opens a menu: its (short) label always shown, a chevron after it, `aria-haspopup`. */
  readonly menu?: boolean;
  /** Its label always shown (an action whose icon says too little alone: Cut away the outside, Clear all). */
  readonly labelled?: boolean;
  /** What it does, in its tooltip while it can run (default: its name). */
  readonly tip?: MaybeReactive<string | undefined>;
  /** The first of a group: a gap before it where the toolbar has room. */
  readonly groupStart?: boolean;
  /**
   * The app's `data-*` attributes on its button, as `Button`'s: written, a reactive one followed, `undefined` removing
   * it. `data-action` is the toolbar's (the action's `id`).
   */
  readonly [key: `data-${string}`]: MaybeReactive<string | undefined>;
}

/**
 * An `ActionToolbar`'s button: an action (action §1) and its place. Its label is the verb: the accessible name and the
 * tooltip; the words where the toolbar is wide enough (or always, a menu's).
 */
export type ActionToolbarItem = Action & ActionToolbarPlace;

/**
 * A block's actions as one row (styles §8.5, actions vs content): on the text column at a control's height; a plain
 * action an icon button named by its verb (its tooltip), its label shown from 400 px of toolbar (a container query); a
 * menu action its short label and a chevron; groups a gap apart where there is room; wrapping by whole buttons where
 * even the icons do not fit. Content stays rows; an action is never drawn as text.
 */
export function ActionToolbar(props: {
  label: string;
  actions: readonly ActionToolbarItem[];
  /** Reads the actions that name a command (action §2). */
  source?: ActionSource;
  class?: string;
  /**
   * An icon strip (styles §10): icon-only actions as the cells of a well sharing its width, the size of every icon strip
   * (`--msui-strip-height`, `--msui-strip-icon`: as `Segmented`'s lg), never labelled (a kind to start: Measure's).
   */
  strip?: boolean;
}) {
  return (
    <div
      class={['msui-block', classes.toolbar, props.class ?? ''].filter(Boolean).join(' ')}
      role="toolbar"
      aria-label={props.label}
      data-strip={props.strip ? '' : undefined}
    >
      {props.actions.map((a) => {
        const reader = readAction(a, props.source);
        const label = reader.sources.length
          ? derive([...reader.sources], () => reader.now()?.label ?? '')
          : (reader.now()?.label ?? '');
        const button = () => (
          <Button
            {...dataAttributes(a)}
            size="sm"
            action={reader}
            // a menu's words and chevron say it: no icon
            {...(a.menu ? { icon: undefined } : {})}
            title={a.tip}
            aria-label={label}
            data-action={a.id}
            // an icon alone where the toolbar is narrow (its stylesheet)
            data-icon-tool={a.menu || a.labelled ? undefined : ''}
            data-group-start={a.groupStart ? '' : undefined}
            {...(a.menu ? { 'aria-haspopup': 'menu', 'aria-expanded': false } : {})}
          >
            <span class={classes.toolLabel} data-hideable={a.menu || a.labelled ? undefined : ''}>
              {a.menu ? (a.short ?? label) : label}
            </span>
            {a.menu ? (
              <span class={classes.toolChevron}>
                <Icon name={lucideChevronDown} />
              </span>
            ) : null}
          </Button>
        );
        return a.command === undefined ? (
          button()
        ) : (
          <Show when={derive([...reader.sources], () => !!reader.now())}>{button}</Show>
        );
      })}
    </div>
  );
}
