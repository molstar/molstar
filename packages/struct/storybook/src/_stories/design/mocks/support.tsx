/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stage of the design mocks (Struct*/Viewer/Design/Mocks/…): the walk's patterns drawn before they are built. A
// mock page shows its places (the states: a view, empty, long text, narrow) in light and in dark (right to left is the
// document's: the layout check's pass, Storybook's direction), then
// what it decides and what it asks, one line each. Inside a place only `@molstar/ui` draws, except the parts this file
// draws as proposals (each `Proposed` where shown, its look in `proposedStyles`): the action bar, the concise fold, a
// row's options, the toast's timer band. Stub models only, no plugin. The pages wrap to a phone's width (no frame of a
// fixed width), so the layout check lays them out at 390 px as they are.

import { derive, State } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { type Child, defineElements, onCleanup, Show } from '@molstar/ui/dom';
import { UiElement } from '@molstar/ui/elements/ui-element';

export { openRowMenu, rowMenu, View } from '../../patterns/support.js';

class MocksRoot extends UiElement<() => Child> {
  static readonly tag = 'struct-mocks-root';
  protected render(content: () => Child): Child {
    return content();
  }
}

defineElements([MocksRoot]);

/**
 * The proposed parts' looks, scoped to the mocks' roots: tokens only, each the least that shows the rule. They go
 * when `@molstar/ui` has the part (the report lists each as a question).
 */
const proposedStyles = `
struct-mocks-root .mk-actions {
  display: grid;
  grid-template-columns: repeat(auto-fit, minmax(min(100%, calc(28 * var(--msui-unit))), 1fr));
  gap: var(--msui-space-1);
}
struct-mocks-root .mk-actions[data-wide] { grid-template-columns: repeat(auto-fit, minmax(min(100%, calc(44 * var(--msui-unit))), 1fr)); }
struct-mocks-root .mk-actions > button { justify-content: flex-start; min-width: 0; }
struct-mocks-root .mk-actions .mk-action-label { min-width: 0; overflow: hidden; text-overflow: ellipsis; }
struct-mocks-root .mk-actions .mk-chevron-end { display: inline-flex; margin-inline-start: auto; }
struct-mocks-root .mk-tools { container-type: inline-size; display: flex; flex-wrap: wrap; align-items: center; gap: var(--msui-space-1); min-width: 0; }
@container (width >= 300px) { struct-mocks-root .mk-tools > [data-group-start]:not(:first-child) { margin-inline-start: var(--msui-space-2); } }
struct-mocks-root .mk-tools .mk-tool-chevron { display: inline-flex; }
@container (width < 400px) {
  struct-mocks-root .mk-tools .mk-tool-label[data-hideable] { display: none; }
  struct-mocks-root .mk-tools > button[data-icon-tool] { width: var(--msui-control-height); padding: 0; }
}
struct-mocks-root button[aria-disabled="true"],
struct-mocks-root button[aria-disabled="true"]:hover { color: var(--msui-text-subtle); background: var(--msui-control); box-shadow: none; }
struct-mocks-root button[data-mk-hover] { background: var(--msui-control-hover); }
struct-mocks-root button[data-mk-focus] { outline: 2px solid var(--msui-focus); outline-offset: 1px; }

struct-mocks-root .mk-fold { display: grid; min-width: 0; }
struct-mocks-root .mk-fold-line { display: flex; align-items: center; gap: var(--msui-space-1); min-width: 0; }
struct-mocks-root .mk-fold-head { flex: 0 1 auto; }
struct-mocks-root .mk-fold-head {
  --msui-icon-size: var(--msui-icon-sm);
  display: flex; align-items: center; gap: var(--msui-space-1); min-width: 0;
  min-height: var(--msui-row); color: var(--msui-text-muted); text-align: start;
}
struct-mocks-root .mk-fold-head:hover { color: var(--msui-text); }
struct-mocks-root .mk-fold-chevron { display: inline-flex; flex: none; color: var(--msui-text-subtle); transition: transform var(--msui-motion-fast) var(--msui-ease); }
struct-mocks-root .mk-fold-chevron:dir(rtl) { transform: scaleX(-1); }
struct-mocks-root .mk-fold-head[aria-expanded="true"] .mk-fold-chevron { transform: rotate(90deg); }
struct-mocks-root .mk-fold-title { min-width: 0; white-space: nowrap; overflow: hidden; text-overflow: ellipsis; }
struct-mocks-root .mk-fold-meta { flex: 1 1 0; color: var(--msui-text-subtle); white-space: nowrap; overflow: hidden; text-overflow: ellipsis; min-width: 0; }
struct-mocks-root .mk-fold-body { display: grid; gap: var(--msui-space-1); padding-inline-start: var(--msui-form-indent); min-width: 0; }
struct-mocks-root .mk-fold-body > .msui-params-params-form-form { margin-inline-start: calc(-1 * (var(--msui-inner) + var(--msui-form-indent))); --msui-params-level: 1; }
struct-mocks-root .mk-fold-body > .msui-params-params-form-form { margin-inline-end: calc(-1 * var(--msui-inner)); }
struct-mocks-root .mk-row-options {
  --mk-row-text: calc(var(--msui-inner) + var(--msui-icon-slot) + var(--msui-icon-gap));
  display: grid; gap: var(--msui-space-1); min-width: 0;
  margin-block: var(--msui-space-1) var(--msui-space-2);
  margin-inline: var(--mk-row-text) var(--msui-inner);
  padding-block: var(--msui-space-1);
  border-radius: var(--msui-radius-md);
  background: var(--msui-surface);
}
struct-mocks-root .mk-row-options > .msui-params-params-form-form { margin-inline: calc(-1 * var(--mk-row-text)) calc(-1 * var(--msui-inner)); }
struct-mocks-root .mk-row-options .msui-params-params-form-label { padding-inline-start: var(--mk-row-text); }
struct-mocks-root .mk-row-options .mk-fold-body > .msui-params-params-form-form { margin-inline: calc(-1 * (var(--mk-row-text) + var(--msui-inner) + var(--msui-form-indent))) calc(-2 * var(--msui-inner)); }
struct-mocks-root .mk-row-options .mk-fold-body .msui-params-params-form-label { padding-inline-start: calc(var(--mk-row-text) + var(--msui-form-indent)); }
@container (width < 220px) {
  struct-mocks-root .mk-row-options .msui-params-params-form-control { margin-inline: var(--mk-row-text) var(--msui-inner); }
  struct-mocks-root .mk-row-options .mk-fold-body .msui-params-params-form-control { margin-inline-start: calc(var(--mk-row-text) + var(--msui-form-indent)); }
}

struct-mocks-root .mk-hint { color: var(--msui-text-muted); font-size: var(--msui-text-xs); line-height: var(--msui-leading-xs); min-width: 0; }
struct-mocks-root .mk-hint button { color: var(--msui-text); text-decoration: underline dotted var(--msui-accent); text-underline-offset: 2px; }

struct-mocks-root .mk-toast {
  position: relative; display: flex; align-items: center; gap: var(--msui-space-2); max-width: 100%; min-width: 0;
  padding: var(--msui-space-1) var(--msui-space-1) var(--msui-space-1) var(--msui-space-3);
  border-radius: var(--msui-radius-lg); background: var(--msui-surface-raised); color: var(--msui-text);
  box-shadow: var(--msui-shadow-float); overflow: hidden;
}
struct-mocks-root .mk-toast-text { flex: 1; min-width: 0; white-space: nowrap; overflow: hidden; text-overflow: ellipsis; }
struct-mocks-root .mk-toast-icon { display: inline-flex; flex: none; color: var(--msui-text-muted); }
struct-mocks-root .mk-toast-band {
  position: absolute; inset-inline: 0; bottom: 0; height: 2px; background: var(--msui-text-subtle);
  transform-origin: left center; animation: mk-drain var(--mk-ms, 8s) linear forwards;
}
struct-mocks-root .mk-toast-band:dir(rtl) { transform-origin: right center; }
struct-mocks-root .mk-toast:is(:hover, :focus-within, [data-mk-held]) .mk-toast-band { animation-play-state: paused; }
struct-mocks-root .mk-toast[data-mk-still] .mk-toast-band { animation: none; }
@media (prefers-reduced-motion: reduce) { struct-mocks-root .mk-toast-band { animation: none; } }
@keyframes mk-drain { from { transform: scaleX(1); } to { transform: scaleX(0); } }
`;

/** A Storybook `render` result for a mock page, on the theme's base color. */
export function mocks(content: () => Child): HTMLElement {
  const el = document.createElement(MocksRoot.tag) as MocksRoot;
  el.style.cssText =
    'display: block; min-height: 100vh; background: var(--msui-bg); color: var(--msui-text); font: var(--msui-text-sm) / var(--msui-leading-sm) var(--msui-font-sans);';
  el.model = () => (
    <>
      <style>{proposedStyles}</style>
      {content()}
    </>
  );
  return el;
}

/** Where a place is drawn: its theme and direction (each column draws the places again). */
export interface MockColumn {
  readonly theme: 'light' | 'dark';
  readonly rtl: boolean;
}

const columnStyle =
  'display: grid; grid-template-columns: minmax(0, 1fr); gap: var(--msui-space-3); align-content: start; min-width: 0; padding: var(--msui-space-4); background: var(--msui-bg); color: var(--msui-text);';
const headingStyle =
  'margin: 0; font-size: var(--msui-text-xs); line-height: var(--msui-leading-xs); font-weight: var(--msui-weight-strong); color: var(--msui-text-muted);';
const listStyle =
  'margin: 0; padding: var(--msui-space-4); display: grid; gap: var(--msui-space-1); list-style: none; max-width: 960px; color: var(--msui-text-muted); font-size: var(--msui-text-xs); line-height: var(--msui-leading-xs); border-top: 1px solid var(--msui-line); overflow-wrap: anywhere;';

/**
 * A mock page: its places in light and in dark, each column its own instance; then what the
 * mock decides and what it asks the author, one line each.
 */
export function MockPage(props: {
  decides: readonly string[];
  questions?: readonly string[];
  children: (column: MockColumn) => Child;
}) {
  const columns: { label: string; column: MockColumn }[] = [
    { label: 'Light', column: { theme: 'light', rtl: false } },
    { label: 'Dark', column: { theme: 'dark', rtl: false } },
  ];
  return (
    <div style="display: grid; grid-template-columns: minmax(0, 1fr); align-content: start;">
      {columns.map(({ label, column }) => (
        <section
          data-msui-theme={column.theme}
          dir={column.rtl ? 'rtl' : undefined}
          data-mock-column={label}
          style={columnStyle}
          aria-label={label}
        >
          <h2 style={headingStyle}>{label}</h2>
          <div style="display: flex; flex-wrap: wrap; gap: var(--msui-space-4); align-items: start; min-width: 0;">
            {props.children(column)}
          </div>
        </section>
      ))}
      <ul style={listStyle} data-mock="decides">
        {props.decides.map((d) => (
          <li>Decides: {d}</li>
        ))}
        {(props.questions ?? []).map((q) => (
          <li>Question: {q}</li>
        ))}
      </ul>
    </div>
  );
}

/**
 * A labelled place: a caption (the state it shows) over what it holds. Today's look, drawn for compare, is a
 * counter-example: the layout check skips it (`data-layout-skip`), as the do-and-don't pages.
 */
export function Place(props: { label: string; children: Child }) {
  return (
    <figure
      data-layout-skip={props.label.startsWith('Today') ? '' : undefined}
      style="display: grid; grid-template-columns: minmax(0, 1fr); gap: var(--msui-space-2); margin: 0; align-content: start; min-width: 0; max-width: 100%;"
    >
      <figcaption style={headingStyle}>{props.label}</figcaption>
      {props.children}
    </figure>
  );
}

/** A docked panel's place (the shell draws it in the viewer): its surface, the hairline toward the stage. */
export function Docked(props: { width?: number; height: number; children: Child }) {
  return (
    <div
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      data-docked=""
      data-tip-edge="left"
      style={`position: relative; display: flex; flex-direction: column; flex: none; width: ${props.width ?? 280}px; max-width: 100%; height: ${props.height}px; background: var(--msui-surface); color: var(--msui-text); box-shadow: -1px 0 0 var(--msui-line);`}
    >
      {props.children}
    </div>
  );
}

/**
 * The stage's place (the canvas the chrome floats on): the sunken surface at a width that shrinks to the page's, a
 * positioned box the floating parts are placed in.
 */
export function Stage(props: { width?: number; height: number; children?: Child }) {
  return (
    <div
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      data-mock-stage=""
      style={`position: relative; display: flex; flex-direction: column; width: ${props.width ?? 560}px; max-width: 100%; height: ${props.height}px; overflow: hidden; background: var(--msui-surface-sunken); color: var(--msui-text); box-shadow: inset 0 0 0 1px var(--msui-line);`}
    >
      {props.children ?? null}
    </div>
  );
}

/** A stand-in structure drawn on a stage (data colors: they keep their values in every theme). */
export function Molecule(props: { size?: number; dim?: boolean }) {
  const size = props.size ?? 180;
  const balls: [number, number, number, string][] = [
    [40, 50, 18, '#1b9e77'],
    [62, 38, 16, '#1b9e77'],
    [80, 58, 18, '#1b9e77'],
    [56, 70, 17, '#d95f02'],
    [34, 76, 15, '#1b9e77'],
    [74, 84, 16, '#7570b3'],
    [98, 74, 14, '#7570b3'],
    [100, 44, 15, '#1b9e77'],
    [118, 60, 16, '#7570b3'],
    [116, 90, 14, '#d95f02'],
  ];
  return (
    <svg
      viewBox="0 0 150 120"
      width={size}
      height={(size * 120) / 150}
      aria-hidden="true"
      style={`display: block; max-width: 100%; opacity: ${props.dim ? 0.35 : 1};`}
    >
      {balls.map(([cx, cy, r, fill]) => (
        <circle cx={cx} cy={cy} r={r} fill={fill} />
      ))}
    </svg>
  );
}

// ---------------------------------------------------------------------------------------------------------------------
// The proposed parts

/** An action (proposed: `Button`'s `reason`): disabled, it stays focusable and says why in its tooltip. */
export interface MockAction {
  readonly id: string;
  readonly label: string;
  readonly icon: IconName;
  /** Opens a menu (a chevron after the label). */
  readonly menu?: boolean;
  /** Why it cannot run now: greyed, still focusable (`aria-disabled`), the reason its tooltip and description. */
  readonly reason?: string;
  /** What it does, its tooltip while it can run. */
  readonly tip?: string;
  /** Drawn in a forced state (the states place). */
  readonly forced?: 'hover' | 'pressed' | 'focus';
  /** In a toolbar: the label shown on a menu button when shorter than the verb (“Expand” for “Expand to”). */
  readonly short?: string;
  /** In a toolbar: the first of a group (a gap before it where there is room). */
  readonly groupStart?: boolean;
  readonly run?: () => void;
}

/** One action button: an icon, a label, a menu's chevron; disabled with its reason. */
export function ActionButton(props: { action: MockAction; iconOnly?: boolean }) {
  const a = props.action;
  const el = (
    <Button
      icon={a.icon}
      title={a.reason ?? a.tip ?? (props.iconOnly ? a.label : undefined)}
      aria-label={props.iconOnly ? a.label : undefined}
      aria-description={a.reason}
      pressed={a.forced === 'pressed' ? true : undefined}
      onClick={() => {
        if (!a.reason) a.run?.();
      }}
    >
      {props.iconOnly ? undefined : (
        <>
          <span class="mk-action-label" data-tip-overflow="">
            {a.label}
          </span>
          {a.menu ? (
            <span class="mk-chevron-end">
              <Icon name="chevron-down" />
            </span>
          ) : null}
        </>
      )}
    </Button>
  ) as HTMLElement;
  if (a.reason) el.setAttribute('aria-disabled', 'true');
  if (a.menu) el.setAttribute('aria-haspopup', 'menu');
  if (a.forced === 'hover') el.setAttribute('data-mk-hover', '');
  if (a.forced === 'focus') el.setAttribute('data-mk-focus', '');
  return el;
}

/**
 * The action bar (proposed: `@molstar/ui`'s `ActionBar`): a block's actions as buttons on the text column, an even
 * grid of whole buttons (as many on a line as fit, each the same width: L3), never text rows.
 */
export function ActionBar(props: { label: string; actions: readonly MockAction[]; wide?: boolean }) {
  return (
    <div class="mk-actions msui-block" data-wide={props.wide ? '' : undefined} role="toolbar" aria-label={props.label}>
      {props.actions.map((a) => (
        <ActionButton action={a} />
      ))}
    </div>
  );
}

/**
 * The action toolbar (proposed: `@molstar/ui`'s toolbar of actions, the shared one): one row on the text column, at
 * control height. A plain action is an icon button (its verb its accessible name and tooltip), its label shown only
 * where the toolbar is wide enough (a container query); a menu action keeps its short label and its chevron. Groups a
 * gap apart; it wraps by whole buttons where even the icons do not fit.
 */
export function ActionToolbar(props: { label: string; actions: readonly MockAction[] }) {
  return (
    <div class="mk-tools msui-block" role="toolbar" aria-label={props.label}>
      {props.actions.map((a) => {
        const el = (
          <Button
            size="sm"
            icon={a.menu ? undefined : a.icon}
            title={a.reason ?? a.tip ?? a.label}
            aria-label={a.label}
            aria-description={a.reason}
            pressed={a.forced === 'pressed' ? true : undefined}
            onClick={() => {
              if (!a.reason) a.run?.();
            }}
          >
            <span class="mk-tool-label" data-hideable={a.menu ? undefined : ''}>
              {a.menu ? (a.short ?? a.label) : a.label}
            </span>
            {a.menu ? (
              <span class="mk-tool-chevron">
                <Icon name="chevron-down" />
              </span>
            ) : null}
          </Button>
        ) as HTMLElement;
        if (!a.menu) el.setAttribute('data-icon-tool', '');
        if (a.groupStart) el.setAttribute('data-group-start', '');
        if (a.reason) el.setAttribute('aria-disabled', 'true');
        if (a.menu) el.setAttribute('aria-haspopup', 'menu');
        if (a.forced === 'hover') el.setAttribute('data-mk-hover', '');
        if (a.forced === 'focus') el.setAttribute('data-mk-focus', '');
        return el;
      })}
    </div>
  );
}

/**
 * The concise fold (proposed: a sub-panel's fold, as the params form's group fold): its label muted with a chevron
 * right after it, a muted meta after that (what differs), the child inset a form level under it.
 */
export function ConciseFold(props: {
  title: string;
  meta?: string;
  open?: boolean;
  /** A fold on the text column (`.msui-block`): false inside a form that pads it already. */
  block?: boolean;
  children: () => Child;
}) {
  const open = new State(!!props.open);
  return (
    <div class={props.block === false ? 'mk-fold' : 'mk-fold msui-block'}>
      <div class="mk-fold-line">
        <button
          type="button"
          class="mk-fold-head"
          aria-expanded={derive(open, (o) => String(o))}
          onClick={() => open.set(!open.value)}
        >
          <span class="mk-fold-title" data-tip-overflow="">
            {props.title}
          </span>
          <span class="mk-fold-chevron">
            <Icon name="chevron-right" />
          </span>
        </button>
        {props.meta ? (
          <span class="mk-fold-meta" data-tip-overflow="">
            {props.meta}
          </span>
        ) : null}
      </div>
      <Show when={open}>{() => <div class="mk-fold-body">{props.children()}</div>}</Show>
    </div>
  );
}

/**
 * A row's options unfolded under it (proposed): a well whose start edge is on the row's text column (under its label),
 * its content at the normal inner padding; its forms keep the section's value column (their labels indented).
 */
export function RowOptions(props: { children: Child }) {
  return <div class="mk-row-options">{props.children}</div>;
}

/** A muted hint with a command link (a link in the text color, a dotted accent underline). */
export function Hint(props: { text: string; link?: string; after?: string }) {
  return (
    <p class="mk-hint msui-block" style="margin: 0;">
      {props.text}
      {props.link ? (
        <>
          {' '}
          <button type="button">{props.link}</button>
        </>
      ) : null}
      {props.after ?? ''}
    </p>
  );
}
