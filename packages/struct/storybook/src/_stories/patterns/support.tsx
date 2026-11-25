/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stage of the pattern pages (README.md): a UI root, the pattern in a docked view's place in both themes side by
// side, and the rules it embodies under it, one line each citing its spec section. The page around the panels (the
// theme columns, the rules list) is the story's; what is inside a `Docked` place is the pattern, built from
// `@molstar/ui` only, setting no padding, gap or type of its own.

import { type ContextMenuItem, openContextMenu } from '@molstar/ui/components/context-menu/context-menu';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { type Child, defineElements, domView, onCleanup } from '@molstar/ui/dom';
import { UiElement } from '@molstar/ui/elements/ui-element';
import { ShellModel, type ShellViewDef } from '@molstar/ui/shell/shell-model';
import { ViewFrame } from '@molstar/ui/shell/view-frame';

class PatternRoot extends UiElement<() => Child> {
  static readonly tag = 'struct-pattern-root';
  protected render(content: () => Child): Child {
    return content();
  }
}

defineElements([PatternRoot]);

/** A Storybook `render` result for a pattern page, on the theme's base color. */
export function pattern(content: () => Child): HTMLElement {
  const el = document.createElement(PatternRoot.tag) as PatternRoot;
  el.style.cssText =
    'display: block; min-height: 100vh; background: var(--msui-bg); color: var(--msui-text); font: var(--msui-text-sm) / var(--msui-leading-sm) var(--msui-font-sans);';
  el.model = content;
  return el;
}

/** The narrowest a docked group gets (styles §8.4, `MinGroupSize`) and the width a new one opens at (`DefaultGroupSize`). */
export const NarrowWidth = 180;
export const DefaultWidth = 280;

/**
 * A docked group's place (the shell's, stood in for): its width and height, the panel's surface, the hairline on the
 * main area's side; the side tooltip's edge (`data-tip-edge`), so a cut row's card shows beside it. Its content is one
 * view frame (`View`).
 */
export function Docked(props: { width?: number; height: number; children: Child }) {
  return (
    <div
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      data-pattern-docked=""
      data-tip-edge="right"
      style={`position: relative; display: flex; flex-direction: column; flex: none; width: ${props.width ?? DefaultWidth}px; height: ${props.height}px; background: var(--msui-surface); box-shadow: -1px 0 0 var(--msui-line);`}
    >
      {props.children}
    </div>
  );
}

let next = 0;

/**
 * A view in its own shell: `ViewFrame`, the frame every view is shown in (styles §8.5), docked, with its ✕ (shell §3.1:
 * every frame has one). `head: 'none'` for a frame inside a fill view that the outer header already names.
 */
export function View(props: {
  title: string;
  kind?: string;
  actions?: () => Child;
  /** The view fills its body and scrolls its own parts (a tree; a tree over an inspector). */
  fill?: boolean;
  head?: 'header' | 'none';
  /** No ✕ (a frame nested in a fill view: the outer frame's ✕ closes the view). */
  closable?: boolean;
  view: () => Child;
}) {
  const shell = new ShellModel();
  const id = `struct-pattern-view-${next++}`;
  const def: ShellViewDef = {
    id,
    title: props.title,
    kind: props.kind,
    icon: 'layers',
    fill: props.fill,
    actions: props.actions ? domView(props.actions) : undefined,
    render: domView(props.view),
  };
  shell.registerViews([def]);
  return (
    <ViewFrame
      shell={shell}
      ref={id}
      def={def}
      placement="docked"
      head={props.head}
      onClose={props.closable === false ? undefined : () => {}}
    />
  );
}

/** A row's "…" menu at its button (what every row's menu holds in the patterns: stand-ins). */
export function openRowMenu(anchor: HTMLElement, items: readonly ContextMenuItem[], at?: { x: number; y: number }) {
  const r = anchor.getBoundingClientRect();
  openContextMenu(anchor.closest<HTMLElement>('.msui-root') ?? document.body, at ?? { x: r.left, y: r.bottom }, items);
}

/** The stand-in menu of a row: Focus, Rename, Remove. */
export const rowMenu = (): ContextMenuItem[] => [
  { id: 'focus', label: 'Focus', icon: 'focus', run: () => {} },
  { id: 'rename', label: 'Rename', run: () => {} },
  { id: 'remove', label: 'Remove', icon: 'trash-2', separated: true, run: () => {} },
];

const column =
  'display: grid; gap: var(--msui-space-2); align-content: start; padding: var(--msui-space-4); background: var(--msui-bg); color: var(--msui-text);';
const heading =
  'margin: 0; font-size: var(--msui-text-xs); line-height: var(--msui-leading-xs); font-weight: var(--msui-weight-strong); color: var(--msui-text-muted);';
const stage = 'display: flex; flex-wrap: wrap; gap: var(--msui-space-4); align-items: start;';
const rulesStyle =
  'margin: 0; padding: var(--msui-space-4); display: grid; gap: var(--msui-space-1); list-style: none; max-width: 960px; color: var(--msui-text-muted); font-size: var(--msui-text-xs); line-height: var(--msui-leading-xs); border-top: 1px solid var(--msui-line);';

/** A labelled place on the stage: a caption over one docked panel (the state it shows). */
export function Place(props: { label: string; children: Child }) {
  return (
    <figure style="display: grid; gap: var(--msui-space-2); margin: 0; align-content: start;">
      <figcaption style={heading}>{props.label}</figcaption>
      {props.children}
    </figure>
  );
}

/**
 * A pattern page: the pattern in light and in dark (each its own instance, the subtree's theme, styles §1), then the
 * rules it proves, one line each ("styles §8.5: actions on hover").
 */
export function Page(props: { rules: readonly string[]; children: () => Child }) {
  return (
    <div style="display: grid; align-content: start;">
      <div style="display: flex; flex-wrap: wrap;">
        {(['light', 'dark'] as const).map((theme) => (
          <section data-msui-theme={theme} data-pattern-theme={theme} style={column} aria-label={`In ${theme}`}>
            <h2 style={heading}>{theme === 'light' ? 'Light' : 'Dark'}</h2>
            <div style={stage}>{props.children()}</div>
          </section>
        ))}
      </div>
      <ul style={rulesStyle} data-pattern="rules">
        {props.rules.map((r) => (
          <li>{r}</li>
        ))}
      </ul>
    </div>
  );
}
