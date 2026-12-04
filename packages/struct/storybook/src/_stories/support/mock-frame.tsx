/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What every story sits in: a UI root (styles adopted, bindings disposed with the story) and its notes (what to check,
// gestures, gaps). The design mocks it was made for are gone; the stories of the built viewer keep it.

import { type Child, defineElements } from '@molstar/ui/dom';
import { UiElement } from '@molstar/ui/elements/ui-element';

class MockRoot extends UiElement<() => Child> {
  static readonly tag = 'struct-mock-root';
  protected render(content: () => Child): Child {
    return content();
  }
}

defineElements([MockRoot]);

/** A Storybook `render` result for a mock's JSX, on the theme's base color. */
export function mock(content: () => Child): HTMLElement {
  const el = document.createElement(MockRoot.tag) as MockRoot;
  el.style.cssText =
    'display: block; min-height: 100vh; background: var(--msui-bg); color: var(--msui-text); font: var(--msui-text-sm) / var(--msui-leading-sm) var(--msui-font-sans);';
  el.model = content;
  return el;
}

const strip =
  'display: grid; gap: var(--msui-space-1); padding: var(--msui-space-3) var(--msui-space-4); border-top: 1px solid var(--msui-line); font-size: var(--msui-text-xs); line-height: var(--msui-leading-xs); color: var(--msui-text-muted); min-width: 0; overflow-wrap: anywhere;';

/** What the mock showed about the drafts: one line each, "gap:", "question:" or "check:". */
export function DesignNotes(props: { notes: readonly string[] }) {
  return (
    <div style={strip} data-mock="notes">
      <strong style="color: var(--msui-text);">Design notes</strong>
      {props.notes.map((n) => (
        <span>{n}</span>
      ))}
    </div>
  );
}
