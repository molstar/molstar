/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The frame every design mock sits in: a UI root (styles adopted, bindings disposed with the story), the mock itself,
// and under it the commands it ran (so a reviewer sees that every action is a command) and its design notes (what the
// mock showed about the drafts: gaps, questions). Crude on purpose: the mocks are for the design gate, deleted when the
// built view lands.

import { type Child, defineElements, For } from '@molstar/ui/dom';
import { UiElement } from '@molstar/ui/elements/ui-element';
import type { ReadonlyState } from '@molstar/core/reactive';

/** A run as a mock's plugin lists it. */
interface MockRun {
  readonly id: string;
  readonly args: unknown;
  readonly seq: number;
  readonly result: { readonly ok: boolean; readonly changed?: boolean; readonly class?: string };
}

/** A mock's plugin: the runs it lists. */
interface MockPlugin {
  readonly models: { readonly runs: ReadonlyState<readonly MockRun[]> };
}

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

/** The commands a mock ran, newest last: id, args and the result's class. */
export function RanStrip(props: { plugin: MockPlugin }) {
  return (
    <div style={strip} data-mock="ran">
      <strong style="color: var(--msui-text);">Commands run</strong>
      <For
        each={props.plugin.models.runs}
        by={(run) => run.seq}
        fallback={() => <span>None yet: every action here runs a command.</span>}
      >
        {(run) => (
          <code>
            {run.id} {JSON.stringify(run.args)} →{' '}
            {run.result.ok ? (run.result.changed ? 'ok' : 'ok, unchanged') : run.result.class}
          </code>
        )}
      </For>
    </div>
  );
}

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

/**
 * The banner over every mock: a reference that shows the flow, not the source of truth (the author, 2026-11-24). The
 * drafts decide behavior and `@molstar/ui` the look; where the mock differs from either, the mock is wrong.
 */
export function ReferenceBanner() {
  return (
    <div style={strip} data-mock="banner" role="note">
      <strong style="color: var(--msui-text);">Reference mock</strong>
      <span>
        It shows the flow, with fake data. The drafts decide what the viewer does and @molstar/ui how it looks; where
        this differs, the mock is wrong.
      </span>
    </div>
  );
}

/** A mock in a fixed box (the viewer's size), the reference banner above, its ran strip and notes below. */
export function MockFrame(props: {
  plugin?: MockPlugin;
  width?: string;
  /** The least width the mock's layout is drawn for (a desktop page): a page narrower scrolls, its frame stays. */
  minWidth?: string;
  height?: string;
  notes?: readonly string[];
  children: Child;
}) {
  return (
    <div style="display: grid; align-content: start;">
      <ReferenceBanner />
      <div
        // a frame of a given size is the layout check's to measure at that size (viewer › Visual language › Layout)
        data-layout-frame={/px$/.test(props.minWidth ?? props.width ?? '') ? '' : undefined}
        style={`width: ${props.width ?? '100%'};${props.minWidth ? ` min-width: ${props.minWidth};` : ''} height: ${props.height ?? '640px'}; display: flex; overflow: hidden; border-bottom: 1px solid var(--msui-line);`}
      >
        {props.children}
      </div>
      {props.plugin ? <RanStrip plugin={props.plugin} /> : null}
      {props.notes?.length ? <DesignNotes notes={props.notes} /> : null}
    </div>
  );
}
