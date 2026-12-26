/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A part's view and its `when` (viewer › Places), for whatever mounts one: the viewer, a panel alone. Apart from the
// viewer's own parts, which it must not bring.

import { listen, type ReadonlyState, State } from '@molstar/core/reactive';
import type { ViewRenderer, ViewScope } from '@molstar/ui/dom';
import type { ShellSection, ShellViewContext } from '@molstar/ui/shell/shell-model';
import type { StructPlugin } from '@molstar/struct-plugin';
import { warnThrew, type When, whenOf } from './guards.js';
import type { SectionOn, SectionPart } from './spec.js';

/**
 * A place entry's `when` as a state, asked once: one that throws, then or later, does not hold (the entry left out),
 * said once (`struct.place.when-threw`). None without a `when`.
 */
export function placeState<On>(
  plugin: StructPlugin,
  { id, when }: { readonly id: string; readonly when?: When<On> },
  on: On,
): ReadonlyState<boolean> | undefined {
  if (when === undefined) return undefined;
  const answer = whenOf(plugin, id, when, on);
  return typeof answer === 'boolean' ? new State(answer).asReadonly : answer;
}

/**
 * A section's `when` as the shell asks it (viewer › Places, sections): with the view's subject; a state answer followed,
 * its changes the shell's `whenChanged`, until `dispose`; one that throws is false, said once (`struct.place.when-threw`).
 */
export function sectionWhen(
  plugin: StructPlugin,
  id: string,
  when: When<SectionOn>,
): {
  when(ctx: { readonly subject: ReadonlyState<unknown> }): boolean;
  whenChanged: ReadonlyState<number>;
  dispose(): void;
} {
  const changed = new State(0);
  const followed = new Map<ReadonlyState<boolean>, () => void>();
  return {
    when(ctx) {
      const answer = whenOf(plugin, id, when, { plugin, subject: ctx.subject.value });
      if (typeof answer === 'boolean') return answer;
      if (!followed.has(answer))
        followed.set(
          answer,
          listen(answer, () => changed.set(changed.value + 1)),
        );
      return answer.value;
    },
    whenChanged: changed,
    dispose() {
      for (const stop of followed.values()) stop();
      followed.clear();
    },
  };
}

/**
 * Mounts a place entry's view into `host`: one that throws draws nothing, said once (`struct.place.view-threw`, a
 * warning). An extension's view runs as the person, trusted (plugin › Extensions › Trust); this keeps the shell up.
 */
export function mountPlace<C>(
  plugin: StructPlugin,
  id: string,
  view: ViewRenderer<C>,
  host: HTMLElement,
  ctx: C,
  scope: ViewScope,
): () => void {
  try {
    return view.mount(host, ctx, scope);
  } catch (e) {
    warnThrew(plugin, id, 'view', e);
    host.replaceChildren();
    return () => {};
  }
}

/** Parts as the sections of their slots, and what follows their `when`s till `dispose`; `context`: what their views get. */
export function sectionsOf(
  plugin: StructPlugin,
  parts: readonly SectionPart[],
  context: (ctx: ShellViewContext) => object,
): { readonly sections: readonly ShellSection[]; dispose(): void } {
  const whens = parts.map((s) => (s.when === undefined ? undefined : sectionWhen(plugin, s.id, s.when)));
  return {
    sections: parts.map((s, i) => ({
      id: s.id,
      slot: s.place,
      title: s.label,
      ...(s.order !== undefined ? { order: s.order } : {}),
      ...(s.open !== undefined ? { open: s.open } : {}),
      ...(whens[i] ? { when: whens[i].when, whenChanged: whens[i].whenChanged } : {}),
      render: {
        mount: (host, ctx, scope) =>
          mountPlace(plugin, s.id, s.view as ViewRenderer<object>, host, context(ctx), scope),
      },
    })),
    dispose() {
      for (const w of whens) w?.dispose();
    },
  };
}
