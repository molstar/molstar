/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, listen, type ReadonlyState, State } from '@molstar/core/reactive';
import { Expandable, ExpandableList } from '../components/expandable/expandable.js';
import { effect, onAsked, onCleanup, For, Show } from '../dom/index.js';
import type { ShellSection, ShellViewContext } from './shell-model.js';
import { ViewEmpty } from '../components/view/blocks.js';
import { ViewHost } from './view-frame.js';

/**
 * What a list reads of its app (shell §2, Sections without a shell): the sections of a slot, and which are open. A
 * `ShellModel` is one; so is anything that keeps the two, for a view mounted with no shell.
 */
export interface SectionSource {
  sections(slot: string): ReadonlyState<readonly ShellSection[]>;
  sectionOpen(view: string, section: string): boolean | undefined;
  setSectionOpen(view: string, section: string, open: boolean): void;
}

/** What a list reads of the view it is in; its sections get the whole of what it is given. */
export type SectionListContext = Pick<ShellViewContext, 'ref' | 'subject' | 'focus'>;

/**
 * The sections of a slot (shell §2: extensions add sections to a view, not views), as expandable panels in order: each
 * open as the person left it this session, else open, or folded with `collapsed` (a list read as what can be done). A
 * `show` at a section (`ctx.focus`) opens it and brings it into view. A section shows while its `when` holds. With
 * `empty`, the app's one line for a list that draws nothing: it shows, the sections kept mounted but out of sight, when
 * every section that shows says 0 rows (`ShellSection.count`; one without `count` counts as drawing).
 */
export function SectionList(props: {
  shell: SectionSource;
  slot: string;
  ctx: SectionListContext;
  /** Sections not touched yet start folded (unless their own `open`). */
  collapsed?: boolean;
  /** `flat` inside a view that is already a well (an inspector). */
  variant?: 'well' | 'flat' | 'concise';
  /** What the list says when every section that shows has no rows (the app's words). */
  empty?: string;
}) {
  const { shell } = props;
  // the sections are its source's: made for the context its views get
  const ctx = props.ctx as ShellViewContext;
  const view = ctx.ref;
  // `when` asked again as the subject changes and as any section's `whenChanged` does, the counts read again as any
  // section's `count` changes (followed while the list lives).
  const asked = new State(0);
  const counted = new State(0);
  let stops: (() => void)[] = [];
  effect(shell.sections(props.slot), (all) => {
    for (const stop of stops) stop();
    stops = [
      ...all.filter((s) => s.whenChanged).map((s) => listen(s.whenChanged!, () => asked.set(asked.value + 1))),
      ...all.filter((s) => s.count).map((s) => listen(s.count!, () => counted.set(counted.value + 1))),
    ];
  });
  onCleanup(() => {
    for (const stop of stops) stop();
  });
  const sections = derive([shell.sections(props.slot), ctx.subject, asked], (all) =>
    all.filter((s) => !s.when || s.when(ctx)),
  );
  const nothing = derive([sections, counted], (all) => all.every((s) => s.count?.value === 0));
  // the section asked for: taken by it, also one that comes later, once
  const at = new State<string | undefined>(undefined);
  onAsked(ctx.focus, (f) => at.set(f));
  const list = (
    <ExpandableList>
      <For each={sections} by={(s) => s.id}>
        {(section) => <SectionBlock shell={shell} ctx={ctx} view={view} section={section} asked={at} props={props} />}
      </For>
    </ExpandableList>
  ) as HTMLElement;
  // kept mounted: a section's rows may need its view to count them
  if (props.empty !== undefined) effect(nothing, (none) => (list.style.display = none ? 'none' : ''));
  return (
    <>
      {list}
      {props.empty !== undefined ? <Show when={nothing}>{() => <ViewEmpty>{props.empty}</ViewEmpty>}</Show> : null}
    </>
  );
}

function SectionBlock(p: {
  shell: SectionSource;
  ctx: ShellViewContext;
  view: string;
  section: ShellSection;
  /** The section to open and bring into view, until it is. */
  asked: State<string | undefined>;
  props: { collapsed?: boolean; variant?: 'well' | 'flat' | 'concise' };
}) {
  const { shell, ctx, view, section } = p;
  const open = new State(shell.sectionOpen(view, section.id) ?? (!p.props.collapsed || !!section.open));
  let el: HTMLElement | undefined;
  effect(p.asked, (f) => {
    if (f !== section.id) return;
    p.asked.set(undefined);
    open.set(true);
    queueMicrotask(() => el?.scrollIntoView?.({ block: 'nearest' }));
  });
  // a well's header as a host's own wells draw theirs (Home's load actions: `fixedTitle`, the chevron at the row's
  // end), so a built-in section and an extension's are one row (styles §5)
  const block = (
    <Expandable
      title={section.heading ?? section.title}
      open={open}
      variant={p.props.variant}
      fixedTitle={(p.props.variant ?? 'well') === 'well'}
      onToggle={(o) => shell.setSectionOpen(view, section.id, o)}
    >
      {() => <ViewHost renderer={section.render} ctx={ctx} />}
    </Expandable>
  ) as HTMLElement;
  el = block;
  block.setAttribute('data-section', section.id);
  return block;
}
