/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Story panel's part pieces (viewer › Story): a docked on-demand panel (viewer › Layout), its body a chunk loaded at
// its first open; its header, the current step's title (one title: the panel's name only when the description's first
// heading says the title); the panel opened on its own after a load that brought a story (EC-58), and the narration
// closed when it hides.

import { derive } from '@molstar/core/reactive';
import { headingRepeatsTitle } from '@molstar/ui/components/playback/stepper-model';
import type { Child, ViewRenderer } from '@molstar/ui/dom';
import type { ShellModel } from '@molstar/ui/shell/shell-model';
import type { StructPlugin } from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import type { StructViewContext } from '../../spec.js';

export const StoryCardId = 'core.card.story';

/** Loads the card's chunk (once; a test or a host may load it ahead). */
export const loadStoryCard = () => import('./story-card.js');

export const StoryCardView: ViewRenderer<StructViewContext> = {
  mount(host, ctx, scope) {
    let gone = false;
    let unmount: (() => void) | undefined;
    void loadStoryCard().then((m) => {
      if (!gone) unmount = m.StoryCard.mount(host, ctx, scope);
    });
    return () => {
      gone = true;
      unmount?.();
    };
  },
};

/**
 * The card's header: the current step's title; "Story" with no step, or when the description's first heading repeats
 * the title (the heading stays, the title goes: one title).
 */
export function storyHeading(plugin: StructPlugin): Child {
  const snaps = plugin.models.snapshots;
  const text = derive([snaps.steps, snaps.current], (steps, key) => {
    const s = steps.find((x) => x.key === key);
    const title = s ? s.title || s.key : '';
    return !title || headingRepeatsTitle(s?.description, title) ? 'Story' : title;
  });
  return <span data-story-heading="">{text}</span>;
}

/** Whether a story is worth its card: two steps or more, or one with a description (EC-58). */
export const tellsAStory = (steps: readonly { readonly description: string }[]) =>
  steps.length > 1 || steps.some((s) => s.description.trim().length > 0);

/** A step list as text: what a load may change of it (keys, titles, descriptions, in order). */
const listOf = (steps: readonly { readonly key: string; readonly title: string; readonly description: string }[]) =>
  steps.map((s) => `${s.key}\u0000${s.title}\u0000${s.description}`).join('\u0001');

/** A run that loads (a file, a URL, an entry, a story, a session). */
const isLoad = (id: string) => id.startsWith('data.load') || id === 'session.open';

/**
 * After a load that brought a story (a MolViewSpec with snapshots, a session with them), the Story card opens on its
 * own (EC-58): the step list at the load's `loaded` differs from the list when the load started, and tells a story.
 * Whatever changed the list before (the person's edits, an undo) never opens it. Returns the stop.
 */
export function openStoryOnLoad(plugin: StructPlugin, open: () => void): () => void {
  const snaps = plugin.models.snapshots;
  // the list when the first load in flight started; none while no load runs
  let before: string | undefined;
  const sub = plugin.commands.runs.subscribe((runs) => {
    const loading = runs.some((r) => isLoad(r.command.id));
    if (loading && before === undefined) before = listOf(snaps.steps.value);
    else if (!loading) before = undefined;
  });
  const off = plugin.on('loaded', () => {
    const steps = snaps.steps.value;
    if (before !== undefined && listOf(steps) !== before && tellsAStory(steps)) open();
    before = before === undefined ? undefined : listOf(steps);
  });
  return () => {
    sub.unsubscribe();
    off();
  };
}

/** The narration closes when the Story panel hides (its ✕; its body is kept, so not at its disposal). Returns the stop. */
export function closeNarrationWhenHidden(plugin: StructPlugin, shell: ShellModel): () => void {
  if (!('audio' in plugin.models)) return () => {};
  const audio = plugin.models.audio;
  let hidden = shell.hiddenViews.value.includes(StoryCardId);
  const sub = shell.hiddenViews.subscribe((h) => {
    const now = h.includes(StoryCardId);
    if (now && !hidden && audio.src.value !== undefined)
      void (plugin.commands as unknown as { run(id: string, a: object, o: object): Promise<unknown> }).run(
        'audio.close',
        {},
        { origin: 'person' },
      );
    hidden = now;
  });
  return () => sub.unsubscribe();
}
