/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Story card's part pieces (viewer › Story): the card is a chunk loaded at its first open; its header, the current
// step's title (one title: the card's name only when the description's first heading says the title); and the card
// opened on its own after a load that brought a story (EC-58).

import { derive } from '@molstar/core/reactive';
import { headingRepeatsTitle } from '@molstar/ui/components/playback/stepper-model';
import type { Child, ViewRenderer } from '@molstar/ui/dom';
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

/**
 * After a load that brought a story (a MolViewSpec with snapshots, a session with them), the Story card opens on its
 * own (EC-58): the list changed since the person's last edit of it and the load's `loaded`; their own edits (any
 * `snapshot.*` run) never open it. Returns the stop.
 */
export function openStoryOnLoad(plugin: StructPlugin, open: () => void): () => void {
  const snaps = plugin.models.snapshots;
  let changed = false;
  const subs = [
    snaps.steps.subscribe(() => {
      changed = true;
    }),
    plugin.events.command.subscribe((e) => {
      if (e.id.startsWith('snapshot.')) changed = false;
    }),
  ];
  changed = false;
  const off = plugin.on('loaded', () => {
    if (changed && tellsAStory(snaps.steps.value)) open();
    changed = false;
  });
  return () => {
    for (const s of subs) s.unsubscribe();
    off();
  };
}
