/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stories viewer's own page (`apps/stories-viewer`): the example stories (`examples/mvs-stories`) told by a page made
// for reading, on the real plugin and with no viewer around it. Online: their structures, pictures and sound come from
// the addresses the stories name.

import { storyLinks } from '@molstar/stories-viewer-app/address';
import { StoriesPage } from '@molstar/stories-viewer-app/page';
import { defineStyles } from '@molstar/ui/styles/registry';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { mock } from '../support/mock-frame.js';
import { type MvsStoryId, mvsStoryEntries } from '../support/mvs-stories.js';

defineStyles(
  'stories/stories-viewer',
  `@layer msui.components {
  .stories-frame {
    height: 100vh;
  }
  .stories-frame[data-phone] {
    width: 390px;
    max-width: 100%;
    height: 844px;
    max-height: 100vh;
    margin-inline: auto;
  }
}`,
);

const meta: Meta = { title: 'Viewer/Stories viewer', parameters: { layout: 'fullscreen' } };
export default meta;
type Story = StoryObj;

interface PageOptions {
  readonly name: string;
  /** Changes the built document (a story of one step, one with no words). */
  readonly edit?: (story: any) => unknown;
  readonly source?: { readonly url: string };
  /** Published under this id (`story-id`): its menu leads to MolViewStories. */
  readonly id?: string;
  /** The page a phone's size; else the pane's. */
  readonly phone?: boolean;
}

function page(id: MvsStoryId, options: PageOptions): Story {
  const entry = mvsStoryEntries().find((s) => s.id === id)!;
  return {
    name: options.name,
    render: () => {
      const built = entry.buildStory();
      // (the examples say no name of their own: here as a published story does)
      const named = { ...built, metadata: { ...built.metadata, title: built.metadata?.title ?? entry.title } };
      const data = JSON.stringify(options.edit ? options.edit(named) : named);
      return mock(() => (
        <div class="stories-frame" data-phone={options.phone}>
          <StoriesPage
            source={options.source ?? { data }}
            links={options.id ? storyLinks({ id: options.id, isEmbedded: false }) : {}}
          />
        </div>
      ));
    },
  };
}

/** A long story: eleven steps, links between them, highlights. */
export const Kinase = page('kinase', { name: 'Kinase' });
/** Pictures in the text and a narration; a published story, so its menu has Edit in MolViewStories. */
export const MotM1 = page('motm1', { name: 'MotM 1', id: 'motm-01' });
/** Each step's animation plays as it shows. */
export const Animation = page('animation-example', { name: 'Animation' });
export const Audio = page('audio-example', { name: 'Audio' });
/** On a phone: the scene over the text, the steps under the thumb. */
export const Phone = page('kinase', { name: 'Phone', phone: true });
/** One step: nothing to go to, so no step row. */
export const OneStep = page('kinase', {
  name: 'One step',
  edit: (s) => ({ ...s, snapshots: s.snapshots.slice(0, 1) }),
});
/** No words in any step: the scene alone, the steps a pill under it, the tools dim in its corner. */
export const NoText = page('animation-example', {
  name: 'No text',
  edit: (s) => ({
    ...s,
    snapshots: s.snapshots.map((x: any) => ({ ...x, metadata: { ...x.metadata, description: '' } })),
  }),
});
/** An address with no story behind it. */
export const Failed = page('kinase', {
  name: 'Failed',
  source: { url: 'https://stories.molstar.org/api/story/no-such-story/data' },
});
