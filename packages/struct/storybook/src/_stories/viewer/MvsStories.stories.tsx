/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The MolViewSpec example stories (`examples/mvs-stories`) on the real Struct* plugin (the author, 2026-11-25): each
// story's own `buildStory`, loaded with `data.load-mvs` (origin `host`) and stepped with `snapshot.next` and
// `snapshot.previous`, the step's markdown beside the canvas (its audio bar in the card's footer), the playback bar in
// the stage's bottom row. Their structures are read from the URLs the stories name, through the read policy (the hosts
// in `MvsHosts`): the one place the Storybook reaches the network. Their headless twins are not run in tests
// (`mvs-stories.test.ts` builds them and checks the locations they read).

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { mock } from '../support/mock-frame.js';
import { MvsHosts, type MvsStoryId, mvsStoryEntries } from '../support/mvs-stories.js';
import { RealStage, StepsPanel } from '../support/real-stage.js';
import { StoryPlaybackBar } from '../support/story-playback.js';

const meta: Meta = { title: 'Viewer/MolViewSpec stories', parameters: { layout: 'fullscreen' } };
export default meta;
type Story = StoryObj;

function mvsStory(id: MvsStoryId): Story {
  const entry = mvsStoryEntries().find((s) => s.id === id)!;
  return {
    name: entry.name,
    parameters: {
      docs: {
        description: {
          story: [
            `${entry.title}: its own \`buildStory\`, loaded with \`data.load-mvs\` on the real Struct* plugin; Previous and Next run \`snapshot.previous\` and \`snapshot.next\`. Online: its structures are read from ${MvsHosts.join(' and ')}.`,
            ...entry.gaps,
          ].join('\n\n'),
        },
      },
    },
    render: () =>
      mock(() => (
        <RealStage
          hosts={MvsHosts}
          panel={(real) => <StepsPanel real={real} />}
          chips={(real) => <StoryPlaybackBar real={real} />}
          notes={[
            "check: online (the structures come from the network, through the read policy); the story is built by the example's own `buildStory`.",
            ...entry.gaps,
          ]}
          setup={async (real, isGone) => {
            if (isGone()) return;
            const r = await real.plugin.api.data.loadMvs(
              { data: JSON.stringify(entry.buildStory()) },
              { origin: 'host' },
            );
            if (!r.ok) throw new Error(r.message);
            if (isGone()) return;
            await real.plugin.settle();
          }}
        />
      )),
  };
}

/** BCR-ABL: a kinase out of control. */
export const Kinase = mvsStory('kinase');
/** The TATA-binding protein and its role in transcription initiation. */
export const Tata = mvsStory('tata');
/** RCSB PDB Molecule of the Month #1. */
export const MotM1 = mvsStory('motm1');
/** A molecular animation: each step's transition plays on show and is scrubbed in the playback bar. */
export const Animation = mvsStory('animation-example');
/** Audio playback: the step's links play it, the step card's footer bar controls it. */
export const Audio = mvsStory('audio-example');
/** Experimental MolQL selectors. */
export const MolQL = mvsStory('molql');
