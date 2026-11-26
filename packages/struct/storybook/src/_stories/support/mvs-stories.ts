/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The MolViewSpec example stories (`examples/mvs-stories`) on the real plugin: each story's own `buildStory`, imported
// through the example's `./stories` export (the example is a dependency of this package, so no story is copied), and what
// the plugin does not do yet, said in the story's description and in the lane's report.

import { Stories } from '@molstar/mvs-stories-example/stories';

/**
 * The hosts the stories read over the network (the one place the Storybook reaches it): the structures (PDBe), and the
 * audio files of the stories that play sound (the repository's raw files). `mvs-stories.test.ts` checks that every
 * location a story's nodes read is on one of them.
 */
export const MvsHosts = ['www.ebi.ac.uk', 'raw.githubusercontent.com'] as const;

export type MvsStoryId = (typeof Stories)[number]['id'];

/** The Storybook name of each story (the entry under `Viewer/MolViewSpec stories`) and what the plugin lacks for it. */
export const MvsStoryNotes: Readonly<Record<MvsStoryId, { readonly name: string; readonly gaps: readonly string[] }>> =
  {
    kinase: { name: 'Kinase', gaps: [] },
    tata: { name: 'TATA', gaps: [] },
    motm1: {
      name: 'MotM 1',
      gaps: [
        "check: the narration's links (`play-audio`, `toggle-audio`, …) run `audio.*` as `link`: the audio is read through the policy and plays in the step card's footer bar (play/pause, time, stop), across steps.",
        'gap: its images are shown as links (`remoteImages` is off).',
      ],
    },
    'animation-example': {
      name: 'Animation',
      gaps: [
        "check: a step's transition plays on show (on the plugin's clock) and is scrubbed in the playback bar (`snapshot.seek`); the `molstar_trackball` rock of its first step is the camera feature's, not played.",
      ],
    },
    'audio-example': {
      name: 'Audio',
      gaps: [
        "check: the step's audio links play through `models.audio` (the DOM media port); the bar in the step card's footer.",
      ],
    },
    molql: { name: 'MolQL', gaps: [] },
  };

export function mvsStoryEntries() {
  return Stories.map((s) => ({ ...s, title: s.name.trim(), ...MvsStoryNotes[s.id] }));
}

/** Every location a built story's nodes read (`url`, `uri` params), in order, without repeats. */
export function locationsRead(data: unknown): string[] {
  const out = new Set<string>();
  const visit = (node: unknown) => {
    if (!node || typeof node !== 'object') return;
    const { params, children } = node as { params?: Record<string, unknown>; children?: unknown[] };
    for (const key of ['url', 'uri']) if (typeof params?.[key] === 'string') out.add(params[key] as string);
    for (const c of children ?? []) visit(c);
  };
  const d = data as { root?: unknown; snapshots?: { root?: unknown }[] };
  visit(d.root);
  for (const s of d.snapshots ?? []) visit(s.root);
  return [...out];
}
