/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Snapshots and the Story panel as the viewer builds them (viewer › Snapshots, Story, Markdown), over the real plugin:
// empty, eight snapshots, the expanded view, the editor, a story with links, unsafe and unknown links, narrow. They
// replaced the `Mocks/Snapshots` design mock. The plugin reads fixtures only (the stories' read policy).

import { State } from '@molstar/core/reactive';
import { onCleanup, Show } from '@molstar/ui/dom';
import { createStructViewer, DefaultStructViewerSpec, domCanvasHost, type StructViewer } from '@molstar/struct-viewer';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { DesignNotes, mock } from '../support/mock-frame.js';
import { createRealPlugin, type RealPlugin } from '../support/real-plugin.js';
import { RealRanStrip } from '../support/real-stage.js';
import { hostFrame, viewerHostStyle } from './Viewer.stories.js';

const meta: Meta = { title: 'Viewer/Snapshots', parameters: { layout: 'fullscreen' } };
export default meta;

interface SnapshotsOptions {
  readonly width?: string;
  readonly height?: string;
  /** The steps to add after the load (none: the empty list). */
  readonly steps?: readonly { readonly title: string; readonly description?: string; readonly ms?: number }[];
  /** The step applied at the start (its key). */
  readonly current?: string;
  /** The list's expanded view. */
  readonly expanded?: boolean;
  /** The Story panel open instead of the tab. */
  readonly card?: boolean;
}

/** Eight steps of a story about 1CBS, some described with links. */
const Eight = [
  {
    title: 'Overview',
    description: 'Cellular retinoic acid binding protein II, with its ligand. Next: [the pocket](#the-pocket).',
  },
  {
    title: 'The pocket',
    description:
      'Hover [the ligand](!query=resn%20REA&lang=pymol&action=highlight,focus) to light it; click it to focus. Back to [the overview](#overview).',
    ms: 3000,
  },
  { title: 'The beta barrel', description: 'Ten strands close around the pocket.' },
  { title: 'Helix–turn–helix', description: 'The lid over the barrel: **two short helices**.' },
  {
    title: 'Contacts',
    description: '| Residue | Contact |\n|---|---|\n| ARG 111 | salt bridge |\n| ARG 132 | salt bridge |',
  },
  { title: 'Surface', description: 'The pocket opens to the solvent at the portal.' },
  {
    title: 'Colors',
    description:
      'Chains: ![](!color-swatch=%2366c2a5) A. A palette: ![](!color-palette-colors=%2366c2a5,%23fc8d62,%238da0cb).',
  },
  { title: 'Compared with apo', description: 'Play [the story again](!play-snapshots).', ms: 4000 },
];

/** A step with a blocked, an unknown and an inert link, and HTML that stays text. */
const Unsafe = [
  {
    title: 'Links that run nothing',
    description: [
      '- [Remove everything](!cmd=scene.remove): not safe for links',
      '- [Show the PAE](!show-pae=1): an engine extension with no row in the table',
      '- [The cofactor](#cofactor): no snapshot has that key',
      '- <script>alert(1)</script> stays text',
      '- [Focus chain A](!cmd=focus.set&target=A) runs: a safe command',
      '- [Next](#safe-links) applies a step',
    ].join('\n'),
  },
  { title: 'Safe links', description: '[Back](#links-that-run-nothing) to the first step.' },
];

async function act(r: RealPlugin, viewer: StructViewer, options: SnapshotsOptions) {
  const run = (id: string, args: object = {}) => viewer.run(id, args);
  await r.loadFixture('1cbs_full.bcif');
  for (const s of options.steps ?? []) {
    const added = await run('snapshot.add', {
      title: s.title,
      ...(s.description ? { description: s.description } : {}),
    });
    const key = added.ok ? (added.value as { key: string }).key : undefined;
    if (key && s.ms) await run('snapshot.set-duration', { key, ms: s.ms });
  }
  if (options.expanded) await run('settings.set', { area: 'layout', values: { snapshots: { view: 'expanded' } } });
  if (options.current) await run('snapshot.apply', { key: options.current });
  await run('view.open', { view: options.card ? 'core.card.story' : 'core.tab.snapshots' });
  // the current step picked as a person's click picks it (its editor below), once its row is drawn
  if (options.current && !options.card) {
    const key = options.current;
    for (let i = 0; i < 40; i++) {
      const row = viewer.root.querySelector<HTMLElement>(`[data-snapshots-list] [data-id="${key}"]`);
      if (row) {
        if (row.getAttribute('aria-selected') !== 'true') row.click();
        break;
      }
      await new Promise((done) => setTimeout(done, 25));
    }
  }
}

function snapshotsStory(options: SnapshotsOptions, notes: readonly string[]): StoryObj {
  return {
    render: () =>
      mock(() => {
        const real = new State<RealPlugin | undefined>(undefined);
        let viewer: StructViewer | undefined;
        let made: RealPlugin | undefined;
        let gone = false;
        onCleanup(() => {
          gone = true;
          void viewer?.dispose().then(() => made?.dispose());
          if (!viewer) void made?.dispose();
        });
        const host = (
          <div data-real="snapshots" data-layout-frame={hostFrame(options)} style={viewerHostStyle(options)} />
        ) as HTMLElement;
        queueMicrotask(async () => {
          const r = await createRealPlugin();
          if (gone) return void r.dispose();
          made = r;
          viewer = await createStructViewer(r.plugin, host, DefaultStructViewerSpec(), { canvasHost: domCanvasHost });
          if (gone) return void viewer.dispose().then(() => r.dispose());
          real.set(r);
          await act(r, viewer, options);
        });
        return (
          <div style="display: grid; align-content: start;">
            {host}
            <Show when={real}>{(r) => <RealRanStrip real={r} />}</Show>
            <DesignNotes notes={notes} />
          </div>
        );
      }),
  };
}

const common = [
  'check: every control is a command (the ran strip): Add snapshot.add then snapshot.apply, a row snapshot.apply, Retake snapshot.retake, a move snapshot.move, Remove snapshot.remove, Restore snapshot.restore-removed, the editor snapshot.rename, .set-key, .set-duration, .set-description.',
];

/** No snapshots: how to add one (EC-180). */
export const Empty: StoryObj = {
  ...snapshotsStory({}, [
    'check: "No snapshots. Add the current scene as one." with Add; the toolbar has Add, what it includes, the Story card, the view and More; no Play (no playback chrome).',
    'gesture: Add: "1. Snapshot 1" picked, its editor below; Add again: Play enables from two.',
    'gesture: the sliders beside Add: what a snapshot includes (data, scene, camera by default); a change is kept for the next Add.',
    ...common,
  ]),
};

/** Eight steps, compact, the second current. */
export const EightSnapshots: StoryObj = {
  name: 'Eight snapshots',
  ...snapshotsStory({ steps: Eight, current: 'the-pocket' }, [
    'check: eight numbered rows, "#key · first line" muted after the name; the picked row is the second; its editor below (2 of 8).',
    'gesture: hover a row: Retake and "…" show; "…": Retake snapshot, Move up, Move down (greyed at the ends with why), Remove.',
    'gesture: drag a row by any part (a line marks where it lands; a click still applies), or Alt+↑/↓ on a focused row.',
    'gesture: Remove: "Removed "…"" with Restore under the toolbar for 8 s; Restore puts it back where it was.',
    'gesture: Play steps the list at each step\'s Show for (1.5 s; 3 s on "The pocket", 4 s on the last); Pause stops.',
    ...common,
  ]),
};

/** The expanded view: lg rows, the picture slot kept (these steps have none). */
export const Expanded: StoryObj = {
  ...snapshotsStory({ steps: Eight, current: 'the-pocket', expanded: true }, [
    'check: the view\'s second segment picked; each row two lines high, the name over "#key · first line"; the picture\'s slot kept (the grip where a step has no picture), every name on one column.',
    'gesture: switch to compact: no row is made again, the focus stays, the toolbar and the editor do not move.',
    ...common,
  ]),
};

/** The current step's editor. */
export const Editor: StoryObj = {
  ...snapshotsStory({ steps: Eight, current: 'the-pocket' }, [
    'check: split as Scene: the list above, the picked step’s editor below, a divider between (it keeps its height); Name, Key, Show for (s), Camera (s, where the step keeps a camera) and Description, labelled on one column; no Preview (the snapshot is shown by picking it).',
    'gesture: a second click on the picked row unpicks it: "Pick a snapshot to edit it here."; ⋯ More opens its menu under it (Save session, Save state, Open session…, Share a link).',
    'gesture: set Camera to 2 s, then Play: the camera eases into each step over its own time (0: it jumps).',
    'gesture: type "overview" in Key: "The key "overview" is taken by "Overview": keys are unique" at the field as you type; leaving the field sets nothing.',
    'gesture: rename the key of "The pocket" to "site": the link in "Overview" ("Next: the pocket") now points to #site, in the same edit.',
    ...common,
  ]),
};

/** The Story panel over a story with links. */
export const StoryWithLinks: StoryObj = {
  name: 'Story with links',
  ...snapshotsStory({ steps: Eight, current: 'the-pocket', card: true }, [
    "check: the Story docked in the panel (resizable, on the rail while open): its header the step's title (The pocket); under it the playback bar as its step row (no bar in the stage's corner while it is open); the description with its links; a step with none says so with Snapshots.",
    'gesture: hover "the ligand": it lights (the link channel); leave: it clears; click: the camera focuses it. Tab onto it: the focus lights it too, Enter clicks.',
    'gesture: "the overview" applies that step; the header follows. Step 7: inline swatches and a palette; step 5: a table.',
    'gesture: ✕ hides it and the panel it was opened over shows again; another panel shown over it keeps it on the rail.',
    ...common,
  ]),
};

/** Links that run nothing: blocked, unknown, inert; HTML as text. */
export const UnsafeAndUnknown: StoryObj = {
  name: 'Unsafe and unknown links',
  ...snapshotsStory({ steps: Unsafe, current: 'links-that-run-nothing', card: true }, [
    'check: "Remove everything", "Show the PAE" and "The cofactor" are muted text; hover each: its reason (not safe for links, not a link this viewer runs, No snapshot "cofactor"); nothing runs.',
    'check: the <script> line is text; "Focus chain A" and "Next" work (the ran strip shows focus.set and snapshot.apply as link).',
    ...common,
  ]),
};

/** A narrow viewer: the tab in the sheet. */
export const Narrow: StoryObj = {
  ...snapshotsStory({ steps: Eight, current: 'the-beta-barrel', width: '380px', height: '760px' }, [
    "check: at 380 px the toolbar keeps Add, its options, Play, Story, the view and More on one row; row text fades; the editor's labels and fields fit; nothing past the panel.",
    ...common,
  ]),
};
