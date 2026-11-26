/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The command menu as the viewer builds it (viewer › Command menu), over the real plugin: centred over the stage, the
// rail's corner item and mod+K, a group, the sentence with the target's completions, nothing loaded, a failure kept
// open. It replaced the `Mocks/Commands` design mock.

import { State } from '@molstar/core/reactive';
import { onCleanup, Show } from '@molstar/ui/dom';
import {
  createStructViewer,
  DefaultStructViewerSpec,
  domCanvasHost,
  type MenuRequest,
  type StructViewer,
} from '@molstar/struct-viewer';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { DesignNotes, mock } from '../support/mock-frame.js';
import { createRealPlugin, fixtureLocation, type RealPlugin } from '../support/real-plugin.js';
import { RealRanStrip } from '../support/real-stage.js';
import { hostFrame, viewerHostStyle } from './Viewer.stories.js';

const meta: Meta = { title: 'Viewer/Command menu', parameters: { layout: 'fullscreen' } };
export default meta;

interface MenuOptions {
  /** 1CBS loaded before the menu opens; `twice` a copy too (a target in two structures). */
  readonly loaded?: 'once' | 'twice';
  /** Where the menu opens; none: it stays closed (the rail's corner item, mod+K). */
  readonly open?: MenuRequest;
  /** Typed into the open sentence's input, then Enter (a run). */
  readonly enter?: boolean;
  readonly width?: string;
  readonly height?: string;
}

function menuStory(options: MenuOptions, notes: readonly string[]): StoryObj {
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
          <div data-real="command-menu" data-layout-frame={hostFrame(options)} style={viewerHostStyle(options)} />
        ) as HTMLElement;
        queueMicrotask(async () => {
          const r = await createRealPlugin();
          if (gone) return void r.dispose();
          made = r;
          viewer = await createStructViewer(r.plugin, host, DefaultStructViewerSpec(), { canvasHost: domCanvasHost });
          if (gone) return void viewer.dispose().then(() => r.dispose());
          real.set(r);
          if (options.loaded) await r.loadFixture('1cbs_full.bcif');
          // a copy of the same entry (EC-50 skips a second load of it without `copy`)
          if (options.loaded === 'twice')
            await r.plugin.api.data.loadUrl({ url: fixtureLocation('1cbs_full.bcif'), copy: true }, { origin: 'host' });
          if (options.open) viewer.menu.open(options.open);
          if (options.enter) {
            await Promise.resolve();
            const input = host.querySelector<HTMLInputElement>('[role=dialog] input[role=combobox]');
            input?.dispatchEvent(new KeyboardEvent('keydown', { key: 'Enter', bubbles: true, cancelable: true }));
          }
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
  "check: the menu is a modal centred over the stage (the canvas stays visible behind its scrim), wherever it was opened from; the rail's corner item (Search commands, its key under it) and mod+K open it, Esc or a press on the scrim closes it.",
  'check: rows are 24 px: icon, title, the meta (a path, a reason, a count) fading, the key as caps; the footer says the keys.',
];

/** Closed: open it from the rail's corner item or with mod+K. */
export const Closed = menuStory({ loaded: 'once' }, [
  "check: press the rail's last button (bottom right) or mod+K: the menu opens over the stage; again (the button) closes it.",
  ...common,
]);

/** Browsing: Recent, the groups shown from three commands, the rest under their areas' captions. */
export const Browsing = menuStory({ loaded: 'once', open: {} }, [
  "check: the Select group is listed (By entity inside it: By chain has one command for 1CBS's one chain, under the group minimum of three, so its row lists under Select); the other commands under their areas' captions; run something and reopen for Recent.",
  'check: type "show": Show as is found with the matched letters marked; ⌘↵ does nothing (no assistant composed).',
  ...common,
]);

/** A family's button opens it at its group: the Select group with its shared mode. */
export const AtAGroup = menuStory({ loaded: 'once', open: { group: 'select' } }, [
  'check: the crumb names Select; ⌫ on the empty input goes up to the top; a group the plugin does not show (Preset, Styles until SCENE gives them three commands) opens the menu at the top.',
  ...common,
]);

/** The sentence with a target: its completions from the target reader. */
export const Sentence = menuStory({ loaded: 'once', open: { command: 'focus.set' } }, [
  'check: "Focus [target]" with the target field active: the live words, the keywords with their descriptions and the address examples (an example fills the field for editing); type "lig" for ligand, Enter focuses it.',
  'check: opened on one command (a row\'s menu, a button): Esc closes the menu, there is no list to go back to (EC-7); the footer says "esc close".',
  'check: the non-flat params (surroundings, radius, …) are in the Options fold under the sentence, its head saying how many are at their defaults.',
  ...common,
]);

/** Nothing loaded: target commands greyed with "Nothing is loaded." (EC-6). */
export const NothingLoaded = menuStory({ open: { initial: 'show' } }, [
  'check: Show as and every target command are greyed with "Nothing is loaded."; picking one says it above the list; the load commands are not greyed (EC-6).',
  ...common,
]);

/** A failed run keeps the sentence with its error (EC-8). */
export const AFailure = menuStory(
  {
    loaded: 'once',
    open: { command: 'representation.set', values: { target: 'ligand', type: 'no-such-type' } },
    enter: true,
  },
  [
    'check: the run fails ("No representation type …"): the sentence stays open with its values and the error under it; fix the type and Enter runs it (EC-8).',
    ...common,
  ],
);

/** A target in two structures: run as typed, it fails on its field naming them. */
export const TwoStructures = menuStory(
  { loaded: 'twice', open: { command: 'focus.set', values: { target: 'ligand' } }, enter: true },
  [
    'check: "It selects atoms in 2 structures: name one (…)" on the target field, naming both; the caret in the target field.',
    'check: type "ligand" into a fresh Focus: one completion row per structure ("1CBS · ligand", "1CBS (2) · ligand"), each the target in that one (`@<ref>: ligand`); picking one runs on it alone.',
    ...common,
  ],
);

/** Narrow: the menu takes the stage's whole width. */
export const Narrow = menuStory({ loaded: 'once', open: {}, width: '380px', height: '720px' }, [
  'check: at 380 px the menu is the full width of what it is over, no side gutter; rows keep their titles whole, the meta fades.',
  ...common,
]);
