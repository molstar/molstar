/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Design mock: Settings and Canvas settings (views.md, Settings and Canvas settings; canvas.md, The look and the device;
// persistence.md; F-SET-1 to 3, F-CANVAS-5, 6, 12, F-STORE-3, 6). Fake data, no engine: the canvas is a drawing that
// follows the look, the store is a list. A reference, not the source of truth; deleted when the built view lands.

import { derive, State } from '@molstar/core/reactive';
import { For, onCleanup } from '@molstar/ui/dom';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { MockFrame, mock } from '../../support/mock-frame.js';
import { SettingsMock, type SettingsMockOptions } from './settings-model.js';
import { Stage } from './settings-stage.js';
import { CanvasCard, Panel, SettingsPage } from './settings-views.js';

const meta: Meta = { title: 'Viewer/Design/Mocks/Settings', parameters: { layout: 'fullscreen' } };
export default meta;

interface StoryOptions extends SettingsMockOptions {
  /** The search text at the start. */
  query?: string;
  /** The Settings areas open at the start (the first by default; `storage` is the Storage well). */
  open?: readonly string[];
  /** Both views side by side at the narrowest width a docked view supports (no stage). */
  narrow?: boolean;
}

function story(options: StoryOptions, notes: readonly string[]) {
  return mock(() => {
    const m = new SettingsMock(options);
    onCleanup(() => m.dispose());
    const query = new State(options.query ?? '');
    const settings = (width: string) => (
      <Panel
        id="struct-settings-mock"
        title="Settings"
        width={width}
        body={() => <SettingsPage mock={m} query={query} open={options.open} />}
      />
    );
    const canvas = (width: string) => (
      <Panel
        id="struct-canvas-settings-mock"
        title="Canvas settings"
        width={width}
        body={() => <CanvasCard mock={m} />}
        onClose={() => m.plugin.commands.run('view.open', { view: 'settings' })}
      />
    );
    return (
      // narrow: the two docked views side by side need their 480 px, whatever the page's width
      <MockFrame plugin={m.plugin} height="780px" width={options.narrow ? '560px' : undefined} notes={notes}>
        {options.narrow ? (
          <>
            <Stage mock={m} controls={false} />
            {settings('240px')}
            {canvas('240px')}
          </>
        ) : (
          <>
            <Stage mock={m} />
            {/* One view in the panel's place; the rail's Settings and the toolbar's canvas settings open them. */}
            <For each={derive(m.panel, (p) => [p])}>
              {(p) => (p === 'settings' ? settings('340px') : canvas('340px'))}
            </For>
          </>
        )}
      </MockFrame>
    );
  });
}

const common = [
  "check: Settings is the preferences (`models.settings`, kept through the storage port, never in a session); Canvas settings is the look (the session's, undone, saved) with \"This device\" folded at its end (the preferences again: the same state as Settings' Performance, kept in this browser). The panel's kind word says which: Preferences, In the session. Switch with Mock controls (the rail's Settings, the toolbar's canvas settings).",
  'check: every edit is a command, shown in the strip: a preference runs `settings.set` (no undo step), a look edit runs `canvas.set` (a commit, one undo step; a slider drag is one step at rest, `viewerSpec.settings.debounceMs`). Undo and Redo in Mock controls (`history.undo`, `history.redo`): the look steps back, the device values stay.',
  "check: a well opens and closes without its header moving; Set defaults in a well's footer runs one command with the changed values only, says it in the stage's status line (a toast) and is disabled when nothing in the well differs; \"N changed\" is muted meta on the well's trailing side, nothing when none differ.",
  'gap: ParamsForm has no mark on a row whose value differs from the default and no per-row reset; the mock shows "N changed" on the well and Set defaults in its footer. A per-row mark would be a ParamsForm addition (and "Fold meta" in the visual language: Expandable `meta` slot, computed by the form).',
  "gap: ActionFooter always has an apply action; a settings well applies as it is edited, so its one footer action is Set defaults (the accent), and the footer's reset icon is unused.",
  "gap: `@molstar/ui`'s `SettingsView` has no meta or footer slot, so the page rebuilds its search and its wells from the same parts (`searchParams`, `Expandable`, `ParamsForm`); the built view would extend `SettingsView` with them.",
  "question: only the areas F-SET-1 names (Appearance, Camera, Interaction, Performance, Viewer, Behaviors, Advanced) and the items the drafts mention are drawn; the rest of each area (Frame padding, Rotate speed, Pause when idle, …) is the mock's guess. Behaviors and Advanced name no setting and are not drawn (extensions' sections stand in for Advanced, as extensions.md puts PDBe's server URL there). Which items does each area hold?",
  "question: `settings.set` names one area, `renderer` (canvas.md's example); the mock uses the page's areas (appearance, camera, controls, renderer, viewer, an extension's id) and sends only the changed keys. Are the areas the page's groups?",
];

export const Settings: StoryObj = {
  render: () =>
    story({ storage: 'full' }, [
      'check: the page, as a person finds it with the defaults: a search, the areas as wells (Appearance open), extensions\' sections (PDBe, RCSB) after them, then Storage. No value differs, so no well shows "N changed" and every Set defaults is disabled.',
      'check: open Storage: each store the browser keeps with its size and age (persistence.md, the stores), Forget per store, Forget everything in the footer. A first press turns the button into Confirm (4 s) in place and says "This cannot be undone"; a second runs `storage.forget` or `storage.clear` and says it in the status line. Nothing moves.',
      'check: "No store passed" (Mock controls): Storage says "This viewer keeps nothing between visits." and has no footer; preferences still work for the visit (EC-243). Forgetting a store forgets what is kept, not the running values.',
      'question: forgetting kept data asks inline and once (ux-principles.md 4); the mock asks with Confirm on the button. Does Forget of one store ask too, or only Forget everything? And does forgetting Settings also set the running values back to defaults (the mock keeps them: a change rewrites the store)?',
      "gap: models.settings lacks what Storage needs to list (`storage.list` is a read command, not a model): the mock keeps the store in the story. A host's own UI would read `storage.list`.",
      ...common,
    ]),
};

export const Search: StoryObj = {
  render: () =>
    story({ storage: 'full', query: 'frame' }, [
      'check: "frame" matches Camera (Frame on load, Frame padding) and Performance (Frame-rate cap): their wells open, the rest hide, and only the matching rows show. Try "camera" (a title takes the whole well), "scale", "zoom speed", "server" (an extension\'s well), "storage", then "zzz": "No setting matches" (`@molstar/ui`\'s search rules, the same walk for the rows and the wells).',
      "check: the search opens a well over the person's own fold and lets it go back when cleared (Escape in the field clears it, a second Escape leaves).",
      'check: a search never changes a value: change a setting while searching, clear the search, the value stays and its well says "1 changed".',
      "gap: the search reaches settings only. Storage's rows and the extension sections' help are not searched; the query `storage` shows the Storage well by its title.",
      ...common,
    ]),
};

export const CanvasLook: StoryObj = {
  name: 'Canvas look',
  render: () =>
    story(
      {
        panel: 'canvas',
        look: { lighting: { outline: true } },
      },
      [
        'check: the Canvas settings card (F-CANVAS-5): Background, Lighting and effects, Camera, Clipping, then "This device" folded. The fake canvas follows each edit at once (the look is drawn as it is dragged, its command and its undo step come at rest): background color and Transparent, Ambient and Key, Occlusion, Shadow, Outline, Fog (its switch and the sliders button for Far), Depth of field, Bloom, Illumination (its Bounces), Projection and Field of view.',
        'check: the look is the session\'s: an Undo (Mock controls) steps back the last edit, with its name in the toast ("Undone: Outline"); the device fold is not undone. "This device" says "Kept in this browser" in its footer; the rest is the session\'s without a word for it (the header names no scope: visual-language.md B1) (canvas.md: a device row has a small device glyph and no undo hint).',
        'check: "Change the background elsewhere" (a command from another place): the form follows it at once; while a slider is being dragged the form never takes a change from elsewhere (EC-42).',
        'check: This device: Pixel scale, Graphics backend, XR. Pick WebGPU: the fake device cannot make it, the choice snaps back to what drew before, the status line says why (`canvas.set-backend`, F-CANVAS-6). Switch to Settings: Performance shows the same values.',
        'gap: the drafts list "Graphics backend (only when there are two)"; the fake device always has two, and the mock cannot show the card without it.',
        'gap: the device glyph the draft sketches ("This device ⌁") has no place in an Expandable\'s title (a title is text); the mock says it with the trailing words and the footer line instead.',
        "question: the brief and F-LOOK-1 put quality in the canvas look; canvas.md has none (representation quality is the scene's look default, edited in Component options, and the device's lever is Pixel scale). The mock draws no quality row. Where does it belong?",
        'question: occlusion, shadow, outline, depth of field and bloom are plain switches here (the drafts name no params for them), fog has Far (its sketch shows a slider) and illumination Bounces (canvas.md names bounces and sky). Which params does each effect expose?',
        "question: the card does not draw the light's direction (canvas.md lists it with lighting), the background styles of the registry (gradient, image, skybox) or marking (highlight and select colors, dimming): the drafts name no control for them.",
        ...common,
      ],
    ),
};

export const ChangedValues: StoryObj = {
  name: 'Changed values',
  render: () =>
    story(
      {
        open: ['appearance', 'camera', 'controls', 'renderer', 'storage'],
        storage: 'full',
        prefs: {
          appearance: { theme: 'dark' },
          camera: { transitionMs: 400, easing: 'linear' },
          controls: { zoomSpeed: 1.6, invertZoom: true },
          renderer: { pixelScale: 1.5, antialiasing: 'fxaa', frameRateCap: '60' },
          pdbe: { serverUrl: 'https://pdbe.example.org/' },
        },
        look: {
          background: { color: 0x1b2330 },
          lighting: { outline: true, occlusion: true, bloom: true, ambient: 0.3 },
          camera: { projection: 'orthographic' },
        },
      },
      [
        'check: a changed area says how many ("2 changed", muted, on the trailing side) and its Set defaults is enabled; an area at its defaults says nothing. Storage now lists Settings (what differs from the defaults, a few hundred bytes, "just now" after an edit): the store holds only the differences (persistence.md).',
        'check: Set defaults on Camera runs one `settings.set` with the two changed keys and the toast says "Camera set to the defaults"; the well says nothing again, the Settings store shrinks. Do the same in the Canvas settings card: its Set defaults is one `canvas.set` and one undo step; Undo brings the values back.',
        'check: preference and session told apart: change Theme and a look value, then Undo: the look steps back, Theme stays (preferences are no step). The Storage view lists Settings but never the look (it is in the session).',
        'check: the Pixel scale set here shows in the Canvas settings card\'s "This device" fold (one state, two views) and in the stage\'s device line.',
        ...common,
      ],
    ),
};

export const Narrow: StoryObj = {
  render: () =>
    story(
      {
        narrow: true,
        open: ['renderer'],
        storage: 'full',
        prefs: { renderer: { pixelScale: 1.5 } },
        look: { lighting: { outline: true } },
      },
      [
        'check: both views at 240 px, the narrowest width a docked view supports with its kind word: the header drops the kind word before the title fades; labels sit over their values under about 120 px of value column, sliders drop their tracks, selects keep the full width; wells, "N changed" meta and footers keep their places; nothing overflows.',
        'check: the stage keeps the rest; Mock controls are hidden here (the panels are side by side). In the product one panel is shown at a time and, below `viewerSpec.layout.compactBelowPx`, as a sheet.',
        ...common,
      ],
    ),
};
