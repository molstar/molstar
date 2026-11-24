/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Design mock: Scene (views.md, Scene: the tree and the inspector; scene-model.md; ux-principles.md §7; commands.md,
// Parameter UI everywhere; packages.md, the params form; presets.md, the structure menu). Crude on purpose: fake data,
// no performance work, deleted when the built view lands.

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { mock } from '../../support/mock-frame.js';
import { extensionScene, mesoscale, oneStructure, sameNames } from './data.js';
import { SceneMock } from './panel.js';

const meta: Meta = { title: 'Viewer/Design/Mocks/Scene', parameters: { layout: 'fullscreen' } };
export default meta;
type Story = StoryObj;

/** The notes every story shares. */
const common = [
  'gap: the fake plugin has no write path from a registered command, so scene.remove, component.rename and the preset Save look can only answer "unavailable" (shown in the commands strip); EC-37 (the picked node goes) cannot be played.',
  "question: rows show the facts on the label's line (the row primitive's description); views.md sketches them on a second line. At the panel's 340 px most facts are cut: which?",
  "question: the row has one icon slot, so the chevron and the kind icon compete (a row with children shows the chevron); views.md's sketch has both.",
];

export const OneStructure: Story = {
  name: 'One structure',
  render: () =>
    mock(() => (
      <SceneMock
        scene={oneStructure()}
        open={['s1', 's1-components', 's1-polymer', 's1-ligand', 's1-mine']}
        picked="s1-polymer-cartoon"
        notes={[
          'check: 1CBS with its components; Entities is lazy: expand it for a Loading row (EC-36), then three entities.',
          'check: the inspector is a fixed 320 px and scrolls inside; quick settings (type strip, theme tiles painted with the theme\'s swatches, opacity), then "Cartoon options (N at default)" (a fold, closed) and "Chain ID options".',
          'check: the dot on "Helix 1" marks its own look (a person\'s component: no preset tag); the "…" of 1CBS opens the structure menu: Preset (grouped; Illustrative is an engine preset: no hover preview, "engine" tag; Membrane is greyed with its reason; hovering a pure one runs structure.preview-preset after 250 ms), the Keep my components mode appears because the structure has a component of the person\'s.',
          'check: the Components eye hides the shown ones and restores exactly those.',
          'gap: the context menu has no thumbnail or description per item; the Preset group wants painted thumbnails and a description (views.md, structure menu).',
          'gap: the params form has no row for a param no editor claims; the mock draws "Label source ... Edit in Measurements ›" itself (PD.Value is never drawn).',
          'question: a group eye on Components: "restores exactly those" needs the hidden set on the group (scene-model.md says it is kept in the session); the mock keeps it in the view, so a reload forgets it.',
          ...common,
        ]}
      />
    )),
};

export const Mesoscale: Story = {
  render: () =>
    mock(() => (
      <SceneMock
        scene={mesoscale()}
        showAllAfter={8}
        open={['h1', 'h1-entities']}
        loaded={['h1-entities']}
        notes={[
          'check: 41 entities show the first 8 and "Show all (41)" (`viewerSpec.scene.showAllAfter`, 8); Show all lists the rest in place; the search reaches into the entities.',
          "gap: not virtual (perf is out of scope); with 2,000 chains the flattening and row recycling of EC-35 is the built view's.",
          'gap: models.scene lacks a per-group loading state: the Loading row here is the view\'s timer; scene-model.md says children(id, group) is computed on first read, with nothing a view can bind to for "pending".',
          'question: "Show all (N)" is per parent and sticky; after a search clears should a list fall back to its first eight? The mock keeps it open.',
          ...common,
        ]}
      />
    )),
};

export const SameNames: Story = {
  name: 'Same names',
  render: () =>
    mock(() => (
      <SceneMock
        scene={sameNames()}
        open={['s1', 's2', 's2-components']}
        picked="s2"
        notes={[
          'check: two structures called 1CBS read "1CBS" and "1CBS (2)"; the long third name is cut with a fade, its full name in the tooltip (hover it) and in the inspector title. Every command carries the node id, never the label (see the commands strip after a click).',
          'question: scene-model.md says SceneNode.label is "display label, collision-suffixed (Naming)" and also that the suffix is "display only, never stored": which? The mock stores the plain label and the view derives the suffix per parent.',
          'gap: the fake scene stores s2 as "1CBS (2)" in oneStructureScene/sameNamesScene; the mock renames it to "1CBS" to honour display-only.',
          ...common,
        ]}
      />
    )),
};

export const TypeChange: Story = {
  name: 'Type change',
  render: () =>
    mock(() => (
      <SceneMock
        scene={oneStructure()}
        open={['s1', 's1-components', 's1-polymer', 's1-ligand']}
        picked="s1-polymer-cartoon"
        optionsOpen
        notes={[
          "check: with the Cartoon options open, pick Ball & stick, Spacefill, Surface in the type strip: the form below re-renders in place for the new type, opacity is kept, the strip keeps the focus (arrow keys keep moving across it); the row's second line follows (EC-38, EC-249).",
          'check: set opacity to 0.5 then change the type: it stays 0.5. Drag a slider: each move is a representation.update (the strip shows them); the form never takes a change from elsewhere while the field has the focus (EC-42).',
          "gap: the fake representation.set keeps only opacity; EC-38 also says the color theme carries over and the theme's own params (palette, a cut-off) are dropped, so the Chain ID palette resets on a type change.",
          'gap: representation.update merges params shallowly, so a nested group is replaced whole (the mock sends the whole group); the command wants a changed path (commands.md: "with the changed path").',
          'question: a slider run sends a command per move here; "coalesces to one undo step at release" needs the command to carry a coalesce key, which representation.update does not take in the fake.',
          ...common,
        ]}
      />
    )),
};

export const ExtensionTheme: Story = {
  name: 'Extension theme',
  render: () =>
    mock(() => (
      <SceneMock
        scene={extensionScene()}
        open={['s1', 's1-components', 's1-polymer', 's1-other']}
        picked="s1-polymer-cartoon"
        extensions
        notes={[
          'check: the cartoon is colored by PAE (an extension\'s theme, from Model Archive): its quick view is the cut-off beside a small plot; the tile row has two extension tiles; pick Confidence: no quick view, so its name and a generic summary ("2 options"); pick Chain ID and back.',
          'check: open "PAE options": the theme\'s own editor (a histogram with a cut-off line to drag; committed at release as one command) above the generic form of the remaining params.',
          'check: Other holds an extension row with data (Confidence) and one whose data is being fetched (PAE: a spinner and "Fetching from AlphaFold DB", EC-223).',
          "gap: the fake scene node has no way to say a row's fetch finished (state is data; nothing can set it), so the PAE row stays pending.",
          'question: the theme tile row lists extension themes always; EC-310 and EC-312 want "applies to some" and "needs <property>" states on a tile: where does a tile say the structure has no PAE data?',
          "question: theme tiles are the viewer's own control (a painted button strip); @molstar/ui has none. The Commands lane's Color by grid needs the same: promote it when the second one lands.",
          ...common,
        ]}
      />
    )),
};

export const DeepNesting: Story = {
  name: 'Deep nesting (narrow)',
  render: () =>
    mock(() => (
      <SceneMock
        scene={oneStructure()}
        width={300}
        open={['s1', 's1-components', 's1-polymer']}
        picked="s1-polymer-cartoon"
        optionsOpen
        notes={[
          'check: at 300 px the Cartoon options fold shows Visuals and Detail as folds (Helix inside Detail), indented one step each; the third level (Detail › Helix › Profile) is not a fold: it is a row that opens as a page with a back row (EC-251); edits in the page run representation.update.',
          'gap: the params form folds every group at every depth and has no paging; the mock prunes the deep group from the form and puts its page row after the form instead of inside Helix.',
          'question: the page row should sit inside its parent group (under Helix), and the fold\'s head should say what differs from the defaults ("3 changed"); both need the form itself to page.',
          'question: "N at default" counts leaf params (15 for a cartoon here); the sketch says 12. Count leaves or top-level entries?',
          ...common,
        ]}
      />
    )),
};

export const Empty: Story = {
  render: () =>
    mock(() => (
      <SceneMock
        scene={[]}
        notes={[
          'check: nothing loaded says what to do ("Nothing loaded. Open Home or drop a file here.") with the Home command (view.open, a stand-in). Type in the search: with an empty scene it still says nothing loaded; load a scene story and search "xyz" for "Nothing matches" with Clear.',
          ...common,
        ]}
      />
    )),
};
