/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Design mock: the sequence band and the trajectory row (views.md, Sequence band and Trajectory; formats.md, SeqViewSpec
// and the sequence link; interaction.md, highlight channels; F-SEQ-1 to F-SEQ-7, F-TRAJ-1 to F-TRAJ-5). Fake data, no
// engine and no Seq*: the band is drawn by the story. Deleted when the built view lands.

import { Button } from '@molstar/ui/components/button/button';
import { onCleanup } from '@molstar/ui/dom';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { MockFrame, mock } from '../../support/mock-frame.js';
import { capsid, cbs, hemoglobin, nmr, simulation } from './sequence-data.js';
import { SequenceMock, type SequenceMockOptions } from './sequence-model.js';
import { SequenceStage } from './sequence-stage.js';

const meta: Meta = { title: 'Viewer/Design/Mocks/Sequence', parameters: { layout: 'fullscreen' } };
export default meta;

const rowStyle =
  'display: flex; align-items: center; gap: var(--msui-space-2); flex-wrap: wrap; padding: var(--msui-space-2) var(--msui-space-3); font-size: var(--msui-text-xs);';

function story(options: SequenceMockOptions, notes: readonly string[], extra?: (m: SequenceMock) => () => unknown) {
  return mock(() => {
    const m = new SequenceMock(options);
    onCleanup(() => m.dispose());
    return (
      // a desktop layout (the band over the canvas, the Scene panel beside it): drawn for 720 px at least
      <MockFrame plugin={m.plugin} height="760px" minWidth="720px" notes={notes}>
        <SequenceStage
          mock={m}
          controls={() => (
            <div style={rowStyle} data-mock="controls">
              <strong>Mock controls</strong>
              <Button size="xs" onClick={() => m.clearSelection()}>
                Clear selection
              </Button>
              {extra?.(m)() as never}
            </div>
          )}
        />
      </MockFrame>
    );
  });
}

const common = [
  'check: the band is the shell\'s top pane over the canvas, only the sequences on the canvas\'s background: the followed structure\'s chosen chains stacked, a block a chain, each named at its start by its short chain name ("A, C": the copies one block stands for), the one label the band keeps. No head: color, chains, tracks and the hidden count are the Scene\'s Sequence node\'s. The band, the canvas dots and the Scene rows are three surfaces of one hover: point at a letter and its dot lights, point at a dot and its letter lights, both by `hover.set` (commands strip, surface "sequence" or "canvas"); click selects (Shift+click extends in the chain), the plugin\'s selection says it in Mol* words.',
  'check: the Scene view is the Scene mock\'s shape: the toolbar (Preset and Styles open the command menu at their group, Search puts the filter in the toolbar\'s place, the gear the Component options popover), then each structure with its frame row (when it has frames), Entities, Sequence, Components (Polymer, Ligand, Water with their representation and atoms), Other (Unit cell, Density streaming, Membrane, Assembly symmetry, each with an eye, dimmed while off), Focus, Measurements; the inspector of the picked row under the tree at a fixed height. The Sequence row says "3 tracks · auto" (auto: following automatically); its eye: on another structure follows it, on the followed one hides or shows the band.',
  'check: pick a Sequence row: its inspector, titled Sequence with its facts muted in the header and the eye; Style (Tracks, Text) as an icon strip under its caption, Letters (Plain, Residue type, Secondary structure) as painted swatches under theirs, Chains (All, None, Polymers) as a strip of words (no value in its caption while a segment says it; "2 of 4" when the checklist is hand-picked), the checklist of the chains (entity, "Polymer · chain A" muted, the chain\'s canvas color), Every copy apart; then the Tracks well: a row a track with its eye (an extension\'s marked "Extension"), its footer "N hidden", Show all and Add track (the command menu at the Sequence group).',
  'check: the Sequence row\'s "…" (or a right-click) is F-SEQ-3\'s menu: Add track, Style, Letter colors, Chains (with Every copy apart), Follow automatically, Legend.',
  "gap: models.selection (SelectionSummary) holds no target or ranges, so the band and the canvas cannot light the selection from the model alone; the mock remembers the residues beside it. selection.md's asTarget() would give them.",
  'gap: the band and the dots are drawn by the story in data colors (hover, selection, secondary structure, chain colors); in the product Seq* draws the band, and the colors of the channels are `config.interaction.channels.<name>.color` (interaction.md). The `link` channel (a description link) and `preview` have no cue here: this mock does not play them.',
  'gap: `@molstar/ui` has no check: the chain checklist and Every copy apart are `ViewRow`s with `role="checkbox"` and a check in the icon slot (B5: "a check where it sits in a list"); the chain\'s color is a data dot drawn by the story.',
  "gap: the inspector's facts line (\"3 tracks · auto\") has no `@molstar/ui` part of its own; it is the view header's muted part, where a representation's kind goes (it gives way first at the narrowest width).",
  "gap: the other rows' \"…\" menus (Remove, Rename, the structure menu) and a component's representation inspector are the Scene mock's; here they are greyed with that reason, and a picked row other than Sequence shows its facts (and a structure with frames its Playback).",
  'question: views.md says the band is "one band, shown while the followed structure has polymers"; the mock docks it as the shell\'s `top` view (a pane of the split stage), as shell §2.1 offers. Is the band a pane (resizable, can be folded) or the stage\'s `top` band slot (overlaid, fading, F-SEQ-6 camera below it)?',
  'question: the drafts do not say how a complex stacks in the band. The mock stacks the chosen chains as SeqViewSpec lays out several sequences: one block a chain (copies of one entity as one block unless Every copy apart), in chain order, each named by its short chain name, its tracks under its letters, one shared ruler per block; the blocks scroll together. Is that the layout, and does a block show its chain name only, or the entity too?',
  'question: F-SEQ-3 puts chains as "all, polymers, every copy apart" on the node; the author\'s reference has a Chains strip (All, None, Polymers), a checklist of the chains and Every copy apart as a check. The drafts name no checklist nor its command; the mock registers sequence.show-chain and sequence.set-apart (and sequence.set-chains, sequence.open-chain, sequence.set-legend: commands.md names none of them). And the fake has no non-polymer chains, so All and Polymers look alike here.',
  'question: views.md\'s Scene sketch says the Sequence row\'s facts are "Tracks · chain A"; the author\'s reference says "3 tracks · auto". The mock follows the reference. Which?',
  "question: the Sequence eye: F-SEQ-2/F-SEQ-3 say \"eye = the band follows it\"; on the structure already followed the mock lets it hide and show the band (sequence.set-style none, then the last style). Is hiding the eye's, or only the toolbar item's and Style's?",
  'question: views.md says "Focus has no panel" and puts Measurements after the structures; the author\'s reference has Focus and Measurements rows under each structure. The mock draws them under the structure, both "none". Which?',
  'question: F-SEQ-3 names "follow automatically" and "legend" in the Sequence node\'s menu; views.md\'s inspector names only tracks, style, letters, chains. The mock keeps both in the "…" menu only. Should the inspector have them (an Options part under the tracks)?',
];

export const Band: StoryObj = {
  render: () =>
    story({ structures: [cbs, hemoglobin], style: 'tracks', followed: 's2' }, [
      ...common,
      'check: follow. Two structures are loaded; the band shows the followed one, 4HHB (its eye on, 1CBS\'s off and dimmed). Press the eye on 1CBS\'s Sequence row: `sequence.follow { structure }` (the status says "The sequence follows 1CBS" as a toast). Turn Follow automatically on in the Sequence row\'s "…" menu (its facts say "· auto"), select a residue of the other structure on the canvas: the band moves to it (F-SEQ-2: the structure whose selection grew last).',
      "check: Text and Tracks. The toolbar item (or the inspector's Style) switches Tracks, Text and None; None closes the band (the pane goes), the Sequence row stays, \"Hidden\". Text wraps each chain in lines of 40 with the first residue's number; Tracks has the ruler, letters and secondary structure across, no row labels (a row's name is its tooltip). Letters recolors the letters (Plain, Residue type, Secondary structure), as the command menu's Color by does.",
      'check: the complex. 4HHB\'s band shows two blocks, "A, C" and "B, D" (copies of one entity); Every copy apart makes four, "A" to "D". Untick a chain: its block goes and the Chains caption says "3 of 4"; Chains None (or every chain unticked) hides the band and the Sequence row says "No chain shown" (EC-124); All brings every chain back.',
      "question: the toolbar's Sequence item has its own menu (None, Text, Tracks, Edit in Scene: views.md) while ux-principles.md 3 says a visible button that names a family opens the command menu. Which? Add track does open the command menu at the Sequence group.",
    ]),
};

export const Tracks: StoryObj = {
  render: () =>
    story(
      {
        structures: [hemoglobin],
        style: 'tracks',
        tracks: ['ruler', 'letters', 'secondary-structure', 'ext:conservation'],
        hiddenTracks: ['ext:plddt-confidence', 'ext:ligand-contacts'],
        pickSequence: true,
      },
      [
        ...common,
        "check: the Sequence node is picked: four tracks are on (the core's ruler, letters and secondary structure, and an extension's Conservation, under each chain's letters); two are hidden, said in the Tracks well's footer (\"2 hidden\", Show all). Show all runs sequence.add-track once per track; the eye of a row adds or removes one; Add track opens the command menu at the Sequence group, where a track already in the sequence is listed greyed with its reason.",
        'check: Letters (Plain, Residue type, Secondary structure) recolors the letters; Legend (the Sequence row\'s "…") shows what the colors mean over the canvas (top left, `@molstar/ui`\'s Legend).',
        "gap: the \"track's colorings color the 3D polymer\" of F-SEQ-4 is not drawn: the canvas keeps its chain colors; and the legend lists only secondary structure (the tracks' own legends are the extensions').",
        'gap: Tracks is a ViewRow list with an eye each; an extension\'s track is marked by its "Extension" fact only, and there is no way to reorder (not drafted).',
        'question: "N hidden" counts the tracks the person turned off; the draft does not say whether it also counts tracks that do not fit the band\'s height (a short band). The mock only counts the first.',
      ],
    ),
};

export const BigStructure: StoryObj = {
  name: 'Big structure',
  render: () =>
    story({ structures: [capsid], style: 'tracks', chain: '0.1' }, [
      ...common,
      "check: HIV capsid has 2,086 chains, past `config.sequence.maxChains` (500): the inspector's checklist lists its four entities (with their chain counts), not its chains; the band shows one chain a ticked entity (its first copy). Click a chain's blob on the canvas: it is selected and its entity's block shows that chain (`sequence.open-chain`).",
      'check: past the size gate whole chains light (EC-125): point at any letter of the opened chain and every dot of that chain lights on the canvas (hover.set carries the chain, not a residue); point at that chain\'s blob and the whole band row lights. A click selects the whole chain ("Chain Capsid protein 1").',
      'gap: the gate\'s own size (residues, items) is Seq*\'s and not drafted (EC-125 says only "past the size gate"); the mock treats the structure as past it because it is past the chain count. The two gates are one here.',
      'gap: the fake canvas draws 42 chains of the 2,086 as blobs; a chain on the canvas that is not the opened one has no row in the band, so hovering it lights nothing there (the band shows one chain).',
      'question: how does a person open a chain among 1,152? With no picker in the band, the mock opens the chain picked on the canvas; the draft says only "Open a chain" (EC-350). A search by chain id in the inspector, or the canvas pick, or both?',
      'question: past the gate, does the band say that it lights whole chains (the old head said "2,086 chains · whole chains")? With no head, the mock says it nowhere.',
    ]),
};

export const Trajectory: StoryObj = {
  render: () =>
    story({ structures: [simulation], style: 'tracks' }, [
      ...common,
      'check: Adenylate kinase has 120 frames: its frame row sits under the structure in Scene (Frame, "n / 120", a scrubber, previous, next, play: `@molstar/ui`\'s TimelineRow); a drag of the scrubber runs trajectory.set-frame (one request in flight, the latest wins: EC-111), play runs trajectory.play, a press again trajectory.stop. Playing and scrubbing move the fake canvas\' dots; the band keeps its sequence and a hover is not cleared (F-SEQ-7, EC-114).',
      'check: while the row is on screen the canvas shows a compact chip ("Frame 3 of 120", the status chips of `@molstar/ui`; a press picks the structure in Scene). Close the Scene panel (the rail\'s button, or open Selection): the full bar appears over the canvas\' bottom (scrubber, previous, next, play, mode) and the chip goes (F-TRAJ-3, EC-112).',
      "check: pick the structure: its Playback well has only what the app owns: the mode (Loop, Palindrome, Once) and the periodic box (As in the file, Molecules whole, Into the box, No jumps). Play, the scrubber, previous, next and the speed (0.25× to 4×, the tick follows it) are the TimelineRow's, in the tree and in the bar.",
      'gap: the "mode" has no command of its own in commands.md (`trajectory.play` takes it); the mock registers trajectory.set-options (mode only). The periodic box menu is a Select in the well here, a "menu" in views.md: the canvas bar\'s menu is not drawn.',
      "gap: `@molstar/ui`'s TimelineRow has no actions slot, so the mode sits in a second row of the bar (a Select) and the periodic box is in the inspector only.",
      'question: the full bar sits at the stage\'s bottom centre (the chips slot); views.md says "above the toolbar", the stage spec\'s `lead` slot is "a playback deck" at the top left. Which?',
      'question: the row shows "Frame 3 / 120" (the row\'s label and counter); views.md writes "Model 3 of 10". TimelineRow\'s counter is "3 / 10": the chip says "Model 3 of 10" in people\'s words, the row does not.',
    ]),
};

export const NmrModels: StoryObj = {
  name: 'NMR models',
  render: () =>
    story(
      { structures: [nmr], style: 'text' },
      [
        ...common,
        'check: 1D3Z is an NMR ensemble of 10 models loaded as the frames of one structure (F-TRAJ-5): "Model 1 / 10" is the row\'s label, the scrubber steps through the models (a hundred thousand frames would go by fraction: the label exact).',
        'check: "Each model its own structure" (the mock control runs structure.apply-preset { preset: "all-models" }): one structure per model under one group row, the first 8 and "Show all (10)" (`viewerSpec.scene.showAllAfter`, EC-349); the frame row and the chip are gone; the canvas draws the models together. "As frames" puts it back. The band follows the first model; Text style here for the short chain.',
        'gap: presets.md lists "all models" as a hierarchy preset but gives no id nor a place in the Preset menu for it; the mock uses `structure.apply-preset { structure, preset: "all-models" | "default" }` from the strip below, standing for the structure menu.',
        'gap: with one structure per model, the Sequence node, the band\'s chains and the selection "apply per model or to all" (EC-349) are not drawn: each model would need its own Sequence node, or one for the group; the draft says neither.',
        "question: with the ensemble as frames, a residue's hover in the band lights it in the shown model only; as separate structures, in all of them or the followed one? The draft is silent.",
      ],
      (m) => () => (
        <>
          <Button
            size="xs"
            onClick={() => m.plugin.commands.run('structure.apply-preset', { structure: 's4', preset: 'all-models' })}
          >
            Each model its own structure
          </Button>
          <Button
            size="xs"
            onClick={() => m.plugin.commands.run('structure.apply-preset', { structure: 's4', preset: 'default' })}
          >
            As frames
          </Button>
        </>
      ),
    ),
};
