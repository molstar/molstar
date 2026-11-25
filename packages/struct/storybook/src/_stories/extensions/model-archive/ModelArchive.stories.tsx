/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Design mock: the Model Archive extension in the viewer's places (extensions.md, The places; its section, F-EXT-MA-1
// to 4): the stage pane "Predicted aligned error" with its stage button, the scene row "PAE", the confidence and QMEAN
// themes in Color by, the confidence track in the band, the atom menu's "Show in PAE". Fake data; the extension's
// packages are not imported. Deleted when the built views land.

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { MockFrame, mock } from '../../support/mock-frame.js';
import { afModel, maModel } from './ma-data.js';
import { createMaMock, type MaMockOptions, ThemeIds } from './ma-model.js';
import { MaStage, type MaStageOptions } from './ma-stage.js';

const meta: Meta = { title: 'Extensions/Model Archive/Mock', parameters: { layout: 'fullscreen' } };
export default meta;

interface Setup extends MaMockOptions {
  width?: number;
  height?: number;
  pane: MaStageOptions['pane'];
  notes: readonly string[];
}

function story(name: string, setup: Setup): StoryObj {
  return {
    name,
    render: () =>
      mock(() => {
        const m = createMaMock(setup);
        const width = setup.width ?? 1100;
        const height = setup.height ?? 660;
        return (
          <MockFrame plugin={m.plugin} width={`${width}px`} height={`${height}px`} notes={setup.notes}>
            <MaStage mock={m} options={{ width, height, pane: setup.pane }} />
          </MockFrame>
        );
      }),
  };
}

/** What every story shares: the places used, and what the drafts do not say. */
const common = [
  'check: places used (extensions.md, The places): Stage pane ("Predicted aligned error", in the panel\'s place or floating) with its toolbar button; Scene row ("PAE" in each structure\'s Other group); Registry entries with their quick views (Confidence and QMEAN in Color by); Sequence track (confidence under the residues); Atom menu rows ("Show in PAE"). Not used: Canvas overlay (the PAE scale sits in the pane, the bands\' legend is the stage\'s lead legend).',
  "gap: commands.md names the family `pae.*` and features.md `pae.read`, `pae.fetch`; the mock adds pae.show { structure, target? } (the picker and the atom menu row), pae.set-strips { on }, and the StagePane mock's stage-pane.open / .close / .pop-out / .dock. None of them is in commands.md's table.",
  'gap: the fake commands.run is synchronous; a fetch\'s busy state is a state its handler sets, and "fetch, then open" is the mock\'s own continuation, not a command result.',
  'gap: models.selection holds no target, so the canvas and the band cannot show the selection from the model alone; the mock remembers the residues of each summary it made.',
  "place: Scene row: the contract has `opens` but no way to say the open needs a fetch first (the PAE row's Open fetches, then opens: F-EXT-MA-4); the mock runs pae.fetch then stage-pane.open. Proposed: `opens` takes a command that may be async and the row is busy until it settles.",
  'place: Stage pane: the contract has no context (which structure the pane is about); the mock keeps it in the extension (pae.show { structure }), so the pane names its row only through its picker.',
  "question: the PAE scale is the extension's AlphaFold DB greens (0 Å dark, 30 Å near white); the StagePane mock drew blue to white. Which is the one?",
];

const both = [maModel, afModel];

export const ModelArchiveModel = story('ModelArchive model', {
  structures: both,
  pane: 'panel',
  personSelection: [9, 19],
  notes: [
    "check: the ModelCIF's PAE (from its associated files) is shown in the panel's place (Stage pane): the Structure picker (two structures here; it lists the AlphaFold DB one too, which shows its Fetch when picked), the pair line, the map with the chain bands and the confidence strips on both axes, the scale, \"Confidence strips\" (pressed: the strips and their bands' legend; press: both go), Back (the arrow) to the Scene panel.",
    'check: hover a cell: both residues light on the fake canvas (a magenta ring) and in the band (magenta); the pair line says "A 12 · B 40 · 3.2 Å"; hover a residue on the canvas or in the band: the plot draws its crosshair at that residue. highlight.set runs only when the cell changes (the ran strip).',
    "check: click a cell: the pair is selected (green on the canvas and in the band; selection.set). The person's earlier selection (A 10–20) is replaced: Undo is the way back (no Restore drawn here).",
    'check: Back shows the Scene panel: under each structure\'s Other, the row "PAE" with its line ("149 residues · 2 chains" for the ModelCIF, "Not loaded · AlphaFold DB" for the other) and, on hover, Open (the gauge). The stage button (bottom right, the gauge) is pressed while the pane is open.',
    'question: the picker lists every structure that has or can fetch a PAE (the mock), or only those with one (the extension today, which shows Fetch buttons in the empty state instead)?',
    'question: the pair line names the aligned residue first, the scored second, with no words for which is which; the extension writes "↓ Aligned residue" and "Scored residue →" under the plot. Are axis words needed?',
    ...common,
  ],
});

export const AlphaFoldDbModel = story('AlphaFold DB model (fetch)', {
  structures: [afModel],
  pane: 'panel',
  notes: [
    'check: the AlphaFold DB model has no PAE yet: the pane (Stage pane) is its empty state, one line and "Fetch PAE (AlphaFold DB)" (primary). Press it: the pane says "Fetching the PAE from AlphaFold DB…" (a busy row), then the plot. One structure: no picker.',
    'check: Back, then the row "PAE" under Other (Scene row): "Not loaded · AlphaFold DB"; its Open (on hover), Enter or a double-click fetches (the row\'s line "Fetching from AlphaFold DB…" and a spinner in place of Open, always shown: a state), then opens the pane; picked, the inspector\'s primary action says "Fetch PAE (AlphaFold DB)", once loaded "Open the PAE plot".',
    'check: the stage button shows while the model can fetch a PAE (F-EXT-MA-4), before the fetch; it opens the pane at its empty state.',
    'question: the row\'s Open on a model without a PAE fetches without asking (F-EXT-MA-4: "click fetches and opens the card"); the read policy (security.md) may refuse a fetch for some origins (EC-344): where does the row say so before the press?',
    ...common,
  ],
});

export const BoxSelection = story('Box selection', {
  structures: [maModel],
  pane: 'panel',
  box: { rows: [46, 88], cols: [96, 143] },
  notes: [
    'check: a box is drawn (A 47–89 aligned, B 5–52 scored): both ranges are marked on the canvas and in the band (yellow), the rest of the plot dimmed; under the scale, "Aligned", "Scored" and "Mean error" (a list of facts), and the footer\'s Clear (highlight.clear { owner: "pae" }). Drag another box: it replaces this one (highlight.mark); Escape in the plot clears it.',
    'check: hovering and dragging never change the selection (EC-226); only a click on a cell does.',
    'question: the box\'s only action is Clear (the drafts name no other), so it takes the footer\'s accent; should the box offer "Select these residues" (the StagePane mock) as the primary, with Clear the lesser action?',
    'question: the extension marks the aligned and scored ranges in two tones; the mock (as the StagePane mock) uses one mark color for both. One tone or two?',
    ...common,
  ],
});

export const ConfidenceColoring = story('Confidence coloring', {
  structures: [maModel],
  pane: 'closed',
  picked: `${maModel.id}/polymer/cartoon`,
  open: [maModel.id, `${maModel.id}/components`, `${maModel.id}/polymer`, `${maModel.id}/other`],
  theme: ThemeIds.plddt,
  notes: [
    "check: the model opened colored by Confidence (the extension's auto preset: pLDDT first, then QMEAN). The inspector (Registry entries with their quick views): Type, then the Color swatches painted with this model's own colors (Confidence and QMEAN among the built-in ones), the caption \"Color Confidence\", and the theme's quick view: its four bands as the legend; pick QMEAN: its scale (0 to 1, orange up to 0.5) as the legend; the canvas follows (representation.color-by).",
    "check: the full form's Color theme select lists the same themes; the extension's two have one param each, the metric (pLDDT, QMEAN: the model's local metrics).",
    "check: the band over the canvas (Sequence track): the residues by chain and, under them, the confidence track in the bands' colors; the stage's legend names the bands (and QMEAN's scale while QMEAN colors).",
    'check: right-click a residue on the canvas: the atom menu (Atom menu rows): Select, Focus (stand-ins for the built-in rows), then "Show in PAE": it opens the pane with that residue\'s row and column lit (pae.show { structure, target }, stage-pane.open) until the pointer moves over the plot.',
    'question: the drafts give the confidence theme "cut-offs over a histogram" (themes.md, extensions.md "their quick views and cut-offs"); the extension\'s pLDDT theme has fixed bands (> 90, 70–90, 50–70, < 50) and one param, the metric, and QMEAN a fixed scale. The mock draws the bands as the legend and no cut-off control: is a cut-off a new param (which?), or the bands\' bounds made editable?',
    'question: the Scene mock\'s "PAE" color theme (a cut-off, a palette, invert) is not in the extension (no PAE theme there). Is a PAE theme planned, or should the Scene mock drop it?',
    "gap: the atom menu has no heading row for the target's label (ux-principles.md: \"the hovered target's label, then Select, …\"); @molstar/ui's context menu has no such item. The built-in rows are two stand-ins.",
    "gap: the Sequence track place gives \"its menu and legend\"; the band here is a stand-in (Seq*'s), with no track menu; the legend is the stage's lead legend. The track's coloring command (the place's third part) is representation.color-by with the Confidence theme, reached from the swatches, not from the track.",
    'gap: Confidence and QMEAN apply only to models that carry the score; the AlphaFold DB model lists no QMEAN swatch (themes.md: one that applies to none is not listed). "Applies to some" (EC-310) is not drawn: one structure per inspector.',
    ...common,
  ],
});

export const Floating = story('Floating', {
  structures: [maModel],
  pane: 'floating',
  notes: [
    "check: the pane popped out (Stage pane, floating) at 420 × 420, the stage's top right, 12 px in (`viewerSpec.stagePane.floating`); the Scene panel stays docked on the right; the canvas is live behind it (hover a residue: the crosshair follows). Move it by its header, resize it from an edge; Dock (the panel icon) puts it back in the panel's place; ✕ or Escape closes it.",
    "gap: at 420 × 420 the plot is about 170 px once the picker, the pair line, the scale and the strips' button fit; the rest scrolls (as in the StagePane mock).",
    ...common,
  ],
});

export const FailedFetch = story('Failed fetch', {
  structures: [afModel],
  pane: 'panel',
  failFirstFetch: true,
  notes: [
    'check: press "Fetch PAE (AlphaFold DB)": the busy row, then the fetch fails: the pane goes back to its Fetch offer (still no PAE) and the error is a toast in the stage\'s status line, bottom left ("Could not fetch the PAE of AF-Q8W3K0-F1: AlphaFold DB did not answer.", its hint muted, Retry), staying until dismissed (B9). Retry fetches again (this time it works) and the toast goes.',
    'check: the same from the scene row\'s Open: the row is busy, then back to "Not loaded · AlphaFold DB", and the same toast.',
    'question: after a failure the pane shows the same offer as before the first try; should it say that the last try failed, or is the status line enough (the StagePane mock asked the same)?',
    ...common,
  ],
});

export const Narrow = story('Narrow', {
  structures: both,
  pane: 'panel',
  width: 420,
  height: 720,
  notes: [
    "check: at phone width the shell is compact: the pane is the shell's sheet (no Pop out, no resize), the Scene panel too; the type strip steps down to md; the band, the canvas, the stage button and the status line keep their places.",
    "gap: the compact width is the shell's (480 px here); `viewerSpec.layout.compactBelowPx` is not in the extension's drafts.",
    "question: a plot at phone width: is the shell's sheet over the canvas right, or should the PAE pane take the full height?",
    ...common,
  ],
});
