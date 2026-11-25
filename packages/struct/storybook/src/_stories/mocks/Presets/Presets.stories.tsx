/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Design mock: Presets (presets.md; views.md, the structure menu; ux-principles.md 3, a family of commands opens the
// command menu at its group). Fake data, no engine: the picture is painted from the components' looks. A reference,
// not the source of truth; deleted when the built view lands.

import { onCleanup } from '@molstar/ui/dom';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { MockFrame, mock } from '../../support/mock-frame.js';
import { PresetsMock } from './presets-model.js';
import { PresetsPanel, PresetsStage } from './presets-views.js';

const meta: Meta = { title: 'Viewer/Design/Mocks/Presets', parameters: { layout: 'fullscreen' } };
export default meta;
type Story = StoryObj;

interface Setup {
  ownComponents?: boolean;
  /** Opens the command menu at the Preset group, with this text typed. */
  menu?: string | true;
  /** Opens the Save look as preset sentence with this name. */
  save?: string;
  /** Run first (a preset already saved, the way it came to be). */
  before?: (m: PresetsMock) => void;
  width?: number;
  notes: readonly string[];
}

function story(setup: Setup) {
  return mock(() => {
    const m = new PresetsMock({ ownComponents: setup.ownComponents });
    onCleanup(() => m.dispose());
    setup.before?.(m);
    if (setup.save !== undefined) m.openSave(setup.save);
    else if (setup.menu) m.openMenu('preset');
    return (
      <MockFrame plugin={m.plugin} height="720px" notes={[...setup.notes, ...common]}>
        <PresetsStage mock={m} initial={typeof setup.menu === 'string' ? setup.menu : undefined} />
        <PresetsPanel mock={m} width={setup.width ?? 340} />
      </MockFrame>
    );
  });
}

const common = [
  'check: Preset (the button in the Scene toolbar, and the structure row\'s "…" menu) opens the command menu in its usual place, centred over the stage, a modal, at the Preset group; every apply runs structure.apply-preset through plugin.commands.run (the commands strip) and is one undo step (Mock controls: Undo).',
  "check: a finished apply or save is a toast in the stage's status line, never a row in the panel; the card under the Scene is the highlighted preset's painted thumbnail and description while the menu is open, the applied preset's otherwise.",
  "gap: the command menu's rows have no thumbnail or description slot (icon, title, a meta cell: the count of a highlighted row); presets.md and views.md want a painted thumbnail and a description on every preset. The mock paints them in the card of the highlighted row (a viewer piece beside the menu) and keeps stock rows. A row or form slot in `@molstar/ui`'s CommandMenu would draw them in place.",
  'gap: models.presets does not exist in the fake plugin: the catalog, the saved list and the appliedPreset live in the story; a host UI or a headless test would read them from plugin.models.presets (presets.md, the registry).',
  'gap: nothing in a preset says which icon its row shows (StructPreset has id, kind, title, description, group): the mock uses the look of its first node; a preset may need an icon or a thumbnail field the catalog draws.',
  'question: the draft lists hierarchy presets (default, all models, unit cell, supercell, crystal contacts) beside the representation ones; the menu here lists representation presets only. Are hierarchy presets the same menu (a Hierarchy group) or the Assembly and Crystal symmetry rows of the structure menu?',
  'question: a preset has params (hydrogens, quality, theme with carbon and symmetry colors, focus) and the command menu applies it at their defaults; presets.md puts its form "in the inspector". Is a preset with params a sentence (its fields after its title) when picked, or always at defaults and then "Apply again" with the form?',
  'question: remove-saved and export (commands.md, `preset.remove-saved`, `preset.export`) have no row here: a saved preset needs a place for Remove and Export (a row menu in the command menu, or the structure menu); not drafted.',
];

export const Browse: Story = {
  render: () =>
    story({
      menu: true,
      notes: [
        'check: the menu lists the presets under the captions of their groups (Basic, Surfaces, Quality, Extensions); Level of detail and Membrane are greyed with their reasons ("Not a mesoscale model.", "No transmembrane region found.": EC-253), and picking one says its reason; type "surf" to search across the groups.',
        'check: the card under the Scene follows the highlighted row (arrows or the pointer): painted thumbnail, description and what the row does ("Previews on hover before it is applied", "Engine preset: no preview, applies on click").',
        'check: the highlighted pure preset previews on the canvas once the pointer rests (250 ms), the chip "Preview: <title>" over the picture; moving to another row, the Escape or a click outside reverts it; nothing is committed until Enter or a click (the commands strip stays empty). The first row is highlighted when the menu opens, so its preview shows after the delay without a move.',
        'question: the group captions here are the presets\' `group` strings; the menu opens flat inside the Preset group. presets.md says "the menu\'s grouping": captions or sub-groups to open one by one?',
      ],
    }),
};

export const HoverPreview: Story = {
  name: 'Hover preview',
  render: () =>
    story({
      menu: 'Molecular surface',
      notes: [
        'check: the highlighted row is Molecular surface, a pure preset: after the browse delay (250 ms) its row counts what it would make ("2 components") and the canvas shows the surface as a transient overlay with the chip "Preview: Molecular surface"; the card shows its painted thumbnail. Move the highlight (the arrow keys after clearing the text): the overlay reverts at once and the next one comes after the rest.',
        'check: the preview is a dry run of the pure result against the current components, in the mode the menu holds; it is never a commit: the commands strip stays empty and Undo stays off until Enter.',
        'gap: `config.preview.maxAtoms` (presets.md, preview only under it) cannot be played: the fake structure has no size, so a structure past it (a row says why it does not preview) is not drawn.',
        "question: a pure preset previews through the command's `preview` and `count` ports and its row waits for the manager's browse delay (80 ms by default; the mock sets 250 as the Scene mock did). Is \"the browse delay\" the manager's `browseDelay` or a viewer setting of its own?",
      ],
    }),
};

export const WrappedPreset: Story = {
  name: 'Wrapped preset',
  render: () =>
    story({
      menu: 'Illustrative',
      notes: [
        'check: Illustrative is an engine preset (wrapped): its row has no count and no hover preview, the canvas stays as it is, and the card says "Engine preset: no preview, applies on click" under its thumbnail and description; Enter applies it for real as one undo step (toast "Applied Illustrative (engine preset)"), and Undo restores the checkpoint.',
        "check: clear the text and highlight Membrane and Level of detail: greyed with their reasons, no preview, picking them says why instead of failing; Membrane is an extension's preset, wrapped until its package ports it.",
        'gap: the card says what a wrapped preset lacks in one line; presets.md lists no user-facing wording for it ("engine"), the mock invents the line.',
        "gap: a wrapped preset's thumbnail is painted by the mock from a hand-made result; a wrapped preset has no `build` to paint it from (presets.md, wrapped), so its thumbnail would be an asset the engine preset ships, or none.",
      ],
    }),
};

export const KeepMine: Story = {
  name: 'Keep mine',
  render: () =>
    story({
      ownComponents: true,
      menu: true,
      notes: [
        'check: the structure has a component the person made (Helix 1, the palette mark in the Scene: no preset tag), so the menu shows the Mode toggle under its input (Keep mine, Replace, Add; the group\'s shared argument), keep-mine selected by default (EC-252). Apply Atomic detail: the preset\'s components are replaced, Helix 1 stays; with Replace everything goes; with Add the result comes beside what is there ("Polymer (2)").',
        'check: the preview follows the mode: pick Add and rest on a preset, the overlay draws both; Undo restores the components exactly.',
        "check: after a Replace no component of the person's is left, the next opening of the menu has no Mode toggle (a new manager per opening).",
        "question: presets.md says an extension's preset defaults to add, but the Mode is one value for the whole group (a shared argument); does a preset override it for its own row, or is the extension's preset applied with the menu's mode like the others?",
        'gap: the Mode toggle sits in the command menu\'s shared-argument slot, unlabelled by what it does; the draft says "asked once in the menu as a toggle" and has no words for the three modes beyond their ids.',
      ],
    }),
};

export const SaveAsPreset: Story = {
  name: 'Save as preset',
  render: () =>
    story({
      ownComponents: true,
      save: 'My look',
      notes: [
        'check: Save look as preset (the structure row\'s "…" menu, or the Preset group\'s last row) opens its command sentence in the menu, one field (Name, filled) and the Save action; Enter runs preset.save-current, the menu closes and a toast says "Saved My look as a preset". A name that exists, or none, keeps the sentence open with the error under it and its hint.',
        'check: open Preset afterwards: the saved look is listed under the caption Saved, with its painted thumbnail and description (its components as written) in the card and a hover preview like any pure preset; applying it is one undo step.',
        'question: a saved look generalizes its components into queries "by role where the facts allow, else as written" (presets.md); the description here lists the component names. What does the person see of the generalization (which queries were kept as written, so where it will not apply)?',
        'gap: the saved look has no icon, thumbnail or description of its own to choose; the card paints them from the saved nodes and the description is generated.',
      ],
    }),
};
