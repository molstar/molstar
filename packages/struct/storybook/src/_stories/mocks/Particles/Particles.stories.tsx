/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Design mock: Particles (views.md, Scene and Particles; features.md F-PART-1 to 13; scene-model.md, Particle lists;
// edge-cases.md EC-373 to EC-381). Each list a root node of the Scene tree, its frame row, representations and unit cell
// under it; the inspector of the picked row. Fake data, no engine: a list is a count and a seed, a target's load a
// timer, a pack's tiles a counter. A reference, not the source of truth. Deleted when the built view lands.

import { derive } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { onCleanup } from '@molstar/ui/dom';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { MockFrame, mock } from '../../support/mock-frame.js';
import { ParticlesMock, type Story } from './particles-model.js';
import { ParticlesPanel } from './particles-panel.js';
import { ParticlesStage } from './particles-stage.js';

const meta: Meta = { title: 'Viewer/Design/Mocks/Particles', parameters: { layout: 'fullscreen' } };
export default meta;

const rowStyle =
  'display: flex; align-items: center; gap: var(--msui-space-2); flex-wrap: wrap; padding: var(--msui-space-2) var(--msui-space-3); font-size: var(--msui-text-xs);';

/** What the mock stands in for beside the panel: the canvas, and the switches that make the edge cases happen. */
function Stage(props: { mock: ParticlesMock }) {
  const { mock: m } = props;
  return (
    <div style="flex: 1; min-width: 0; display: grid; grid-template-rows: 1fr auto;">
      <ParticlesStage mock={m} />
      <div style={rowStyle} data-mock="controls">
        <strong>Mock controls</strong>
        {m.story === 'failed' ? (
          <Button
            size="xs"
            pressed={derive(m.pdbHas, (s) => s.has('9ZZZ'))}
            onClick={() => {
              const next = new Set(m.pdbHas.value);
              if (next.has('9ZZZ')) next.delete('9ZZZ');
              else next.add('9ZZZ');
              m.pdbHas.set(next);
            }}
          >
            The PDB has 9ZZZ
          </Button>
        ) : null}
        {m.story === 'huge' ? (
          <Button size="xs" onClick={() => m.moveCamera()}>
            Move the camera
          </Button>
        ) : null}
        <span>undo steps: {m.steps}</span>
      </div>
    </div>
  );
}

function story(s: Story, notes: readonly string[], narrow = false) {
  return mock(() => {
    const m = new ParticlesMock({ story: s });
    onCleanup(() => m.dispose());
    return (
      <MockFrame plugin={m.plugin} height="860px" width={narrow ? '200px' : '100%'} notes={notes}>
        {narrow ? null : <Stage mock={m} />}
        <ParticlesPanel mock={m} width={narrow ? 200 : 360} inspectorHeight={narrow ? 560 : 500} narrow={narrow} />
      </MockFrame>
    );
  });
}

const common = [
  'check: the Scene view as in the Scene and Volume mocks (toolbar: Preset, Styles, Search, Component options; the tree; the inspector of the picked row at a fixed height under it). A particle list is a root row (views.md, Particles: after the volumes, before Measurements) with its facts on the label\'s line ("4,212 particles · 1 target"), the eye and "…"; under it its frame row (a list with frames), each representation (its type as the label, its color theme as the facts, a uniform color as a mark) and its Unit cell (eye).',
  "check: the eyes show on the row's hover or keyboard focus, and always while the node is hidden (`Button` `rowState`); the spinner and the warning are marks and always show.",
  'check: a list\'s "…": Add representation › (Spacefill, Orientation, Fibers, Target: a type the list cannot have disabled with why, EC-375), Focus (`particles.focus`: a toast here, the camera in the viewer), Move (the Selection mock\'s), Remove (a toast; Undo takes it back). A representation\'s "…": Remove. Removing the picked node closes its inspector.',
  "check: a list's inspector (scene-model.md, Particle lists; F-PART-8): title the list, kind \"Particles\", the eye; its facts as plain rows; Targets (the quick section: each target a row, its source muted, a spinner while it loads, a warning with why when it failed; the picked target's source under them: a PDB id or a URL with Set, a file); then Source (the format's read params, `particles.set-source`), Playback (frames) or Tiles (a pack).",
  'check: a representation\'s inspector (B3): title its list (as a structure representation\'s is its component), kind "Particle representation", the eye; the type strip under "Type **…**" (four types; a type the list cannot have greyed with why), the color swatches under "Color **…**" (the themes a list has: the others greyed with why; Uniform dotted, its press opens the picker in place), Opacity and Size (the size theme\'s scale), then Type, Color theme, Size theme with their params buttons. A type change keeps the themes and the opacity (`particles.set-representation { type }`), the strip keeps the focus.',
  "gap: no particles icon in the set: a list's row uses `grip-vertical` (dots), Orientation `axis-3d`, Fibers `line-squiggle`, Target `structure`.",
  "gap: the full form leaves out the base geometry params (clip, LOD, culling, material) and the Target's deeper groups (blob surface, site colors, volume iso value); the storybook mirrors the engine's params by hand.",
  "gap: `@molstar/ui` has no field-with-buttons row: the target's source is a plain `ViewRow` with a `TextInput` as its content and Set and Open file as its trailing buttons, kept shown by `rowState` (a row's trailing buttons are actions on hover otherwise). A file picker is a stand-in (`ribosome.pdb`).",
  'question: the targets are facts of the list, not scene nodes (scene-model.md, Particle lists: an assembly has hundreds). Should a target be a row of its own under the list (an eye per target, its own Target params), at least for a list with a few?',
  'question: one source field for the picked target (a press on a target row picks it); with one target the list reads as "Target 1". Should a list with one target show only the field, and name the target by its source once set ("4V4Q")?',
];

export const OneList: StoryObj = {
  name: 'One list',
  render: () =>
    story('one-list', [
      ...common,
      'check: run_data.star (RELION STAR, tomogram TS_01 of three: 4,212 particles, orientations, class 1–4, score) is read with its target given as 4V4Q: the row\'s spinner and the target\'s line show it loading (1.2 s), then a toast "4V4Q · PDB stands for the particles of run_data.star"; Target draws each particle as the ribosome (entity color), Spacefill is there and hidden, the cell drawn.',
      'check: Source: pick TS_02 as well in Tomograms: the list is read again (`particles.set-source`), the count becomes 8,602, the representations and their eyes stay; one undo step. None picked reads all three (12,480).',
      'check: type 6YYT in the source field and Set: the target loads again from that entry (`particles.set-targets { ref, targets: [{ target: 0, source: { pdb } }] }`); a URL goes as `{ url }`; Open file as `{ file }`.',
      'check: pick the Unit cell row: its inspector has Color and Opacity (`particles.set-unit-cell`); its eye hides the cell on the canvas.',
      "question: a STAR's Source reads TS_01 only (the engine's default: the first tomogram). Should a list open with all its tomograms, or ask which at load (Home's Open files shows the read params once the format is known: formats.md)?",
    ]),
};

export const Representations: StoryObj = {
  render: () =>
    story('representations', [
      ...common,
      'check: a CellPack assembly (86,412 particles, 41 entities in 3 compartments, 12 fibers, orientations) with Spacefill (Entity), Orientation (Uniform) and Fibers (Compartment); Orientation picked: its params are the axis length and the three axis colors.',
      "check: switch the type strip through Spacefill, Orientation, Fibers, Target: the row's icon and label follow, the canvas redraws (dots, three short axes, polylines, a ring of sites per particle). All four are offered: this list has orientations and fibers.",
      'check: Color: Hierarchy is offered (entities in compartments); Attribute is greyed ("No per-particle values in this list"); Uniform opens the picker in place and its color shows as a mark on the row.',
      "check: Size changes the size theme's scale (Particle size: radius × scale; F-PART-3); Opacity the representation's alpha. One undo step each, at the slider's release.",
      "question: views.md's Defaults draw an assembly with Target, Spacefill for untargeted particles, and Fibers; this story shows the other types for the strip. Is Orientation useful on an assembly at all, or only for picks?",
    ]),
};

export const Frames: StoryObj = {
  render: () =>
    story('frames', [
      ...common,
      "check: a Simularium file with 40 frames: the frame row first under the list (`@molstar/ui`'s TimelineRow: \"n / 40\", a scrubber, previous, next, play), Target (Entity: actin, Arp2/3, capping protein, from the file's geometry) and Fibers under it. Play runs `particles.play`, a press again `particles.stop`; the scrubber `particles.set-frame` (one request in flight, the latest wins: EC-111's rule).",
      'check: the stage\'s chip says "Frame 3 of 40" and picks the list; the row\'s facts follow the frame (EC-376: 1,200 particles at frame 1, 2,409 at frame 40: actin polymerizes); the canvas moves the particles and draws more of them.',
      "check: the list's inspector has Playback (Mode: Loop, Palindrome, Once; Seconds per pass: `particles.set-options`) and the Frames fact (40 · 1,200 to 2,409 particles); Orientation is greyed (none in this file).",
      "gap: the full canvas bar (F-TRAJ-3: when the row is off screen) is the Sequence mock's; here the panel is always open, so only the chip shows.",
      "question: a frame is view state, not a step (F-PART-4, as a trajectory's). Is a list's frame kept in a session (a snapshot of frame 12), as a structure's model index is?",
    ]),
};

export const HugeList: StoryObj = {
  name: 'A huge list',
  render: () =>
    story('huge', [
      ...common,
      'check: a particle pack read by range (mycoplasma.mspk, 48.2 M particles in 512 tiles, 112 targets): the row reads "Reading…" with a Loading row under it and its inspector "Reading mycoplasma.mspk…" (0.9 s); then the tiles in view load four at a time, coarse first (big faint dots), finer as they load; the row\'s facts say what is drawn of how many ("1.2 M of 48.2 M drawn", EC-374).',
      'check: the inspector: Particles "48.2 M in 512 tiles"; Targets the first eight and Show all (112) (`viewerSpec.scene.showAllAfter`), "Set by the pack" in place of the source field (`particles.set-targets` is blocked for a list read by tiles); Tiles: what one tile holds, what is in view, loaded, drawn, then Follow the camera, Particles per step, Draw at most, Occlusion (`particles.set-tiles`).',
      'check: Move the camera (the mock control): other tiles come into view and load; with Follow the camera off they do not. Draw at most 500,000 caps the drawn count.',
      'check: Orientation is greyed ("A list read by tiles has no orientation axes": the engine\'s orientation needs the whole list); Target is drawn with the hierarchy colors.',
      'question: what loads is the tiles in view (frustum, then occlusion); what is drawn is at most the budget per step and the cap. Should the row say tiles too ("37 tiles"), or only particles as now?',
      'question: `config.particles.tiles.fromCount` (2,000,000, views.md) tiles a list loaded whole past it; nothing in the engine does that on its own today (a pack is tiled by its writer). Is that threshold wanted, or are only packs drawn by tiles?',
    ]),
};

export const FailedTarget: StoryObj = {
  name: 'A failed target',
  render: () =>
    story('failed', [
      ...common,
      'check: run_data.star with its target given as 9ZZZ, which the PDB does not have (EC-373): after the wait the target\'s line says "9ZZZ · PDB · failed" with a warning (why in its tooltip), the row a warning mark, and the stage\'s status line "Target 1 of run_data.star did not load: No entry 9ZZZ in the PDB." with its hint muted and Retry, Show; it stays until its ✕. The particles stay dots (spacefill) on the canvas.',
      'check: "The PDB has 9ZZZ" on (the mock control), then Retry: the target loads and the list draws it. Or type 4V4Q in the source field and Set.',
      "question: a failed target leaves the list `ok` (scene-model.md: the target's state is `failed`); should the Target representation's row also carry the mark, since it is the one drawing spheres in its place?",
    ]),
};

export const Narrow: StoryObj = {
  render: () =>
    story(
      'one-list',
      [
        ...common,
        "check: at 200 px (the narrowest docked width is 180): the tree's facts fade, the type strip steps down to `md`, the target's field keeps its buttons on the trailing column (the label fades), the forms put labels over values; nothing overflows.",
        'gap: the stage is not shown; the panel alone at the docked width.',
      ],
      true,
    ),
};
