/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Selection as the viewer builds it (viewer › Selection), over the real plugin: the panel, the selection bar, the
// measure tool's hint, the atom and canvas menus. It replaced the `Mocks/Selection` design mock. The plugin reads
// fixtures only (the stories' read policy).

import { State } from '@molstar/core/reactive';
import { onCleanup, Show } from '@molstar/ui/dom';
import { createStructViewer, DefaultStructViewerSpec, domCanvasHost, type StructViewer } from '@molstar/struct-viewer';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { DesignNotes, mock } from '../support/mock-frame.js';
import { createRealPlugin, type RealPlugin } from '../support/real-plugin.js';
import { RealRanStrip } from '../support/real-stage.js';
import { hostFrame, viewerHostStyle } from './Viewer.stories.js';

const meta: Meta = { title: 'Viewer/Selection', parameters: { layout: 'fullscreen' } };
export default meta;

interface SelectionOptions {
  /** What is selected at the start (a target as typed), and in which mode. */
  readonly select?: string;
  readonly mode?: 'interact' | 'select';
  /** Run after the start: a section opened, a color applied, the tool on. */
  readonly then?: (viewer: StructViewer) => Promise<unknown>;
  readonly width?: string;
  readonly height?: string;
  /** 1CBS loaded this many times (two: a model to move beside the other). */
  readonly copies?: number;
}

function selectionStory(options: SelectionOptions, notes: readonly string[]): StoryObj {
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
          <div data-real="selection" data-layout-frame={hostFrame(options)} style={viewerHostStyle(options)} />
        ) as HTMLElement;
        queueMicrotask(async () => {
          const r = await createRealPlugin();
          if (gone) return void r.dispose();
          made = r;
          viewer = await createStructViewer(r.plugin, host, DefaultStructViewerSpec(), { canvasHost: domCanvasHost });
          if (gone) return void viewer.dispose().then(() => r.dispose());
          real.set(r);
          for (let i = 0; i < (options.copies ?? 1); i++) await r.loadFixture('1cbs_full.bcif', { copy: i > 0 });
          await r.plugin.settle();
          await viewer.run('selection.set-mode', { mode: options.mode ?? 'select' });
          // an atom's address selects that atom (the element level), anything else at the toolbar's level
          const atom = options.select?.includes('.') ? { granularity: 'element' } : {};
          if (options.select) await viewer.run('selection.set', { target: options.select, ...atom });
          await viewer.run('view.open', { view: 'selection' });
          await options.then?.(viewer);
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

const gestures = [
  'check: Measure a distance: the pill’s ruler (pressed while on) shows the active tool’s chip over the canvas ("Measure", "Click two atoms for a distance", Esc, Done); two atom clicks make the distance (one undo step), the selection untouched; Escape or Done ends it and clicks select or focus again.',
  'check: right-click an atom: the atom menu titled by its label (Select, Add to selection, Focus, Show surroundings, Color… with a swatch per color, Show as…, Measure from here, Make a component, Copy address); right-click empty canvas: Reset camera, Back, Select all, Clear selection, Screenshot.',
];

/** Eight residues selected: the summary, the sections, the bar. */
export const Selected = selectionStory({ select: 'A:10-17' }, [
  'check: the summary "8 residues" with "1CBS · 8 residues", Focus, Clear and … (Previous selection, History, Named selections, Save as…, Subtract from every component); under it the row Select all, Invert, Expand to ▾, Around ▾.',
  'check: Color a selection: Color, transparency, glow is open; pick a swatch, Apply: the residues take the color and the layer is listed under the form as a row: a drawn swatch (press it for the picker: a pick recolors the layer), the target, the hex, the grip (drag, or the arrows on it, to reorder) and Remove always shown; Clear all under two; Reset takes the kind back.',
  'check: the bar over the canvas: "8 residues" as a menu, then Color (opens this section), Show as (the command menu on Show [selection] as …), Hide, Clear; Clear leaves "Selection cleared · Restore" for 8 s.',
  ...gestures,
]);

/** Nothing selected, Interact mode: the hint offers Select on the canvas. */
export const EmptyInteract = selectionStory({ mode: 'interact' }, [
  'check: "Nothing selected. Clicks on the canvas focus now. …" with Switch to Select, which switches the mode and the hint; every section greyed with "Select something first".',
  ...gestures,
]);

/** Hide the solvent: water selected, the bar’s Hide. */
export const HideTheSolvent = selectionStory({ select: 'water' }, [
  'check: Hide the solvent: the waters are selected; the bar’s Hide makes them invisible (one undo step), Undo brings them back.',
  ...gestures,
]);

/** Measure and label: three residues picked, an angle added. */
export const Measure = selectionStory(
  {
    select: 'A:10',
    then: async (v) => {
      await v.run('selection.add', { target: 'A:20', granularity: 'residue' });
      await v.run('selection.add', { target: 'A:30', granularity: 'residue' });
      await v.run('measurement.add', { kind: 'angle' });
      await v.run('view.show-section', { view: 'core.tab.selection', section: 'measure' });
    },
  },
  [
    'check: Points: three rows numbered 1–3, each the residue’s name with its numbers and chain, "1CBS" beside it; the grip (drag, or the arrows on it) and Remove; the header’s pointer toggle "Pick points on the canvas · Esc stops" turns the measure tool on (pressed while on), the toolbar’s More › Measure the same tool.',
    'check: Measure: a row per kind saying what it takes ("points 2–3", "points 1–3", "needs 4 points", "of the selection"); Dihedral greyed with why; a click on Distance adds it at once (one undo step).',
    'check: Added: "Angle 1xx.xx°" with its three points; its eye hides it; its "…": Options (Label, Text color, Text size, Color, Line width, under the row: type a label, pick a color; a slider’s drag is one undo step), Hide, Focus, Select its points, Remove. "Options for every measurement" folds the distance unit and text color.',
    ...gestures,
  ],
);

/** Clipping: the front cut away through the ligand (Front away), active (its handles, the clip tool's chip), the ligand kept whole. */
export const Clipping = selectionStory(
  {
    select: 'ligand',
    then: async (v) => {
      await v.run('view.show-section', { view: 'core.tab.selection', section: 'clipping' });
      const r = await v.run('clipping.add', { target: 'selection', keepWhole: true });
      const ref = r.ok ? (r.value as { ref?: string } | undefined)?.ref : undefined;
      if (ref) await v.run('tool.set', { tool: 'clip', args: { ref } });
    },
  },
  [
    'check: Cut: the shape strip (Plane, Sphere, Box, Cylinder, Cone) once, then Through the middle, Around the selection (greyed for a plane: it has no inside) and Draw, each saying what it makes for the shape; the front cut away through the ligand, the ligand kept whole (its pocket open; "Kept whole" says its atoms); the row "Plane 1" with what it cuts, Draw in the scene and Remove; its editor open (no shape switch: a cut keeps its shape): Cut away the other side, the folds.',
    'check: Draw (pick Sphere first): the chip says how to drag, the cursor a crosshair, the camera’s drag off; press on the ligand and drag: a dashed circle, the rest dimmed; release: a sphere kept around the press at the ligand’s depth (one undo step), its handles on, Draw no longer pressed; Esc during a drag cancels it; a Box drag a rectangle, a Plane drag a line and its arrow.',
    'check: the clip tool’s chip over the canvas ("Clip", "Drag a handle to move, turn or size the cut", Esc, Done); the cut’s handles in 3D: drag an arrow (it moves; one undo step on release), a ring (it turns), a knob (it sizes); a click on a handle never selects nor focuses; Esc or Done hides them.',
    'check: fold Clipping, open Color or switch to Scene: the handles and their translucent body go, the cut stays; open Clipping again: they come back.',
    'check: Box › Through the middle: a slab keeping a slice through the ligand, its Depth slider under the flip; Sphere › Around the selection: a sphere keeping the pocket, its Diameter (a box or a cylinder around it alike); Settings › Ghost on shows what the cut removes as a faint tint; Cut by Instance says "whole copies".',
    'check: New cuts › Representations narrowed to one type cuts only that type; Scene’s row menu “Clip this…” on the polymer makes a plane, active.',
    ...gestures,
  ],
);

/**
 * Seven representations of the ligand (its three and four more): the representations field (params §3's checklist)
 * where a list of them is picked: New cuts' Representations, the cut's own, Color's.
 */
export const ClippingSevenRepresentations = selectionStory(
  {
    select: 'ligand',
    then: async (v) => {
      for (const type of ['spacefill', 'gaussian-surface', 'line', 'point'])
        await v.run('representation.set', { target: 'selection', type });
      await v.run('view.show-section', { view: 'core.tab.selection', section: 'clipping' });
      const r = await v.run('clipping.add', { target: 'selection', keepWhole: true });
      const ref = r.ok ? (r.value as { ref?: string } | undefined)?.ref : undefined;
      if (ref) await v.run('tool.set', { tool: 'clip', args: { ref } });
    },
  },
  [
    'check: New cuts › Representations says "All representations"; opened, under the field: All and None, a search ("Search representations"), the seven types by their names (Cartoon, Ball & Stick, Spacefill, …), each checked; None says "None" and greys the kinds "needs a type to cut"; one checked says its name, two "Cartoon, Ball & Stick", three "3 of 7"; "surf" in the search leaves the surface; Escape or a press outside closes it.',
    'check: the cut’s editor: Representations under its size, the same field over every representation ("Spacefill of …"); one off cuts it no more (one undo step), the list staying open; None is refused (a cut keeps one) and the field puts them back.',
    'check: Color, transparency, glow › Representations: "All representations"; opened, every registered type with a search; one picked, Apply colors only that type.',
    ...gestures,
  ],
);

/** Move: two copies of 1CBS, the second moved by hand (its handles on). */
export const Move = selectionStory(
  {
    copies: 2,
    then: async (v) => {
      const second = v.plugin.models.scene.roots.value.filter((n) => n.kind === 'structure')[1];
      await v.run('view.show-section', { view: 'core.tab.selection', section: 'move' });
      if (second) await v.run('tool.set', { tool: 'move', args: { ref: second.id } });
    },
  },
  [
    'check: Move: one compact picker (Structures, then Components: "Polymer of 1CBS"), the second copy picked; select a ligand: its component ("Ligand of 1CBS") is shown and moves alone; Move it by hand is pressed and its handles are on the second copy at a fixed size on screen: drag an arrow (it slides), a ring (it turns), the center (it moves in the screen’s plane); the release is one undo step and the numbers follow.',
    'check: type a turn (Turn axis 0 1 0, Turn 90): the copy turns about its center; Reset puts it back where it was loaded; Done hides the handles; Esc during a drag cancels it, a second Esc ends the tool.',
    'check: Scene’s row menu Move… on the first structure puts the handles on it and opens this section.',
    ...gestures,
  ],
);

/** Superpose: two copies of 1CBS, the second moved away, three atoms picked in the first and two in the second. */
export const Superpose = selectionStory(
  {
    copies: 2,
    mode: 'select',
    then: async (v) => {
      const [first, second] = v.plugin.models.scene.roots.value.filter((n) => n.kind === 'structure');
      if (!first || !second) return;
      await v.run('structure.transform', {
        structure: second.id,
        matrix: [0.8, 0, -0.6, 0, 0, 1, 0, 0, 0.6, 0, 0.8, 0, 30, -10, 5, 1],
      });
      const atom = (structure: string, n: number) => ({
        target: { structures: [structure], select: { address: `A:${n}.CA` } },
        granularity: 'element',
      });
      await v.run('selection.set', atom(first.id, 10));
      await v.run('selection.add', atom(first.id, 20));
      await v.run('selection.add', atom(first.id, 30));
      await v.run('selection.add', atom(second.id, 10));
      await v.run('selection.add', atom(second.id, 20));
      await v.run('view.show-section', { view: 'core.tab.selection', section: 'superpose' });
    },
  },
  [
    'check: Superpose by chains (the default): a row a structure with a select under it ("Selection · …", the chain A, "Leave out"); the atoms picked are in the selection, so both rows take part, the second moves onto the first; the Reference select puts the second first; pick chain A in each and Superpose: the copies come together, one undo step; Put back returns the second where it was.',
    'check: Method Atoms: Pairs lists the picked atoms by place ("CA · ILE 10 · A ↔ CA · ILE 10 · A"), the third without a partner; Apply is greyed with "3 atoms in 1CBS, 2 in 1CBS (2)" until a third atom is picked in the second (Select, click the canvas); then Superpose pairs them in order.',
    'check: Methods that cannot run are greyed with why in their tooltip; Ligands lists each structure’s ligand residue ("REA 200 | B"), TM-align the chains; Residue order (by chains) pairs without a sequence alignment; All atoms uses every polymer atom.',
    ...gestures,
  ],
);

/** Narrow: the sheet and the bar. */
export const Narrow = selectionStory({ select: 'ligand', width: '380px', height: '720px' }, [
  'check: at 380 px the panel is the sheet; the bar keeps the summary and its icons; nothing overflows.',
  ...gestures,
]);
