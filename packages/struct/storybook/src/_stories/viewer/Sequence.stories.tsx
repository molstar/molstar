/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The sequence band and the frames as the viewer builds them (viewer › Sequence, Trajectory), over the real plugin: the
// band a pane of the split stage above the canvas, the Sequence node and its inspector in Scene, the ligands as chips
// (the band's kinds), a structure of many chains with the checklist's search, a trajectory's frame row, its chip and
// its bar, an NMR entry's models. They replaced the `Mocks/Sequence` design mock. The plugin reads fixtures only (the
// stories' read policy).

import { State } from '@molstar/core/reactive';
import { onCleanup, Show } from '@molstar/ui/dom';
import { createStructViewer, DefaultStructViewerSpec, domCanvasHost, type StructViewer } from '@molstar/struct-viewer';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { DesignNotes, mock } from '../support/mock-frame.js';
import { createRealPlugin, type FixtureName, type RealPlugin } from '../support/real-plugin.js';
import { RealRanStrip } from '../support/real-stage.js';
import { viewerHostStyle } from '../support/viewer-host.js';

const meta: Meta = { title: 'Viewer/Sequence', parameters: { layout: 'fullscreen' } };
export default meta;

interface SequenceOptions {
  /** Fixtures loaded first. */
  readonly loaded?: readonly FixtureName[];
  /** A structure of this many chains (one residue each) loaded first: the crowded case. */
  readonly chains?: number;
  /** The trajectory fixture (a protein's topology and its DCD frames) loaded first. */
  readonly trajectory?: boolean;
  /** Plays the frames once loaded. */
  readonly play?: boolean;
  /** The row picked in Scene at the start: the Sequence node's or the frame row's. */
  readonly picked?: 'sequence' | 'frames';
  /** Runs before the pick (a track added, a style). */
  readonly setup?: (viewer: StructViewer) => Promise<unknown>;
  /** The chain search's text, typed into the inspector. */
  readonly search?: string;
  readonly width?: string;
  readonly height?: string;
}

/** An mmCIF of one polymer entity in `n` chains, a residue each (the crowded case). */
function crowdedCif(n: number) {
  const head = ['data_CROWD', '_entry.id CROWD', 'loop_', '_entity.id', '_entity.type', '_entity.pdbx_description'];
  const atoms = ['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_comp_id', 'label_asym_id']
    .concat(['label_entity_id', 'label_seq_id', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'auth_asym_id', 'auth_seq_id'])
    .concat(['pdbx_PDB_model_num'])
    .map((c) => `_atom_site.${c}`);
  const lines = [...head, "1 polymer 'capsid protein'", 'loop_', ...atoms];
  for (let i = 0; i < n; i++) {
    const chain = `C${i}`;
    lines.push(`ATOM ${i + 1} C CA ALA ${chain} 1 1 ${(i % 50) * 4}.0 ${Math.floor(i / 50) * 4}.0 0.0 ${chain} 1 1`);
  }
  return `${lines.join('\n')}\n`;
}

const exampleFile = async (name: string) => ({
  name: name.split('/').pop()!,
  bytes: new Uint8Array(
    await (await fetch(new URL(`../../../../../../data/examples/${name}`, import.meta.url))).arrayBuffer(),
  ),
});

function sequenceStory(options: SequenceOptions, notes: readonly string[]): StoryObj {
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
        const host = (<div data-real="sequence" style={viewerHostStyle(options)} />) as HTMLElement;
        queueMicrotask(async () => {
          const r = await createRealPlugin();
          if (gone) return void r.dispose();
          made = r;
          viewer = await createStructViewer(r.plugin, host, DefaultStructViewerSpec(), { canvasHost: domCanvasHost });
          if (gone) return void viewer.dispose().then(() => r.dispose());
          real.set(r);
          for (const f of options.loaded ?? []) await r.loadFixture(f);
          if (options.chains) {
            await r.plugin.api.data.loadData({ data: crowdedCif(options.chains), format: 'mmcif' }, { origin: 'host' });
          }
          let frames: string | undefined;
          if (options.trajectory) {
            const t = await r.plugin.api.data.loadTrajectory(
              {
                model: { file: await exampleFile('trajectory/protein.pdb') },
                coordinates: { file: await exampleFile('trajectory/protein.dcd') },
              },
              { origin: 'host' },
            );
            frames = t.ok ? t.value?.structures[0] : undefined;
          }
          await r.plugin.settle();
          await viewer.run('view.open', { view: 'scene' });
          await options.setup?.(viewer);
          await r.plugin.settle();
          // picked as the person picks: a click on its row
          if (options.picked) {
            const rows = [...host.querySelectorAll<HTMLElement>('[role="treeitem"]')];
            const row =
              options.picked === 'sequence'
                ? rows.find((e) => e.textContent?.startsWith('Sequence'))
                : rows.find((e) => e.querySelector('input[type="range"]'));
            row?.click();
            await r.plugin.settle();
          }
          if (options.search) {
            await new Promise((done) => setTimeout(done, 100));
            const field = host.querySelector<HTMLInputElement>('[data-chain-search] input');
            if (field) {
              field.value = options.search;
              field.dispatchEvent(new Event('input', { bubbles: true }));
            }
          }
          if (options.play && frames) await viewer.run('trajectory.play', { structure: frames });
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
  "check: the band is a pane above the canvas (the split stage: a hairline between, its edge drags its height), only the sequences on the canvas's ink: the canvas's color under the tracks, no card, wells or frame of its own, no head, no buttons; the canvas below it keeps the whole structure. Dark canvas: the band dark too.",
  'check: the ruler on top with residue numbers, the residues (a box each, its letter once zoomed in), the secondary structure under them (helices, strands, turns); no label column (the tracks are named Ruler, Residues, Secondary structure in the inspector, never "letters"); the data starts at the band\'s edge.',
  "check: the brush: a drag along the ruler's rail (its foot) zooms to that range; the window's grips zoom, its body pans; a double-click on the rail fits the whole again.",
  "check: a pane popped out (View options › a plot, or Pop out) opens inside the canvas below the band; the band's divider never draws over it.",
  'check: the pointer over a letter lights its residue on the canvas and says it in the hover label; a residue hovered on the canvas lights its letter; a click selects it (Shift extends), a drag a range.',
  'check: Scene\'s Sequence row: "N tracks · auto" muted, its eye shows and hides the band, its "…" Add track, Style, Letter colors, Chains (with Every chain apart), Ligands and water (Ligands, Ions, Water, Sugars, a check each when on; Everything), Follow automatically, Legend.',
];

/** 1CBS: the band over the canvas, Scene beside it, the Sequence node picked. */
export const Band = sequenceStory({ loaded: ['1cbs_full.bcif'], picked: 'sequence' }, [
  'check: the band shows chain A of 1CBS in Tracks: one block, named A at its start; its strands as arrows, its two helices as blocks; the band as tall as its three tracks (nothing cut), no legend until Legend is on (then a row under the tracks, the band taller by it).',
  'check: the inspector: Sequence with "3 tracks · auto" and the eye; Style (Tracks, Text), Letters (Plain, Residue classes, Hydrophobicity), Chains (All, None) with the search and the checklist (A, "Cellular retinoic acid-binding protein…" muted), Every chain apart, Follow, Legend (off by default; on: the legend row under the tracks); the tracks Ruler, Residues and Secondary structure with an eye each, "none hidden".',
  'check: Text shows the letters as lines of text; Tracks back; neither is an undo step. Letters by Residue classes recolors the letters, one undo step.',
  ...common,
]);

/** 1CBS's retinoic acid: a chip after the chain, by default; the kinds from the inspector and the row's menu. */
export const Ligands = sequenceStory({ loaded: ['1cbs_full.bcif'], picked: 'sequence' }, [
  'check: the band shows chain A and, after it, one chip for the retinoic acid (REA), by default; no water.',
  "check: the pointer over the chip lights the retinoic acid on the canvas and names it in the hover label; a click selects it (its atoms), as a residue's letter does.",
  'check: the inspector, under Every chain apart: Ligands (on), Ions, Water, Sugars, a switch each; Water on adds a chip for the waters after the REA chip, one undo step; Ligands off takes the REA chip away.',
  'check: the row\'s "…" › Ligands and water: Ligands, Ions, Water, Sugars with a check where on, then Everything; Everything turns every kind on in one step, again turns them all off (the polymers alone).',
  "check: Every chain apart: the REA chip in chain A's section, after its block.",
  ...common,
]);

/** 1TUP with every kind (v5's Everything): its zinc ions and its water as chips after the five chains. */
export const Everything = sequenceStory(
  {
    loaded: ['1tup.bcif'],
    picked: 'sequence',
    setup: (viewer) => viewer.run('sequence.set-everything', { on: true }),
  },
  [
    "check: after 1TUP's five chains, a chip each for its zinc ions and its water chains; the inspector's four switches all on, the menu's Everything checked.",
    ...common,
  ],
);

/** 1TUP: five chains as one complex: one row, a block a chain, the ruler over them all. */
export const Tracks = sequenceStory({ loaded: ['1tup.bcif'], picked: 'sequence' }, [
  'check: the band: the two DNA strands and the three protein chains of 1TUP on one row, a block a chain named by its chain id (A to E), never a line a chain; the ruler over every block with its residue numbers, the secondary structure under the protein chains.',
  'check: hiding the ruler is one undo step and the row says "2 tracks · auto"; Every chain apart gives a section a chain, back to one row when off.',
  'check: unticking chains in the checklist shows "3 of 5" by Chains; None hides the band until a chain is ticked again (EC-124).',
  ...common,
]);

/** 36 chains as one complex: one strip, a block a chain. */
export const ManyChains = sequenceStory({ chains: 36, picked: 'sequence' }, [
  'check: the 36 chains are one row of 36 blocks under one ruler (the complex), never 36 lines; their names give way where the blocks are narrow; the brush zooms in until each block is named.',
  ...common,
]);

/** A structure of 1,000 chains: the checklist is virtual, the search finds a chain by its id. */
export const BigStructure = sequenceStory({ chains: 1000, picked: 'sequence', search: 'C42', height: '820px' }, [
  'check: the checklist is seven rows high and scrolls; it holds a window of the 1,000 chains, never 1,000 rows.',
  'check: the search "C42" keeps C42 and C420…C429; a tick sets the chains in one step ("999 of 1,000"); clearing the search shows them all again.',
  'check: past the size gate the inspector says "whole chains", muted, and a hover in the band lights whole chains (EC-125; a structure of many residues).',
  ...common,
]);

/** A trajectory playing: its frame row in Scene, the chip in the stage's bottom row. */
export const Trajectory = sequenceStory({ trajectory: true, play: true, picked: 'frames', height: '820px' }, [
  'check: the structure\'s first row under it is its frames: "1 / N", the scrubber, previous, play (Pause while it plays), next; a drag of the scrubber shows each frame (one request in flight, the latest wins).',
  'check: while it plays and Scene is open, a chip in the bottom row: "Model 3 of N" (opens Scene) and Pause; open Home: the chip goes and the full bar is in the top-left corner (the frames\' row, its options menu: Loop, Palindrome, Once).',
  'check: the frame row\'s inspector: "Frames of …" with "Model 3 of N" muted, the row, then Mode and Seconds per pass; the band keeps its sequence while the frames play.',
  ...common,
]);

/** An NMR entry: its models as frames. */
export const NmrModels = sequenceStory({ loaded: ['1grm_updated.cif'], picked: 'frames' }, [
  "check: 1GRM's models are its frames: the frame row first under the structure; the band shows the shown model's chains, a hover lights the shown model only.",
  'gap: "All models" (one structure per model under one group row, one Sequence node for the group: EC-349) is not built.',
  ...common,
]);

/** Narrow: the band over the canvas, the panel a sheet. */
export const Narrow = sequenceStory({ loaded: ['1cbs_full.bcif'], width: '380px', height: '720px' }, [
  'check: at 380 px the band keeps its place above the canvas and scrolls its letters; nothing overflows sideways.',
  ...common,
]);
