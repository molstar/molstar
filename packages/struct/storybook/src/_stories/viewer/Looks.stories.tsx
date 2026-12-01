/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The looks as the viewer builds them (viewer › Looks), over the real plugin: the command menu's Preset and Styles
// groups (rows with painted thumbnails, a pure preset's hover preview, the mode), Color by's painted tiles, the
// palette, the legends over the canvas, the canvas settings card. They replaced the `Mocks/Presets` design mock. The
// plugin reads fixtures only (the stories' read policy).

import { State } from '@molstar/core/reactive';
import { onCleanup, Show } from '@molstar/ui/dom';
import { createStructViewer, DefaultStructViewerSpec, domCanvasHost, type StructViewer } from '@molstar/struct-viewer';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { DesignNotes, mock } from '../support/mock-frame.js';
import { createRealPlugin, type FixtureName, type RealPlugin } from '../support/real-plugin.js';
import { RealRanStrip } from '../support/real-stage.js';
import { hostFrame, viewerHostStyle } from './Viewer.stories.js';

const meta: Meta = { title: 'Viewer/Looks', parameters: { layout: 'fullscreen' } };
export default meta;

interface LooksOptions {
  readonly loaded?: readonly FixtureName[];
  readonly width?: string;
  readonly height?: string;
  /** What the story does once loaded: opens the menu, a sentence, the card. */
  readonly then?: (viewer: StructViewer, real: RealPlugin) => Promise<void> | void;
}

function looksStory(options: LooksOptions, notes: readonly string[]): StoryObj {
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
          <div data-real="looks" data-layout-frame={hostFrame(options)} style={viewerHostStyle(options)} />
        ) as HTMLElement;
        queueMicrotask(async () => {
          const r = await createRealPlugin();
          if (gone) return void r.dispose();
          made = r;
          viewer = await createStructViewer(r.plugin, host, DefaultStructViewerSpec(), { canvasHost: domCanvasHost });
          if (gone) return void viewer.dispose().then(() => r.dispose());
          real.set(r);
          for (const f of options.loaded ?? ['1cbs_full.bcif']) await r.loadFixture(f);
          await r.plugin.settle();
          await viewer.run('view.open', { view: 'scene' });
          await options.then?.(viewer, r);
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
  'check: every action is a command (the ran strip under the viewer); a commit is one undo step (mod+Z).',
  'check: light and dark: the thumbnails, tiles and legends keep their data colors on the raised surface.',
];

/** Scene's Preset: the menu at the Preset group. */
export const Preset = looksStory({ then: (v) => void v.menu.open({ group: 'preset' }) }, [
  "check: the menu, centred over the stage, at Preset: the presets under their groups' captions (Basic, Surfaces, Illustrative, Large systems), each row with its painted thumbnail and description; the Mode toggle (Keep mine, Replace all, Add) in the head.",
  'check: rest the pointer (or the arrows) on Polymer cartoon: after the browse delay the row counts "N components" and the canvas shows the preset as an overlay, the replaced components hidden, the corner chip "Preview: Polymer cartoon"; move away and it goes; nothing in the ran strip until Enter or a click (one step, "Preset: …").',
  'check: a wrapped preset (Molecular Surface, Illustrative) says "Applies on click, no preview" and previews nothing.',
  'check: type "save": Save look as preset opens its sentence (a name); the saved look is listed under Saved afterwards, with its thumbnail.',
  ...common,
]);

/** Scene's Styles: the menu at the Styles group. */
export const Styles = looksStory({ then: (v) => void v.menu.open({ group: 'styles' }) }, [
  'check: Styles: Color by, Color, Set palette, Add style layer, Wiggle, then the quick styles (Style: Default, Illustrative, Stylized) with their thumbnails; a quick style is one step (outline, occlusion and the light together).',
  "check: Wiggle's sentence: Dynamics (v5's: the look's wiggle), Uncertainty (the B-factors as 8 wiggle layers), Clear.",
  ...common,
]);

/** Styles' Add style layer with layers applied: its sentence and the layers already there, as ui's layer list. */
export const StyleLayers = looksStory(
  {
    then: async (v) => {
      await v.run('representation.add-layer', { target: 'polymer', kind: 'transparency', value: 0.5 });
      await v.run('representation.add-layer', { target: 'ligand', kind: 'transparency', value: 0.3 });
      void v.menu.open({ command: 'representation.add-layer' });
    },
  },
  [
    "check: under Add style layer's sentence, the layers applied (transparency on the polymer, on the ligand), each a row of ui's layer list: its grip (drag, or the grip's arrows), the value edited in place, Remove; Clear all under them.",
    'check: a move says where the layer went ("2 of 2") to a screen reader; each edit, move or removal is one step in the ran strip.',
    ...common,
  ],
);

/** Color by: the theme picker as painted tiles. */
export const ColorBy = looksStory(
  { then: (v) => void v.menu.open({ command: 'representation.color-by', values: { target: 'polymer' } }) },
  [
    'check: Color by\'s own form: every theme of the engine (v5\'s list) in rows by category, each tile painted from the colors it gives 1CBS (filling in as they come; a quiet placeholder until then, or "needs …" for a theme that needs data); "Applies to some (n)" last when any.',
    "check: picking a tile sets the sentence's theme and shows its legend under the tiles; the theme's own params are in the Options fold; Run colors the polymer in one step.",
    ...common,
  ],
);

/** The palette. */
export const Palette = looksStory({ then: (v) => void v.menu.open({ command: 'representation.set-palette' }) }, [
  'check: Default, Standard, Colorblind safe painted from their colors, then Custom: a field of colors (hex, rgb(), CSS names); Run re-colors every categorical theme in one step.',
  ...common,
]);

/** The legends of the themes in use. */
export const Legends = looksStory({}, [
  'check: the stage\'s top-right corner: a legend per theme in use (Chain Id, Element Symbol: 1CBS\'s load), on the raised surface, a table at most 12 rows then "… n more"; a gradient theme a ramp; uniform none. Color the polymer by Hydrophobicity: its legend follows.',
  'check: nothing in the corner takes the pointer: the canvas rotates under it.',
  ...common,
]);

/** The legends in their themes' words: secondary structure and entities, never a raw key. */
export const LegendWords = {
  name: 'Legends in words',
  ...looksStory(
    {
      then: async (v) => {
        await v.run('representation.color-by', { target: 'polymer', theme: 'secondary-structure' });
        await v.run('representation.color-by', { target: 'ligand', theme: 'entity-id' });
      },
    },
    [
      'check: the corner’s Secondary Structure legend in words: "Alpha helix", "3-10 helix", "Beta strand", "DNA" (never alphaHelix, threeTenHelix); the Entity Id legend "Entity 2" (never "2|0").',
      ...common,
    ],
  ),
};

/** The canvas toolbar's Canvas settings: Settings at the canvas's part. */
export const CanvasSettings = looksStory(
  { then: (v) => void v.run('view.open', { view: 'core.tab.settings', section: 'canvas' }) },
  [
    "check: Settings docked in the panel at its first part, Canvas (part of the scene): Background and Lighting and effects open (Lighting, Occlusion, Shadow, Outline, Fog, Illumination, Depth of field, Bloom), Marking, Camera, Clipping folded; then Preferences (the device's Performance, Advanced, Camera controls: neither undone nor saved).",
    "check: every v5 canvas setting is here (background color, transparent, style; occlusion, shadow, outline, depth of field, fog; clipping; illumination and its pace, multi-sample, Hi-Z, sharpening with its params, bloom, resolution mode, pixel scale, transparency, backend; the camera helper; spin); a slider's drag is one step.",
    ...common,
  ],
);

/** Narrow: the menu at Preset in a sheet. */
export const Narrow = looksStory(
  { width: '380px', height: '720px', then: (v) => void v.menu.open({ group: 'preset' }) },
  ["check: the menu takes the stage's width; thumbnails and descriptions fit at 380 px.", ...common],
);
