/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Design mock: Volume (views.md, Scene and Volume controls; features.md F-VOL-1 to 6; edge-cases.md EC-37, EC-116,
// EC-119, EC-134). Each volume a node of the Scene tree, each representation a node under it with its one level. A map
// on its own is the real plugin's (loaded from the fixture, its statistics and levels the plugin's); the density is a
// drawing and streaming a timer (it needs the network). A reference, not the source of truth. Deleted when the built
// view lands.

import { derive, State } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { onCleanup, Show } from '@molstar/ui/dom';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { DesignNotes, MockFrame, mock, ReferenceBanner } from '../../support/mock-frame.js';
import { createRealPlugin, type RealPlugin } from '../../support/real-plugin.js';
import { RealRanStrip } from '../../support/real-stage.js';
import { VolumePanel } from './volume-panel.js';
import { VolumeStage } from './volume-stage.js';
import { VolumeMock, type VolumeMockOptions } from './volume-model.js';

const meta: Meta = { title: 'Viewer/Design/Mocks/Volume', parameters: { layout: 'fullscreen' } };
export default meta;

const rowStyle =
  'display: flex; align-items: center; gap: var(--msui-space-2); flex-wrap: wrap; padding: var(--msui-space-2) var(--msui-space-3); font-size: var(--msui-text-xs);';

/** What the mock stands in for beside the panel: the canvas, and the switches that make the edge cases happen. */
function Stage(props: { mock: VolumeMock }) {
  const { mock: m } = props;
  return (
    <div style="flex: 1; min-width: 0; display: grid; grid-template-rows: 1fr auto;">
      <VolumeStage mock={m} />
      <div style={rowStyle} data-mock="controls">
        <strong>Mock controls</strong>
        {m.streamed ? (
          <>
            <Button
              size="xs"
              pressed={derive(m.server, (s) => s === 'no-entry')}
              onClick={() => m.server.set(m.server.value === 'ok' ? 'no-entry' : 'ok')}
            >
              Server has no entry
            </Button>
            <Button size="xs" onClick={() => m.request()}>
              Stream again
            </Button>
          </>
        ) : null}
        <span>undo steps: {m.steps}</span>
      </div>
    </div>
  );
}

/**
 * A map on its own (the stories below but the streamed two): the real plugin loads `volume-blob.ccp4` and the mock
 * shows its statistics, histogram and levels; the commands strip is the plugin's.
 */
function realStory(options: VolumeMockOptions, notes: readonly string[], narrow = false) {
  return mock(() => {
    const made = new State<{ real: RealPlugin; m: VolumeMock } | undefined>(undefined);
    let gone = false;
    let real: RealPlugin | undefined;
    onCleanup(() => {
      gone = true;
      made.value?.m.dispose();
      void real?.dispose();
    });
    void (async () => {
      const r = await createRealPlugin();
      if (gone) return void r.dispose();
      real = r;
      const m = new VolumeMock({ ...options, real: r });
      await m.ready;
      if (!gone) made.set({ real: r, m });
    })();
    return (
      <div style="display: grid; align-content: start;">
        <ReferenceBanner />
        <div
          style={`width: ${narrow ? '200px' : '100%'}; height: 860px; display: flex; overflow: hidden; border-bottom: 1px solid var(--msui-line);`}
        >
          <Show when={made} fallback={() => <span style="padding: var(--msui-space-3);">Loading the map…</span>}>
            {({ m }) => (
              <>
                {narrow ? null : <Stage mock={m} />}
                <VolumePanel mock={m} width={narrow ? 200 : 360} inspectorHeight={narrow ? 520 : 460} />
              </>
            )}
          </Show>
        </div>
        <Show when={made}>{({ real: r }) => <RealRanStrip real={r} />}</Show>
        <DesignNotes notes={notes} />
      </div>
    );
  });
}

function story(options: VolumeMockOptions, notes: readonly string[], narrow = false) {
  if (!options.streamed) return realStory(options, [...realNotes, ...notes], narrow);
  return mock(() => {
    const m = new VolumeMock(options);
    onCleanup(() => m.dispose());
    return (
      <MockFrame plugin={m.plugin} height="860px" width={narrow ? '200px' : '100%'} notes={notes}>
        {narrow ? null : <Stage mock={m} />}
        <VolumePanel mock={m} width={narrow ? 200 : 360} inspectorHeight={narrow ? 520 : 460} />
      </MockFrame>
    );
  });
}

const realNotes = [
  "check: the map is real: `data.load-volume` reads `volume-blob.ccp4` (a 9 × 9 × 9 Gaussian blob, the tests' own map); its statistics and histogram are `plugin.models.volumes`; a level, a type change, an eye and a removal are `volume.set-isovalue`, `volume.set-representation`, `volume.set-visibility` and `volume.remove` of the plugin, in the plugin's commands strip (the level in map units: the mock's σ | abs switch is its own).",
  "gap: colors, sizes, the type's other params and the transfer curve are the mock's own (the plugin's forms are not drawn here), the canvas is the mock's drawing, and the picked row and the Scene toolbar are the mock's stand-ins; the plugin has no view state for them.",
];

const common = [
  'check: the Scene view as in the Scene mock (toolbar: Preset, Styles, Search, Component options; the tree; the inspector of the picked row at a fixed height under it). Each volume is a node of the tree with its facts (grid, voxel size); each representation a node under it: its type as the label, its level as the facts (in the shared unit; a direct volume: its color theme), its uniform color as a dot, the eye, "…". Two surfaces are two rows, each with its one level (F-VOL-1).',
  "check: the eyes show on the row's hover or keyboard focus, and always while the node is hidden (`Button` `rowState`, styles §8.5); the color dot and the spinner are marks and always show.",
  'check: a volume\'s "…" has Add representation › (Isosurface, Direct volume, Slice, Dot: the engine\'s types for a map without segments) and Remove; a representation\'s "…" has Remove (at once, with a toast; Undo takes it back). Removing the picked node closes its inspector (EC-37).',
  "check: picking a representation shows its inspector: title the type, kind \"Volume representation\" muted, the eye; then its level (`IsoLevelControl`: the histogram with this one marker, the σ | abs switch, the axis ends) and its row: the color tile, the name, the value in the other unit muted, the value field in the switch's unit; then the full form: Type, Color theme, Size theme, each a select of every choice with its params button (the engine's params: graphics repr/volume and theme/color, theme/size). A direct volume puts the transfer function in the level's place.",
  "check: the quick color change: the tile opens `ColorPicker` in a popover; a pick sets the Uniform theme's color (`volume.set-representation` with `colorTheme`), so the dot, the marker, the canvas and the form's Uniform color follow. Under another theme the tile shows the theme's colors and a pick makes it Uniform.",
  "check: one value, four places: the marker (a drag runs `volume.set-isovalue` once, at its release, EC-134; the arrows step 0.1 σ), the value field (Enter or leaving it), the Type params' Iso value (the engine's conditioned param: relative | absolute; switching it switches the shared unit), the row's facts. The σ | abs switch is one for every plot, field and row.",
  "gap: the full form leaves out the base params a person rarely sets (clip, clip ghost, LOD, culling, cell size, instance granularity, render merged) and the GPU marching cubes' internals beyond `tryUseGpu`/`gpuDataType`; the storybook mirrors the engine's params by hand (it does not depend on @molstar/graphics). Segment (needs a segmented map) and the theme Volume Segment are not offered.",
  "gap: `@molstar/ui` has no color tile that opens a picker on its own (the form's color row is a whole row) and no number field with its unit outside `ParamsForm` (`NumberInput` is unstyled): the tile is a ghost `Button` with a data-colored mark as its icon, the field a `TextInput` (sm) with the unit after it.",
  'gap: models.volumes is not in the fake plugin (the volume manager is a model over engine cells, plugin-context.md): the mock keeps the maps, statistics, histograms and representations in the story. A host UI needs them as a read-only model, with the statistics and histogram (not named in any draft) that `IsoLevelControl` takes.',
  'gap: `volume.*` has no drafted argument shapes: the mock registers `volume.set-isovalue {representation, value, gesture?}`, `volume.set-representation {volume?, representation?, type?, params?}`, `volume.set-visibility {node, visible}`, `volume.remove {node}` and `volume.set-streaming {structure, params?, retry?}`.',
  "question: Add representation has no command in commands.md (`volume` lists set-isovalue, set-representation, set-visibility, remove, set-streaming, color-from, transform, list); the mock runs `volume.set-representation` without a `representation` (it adds one of `type`, 2 σ for the first, 1 σ above the highest after, the engine's default being 2 σ). A command of its own, and in the command menu (the mock's command menu has only Preset and Styles)?",
  "question: views.md puts Show as (Isosurface | Direct volume | Slice as a strip) and the Color swatches in the volume's quick section; with the type on each representation, the mock draws the reference's representation inspector instead (the level, then the form: Type is the form's select). Should a volume representation get the inspector's quick section (B3: a Type strip, Color swatches, Opacity) as a structure representation does, above the level?",
  "question: the level's row names the level by the representation's type (\"Isosurface\"), which is also the inspector's title (B3: each value once). Does a representation get a name of its own (renamable, as a component), shown on its row and in the tree?",
  "question: changing the type rebuilds the inspector under its new title, so the Type select loses the focus (EC-38 keeps it on the strip). Should the title stay the node's (its volume's name, say) so a type change only re-makes the level and the form?",
];

export const OneMap: StoryObj = {
  name: 'One map',
  render: () =>
    story({}, [
      ...common,
      'check: a map loaded on its own is a root row ("volume-blob.ccp4", 9 × 9 × 9 · 2 Å: the fixture\'s grid) with its one isosurface at 2.00 σ under it (the engine\'s default level), picked; Measurements (none) below, as the Scene tree ends.',
      'check: the volume\'s own inspector (pick the map row): its title, kind "Volume", the eye; one muted facts line (grid, voxel size, σ). Nothing else is drafted for a map loaded on its own.',
      "check: switch σ | abs in the plot's header: the field, the muted value, the tree's facts and the form's Iso value follow; a typed value is clamped to the map's range.",
    ]),
};

export const TwoSurfaces: StoryObj = {
  name: 'Two surfaces',
  render: () =>
    story(
      {
        reprs: [
          { sigma: 1.5, color: 0x3362b2, alpha: 0.5 },
          { sigma: 3, color: 0xff7f0e },
        ],
        picked: 'repr:1',
      },
      [
        ...common,
        'check: two isosurfaces of one map are two rows under it (1.50 σ, 3.00 σ), each with its color dot, eye and "…"; the picked one\'s inspector shows its one marker and its row only; the other keeps its own (the canvas draws both: the lower level the larger, half opaque).',
        "question: with one marker per inspector, two levels of one map are never seen on one histogram (the earlier mock and views.md's sketch show every level on one plot). Should the level plot show the volume's other levels as quiet markers, read-only?",
      ],
    ),
};

export const DirectVolume: StoryObj = {
  name: 'Direct volume',
  render: () =>
    story({ reprs: [{ type: 'direct-volume' }, { type: 'slice', sigma: 1 }] }, [
      ...common,
      "check: a direct volume's inspector puts `@molstar/ui`'s `TransferFunction` in the level's place: an opacity curve over the histogram (log axis), points to drag, add and remove, a color strip with a handle per point, the Presets menu (curves from the map's statistics) and the palettes (`ColorLists`). Every edit is one step, at its release (`volume.set-representation` with the points as [value, alpha] pairs). Its form has no Iso value; the curve is the engine's `controlPoints`, not repeated in the form.",
      'check: a slice beside it is a second row (Slice, 1.00 σ): its inspector has the level and the form (dimension, mode and its frame or plane, interpolation; Iso value). The fake canvas draws a window of the map.',
      "check: pick Slice: above its level, the slice's quick section: Axis (X | Y | Z, a strip of words under its caption) and Position (a slider and a field, 'of N' grid planes along that axis); a change runs volume.set-representation with params.dimension {name, params}; the canvas moves the slice band (X a vertical band, Y a horizontal one, Z the window). Only in grid mode: frame and plane slices are placed by the form.",
      "question: the direct volume's color is the theme (Volume Value by default, the engine's) and the per-point colors of the transfer function's strip (`@molstar/ui`'s); the engine's `controlPoints` carry [value, alpha] only. Which one colors it, and is the curve saved in the session (session.md: a transfer function's points stay inline)?",
    ]),
};

export const Streaming: StoryObj = {
  render: () =>
    story({ streamed: true }, [
      ...common,
      'check: a structure\'s streamed density is a row under its Other (views.md, Scene: "Other (unit cell, density streaming, ...)"): Density, its facts ("Waiting for density", then the View and radius), a spinner while waiting, the eye, "…" (Stream again). Picked, it shows the streaming form (View, Radius in Å, Detail, a switch per channel); before the density arrives (1.4 s) the tree has a Loading row under it and the inspector the "Waiting for density" place (EC-116).',
      'check: on arrival a toast on the stage says what came; the channels are two volume rows under Density (2Fo-Fc, Fo-Fc), each with its representations: 2Fo-Fc one isosurface at 1.50 σ, Fo-Fc two (+3.00 σ green, −3.00 σ red: the negative level encloses below the mean, the red rings on the canvas). A channel switched off in the form drops its row; View Off hides the density on the canvas and keeps the rows.',
      'check: a channel\'s own inspector has its facts (ending "streamed around 1CBS") and an Edit streaming in Density button that picks the Density row (the form is there, once); its "…" Remove is disabled with why.',
      'gap: the structure\'s rows (1CBS, Components, Other) are static here (the Scene mock draws them); the EM channel and the 2Fo-Fc and Fo-Fc defaults (levels, colors) are not drafted (F-VOL-5 "with their style"): the mock\'s are 1.5 σ and ±3 σ.',
      'gap: no default or range for radius (5 Å here, 1 to 30), detail (3, 1 to 6) or the channels is drafted.',
      'question: the streaming form is on the Density row, not on each channel (both channels share one request); is that where F-VOL-5\'s per-structure settings live, and is its "on or off" the View Off or the structure menu\'s Stream density?',
      'question: a change of radius, detail or channels re-requests density (a Waiting state again); the mock applies it at once. Does an unchanged view keep the old density under the new request?',
    ]),
};

export const FailedStream: StoryObj = {
  name: 'Failed stream',
  render: () =>
    story({ streamed: true, server: 'no-entry' }, [
      ...common,
      'check: the server has no density for the entry (EC-119): the Density row says so in its facts ("No density on the server") and has no children (the failure is the row\'s lasting state, a mark in place); the error is posted once to the stage\'s status line: "The server has no density for 1CBS." with its hint muted after it and Retry, Show; it stays until its ✕ (B9: a command\'s failure goes to the status line, never inline in a form). Show picks the Density row; "Server has no entry" off, then Retry (or the row\'s "…" Stream again), brings the density and the message goes.',
      'check: Retry while the server still has no entry: the message goes and comes back after the wait (one message at a time); the streaming form above does not move.',
      'gap: Retry has no command shape: the mock re-runs `volume.set-streaming {structure, retry: true}`.',
    ]),
};

export const Narrow: StoryObj = {
  render: () =>
    story(
      { reprs: [{ sigma: 1.5 }, { sigma: 3, color: 0xff7f0e }] },
      [
        ...common,
        "check: at 200 px (the narrowest docked width is 180: foundations §8.4): the tree's facts fade, the plot and its switch keep their rules, the level's row keeps the tile, the field and its unit (the name and the muted value fade), the form puts labels over values; nothing overflows.",
        'gap: the stage is not shown; the panel alone at the docked width.',
      ],
      true,
    ),
};
