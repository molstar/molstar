/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Particle lists as the viewer builds them (viewer › Particles), over the real plugin: each list a node of Scene's tree
// under Particles with its frame row, representations and cell; the list's inspector (facts, Targets with the picked
// target's source field, the source, tiles and playback forms); a playing list's frames over the canvas. It replaced
// the `Mocks/Particles` design mock. The plugin reads fixtures only: the lists and the target are made in code.

import { State } from '@molstar/core/reactive';
import { onCleanup, Show } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import { entitiesCif } from '@molstar/struct-plugin/testing-cifs';
import { framesSimularium, picksStar } from '@molstar/struct-plugin/testing-picks';
import { createStructViewer, DefaultStructViewerSpec, domCanvasHost, type StructViewer } from '@molstar/struct-viewer';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { DesignNotes, mock } from '../support/mock-frame.js';
import { createRealPlugin, type RealPlugin, servedAssets } from '../support/real-plugin.js';
import { RealRanStrip } from '../support/real-stage.js';
import { hostFrame, viewerHostStyle } from './Viewer.stories.js';

const meta: Meta = { title: 'Viewer/Particles', parameters: { layout: 'fullscreen' } };
export default meta;

interface ParticlesOptions {
  /** What is loaded, then picked. */
  readonly scene: 'targets' | 'failed' | 'frames' | 'tiled';
  readonly width?: string;
  readonly height?: string;
}

type Run = (id: string, args: object) => Promise<{ ok: boolean; value?: unknown }>;
const enc = new TextEncoder();

/** Loads the story's lists; returns the ref of the row to pick. */
async function build(plugin: StructPlugin, scene: ParticlesOptions['scene']): Promise<string | undefined> {
  const run: Run = (id, args) =>
    (plugin.commands as unknown as { run(id: string, a: object, o: object): Promise<never> }).run(id, args, {
      origin: 'host',
    });
  const load = async (name: string, text: string) => {
    const r = await plugin.api.data.loadFiles({ files: [{ name, bytes: enc.encode(text) }] }, { origin: 'host' });
    return r.ok ? r.value!.made.find((m) => m.kind === 'particles')?.ref : undefined;
  };
  if (scene === 'frames') return load('actin.simularium', framesSimularium(60, 40));
  const list = await load('ribosome-picks.star', picksStar(300));
  if (!list) return undefined;
  if (scene === 'targets') {
    const bytes = enc.encode(entitiesCif());
    await run('particles.set-targets', {
      ref: list,
      targets: [{ target: 0, source: { file: { name: 'p450.cif', bytes } } }],
    });
  } else if (scene === 'failed') {
    // a source the plugin cannot read (no such fixture): the target failed, its particles spheres (EC-373)
    await run('particles.set-targets', { ref: list, targets: [{ target: 0, source: { url: 'fixture:9zzz.cif' } }] });
  } else {
    // tiles over the list (the engine's set and view, through the state tree's commands): a list read by tiles
    const set = await run('state.apply', { parent: list, transformer: 'ms-plugin.particle-tile-set-from-list' });
    const ref = (set.value as { ref?: string } | undefined)?.ref;
    if (!ref) return list;
    const view = await run('state.apply', { parent: ref, transformer: 'ms-plugin.particle-tiles-view' });
    const tiled = (view.value as { ref?: string } | undefined)?.ref;
    if (tiled) await run('particles.add-representation', { list: tiled, type: 'spacefill' });
    return tiled ?? list;
  }
  return list;
}

function particlesStory(options: ParticlesOptions, notes: readonly string[]): StoryObj {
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
          <div data-real="particles" data-layout-frame={hostFrame(options)} style={viewerHostStyle(options)} />
        ) as HTMLElement;
        queueMicrotask(async () => {
          const r = await createRealPlugin({ assets: servedAssets });
          if (gone) return void r.dispose();
          made = r;
          viewer = await createStructViewer(r.plugin, host, DefaultStructViewerSpec(), { canvasHost: domCanvasHost });
          if (gone) return void viewer.dispose().then(() => r.dispose());
          real.set(r);
          // Scene open first: its panel laid out before the loads (the layout check measures once the runs settle)
          await viewer.run('view.open', { view: 'scene' });
          const key = await build(r.plugin, options.scene);
          await r.plugin.settle();
          await new Promise((done) => setTimeout(done, 50));
          // the list's row picked as the person picks: a click
          if (key) host.querySelector(`[data-scene-key="${key}"]`)?.closest<HTMLElement>('[role="treeitem"]')?.click();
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
  'check: a particle list is a node of Scene\'s tree under Particles (after Volumes), open: its icon (dots), its name, its facts on the label\'s line ("300 particles · 1 target"), the eye and "…" (Add representation › Spacefill, Orientation, Fibers greyed "No fibers in this list", Target greyed until a target is set; Focus; Move…; Remove); under it each representation named by its type with its color theme as its facts and a uniform color as a mark.',
  "check: the list's inspector: its name, \"Particles\" and the eye in the pinned header; its facts as plain rows (Particles, Format, Orientations, Entities, Compartments, Fibers, each attribute's range, Cell); Targets (each target's name, its source muted, a spinner while it loads, the warning with why when it failed); the picked target's field (a PDB id or a URL, Set, Open file…); then Source (the format's read params), Tiles or Playback where the list has them. Each edit one undo step.",
  'check: a representation\'s inspector: titled by its list, "Particle representation" muted; the type strip (the types the list can have, the others greyed with why), the swatches (the particle themes), Opacity and Size, the full form.',
];

/** 300 picks with their target read from a file (made in code): a Target representation added, the spheres the rest. */
export const ListWithTargets = particlesStory({ scene: 'targets' }, [
  'check: ribosome-picks.star with Spacefill and Target under it; the inspector\'s Targets: "0" from p450.cif, its "Back to the file\'s"; the field empty (a file), Set a PDB id there to read it from the PDB instead.',
  ...common,
]);

/** A target whose source is not read (EC-373). */
export const FailedTarget = particlesStory({ scene: 'failed' }, [
  "check: the list's row carries the warning mark (why in its tooltip); its Targets line says failed with the mark, why in its tooltip; the field keeps fixture:9zzz.cif; the status line said it once; the particles stay spheres.",
  ...common,
]);

/** A Simularium trajectory (60 spheres over 40 frames, made in code): the frame row, the playback form. */
export const Frames = particlesStory({ scene: 'frames' }, [
  'check: actin.simularium with its frame row first under it (play, the scrubber "1 / 40", previous, next: Frame); its inspector: three targets (the agent types, from the file), the frames\' row, Playback (Mode, Seconds per pass); play: the chip over the canvas ("Frame 3 of 40", Pause) while Scene shows the row, the full bar in the corner otherwise (its mode a menu).',
  ...common,
]);

/** A list read by tiles: its row says what is drawn, its targets are its pack's. */
export const TiledList = particlesStory({ scene: 'tiled' }, [
  'check: the tiles view\'s list says "… drawn" on its row; its inspector\'s Targets says "Set by the pack" (EC-374); Tiles: Follow the camera, Particles per step, Draw at most, Occlusion (`particles.set-tiles`).',
  ...common,
]);

/** Narrow: the list with its target at a phone's width. */
export const Narrow = particlesStory({ scene: 'targets', width: '380px', height: '760px' }, [
  "check: below the compact width the viewer is a bottom sheet; the tree and the inspector stack; the target's field takes the row and its buttons wrap under it; nothing past its container.",
  ...common,
]);
