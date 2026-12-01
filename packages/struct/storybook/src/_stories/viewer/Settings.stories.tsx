/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Settings (the canvas's settings first, then the preferences) as the viewer builds them (viewer › Settings), over the real
// plugin: the grouped forms, Behaviors, an extension's section, Storage empty and full, the search. They replaced the
// `Mocks/Settings` design mock. The plugin reads fixtures only (the stories' read policy).

import { State } from '@molstar/core/reactive';
import { domView, onCleanup, Show } from '@molstar/ui/dom';
import { memoryStorage } from '@molstar/struct-plugin';
import {
  createStructViewer,
  DefaultStructViewerSpec,
  domCanvasHost,
  type StructViewer,
  type StructViewerSpec,
} from '@molstar/struct-viewer';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { DesignNotes, mock } from '../support/mock-frame.js';
import { createRealPlugin, type RealPlugin } from '../support/real-plugin.js';
import { RealRanStrip } from '../support/real-stage.js';
import { hostFrame, viewerHostStyle } from './Viewer.stories.js';

const meta: Meta = { title: 'Viewer/Settings', parameters: { layout: 'fullscreen' } };
export default meta;

interface SettingsOptions {
  readonly width?: string;
  readonly height?: string;
  /** A store that keeps between visits, with something kept. */
  readonly kept?: boolean;
  /** An extension's settings section. */
  readonly extension?: boolean;
  /** Opened as the canvas toolbar's Canvas settings does: at the canvas's part. */
  readonly canvas?: boolean;
  /** Typed into the search once open. */
  readonly search?: string;
}

/** An extension's section in Settings (its own preferences: here a note). */
const extensionSection = {
  place: 'settings-section' as const,
  id: 'ext.section.server',
  label: 'Example server',
  view: domView(() => (
    <p class="msui-muted msui-block">An extension’s own settings: its server’s address, its options.</p>
  )),
};

function settingsStory(options: SettingsOptions, notes: readonly string[]): StoryObj {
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
          <div data-real="settings" data-layout-frame={hostFrame(options)} style={viewerHostStyle(options)} />
        ) as HTMLElement;
        queueMicrotask(async () => {
          // a store that keeps (a browser's, here in memory) so Storage lists what is kept
          const storage = options.kept ? { ...memoryStorage(), keepsBetweenVisits: true } : undefined;
          const r = await createRealPlugin(storage ? { storage } : {});
          if (gone) return void r.dispose();
          made = r;
          const base = DefaultStructViewerSpec();
          const spec: StructViewerSpec = options.extension
            ? { ...base, places: [...base.places, extensionSection] }
            : base;
          viewer = await createStructViewer(r.plugin, host, spec, { canvasHost: domCanvasHost });
          if (gone) return void viewer.dispose().then(() => r.dispose());
          real.set(r);
          await r.loadFixture('1cbs_full.bcif');
          if (options.kept) {
            await r.plugin.commands.run('settings.set', { area: 'device', values: { pixelScale: 0.75 } });
            await r.plugin.commands.run('settings.set', { area: 'layout', values: { legends: false } });
          }
          await r.plugin.settle();
          await viewer.run('view.open', {
            view: 'core.tab.settings',
            ...(options.canvas ? { section: 'canvas' } : {}),
          });
          if (options.search) {
            await r.plugin.settle();
            const input = host.querySelector<HTMLInputElement>('input[aria-label="Search settings"]');
            if (input) {
              input.value = options.search;
              input.dispatchEvent(new Event('input', { bubbles: true }));
            }
          }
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
  'check: every edit is a command (the ran strip): a preference is `settings.set`, a behavior `behavior.*`; neither is an undo step.',
  'check: a section of one row has no heading over it; the device’s groups say "This device".',
];

/** Settings: the canvas (part of the scene), then the preferences: Appearance, Camera controls, Performance, Advanced, Behaviors, Storage. */
export const Settings = settingsStory({}, [
  'check: one panel, one search: "Canvas" first with its line "Part of the scene: undone step by step, saved in snapshots and sessions." (Background and Lighting and effects open; Marking, Camera, Clipping folded), then "Preferences" with "Yours: kept between visits, never in a snapshot or a session." (Appearance, Camera controls, Performance, Advanced, Behaviors, Storage folded).',
  'check: no second This device: the device rows are the preferences\' groups, marked "This device".',
  'gesture: Behaviors: the focus’s surroundings first; its switch, Options (its params, read at the first unfold), Reset once changed.',
  'check: Storage: "This viewer keeps nothing between visits."',
  ...common,
]);

/** An extension's section, after Behaviors. */
export const ExtensionSection = settingsStory({ extension: true }, [
  'check: "Example server" after Behaviors, folded, before Storage.',
  ...common,
]);

/** Storage full: what this browser keeps, Forget, Forget everything (it alone asks, inline, once). */
export const StorageFull = settingsStory({ kept: true }, [
  'gesture: Storage: the kept settings; Forget one; Forget everything asks "sure?" in place, Keep cancels; forgetting resets the shown values.',
  ...common,
]);

/** The search: rows by label and description, their sections open. */
export const Search = settingsStory({ search: 'pixel' }, [
  'check: "pixel": Performance open with Pixel scale only; the rest hidden; cleared, the sections as they were.',
  ...common,
]);

/** The one search over the canvas and the preferences. */
export const CanvasSearch = settingsStory({ search: 'outline' }, [
  'check: "outline": Lighting and effects open with its Outline row only; Occlusion, Fog and the others are single rows with no heading over them; a part with nothing found hides with its heading.',
  ...common,
]);

/** A narrow viewer: Settings as the sheet. */
export const Narrow = settingsStory({ width: '380px', height: '720px' }, [
  'check: at 380 px the search, the forms and the behaviors fit; nothing past the panel.',
  ...common,
]);
