/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Help as the viewer builds it (viewer › Help), over the real plugin: the Basics, the clicks on the canvas by mode, the
// camera's gestures, the keys by area and scope; a search, a conflict, remapping. They replaced the `Mocks/Help` design
// mock. The plugin reads fixtures only (the stories' read policy).

import { State } from '@molstar/core/reactive';
import { onCleanup, Show } from '@molstar/ui/dom';
import { createStructViewer, DefaultStructViewerSpec, domCanvasHost, type StructViewer } from '@molstar/struct-viewer';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { DesignNotes, mock } from '../support/mock-frame.js';
import { createRealPlugin, type RealPlugin } from '../support/real-plugin.js';
import { RealRanStrip } from '../support/real-stage.js';
import { hostFrame, viewerHostStyle } from './Viewer.stories.js';

const meta: Meta = { title: 'Viewer/Help', parameters: { layout: 'fullscreen' } };
export default meta;

interface HelpOptions {
  readonly width?: string;
  readonly height?: string;
  /** Typed into the search once open. */
  readonly search?: string;
  /** The person's remaps before Help opens (the keys behavior's table, as Help's Change writes it). */
  readonly remap?: Readonly<Record<string, string | readonly string[] | null>>;
  /** Change keys on once open. */
  readonly editing?: boolean;
  /** The click mode before Help opens. */
  readonly mode?: 'interact' | 'select';
}

function helpStory(options: HelpOptions, notes: readonly string[]): StoryObj {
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
          <div data-real="help" data-layout-frame={hostFrame(options)} style={viewerHostStyle(options)} />
        ) as HTMLElement;
        queueMicrotask(async () => {
          const r = await createRealPlugin({});
          if (gone) return void r.dispose();
          made = r;
          viewer = await createStructViewer(r.plugin, host, DefaultStructViewerSpec(), { canvasHost: domCanvasHost });
          if (gone) return void viewer.dispose().then(() => r.dispose());
          real.set(r);
          await r.loadFixture('1cbs_full.bcif');
          if (options.remap)
            await viewer.run('behavior.update', { id: 'core.behavior.keys', params: { table: options.remap } });
          if (options.mode) await viewer.run('selection.set-mode', { mode: options.mode });
          await r.plugin.settle();
          await viewer.run('help.show');
          await r.plugin.settle();
          if (options.search) {
            const input = host.querySelector<HTMLInputElement>('input[aria-label="Search keys and help"]');
            if (input) {
              input.value = options.search;
              input.dispatchEvent(new Event('input', { bubbles: true }));
            }
          }
          if (options.editing) {
            const commands = host.querySelector('[aria-label="Commands"]');
            [...(commands?.querySelectorAll('button') ?? [])].find((b) => b.textContent === 'Change keys')?.click();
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
  'check: Help is a fill view: the search stays in its toolbar while the keys scroll under it.',
  'check: every change of keys is one `behavior.update` of the keys behavior, as the person (the ran strip); kept like any preference, and the keymap, the menu’s caps and the keys follow at once.',
];

/** The keys: Basics, the clicks by mode, the camera, everywhere, then the commands by area and scope. */
export const Keys = helpStory({}, [
  'check: from the top: Basics (each with its keys and a button that runs it), Clicks on the canvas (a table: Input, Interact, Select), Camera (the engine’s trackball bindings), Everywhere, then Commands by area ("Camera · on the canvas", "History", …), several keys with "or" (Previous camera: B or ⌥←).',
  'gesture: press ? on the canvas: Help opens (`help.show`).',
  ...common,
]);

/** A search: "undo" keeps its Basics line and its keys; the rest goes. */
export const Search = helpStory({ search: 'undo' }, [
  'check: "undo": Basics shows only Undo, Commands only History’s Undo and Redo; the tables go. Try "⌘Z", "click", "rotate", and "xyz": "No key or command matches." with Clear the search.',
  ...common,
]);

/** A conflict: Undo remapped to Redo’s key; the warning first, naming the one that runs. */
export const Conflict = helpStory({ remap: { 'history.undo': 'shift+mod+z' }, editing: true, search: 'undo' }, [
  'check: the warning is first: "⇧⌘Z is used by Undo and Redo: Undo runs, as only the first that can run takes it." (the person’s remap runs before a command’s own).',
  'gesture: Reset on Undo: the warning goes, Undo is ⌘Z again, the status line says so.',
  ...common,
]);

/** Remapping: Change keys on; Change, Add, Clear and Reset on each row, Give a key to…, Reset all. */
export const Remap = helpStory({ editing: true, search: 'undo' }, [
  'gesture: Change on Undo, press ⌥U: Undo is ⌥U (the status line says it); Change again and press ⇧⌘Z: the conflict appears first; Reset: back to ⌘Z.',
  'gesture: Add on Redo, press ⌥R: Redo has two keys, "or" between; Escape cancels a recording, Tab leaves it.',
  ...common,
]);

/** The canvas bindings in Select mode: what a click does in each mode, from the active gesture behaviors. */
export const CanvasBindings = helpStory({ mode: 'select', search: 'click' }, [
  'check: Clicks on the canvas: Click focuses in Interact and selects in Select (and is a tool’s pick while one is on); ⇧ Click extends, ⌘ Click toggles, Click on nothing resets the camera in Interact and clears the selection in Select. Read from the behaviors’ `explain`, none remappable here.',
  ...common,
]);

/** A narrow viewer: Help as the sheet. */
export const Narrow = helpStory({ width: '380px', height: '720px' }, [
  'check: at 380 px the search, the table and the keys fit; a row wraps its keys, nothing past the panel.',
  ...common,
]);
