/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Home as the viewer builds it (viewer › Home), over the real plugin: the session line, one well per load action of the
// composition, the failures on the status line. It replaced the `Mocks/Home` design mock. The plugin reads fixtures only
// (the stories' read policy), so a download by id is refused here with its message: the shown loads are Open files and the
// fixtures below.

import { State } from '@molstar/core/reactive';
import { onCleanup, Show } from '@molstar/ui/dom';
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
import { viewerHostStyle } from '../support/viewer-host.js';

const meta: Meta = { title: 'Viewer/Home', parameters: { layout: 'fullscreen' } };
export default meta;

interface HomeOptions {
  /** A fixture loaded before Home opens. */
  readonly loaded?: 'fixture';
  /** A download by id run as the person's: refused by the read policy, so the status line shows a failure. */
  readonly failed?: string;
  readonly spec?: StructViewerSpec;
  readonly width?: string;
  readonly height?: string;
}

function homeStory(options: HomeOptions, notes: readonly string[]): StoryObj {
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
        const host = (<div data-real="home" style={viewerHostStyle(options)} />) as HTMLElement;
        queueMicrotask(async () => {
          const r = await createRealPlugin();
          if (gone) return void r.dispose();
          made = r;
          viewer = await createStructViewer(r.plugin, host, options.spec ?? DefaultStructViewerSpec(), {
            canvasHost: domCanvasHost,
          });
          if (gone) return void viewer.dispose().then(() => r.dispose());
          real.set(r);
          if (options.loaded) await r.loadFixture('1cbs_full.bcif');
          if (options.failed) await r.surface.commands.run('data.load-entry', { ids: options.failed });
          await viewer.run('view.open', { view: 'home' });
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
  "check: one well per load action of the plugin's `models.loadActions` (Load structure open, then Open files, Load density, Download file, Load trajectory, Download), each titled by its action with its description muted; every form is a ParamsForm, its other params the form's own groups (Provider, Options), its one action in the well's footer.",
  'check: MolViewSpec and SeqViewSpec are formats of the file wells (the Open files picker lists them), not wells.',
  "gap: the Mol* wordmark over the wells (the mock had it) waits for a heading on `rail-tab` parts; the formats of the drop overlay (`dropFormats`) and Open files' tooltip are not set by the viewer yet.",
];

/** Nothing loaded: the entry field has the focus, the session line says so. */
export const Empty = homeStory({}, [
  'check: the line says "Nothing loaded" and what to do first, in the place of the loaded line, so the form under it never moves; the Ids field has the focus. Typing an id and pressing Enter runs the download (here refused: the stories read fixtures only, and the status line says so with its hint and Retry).',
  'check: an empty Ids and Download: "Enter an entry id" stays at the field, nothing runs, nothing is posted.',
  ...common,
]);

/** Something loaded: the session line with Clear. */
export const Loaded = homeStory({ loaded: 'fixture' }, [
  'check: the session line "1CBS · N atoms" with Clear beside it; Clear asks nothing and the status line says "Cleared" with Undo; Clear is gone while nothing is loaded; the line keeps its place.',
  ...common,
]);

/** Drop files on Open files, or choose them. */
export const OpenFiles = homeStory({}, [
  'check: open Open files; choose files or drag them over the viewer: the whole viewer dims under "Drop to open"; dropping on the Open files well opens them, all in one step, and brings up Scene (a person\'s load, Home open). A file that is not read is named on the status line with the known formats.',
  ...common,
]);

/** A failed load goes to the status line. */
export const AFailedLoad = homeStory({ failed: '9xyz' }, [
  'check: the failure on the status line with its hint and Retry; the well keeps its form and its height.',
  ...common,
]);

/** Narrow: a sheet. */
export const Narrow = homeStory({ width: '380px', height: '720px' }, [
  'check: below the compact width the viewer is a bottom sheet; Home keeps its wells, the first open, nothing overflows at 380 px.',
  ...common,
]);
