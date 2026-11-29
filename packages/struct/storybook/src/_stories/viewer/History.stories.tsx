/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// History and the Log in one panel as the viewer builds them (viewer › History and Log), over the real plugin: the steps
// above, the Log below a divider the person moves; after work and an undo, the Log with problems and a repeat, a running
// task with its parts, empty. They replaced the `Mocks/History` design mock. The plugin reads fixtures only (the
// stories' read policy).

import { State } from '@molstar/core/reactive';
import { onCleanup, Show } from '@molstar/ui/dom';
import { LogProblems } from '@molstar/ui/log/log-model';
import { createStructViewer, DefaultStructViewerSpec, domCanvasHost, type StructViewer } from '@molstar/struct-viewer';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { DesignNotes, mock } from '../support/mock-frame.js';
import { createRealPlugin, type RealPlugin } from '../support/real-plugin.js';
import { RealRanStrip } from '../support/real-stage.js';
import { hostFrame, viewerHostStyle } from './Viewer.stories.js';

const meta: Meta = { title: 'Viewer/History', parameters: { layout: 'fullscreen' } };
export default meta;

interface HistoryOptions {
  readonly width?: string;
  readonly height?: string;
  /** Nothing done: History empty. */
  readonly empty?: boolean;
  /** Three changes after the load, then an undo. */
  readonly work?: boolean;
  /** History open, the Log at its problems: a failed load, and a warning written three times (one entry, its count). */
  readonly problems?: boolean;
  /** A task running with its parts (a download and a parse), shown at once. */
  readonly task?: boolean;
}

/** A task that runs until cancelled (or the story goes): its signal ends it. */
const untilCancelled = (signal: AbortSignal) =>
  new Promise<never>((_, reject) => signal.addEventListener('abort', () => reject(new Error('Cancelled'))));

async function act(r: RealPlugin, viewer: StructViewer, options: HistoryOptions) {
  const run = (id: string, args: object = {}) => viewer.run(id, args);
  if (!options.empty) await r.loadFixture('1cbs_full.bcif');
  if (options.work) {
    await run('representation.color-by', { target: 'all', theme: 'chain-id' });
    await run('representation.color-by', { target: 'polymer', theme: 'secondary-structure' });
    await run('representation.color-by', { target: 'all', theme: 'element-symbol' });
    await run('history.undo');
  }
  if (options.problems) {
    // a failed load: the status line's error with Retry and Show, the runner's entry in the Log
    await run('data.load-url', { url: 'fixture:missing.cif' });
    // a warning three times in one run is one entry with its count (the plugin's merge, EC-333; written here)
    const log = r.plugin.models.log;
    const w = log.write({
      text: 'No bonds for a ligand: they are guessed from distances',
      kind: 'warning',
      source: 'structure',
      code: 'struct.structure.no-bonds',
      detail: 'Add a CCD entry to read them.',
    });
    log.repeat(w.id);
    log.repeat(w.id);
    log.setFilter(LogProblems);
    await run('view.open', { view: 'core.tab.history' });
    return;
  }
  if (options.task) {
    void r.plugin
      .runTask('Loading 4HHB', (ctx) => {
        ctx.progress({ current: 1, max: 3 });
        void r.plugin
          .runTask(
            'Downloading',
            (p) => {
              p.progress({ current: 340, max: 512 });
              return untilCancelled(p.signal);
            },
            { parent: ctx.id },
          )
          .catch(() => {});
        void r.plugin.runTask('Parsing', (p) => untilCancelled(p.signal), { parent: ctx.id }).catch(() => {});
        return untilCancelled(ctx.signal);
      })
      .catch(() => {});
  }
  await run('view.open', { view: 'core.tab.history' });
}

function historyStory(options: HistoryOptions, notes: readonly string[]): StoryObj {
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
          <div data-real="history" data-layout-frame={hostFrame(options)} style={viewerHostStyle(options)} />
        ) as HTMLElement;
        queueMicrotask(async () => {
          const r = await createRealPlugin(
            options.task ? { config: { reporting: { tasks: { showAfterMs: 0 } } } } : {},
          );
          if (gone) return void r.dispose();
          made = r;
          viewer = await createStructViewer(r.plugin, host, DefaultStructViewerSpec(), { canvasHost: domCanvasHost });
          if (gone) return void viewer.dispose().then(() => r.dispose());
          real.set(r);
          await act(r, viewer, options);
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
  'check: every control is a command (the ran strip): Undo history.undo, Redo history.redo, a row’s Undo to / Redo to and Start history.go { step } (Start: 0); the divider’s release settings.set layout history.log.',
  'gesture: drag the divider between the steps and the Log (or focus it, ArrowUp / ArrowDown): the Log grows and shrinks, neither part under 64 px; closed and opened again, it is at that height.',
];

/** Three colorings after the load, then an undo: the undone step muted after the position. */
export const AfterWork: StoryObj = {
  name: 'After work and an undo',
  ...historyStory({ work: true }, [
    'check: Start at the top, the load (its runs under it), then the colorings oldest first; the position on the second coloring (the accent), the third muted after it with Redo to on hover.',
    'check: each step says what was done to what: "Color all by chain ID", "Color polymer by secondary structure", "Color all by element symbol" (never "Color by" with "all" beside it); then its origin’s icon and name (the page loaded 1CBS; You colored) and its time.',
    'gesture: Undo to the load (on its row): the colorings go, one history.go; Redo puts the next back; the status line says each.',
    'check: the Log under the steps, a hairline divider between them: the load’s and the colorings’ messages, newest last.',
    ...common,
  ]),
};

/** The Log at its problems: a failed load and a repeated warning, one entry with its count. */
export const LogProblemsStory: StoryObj = {
  name: 'Log with problems',
  ...historyStory({ problems: true }, [
    'check: History open, the Log under its steps at the problems: the failed load (its hint and code: "struct.data.load-failed", source data) and the ligand without bonds, one row with ×3.',
    'check: the error stays in the status line with Retry and Show; Show opens History, the Log at the problems.',
    'check: the Log’s toolbar: All, Errors, Warnings, Info, each with its count, then More filters (pressed while a choice in it is on).',
    'gesture: More filters: Success, Debug, then Messages (the status line’s results: "Loaded …") and a source each; Escape or a press outside closes it; the text filter finds a code ("no-bonds").',
    'check: the filter chosen is kept: reload, and the Log opens at it (the layout store’s history.filter).',
    ...common,
  ]),
};

/** A task running with its parts: the status line’s pill and History’s head, each with Cancel. */
export const RunningTask: StoryObj = {
  name: 'A running task with parts',
  ...historyStory({ task: true }, [
    'check: the status line’s pill "Loading 4HHB" with its parts after it ("Downloading 66 %", "Parsing") and its Cancel.',
    'check: History’s head lists the running tasks: Loading 4HHB, then its parts a level in, each with its progress and a Cancel named after it.',
    'gesture: Cancel at Parsing: the whole load stops (a part’s Cancel is its task’s signal); nothing is logged as an error.',
    ...common,
  ]),
};

/** Nothing done yet. */
export const Empty: StoryObj = {
  ...historyStory({ empty: true }, [
    'check: "Nothing has happened yet."; Undo and Redo greyed; the Log under it, empty or with the start’s messages.',
    ...common,
  ]),
};

/** A narrow viewer: History in the sheet. */
export const Narrow: StoryObj = {
  ...historyStory({ work: true, width: '380px', height: '720px' }, [
    'check: at 380 px the toolbar (Undo, Redo, the count), the rows and the Log’s filters fit; long labels fade; nothing past the panel.',
    ...common,
  ]),
};
