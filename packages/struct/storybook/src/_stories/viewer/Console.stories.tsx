/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The PyMOL / VMD / ChimeraX console as the viewer builds it (the command language's `_spec` §11.2), over the real plugin with the
// extension's two parts: empty with the examples, after runs (a PyMOL line, a VMD rep, a failure with its line), the
// card open on a command typed, a script given as a chip, and narrow (compact: the composer and the last entry). The
// plugin reads fixtures only (the stories' read policy).

import { State } from '@molstar/core/reactive';
import { ConsoleTabId } from '@molstar/command-language-extension/struct-plugin';
import { loadConsole } from '@molstar/command-language-extension/struct-viewer';
import { createStructViewer, DefaultStructViewerSpec, domCanvasHost, type StructViewer } from '@molstar/struct-viewer';
import { onCleanup, Show } from '@molstar/ui/dom';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { ExtensionEntries } from '../support/extension-entries.js';
import { DesignNotes, mock } from '../support/mock-frame.js';
import { createRealPlugin, type RealPlugin } from '../support/real-plugin.js';
import { RealRanStrip } from '../support/real-stage.js';
import { viewerHostStyle } from '../support/viewer-host.js';

const meta: Meta = { title: 'Viewer/Extensions/Console', parameters: { layout: 'fullscreen' } };
export default meta;

interface ConsoleOptions {
  readonly width?: string;
  readonly height?: string;
  /** Nothing loaded, nothing run: the examples. */
  readonly empty?: boolean;
  /** Lines run: a PyMOL one, a VMD rep, one that fails at its second line. */
  readonly runs?: boolean;
  /** A command typed: the card with its usage and options. */
  readonly typed?: string;
  /** A script given (a chip in the composer). */
  readonly chip?: boolean;
}

/** The console's model, once the extension has loaded (its models: `plugin.models.ext['command-language']`). */
type Console = {
  submit(text?: string): Promise<unknown>;
  setDraft(text: string): void;
  addFiles(files: readonly { name: string; bytes: Uint8Array }[]): void;
};
const consoleOf = (r: RealPlugin) =>
  (r.plugin.models as unknown as { ext: Record<string, { console: Console }> }).ext['command-language'].console;

async function act(r: RealPlugin, viewer: StructViewer, options: ConsoleOptions) {
  if (!options.empty) await r.loadFixture('1cbs_updated.cif');
  await loadConsole();
  await viewer.run('view.open', { view: ConsoleTabId });
  await r.plugin.extensions.load('command-language');
  const c = consoleOf(r);
  if (options.runs) {
    await c.submit('as cartoon\nshow sticks, resn REA\ncolor slate, chain A');
    await c.submit('vmd mol representation Licorice; mol selection {resname REA}; mol addrep top');
    await c.submit('show spheres, resn REA\ncolor blue, resn ZZZ');
  }
  if (options.chip) {
    c.addFiles([{ name: 'binding-site.pml', bytes: new TextEncoder().encode('as cartoon\nshow sticks, resn REA\n') }]);
  }
  if (options.typed) c.setDraft(options.typed);
}

function consoleStory(options: ConsoleOptions, notes: readonly string[]): StoryObj {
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
        const host = (<div data-real="console" style={viewerHostStyle(options)} />) as HTMLElement;
        queueMicrotask(async () => {
          const r = await createRealPlugin({
            spec: (base) => ({
              ...base,
              extensions: [...(base.extensions ?? []), ExtensionEntries.commandLanguage.plugin],
            }),
          });
          if (gone) return void r.dispose();
          made = r;
          const spec = DefaultStructViewerSpec();
          viewer = await createStructViewer(
            r.plugin,
            host,
            { ...spec, extensions: [...(spec.extensions ?? []), ExtensionEntries.commandLanguage.viewer] },
            { canvasHost: domCanvasHost },
          );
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

export const Empty: StoryObj = {
  ...consoleStory({ empty: true }, [
    'check: the rail’s tab "PyMOL / VMD / ChimeraX console" at the top with the views (after Export), not at the foot; the bar: PyMOL | VMD | ChimeraX, Import, Clear greyed ("Nothing to clear").',
    'check: one muted line, then Examples; the live line says the keys; Run greyed ("Type a command first").',
    'gesture: an example fills the field (nothing runs); VMD swaps the examples and the placeholder.',
  ]),
};

export const AfterRuns: StoryObj = {
  name: 'After runs',
  ...consoleStory({ runs: true }, [
    'check: three entries, each its mark, dialect, command and time; what each did under it.',
    'check: the third failed: its command wraps, its error names line 2 and says the line before was undone.',
    'gesture: Edit puts a line back in the field; Undo (⌘Z) takes a whole submission back.',
  ]),
};

export const Card: StoryObj = {
  name: 'The card on a command typed',
  ...consoleStory({ typed: 'color ' }, [
    'check: the card over the composer: "color color, [selection]" with the argument in bold, its summary, then the colors with their swatches; the field and the live line where they were.',
    'gesture: ↑ ↓ move in the card, Tab takes one, Esc closes it; ⌘I on the empty field lists every command.',
  ]),
};

export const Chip: StoryObj = {
  name: 'A script given',
  ...consoleStory({ chip: true }, [
    'check: binding-site.pml as a chip in the composer, its ✕; the live line "Enter will run binding-site.pml"; nothing ran.',
    'gesture: Enter runs it as one step; the chip goes.',
  ]),
};

export const Narrow: StoryObj = {
  ...consoleStory({ runs: true, width: '390px', height: '720px' }, [
    'check: compact: the composer and the last entry only; the dialect strip keeps both words; nothing past the sheet.',
  ]),
};
