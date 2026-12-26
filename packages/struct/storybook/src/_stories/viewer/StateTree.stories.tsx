/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The state tree as the viewer builds it (viewer › State tree), over the real plugin: Scene's toggle, the tree on 1CBS
// opened at Scene's pick, a cell's form, an update, a failed cell with Retry, a long tree, narrow. They replaced the
// `Mocks/State tree` design mock. The plugin reads fixtures only (the stories' read policy). A failed cell stays only
// from outside a command (a command's failed apply or update is put back), so that story fails one through the engine,
// as a run that completed would; the long tree's cells are added the same way (thousands of commits would be slow).

import { State } from '@molstar/core/reactive';
import { StateObject, StateTransformer } from '@molstar/core/state';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { onCleanup, Show } from '@molstar/ui/dom';
import { createStructViewer, DefaultStructViewerSpec, domCanvasHost, type StructViewer } from '@molstar/struct-viewer';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { DesignNotes, mock } from '../support/mock-frame.js';
import { createRealPlugin, type RealPlugin } from '../support/real-plugin.js';
import { RealRanStrip } from '../support/real-stage.js';
import { viewerHostStyle } from '../support/viewer-host.js';

const meta: Meta = { title: 'Viewer/StateTree', parameters: { layout: 'fullscreen' } };
export default meta;

// Cells made outside a command: a step that fails once (Retry builds it), and a cheap one for the long tree.
interface Info {
  name: string;
  typeClass: 'Data' | 'Group';
}
const Create = StateObject.factory<Info>();
class Note extends Create<{ n: number }>({ name: 'Note', typeClass: 'Data' }) {}
let failOnce = true;
const FlakyDownload = StateTransformer.create<Note, Note, { url: string }>('struct-stories', {
  name: 'flaky-download',
  from: [],
  to: [Note],
  display: { name: 'Flaky download', description: 'Fails the first time it runs' },
  params: () => ({ url: PD.Text('https://example.org/missing.cif', { label: 'URL' }) }),
  apply({ params }) {
    if (failOnce) {
      failOnce = false;
      throw new Error(`Could not read ${params.url} (the story's first try fails)`);
    }
    return new Note({ n: 1 }, { label: 'Downloaded', description: params.url });
  },
});
const Folder = StateTransformer.create<Note, Note, { n: number }>('struct-stories', {
  name: 'folder',
  from: [],
  to: [Note],
  display: { name: 'Folder' },
  params: () => ({ n: PD.Numeric(0) }),
  apply: ({ params }) => new Note({ n: params.n }, { label: `Folder ${params.n}` }),
});

/** The engine under the plugin (a story's reach: a cell made outside a command). */
type Engine = { build(): { toRoot(): Builder; to(ref: string): Builder; commit(): Promise<void> } };
type Builder = { apply(t: unknown, p: object): Builder & { ref: string }; commit(): Promise<void> };
const engineOf = (r: RealPlugin) => (r.plugin as unknown as { host: { engine: Engine } }).host.engine;

interface StateTreeOptions {
  readonly width?: string;
  readonly height?: string;
  /** Scene's rows, the toggle off, as the viewer starts. */
  readonly off?: boolean;
  /** The panel opened at the representation (else at the structure). */
  readonly pick?: 'representation' | 'structure';
  /** The cartoon made half transparent by a `state.update`, before the panel opens. */
  readonly update?: boolean;
  /** A cell failed outside a command (Retry builds it). */
  readonly failed?: boolean;
  /** This many cells beside 1CBS, ten a folder. */
  readonly long?: number;
}

async function act(r: RealPlugin, viewer: StructViewer, options: StateTreeOptions) {
  await r.loadFixture('1cbs_full.bcif');
  const nodes = () => r.plugin.models.stateTree.nodes;
  const engine = engineOf(r);
  let node = nodes().find((n) => n.kind === (options.pick ?? 'structure'))?.ref;
  if (options.update) {
    const cartoon = nodes().find((n) => n.kind === 'representation')!.ref;
    await viewer.run('state.update', { ref: cartoon, path: 'type.params.alpha', params: 0.5 as never });
    node = cartoon;
  }
  if (options.failed) {
    failOnce = true;
    const b = engine.build();
    const made = b.toRoot().apply(FlakyDownload, { url: 'https://example.org/missing.cif' });
    await b.commit().catch(() => {});
    node = made.ref;
  }
  if (options.long) {
    const b = engine.build();
    let folder = '';
    for (let i = 0; i < options.long; i++) {
      if (i % 10 === 0) folder = b.toRoot().apply(Folder, { n: i / 10 }).ref;
      else b.to(folder).apply(Folder, { n: i });
    }
    await b.commit();
  }
  await r.plugin.settle();
  if (options.off) await viewer.run('view.open', { view: 'scene' });
  else await viewer.run('view.state-tree', node ? { node } : {});
}

function stateTreeStory(options: StateTreeOptions, notes: readonly string[]): StoryObj {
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
        const host = (<div data-real="state-tree" style={viewerHostStyle(options)} />) as HTMLElement;
        queueMicrotask(async () => {
          const r = await createRealPlugin();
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
  'check: every control is a command (the ran strip): a fold state.set-collapsed (no step), the eye state.set-visibility, Update state.update, Retry state.update { force }, an action state.run-action, Add state.apply, Remove state.remove; the menus read state.applicable, the forms state.read-params.',
];

/** Scene as it starts: the toggle off; pressed, the tree in the rows' place, the pick carried both ways. */
export const TheToggle: StoryObj = {
  name: 'The toggle in Scene',
  ...stateTreeStory({ off: true }, [
    'check: Scene’s rows; the toolbar’s last button (list-tree) not pressed.',
    'gesture: pick the cartoon, press the toggle: its cell picked, Back first in the toolbar. Pick the component and press the toggle again: Scene has the component’s row. Once more, pick the parse step, press Back: the row you came from.',
    'gesture: Tab to the toggle, Space: on; Space: off. The focus never leaves it.',
    ...common,
  ]),
};

/** The panel on 1CBS: opened at the structure, as `view.state-tree` opens it at Scene's pick. */
export const ThePage: StoryObj = {
  name: 'The panel',
  ...stateTreeStory({}, [
    'check: Scene’s panel, its toggle (list-tree, the toolbar’s last button) pressed, the tree in the rows’ place, split as they are: the filter in the toolbar (no +, no root row: the root is filled from Home), the tree above, the picked structure’s cell below, a divider between (it keeps its height).',
    'check: rows a step (12 px) a level, the kind’s icon or the chevron, the label and the object’s description muted, no transformer id; the parse step dimmed (a ghost); each row’s eye and "…".',
    'gesture: type "cartoon" in the filter: the representation and the cells above it, open; clear it: the folds as they were (each the cell’s cell:collapsed, saved with the session).',
    'gesture: fold the structure by its chevron (state.set-collapsed, no undo step); open it again.',
    'gesture: the structure’s "…": v5’s actions (Custom Structure Properties…, Load Trajectory…, …), Add (every transformer that applies, by name), Remove. Pick Custom Structure Properties…: its form in the column at v5’s defaults, Apply (state.run-action) or Cancel.',
    ...common,
  ]),
};

/** The representation picked: its whole form (a type, its themes), the generic form with the editor registry. */
export const CellForm: StoryObj = {
  name: 'A cell’s form',
  ...stateTreeStory({ pick: 'representation' }, [
    'check: the part below: the cartoon’s label and kind (representation), the eye and "…" in its header (pinned), Parameters open (its type and its params, the color and size themes as choices), Details folded (transformer, reference, tags, flags).',
    'gesture: change Alpha: "1 changed" beside Parameters and in the footer; nothing runs until Update; Reset puts the cell’s values back.',
    'gesture: Update: one state.update with the changed param (type), one undo step; the footer back to nothing changed.',
    ...common,
  ]),
};

/** An update made, then the panel opened: the step in History, the form following an undo. */
export const Update: StoryObj = {
  ...stateTreeStory({ update: true, pick: 'representation' }, [
    'check: the cartoon half transparent (a state.update at type.params.alpha before the panel opened): its form shows Alpha 0.5; the status line said "Updated ’Cartoon’" with Undo.',
    'gesture: mod+Z: the form follows the cell back to 1 (it was not edited); edit Alpha, then mod+Z again: the edit stays and the footer says the cell changed elsewhere; Reset loads the cell’s values.',
    'gesture: an Update whose values make the cell fail is refused: the cell keeps its values, the form the edit, the reason in the status line.',
    ...common,
  ]),
};

/** A cell that failed: marked, counted, its error and Retry. */
export const FailedCell: StoryObj = {
  name: 'A failed cell with Retry',
  ...stateTreeStory({ failed: true }, [
    'check: the toolbar’s "1 failed" (a press picks the next failed cell); the row’s danger mark with its reason as its tooltip; the part below: the error with Retry, Parameters with Update greyed ("It failed: Retry it, or remove it").',
    'gesture: Retry (state.update { force }, no step): the cell builds ("Downloaded"), the count goes; the row’s "…" had Retry too.',
    ...common,
  ]),
};

/** A long tree: 5,000 cells beside 1CBS, the rows virtual. */
export const LongTree: StoryObj = {
  name: 'A long tree',
  ...stateTreeStory({ long: 5000 }, [
    'check: 5,000 cells more (500 folders of ten); back to Scene and here again at once: the tree scrolls at once, only a screenful of rows in the DOM (EC-205); the filter "Folder 4999" finds one and its folder.',
    ...common,
  ]),
};

/** A narrow viewer: the panel as the sheet. */
export const Narrow: StoryObj = {
  ...stateTreeStory({ pick: 'representation', width: '380px', height: '720px' }, [
    'check: at 380 px the panel is the sheet: the tree above, the picked cell below, split; nothing past the panel; long labels fade.',
    ...common,
  ]),
};
