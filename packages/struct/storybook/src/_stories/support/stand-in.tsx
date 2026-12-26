/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stories' stand-in extension (never a real one): its plugin part (`stand.ping`, `stand.fetch`, a label line, the
// `!` palette prefix) and its viewer part, one entry in every place (viewer › Places): a conditional rail tab, a card,
// two stage panes, the toolbar's pill and More, three overlays in one corner, the menus' rows, a section in each view,
// a node row's part, an editor, and a Scene other row whose Open fetches (a second), then opens its plot (a stage pane).
// The Places and Scene stories share it.

import { derive, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { domView } from '@molstar/ui/dom';
import type { StructCommand, StructExtension, StructPlugin } from '@molstar/struct-plugin';
import type { PlaceContribution, SceneOtherRowContext, SceneOtherRowPart } from '@molstar/struct-viewer';

/** How long the other row's Open fetches before it opens the plot (ms): its busy state is seen. */
export const FetchMs = 1200;

/** The stand-in's state the stories drive: its row's marks and eye. */
export interface StandInState {
  /** The plugin it is composed in (its `stand.fetch` opens the plot there). */
  plugin?: StructPlugin;
  readonly marks: State<number>;
  readonly shown: State<boolean>;
}

export const standInState = (): StandInState => ({ marks: new State(2), shown: new State(true) });

/** The stand-in's plugin part: `stand.ping` (it says what pinged it), `stand.fetch`, `stand.toggle`, a label line. */
export function standInExtension(state: StandInState): StructExtension {
  const command = (c: object) => c as unknown as StructCommand;
  return {
    id: 'stand',
    title: 'Stand-in',
    commands: () => [
      command({
        id: 'stand.ping',
        title: 'Ping the stand-in',
        category: 'Stand-in',
        effect: 'view',
        safe: true,
        params: () => ({ on: PD.Text('') }),
        async run(args: { on?: string }) {
          return { message: `Stand-in pinged from ${args.on || 'the toolbar'}` };
        },
      }),
      command({
        id: 'stand.fetch',
        title: 'Open the stand-in plot',
        category: 'Stand-in',
        effect: 'view',
        safe: true,
        async run() {
          // an async open: fetch, then open its view (a stage pane)
          await new Promise((done) => setTimeout(done, FetchMs));
          await state.plugin?.commands.run('view.open', { view: 'stand.pane.plot' }, { origin: 'person' } as never);
          return { message: 'Stand-in plot fetched' };
        },
      }),
      command({
        id: 'stand.toggle',
        title: 'Show or hide the stand-in marks',
        category: 'Stand-in',
        effect: 'view',
        safe: true,
        params: () => ({ visible: PD.Boolean(true) }),
        async run(args: { visible: boolean }) {
          state.shown.set(args.visible);
          return {};
        },
      }),
    ],
    sequenceTracks: [{ id: 'stand.track', label: 'Stand-in track', layer: () => ({ type: 'ruler' }) }],
    labels: [{ id: 'ext:stand.line', priority: 1, line: () => ({ format: 'text', text: 'Stand-in line' }) }],
    menu: {
      prefixes: () => [
        {
          char: '!',
          title: 'Stand-in',
          placeholder: 'anything',
          items: (text) => [{ id: `stand:${text}`, label: `Stand-in: ${text || '…'}`, run: () => undefined }],
        },
      ],
    },
  };
}

/** A stand-in view: its place's name. */
const drawn = (text: string) =>
  domView(() => (
    <div class="msui-block msui-muted" data-stand="">
      {text}
    </div>
  ));

/**
 * The stand-in's Scene other row: its marks as its line, an eye (`stand.toggle`), Open (`stand.fetch`: a second, then
 * the plot), a body with a slider whose drag is one debounced `stand.ping`.
 */
export function standInOtherRow(state: StandInState): SceneOtherRowPart {
  return {
    place: 'scene-other-row',
    id: 'stand.row.marks',
    label: 'Stand-in marks, a long label that the row cuts before its buttons',
    icon: 'layout-grid',
    line: () => derive(state.marks, (n) => `${n} marks`),
    eye: { shown: () => state.shown, command: 'stand.toggle' },
    opens: { command: 'stand.fetch', title: 'Open the stand-in plot' },
    view: domView<SceneOtherRowContext>(({ ctx }) => (
      <div class="msui-block" data-stand="">
        <label class="msui-muted">
          Marks{' '}
          <input
            type="range"
            min="0"
            max="10"
            value={String(state.marks.value)}
            onInput={(e: Event) =>
              ctx.edit('stand.ping', { on: `marks ${(e.currentTarget as HTMLInputElement).value}` })
            }
          />
        </label>
      </div>
    )),
  };
}

/** The stand-in's viewer part: one entry in every place. */
export function standInPlaces(state: StandInState): PlaceContribution[] {
  const row = (place: 'atom-menu' | 'canvas-menu' | 'sequence-menu' | 'summary-menu' | 'node-menu', label: string) =>
    ({
      place,
      id: `stand.${place}.ping`,
      label,
      icon: 'layout-grid',
      command: 'stand.ping',
      args: () => ({ on: label }),
    }) as const;
  const section = (
    place:
      | 'home-import'
      | 'selection-section'
      | 'settings-section'
      | 'export-section'
      | 'canvas-section'
      | 'inspector-section',
  ) => ({ place, id: `stand.${place}.main`, label: 'Stand-in', view: drawn(`The stand-in's ${place}`) }) as const;
  const overlay = (n: number) =>
    ({
      place: 'canvas-overlay',
      id: `stand.overlay.${n}`,
      label: `Stand-in overlay ${n}`,
      corner: 'top-left',
      view: drawn(`Overlay ${n}`),
    }) as const;
  return [
    {
      place: 'rail-tab',
      id: 'stand.tab.main',
      label: 'Stand-in',
      icon: 'layout-grid',
      view: drawn('The stand-in tab'),
    },
    {
      place: 'card',
      id: 'stand.card.main',
      label: 'Stand-in card',
      icon: 'layout-grid',
      view: drawn('The stand-in card'),
    },
    { place: 'stage-pane', id: 'stand.pane.plot', label: 'Stand-in plot', icon: 'layout-grid', view: drawn('A plot') },
    {
      place: 'stage-pane',
      id: 'stand.pane.other',
      label: 'Another plot',
      icon: 'layout-grid',
      view: drawn('Another plot'),
    },
    {
      place: 'canvas-toolbar',
      id: 'stand.toolbar.pill',
      label: 'Stand-in',
      icon: 'layout-grid',
      group: 'stand',
      command: 'stand.ping',
    },
    {
      place: 'canvas-toolbar',
      id: 'stand.toolbar.more',
      label: 'Stand-in more',
      icon: 'layout-grid',
      group: 'stand',
      where: 'more',
      command: 'stand.ping',
    },
    overlay(1),
    overlay(2),
    overlay(3),
    row('atom-menu', 'Stand-in on this atom'),
    row('canvas-menu', 'Stand-in on the canvas'),
    row('sequence-menu', 'Stand-in on the sequence'),
    row('summary-menu', 'Stand-in on the selection'),
    row('node-menu', 'Stand-in on this node'),
    section('home-import'),
    section('selection-section'),
    section('settings-section'),
    section('export-section'),
    section('canvas-section'),
    section('inspector-section'),
    standInOtherRow(state),
    {
      place: 'scene-row-part',
      id: 'stand.row-part.badge',
      label: 'Stand-in badge',
      when: (n) => n.kind === 'structure',
      view: domView(() => (
        <span class="msui-muted" data-tip="The stand-in's row part">
          stand-in
        </span>
      )),
    },
    {
      place: 'editor',
      id: 'stand.editor.uniform',
      key: { provider: 'color-theme:uniform' },
      editor: (c) => (
        <span class="msui-muted" id={c.labelId + '-stand'}>
          The stand-in's editor for {c.label}
        </span>
      ),
    },
  ];
}
