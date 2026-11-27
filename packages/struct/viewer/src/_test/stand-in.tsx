/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A stand-in extension in every place (tests only, never a real one): its plugin part (a command that counts its runs,
// a label line, a palette prefix) and its viewer part (one entry in each of the viewer's places), each drawing its id.

import { State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { domView } from '@molstar/ui/dom';
import type { StructCommand, StructExtension } from '@molstar/struct-plugin';
import type { MenuRowContext, PlaceContribution } from '../index.js';

/** What the stand-in saw: each run of `stand.ping` with its args. */
export interface StandInLog {
  readonly pings: object[];
}

/** Its plugin part: `stand.ping`, a label line, the `!` palette prefix. */
export function standInExtension(log: StandInLog): StructExtension {
  const ping: StructCommand<{ on?: string }> = {
    id: 'stand.ping',
    title: 'Ping the stand-in',
    category: 'Stand-in',
    effect: 'view',
    safe: true,
    params: () => ({ on: PD.Text('') }),
    async run(args) {
      log.pings.push(args);
      return {};
    },
  };
  return {
    id: 'stand',
    title: 'Stand-in',
    commands: () => [ping as unknown as StructCommand],
    sequenceTracks: [{ id: 'stand.track', label: 'Stand-in track', layer: () => ({ type: 'ruler' }) }],
    labels: [{ id: 'ext:stand.line', priority: 1, line: () => ({ format: 'text', text: 'Stand-in line' }) }],
    menu: {
      prefixes: () => [
        {
          char: '!',
          title: 'Stand-in',
          items: (text) => [{ id: `stand:${text}`, label: `Stand ${text}`, run: () => undefined }],
        },
      ],
    },
  };
}

/** A view that draws its id (`data-stand`). */
const drawn = (id: string) => domView(() => <div data-stand={id}>{id}</div>);

/** Switches of the conditional parts. */
export interface StandInSwitches {
  readonly tab: State<boolean>;
  readonly pane: State<boolean>;
  readonly overlay: State<boolean>;
  /** The menu rows' `when`: `throw` throws. */
  readonly rows: State<boolean | 'throw'>;
}

export function standInSwitches(): StandInSwitches {
  return {
    tab: new State(true),
    pane: new State(true),
    overlay: new State(true),
    rows: new State<boolean | 'throw'>(true),
  };
}

/** Its viewer part: one entry in every viewer place, three overlays in the top-left corner (past the cap of 2). */
export function standInPlaces(on: StandInSwitches): PlaceContribution[] {
  const when = (_: MenuRowContext) => {
    if (on.rows.value === 'throw') throw new Error('stand-in rows failed');
    return on.rows.value;
  };
  const row = (place: 'atom-menu' | 'summary-menu' | 'node-menu') =>
    ({
      place,
      id: `stand.${place}.ping`,
      label: `Stand-in ${place}`,
      command: 'stand.ping',
      args: (o: MenuRowContext) => ({ on: place + (o.node ? `:${o.node.kind}` : '') }),
      when,
    }) as const;
  const section = (
    place:
      | 'home-import'
      | 'selection-section'
      | 'settings-section'
      | 'export-section'
      | 'canvas-section'
      | 'inspector-section',
  ) => ({ place, id: `stand.${place}.main`, label: `Stand-in ${place}`, view: drawn(`stand.${place}.main`) }) as const;
  const overlay = (n: number) =>
    ({
      place: 'canvas-overlay',
      id: `stand.overlay.${n}`,
      label: `Stand-in overlay ${n}`,
      corner: 'top-left',
      view: drawn(`stand.overlay.${n}`),
      ...(n === 1 ? { when: () => on.overlay } : {}),
    }) as const;
  return [
    {
      place: 'rail-tab',
      id: 'stand.tab.main',
      label: 'Stand-in',
      icon: 'layout-grid',
      when: () => on.tab,
      view: drawn('stand.tab.main'),
    },
    {
      place: 'card',
      id: 'stand.card.main',
      label: 'Stand-in card',
      icon: 'layout-grid',
      view: drawn('stand.card.main'),
    },
    {
      place: 'stage-pane',
      id: 'stand.pane.main',
      label: 'Stand-in plot',
      icon: 'layout-grid',
      when: () => on.pane,
      view: drawn('stand.pane.main'),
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
    row('atom-menu'),
    row('summary-menu'),
    row('node-menu'),
    section('home-import'),
    section('selection-section'),
    section('settings-section'),
    section('export-section'),
    section('canvas-section'),
    section('inspector-section'),
    {
      place: 'scene-row-part',
      id: 'stand.row-part.badge',
      label: 'Stand-in badge',
      when: (n) => n.kind === 'structure',
      view: drawn('stand.row-part.badge'),
    },
    {
      place: 'editor',
      id: 'stand.editor.uniform',
      key: { provider: 'color-theme:uniform' },
      editor: (c) => <span data-stand="stand.editor">Stand-in {c.label}</span>,
    },
  ];
}
