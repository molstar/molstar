/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { Button } from '../../components/button/button.js';
import type { IconName } from '../../components/icon/icon.js';
import { domView, For, onCleanup } from '../../dom/index.js';
import { Stage } from '../../stage/stage.js';
import { StageModel } from '../../stage/stage-model.js';
import { ShellModel, type ShellViewDef } from '../shell-model.js';
import { ShellView } from '../shell-view.js';
import { standardParts } from '../standard-parts.js';

// The Headers story's shell (shell §2.1, A band's header, A cap per edge): three tracks at the top of a dark scene, each
// with a header line (its name, its words, its own control), at most two open there (`band.maxOpen`).

/** A track's row height (px). */
export const TrackRowPx = 18;

/** A track: rows of cells in its hue; `rows` grows it. */
function TrackBody(props: { rows: State<number>; hue: number }) {
  const rows = derive(props.rows, (n) => Array.from({ length: n }, (_, i) => i));
  return (
    <div data-track="" style="display: grid; gap: 2px; padding: 4px 8px;">
      <For each={rows} by={(r) => r}>
        {(r) => (
          <div style={`display: flex; gap: 1px; height: ${TrackRowPx - 2}px;`}>
            {Array.from({ length: 48 }, (_, i) => (
              <span style={`flex: 1; background: hsl(${props.hue} 55% ${40 + ((i * 7 + r * 13) % 30)}%);`} />
            ))}
          </div>
        )}
      </For>
    </div>
  );
}

/** One track with a header: its words its row count, its control adds a row. */
function track(id: string, title: string, hue: number, icon: IconName): ShellViewDef {
  const rows = new State(2);
  return {
    id,
    title,
    icon,
    home: 'band',
    moves: true,
    region: { size: 2 * TrackRowPx + 8 },
    band: {
      mode: 'push',
      header: {
        subtitle: derive(rows, (n) => `${n} rows`),
        controls: () => (
          <Button variant="ghost" size="xs" icon="plus" data-add-row={id} onClick={() => rows.set(rows.value + 1)}>
            Add a row
          </Button>
        ),
      },
    },
    render: domView(() => <TrackBody rows={rows} hue={hue} />),
  };
}

export interface HeadersDemoOptions {
  /** The most tracks open at the top (default 2). */
  readonly maxOpen?: number;
  readonly setup?: (shell: ShellModel) => void;
  readonly height?: string;
}

/** The Headers story's content: Marks, Ranges and Levels at the top of a dark scene, a cap of two there. */
export function HeadersDemo(props: HeadersDemoOptions = {}) {
  const stage = new StageModel({ empty: false, background: '#10141c' });
  onCleanup(() => stage.dispose());
  const shell = new ShellModel({
    parts: standardParts(),
    moves: 'all',
    band: { maxOpen: { top: props.maxOpen ?? 2 } },
  });
  shell.registerViews([
    track('marks', 'Marks', 140, 'chart-gantt'),
    track('ranges', 'Ranges', 20, 'line-squiggle'),
    track('levels', 'Levels', 210, 'layers'),
  ]);
  for (const id of ['marks', 'ranges', 'levels']) shell.place(id, 'band', 'top');
  props.setup?.(shell);
  return (
    <div style={`display: flex; height: ${props.height ?? '100%'}; min-height: 0;`}>
      <ShellView
        shell={shell}
        main={() => (
          <Stage
            model={stage}
            canvas={
              <div
                data-scene=""
                style="position: absolute; inset: 0; background-color: #10141c; background-image: linear-gradient(#ffffff14 1px, transparent 1px), linear-gradient(90deg, #ffffff14 1px, transparent 1px); background-size: 32px 32px;"
              />
            }
          />
        )}
      />
    </div>
  );
}
