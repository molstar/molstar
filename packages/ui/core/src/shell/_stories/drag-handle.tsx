/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import { domView } from '../../dom/index.js';
import { Stage } from '../../stage/stage.js';
import { StageModel } from '../../stage/stage-model.js';
import { ToolbarLine } from '../../stage/toolbar-line.js';
import { ShellModel, type ShellViewDef } from '../shell-model.js';
import { ShellView } from '../shell-view.js';
import { viewHandle } from '../view-handle.js';
import { Scene } from './placements.js';
import { overItems, viewItem } from './view-items.js';
import { standardParts } from '../standard-parts.js';

// A view's handle (shell §2.1): views the app draws a handle for (a grip in a body, a chip on the line), moved by one
// drag onto the content's Over and In place among the drag's targets; a refused target; a docked home.

const grip =
  'display: inline-flex; align-items: center; gap: 6px; padding: 2px 8px; border: 1px dashed var(--msui-line-strong); border-radius: var(--msui-radius-sm); cursor: grab; user-select: none;';

/** A body with a grip that is the view's handle (`viewHandle`), then its rows. */
function gripView(ref: string, label: string, rows: readonly string[]) {
  return domView(() => {
    const g = (
      <div style={grip} aria-label={label}>
        ⋮⋮ {label}
      </div>
    ) as HTMLElement;
    viewHandle(g, ref);
    return (
      <div style="display: grid; gap: 6px; padding: 4px;">
        {g}
        {rows.map((r) => (
          <div>{r}</div>
        ))}
      </div>
    );
  });
}

/**
 * Outline, a part of the left column with a docked home and a grip in its body; Crop, first over the content as a card,
 * its chip on the line; Legend, which may not lie over the content (its Over greyed with its reason in a drag).
 */
export const handleViews: readonly ShellViewDef[] = [
  {
    id: 'files',
    title: 'Files',
    icon: 'folder-open',
    home: 'left',
    order: 1,
    render: domView(() => <div style="padding: 4px;">notes.md</div>),
  },
  {
    id: 'outline',
    title: 'Outline',
    icon: 'list-tree',
    home: 'left',
    order: 2,
    placements: { home: true, drop: 'stage' },
    render: gripView('outline', 'Move Outline', ['Chapter 1', 'Chapter 2', 'Chapter 3']),
  },
  {
    id: 'crop',
    title: 'Crop',
    icon: 'crop',
    home: 'stage',
    placements: { first: 'over', drop: 'stage', card: { width: 420, height: 260, header: false } },
    render: gripView('crop', 'Move Crop', ['Width 1920', 'Height 1080']),
  },
  {
    id: 'legend',
    title: 'Legend',
    icon: 'list',
    home: 'stage',
    placements: { drop: 'stage', refuse: { over: 'Legend needs the content beside it' } },
    render: gripView('legend', 'Move Legend', ['Low', 'Middle', 'High']),
  },
];

/** The stage: the scene, a line with Crop's and Legend's chips (each its view's handle) and the over view's item. */
function HandleStage(props: { shell: ShellModel }) {
  const { shell } = props;
  const model = new StageModel();
  const chip = (ref: string) => ({ ...viewItem(shell, ref), attach: (b: HTMLElement) => viewHandle(b, ref) });
  const items = [chip('crop'), chip('legend')];
  const view = derive(overItems(shell), (over) => [...items, ...over]);
  return (
    <Stage
      model={model}
      canvas={<Scene shell={shell} />}
      toolbar={<ToolbarLine stage={model} items={view} />}
      status={<span data-stage-status="">Drag a grip or a chip onto the content</span>}
      insets={shell.stageInsets}
      onStageChrome={(c) => shell.setStageChrome(c)}
    />
  );
}

/** The Drag by handle story's shell, in `over`: Files and Outline at the left, the stage with its line. */
export function HandleDemo(props: { setup?: (shell: ShellModel) => void } = {}) {
  const shell = new ShellModel({ parts: standardParts(), docking: 'over', moves: 'all', sizes: { left: 220 } });
  shell.registerViews(handleViews);
  shell.show('files');
  shell.show('outline');
  props.setup?.(shell);
  return (
    <div style="display: flex; height: 100vh; min-height: 0;">
      <ShellView shell={shell} main={() => <HandleStage shell={shell} />} />
    </div>
  );
}
