/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Button } from '../../components/button/button.js';
import { domView } from '../../dom/index.js';
import { story } from '../../_stories/support.js';
import type { Rect } from '../layout.js';
import { type Docking as DockingMode, ShellModel, type ShellViewDef } from '../shell-model.js';
import { ShellView } from '../shell-view.js';
import { standardParts } from '../standard-parts.js';

// Docking (shell §2.1): the same layout `beside` (the main area ends where the parts begin) and `over` (the main area
// fills the shell's box, the parts over its margins). The free rectangle drawn as a dashed outline, its centre marked:
// fold a part and watch the content's box keep its size in `over` while the free rectangle slides. A pane split beside
// the content takes its part of the free rectangle (the content's share, `contentRect`, outlined in a solid line).

const meta: Meta = { title: 'Shell/Docking', parameters: { layout: 'fullscreen' } };
export default meta;

/** A stand-in view: a few neutral rows. */
function sideView(id: string, title: string, icon: ShellViewDef['icon'], extra: Partial<ShellViewDef> = {}) {
  return {
    id,
    title,
    icon,
    render: domView(() => (
      <div style="display: grid; gap: 4px;">
        {['First', 'Second', 'Third'].map((r) => (
          <div>
            {title}: {r}
          </div>
        ))}
      </div>
    )),
    ...extra,
  } satisfies ShellViewDef;
}

const px = (r: Rect) => `left: ${r.x}px; top: ${r.y}px; width: ${r.width}px; height: ${r.height}px;`;

/**
 * A stand-in scene: a grid filling its box, the free rectangle outlined over it, its centre marked, the box's size read.
 * A labelled focusable group that takes keys (a canvas box): a press on it focuses it (`focusOnPress`, on in `over`),
 * the last key read.
 */
function Scene(props: { shell: ShellModel }) {
  const { shell } = props;
  const box = derive(shell.area, (a) => `content ${a.width}×${a.height}`);
  const free = derive(shell.free, (f) => `free ${f.x},${f.y} ${f.width}×${f.height}`);
  const content = derive(shell.contentRect, (c) => `content's share ${c.x},${c.y} ${c.width}×${c.height}`);
  const last = new State('none');
  const keys = derive(last, (k) => `last key: ${k}`);
  return (
    <div
      data-scene=""
      role="group"
      tabIndex={0}
      aria-label="Scene"
      onKeyDown={(e: KeyboardEvent) => last.set(e.key)}
      onPointerDown={(e: PointerEvent) => e.preventDefault()}
      style="position: relative; flex: 1; min-width: 0; min-height: 0; overflow: hidden; background-color: #10141c; background-image: linear-gradient(#ffffff14 1px, transparent 1px), linear-gradient(90deg, #ffffff14 1px, transparent 1px); background-size: 32px 32px;"
    >
      <div
        data-free-outline=""
        style={derive(
          shell.free,
          (f) =>
            `position: absolute; ${px(f)} box-sizing: border-box; border: 2px dashed #f3a712; transition: all 160ms; pointer-events: none;`,
        )}
      />
      <div
        data-content-outline=""
        style={derive(
          shell.contentRect,
          (c) =>
            `position: absolute; ${px(c)} box-sizing: border-box; border: 1px solid #7fd1ff; transition: all 160ms; pointer-events: none;`,
        )}
      />
      <div
        data-centre=""
        style={derive(
          shell.contentRect,
          (f) =>
            `position: absolute; left: ${f.x + f.width / 2 - 6}px; top: ${f.y + f.height / 2 - 6}px; width: 12px; height: 12px; border-radius: 50%; background: #f3a712; transition: all 160ms; pointer-events: none;`,
        )}
      />
      <div
        class="msui-num"
        style={derive(
          shell.free,
          (f) =>
            `position: absolute; left: ${f.x + 8}px; top: ${f.y + 8}px; color: #f3a712; white-space: nowrap; pointer-events: none;`,
        )}
      >
        {box} · {free} · {content} · {keys}
      </div>
    </div>
  );
}

/** One shell of the stand-in layout: Files at the left, Properties and Outline at the right, Notes below. */
function DockingShell(props: { docking: DockingMode; folded?: boolean; split?: boolean }) {
  const shell = new ShellModel({
    parts: standardParts(),
    docking: props.docking,
    moves: 'all',
    sizes: { left: 200, right: 240, bottom: 120 },
  });
  shell.registerViews([
    sideView('files', 'Files', 'folder-open', { home: 'left' }),
    sideView('properties', 'Properties', 'sliders-horizontal'),
    sideView('outline', 'Outline', 'list-tree'),
    sideView('notes', 'Notes', 'scroll-text', { home: 'bottom' }),
  ]);
  shell.show('properties');
  if (props.folded) for (const g of ['left', 'right', 'bottom']) shell.fold(g);
  if (props.split) shell.split('outline', 'right', 'content', 220);
  const fold = (group: string, name: string) => (
    <Button size="sm" onClick={() => shell.toggleFold(group, { by: 'person' })}>
      {`Fold or unfold the ${name}`}
    </Button>
  );
  return (
    <div style="display: grid; grid-template-rows: auto 1fr; min-height: 0;">
      <div style="display: flex; flex-wrap: wrap; gap: 8px; align-items: center; padding: 8px;">
        <strong>{props.docking}</strong>
        {fold('left', 'left')}
        {fold('right', 'right')}
        {fold('bottom', 'bottom')}
        <Button size="sm" onClick={() => shell.split('outline', 'right', 'content', 220, { by: 'person' })}>
          Split Outline beside the content
        </Button>
        <Button size="sm" onClick={() => shell.toggleMaximize('outline')}>
          Maximize Outline or show every pane
        </Button>
      </div>
      <div style="position: relative; min-height: 0; border-top: 1px solid var(--msui-line);">
        <ShellView shell={shell} main={() => <Scene shell={shell} />} />
      </div>
    </div>
  );
}

/**
 * The same layout `beside` (above) and `over` (below): fold and unfold a part in each. `beside`: the content's box
 * changes with every fold. `over`: the content's box keeps its size; the free rectangle (dashed) and its centre slide.
 * The scene prevents its press's default (as a canvas does): in `over` a press still focuses it and keys reach it
 * (`focusOnPress`); in `beside` they do not until it is tabbed to.
 */
export const Docking: StoryObj = {
  render: () =>
    story(() => (
      <div style="display: grid; grid-template-rows: 1fr 1fr; gap: 8px; height: 100vh;">
        <DockingShell docking="beside" />
        <DockingShell docking="over" />
      </div>
    )),
};

/**
 * `over` with Outline split beside the content: the pane lies in the free rectangle (never under the left column or
 * the rail), the content's share (solid outline) is the free rectangle less it, and the centre follows the share; the
 * content's box keeps its size. Maximize Outline: it fills the free rectangle, its header clear of the left column.
 */
export const SplitPane: StoryObj = {
  render: () =>
    story(() => (
      <div style="display: grid; height: 100vh;">
        <DockingShell docking="over" split />
      </div>
    )),
};

/** `over` with every part folded: the free rectangle is the main area less the left edge and the rail. */
export const AllFolded: StoryObj = {
  render: () =>
    story(() => (
      <div style="display: grid; height: 100vh;">
        <DockingShell docking="over" folded />
      </div>
    )),
};

/**
 * Crowded (shell §3.3): an 800 px shell in the dark theme, a left column of two tabs (one with a long title), a right
 * column, Outline beside the main area and a bottom group at their default sizes. Three columns at their least leave
 * the content under its 240 px, so the crowded rule folds the side column opened last (the right one, into the rail:
 * Unfold it there and the left one folds instead); the rest give way (the largest first) so the content keeps its
 * 240 px, the tabs' labels end in an ellipsis before a ✕ is cut, the bottom group is whole. The scene is the stand-in
 * canvas (a theme token); drag a tab over the content to see the drop preview's quiet wash on dark chrome.
 */
export const Crowded: StoryObj = {
  render: () =>
    story(() => {
      const shell = new ShellModel({ parts: standardParts(), docking: 'beside', moves: 'all' });
      shell.registerViews([
        sideView('files', 'Files', 'folder-open', { home: 'left' }),
        sideView('collections', 'Collections of samples', 'list-tree', { home: 'left' }),
        sideView('properties', 'Properties', 'sliders-horizontal'),
        sideView('inspector', 'Inspector', 'list-tree'),
        sideView('notes', 'Notes', 'scroll-text', { home: 'bottom' }),
        sideView('outline', 'Outline', 'list-tree', { home: 'left' }),
      ]);
      shell.show('collections');
      shell.show('files');
      shell.show('properties');
      shell.show('inspector');
      shell.move('outline', { kind: 'split', node: 'main', side: 'right' });
      return (
        <div
          data-msui-theme="dark"
          style="width: 800px; height: 100vh; background: var(--msui-bg); color: var(--msui-text);"
        >
          <ShellView shell={shell} main={() => <Scene shell={shell} />} />
        </div>
      );
    }),
};
