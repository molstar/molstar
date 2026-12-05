/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Button } from '../../components/button/button.js';
import { type Child, domView } from '../../dom/index.js';
import { story } from '../../_stories/support.js';
import type { ShellModel, ShellViewDef } from '../shell-model.js';
import { DemoShell, type DemoOptions } from './demo.js';

// Folding in place (shell §2 Folds, §3.1 the header's end, §3.3 what a folded group draws): the left column to its
// edge, the right column into the rail, a lower group to its header, the bottom group to one button.

const meta: Meta = { title: 'Shell/Folds', parameters: { layout: 'fullscreen' } };
export default meta;

/** A stand-in view: a few neutral rows. */
export function sideView(id: string, title: string, icon: ShellViewDef['icon'], extra: Partial<ShellViewDef> = {}) {
  return {
    id,
    title,
    icon,
    moves: true,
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

/** The left and the bottom homes beside the demo's rail: Files and Outline at the left, Output and Notes at the bottom. */
export const edgeViews = (): ShellViewDef[] => [
  sideView('files', 'Files', 'folder-open', { home: 'left', order: 0 }),
  sideView('outline', 'Outline', 'list', { home: 'left', order: 1 }),
  sideView('output', 'Output', 'terminal', { home: 'bottom', order: 0 }),
  sideView('notes', 'Notes', 'scroll-text', { home: 'bottom', order: 1 }),
];

/** A shell of the demo's views and `edgeViews`, the controls above it acting on it. */
export function FoldsShell(props: {
  options?: DemoOptions;
  setup?: (s: ShellModel) => void;
  controls?: (s: ShellModel) => Child;
  height?: string;
}) {
  let shell!: ShellModel;
  const demo = (
    <DemoShell
      options={{
        height: props.height ?? 'calc(100vh - 48px)',
        ...props.options,
        setup: (s) => {
          shell = s;
          s.registerViews(edgeViews());
          for (const v of ['home', 'files', 'notes']) s.show(v);
          props.setup?.(s);
        },
      }}
    />
  );
  return (
    <div style="display: grid; grid-template-rows: auto 1fr; min-width: 0;">
      <div style="display: flex; flex-wrap: wrap; gap: 8px; align-items: center; padding: 8px; min-height: 32px;">
        {props.controls?.(shell) ?? null}
      </div>
      {demo}
    </div>
  );
}

/** Two shells side by side, each with its own options. */
function SideBySide(props: { left: () => Child; right: () => Child }) {
  return (
    <div style="display: grid; grid-template-columns: 1fr 1fr; gap: 8px; height: 100vh;">
      {props.left()}
      {props.right()}
    </div>
  );
}

/**
 * Fold by hand (each header's fold button, ⋯'s Fold, a press on the open rail button), rest and wake (the left column's
 * part had nothing, then something), reveal (a view needed by an action comes back, through its folded column).
 */
export const Folds: StoryObj = {
  render: () =>
    story(() => (
      <FoldsShell
        controls={(s) => (
          <>
            <Button size="sm" onClick={() => s.toggleFold('left')}>
              Fold or unfold the left
            </Button>
            <Button size="sm" onClick={() => s.toggleFold('right')}>
              Fold or unfold the right
            </Button>
            <Button size="sm" onClick={() => s.toggleFold('bottom')}>
              Fold or unfold the bottom
            </Button>
            <Button size="sm" onClick={() => s.rest('left')}>
              Rest the left
            </Button>
            <Button size="sm" onClick={() => s.wake('left')}>
              Wake the left
            </Button>
            <Button size="sm" onClick={() => s.reveal('outline')}>
              Reveal Outline
            </Button>
            <Button size="sm" onClick={() => s.reveal('layers')}>
              Reveal Layers
            </Button>
          </>
        )}
      />
    )),
};

/** The folded bottom group's one button: in the rail's foot (`bottomFold: 'rail'`), or as a handle (`'handle'`). */
export const BottomFold: StoryObj = {
  render: () =>
    story(() => (
      <SideBySide
        left={() => <FoldsShell height="calc(100vh - 48px)" setup={(s) => s.fold('bottom')} />}
        right={() => (
          <FoldsShell height="calc(100vh - 48px)" options={{ bottomFold: 'handle' }} setup={(s) => s.fold('bottom')} />
        )}
      />
    )),
};

/**
 * The header's end (provisional, for the authors at the look): ✕ then the fold button last (`headerEnd: 'fold-last'`,
 * the default, as the authors asked), or the fold button then ✕ (`'close-last'`, ✕ last as in every frame before).
 */
export const HeaderEnd: StoryObj = {
  render: () =>
    story(() => (
      <SideBySide
        left={() => <FoldsShell height="calc(100vh - 48px)" options={{ headerEnd: 'fold-last' }} />}
        right={() => <FoldsShell height="calc(100vh - 48px)" options={{ headerEnd: 'close-last' }} />}
      />
    )),
};
