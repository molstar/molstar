/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Button } from '../../components/button/button.js';
import { type Child, domView } from '../../dom/index.js';
import { story } from '../../_stories/support.js';
import { edgeHead, foldGroup } from '../folds.js';
import { resizeNode, RightGroup, setHidden, setRail, type ShellLayout } from '../layout.js';
import type { LayoutHold, ShellModel, ShellViewDef } from '../shell-model.js';
import { DemoShell, type DemoOptions } from './demo.js';

// Folding in place (shell §2 Folds, §3.1 the header's end, §3.3 what a folded group draws): the left column to its
// edge, the right column into the rail, a lower group to its header, the bottom group to one button.

const meta: Meta = { title: 'Shell/Folds', excludeStories: ['HoldDemo'], parameters: { layout: 'fullscreen' } };
export default meta;

/** A stand-in view: a few neutral rows. */
function sideView(id: string, title: string, icon: ShellViewDef['icon'], extra: Partial<ShellViewDef> = {}) {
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
const edgeViews = (): ShellViewDef[] => [
  sideView('files', 'Files', 'folder-open', { home: 'left', order: 0 }),
  sideView('outline', 'Outline', 'list', { home: 'left', order: 1 }),
  sideView('output', 'Output', 'terminal', { home: 'bottom', order: 0 }),
  sideView('notes', 'Notes', 'scroll-text', { home: 'bottom', order: 1 }),
];

/** A shell of the demo's views and `edgeViews`, the controls above it acting on it. */
function FoldsShell(props: {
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

/** Two shells one above the other (each the page's width: side by side they would be compact), each its own options. */
function SideBySide(props: { left: () => Child; right: () => Child }) {
  return (
    <div style="display: grid; grid-template-rows: 1fr 1fr; gap: 8px; height: 100vh;">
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

/**
 * A rest is its group's own (shell §2 Folds, §3.3): Inspect sits under the rail's group and Outline under Files. Rest
 * the right head (the app) and Inspect keeps the column's whole height, the rail's buttons none selected (a press brings
 * the head back); rest the left head and its header stays at the column's top. The person's fold of a head (its fold
 * button, the open view's rail button) still folds the column; fold the lower group too and the column folds whole.
 */
export const HeadAlone: StoryObj = {
  render: () =>
    story(() => (
      <FoldsShell
        setup={(s) => {
          s.show('inspect');
          s.move('inspect', { kind: 'split', node: RightGroup, side: 'bottom' });
          s.show('outline');
          s.move('outline', { kind: 'split', node: edgeHead(s.layout.value, 'left')!.id, side: 'bottom' });
          s.show('home');
          s.show('files');
        }}
        controls={(s) => (
          <>
            <Button size="sm" onClick={() => s.rest(RightGroup)}>
              Rest the right head (the app)
            </Button>
            <Button size="sm" onClick={() => s.wake(RightGroup)}>
              Wake it
            </Button>
            <Button size="sm" onClick={() => s.rest(edgeHead(s.layout.value, 'left')!.id)}>
              Rest the left head (the app)
            </Button>
            <Button size="sm" onClick={() => s.wake(edgeHead(s.layout.value, 'left')!.id)}>
              Wake it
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
        left={() => <FoldsShell height="calc(50vh - 52px)" setup={(s) => s.fold('bottom')} />}
        right={() => (
          <FoldsShell height="calc(50vh - 52px)" options={{ bottomFold: 'handle' }} setup={(s) => s.fold('bottom')} />
        )}
      />
    )),
};

/**
 * The header's end: ⋯, ✕ (only a view the person can remove), then the fold button last; a group of one view shows
 * both.
 */
export const HeaderEnd: StoryObj = {
  render: () => story(() => <FoldsShell height="calc(100vh - 52px)" />),
};

/**
 * A view the person cannot remove (`removable: false`, docking L2): Pinned and Index have no ✕ and no Remove from layout
 * row (their group's fold button stays); Scratch beside them does. The button is the app's own close of Pinned, which
 * still works (Put back is the person's, and it has no row for Pinned).
 */
export const NonRemovable: StoryObj = {
  render: () =>
    story(() => (
      <FoldsShell
        setup={(s) => {
          s.registerViews([
            sideView('pinned', 'Pinned', 'pin', { home: 'left', order: 2, removable: false }),
            sideView('index', 'Index', 'list-tree', { home: 'left', order: 3, removable: false }),
            sideView('scratch', 'Scratch', 'scroll-text', { home: 'left', order: 4 }),
          ]);
          s.show('pinned');
        }}
        controls={(s) => (
          <Button size="sm" onClick={() => s.close('pinned')}>
            Close Pinned (the app)
          </Button>
        )}
      />
    )),
};

/**
 * Badges (shell §2): a count on Files' and Output's buttons, a mark on Notes'; on a tab, the rail's button, the left
 * edge's button and summed on the folded bottom group's (a mark counts 1). A number is read with the title.
 */
export const Badges: StoryObj = {
  render: () =>
    story(() => {
      const files = new State<number | string | undefined>(3);
      const output = new State<number | string | undefined>(12);
      const notes = new State<number | string | undefined>('new');
      const issues = new State<number | string | undefined>(2);
      return (
        <FoldsShell
          setup={(s) => {
            const badged = { files, output, notes } as const;
            s.registerViews([
              ...edgeViews().map((v) => (v.id in badged ? { ...v, badge: badged[v.id as keyof typeof badged] } : v)),
              sideView('issues', 'Issues', 'triangle-alert', { order: 5, badge: issues }),
            ]);
            s.fold('left');
            s.fold('bottom');
          }}
          controls={() => (
            <>
              <Button size="sm" onClick={() => files.set(((files.value as number) ?? 0) + 1)}>
                One more file
              </Button>
              <Button size="sm" onClick={() => output.set(0)}>
                Output read
              </Button>
              <Button size="sm" onClick={() => notes.set(notes.value ? undefined : 'new')}>
                Notes mark
              </Button>
              <Button size="sm" onClick={() => issues.set(((issues.value as number) ?? 0) + 1)}>
                One more issue
              </Button>
            </>
          )}
        />
      );
    }),
};

/**
 * Views registered after mount (shell §2, late views): each at its home by order; the group's active view stays, a
 * folded group stays folded (its edge or the rail gains the button).
 */
export const LateViews: StoryObj = {
  render: () =>
    story(() => {
      let n = 0;
      return (
        <FoldsShell
          setup={(s) => s.fold('left')}
          controls={(s) => (
            <>
              <Button
                size="sm"
                onClick={() =>
                  s.registerViews([sideView(`left-${++n}`, `Left ${n}`, 'file', { home: 'left', order: n })])
                }
              >
                A view at the left (folded)
              </Button>
              <Button
                size="sm"
                onClick={() => s.registerViews([sideView(`right-${++n}`, `Right ${n}`, 'file', { order: 4 + n })])}
              >
                A view at the right
              </Button>
              <Button
                size="sm"
                onClick={() =>
                  s.registerViews([sideView(`below-${++n}`, `Below ${n}`, 'file', { home: 'bottom', order: n })])
                }
              >
                A view at the bottom
              </Button>
            </>
          )}
        />
      );
    }),
};

/** What the demo's tour hides to present: both side columns folded, Notes and Output away, the rail too. */
const quiet = (l: ShellLayout) => {
  const hidden = setHidden(setHidden(l, 'notes', true), 'output', true);
  return setRail(foldGroup(foldGroup(hidden, 'left'), RightGroup), false);
};

/** A hold and who changed the layout (shell §2): a tour hides the panels, you open one meanwhile, the tour ends. */
export function HoldDemo(props: { setup?: (s: ShellModel) => void } = {}) {
  const holds = { tour: undefined, wide: undefined } as Record<'tour' | 'wide', LayoutHold | undefined>;
  const last = new State('nothing yet');
  const toggle = (s: ShellModel, name: 'tour' | 'wide', change: (l: ShellLayout) => ShellLayout) => {
    if (holds[name]?.active) holds[name].release();
    else holds[name] = s.hold(name, change);
  };
  return (
    <FoldsShell
      setup={(s) => {
        s.onChange((c) => last.set(c.by));
        props.setup?.(s);
      }}
      controls={(s) => (
        <>
          <Button size="sm" onClick={() => toggle(s, 'tour', quiet)}>
            Begin or end the tour
          </Button>
          <Button size="sm" onClick={() => toggle(s, 'wide', (l) => resizeNode(l, 'left', 480))}>
            Widen the left for a while
          </Button>
          <span>Last changed by: {last}</span>
        </>
      )}
    />
  );
}

/** Begin the tour, open a panel, end it: yours stays open, the rest comes back. */
export const Hold: StoryObj = { render: () => story(() => <HoldDemo />) };
