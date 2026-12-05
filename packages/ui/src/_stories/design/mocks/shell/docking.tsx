/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { Button } from '../../../../components/button/button.js';
import { Segmented } from '../../../../components/segmented/segmented.js';
import type { Child } from '../../../../dom/index.js';
import { CanvasFocus, CentreMarker, FocusRing, ShapesCanvas } from './canvas.js';
import {
  type BottomFold,
  type Docking,
  FreeOutline,
  isFolded,
  MockShell,
  type Rect,
  Rows,
  ShellFrame,
  type Size,
} from './frame.js';

// The Docking mock (the shell draft's D1): one layout, `beside` or `over`.

/** A row of the mock's own controls over the frame. */
export function Controls(props: { children: Child }) {
  return <div style="display: flex; flex-wrap: wrap; align-items: center; gap: 8px;">{props.children}</div>;
}

/** A muted readout. */
export function Readout(props: { children: Child; name?: string }) {
  return (
    <span data-readout={props.name ?? ''} class="msui-num" style="color: var(--msui-text-muted); white-space: nowrap;">
      {props.children}
    </span>
  );
}

/** The switch that picks where the folded bottom group's button is (`ShellOptions.bottomFold`). */
export function BottomFoldSwitch(props: { shell: MockShell }) {
  return (
    <span style="display: inline-flex; align-items: center; gap: 6px;">
      <Readout>bottomFold</Readout>
      <Segmented<BottomFold>
        size="sm"
        aria-label="bottomFold"
        value={props.shell.bottomFold}
        options={[
          { value: 'rail', label: 'rail' },
          { value: 'handle', label: 'handle' },
        ]}
      />
    </span>
  );
}

export const rectText = (r: Rect) => `${r.x},${r.y} ${r.width}×${r.height}`;
export const sizeText = (r: Size) => `${r.width}×${r.height}`;

/** The stand-in layout every shell mock starts from: Files at the left, Properties and Outline at the right, Notes below. */
export function standInShell(options: { docking?: Docking; area?: Size } = {}) {
  return new MockShell({
    docking: options.docking,
    area: options.area ?? { width: 760, height: 420 },
    sizes: { left: 200, right: 220, bottom: 120 },
    views: [
      {
        id: 'files',
        title: 'Files',
        icon: 'folder-open',
        actions: [{ id: 'new', icon: 'plus', title: 'New file' }],
        body: () => <Rows rows={['notes.md', 'chart.csv', 'sketch.svg']} />,
      },
      {
        id: 'properties',
        title: 'Properties',
        icon: 'sliders-horizontal',
        body: () => <Rows icon="tag" rows={['Width 240', 'Height 120', 'Fill #f3a712']} />,
      },
      {
        id: 'outline',
        title: 'Outline',
        icon: 'list-tree',
        body: () => <Rows icon="list" rows={['Heading', 'Section A']} />,
      },
      { id: 'notes', title: 'Notes', icon: 'scroll-text', body: () => <Rows icon="pencil" rows={['A first note']} /> },
    ],
    groups: [
      { id: 'left', home: 'left', lower: false, views: ['files'], active: 'files' },
      { id: 'right', home: 'right', lower: false, views: ['properties'], active: 'properties' },
      { id: 'right-lower', home: 'right', lower: true, views: ['outline'], active: 'outline' },
      { id: 'bottom', home: 'bottom', lower: false, views: ['notes'], active: 'notes' },
    ],
  });
}

/** The Docking mock's content, for the story and its twin. */
export function DockingMock(props: { shell?: MockShell }) {
  const shell = props.shell ?? standInShell();
  const docking = new State<Docking>(shell.layout.value.docking);
  docking.subscribe((d) => shell.setDocking(d));
  const focusOnPress = new State(false);
  const focus = new CanvasFocus();
  const pressFocuses = derive([shell.layout, focusOnPress], (l, f) => l.docking === 'over' || f);
  const foldButton = (id: string, name: string) => (
    <Button
      size="sm"
      pressed={derive(shell.layout, (l) => isFolded(l, l.groups.find((g) => g.id === id)!))}
      onClick={() => shell.toggleFold(id)}
    >
      {`Fold ${name}`}
    </Button>
  );
  return (
    <div style="display: grid; gap: 8px;">
      <Controls>
        <Segmented
          size="sm"
          aria-label="Docking"
          value={docking}
          options={[
            { value: 'beside', label: 'beside' },
            { value: 'over', label: 'over' },
          ]}
        />
        {foldButton('left', 'left')}
        {foldButton('right', 'right')}
        {foldButton('bottom', 'bottom')}
        <BottomFoldSwitch shell={shell} />
        <Button
          size="sm"
          pressed={focusOnPress}
          reason={derive(docking, (d) => (d === 'over' ? 'Always on in over' : undefined))}
          onClick={() => focusOnPress.set(!focusOnPress.value)}
        >
          focusOnPress
        </Button>
      </Controls>
      <Controls>
        <Readout name="canvas">{derive(shell.canvasBox, (b) => `canvas ${b.width}×${b.height}`)}</Readout>
        <Readout name="free">{derive(shell.free, (f) => `free ${rectText(f)}`)}</Readout>
      </Controls>
      <ShellFrame
        shell={shell}
        canvas={<ShapesCanvas focus={focus} focusOnPress={pressFocuses} />}
        overlay={[
          <FreeOutline shell={shell} />,
          <CentreMarker rect={shell.free} />,
          <FocusRing focus={focus} rect={shell.free} />,
        ]}
      />
    </div>
  );
}
