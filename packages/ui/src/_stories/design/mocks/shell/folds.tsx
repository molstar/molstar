/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { Button } from '../../../../components/button/button.js';
import { CanvasFocus, ShapesCanvas } from './canvas.js';
import { BottomFoldSwitch, Controls, Readout, standInShell } from './docking.js';
import { FreeOutline, isFolded, type LayoutValue, type MockShell, Rows, ShellFrame } from './frame.js';

// The Folds mock (the shell draft's D2): a fold by the person, a part's rest and wake, reveal, Remove and Put back.

const foldText = (l: LayoutValue, id: string) => {
  const g = l.groups.find((x) => x.id === id);
  if (!g) return `${id}: none`;
  if (g.fold) return `${id}: folded by ${g.fold}`;
  return isFolded(l, g) ? `${id}: folded with its column` : `${id}: open`;
};

/** The Folds mock's content, for the story and its twin. */
export function FoldsMock(props: { shell?: MockShell }) {
  const shell = props.shell ?? standInShell();
  // The lower group's part: its content can go (it rests) and come back (it wakes).
  const content = new State(true);
  const outline = shell.views.get('outline')!;
  shell.views.set('outline', {
    ...outline,
    badge: derive(content, (c) => (c ? 2 : undefined)),
    body: () =>
      content.value ? <Rows icon="list" rows={['Heading', 'Section A']} /> : <span>Nothing to outline</span>,
  });
  shell.views.set('files', { ...shell.views.get('files')!, badge: new State<number | undefined>(3) });
  shell.views.set('notes', { ...shell.views.get('notes')!, badge: new State<number | undefined>(1) });
  const toggleContent = () => {
    content.set(!content.value);
    if (content.value) shell.wake('right-lower');
    else shell.rest('right-lower');
  };
  return (
    <div style="display: grid; gap: 8px;">
      <Controls>
        <Button size="sm" pressed={derive(content, (c) => !c)} onClick={toggleContent}>
          {derive(content, (c) => (c ? 'Content gone' : 'Content back'))}
        </Button>
        <Button size="sm" onClick={() => shell.reveal('files')}>
          Reveal Files
        </Button>
        <Button size="sm" onClick={() => shell.reveal('outline')}>
          Reveal Outline
        </Button>
        <Button size="sm" onClick={() => shell.reveal('notes')}>
          Reveal Notes
        </Button>
        <BottomFoldSwitch shell={shell} />
      </Controls>
      <Controls>
        {['left', 'right', 'right-lower', 'bottom'].map((id) => (
          <Readout name={id}>{derive(shell.layout, (l) => foldText(l, id))}</Readout>
        ))}
        <Readout name="hidden">
          {derive(shell.layout, (l) => (l.hidden.length ? `removed: ${l.hidden.join(', ')}` : 'removed: none'))}
        </Readout>
      </Controls>
      <ShellFrame
        shell={shell}
        canvas={<ShapesCanvas focus={new CanvasFocus()} focusOnPress={false} />}
        overlay={<FreeOutline shell={shell} />}
      />
    </div>
  );
}
