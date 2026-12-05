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
import { FreeOutline, type Home, isFolded, type LayoutValue, type MockShell, Rows, ShellFrame } from './frame.js';

// The Homes mock (the shell draft's D5, D7): views at the left, the right and the bottom; a view registered after
// mount joins its home at its place and changes nothing else (the active view stays, a folded group stays folded).

const homeText = (l: LayoutValue, home: Home) => {
  const groups = l.groups.filter((g) => g.home === home);
  if (!groups.length) return `${home}: none`;
  return `${home}: ${groups.map((g) => `${g.views.join(' ')} (active ${g.active ?? '-'}${isFolded(l, g) ? ', folded' : ''})`).join(' / ')}`;
};

/** The Homes mock's content, for the story and its twin. */
export function HomesMock(props: { shell?: MockShell }) {
  const shell = props.shell ?? standInShell();
  const registered = new State<readonly string[]>([]);
  const register = (id: string, home: Home) => {
    if (id === 'search')
      shell.register(
        { id, title: 'Search', icon: 'search', body: () => <Rows icon="search" rows={['No results yet']} /> },
        home,
      );
    else
      shell.register(
        {
          id,
          title: 'Output',
          icon: 'terminal',
          badge: new State<number | undefined>(4),
          body: () => <Rows icon="info" rows={['4 lines written']} />,
        },
        home,
      );
    registered.set([...registered.value, id]);
  };
  const done = (id: string) => derive(registered, (r) => (r.includes(id) ? 'Registered' : undefined));
  return (
    <div style="display: grid; gap: 8px;">
      <Controls>
        <Button
          size="sm"
          pressed={derive(shell.layout, (l) => isFolded(l, l.groups.find((g) => g.id === 'bottom')!))}
          onClick={() => shell.toggleFold('bottom')}
        >
          Fold bottom
        </Button>
        <Button size="sm" reason={done('search')} onClick={() => register('search', 'left')}>
          Register Search at the left
        </Button>
        <Button size="sm" reason={done('output')} onClick={() => register('output', 'bottom')}>
          Register Output at the bottom
        </Button>
        <BottomFoldSwitch shell={shell} />
      </Controls>
      <div style="display: grid; gap: 2px; justify-items: start;">
        {(['left', 'right', 'bottom'] as const).map((home) => (
          <Readout name={home}>{derive(shell.layout, (l) => homeText(l, home))}</Readout>
        ))}
      </div>
      <ShellFrame
        shell={shell}
        canvas={<ShapesCanvas focus={new CanvasFocus()} focusOnPress={false} />}
        overlay={<FreeOutline shell={shell} />}
      />
    </div>
  );
}
