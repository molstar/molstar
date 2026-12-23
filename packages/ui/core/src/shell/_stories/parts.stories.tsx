/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Note, page, story } from '../../_stories/support.js';
import { Button } from '../../components/button/button.js';
import { ViewStack } from '../../components/view/blocks.js';
import { domView } from '../../dom/index.js';
import { isFolded } from '../folds.js';
import { findView } from '../layout.js';
import type { Refusal } from '../move-rules.js';
import { refusalWords } from '../shell-labels.js';
import { ShellModel, type ShellViewContext, type ShellViewDef } from '../shell-model.js';
import type { ShellPart } from '../shell-part.js';
import { ShellView } from '../shell-view.js';
import { windows } from '../parts/windows.js';

/**
 * A shell of the parts an app takes (shell §2.2): what is not given is neither drawn nor loaded, and what it would do is
 * answered in words.
 */
const meta: Meta = { title: 'Shell/Parts', excludeStories: ['PartsDemo'], parameters: { layout: 'fullscreen' } };
export default meta;

const P = { by: 'person' } as const;

const view = (id: string, title: string, home: string): ShellViewDef => ({
  id,
  title,
  icon: 'file',
  home,
  moves: true,
  render: domView<ShellViewContext>(() => <ViewStack>{title}</ViewStack>),
});

/** Where a view is, in words. */
function whereIs(s: ShellModel, ref: string): string {
  const place = findView(s.layout.value, ref);
  if (!place || !s.shows(ref)) return 'closed';
  if (place.window) return 'in a window';
  const at = `docked at the ${place.group.id}`;
  return isFolded(s.layout.value, place.group.id) ? `${at}, folded` : at;
}

export function PartsDemo(props: { parts: readonly ShellPart[]; setup?: (s: ShellModel) => void }) {
  const shell = new ShellModel({ parts: props.parts });
  shell.registerViews([
    view('files', 'Files', 'left'),
    view('notes', 'Notes', 'right'),
    view('guide', 'Guide', 'float'),
  ]);
  props.setup?.(shell);
  const said = new State('');
  const ask = (fn: () => Refusal | void) => () => {
    const no = fn();
    said.set(no ? (refusalWords(shell.labels, no, 'Notes') ?? '') : '');
  };
  const where = (
    <ul>
      {[...shell.views.value.values()].map((d) => (
        <li data-where={d.id}>
          {d.title}: {derive(shell.layout, () => whereIs(shell, d.id))}
        </li>
      ))}
    </ul>
  );
  return (
    <div style={page}>
      <Note>The same views and the same buttons, whatever the shell has.</Note>
      <div style="display: flex; flex-wrap: wrap; gap: 8px;">
        <Button size="sm" onClick={ask(() => shell.show('notes', P))}>
          Show Notes
        </Button>
        <Button size="sm" onClick={ask(() => shell.float('notes', undefined, P))}>
          Pop out Notes
        </Button>
        <Button size="sm" onClick={ask(() => shell.show('guide', P))}>
          Show Guide
        </Button>
        <Button size="sm" onClick={ask(() => shell.toggleFold('left', P))}>
          Fold the left
        </Button>
        <Button size="sm" onClick={ask(() => void shell.undoLayout(P))}>
          Undo
        </Button>
      </div>
      <p data-said="" role="status">
        {said}
      </p>
      <div style="height: 440px; border: 1px solid var(--msui-line);">
        <ShellView shell={shell} main={() => <div style="padding: 12px 24px;">{where}</div>} />
      </div>
    </div>
  );
}

/**
 * The core alone: docked views at both sides, each column folded to its edge; Guide, whose home is a window, opens at the
 * right; a window is refused in words.
 */
export const CoreAlone: StoryObj = { render: () => story(() => <PartsDemo parts={[]} />) };

/** The core and windows: Notes pops out, Guide opens in a window. */
export const CoreAndWindows: StoryObj = { render: () => story(() => <PartsDemo parts={[windows()]} />) };
