/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Note, page, story, ThemePair } from '../../_stories/support.js';
import { openMenuAbove, openMenuBelow } from '../../components/context-menu/context-menu.js';
import { SelectionBar } from '../selection-bar.js';
import { SelectionSummary } from '../selection-summary.js';
import { SelectionBench } from './selection-bench.js';

/**
 * The selection bar (status §2) over a stand-in list sharing one selection (`ListSelection`: click, Shift, Mod, Mod+A,
 * Escape). Its actions are commands of a real `CommandManager`, their keys run through its keymap (`handleKey`): ⌥C
 * Compare (exactly two), ⌫ Remove (no folder). Neutral stand-ins: files and folders.
 */
const meta: Meta = { title: 'Status/Selection bar' };
export default meta;

/** The default words ("2 items"), a press focuses, ✕ clears; Compare greyed with its reason until two are picked. */
export const Default: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>
          Click a row, Shift+click (a range), Cmd/Ctrl+click (toggle), Cmd/Ctrl+A, Escape. Focus the list: ⌥C compares,
          ⌫ removes (each greyed with its reason in the bar while it cannot run). Nothing selected: no bar; its ✕ by
          keyboard gives the focus back to the list.
        </Note>
        <ThemePair children={() => <SelectionBench />} />
      </div>
    )),
};

/** The app's words for a mixed set, and a Narrow to per kind with its count (two files and two folders to start). */
export const MixedKinds: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>
          Starts at "4 selected: 2 files, 2 folders" (docs/ to source/): Narrow to files or folders. Click and
          Shift+click for another set.
        </Note>
        <ThemePair children={() => <SelectionBench words narrow selected={['docs', 'readme', 'notes', 'source']} />} />
      </div>
    )),
};

/**
 * One line on a narrow slot, no actions: the words cut (whole on hover), the buttons never; ⋯ opens the selection's
 * menu. (A bar with actions drops their words before its words cut: status §2.)
 */
export const Narrow: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <ThemePair
          children={() => (
            <div style="width: 220px; display: flex; overflow: hidden;">
              <SelectionBar
                count={new State(12)}
                label={new State('12 selected: 7 files, 5 folders')}
                clear={() => {}}
                focus={() => {}}
                onMore={(anchor, { side, keyboard }) =>
                  (side === 'above' ? openMenuAbove : openMenuBelow)(
                    anchor.parentElement ?? anchor,
                    anchor,
                    [
                      { id: 'copy', label: 'Copy the names', run: () => {} },
                      { id: 'invert', label: 'Invert the selection', run: () => {} },
                    ],
                    undefined,
                    { pointer: !keyboard },
                  )
                }
              />
            </div>
          )}
        />
      </div>
    )),
};

/**
 * The summary alone (`SelectionSummary`, status §2): the bar's content with no surface of its own, in a host whose
 * buttons are 28 px high (a toolbar line's), its words cut in their middle (their count and their end kept).
 *
 * Try: drag the host's width; hover the cut words.
 *
 * What should happen: no surface but the host's; the words, ✕ and ⋯ 28 px high. Narrowing, the words cut in their
 * middle ("40,000 items in…of folder B", narrower "40,000 ite… folder B", then "40,000…r B"), the count whole while it
 * fits, every cut with its "…", the ✕ and ⋯ never cut; hovering the cut words shows them whole after what a press does.
 */
export const Summary: StoryObj = {
  render: () =>
    story(() => {
      const width = new State(300);
      return (
        <div style={page}>
          <div style="display: flex; align-items: center; gap: var(--msui-space-2);">
            <label style="display: flex; align-items: center; gap: var(--msui-space-2);">
              Host width
              <input
                type="range"
                min="120"
                max="520"
                value="300"
                onInput={(e) => width.set(Number((e.currentTarget as HTMLInputElement).value))}
              />
            </label>
            {/* the value shown beside the slider, outside its label (its name stays "Host width" as it moves) */}
            <output aria-hidden="true">{derive(width, (w) => `${w} px`)}</output>
          </div>
          <ThemePair
            children={() => (
              <div style="--msui-button-height: 28px;">
                <div
                  style={{
                    display: 'flex',
                    width: derive(width, (w) => `${w}px`),
                    padding: '4px',
                    borderRadius: 'var(--msui-radius-lg)',
                    background: 'var(--msui-surface-raised)',
                  }}
                >
                  <SelectionSummary
                    count={new State(40_000)}
                    label={new State('40,000 items in the archive of folder B')}
                    cut="middle"
                    clear={() => {}}
                    focus={() => {}}
                    onMore={(anchor, { side, keyboard }) =>
                      (side === 'above' ? openMenuAbove : openMenuBelow)(
                        anchor.parentElement ?? anchor,
                        anchor,
                        [
                          { id: 'copy', label: 'Copy the names', run: () => {} },
                          { id: 'invert', label: 'Invert the selection', run: () => {} },
                        ],
                        undefined,
                        { pointer: !keyboard },
                      )
                    }
                  />
                </div>
              </div>
            )}
          />
        </div>
      );
    }),
};
