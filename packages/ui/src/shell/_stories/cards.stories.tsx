/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story, ThemePair } from '../../_stories/support.js';
import { CardsShell } from './cards.js';

const meta: Meta = { title: 'Shell/Cards', parameters: { layout: 'fullscreen' } };
export default meta;

const frame = 'padding: var(--msui-space-5); display: grid; gap: var(--msui-space-3);';

/**
 * Back in a card's title bar (shell §3.6): Snapshots › Open the step › Canvas settings. Each card opened from another
 * shows Back (‹) before its title, named "Back to …" in its tooltip; a press on it or Alt+← anywhere in the card returns
 * to the card it came from, one step at a time; ✕ or Escape closes the cards. Light and dark.
 */
export const BackToTheCard: StoryObj = {
  render: () =>
    story(() => (
      <div style={frame}>
        <ThemePair>
          {() => (
            <div style="width: 640px;">
              <CardsShell
                height="440px"
                setup={(s) => {
                  s.show('snapshots');
                  s.show('step');
                  s.show('canvas');
                }}
              />
            </div>
          )}
        </ThemePair>
      </div>
    )),
};

/**
 * A reactive view title (shell §2.1): the step's card is titled by the step's name, a state it follows in place. Type
 * in Name: the title changes as you type, with nothing else redrawn; empty, it says "Untitled step". Back is there too
 * (the card came from Snapshots). Light and dark.
 */
export const ReactiveTitle: StoryObj = {
  render: () =>
    story(() => (
      <div style={frame}>
        <ThemePair>
          {() => (
            <div style="width: 640px;">
              <CardsShell
                height="440px"
                setup={(s) => {
                  s.show('snapshots');
                  s.show('step');
                }}
              />
            </div>
          )}
        </ThemePair>
      </div>
    )),
};
