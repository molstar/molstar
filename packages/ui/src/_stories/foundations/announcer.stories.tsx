/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Button } from '../../components/button/button.js';
import { AnnouncerAttribute, announce } from '../../dom/index.js';
import { state } from '../../state.js';
import { Heading, Note, story } from '../support.js';

const meta: Meta = { title: 'Foundations/Announcer' };
export default meta;

/**
 * The announcer (dom §7): one live region a politeness per document; a part says what it does not show through it. The
 * buttons say their words; below, what the regions hold (a screen reader reads them, the page hides them).
 */
export const Announcer: StoryObj = {
  render: () =>
    story(() => {
      const held = state('');
      const read = () =>
        requestAnimationFrame(() =>
          requestAnimationFrame(() =>
            held.set(
              [...document.querySelectorAll(`[${AnnouncerAttribute}]`)]
                .map((r) => `${r.getAttribute(AnnouncerAttribute)}: ${r.textContent}`)
                .join('\n'),
            ),
          ),
        );
      const say = (text: string, assertive = false) => {
        announce(text, assertive ? { politeness: 'assertive' } : undefined);
        read();
      };
      return (
        <div style="display: grid; gap: var(--msui-space-3); max-width: 480px">
          <Heading>One announcer</Heading>
          <Note>
            Polite by default, assertive by name. The same words again are said again; a part never makes its own
            region.
          </Note>
          <div style="display: flex; gap: var(--msui-space-2); flex-wrap: wrap">
            <Button onClick={() => say('998 selected')}>Say “998 selected”</Button>
            <Button onClick={() => say('Moved Files: Window')}>Say a move</Button>
            <Button onClick={() => say('Could not save the session', true)}>Say an error (assertive)</Button>
          </div>
          <pre style="margin: 0; font-size: var(--msui-text-sm)">{held}</pre>
        </div>
      );
    }),
};
