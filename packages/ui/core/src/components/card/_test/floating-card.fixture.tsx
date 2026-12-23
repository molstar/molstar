/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page `floating-card.browser.ts` builds and loads in Chromium (by hand, `test:browser`): a card at each place over
// a box with no shell and no stage, with a short and a long body.

import '../../../styles/base.js';
import { render } from '../../../dom/index.js';
import { adoptStyles } from '../../../styles/registry.js';
import { type CardAt, FloatingCard } from '../floating-card.js';

const places: CardAt[] = ['top-left', 'top-right', 'bottom-left', 'bottom-right', 'center'];
const long = Array.from({ length: 80 }, () => 'A body that wraps and scrolls.').join(' ');

adoptStyles(document);
const container = document.createElement('div');
container.className = 'msui-root';
document.body.append(container);
render(
  () =>
    places.flatMap((at) =>
      [false, true].map((l) => (
        <div
          id={`${at}-${l ? 'long' : 'short'}`}
          style="position: relative; width: 600px; height: 200px; margin: 0 0 8px;"
        >
          <FloatingCard
            at={at}
            title="A title that is long enough to reach the buttons, and past them by a lot of words"
            onClose={() => {}}
            footer={<span>1 / 3</span>}
          >
            {l ? long : 'Short.'}
          </FloatingCard>
        </div>
      )),
    ) as never,
  container,
);
