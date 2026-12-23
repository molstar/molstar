/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page `scroll-area.browser.ts` builds and loads in Chromium (by hand, `test:browser`): what scrolls, one at a time
// (`window.show`), each with more than fits and words that reach its end.

import '../../../styles/base.js';
import { State } from '@molstar/core/reactive';
import { flush, render } from '../../../dom/index.js';
import { adoptStyles } from '../../../styles/registry.js';
import { openMenu } from '../../context-menu/context-menu.js';
import { Legend } from '../../legend/legend.js';
import { Markdown } from '../../markdown/markdown.js';
import { Popover } from '../../popover/popover.js';
import { ScrollArea } from '../scroll-area.js';
import { MenuPopover } from '../../select/select.js';

adoptStyles(document);
const container = document.createElement('div');
container.className = 'msui-root';
container.style.cssText = 'font-size: 12px; line-height: 16px; padding: 8px; height: 1000px;';
document.body.append(container);
const anchor = document.createElement('button');
anchor.textContent = 'from';
container.append(anchor);
const host = document.createElement('div');
container.append(host);

const Words = Array.from(
  { length: 40 },
  (_, i) => `Row ${i} with words that wrap to the very end of the box it has been given`,
);
const Views = {
  popover: () => (
    <Popover anchor={anchor} onClose={() => {}} aria-label="Settings">
      {Words.map((w) => (
        <div style="padding-inline: var(--msui-inner); overflow-wrap: anywhere">{w}</div>
      ))}
    </Popover>
  ),
  'menu popover': () => (
    <MenuPopover anchor={anchor} onClose={() => {}}>
      {Words.map((w) => (
        <button type="button" role="menuitem" style="padding-inline: var(--msui-inner)">
          {w}
        </button>
      ))}
    </MenuPopover>
  ),
  legend: () => (
    <div style="height: 120px; width: 200px">
      <Legend
        title="Kinds"
        items={Words.map((label, i) => ({ id: `${i}`, label, color: '#000' }))}
        selected={new State<string | undefined>(undefined)}
        select={() => {}}
      />
    </div>
  ),
  wide: () => (
    <div id="wide" style="width: 200px; height: 60px; display: grid">
      <ScrollArea axis="both">
        <div style="width: 800px; height: 400px">wide</div>
      </ScrollArea>
    </div>
  ),
  text: () => (
    <div style="width: 200px">
      <Markdown
        source={`\`\`\`\n${Words[0]}\n\`\`\`\n\n| A name | Another |\n| --- | --- |\n| ${Words[1].replaceAll(' ', '&nbsp;')} | ${Words[2].replaceAll(' ', '&nbsp;')} |`}
      />
    </div>
  ),
};
export type Scrolled = keyof typeof Views | 'menu';

let dispose = () => {};
(window as unknown as { show(what: Scrolled, dir: 'ltr' | 'rtl'): void }).show = (what, dir) => {
  dispose();
  document.documentElement.dir = dir;
  if (what === 'menu') {
    const close = openMenu(
      { x: 60, y: 60 },
      Words.map((label, i) => ({ id: `${i}`, label, run: () => {} })),
      { title: 'A thing', root: container },
    );
    dispose = () => close();
  } else dispose = render(Views[what], host);
  flush();
};
