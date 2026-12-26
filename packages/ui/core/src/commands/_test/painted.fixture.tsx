/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page `painted.browser.ts` builds and loads in Chromium (by hand, `test:browser`): two buttons whose command holds
// the thread, each shown as working from its run (`activity`), one manager with the page's paint and one without.

import { derive, State } from '@molstar/core/reactive';
import { render } from '../../dom/index.js';
import { pagePainted } from '../../dom/painted.js';
import { CommandManager } from '../manager.js';

/** The longest from an input to the paint after it (ms, Event Timing); 0: under the least it tells (16). */
let longest = 0;
new PerformanceObserver((list) => {
  for (const e of list.getEntries()) longest = Math.max(longest, e.duration);
}).observe({ type: 'event', durationThreshold: 16 } as PerformanceObserverInit);

let ran = 0;
function button(id: string, painted?: () => Promise<void> | undefined) {
  const manager = new CommandManager<object>({
    context: new State<object>({}).asReadonly,
    ...(painted ? { painted } : {}),
  });
  const hold = (ms: number) => {
    const end = performance.now() + ms;
    while (performance.now() < end);
    ran++;
    return {};
  };
  manager.register([{ id: 'hold', title: 'Hold', category: 'Test', run: () => hold(1000) }]);
  const run = manager.activity({ command: 'hold' });
  return (
    <button id={id} onClick={() => manager.press('hold')}>
      {derive(run, (r) => (r ? 'Working' : 'Hold'))}
    </button>
  );
}

render(
  () => (
    <>
      {button('waits', pagePainted)}
      {button('holds')}
    </>
  ),
  document.body,
);

const fixture = {
  ready: () => !!document.querySelector('#holds'),
  reset: () => void ([ran, longest] = [0, 0]),
  ran: () => ran,
  longest: () => longest,
};
declare global {
  interface Window {
    painted: typeof fixture;
  }
}
window.painted = fixture;
