/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page `read-whole.browser.ts` builds and loads in Chromium (by hand, `test:browser`): a log in a narrow panel, and
// a status line in a line that clips and never wraps, as a stage's.

import '../../styles/base.js';
import { installTooltips } from '../../components/tooltip/tooltip.js';
import { flush, onCleanup, render } from '../../dom/index.js';
import { StatusLine } from '../../status/status-line.js';
import { StatusModel } from '../../status/status-model.js';
import { adoptStyles } from '../../styles/registry.js';
import { LogView } from '../log-view.js';

const status = new StatusModel({ fadeMs: 600_000 });
const { log } = status;
const tasks: string[] = [];
for (let i = 0; i < 40; i++) log.write({ text: `Read note ${i}`, detail: `${i} ms` });
log.write({
  text: 'The notes could not be read',
  kind: 'error',
  code: 'notes.read',
  detail: 'line 14 has no title, and the archive it names (https://notes.example/archive/2026/12/a-long-name) is gone',
  action: { label: 'Retry', command: 'notes.read' },
});
log.flush();

adoptStyles(document);
const container = document.createElement('div');
container.className = 'msui-root';
document.body.append(container);
render(
  () => (
    <div ref={(el: HTMLElement) => onCleanup(installTooltips(el))} style="display: flex; gap: 24px; padding: 16px;">
      <div id="log" class="msui-surface" style="display: flex; flex-direction: column; width: 320px; height: 320px;">
        <LogView log={log} onAction={() => {}} />
      </div>
      <div style="display: flex; align-items: end; height: 320px;">
        <div id="line" style="max-width: 300px; min-width: 0; overflow: clip; white-space: nowrap;">
          <StatusLine status={status} onOpenLog={() => {}} onTask={(id) => tasks.push(id)} />
        </div>
      </div>
    </div>
  ),
  container,
);
flush();

declare global {
  interface Window {
    readWhole: typeof readWhole;
  }
}

const readWhole = { status, log, tasks };
window.readWhole = readWhole;
