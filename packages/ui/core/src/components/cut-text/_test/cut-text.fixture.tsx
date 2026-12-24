/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page `cut-text.browser.ts` builds and loads in Chromium (by hand, `test:browser`): the test makes each box
// (`window.show`), a cut text or a line of a name and what trails it, above the same words written out as expected.

import '../../../styles/base.js';
import { flush, onCleanup, render } from '../../../dom/index.js';
import { adoptStyles } from '../../../styles/registry.js';
import { Expandable } from '../../expandable/expandable.js';
import { Toolbar } from '../../toolbar/toolbar.js';
import { installTooltips } from '../../tooltip/tooltip.js';
import { CutMiddle } from '../cut-middle.js';
import { CutLine, CutText } from '../cut-text.js';

adoptStyles(document);
const container = document.createElement('div');
container.className = 'msui-root';
container.style.cssText = 'font-size: 12px; line-height: 16px; padding: 8px;';
document.body.append(container);

export interface Shown {
  readonly name: string;
  readonly trails?: string;
  /** Kept whole or gone: an element, not text to cut. */
  readonly kind?: string;
  readonly width: number;
  /** What is expected to be drawn: the name, then what trails it. */
  readonly drawn: readonly [string, string?];
  readonly dir?: 'rtl';
}

let dispose = () => {};
// a clipped box is drawn from a whole pixel; the last box has room for its last letter's edge
const clip = 'overflow: hidden; flex: none; padding-inline-end: 2px; margin-inline-end: -2px';
const muted = 'color: rgb(120, 120, 120)';
(window as unknown as { show(s: Shown): void }).show = (s) => {
  dispose();
  const box = `width: ${s.width}px; margin-bottom: 8px`;
  const end = render(
    () => (
      <>
        <div id="cut" style={box} dir={s.dir}>
          {s.trails === undefined && s.kind === undefined ? (
            <CutText text={s.name} />
          ) : (
            <CutLine>
              <CutText text={s.name} part />
              {s.kind === undefined ? (
                <CutText text={s.trails} trails part style={muted} />
              ) : (
                <span style={muted}>{s.kind}</span>
              )}
            </CutLine>
          )}
        </div>
        <div id="expected" style={`${box}; display: flex; gap: 4px; white-space: nowrap; overflow: hidden`} dir={s.dir}>
          <span style={s.drawn[0] === s.name && (s.trails ?? s.kind) ? 'overflow: hidden' : clip}>{s.drawn[0]}</span>
          {s.drawn[1] ? <span style={s.kind === undefined ? `${clip}; ${muted}` : muted}>{s.drawn[1]}</span> : null}
        </div>
      </>
    ),
    container,
  );
  flush();
  dispose = end;
};

/** A name cut at its end and in its middle, one box each (what a font that comes late moves). */
(window as unknown as { both(name: string, width: number): void }).both = (name, width) => {
  dispose();
  const box = `width: ${width}px; margin-bottom: 8px`;
  const end = render(
    () => (
      <>
        <div id="end" style={box}>
          <CutText text={name} />
        </div>
        <div id="middle" style={box}>
          <CutMiddle text={name} />
        </div>
      </>
    ),
    container,
  );
  flush();
  dispose = end;
};

/** A section's header with a count that fits, in all three looks. */
(window as unknown as { headers(width: number): void }).headers = (width) => {
  dispose();
  const end = render(
    () => (
      <div id="headers" style={`width: ${width}px`}>
        {(['well', 'flat', 'concise'] as const).map((variant) => (
          <Expandable title="Color" trailing="3" variant={variant}>
            {() => null}
          </Expandable>
        ))}
      </div>
    ),
    container,
  );
  flush();
  dispose = end;
};

/** A toolbar's button with a long caption. */
(window as unknown as { caption(): void }).caption = () => {
  dispose();
  const caption = 'Allow once: first.example.org, second.example.org, third.example.org';
  const end = render(
    () => (
      <div id="caption">
        <Toolbar groups={[{ id: 'g', items: [{ id: 'a', icon: 'check', label: 'Allow', caption, run() {} }] }]} />
      </div>
    ),
    container,
  );
  flush();
  dispose = end;
};

/** A list of cut names under the tooltip layer. */
(window as unknown as { list(): void }).list = () => {
  dispose();
  const end = render(() => {
    onCleanup(installTooltips(container));
    return (
      <div id="list" role="listbox" style="margin: 60px 0 0 40px; width: 90px">
        {['one', 'two', 'three'].map((n) => (
          <div role="option" tabIndex={0} style="height: 24px" data-n={n}>
            <CutText text={`The chain of number ${n} here`} />
          </div>
        ))}
      </div>
    );
  }, container);
  flush();
  dispose = end;
};

/** Every sheet of the page with `from` read as `to`: a browser that lacks something, as near as a page can say it. */
(window as unknown as { lacking(from: string, to: string): number }).lacking = (from, to) => {
  let found = 0;
  for (const sheet of document.adoptedStyleSheets) {
    const text = [...sheet.cssRules].map((r) => r.cssText).join('\n');
    if (!text.includes(from)) continue;
    found++;
    sheet.replaceSync(text.replaceAll(from, to));
  }
  return found;
};
