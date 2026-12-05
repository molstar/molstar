/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Heading, Note, page, story, ThemePair } from '../../../_stories/support.js';
import { InlineHtml } from '../inline-html.js';

const meta: Meta = { title: 'Components/Inline HTML' };
export default meta;

/** Label lines as the engine writes them (`html`), then what is never made into markup. */
const engine = [
  '<b>ALA 23</b> | A | 1cbs',
  '<small>[ALA]</small> <b>23</b> · C<sub>α</sub>',
  '<b>Fe</b><sup>3+</sup> <small>HEM 201 | A</small>',
  'Distance <b>3.42 Å</b><br><small>N of ARG 111 · O1 of REA 200</small>',
  '<i>Homo sapiens</i> · <small>model 1 of 20</small>',
];
const unsafe = [
  '<b onclick="alert(1)" style="color:red">bold, its attributes dropped</b>',
  '<script>alert(1)</script> shown as text',
  '<img src=x onerror="alert(2)"> an image as text',
  '&lt;b&gt;escaped, not bold&lt;/b&gt; &amp; Fe&#x00B2;',
  '<b>left open to the end',
  'A‮right to left‬ left as text',
];

const line =
  'padding: var(--msui-space-1) var(--msui-inset); border-radius: var(--msui-radius-md); background: var(--msui-surface); color: var(--msui-text); font-size: var(--msui-text-sm); line-height: var(--msui-leading-sm);';

/**
 * A label line in `html` (interaction, Label lines): bold, italic, sub- and superscript, small and a line break become
 * elements; attributes are dropped; any other tag is text; entities are characters; never `innerHTML`. The engine's
 * lines, then what is never markup. Light and dark.
 */
export const LabelLines: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <ThemePair>
          {() => (
            <div style="display: grid; gap: var(--msui-space-1); width: 360px;">
              <Heading>The engine's label lines</Heading>
              {engine.map((s) => (
                <div style={line}>
                  <InlineHtml source={s} />
                </div>
              ))}
              <Heading>Never markup</Heading>
              {unsafe.map((s) => (
                <div style={line}>
                  <InlineHtml source={s} />
                </div>
              ))}
              <Note>Each line is DOM nodes made from an allowlist; nothing in it runs or loads.</Note>
            </div>
          )}
        </ThemePair>
      </div>
    )),
};
