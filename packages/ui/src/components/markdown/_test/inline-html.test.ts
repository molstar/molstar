// @vitest-environment jsdom
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The safe inline-HTML parser: an allowlist of inline tags to DOM nodes, never `innerHTML`.

import { describe, expect, it, vi } from 'vitest';
import { InlineHtml, inlineHtml } from '../inline-html.js';

/** The nodes as markup, to compare (attributes would show). */
function html(source: string): string {
  const div = document.createElement('div');
  div.append(inlineHtml(source));
  return div.innerHTML;
}

describe('inlineHtml', () => {
  it('an allowlisted tag becomes its element: b, strong, i, em, sub, sup, small, br', () => {
    expect(html('<b>ALA 23</b> | A')).toBe('<b>ALA 23</b> | A');
    expect(html('C<sub>α</sub> and Fe<sup>2+</sup>')).toBe('C<sub>α</sub> and Fe<sup>2+</sup>');
    expect(html('<i>x</i><em>y</em><strong>z</strong><small>m</small>')).toBe(
      '<i>x</i><em>y</em><strong>z</strong><small>m</small>',
    );
    expect(html('one<br>two<br/>three<BR />')).toBe('one<br>two<br>three<br>');
    expect(html('<B>upper</B>')).toBe('<b>upper</b>');
  });

  it('a dropped attribute: onclick, style, href are not kept', () => {
    const div = document.createElement('div');
    div.append(inlineHtml('<b onclick="alert(1)" style="color:red">bold</b><i href="x">i</i>'));
    const b = div.querySelector('b')!;
    expect(b.attributes.length).toBe(0);
    expect(div.querySelector('i')!.attributes.length).toBe(0);
    expect(div.textContent).toBe('boldi');
  });

  it('a disallowed tag is shown as text: <script>, <img>, <a>', () => {
    const div = document.createElement('div');
    div.append(inlineHtml('<script>alert(1)</script><img src=x onerror="alert(2)"><a href="https://x">link</a>'));
    expect(div.children.length).toBe(0);
    expect(div.textContent).toBe('<script>alert(1)</script><img src=x onerror="alert(2)"><a href="https://x">link</a>');
  });

  it('nested markup nests; an unclosed tag closes at the end; a stray close is text', () => {
    expect(html('<b>bold <i>both</i> bold</b>')).toBe('<b>bold <i>both</i> bold</b>');
    expect(html('<b>open to the end')).toBe('<b>open to the end</b>');
    // Closing the outer closes what opened inside it.
    expect(html('<b>a<i>b</b>c')).toBe('<b>a<i>b</i></b>c');
    expect(html('a</i>b')).toBe('a&lt;/i&gt;b');
  });

  it('entities are the characters they name, and an escaped tag stays text', () => {
    const div = document.createElement('div');
    div.append(inlineHtml('&lt;b&gt;not bold&lt;/b&gt; &amp; Fe&#x00B2; &nbsp;'));
    expect(div.children.length).toBe(0);
    expect(div.textContent).toBe('<b>not bold</b> & Fe²  ');
  });

  it('bidi characters are left as text', () => {
    const s = 'A‮evil‬ <b>⁧x⁩</b>';
    const div = document.createElement('div');
    div.append(inlineHtml(s));
    expect(div.textContent).toBe('A‮evil‬ ⁧x⁩');
  });

  it('never sets innerHTML', () => {
    const set = vi.spyOn(Element.prototype, 'innerHTML', 'set');
    const span = InlineHtml({ source: '<b>x</b><script>y</script>', class: 'label' });
    expect(set).not.toHaveBeenCalled();
    expect(span.className).toBe('label');
    expect(span.querySelector('b')?.textContent).toBe('x');
  });

  it('<svg onload> is text', () => {
    const div = document.createElement('div');
    div.append(inlineHtml('<svg onload="alert(1)"><b>x</b></svg>'));
    expect(div.querySelector('svg')).toBeNull();
    expect(div.innerHTML).toBe('&lt;svg onload="alert(1)"&gt;<b>x</b>&lt;/svg&gt;');
  });

  it('<a href="javascript:"> is text, no link', () => {
    const div = document.createElement('div');
    div.append(inlineHtml('<a href="javascript:alert(1)">go</a>'));
    expect(div.querySelector('a')).toBeNull();
    expect(div.textContent).toBe('<a href="javascript:alert(1)">go</a>');
  });

  it('<style> is text, styling nothing', () => {
    expect(html('<style>b{color:red}</style>')).toBe('&lt;style&gt;b{color:red}&lt;/style&gt;');
  });

  it('a malformed <b and < b> are text', () => {
    expect(html('a <b bold')).toBe('a &lt;b bold');
    expect(html('a < b> c')).toBe('a &lt; b&gt; c');
    expect(html('<b<i>x</i>')).toBe('&lt;b<i>x</i>');
  });

  it('nesting past 16 is text; a deep line stays linear', () => {
    const deep = `${'<b>'.repeat(20)}x${'</b>'.repeat(20)}`;
    const div = document.createElement('div');
    div.append(inlineHtml(deep));
    expect(div.querySelectorAll('b').length).toBe(16);
    expect(div.textContent).toBe(`${'<b>'.repeat(4)}x${'</b>'.repeat(4)}`);
    // Many stray closes, then opens past the cap: each tag read once (no scan of the stack for a close with none open).
    const box = document.createElement('div');
    box.append(inlineHtml('</i>'.repeat(5000) + '<i>'.repeat(5000)));
    expect(box.querySelectorAll('i').length).toBe(16);
  });
});
