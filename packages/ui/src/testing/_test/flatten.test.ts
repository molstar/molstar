/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { flattenSheet } from '../flatten.js';

const squash = (css: string) => css.replace(/\s+/g, ' ').trim();

describe('flattenSheet', () => {
  it('writes a nested rule with `&` as its parent’s selector', () => {
    expect(squash(flattenSheet('.a { color: red; &:hover { color: blue; } & .b { top: 0; } }'))).toBe(
      '.a {color: red;} .a:hover {color: blue;} .a .b {top: 0;}',
    );
  });

  it('writes a nested selector that does not begin with `&`, `&` anywhere in it', () => {
    expect(squash(flattenSheet('.a { [data-x] > & { top: 0; } .c:hover & { left: 0; } }'))).toBe(
      '[data-x] > .a {top: 0;} .c:hover .a {left: 0;}',
    );
  });

  it('writes a nested selector without `&` as a descendant, and a leading combinator as its own', () => {
    expect(squash(flattenSheet('.a { .b { top: 0; } > .c { left: 0; } }'))).toBe('.a .b {top: 0;} .a > .c {left: 0;}');
  });

  it('crosses the selector lists, splitting at the commas outside parentheses and strings', () => {
    expect(squash(flattenSheet('.a, .b { :is(.c, .d) & { top: 0; } &[title="x,y"] { left: 0; } }'))).toBe(
      ':is(.c, .d) :is(.a, .b) {top: 0;} :is(.a, .b)[title="x,y"] {left: 0;}',
    );
  });

  it('wraps a complex parent in `:is()` where `&` does not begin the selector, so an ancestor may be the parent’s own', () => {
    expect(squash(flattenSheet('.p .a { .c & { top: 0; } &:hover { left: 0; } .d &, .e & > i { right: 0; } }'))).toBe(
      '.c :is(.p .a) {top: 0;} .p .a:hover {left: 0;} .d :is(.p .a), .e :is(.p .a) > i {right: 0;}',
    );
  });

  it('resolves nesting several levels deep', () => {
    expect(squash(flattenSheet('.a { .b { .c & { top: 0; } } }'))).toBe('.c :is(.a .b) {top: 0;}');
  });

  it('unwraps layers, whose rules jsdom does not apply, and drops a layer-order statement', () => {
    expect(
      squash(flattenSheet('@layer x, y; @layer x { .a { top: 0; & .b { left: 0; } } } @layer y { .c { top: 1; } }')),
    ).toBe('.a {top: 0;} .a .b {left: 0;} .c {top: 1;}');
  });

  it('keeps an at-rule around the rules it holds, and a nested one around the rule it sits in', () => {
    expect(
      squash(
        flattenSheet(
          '@media (min-width: 1px) { .a { top: 0; } } .b { top: 1; @media (hover: hover) { top: 2; &:hover { top: 3; } } }',
        ),
      ),
    ).toBe(
      '@media (min-width: 1px) { .a {top: 0;} } .b {top: 1;} @media (hover: hover) { .b {top: 2;} .b:hover {top: 3;} }',
    );
  });

  it('leaves keyframes and their steps as they are', () => {
    expect(squash(flattenSheet('@layer x { @keyframes k { 0% { top: 0; } 20%, 100% { top: 1; } } }'))).toBe(
      '@keyframes k {0% {top: 0;} 20%, 100% {top: 1;}}',
    );
  });

  it('is not misled by a comment, a brace in a string', () => {
    expect(squash(flattenSheet('.a { /* a { b } */ content: "{"; & .b { top: 0; } left: 1; }'))).toBe(
      '.a {content: "{"; left: 1;} .a .b {top: 0;}',
    );
  });

  it('does not take a comment marker inside a string for a comment', () => {
    expect(squash(flattenSheet('.a { content: "/*"; & .b { top: 0; } } /* x */ .c { left: 0; }'))).toBe(
      '.a {content: "/*";} .a .b {top: 0;} .c {left: 0;}',
    );
  });

  it('writes a later `&` as the element the parent matches, only a leading one as the parent itself', () => {
    expect(squash(flattenSheet('.p .a { & + & { top: 0; } }'))).toBe('.p .a + :is(.p .a) {top: 0;}');
    expect(squash(flattenSheet('div { .x& { top: 0; } }'))).toBe('.x:is(div) {top: 0;}');
  });

  it('leaves a `&` inside a string or an attribute value alone', () => {
    expect(squash(flattenSheet('.a { &[title="&"] { top: 0; } [title="&"] { left: 0; } }'))).toBe(
      '.a[title="&"] {top: 0;} .a [title="&"] {left: 0;}',
    );
  });

  it('takes a parent list as one `:is()`, as browsers do, whatever its members’ specificities', () => {
    expect(squash(flattenSheet('.a, #b { &:hover { top: 0; } .c { left: 0; } }'))).toBe(
      ':is(.a, #b):hover {top: 0;} :is(.a, #b) .c {left: 0;}',
    );
  });

  it('keeps the declarations of a layer block nested in a rule', () => {
    expect(squash(flattenSheet('.a { @layer x { color: red; } }'))).toBe('.a {color: red;}');
  });

  it('orders the rules by the layers’ order statement, not by where they come, the unlayered rules last', () => {
    expect(
      squash(
        flattenSheet(
          '@layer low, high; .free { top: 3; } @layer high { .h { top: 2; } } @layer low { .l { top: 1; } }',
        ),
      ),
    ).toBe('.l {top: 1;} .h {top: 2;} .free {top: 3;}');
  });
});
