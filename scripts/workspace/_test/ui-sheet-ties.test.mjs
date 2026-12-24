/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { elementsOf, rulesOf, sheetTies, tiesOf, unexplained } from '../ui-sheet-ties.mjs';

const layer = (css) => `@layer c { ${css} }`;

/** The ties of two sheets, `a`'s and `b`'s, over these sources (an import of `./x.css.js` gives `{ p: 'x-p' }`). */
function ties(a, b, tsx = '') {
  const rules = [...rulesOf('a', layer(a)), ...rulesOf('b', layer(b))];
  const classes = (s) => {
    const sheet = /(\w+)\.css\.js$/.exec(s)[1];
    return { p: `${sheet}-p`, q: `${sheet}-q` };
  };
  const text = `import { classes as a } from './a.css.js'; import { classes as b } from './b.css.js';\n${tsx}`;
  const files = tsx ? [{ file: 'x.tsx', text, sheetOf: classes }] : [];
  return tiesOf(rules, elementsOf(files)).map((t) => `${t.a} | ${t.b} | ${t.properties.join()}`);
}

const Part = 'function Part(props) { return <div class={props.class ? `${a.p} ${props.class}` : a.p} />; }\n';

describe('the ties between two sheets', () => {
  it('a sheet that styles another part’s class ties with it at one specificity', () => {
    const host = '.b-p { & > :where(.a-p) { --level: 1; } }';
    expect(ties('.a-p { --level: 0; }', host)).toEqual(['a .a-p | b .b-p > :where(.a-p) | --level']);
    expect(ties(':where(.a-p) { --level: 0; }', host)).toEqual([]);
    expect(ties('.a-p { --level: 1; }', host)).toEqual([]);
    expect(ties('.a-p { --level: 0; }', '.b-p > .a-p { --level: 1; }')).toEqual([]);
  });

  it('two sheets’ classes on one element, there or passed on to a component', () => {
    const [x, y] = ['.a-p { padding: 0; }', '.b-p { padding-left: 1px; }'];
    const tie = ['a .a-p | b .b-p | padding-left'];
    expect(ties(x, y, 'function F() { return <i class={`${a.p} ${b.p}`} />; }')).toEqual(tie);
    expect(ties(x, y, `${Part}function F() { return <Part class={b.p} />; }`)).toEqual(tie);
    expect(ties(x, y, `${Part}function F() { return <Part><i class={b.p} /></Part>; }`)).toEqual([]);
  });

  it('a rule for whatever is put in a place, against a part’s outermost element', () => {
    const [x, y] = ['.a-p { flex: none; }', '.b-p > * { flex: 1; }'];
    const place = (child) => `${Part}function F(props) { return <div class={b.p}>${child}</div>; }`;
    const tie = ['a .a-p | b .b-p > * | flex-grow,flex-shrink,flex-basis'];
    expect(ties(x, y, place('{props.children}'))).toEqual(tie);
    expect(ties(x, y, place('<Part />'))).toEqual(tie);
    expect(ties(x, y, place('<i />'))).toEqual([]);
    expect(ties(x, ':where(.b-p) > * { flex: 1; }', place('<Part />'))).toEqual([]);
  });

  it('a layer decides before specificity, and what one rule refuses is no tie', () => {
    const rules = [
      ...rulesOf('a', '@layer c { .a-p { top: 0; } }'),
      ...rulesOf('b', '@layer d { .b-p > .a-p, .a-p { top: 1px; } }'),
    ];
    expect(tiesOf(rules)).toEqual([]);
    expect(ties('.a-p:disabled { top: 0; }', '.a-p.b-p:where(:not(:disabled)) { top: 1px; }')).toEqual([]);
  });

  it('a pair said to be apart is no error; one that explains nothing is', () => {
    const of = [{ a: 'x.module.css .p *', b: 'y.module.css .q', properties: ['top'] }];
    const apart = { place: '.p', sheets: ['y'], why: '' };
    expect(unexplained(of, [apart])).toEqual({ ties: [], stale: [] });
    expect(unexplained(of, [{ ...apart, place: '.r' }])).toEqual({ ties: of, stale: [{ ...apart, place: '.r' }] });
  });

  it('no two sheets of the library, nor of the viewer built on it, tie', () => {
    expect(unexplained(sheetTies())).toEqual({ ties: [], stale: [] });
  });
});
