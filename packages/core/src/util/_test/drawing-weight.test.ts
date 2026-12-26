/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { type DrawingWeight, drawingWeight } from '../drawing-weight.js';

const svg = (body: string, before = '') =>
  `${before}<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink">${body}</svg>`;
const weightOf = (text: string) => {
  const w = drawingWeight(text);
  return typeof w === 'string' ? w : w.weight;
};
const range = (n: number) => Array.from({ length: n }, (_, i) => i);

/** `levels` of ten, each naming the one below as `link` says. */
const tower = (
  levels: number,
  link: (id: string) => string,
  wrap = (id: string, s: string) => `<g id="${id}">${s}</g>`,
) =>
  range(levels)
    .map((i) => wrap(`l${i}`, i ? link(`l${i - 1}`).repeat(10) : '<path d="M0 0"/>'))
    .join('') + link(`l${levels - 1}`);

describe('drawingWeight', () => {
  it('a drawing that names nothing is its elements', () => {
    expect(weightOf(svg('<g><path d="M0 0L1 1"/><rect/></g><!-- <rect/> --><text>a &lt; b</text>'))).toBe(5);
  });

  const Towers: Record<string, string> = {
    '<use>': tower(7, (id) => `<use href="#${id}"/>`),
    '<use> by its older name': tower(7, (id) => `<use xlink:href="#${id}"/>`),
    '<use>, the name escaped': tower(7, (id) => `<use href="&#35;${id}"/>`),
    'a prefix of its own': tower(7, (id) => `<s:use xmlns:s="http://www.w3.org/2000/svg" href="#${id}"/>`),
    'a pattern': tower(
      7,
      (id) => `<rect fill="url(#${id})"/>`,
      (id, s) => `<pattern id="${id}">${s}</pattern>`,
    ),
    'a pattern by a style': tower(
      7,
      (id) => `<rect style="opacity:1;fill:/* a;b */ URL( '#${id}' )"/>`,
      (id, s) => `<pattern id="${id}">${s}</pattern>`,
    ),
    'a mask': tower(
      7,
      (id) => `<rect mask="url(#${id})"/>`,
      (id, s) => `<mask id="${id}">${s}</mask>`,
    ),
    'a marker': tower(
      7,
      (id) => `<path d="M0 0" marker-start="url(#${id})"/>`,
      (id, s) => `<marker id="${id}">${s}</marker>`,
    ),
    'a filter that draws': tower(
      7,
      (id) => `<rect filter="url(#${id})"/>`,
      (id, s) => `<filter id="${id}"><feImage href="#x${id}"/></filter><g id="x${id}">${s}</g>`,
    ),
    'a style sheet': `<style><![CDATA[${range(6)
      .map((i) => `@media all { g > .c${i}:hover { fill: url(\\23 l${i}) } }`)
      .join('')}]]></style>${range(7)
      .map((i) => `<pattern id="l${i}">${(i ? `<rect class="a c${i - 1}"/>` : '<rect/>').repeat(10)}</pattern>`)
      .join('')}<rect fill="url(#l6)"/>`,
  };
  for (const [name, body] of Object.entries(Towers))
    it(`one that multiplies itself is what it unfolds to: ${name}`, () => {
      expect(body.length).toBeLessThan(4000);
      expect(weightOf(svg(body))).toBeGreaterThan(1e6);
    });

  // each hides a rule from who reads the sheet less than a browser does
  it.each([
    'a:"/*";RULE b:"*/"',
    'a:"x\n;RULE b:""',
    'a:"\\"";RULE b:"\\""',
    'a:url("x)");RULE b:url("x)")',
    'a:url(/*);RULE b:url(*/)',
    '/* \\*/ RULE /* */',
    'a:url(x\\));RULE b:url(x)',
  ])('a rule is not hidden: %s', (sheet) => {
    const pattern = `<pattern id="p">${'<rect/>'.repeat(100)}</pattern>`;
    const rule = (text: string) => text.replace('RULE', 'fill:URL(  "#p" );').replace(/&/g, '&amp;');
    const quoted = rule(sheet).replace(/"/g, '&quot;');
    expect(weightOf(svg(`${pattern}<rect style="${quoted}"/>`))).toBeGreaterThan(200);
    expect(weightOf(svg(`<style>.a{${rule(sheet)}}</style>${pattern}<rect class="a"/>`))).toBeGreaterThan(200);
  });
  it('an address spelled by escapes is refused', () => {
    expect(weightOf(svg('<rect style="fill:u\\72l(#p)"/>'))).toBe('malformed');
    expect(weightOf(svg('', '<?xml-stylesheet href="data:text/css,"?>'))).toBe('malformed');
    expect(weightOf(svg('<style>@import "data:text/css,a{}";</style>'))).toBe('raster');
  });

  it('a fill on a group is on each thing in it; a marker on each corner', () => {
    const pattern = `<pattern id="p">${'<rect/>'.repeat(99)}</pattern>`;
    expect(weightOf(svg(`${pattern}<g fill="url(#p)">${'<path d=""/>'.repeat(1000)}</g>`))).toBeGreaterThan(1e5);
    const marker = `<marker id="p">${'<rect/>'.repeat(99)}</marker>`;
    expect(weightOf(svg(`${marker}<path marker-mid="url(#p)" d="M${'1 1 '.repeat(1000)}"/>`))).toBeGreaterThan(1e5);
  });

  it('what drawing programs write weighs little', () => {
    const illustrator = `<?xml version="1.0" encoding="utf-8"?><!DOCTYPE svg PUBLIC "a" "b" [
      <!ENTITY ns_svg "http://www.w3.org/2000/svg"> <!-- ] --> ]>`;
    const chart = `<style>.a{fill:url(#g);clip-path:url("#c")} text{font:12px x}</style>
      <defs><linearGradient id="g"><stop/><stop/></linearGradient><linearGradient id="h" href="#g"/>
      <clipPath id="c"><rect/></clipPath><filter id="f"><feGaussianBlur/><feOffset/></filter><g id="dot"><circle/></g></defs>
      <a href="#g"><text id="t">up</text></a><animate attributeName="fill" values="#fff;#abc"/>
      ${'<rect class="a" stroke="url(#h)"/><use href="#dot"/>'.repeat(1000)}<g filter="url(#f)"><rect/></g>`;
    const weight = weightOf(svg(chart, illustrator)) as number;
    expect(weight).toBeGreaterThan(5000);
    expect(weight).toBeLessThan(50_000);
  });

  it('a raster in it counts its pixels, and what it is drawn with', () => {
    const png = new Uint8Array(33);
    png.set([0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a, 0, 0, 0, 13, 0x49, 0x48, 0x44, 0x52]);
    new DataView(png.buffer).setUint32(16, 15_000);
    new DataView(png.buffer).setUint32(20, 10_000);
    const uri = `data:image/png;base64,${Buffer.from(png).toString('base64')}`;
    const held = (text: string) => drawingWeight(svg(text)) as DrawingWeight;
    expect(held(`<image href="${uri}"/>`)).toEqual({ weight: 15_003, pixels: 150_000_000 });
    expect(held(`<image href="${uri.replace(/=/g, '%3D')}"/>`).pixels).toBe(150_000_000);
    expect(held(`<rect style="background:url(${uri})"/>`).pixels).toBe(150_000_000);
    // a drawing in the drawing, with one in it
    const inner = `data:image/svg+xml,${encodeURIComponent(svg(`<image href="${uri}"/>`))}`;
    expect(held(`<image href="${inner}"/>`).pixels).toBe(150_000_000);
    expect(weightOf(svg('<image href="data:image/x,1"/>'))).toBe('raster');
  });

  it.each([
    ['circle', svg('<g id="a"><use href="#b"/></g><g id="b"><use href="#a"/></g>')],
    ['entities', svg('&b;', '<!DOCTYPE svg [<!ENTITY a "aa"><!ENTITY b "&a;&a;">]>')],
    ['entities', svg('', '<!DOCTYPE svg [<!ENTITY % a "aa"> %a;]>')],
    ['entities', svg(`<g x="${'&a;'.repeat(3000)}"/>`, `<!DOCTYPE svg [<!ENTITY a "${'a'.repeat(1000)}">]>`)],
    ['depth', svg('<g>'.repeat(5000) + '</g>'.repeat(5000))],
    ['animated-links', svg('<rect id="p"/><use><set attributeName="href" to="#p"/></use>')],
    ['encoding', svg('', '<?xml version="1.0" encoding="iso-2022-jp"?>')],
    ['malformed', svg('<g>')],
    ['malformed', '<svg a=b/>'],
    ['malformed', ''],
  ])('what cannot be read for sure is not known: %s', (problem, text) => {
    expect(drawingWeight(text)).toBe(problem);
  });
});
