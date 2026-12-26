/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { itWithin } from '@molstar/test-harness/timing';
import { state } from '../../../state.js';
import { Markdown, type MarkdownHost, type MarkdownLinkHandler, type MarkdownLinkState } from '../markdown.js';

describe('Markdown', () => {
  it('renders headings, paragraphs, lists and inline marks as DOM', () => {
    const el = Markdown({ source: '### Site\nLine one\nline two\n\n- **bold** and *it*\n- `code`\n\n1. first' });
    expect(el.querySelector('h5')?.textContent).toBe('Site');
    expect(el.querySelector('p')?.textContent).toBe('Line one line two');
    expect([...el.querySelectorAll('ul li')].map((li) => li.innerHTML)).toEqual([
      '<strong>bold</strong> and <em>it</em>',
      '<code>code</code>',
    ]);
    expect(el.querySelector('ol li')?.textContent).toBe('first');
  });

  it('never parses HTML, and routes non-web links to onLink', () => {
    const links: string[] = [];
    const el = Markdown({
      source: '<img src=x onerror=alert(1)> [next](#key) [cmd](command:focus) [web](https://molstar.org)',
      onLink: (href) => links.push(href),
    });
    expect(el.querySelector('img')).toBeNull();
    expect(el.textContent).toContain('<img src=x onerror=alert(1)>');
    const [next, cmd, web] = [...el.querySelectorAll('a')];
    next.click();
    cmd.click();
    expect(links).toEqual(['#key', 'command:focus']);
    expect(cmd.getAttribute('href')).toBe('#');
    expect(web.target).toBe('_blank');
    expect(web.rel).toBe('noopener noreferrer');
  });
});

describe('button links', () => {
  it('[[label]](!cmd) is a button-styled link the host runs; [label](!cmd) is unchanged', () => {
    const calls: string[] = [];
    const host: MarkdownHost = {
      link: (href) => (href.startsWith('!') ? (e) => calls.push(`${href} ${e}`) : undefined),
    };
    const el = Markdown({
      source: 'Go\n\n[[**⏵ Play**]](!play-snapshots) [[Stop]](!stop-animation) and [plain](!next-snapshot=1)',
      host,
    });
    expect(el.textContent).not.toContain('](');
    expect(el.textContent).not.toContain('[');
    const [play, stop, plain] = [...el.querySelectorAll('a')];
    expect(play.textContent).toBe('⏵ Play');
    expect(play.querySelector('strong')).not.toBeNull();
    expect(play.className).toBe(stop.className);
    expect(play.className).not.toBe('');
    expect(plain.className).toBe('');
    play.click();
    stop.click();
    plain.click();
    expect(calls).toEqual(['!play-snapshots click', '!stop-animation click', '!next-snapshot=1 click']);
  });

  it('a button link to a non-command goes to onLink like a link', () => {
    const links: string[] = [];
    const el = Markdown({ source: '[[Go]](#key)', onLink: (h) => links.push(h) });
    el.querySelector('a')!.click();
    expect(links).toEqual(['#key']);
  });
});

describe('link destinations', () => {
  it('hold balanced parentheses (a MolScript query left unencoded), nested; unbalanced ends at the first )', () => {
    const href = '!query=(sel.grain.grain-groups%20%3Abead-test%20(%3D%20grain.label_entity_id%201))&lang=mol-script';
    const links: string[] = [];
    const el = Markdown({ source: `Compare [whale](${href}) and [b](#k) (aside).`, onLink: (h) => links.push(h) });
    expect(el.textContent).toBe('Compare whale and b (aside).');
    const [whale, b] = [...el.querySelectorAll('a')];
    whale.click();
    b.click();
    expect(links).toEqual([href, '#k']);
    expect(Markdown({ source: '[x](a(b)' }).textContent).toBe('[x](a(b)');
  });
});

describe('emphasis', () => {
  it('holds links and code: a command link in bold goes to the host', () => {
    const calls: string[] = [];
    const host: MarkdownHost = {
      link: (href) => (href.startsWith('!') ? (e) => calls.push(`${href} ${e}`) : undefined),
    };
    const el = Markdown({
      source: 'a **[tag group](!query%3Dresn%20HEM%26lang%3Dpymol)** and *[web](https://molstar.org) `x`*',
      host,
    });
    const strongLink = el.querySelector('strong a') as HTMLAnchorElement;
    expect(strongLink.textContent).toBe('tag group');
    strongLink.click();
    expect(calls).toEqual(['!query%3Dresn%20HEM%26lang%3Dpymol click']);
    expect(el.querySelector('em a')?.getAttribute('href')).toBe('https://molstar.org');
    expect(el.querySelector('em code')?.textContent).toBe('x');
    expect(el.textContent).not.toContain('](');
  });
});

describe('character references', () => {
  it('are the characters they name in text, emphasis, headings, links, tables and alt text; not in code', () => {
    const el = Markdown({
      source: [
        '## A&nbsp;title &amp; more',
        '[&#x2B05; Back to *Basic workflow*](#basic) and&nbsp;then &#8212; **&lt;b&gt;** *&quot;it&quot;*',
        '',
        '| a&nbsp;b | &#65; |',
        '|---|---|',
        '| &copy; | ![x&amp;y](img.png) |',
        '',
        '`&nbsp;` &unknownname;',
        '```',
        '&amp; stays',
        '```',
      ].join('\n'),
    });
    expect(el.querySelector('h4')?.textContent).toBe('A\u00a0title & more');
    expect(el.querySelector('a')?.textContent).toBe('\u2B05 Back to Basic workflow');
    expect(el.querySelector('a em')?.textContent).toBe('Basic workflow');
    const p = el.querySelector('p')!;
    expect(p.textContent).toContain('and\u00a0then \u2014 <b> "it"');
    // Decoded markup is text, never elements.
    expect(p.querySelector('b')).toBeNull();
    expect([...el.querySelectorAll('th, td')].map((c) => c.textContent)).toEqual(['a\u00a0b', 'A', '\u00a9', '']);
    expect(el.querySelector('img')?.alt).toBe('x&y');
    const last = el.querySelectorAll('p')[1];
    expect(last.querySelector('code')?.textContent).toBe('&nbsp;');
    expect(last.textContent).toContain('&unknownname;');
    expect(el.querySelector('pre code')?.textContent).toBe('&amp; stays');
  });
});

describe('Markdown with a host', () => {
  it('renders GFM tables with their alignment, fenced code and rules', () => {
    const el = Markdown({
      source: '| Bead | Count |\n|:--|--:|\n| **TAG** | 1 |\n| A\\|B | 2 |\n\n```\nx = 1\n```\n\n---',
    });
    expect([...el.querySelectorAll('th')].map((c) => c.textContent)).toEqual(['Bead', 'Count']);
    expect([...el.querySelectorAll('tbody tr')].map((r) => r.textContent)).toEqual(['TAG1', 'A|B2']);
    expect(el.querySelector('td strong')?.textContent).toBe('TAG');
    expect((el.querySelectorAll('td')[1] as HTMLElement).style.textAlign).toBe('right');
    expect(el.querySelector('pre code')?.textContent).toBe('x = 1');
    expect(el.querySelector('hr')).not.toBeNull();
  });

  it("needs a delimiter row with a pipe and the header's cells to start a table", () => {
    const rule = Markdown({ source: 'a | b\n---\nafter' });
    expect(rule.querySelector('table')).toBeNull();
    expect(rule.querySelector('hr')).not.toBeNull();
    const mismatched = Markdown({ source: '| a | b |\n|---|\n| 1 | 2 |' });
    expect(mismatched.querySelector('table')).toBeNull();
    const one = Markdown({ source: '| a |\n|---|\n| 1 |' });
    expect([...one.querySelectorAll('td')].map((c) => c.textContent)).toEqual(['1']);
  });

  it('sends the links the host claims to it, on click, pointer enter and leave; the rest as before', () => {
    const events: string[] = [];
    const links: string[] = [];
    const host: MarkdownHost = {
      link: (href) => (href.startsWith('!') ? (event) => events.push(`${href} ${event}`) : undefined),
    };
    const el = Markdown({
      source: '[focus](!focus-refs=a) [next](#key) [web](https://molstar.org)',
      onLink: (href) => links.push(href),
      host,
    });
    const [focus, next, web] = [...el.querySelectorAll('a')];
    focus.dispatchEvent(new Event('pointerenter'));
    focus.click();
    focus.dispatchEvent(new Event('pointerleave'));
    next.click();
    expect(events).toEqual(['!focus-refs=a enter', '!focus-refs=a click', '!focus-refs=a leave']);
    expect(links).toEqual(['#key']);
    expect(focus.getAttribute('href')).toBe('#');
    expect(web.target).toBe('_blank');
  });

  it('a host link: the focus is enter and blur leave (Enter is the click); leave once, however it goes', () => {
    const events: string[] = [];
    const el = Markdown({ source: '[pocket](!a)', host: { link: () => (event) => events.push(event) } });
    document.body.append(el);
    const a = el.querySelector('a')!;
    a.focus();
    a.dispatchEvent(new Event('pointerenter'));
    a.blur();
    a.dispatchEvent(new Event('pointerleave'));
    expect(events).toEqual(['enter', 'leave']);
    el.remove();
  });

  it('on touch a tap is the click; a link that only highlights shows it until the next press elsewhere', () => {
    const events: string[] = [];
    const hover = Object.assign((event: string) => events.push(`hover ${event}`), { hoverOnly: true });
    const el = Markdown({
      source: '[lig](!h) [site](!f)',
      host: { link: (href) => (href === '!h' ? hover : (event) => events.push(`focus ${event}`)) },
    });
    document.body.append(el);
    const [lig, site] = [...el.querySelectorAll('a')];
    const touch = (target: Element, type: string) => {
      const e = new Event(type, { bubbles: true }) as Event & { pointerType: string };
      e.pointerType = 'touch';
      target.dispatchEvent(e);
    };
    touch(site, 'pointerenter');
    touch(site, 'pointerdown');
    site.click();
    touch(lig, 'pointerdown');
    lig.click();
    expect(events).toEqual(['focus click', 'hover enter']);
    touch(document.body, 'pointerdown');
    expect(events).toEqual(['focus click', 'hover enter', 'hover leave']);
    el.remove();
  });

  it('a paragraph is one text: emphasis, code and a link go on over its lines', () => {
    const el = Markdown({ source: '*Illustration by\nIrving Geis.* A [long\nlink](https://x.org) and **two\nwords**' });
    expect(el.querySelectorAll('p').length).toBe(1);
    expect(el.querySelector('em')?.textContent).toBe('Illustration by Irving Geis.');
    expect(el.querySelector('a')?.textContent).toBe('long link');
    expect(el.querySelector('strong')?.textContent).toBe('two words');
    expect(el.textContent).not.toContain('*');
  });

  it('a line ending in two spaces or a backslash breaks, inside emphasis too', () => {
    const el = Markdown({ source: '*Geis Archive on PDB-101.  \nUsed with permission.*\\\nEnd  ' });
    expect(el.querySelector('em')?.innerHTML).toBe('Geis Archive on PDB-101.<br>Used with permission.');
    expect(el.querySelectorAll('br').length).toBe(2);
    expect(el.textContent).toBe('Geis Archive on PDB-101.Used with permission.End');
  });

  it('a star beside a space is a star: a product over two lines is no emphasis', () => {
    const el = Markdown({ source: '2 * 3 is 6\nand 4 * 5 is 20' });
    expect(el.querySelector('em')).toBeNull();
    expect(el.textContent).toBe('2 * 3 is 6 and 4 * 5 is 20');
  });

  it('a link the host marks inert or blocked is muted text with its reason, running nothing', () => {
    const links: string[] = [];
    const el = Markdown({
      source: '[the tag](#cofactor) [remove](!cmd=scene.remove)',
      onLink: (href) => links.push(href),
      host: {
        link: (href) =>
          href === '#cofactor'
            ? { state: 'inert', reason: 'No snapshot "cofactor"' }
            : { state: 'blocked', reason: '`scene.remove` is not safe for links' },
      },
    });
    expect(el.querySelector('a')).toBeNull();
    const [inert, blocked] = [...el.querySelectorAll<HTMLElement>('[data-link-state]')];
    expect(inert.textContent).toBe('the tag');
    expect(inert.dataset.linkState).toBe('inert');
    expect(inert.dataset.tip).toBe('No snapshot "cofactor"');
    expect(blocked.dataset.linkState).toBe('blocked');
    expect(blocked.getAttribute('aria-description')).toContain('not safe');
    expect(blocked.tabIndex).toBe(0);
    inert.click();
    expect(links).toEqual([]);
  });

  it('maxImageHeight bounds an image; a click or Enter shows it whole and bounds it again', () => {
    const el = Markdown({ source: '![fold](data:image/png;base64,AA)', maxImageHeight: 320 });
    const img = el.querySelector('img')!;
    expect(img.style.getPropertyValue('--md-image-max')).toBe('320px');
    expect(img.getAttribute('aria-expanded')).toBe('false');
    img.click();
    expect(img.getAttribute('aria-expanded')).toBe('true');
    img.dispatchEvent(new KeyboardEvent('keydown', { key: 'Enter' }));
    expect(img.getAttribute('aria-expanded')).toBe('false');
    expect(
      Markdown({ source: '![x](data:image/png;base64,AA)' }).querySelector('img')!.hasAttribute('data-bounded'),
    ).toBe(false);
  });

  it('resolves images through the host: a URL, a promise of one, an element; another origin only on opt-in', async () => {
    const swatch = document.createElement('span');
    let resolve!: (url: string) => void;
    const host: MarkdownHost = {
      image: (src) =>
        src === 'a.png'
          ? 'data:image/png;base64,AA'
          : src === 'b.png'
            ? new Promise<string>((r) => {
                resolve = r;
              })
            : src.startsWith('!')
              ? swatch
              : undefined,
    };
    const el = Markdown({ source: '![A](a.png) ![B](b.png) ![](!color-swatch=red) ![C](https://x.org/c.png)', host });
    const [a, b, c] = [...el.querySelectorAll('img')];
    expect(a.getAttribute('src')).toBe('data:image/png;base64,AA');
    expect(a.alt).toBe('A');
    expect(b.hidden).toBe(true);
    resolve('data:image/png;base64,BB');
    await new Promise((r) => setTimeout(r, 0));
    expect(b.getAttribute('src')).toBe('data:image/png;base64,BB');
    expect(b.hidden).toBe(false);
    expect(el.contains(swatch)).toBe(true);
    // Another origin's image is not loaded unless the host opts in: a link to it under its alt text.
    expect(c).toBeUndefined();
    const linked = [...el.querySelectorAll('a')].find((x) => x.textContent === 'C');
    expect(linked?.getAttribute('href')).toBe('https://x.org/c.png');
    const remote = Markdown({ source: '![C](https://x.org/c.png)', host, remoteImages: true });
    expect(remote.querySelector('img')?.getAttribute('src')).toBe('https://x.org/c.png');
  });

  it('an image may be a link’s words: a press is the link’s, not the image’s; not shown, its words are the link’s', () => {
    const ran: string[] = [];
    const host: MarkdownHost = { link: () => (event) => ran.push(event), image: () => undefined };
    const source =
      '[![Hook](data:image/png;base64,AA==)](!focus-refs=hook) [![Ring](https://x.org/r.png)](!focus-refs=ring) [!] [a](#b)';
    const el = Markdown({ source, host, maxImageHeight: 100 });
    const [hook, ring] = el.querySelectorAll('a');
    const img = hook.querySelector('img')!;
    expect(img.alt).toBe('Hook');
    expect(img.hasAttribute('tabindex') || img.hasAttribute('role')).toBe(false);
    img.click();
    expect(ran).toEqual(['click']);
    expect(img.hasAttribute('aria-expanded')).toBe(false);
    expect([ring.textContent, ring.querySelector('a, [tabindex]')]).toEqual(['Ring', null]);
    expect(el.textContent).toBe(' Ring [!] a');
    // no picture ends in it: a link of the words written, as before
    expect(Markdown({ source: '[![a](b)' }).querySelector('a')!.textContent).toBe('![a');
  });

  it('loads data: and same-origin images on its own; not another origin, nor a script', () => {
    const el = Markdown({
      source: '![a](a.png) ![b](/img/b.png) ![d](data:image/png;base64,AA) ![e](//evil.org/e.png) ![f](javascript:x)',
    });
    expect([...el.querySelectorAll('img')].map((i) => i.alt)).toEqual(['a', 'b', 'd']);
    expect(el.querySelector('a')).toBeNull();
    expect(el.textContent).toContain('e');
    expect(el.textContent).toContain('f');
  });

  it('an image the host cannot give is a link to it, with why; one on the web sends no referrer and loads as it is seen', async () => {
    const host: MarkdownHost = {
      image: (src) => (src.endsWith('no.png') ? Promise.reject(new Error('It is on the private network')) : undefined),
    };
    const source = '![N](https://x.org/no.png) ![C](https://x.org/c.png)';
    const el = Markdown({ source, host, remoteImages: true });
    document.body.append(el);
    await new Promise((r) => setTimeout(r, 0));
    const link = el.querySelector('a')!;
    expect(link.textContent).toBe('N');
    expect(link.href).toBe('https://x.org/no.png');
    expect(link.dataset.tip).toBe('x.org: It is on the private network');
    const [img, ...others] = [...el.querySelectorAll('img')];
    expect(others).toEqual([]);
    expect(img.referrerPolicy).toBe('no-referrer');
    expect(img.getAttribute('loading')).toBe('lazy');
    el.remove();
  });

  it("a picture's link names where it leads, whatever its words say", () => {
    const el = Markdown({ source: '![https://rcsb.org](https://evil.test/x.png)' });
    expect(el.querySelector('a')!.dataset.tip).toBe('evil.test');
  });

  it("an archive's picture that is not shown says why, with no link to lead anywhere", async () => {
    const host: MarkdownHost = { image: () => Promise.reject(new Error('It is malformed')) };
    const el = Markdown({ source: '![Fig](fig.png)', host });
    await new Promise((r) => setTimeout(r, 0));
    const said = el.querySelector<HTMLElement>('[data-tip]')!;
    expect([said.textContent, said.dataset.tip, said.localName]).toEqual(['Fig', 'It is malformed', 'span']);
  });

  it('a picture the host reads is asked for as it comes near the view, once, and ended with its text', async () => {
    const seen: { el: Element; come: () => void }[] = [];
    vi.stubGlobal(
      'IntersectionObserver',
      class {
        constructor(readonly fn: (e: { isIntersecting: boolean }[]) => void) {}
        observe(el: Element) {
          seen.push({ el, come: () => this.fn([{ isIntersecting: true }]) });
        }
        disconnect() {}
      },
    );
    const asked: string[] = [];
    const signals: AbortSignal[] = [];
    const host: MarkdownHost = {
      image: (src) => ({
        read: (signal) => {
          asked.push(src);
          signals.push(signal);
          return Promise.resolve(`data:image/png;base64,${src}`);
        },
      }),
    };
    const target = document.createElement('div');
    const end = render(() => Markdown({ source: '![A](AA) ![B](BB)', host }), target);
    expect(asked).toEqual([]);
    const [a, b] = [...target.querySelectorAll('img')];
    expect(a.dataset.pending).toBe('');
    expect(a.hidden).toBe(false);
    seen[0].come();
    seen[0].come();
    await new Promise((r) => setTimeout(r, 0));
    expect(asked).toEqual(['AA']);
    expect(a.getAttribute('src')).toBe('data:image/png;base64,AA');
    expect(a.dataset.pending).toBeUndefined();
    expect(b.getAttribute('src')).toBeNull();
    expect(signals[0].aborted).toBe(false);
    end();
    expect(signals[0].aborted).toBe(true);
    // no view to come near: read at once
    vi.unstubAllGlobals();
    Markdown({ source: '![C](CC)', host });
    expect(asked).toEqual(['AA', 'CC']);
  });

  it("shows the host's media above the text", () => {
    const audio = document.createElement('audio');
    const el = Markdown({ source: 'Listen', host: { media: state<Node | null>(audio).asReadonly } });
    expect(el.firstElementChild?.contains(audio)).toBe(true);
  });
});

describe('an address written as it is', () => {
  const links = (source: string, host?: MarkdownHost) =>
    [...Markdown({ source, host }).querySelectorAll('a')].map((a) => [a.textContent, a.getAttribute('href')]);

  it('is a link to itself, in a new tab', () => {
    expect(links('at https://a.org/x_y?b=1&c=2#d and HTTP://b.org')).toEqual([
      ['https://a.org/x_y?b=1&c=2#d', 'https://a.org/x_y?b=1&c=2#d'],
      ['HTTP://b.org', 'HTTP://b.org'],
    ]);
    const a = Markdown({ source: 'https://a.org' }).querySelector('a')!;
    expect([a.target, a.rel]).toEqual(['_blank', 'noopener noreferrer']);
  });

  it('leaves the punctuation and the bracket after it to the sentence', () => {
    const at = (source: string) => links(source)[0]?.[1];
    expect(at('see https://a.org/x.')).toBe('https://a.org/x');
    expect(at('(https://a.org/x), or')).toBe('https://a.org/x');
    expect(at('(https://a.org/x(1)).')).toBe('https://a.org/x(1)');
    expect(at('[https://a.org/x]')).toBe('https://a.org/x');
    expect(at('https://a.org/x&nbsp;')).toBe('https://a.org/x');
    expect(at('**https://a.org/x**')).toBe('https://a.org/x');
    const pointed = Markdown({ source: 'at <https://a.org/x>, or' });
    expect(pointed.textContent).toBe('at https://a.org/x, or');
  });

  it('reads the references in it', () => {
    expect(links('https://a.org/?a=1&amp;b=2')).toEqual([['https://a.org/?a=1&b=2', 'https://a.org/?a=1&b=2']]);
  });

  it('is none in code, in a link, in a word or without a host', () => {
    expect(links('`https://a.org` xhttps://a.org https:// https://...')).toEqual([]);
    expect(links('[https://a.org](https://b.org) [**https://a.org**](https://b.org)')).toEqual([
      ['https://a.org', 'https://b.org'],
      ['https://a.org', 'https://b.org'],
    ]);
    const muted = Markdown({
      source: '[https://a.org](!no)',
      host: { link: (h) => (h === '!no' ? { state: 'blocked', reason: 'no' } : undefined) },
    });
    expect(muted.querySelector('a')).toBeNull();
  });

  it("is the host's to judge, as any link", () => {
    expect(links('https://a.org', { link: () => ({ state: 'blocked', reason: 'no' }) })).toEqual([]);
  });

  it('a link on the web says its whole address in its tooltip, where its words are others', () => {
    const [named, bare] = Markdown({ source: '[paper](http://a.org/x) https://b.org' }).querySelectorAll('a');
    expect(named.dataset.tip).toBe('http://a.org/x');
    expect(bare.dataset.tip).toBeUndefined();
  });
});

describe('Markdown on a hostile text', () => {
  const N = 40_000;
  const many = (part: string) => part.repeat(Math.ceil(N / part.length));
  const Hostile: Readonly<Record<string, string>> = {
    'spaces inside a line': `a${many(' ')}b`,
    'spaces before a line end': `a${many(' ')}\rb`,
    'spaces after a heading mark': `#${many(' ')}a\rb`,
    'spaces after a list mark': `-${many(' ')}a\rb\n1.${many(' ')}a\rb`,
    digits: many('1'),
    'rule marks': `${many('- ')}x`,
    'a table delimiter that is none': `a|b\n${many(' ')}|${many('-|')}x`,
    'spaces in a table delimiter': `a|b\n|${many(' ')}x`,
    // (1,000 by 1,000, far under the length: with every cell made it would take seconds, and the DOM's own time is small)
    'a wide table of short rows': `${'a|'.repeat(1000)}\n${'-|'.repeat(1000)}\n${'|\n'.repeat(1000)}`,
    backslashes: `|${many('\\')}|\n${many('\\')}`,
    stars: many('*a '),
    'double stars': many('**a '),
    'backticks after one': `\`${many('\\')}`,
    'open brackets': many('['),
    'open pictures': many('!['),
    'open buttons': `${many('[[')}]`,
    'links without an end': many('[a](b'),
    'open brackets before one link without an end': `${many('[')}](${many('a')}`,
    'open pictures before one without an end': `${many('![')}](${many('a')}`,
    'open pictures that are links, before one without an end': `${many('[![')}](${many('a')}`,
    'open pictures that are links': many('[!['),
    'open buttons before one without an end': `${many('[[')}]](${many('a')}`,
    parentheses: `[a](${many('(')}`,
    'closed parentheses': `[a](${many('()')}`,
    'links of parentheses': many('[a](()'),
    ampersands: many('&'),
    'references without an end': many('&#x'),
    'addresses without a host': many('https://'),
    'addresses begun again': many('<https://a'),
    'an address of closing brackets': `https://a${many(')')}`,
    'an address of parentheses': `https://a${many('(')}${many(')')}${many('.')}`,
    'an address of references': `https://a${many('&a;')}`,
    'empty lines': many('\n'),
  };
  itWithin('is read in a time as its length', (within) => {
    // (each a second at the least where a pattern looks for its end from every place)
    for (const [name, source] of Object.entries(Hostile))
      expect(within(400, () => Markdown({ source })).nodeType, name).toBe(1);
  });

  it('a table row says its own cells; what a short one lacks is one cell, past what a table has', () => {
    const wide = Markdown({ source: `${'a|'.repeat(200)}\n${'-|'.repeat(200)}\n${'|x|\n'.repeat(200)}` });
    expect(wide.querySelectorAll('td').length).toBeLessThan(11_000);
    expect(wide.querySelectorAll('tr').length).toBe(201);
    const small = Markdown({ source: 'a|b|c\n-|-|-\n|x|' });
    expect(small.querySelectorAll('td').length).toBe(3);
  });
});

describe('Markdown in a view', () => {
  it('a link whose answer changes is drawn as it is now, its element kept while its handler is', () => {
    const muted: MarkdownLinkState = { state: 'inert', reason: 'not there' };
    const run: MarkdownLinkHandler = () => {};
    const answer = state<MarkdownLinkHandler | MarkdownLinkState>(run);
    const host: MarkdownHost = { link: () => answer.asReadonly };
    const target = document.createElement('div');
    document.body.appendChild(target);
    const dispose = render(() => Markdown({ source: 'see [*this*](!a) now', host }), target);
    const a = target.querySelector('a')!;
    a.focus();
    answer.set(muted);
    flush();
    expect(target.querySelector('a')).toBeNull();
    const span = target.querySelector<HTMLElement>('[data-link-state="inert"]')!;
    expect([span.textContent, document.activeElement === span, target.textContent]).toEqual([
      'this',
      true,
      'see this now',
    ]);
    answer.set(run);
    flush();
    const again = target.querySelector('a')!;
    expect(again.textContent).toBe('this');
    answer.set(run);
    flush();
    expect(target.querySelector('a')).toBe(again);
    dispose();
    target.remove();
    // a one-off render: as it is now
    expect(Markdown({ source: '[x](!a)', host }).querySelector('a')).not.toBeNull();
  });

  it('ends the hover of a link removed under the pointer', () => {
    const events: string[] = [];
    const host: MarkdownHost = { link: () => (event) => events.push(event) };
    const target = document.createElement('div');
    const dispose = render(() => Markdown({ source: '[hl](!highlight-refs=a)', host }), target);
    target.querySelector('a')!.dispatchEvent(new Event('pointerenter'));
    dispose();
    expect(events).toEqual(['enter', 'leave']);
  });
});
