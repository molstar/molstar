/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { render } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { Markdown, type MarkdownHost } from '../markdown.js';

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
    const href = '!query=(sel.atom.atom-groups%20%3Aresidue-test%20(%3D%20atom.label_entity_id%201))&lang=mol-script';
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
      source: 'a **[heme group](!query%3Dresn%20HEM%26lang%3Dpymol)** and *[web](https://molstar.org) `x`*',
      host,
    });
    const strongLink = el.querySelector('strong a') as HTMLAnchorElement;
    expect(strongLink.textContent).toBe('heme group');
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
      source: '| Residue | Count |\n|:--|--:|\n| **HEM** | 1 |\n| A\\|B | 2 |\n\n```\nx = 1\n```\n\n---',
    });
    expect([...el.querySelectorAll('th')].map((c) => c.textContent)).toEqual(['Residue', 'Count']);
    expect([...el.querySelectorAll('tbody tr')].map((r) => r.textContent)).toEqual(['HEM1', 'A|B2']);
    expect(el.querySelector('td strong')?.textContent).toBe('HEM');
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

  it('a link the host marks inert or blocked is muted text with its reason, running nothing', () => {
    const links: string[] = [];
    const el = Markdown({
      source: '[the heme](#cofactor) [remove](!cmd=scene.remove)',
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
    expect(inert.textContent).toBe('the heme');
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
    await Promise.resolve();
    await Promise.resolve();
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

  it('loads data: and same-origin images on its own; not another origin, nor a script', () => {
    const el = Markdown({
      source: '![a](a.png) ![b](/img/b.png) ![d](data:image/png;base64,AA) ![e](//evil.org/e.png) ![f](javascript:x)',
    });
    expect([...el.querySelectorAll('img')].map((i) => i.alt)).toEqual(['a', 'b', 'd']);
    expect(el.querySelector('a')).toBeNull();
    expect(el.textContent).toContain('e');
    expect(el.textContent).toContain('f');
  });

  it("shows the host's media above the text", () => {
    const audio = document.createElement('audio');
    const el = Markdown({ source: 'Listen', host: { media: state<Node | null>(audio).asReadonly } });
    expect(el.firstElementChild?.contains(audio)).toBe(true);
  });
});

describe('Markdown in a view', () => {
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
