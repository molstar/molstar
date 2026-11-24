/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The alignment sweep (visual-language.md, Visual check 4): paste into the console of a Storybook page (any story,
// same origin), then `await sweep('struct-viewer-design-mocks')`. It loads every story whose id starts with the prefix
// in an iframe and lists every block that starts left of its container's text column. An empty list is the proof.
// Alignment sweep: for each story, every container that holds content on the text column (a view's body, a well's
// body, a popover, the command menu's form) is measured: its text column is where its own heading text starts (a
// well's title, a view's header text), else its edge + 14. Anything that starts left of it is a finding: a text run,
// a strip (radiogroup), a swatch or choice group, a plot (svg/canvas wider than 40 px).
async function sweep(prefix, { wait = 1500 } = {}) {
  const index = await fetch('/index.json').then((r) => r.json());
  const ids = Object.values(index.entries)
    .filter((e) => e.type === 'story' && e.id.startsWith(prefix))
    .map((e) => e.id);
  const frame = document.createElement('iframe');
  frame.style.cssText = 'position:fixed;left:0;top:0;width:1280px;height:900px;border:0;z-index:99999;background:white';
  document.body.append(frame);
  const out = [];
  for (const id of ids) {
    frame.src = `/iframe.html?id=${id}&viewMode=story`;
    await new Promise((r) => (frame.onload = r));
    await new Promise((r) => setTimeout(r, wait));
    const doc = frame.contentDocument;
    const textStart = (el) => {
      const w = doc.createTreeWalker(el, NodeFilter.SHOW_TEXT, {
        acceptNode: (n) => (n.textContent.trim() ? NodeFilter.FILTER_ACCEPT : NodeFilter.FILTER_REJECT),
      });
      const n = w.nextNode();
      if (!n) return undefined;
      const r = doc.createRange();
      r.selectNodeContents(n);
      const b = r.getBoundingClientRect();
      return b.width ? b.left : undefined;
    };
    const visible = (el) => {
      const b = el.getBoundingClientRect();
      if (b.width <= 1 || b.height <= 1) return false;
      const s = frame.contentWindow.getComputedStyle(el);
      return s.visibility !== 'hidden' && s.display !== 'none' && !/srOnly|sr-only/.test(String(el.className));
    };
    // Containers: view bodies, expandable bodies, popovers, command menu surfaces.
    const contentStart = (el) => {
      if (!el) return undefined;
      const xs = [];
      const t = textStart(el);
      if (t !== undefined) xs.push(t);
      const icon = el.querySelector('svg');
      if (icon && visible(icon)) xs.push(icon.getBoundingClientRect().left);
      return xs.length ? Math.min(...xs) : undefined;
    };
    // Containers and their text column: a view (its header's content start), a well (its title), the command menu
    // (its head's content start), a popover (its edge + its inset).
    const containers = [];
    for (const v of doc.querySelectorAll('[data-view-body]')) {
      if (!visible(v)) continue;
      const frameEl = v.parentElement;
      const head = frameEl?.querySelector(':scope > header, header');
      // The header's padding start is the column (a heading with no text, as the glass wordmark, still has it).
      const col = head
        ? head.getBoundingClientRect().left + Number.parseFloat(frame.contentWindow.getComputedStyle(head).paddingLeft)
        : v.getBoundingClientRect().left + 14;
      containers.push([v, col]);
    }
    for (const w of doc.querySelectorAll('.msui-expandable-expandable')) {
      if (!visible(w)) continue;
      const head = w.querySelector('.msui-expandable-head, .msui-expandable-header');
      const t = head && textStart(head);
      if (t !== undefined) containers.push([w, t]);
    }
    for (const m of doc.querySelectorAll('.msui-command-menu-menu')) {
      if (!visible(m)) continue;
      const head = m.querySelector('.msui-command-menu-head');
      containers.push([m, contentStart(head) ?? m.getBoundingClientRect().left + 12]);
    }
    for (const p of doc.querySelectorAll('.msui-popover-popover')) {
      if (!visible(p)) continue;
      containers.push([p, p.getBoundingClientRect().left + 12]);
    }
    for (const [c, col] of containers) {
      const flag = (el, what, x) => {
        if (x < col - 1.5) {
          out.push({
            story: id,
            container: (c.className || c.getAttribute('role') || c.tagName).toString().slice(0, 40),
            what,
            text: (el.textContent || el.getAttribute('aria-label') || '').trim().slice(0, 30),
            off: Math.round(col - x),
          });
        }
      };
      for (const el of c.querySelectorAll('[role=radiogroup], [role=group], [class*="swatches"], [class*="choices"]')) {
        if (!visible(el) || el.closest('[role=toolbar]')) continue;
        // A group that pads its own content (the command menu's shared row) is judged by its content's start.
        const pad = Number.parseFloat(frame.contentWindow.getComputedStyle(el).paddingLeft) || 0;
        flag(el, 'strip', el.getBoundingClientRect().left + pad);
      }
      for (const el of c.querySelectorAll('svg, canvas, img')) {
        if (!visible(el)) continue;
        const b = el.getBoundingClientRect();
        if (b.width < 40) continue;
        flag(el, 'plot', b.left);
      }
      for (const el of c.querySelectorAll('p, span, div, label, h1, h2, h3, h4, strong, em')) {
        if (!visible(el) || el.childElementCount) continue;
        if (el.closest('button, [role=toolbar], [role=option], [role=menuitem], input, [class*="tooltip"]')) continue;
        const x = textStart(el);
        if (x !== undefined) flag(el, 'text', x);
      }
    }
  }
  frame.remove();
  // One line per story, container and finding text.
  const seen = new Set();
  return out.filter((f) => {
    const k = `${f.story}|${f.what}|${f.text}`;
    if (seen.has(k)) return false;
    seen.add(k);
    return true;
  });
}
