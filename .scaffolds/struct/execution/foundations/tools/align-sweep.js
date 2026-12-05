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
    // The trailing column: where a view header's last button ends; nothing in its body ends past it (styles §8.3).
    for (const v of doc.querySelectorAll('[data-view-body]')) {
      if (!visible(v)) continue;
      const head = v.parentElement?.querySelector(':scope > header, header');
      const last = head && [...head.querySelectorAll('button')].filter(visible).pop();
      if (!last) continue;
      const end = last.getBoundingClientRect().right;
      const lastIcon = last.querySelector('svg');
      const iconEnd = lastIcon ? lastIcon.getBoundingClientRect().right : end;
      const bodyWidth = v.getBoundingClientRect().width;
      for (const b of v.querySelectorAll('button, [role=switch], select')) {
        if (!visible(b) || b.closest('[role=toolbar], [role=menu], [role=listbox], [role=option]')) continue;
        // A button as wide as a row (a well's head) is a row: its last icon ends where the header's last icon does.
        const icons = [...b.querySelectorAll('svg')].filter(visible);
        const wide = b.getBoundingClientRect().width > bodyWidth / 2 && icons.length;
        const r = wide ? icons[icons.length - 1].getBoundingClientRect().right : b.getBoundingClientRect().right;
        if (r > (wide ? iconEnd : end) + 1.5) out.push({ story: id, container: 'view', what: 'past the trailing column', text: (b.textContent || b.getAttribute('aria-label') || '').trim().slice(0, 30), off: Math.round((wide ? iconEnd : end) - r) });
      }
    }
    // A toolbar's field (a search): its text on the column, so its box on the wells' edge (styles §8.2: never wrapped).
    for (const v of doc.querySelectorAll('[data-view-body]')) {
      if (!visible(v)) continue;
      // Only the view's own header (a nested frame's header is another column).
      const head = v.parentElement?.querySelector(':scope > header');
      if (!head || !visible(head)) continue;
      const col = head.getBoundingClientRect().left + Number.parseFloat(frame.contentWindow.getComputedStyle(head).paddingLeft);
      for (const f of v.querySelectorAll('[role=toolbar] > input:first-child')) {
        if (!visible(f) || f.closest('[data-view-body]') !== v) continue;
        const x = f.getBoundingClientRect().left + Number.parseFloat(frame.contentWindow.getComputedStyle(f).paddingLeft);
        if (Math.abs(x - col) > 1.5) out.push({ story: id, container: 'toolbar', what: 'field text off the column', text: f.placeholder || f.getAttribute('aria-label') || '', off: Math.round(col - x) });
      }
      // A labelled button at a toolbar's start: its icon on the column.
      for (const tb of v.querySelectorAll('[role=toolbar]')) {
        const b = tb.firstElementChild;
        // Measured against the frame it is in: its own header, else the nearest frame's with a header.
        let fr = tb.closest('.msui-shell-view-frame');
        // (a hidden header, a frame's that names it for a reader only, is not a column)
        const shownHead = (x) => {
          const h = x.querySelector(':scope > header');
          return h && visible(h) ? h : undefined;
        };
        while (fr && !shownHead(fr)) fr = fr.parentElement?.closest('.msui-shell-view-frame');
        if (!fr || shownHead(fr) !== head) continue;
        if (!b || b.tagName !== 'BUTTON' || b.hasAttribute('data-icon-only') || !visible(b)) continue;
        const icon = b.querySelector('svg');
        if (!icon) continue;
        const x = icon.getBoundingClientRect().left;
        if (Math.abs(x - col) > 1.5) out.push({ story: id, container: 'toolbar', what: 'toolbar icon off the column', text: (b.textContent || '').trim(), off: Math.round(col - x) });
      }
    }
    // Rhythm (styles §8.3): a view's toolbar and the block under it are two units apart (8), so a hovered or picked
    // row never touches the control above it.
    for (const tb of doc.querySelectorAll('[data-view-body] [role=toolbar]')) {
      const next = tb.nextElementSibling;
      if (!visible(tb) || !next || !visible(next) || tb.closest('[role=menu], [role=dialog]')) continue;
      // A floating part (a popover, a select's list) is not the block under it.
      if (/absolute|fixed/.test(frame.contentWindow.getComputedStyle(next).position)) continue;
      const gap = next.getBoundingClientRect().top - tb.getBoundingClientRect().bottom;
      if (gap >= 0 && Math.abs(gap - 8) > 1.5) out.push({ story: id, container: 'toolbar', what: 'toolbar gap not 8', text: tb.getAttribute('aria-label') || '', off: Math.round(8 - gap) });
    }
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
      // A row's icon slot starts on the column too (a row padded from the wrong edge puts its icon left of it).
      for (const row of c.querySelectorAll('.msui-row')) {
        if (!visible(row) || row.closest('[role=toolbar], [role=menu], [role=listbox]')) continue;
        const icon = row.querySelector('.msui-slot, svg');
        if (icon && visible(icon)) flag(row, 'row icon', icon.getBoundingClientRect().left);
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
