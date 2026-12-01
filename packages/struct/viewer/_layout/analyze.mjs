/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The layout rules (viewer › Visual language › Layout, L1 to L8) measured in a laid out page. `analyzeLayout` runs in
// the page (Playwright serializes it: it must not close over anything), and returns the breaks it finds, each with its
// rule, a stable selector and what was measured. `markFolds` and `openFold` open the folds one by one (a section's
// header, a `<details>`); `markPopups` marks a trigger of each kind of menu and popover, `markHoverOnly` the rows whose
// parts show only under the pointer (the check forces their hover). Right to left, the rules are read mirrored.

/**
 * Marks the closed folds in the page (a section's header, a `<details>`'s summary; not a menu, a listbox or a tree
 * node: the trees are long enough folded) as `data-layout-fold`, numbered from `from`; returns how many it marked.
 * With `within` (a marked fold's number), opens the closed folds in what that fold opened instead (the folds it holds).
 */
export function markFolds({ from, within }) {
  let scope = document;
  if (within !== undefined) {
    const fold = document.querySelector(`[data-layout-fold="${within}"]`);
    const controlled = fold?.getAttribute('aria-controls');
    scope =
      (controlled && document.getElementById(controlled)) ||
      fold?.closest('details') ||
      fold?.parentElement?.parentElement ||
      undefined;
    if (!scope) return 0;
  }
  const open = within !== undefined;
  const folds = [...scope.querySelectorAll('details:not([open]) > summary')];
  for (const el of scope.querySelectorAll('[aria-expanded="false"]')) {
    if (el.hasAttribute('aria-haspopup') || el.closest('[role="menu"], [role="listbox"], [role="dialog"]')) continue;
    if (el.getAttribute('role') === 'combobox' || el.getAttribute('aria-disabled') === 'true' || el.disabled) continue;
    if (el.closest('[role="tree"], [data-layout-skip]')) continue;
    const r = el.getBoundingClientRect();
    if (r.width === 0 || r.height === 0) continue;
    folds.push(el);
  }
  let n = 0;
  for (const el of folds) {
    if (el.hasAttribute('data-layout-fold')) continue;
    if (open) el.click();
    else el.setAttribute('data-layout-fold', String(from + n));
    n++;
  }
  return n;
}

/** Opens the fold marked `index` when it is closed (a list of sections may have closed it when another opened). */
export function openFold(index) {
  const el = document.querySelector(`[data-layout-fold="${index}"]`);
  if (!el) return false;
  if (el.tagName === 'SUMMARY') {
    if (el.parentElement.open) return false;
    el.parentElement.open = true;
    return true;
  }
  if (el.getAttribute('aria-expanded') !== 'false') return false;
  el.click();
  return true;
}

/**
 * Marks a trigger of each kind of menu, listbox, dialog or popover (`aria-haspopup`, one closed and pressable) as
 * `data-layout-popup`, numbered from 0; returns how many. One of a kind: the same trigger in every row opens the same
 * popover, laid out by the same rules. Only a trigger on top where it is pressed (not under a modal's scrim).
 */
export function markPopups() {
  const kinds = new Set();
  let n = 0;
  for (const el of document.querySelectorAll('[aria-haspopup]:not([aria-haspopup="false"])')) {
    if (el.getAttribute('aria-expanded') === 'true' || el.matches(':disabled, [aria-disabled="true"]')) continue;
    if (
      el.closest(
        '[data-layout-skip], [data-mock="banner"], [data-mock="notes"], [data-mock="controls"], [role="tooltip"], [class*="status-line-status"]',
      )
    )
      continue;
    const r = el.getBoundingClientRect();
    if (r.width === 0 || r.height === 0) continue;
    const top = document.elementFromPoint(r.left + r.width / 2, r.top + r.height / 2);
    if (!top || !(el === top || el.contains(top))) continue;
    const cls = [...el.classList].filter((c) => c.startsWith('msui-')).join('.');
    const kind = `${el.tagName}|${el.getAttribute('role') ?? ''}|${el.getAttribute('aria-haspopup')}|${cls}`;
    if (kinds.has(kind)) continue;
    kinds.add(kind);
    el.setAttribute('data-layout-popup', String(n++));
  }
  return n;
}

/**
 * The page's state as a short signature, to tell whether a popup's pass left it changed: the story root's elements
 * but its record of what ran and its notes (their tag, attributes but `style` and the check's own `data-layout-*`, and
 * own text), where the focus is (blurred
 * first: a closed popup gives the focus back to its trigger, which is no change), and the popovers and dialogs open.
 * Hover and notice state is no page state: tooltips (shown on the pointer the pass left over a trigger) and the status
 * line's notices (a toast on every command) are left out, as are a closed trigger's `aria-expanded=false` and a roving `tabindex`. An FNV-1a hash of that text (with `lines`, the lines themselves, to see what differs). Run in the page.
 */
export function pageSignature(lines = false) {
  document.activeElement?.blur?.();
  const root = document.querySelector('#storybook-root') ?? document.body;
  const parts = [];
  for (const el of [root, ...root.querySelectorAll('*')]) {
    // a story's own record of what ran and its notes are a log, not the page's state (what a run changed shows in the
    // page itself)
    if (
      el.closest(
        'svg *, [data-real="ran"], [data-mock="notes"], [data-mock="banner"], [data-mock="controls"], [role="tooltip"], [class*="status-line-status"]',
      )
    )
      continue;
    let line = el.tagName;
    for (const a of el.attributes) {
      if (a.name === 'style' || a.name.startsWith('data-layout-')) continue;
      // a closed trigger with `aria-expanded=false` and one without it are the same page
      if (a.name === 'aria-expanded' && a.value === 'false') continue;
      // a roving tabindex follows the focus (tracked below), it is no state of its own
      if (a.name === 'tabindex') continue;
      line += ` ${a.name}=${a.value}`;
    }
    for (const n of el.childNodes) if (n.nodeType === 3) line += ` "${n.data.trim()}"`;
    if (el.value !== undefined && typeof el.value === 'string') line += ` value=${el.value}`;
    parts.push(line);
  }
  const focused = document.activeElement;
  parts.push(`focus ${focused === document.body || !focused ? '' : focused.tagName}`);
  let open = 0;
  try {
    open = document.querySelectorAll(':popover-open').length;
  } catch {
    // a DOM without the popover API (jsdom)
  }
  parts.push(`open ${open} ${document.querySelectorAll('[role="menu"], [role="dialog"], [role="listbox"]').length}`);
  if (lines) return parts;
  const text = parts.join('\n');
  let h = 0x811c9dc5;
  for (let i = 0; i < text.length; i++) {
    h ^= text.charCodeAt(i);
    h = Math.imul(h, 0x01000193) >>> 0;
  }
  return `${h.toString(16)}:${text.length}`;
}

/** Whether the popup trigger marked `index` still has its popup open (Escape did not close it). */
export function popupOpen(index) {
  return document.querySelector(`[data-layout-popup="${index}"]`)?.getAttribute('aria-expanded') === 'true';
}

/**
 * Marks the ancestors (up to 4 levels) of what is laid out but not shown (opacity 0, `visibility: hidden`: a row's
 * actions shown on hover or focus) as `data-layout-hover`, for the check to force their `:hover` and `:focus-within`;
 * returns how many it marked.
 */
export function markHoverOnly() {
  let n = 0;
  for (const el of document.body.querySelectorAll('*')) {
    if (el.closest('svg *, [data-layout-skip]')) continue;
    const s = getComputedStyle(el);
    if (s.display === 'none' || !(Number(s.opacity) === 0 || s.visibility === 'hidden')) continue;
    const r = el.getBoundingClientRect();
    if (r.width <= 2 || r.height <= 2) continue;
    for (let a = el.parentElement, i = 0; a && a !== document.body && i < 4; a = a.parentElement, i++) {
      if (a.hasAttribute('data-layout-hover')) continue;
      a.setAttribute('data-layout-hover', '');
      n++;
    }
  }
  return n;
}

/**
 * The breaks of the layout rules in the page: `{ rule, selector, text, detail }` each. `tolerance`: pixels a box may
 * pass another's (subpixel layout and rounding); `minTarget`: the smallest press target.
 */
export function analyzeLayout(options) {
  const tol = options?.tolerance ?? 1;
  const minTarget = options?.minTarget ?? 16;
  const findings = [];
  const seen = new Set();

  const stableSelector = (el) => {
    const parts = [];
    for (let e = el; e && e !== document.body && parts.length < 4; e = e.parentElement) {
      const cls = [...e.classList].find((c) => c.startsWith('msui-') || /^[a-z][\w-]*$/.test(c));
      const role = e.getAttribute('role');
      const data = ['data-strip', 'data-real', 'data-section', 'data-view'].find((a) => e.hasAttribute(a));
      let part = e.tagName.toLowerCase();
      if (cls) part += `.${cls}`;
      if (role) part += `[role=${role}]`;
      const named = role && e.getAttribute('aria-label');
      if (named) part += `[aria-label="${named.slice(0, 24)}"]`;
      if (data) part += `[${data}${e.getAttribute(data) ? `=${e.getAttribute(data)}` : ''}]`;
      parts.unshift(part);
    }
    return parts.join(' > ');
  };
  // right to left, a row starts at its right edge: `start` and `end` read a box's edges in the line's direction, as
  // growing numbers either way
  const rtl = getComputedStyle(document.body).direction === 'rtl';
  const start = (r) => (rtl ? -r.right : r.left);
  const end = (r) => (rtl ? -r.left : r.right);
  const textOf = (el) => (el.textContent ?? '').replace(/\s+/g, ' ').trim().slice(0, 60);
  const report = (rule, el, detail) => {
    const selector = stableSelector(el);
    const key = `${rule}|${selector}|${textOf(el)}`;
    if (seen.has(key)) return;
    seen.add(key);
    findings.push({ rule, selector, text: textOf(el), detail });
  };

  // what shows: `aria-hidden` and `inert` content is drawn all the same (a decoration, what a modal covers); what is
  // laid out but transparent shows under the pointer (`markHoverOnly`: measured again with its hover forced)
  const visible = (el) => {
    const s = getComputedStyle(el);
    if (s.display === 'none' || s.visibility === 'hidden' || Number(s.opacity) === 0) return false;
    const r = el.getBoundingClientRect();
    // a visually hidden live region (1 px, clipped) is for the screen reader
    return r.width > 2 && r.height > 2;
  };
  const ownText = (el) =>
    [...el.childNodes].filter((n) => n.nodeType === Node.TEXT_NODE && n.textContent.trim().length > 0);
  const textRect = (nodes) => {
    const range = document.createRange();
    let left = Infinity;
    let right = -Infinity;
    for (const n of nodes) {
      range.selectNodeContents(n);
      for (const r of range.getClientRects()) {
        if (r.width === 0) continue;
        left = Math.min(left, r.left);
        right = Math.max(right, r.right);
      }
    }
    return { left, right };
  };
  const clips = (s) => s.overflowX !== 'visible';
  const fullTextNear = (el) =>
    !!el.closest('[title], [data-tip], [data-tip-overflow], [data-tip-row], [aria-label], [aria-describedby]');
  // the controls whose text is their name: never cut (L4)
  const ControlLabel =
    'button, [role="radio"], [role="tab"], [role="option"], [role="menuitem"], [role="menuitemradio"], [role="menuitemcheckbox"], [role="checkbox"], [role="switch"]';
  // a story's harness (its banner, design notes, mock controls, the commands-run strip) and the Storybook's own chrome
  // are not the views'
  const Skip =
    '[data-layout-skip], [data-mock="banner"], [data-mock="notes"], [data-mock="ran"], [data-mock="controls"], [data-real="ran"], .sb-show-errordisplay, #storybook-docs, svg *';

  const all = [...document.body.querySelectorAll('*')].filter((el) => !el.closest(Skip) && visible(el));

  // L5: the page never scrolls sideways
  if (document.documentElement.scrollWidth > window.innerWidth + tol) {
    report(
      'page-overflow',
      document.documentElement,
      `page ${document.documentElement.scrollWidth} > ${window.innerWidth}`,
    );
  }

  for (const el of all) {
    const s = getComputedStyle(el);
    const r = el.getBoundingClientRect();
    const text = ownText(el);

    // L4: text that does not fit is cut on purpose (an ellipsis or a fade) with its whole text at hand, never clipped
    if (text.length > 0 && clips(s) && el.scrollWidth - el.clientWidth > tol) {
      const cutOnPurpose = s.textOverflow === 'ellipsis' || (s.maskImage && s.maskImage !== 'none');
      // variable text in a control (a name, a message, a form label past its column's cap) may fade with its whole text
      // at hand: declared by the component (`data-tip-overflow`, a row's `data-tip-row`) or the control's own tooltip
      const declared =
        cutOnPurpose &&
        (el.closest('[data-tip-overflow], [data-tip-row]') || el.closest(ControlLabel)?.matches('[data-tip], [title]'));
      if (el.closest(ControlLabel) && !el.closest('[role="menuitem"], [role="option"]') && !declared) {
        report('label-cut', el, `${el.scrollWidth} px of text in ${el.clientWidth}`);
      } else if (!cutOnPurpose) {
        report('clipped-text', el, `${el.scrollWidth} px of text in ${el.clientWidth}, no ellipsis`);
      } else if (!fullTextNear(el)) {
        report('cut-without-full-text', el, 'cut, no title or tooltip with the whole text');
      }
    }
    // L4: a label (a row's, a form's: up to 40 characters) cut on purpose to under half its text in a row 240 px wide or
    // more reads as another word: its place is the wrong one (a form's label column for a row's name). A row's
    // description shrinks first by design, and a narrow row may cut its name: neither is this.
    const labelRow = el.matches('[data-tip-part]:first-child')
      ? el.closest('.msui-row')
      : el.closest('[id^="msui-field"]')?.parentElement?.parentElement;
    if (
      labelRow &&
      text.length > 0 &&
      clips(s) &&
      textOf(el).length <= 40 &&
      el.clientWidth * 2 < el.scrollWidth &&
      labelRow.getBoundingClientRect().width >= 240
    ) {
      report(
        'label-short',
        el,
        `${el.clientWidth} px shown of ${el.scrollWidth} in a ${Math.round(labelRow.getBoundingClientRect().width)} px row`,
      );
    }
    // L4, L5: text painted past its own box (over what is beside it)
    if (text.length > 0 && !clips(s) && s.whiteSpace !== 'normal') {
      const t = textRect(text);
      if (t.right > r.right + tol || t.left < r.left - tol) {
        report(
          'text-spill',
          el,
          `text ${Math.round(t.left)}–${Math.round(t.right)} past its box ${Math.round(r.left)}–${Math.round(r.right)}`,
        );
      }
    } else if (text.length > 0 && !clips(s)) {
      const t = textRect(text);
      if (end(t) > end(r) + tol) {
        report(
          'text-spill',
          el,
          `text to ${Math.round(Math.abs(end(t)))} past its box's ${Math.round(Math.abs(end(r)))}`,
        );
      }
    }

    // L5: a panel, a card, a menu never scrolls sideways (a table or code in text may: L5's exception)
    if ((s.overflowX === 'auto' || s.overflowX === 'scroll') && el.scrollWidth - el.clientWidth > tol) {
      if (
        !el.matches('pre, code, table') &&
        !el.querySelector(':scope > table, :scope > pre') &&
        !el.closest('[data-scroll-x]')
      ) {
        report('h-scroll', el, `scrolls sideways: ${el.scrollWidth} in ${el.clientWidth}`);
      }
    }

    // L5: a box never past its container (the nearest ancestor that clips or is a surface)
    if (s.position !== 'fixed' && s.position !== 'absolute' && s.position !== 'sticky') {
      let c = el.parentElement;
      let scrolls = false;
      while (c && c !== document.body) {
        const cs = getComputedStyle(c);
        if (cs.display !== 'contents') {
          if (cs.overflowX === 'auto' || cs.overflowX === 'scroll') {
            scrolls = true;
            break;
          }
          if (clips(cs)) break;
          if (cs.backgroundColor !== 'rgba(0, 0, 0, 0)' && cs.backgroundColor !== 'transparent') break;
          if (cs.position === 'absolute' || cs.position === 'fixed') break;
        }
        c = c.parentElement;
      }
      if (c && c !== document.body && !scrolls && visible(c)) {
        const cr = c.getBoundingClientRect();
        // only what shows: a box painted (a fill, a border, a shadow), with its own text, or a control; an unpainted
        // wrapper past its container is room (a scroll reaching out for its blocks' shadows), its content checked itself
        const shows =
          text.length > 0 ||
          el.matches('svg, img, canvas, input, textarea, button, [role="radio"]') ||
          (s.backgroundColor !== 'rgba(0, 0, 0, 0)' && s.backgroundColor !== 'transparent') ||
          s.boxShadow !== 'none' ||
          (s.borderLeftStyle !== 'none' && parseFloat(s.borderLeftWidth) > 0) ||
          (s.borderRightStyle !== 'none' && parseFloat(s.borderRightWidth) > 0);
        // inline text in a box that cuts it on purpose (an ellipsis, a fade) is L4's, not a box past its container
        const ccs = getComputedStyle(c);
        const cutOnPurpose =
          s.display.startsWith('inline') &&
          (ccs.textOverflow === 'ellipsis' || (ccs.maskImage && ccs.maskImage !== 'none'));
        const past = shows && !cutOnPurpose ? Math.max(r.right - cr.right, cr.left - r.left) : 0;
        // a box past its clipping container is cut; the text inside it is reported by itself
        if (past > tol) {
          report('past-container', el, `${Math.round(past)} px past ${stableSelector(c)}`);
        }
      }
    }

    // L6: siblings in a row never overlap
    // (a row of at most 64 children: a long list's rows are a column, and pairs of thousands cost seconds)
    if (
      (s.display === 'flex' || s.display === 'inline-flex' || s.display === 'grid') &&
      el.children.length > 1 &&
      el.children.length <= 64
    ) {
      const kids = [...el.children].filter((k) => {
        if (k.closest(Skip) || !visible(k)) return false;
        const p = getComputedStyle(k).position;
        return p !== 'absolute' && p !== 'fixed';
      });
      const rects = kids.map((k) => k.getBoundingClientRect());
      for (let i = 0; i < kids.length; i++) {
        for (let j = i + 1; j < kids.length; j++) {
          const a = rects[i];
          const b = rects[j];
          const w = Math.min(a.right, b.right) - Math.max(a.left, b.left);
          const h = Math.min(a.bottom, b.bottom) - Math.max(a.top, b.top);
          if (w > tol && h > tol)
            report('overlap', kids[j], `overlaps ${stableSelector(kids[i])} by ${Math.round(w)} × ${Math.round(h)}`);
        }
      }
    }

    // L6: a table's cell holds what is in it: nothing painted past its edge into the next column (a key cap that does
    // not wrap in a fixed column); a cell that clips cuts it, L4's
    if (el.matches('td, th') && !clips(s)) {
      // what an inner box cuts or scrolls (its own rules') and what floats (a `[popover]` in the top layer, placed by
      // itself) is not the cell's
      const held = (d) => {
        if (d.closest('[popover]') && el.contains(d.closest('[popover]'))) return true;
        for (let a = d.parentElement; a && a !== el; a = a.parentElement) if (clips(getComputedStyle(a))) return true;
        return false;
      };
      for (const d of el.querySelectorAll('*')) {
        if (d.closest(Skip) || !visible(d) || held(d)) continue;
        const dr = d.getBoundingClientRect();
        const past = Math.max(end(dr) - end(r), start(r) - start(dr));
        if (past > tol) {
          report('cell-overlap', d, `${Math.round(past)} px past its cell ${stableSelector(el)}`);
          break;
        }
      }
    }

    // L6: a part stacked over another (before a view's divider, styles §8.4) is as tall as what it shows: no empty band
    // under its content above the divider (a list of a few rows over its editor), unless it fills on purpose
    // (`ViewPart fill`, `data-view-part="fill"`: a virtual list over its inspector). Read from the part: the divider, a
    // hairline, is no box `visible` counts.
    const divider = el.nextElementSibling;
    if (
      divider?.getAttribute('role') === 'separator' &&
      divider.getAttribute('aria-orientation') === 'horizontal' &&
      el.getAttribute('data-view-part') !== 'fill'
    ) {
      let bottom = r.top;
      for (const d of el.querySelectorAll('*')) {
        if (!d.closest(Skip) && visible(d)) bottom = Math.max(bottom, d.getBoundingClientRect().bottom);
      }
      const band = r.bottom - bottom;
      if (band > 16) report('part-gap', el, `${Math.round(band)} px empty under its content, above its divider`);
    }

    // L3: a strip that wraps is an even grid: segments of one width, on the first row's columns
    if (el.getAttribute('role') === 'radiogroup') {
      const segs = [...el.querySelectorAll(':scope > [role="radio"]')].filter(visible);
      const rs = segs.map((x) => x.getBoundingClientRect());
      const top = Math.min(...rs.map((x) => x.top));
      const first = rs.filter((x) => Math.abs(x.top - top) <= tol);
      if (segs.length > first.length) {
        const widths = rs.map((x) => x.width);
        const columns = first.map(start);
        const offColumn = rs.findIndex((x) => !columns.some((c) => Math.abs(c - start(x)) <= tol));
        // collapsed: one segment a line in a well its container had room to widen (a strip in a row, a corner, a grid
        // cell sized to its content: an auto-fit grid with no width of its own)
        let room = 0;
        for (let a = el.parentElement, i = 0; a && i < 4; a = a.parentElement, i++)
          room = Math.max(room, a.getBoundingClientRect().width);
        const segW = Math.min(...widths);
        if (first.length === 1 && room >= el.getBoundingClientRect().width + segW + tol) {
          report(
            'strip-uneven',
            el,
            `collapsed to one segment a line in ${Math.round(el.getBoundingClientRect().width)} px, ${Math.round(room)} px around it`,
          );
        } else if (Math.max(...widths) - Math.min(...widths) > tol) {
          report(
            'strip-uneven',
            el,
            `wrapped segments ${Math.round(Math.min(...widths))}–${Math.round(Math.max(...widths))} px wide`,
          );
        } else if (offColumn >= 0) {
          report(
            'strip-uneven',
            el,
            `"${textOf(segs[offColumn]) || segs[offColumn].getAttribute('aria-label')}" off the first row's columns`,
          );
        }
      }
    }

    // `data-columns` exempts only a grid that has the columns it declares: a count (`Choices`' `--msui-choices-columns`,
    // or an inline `repeat(<n>, …)`) that its laid-out tracks match; the attribute alone on an auto-fit strip silences
    // nothing
    const declaredColumns = (x) => {
      if (!x.hasAttribute('data-columns')) return false;
      const style = getComputedStyle(x);
      if (!/grid/.test(style.display)) return false;
      const n =
        Number.parseInt(x.style.getPropertyValue('--msui-choices-columns'), 10) ||
        Number.parseInt(/repeat\(\s*(\d+)\s*,/.exec(x.style.gridTemplateColumns)?.[1] ?? '', 10);
      return n > 0 && style.gridTemplateColumns.split(' ').filter(Boolean).length === n;
    };
    // L3: a strip of names fits one line or is a `Select` (ui styles §5, when a strip fits): a wrapped strip of names
    // reports, however few its lines ("Color Transparency Glow" over a lone "Material" passed the old cut of more than
    // two lines, 7 or more choices or a long name). A row of choices on columns it declares (`Choices`' `columns`,
    // `data-columns`: Show as's two by two) is laid out so; swatches have no names and wrap as tiles on even lines (a
    // line of tiles under a full one holds one fewer at least: nine tiles at seven a line are five and four, never seven
    // and two); under 180 px, the narrowest docked width, a strip wraps by design (labels are never cut).
    if (el.getAttribute('role') === 'radiogroup' && !declaredColumns(el)) {
      const segs = [...el.querySelectorAll(':scope > [role="radio"]')].filter(visible);
      const lineOf = (x) => Math.round(x.getBoundingClientRect().top / Math.max(tol, 2));
      const lines = [...new Set(segs.map(lineOf))].sort((a, b) => a - b);
      if (lines.length > 1 && el.getBoundingClientRect().width >= 180) {
        const named = segs.filter((x) => textOf(x));
        const count = (l) => segs.filter((x) => lineOf(x) === l).length;
        const words = (x) =>
          textOf(x)
            .split(' ')
            .filter((w) => /\p{L}/u.test(w)).length;
        if (named.length) {
          const longName = named.find((x) => words(x) > 2);
          report(
            'strip-wrap',
            el,
            `${segs.length} segments on ${lines.length} lines${longName ? `, "${textOf(longName)}" longer than two words` : ''}: a select`,
          );
        } else if (count(lines.at(-1)) < count(lines[0]) - 1) {
          report(
            'strip-wrap',
            el,
            `${segs.length} tiles as ${lines.map(count).join(' + ')}: even lines (${Math.ceil(segs.length / lines.length)} a line)`,
          );
        }
      }
    }

    // L8: a field (a select, a text input) in a row has its label in the label column: its row holds text of its own
    // beside the control (a field named only by its `aria-label` shows only its value)
    if (
      el.matches(
        'button[aria-haspopup="listbox"], select, textarea, [role="combobox"], input:not([type="checkbox"], [type="radio"], [type="range"], [type="hidden"], [type="file"])',
      ) &&
      !el.closest('[role="listbox"], [role="menu"], [role="dialog"]')
    ) {
      const row = el.closest('[data-field], .msui-row, .msui-params-params-form-row');
      if (row && !row.closest(Skip)) {
        const controls = [
          ...row.querySelectorAll('button, select, textarea, input, [role="combobox"], [role="listbox"]'),
        ];
        const label = [...row.querySelectorAll('*')].some(
          (t) => visible(t) && !controls.some((c) => c === t || c.contains(t)) && ownText(t).length > 0,
        );
        if (!label) report('field-unlabelled', el, "a field with no label in its row's label column");
      }
    }

    // L7: a press target at least a control's size
    if (
      el.matches(
        'button, [role="button"], [role="radio"], [role="tab"], [role="checkbox"], [role="switch"], a[href]',
      ) &&
      !el.closest('[role="menu"], [role="listbox"]')
    ) {
      if (
        (r.width < minTarget - tol || r.height < minTarget - tol) &&
        !(el.matches('a[href]') && s.display === 'inline')
      ) {
        report('small-target', el, `${Math.round(r.width)} × ${Math.round(r.height)} px`);
      }
    }
  }

  // L2 outside a fold: the forms of one stack (a view's, an inspector's: forms one level apart, a form beside a section
  // holding another) share one value column, as a section's do below
  const Form = '.msui-params-params-form-form';
  const stacks = new Set();
  for (const form of document.querySelectorAll(Form)) {
    if (form.closest(Skip) || form.closest('.msui-expandable-body') || form.parentElement?.closest(Form)) continue;
    if (!visible(form)) continue;
    stacks.add(form.parentElement);
    stacks.add(form.parentElement?.parentElement);
  }
  for (const stack of stacks) {
    if (!stack || stack === document.body) continue;
    const forms = [...stack.querySelectorAll(`:scope > ${Form}, :scope > * > ${Form}`)].filter(
      (f) => visible(f) && !f.closest('.msui-expandable-body'),
    );
    if (forms.length < 2) continue;
    const at = new Map();
    for (const form of forms) {
      for (const control of form.querySelectorAll('.msui-params-params-form-row > .msui-params-params-form-control')) {
        const label = control.parentElement.querySelector(':scope > .msui-params-params-form-label');
        if (control.closest(Form) !== form || !label || control.querySelector('textarea') || !visible(control))
          continue;
        // a narrow form's labels over its values: its own layout
        if (label.getBoundingClientRect().top + 4 < control.getBoundingClientRect().top) break;
        const x = Math.round(start(control.getBoundingClientRect()));
        if (![...at.keys()].some((k) => Math.abs(k - x) <= tol)) at.set(x, control);
        break;
      }
    }
    if (at.size > 1) {
      const [first, ...others] = [...at];
      for (const [x, control] of others)
        report(
          'columns',
          control,
          `its value column at ${x - first[0]} px from its stack's first form's (${stableSelector(first[1])})`,
        );
    }
  }

  // L1: a section's parts start on its header's text column (one inset); L2: its rows on one value column
  for (const body of document.querySelectorAll('.msui-expandable-body')) {
    if (body.closest(Skip) || !visible(body)) continue;
    const section = body.parentElement;
    // the header's content: its icon where it has one, else its title's text (the header pads both to the inset)
    const header = section?.querySelector(
      ':scope > .msui-expandable-head > .msui-expandable-header, .msui-expandable-header',
    );
    const title = header?.querySelector('.msui-expandable-title');
    if (!header || !title || !visible(title)) continue;
    // a concise fold (a sub-panel's) insets its body a form level from its label (styles §8.5): its parts start there
    const concise = section.getAttribute('data-variant') === 'concise';
    const inset = contentLeft(header) + (concise ? parseFloat(getComputedStyle(body).paddingInlineStart) || 0 : 0);
    if (!Number.isFinite(inset)) continue;
    // L2: the labelled rows of a section share one value column (one form's columns, or forms on one grid)
    const columns = new Map();
    for (const control of body.querySelectorAll('.msui-params-params-form-row > .msui-params-params-form-control')) {
      if (control.closest(Skip) || !visible(control)) continue;
      const row = control.parentElement;
      const label = row.querySelector(':scope > .msui-params-params-form-label');
      if (!label || control.querySelector('textarea')) continue;
      // a narrow form puts its labels over their values (a switch keeps its row, at the end): its own layout, not this
      // rule's
      const form = control.closest('.msui-params-params-form-form');
      const stacked = [...(form?.querySelectorAll('.msui-params-params-form-row') ?? [])].some((r) => {
        const l = r.querySelector(':scope > .msui-params-params-form-label');
        const c = r.querySelector(':scope > .msui-params-params-form-control');
        // a field of several lines (a textarea) goes under its label at the full width by design
        if (c?.querySelector('textarea')) return false;
        return l && c && visible(c) && l.getBoundingClientRect().top + 4 < c.getBoundingClientRect().top;
      });
      if (stacked) {
        // only a form really under the narrow width (220 px inside its padding) stacks: a wider one stacked is broken
        // (a subgrid laid out alone, a container query on the wrong box)
        const width = form.getBoundingClientRect().width;
        if (width >= 236) report('columns', form, `its labels over their values at ${Math.round(width)} px`);
        continue;
      }
      const x = Math.round(start(control.getBoundingClientRect()));
      if (![...columns.keys()].some((k) => Math.abs(k - x) <= tol)) columns.set(x, control);
    }
    if (columns.size > 1) {
      const [first, ...others] = [...columns];
      for (const [x, control] of others)
        report(
          'columns',
          control,
          `its value column at ${x - first[0]} px from the section's first (${stableSelector(first[1])})`,
        );
    }
    for (const part of body.children) {
      if (part.closest(Skip) || !visible(part)) continue;
      const { left, at } = contentStart(part);
      // a block whose content ends on the trailing column and starts past the inset is aligned to the end (a footer's
      // actions): only one starting before the inset or off it on the start side breaks the rule
      const pr = part.getBoundingClientRect();
      const endAligned = left > inset && contentEnd(part) >= end(pr) - 2 * (inset - start(pr)) - tol;
      if (Number.isFinite(left) && (left < inset - tol || (left > inset + tol && !endAligned))) {
        report(
          'inset',
          part,
          `starts at ${Math.round(left - inset)} px from the header's content (${at ? stableSelector(at) : '?'})`,
        );
      }
    }
  }

  /** Where a block's content ends (in the line's direction): its last text, icon, control or painted box. */
  function contentEnd(root) {
    let last = -Infinity;
    for (const el of [root, ...root.querySelectorAll('*')]) {
      if (!visible(el)) continue;
      const t = ownText(el);
      if (t.length) last = Math.max(last, end(textRect(t)));
      if (el.matches('svg, img, canvas, input, textarea, button'))
        last = Math.max(last, end(el.getBoundingClientRect()));
    }
    return last;
  }

  /** Where a block's content starts (in the line's direction): its first text, icon, control or painted box. */
  function contentLeft(root) {
    return contentStart(root).left;
  }

  /** Where a block's content starts and what starts it: its first text, icon slot, icon, control or painted box. */
  function contentStart(root) {
    let left = Infinity;
    let at;
    const take = (x, el) => {
      if (x < left) {
        left = x;
        at = el;
      }
    };
    const walk = (el) => {
      // an icon slot is the start of a row's content, kept when empty (a row's anatomy)
      if (el.classList.contains('msui-slot') && el !== root) {
        const r = el.getBoundingClientRect();
        if (r.width > 0) take(start(r), el);
        return;
      }
      if (!visible(el)) return;
      const s = getComputedStyle(el);
      if (s.position === 'absolute' || s.position === 'fixed') return;
      const r = el.getBoundingClientRect();
      // a control or a strip starts at its box (a field, a button, a strip's well, a tile, a picture), and so does a
      // field's help (its quiet box sits on the inset as a control's, its text a control's inset in: never full-bleed
      // to the card's edge); any other painted box pads its text onto the column, so its text is where it starts
      if (el.classList.contains('msui-params-help-help')) {
        take(start(r), el);
        return;
      }
      const painted =
        (s.backgroundColor !== 'rgba(0, 0, 0, 0)' && s.backgroundColor !== 'transparent') ||
        (s.borderLeftStyle !== 'none' && parseFloat(s.borderLeftWidth) > 0) ||
        s.boxShadow !== 'none';
      if (
        el.matches('svg, img, canvas, input, textarea') ||
        (painted && el.matches('button, [role="radiogroup"], [role="radio"]'))
      ) {
        take(start(r), el);
        return;
      }
      const t = ownText(el);
      if (t.length) take(start(textRect(t)), el);
      for (const k of el.children) walk(k);
    };
    walk(root);
    return { left, at };
  }

  return findings;
}

/**
 * `work`, or an error when it makes no progress in `max` ms: `budget.at`, the time of its last step (a load, a fold, a
 * popup), set by the work as it goes. A page that is slow (a loaded machine, a story still fetching, a reload) is not
 * a page that hangs: the limit is for one step, not the sum of the page's.
 */
export function withinBudget(work, budget, max, tick = 1000) {
  budget.at = Date.now();
  let timer;
  const hang = new Promise((_, reject) => {
    timer = setInterval(() => {
      if (Date.now() - budget.at > max) reject(new Error(`not measured in ${max / 1000} s`));
    }, tick);
    timer.unref();
  });
  return Promise.race([work, hang]).finally(() => clearInterval(timer));
}
