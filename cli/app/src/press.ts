/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `check --press`: a control of the page found by the words on it and pressed as a person does, and what that did to
// the picture, in words.

export interface Pressed {
  /** As it was asked for. */
  readonly control: string;
  /** Why it could not be pressed. */
  readonly problem?: string;
  /** Lines of the pictures' words that were not there before it. */
  readonly now: readonly string[];
  /** Lines that are gone. */
  readonly gone: readonly string[];
  /** Whether the page looks another way. */
  readonly looksChanged: boolean;
}

const Common = `
  const each = function* (root) {
    for (const e of root.querySelectorAll('*')) {
      yield e;
      if (e.shadowRoot) yield* each(e.shadowRoot);
    }
  };
  const words = (s) => (s ?? '').replace(/\\s+/g, ' ').trim();
  const nameOf = (e) => words(e.getAttribute('aria-label') || e.innerText || e.labels?.[0]?.innerText || (e.localName === 'input' && e.value) || e.title);
  const isSeen = (e) => e.checkVisibility({ visibilityProperty: true }) && e.getBoundingClientRect().width > 0;
  const Control = 'button, summary, [role=button], [role=tab], [role=switch], [onclick], a[href^="#"], input[type=button], input[type=submit], input[type=checkbox], input[type=radio]';
  const controls = () => [...each(document)].filter((e) => e.matches(Control) && isSeen(e));`;

/** In the page: the names of what there is to press. */
export const ControlNames = `(() => {${Common}
  return [...new Set(controls().map(nameOf).filter(Boolean))].slice(0, 40);
})()`;

/** In the page: where the control is, once it is in sight, or why it cannot be pressed. */
export const findControl = (control: string) => `(async () => {${Common}
  const asked = ${JSON.stringify(control)};
  const low = words(asked).toLowerCase();
  const all = controls();
  const by = (list, f) => list.find((e) => f(nameOf(e).toLowerCase()));
  let found = by(all, (n) => n === low) ?? by(all, (n) => n.includes(low));
  if (!found) {
    // (a row of a table, an item of a list: the innermost that has the words; then a CSS selector)
    const having = [...each(document.body)].filter((e) => isSeen(e) && words(e.innerText).toLowerCase().includes(low));
    found = having.find((e) => !having.some((o) => o !== e && e.contains(o)));
  }
  if (!found)
    try {
      found = document.querySelector(asked);
    } catch {}
  if (!found) return { problem: 'there is none' };
  if (found.disabled) return { problem: 'it is disabled' };
  found.scrollIntoView({ block: 'center', behavior: 'instant' });
  await new Promise((r) => requestAnimationFrame(() => requestAnimationFrame(r)));
  const { x, y, width, height } = found.getBoundingClientRect();
  if (!(width && height)) return { problem: 'it is not seen' };
  const at = { x: x + width / 2, y: y + height / 2 };
  let over = document.elementFromPoint(at.x, at.y);
  while (over?.shadowRoot) {
    const inner = over.shadowRoot.elementFromPoint(at.x, at.y);
    if (!inner || inner === over) break;
    over = inner;
  }
  // (a label over its own box is the box)
  if (over && !found.contains(over) && !over.contains(found) && !over.closest('label')?.contains(found))
    return { problem: 'something is over it: <' + over.localName + (over.id ? ' id="' + over.id + '"' : '') + '>' };
  return at;
})()`;

/** In the page: what its pictures say, once they say the same for a while. */
export const SettledWords = `(async () => {${Common}
  const say = async () => {
    const all = [...each(document)].filter((e) => typeof e.molstar?.describe === 'function');
    const texts = await Promise.all(all.map((e) => Promise.race([e.molstar.describe(), new Promise((r) => setTimeout(r, 5000, ''))])));
    return texts.join('\\n');
  };
  let last = await say();
  // (a camera's way takes most of a second, and a file from the package less)
  for (let same = 0, n = 0; same < 6 && n < 60; n++) {
    await new Promise((r) => setTimeout(r, 250));
    const next = await say();
    same = next === last ? same + 1 : 0;
    last = next;
  }
  return last;
})()`;

/** The lines of `a` that `b` has not, each as often as it is more. */
export function linesOnlyIn(a: string, b: string): string[] {
  const left = new Map<string, number>();
  for (const l of b.split('\n')) left.set(l, (left.get(l) ?? 0) + 1);
  return a
    .split('\n')
    .filter((l) => {
      const n = left.get(l) ?? 0;
      if (n) left.set(l, n - 1);
      return !n && !!l.trim();
    })
    .map((l) => l.trim());
}
