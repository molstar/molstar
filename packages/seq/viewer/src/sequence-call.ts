/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { MOLSTAR_VERSION } from '@molstar/core/version';

// A module of its own, with next to no other: who loads the viewer later refuses a wrong text at the call.

/** An error of a wrong call. */
export const refuse = (code: string, message: string) =>
  Object.assign(new Error(message), { code: `seq.mount.${code}` });

/** Letters read, or why they are none. */
export function readLetters(text: string): string {
  const letters = text.replace(/\s+/g, '');
  const no = (why: string) => refuse('not-letters', why);
  if (!letters) throw no("The text is empty: a sequence is its letters, mountSequence(element, 'MPNFSGNWK')");
  if (/^[{[]/.test(letters))
    throw no('This is JSON as text: a SeqViewSpec is given read, mountSequence(element, JSON.parse(text))');
  if (letters.startsWith('>'))
    throw no('This starts with a file\'s title line (">"): give the letters alone, the lines after it');
  if (/\d/.test(letters))
    throw no(
      `"${text.trim().slice(0, 40)}" has a digit, which no sequence has. An entry's sequence is its structure's: ` +
        "mountSequence(element, mount('app', structure('1cbs'))). One of your own: its letters alone, mountSequence(element, 'MPNFSGNWK')",
    );
  const mark = /[^A-Za-z*-]/u.exec(letters);
  if (mark) throw no(`"${mark[0]}" is no letter of a sequence: it is letters, "-" for a gap and "*" for a stop`);
  return letters.toUpperCase();
}

/** Whether a value is a SeqViewSpec: its root node's kind is `spec`. */
export const isSeqSpec = (v: unknown): boolean => (v as { kind?: unknown } | null | undefined)?.kind === 'spec';

/** What an element with a view of Mol\* in it has (`element.molstar`), for who looks at the page from outside. */
export interface MolstarElement {
  readonly version: string;
  /** What is on; `{ can: true }`: what there is. */
  describe(options?: { readonly can?: boolean | string }): Promise<string>;
  /** What the call that made it returned. */
  readonly app: unknown;
}

const Mark = 'data-molstar';

type Marked = Element & { molstar?: MolstarElement };

/** Whether `element` or one it stands in has a living view: an attribute alone may be a saved page's, or a clone's. */
function isInside(element: Element): boolean {
  for (let at: Element | null = element; at; at = at.parentElement) if ((at as Marked).molstar) return true;
  return false;
}

/** What stands inside another's, to be marked once that one is gone. */
const Waiting = new Set<() => void>();

/**
 * Sets `element.molstar` and its attribute, so that a page can be asked by who has not its code; returns what takes them
 * away, if they are still its own. What stands inside another's is that one's to tell: it gets none while that one is.
 */
export function markElement(
  element: HTMLElement,
  app: () => unknown,
  describe: MolstarElement['describe'],
): () => void {
  const holder = element as { molstar?: MolstarElement };
  // (a host's stand-in for an element has none of an element's calls)
  if (!element.setAttribute) return () => {};
  const own: MolstarElement = {
    version: MOLSTAR_VERSION,
    describe,
    get app() {
      return app();
    },
  };
  const mark = () => {
    if (isInside(element)) return void Waiting.add(mark);
    Waiting.delete(mark);
    holder.molstar = own;
    element.setAttribute(Mark, MOLSTAR_VERSION);
  };
  mark();
  return () => {
    Waiting.delete(mark);
    if (holder.molstar !== own) return;
    delete holder.molstar;
    element.removeAttribute(Mark);
    for (const next of [...Waiting]) next();
  };
}

const Holds = Symbol.for('molstar.holds');
type Holder = 'scene' | 'sequence';

/** What a call has put in an element. A mark on the element: a page may have more than one of `molstar`'s files. */
export const holderOf = (element: HTMLElement) => (element as { [Holds]?: Holder })[Holds];

/** Marks an element as held; returns what gives it back. */
export function holdElement(element: HTMLElement, by: Holder): () => void {
  (element as { [Holds]?: Holder })[Holds] = by;
  return () => delete (element as { [Holds]?: Holder })[Holds];
}

/** Takes an element for one sequence, or says why not; returns what gives it back. */
export function takeElement(element: HTMLElement): () => void {
  const holder = holderOf(element);
  if (holder === 'sequence')
    throw refuse('taken', 'There is a sequence in this element: change it by its `update(…)`, or `dispose()` it first');
  if (holder) throw refuse('taken', 'There is a scene in this element: give the sequence an element of its own');
  return holdElement(element, 'sequence');
}
