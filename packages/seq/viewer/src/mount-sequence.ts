/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Node } from '@molstar/core/repr/tree';
import { checkSeqSpec, createSeqSpec } from '@molstar/seq-core/lang';
import { DefaultSeqViewerSpec } from './default-spec.js';
import { isSeqSpec, markElement, readLetters, refuse, takeElement } from './sequence-call.js';
import { createSeqViewer, type SeqViewer } from './viewer.js';

// A sequence in a page's element, in one call (_spec/mount-sequence.md): letters, or a SeqViewSpec.

/** What a sequence is said as: its letters (spaces and line ends are none), or a SeqViewSpec, JSON or built. */
export type SequenceScene =
  | string
  // (a scene's part has a `kind` too, and is the likeliest wrong guess: the compiler refuses one)
  | (Node & { readonly inside?: never; readonly options?: never });

export interface SequenceIssue {
  readonly code: string;
  readonly message: string;
  readonly hint?: string;
}

export interface SequenceResult {
  /** All of it is shown: nothing was left out, and there is something. */
  readonly ok: boolean;
  readonly issues: readonly SequenceIssue[];
}

export interface SequenceView {
  /** What the first one came to: a value, never a rejection. */
  readonly ready: Promise<SequenceResult>;
  /** Another sequence in the same place; the last one asked for is shown. */
  update(what: SequenceScene): Promise<SequenceResult>;
  /** What is shown and what is wrong, as text; `{ can: true }`: what there is. Never a rejection. */
  describe(options?: { readonly can?: boolean | string }): Promise<string>;
  dispose(): void;
}

/** Letters of only A, C, G and T (or U), N where unknown, are a nucleic acid's. */
const alphabetOf = (letters: string) =>
  /^[ACGTN-]+$/.test(letters) ? 'dna' : /^[ACGUN-]+$/.test(letters) ? 'rna' : 'protein';

function specOf(text: string): Node {
  const letters = readLetters(text);
  const b = createSeqSpec({ title: 'Sequence' });
  const data = b.data.sequence('sequence', { alphabet: alphabetOf(letters), letters });
  b.views.view('main', (v) => {
    const s = v.section('sequence', { of: data, layout: 'text', group: 10 });
    s.track('ruler', { label: '' }).layer('ruler', { type: 'ruler' });
    s.track('letters', { label: '' }).layer('letters', { type: 'letters', data });
  });
  return b.build();
}

export function mountSequence(target: string | HTMLElement, what: SequenceScene): SequenceView {
  const element = typeof target === 'string' ? document.getElementById(target.replace(/^#/, '')) : target;
  if (!element?.append)
    throw refuse('no-element', `No element ${typeof target === 'string' ? `with the id "${target}"` : 'given'}`);
  const read = (it: SequenceScene): Node => {
    if (typeof it === 'string') return specOf(it);
    if (isSeqSpec(it)) return it;
    if (it && typeof it === 'object' && 'ready' in it && 'plugin' in it)
      throw refuse(
        'not-a-sequence',
        "A view's sequence needs the structure's code: import { mountSequence } from molstar's build/view/molstar-view.js, not molstar-seq.js",
      );
    throw refuse(
      'not-a-sequence',
      `A sequence is its letters, mountSequence(element, 'MPNFSGNWK'), or a SeqViewSpec, an object whose root has the kind "spec"`,
    );
  };
  // (what is wrong with the call is thrown before anything is made)
  const first = read(what);
  const offs = [
    takeElement(element),
    markElement(
      element,
      () => view,
      (options) => viewer.describe(options, true),
    ),
  ];
  const giveBack = () => {
    for (const off of offs.splice(0)) off();
  };
  const make = () => createSeqViewer(DefaultSeqViewerSpec(), element);
  let viewer: SeqViewer;
  try {
    viewer = make();
  } catch (e) {
    giveBack();
    throw e;
  }
  let asked = 0;
  let isOver = false;
  const show = async (root: Node): Promise<SequenceResult> => {
    const turn = ++asked;
    const none = (code: string, message: string) => ({ ok: false, issues: [{ code: `seq.mount.${code}`, message }] });
    try {
      await viewer.load(root);
      if (!isOver && turn === asked) await viewer.settle();
    } catch (e) {
      return none('failed', (e as Error).message);
    }
    if (isOver) return none('disposed', 'It was disposed before this was shown');
    if (turn !== asked) return none('overtaken', 'Another was asked for meanwhile');
    // (what a spec says and this version does not read is left out of the picture without a word: the check says it)
    const found = [
      ...checkSeqSpec(root),
      ...viewer.modelIssues.value,
      ...viewer.store.issues.value,
      ...viewer.layoutIssues.value,
    ];
    const said = new Set<string>();
    const issues = found
      .filter((i) => !said.has(i.code + i.message) && said.add(i.code + i.message))
      .map(({ code, message, hint }) => ({ code, message, ...(hint ? { hint } : {}) }));
    const isEmpty = !viewer.view.resolved.value?.sections.length;
    // (a viewer keeps its picture under a spec that has none, legend and all: a new one has nothing of it)
    if (isEmpty) {
      viewer.retire();
      viewer = make();
      issues.push(...none('empty', 'Nothing is shown: the spec has no view with a section').issues);
    }
    return { ok: !isEmpty && found.every((i) => i.severity === 'info'), issues };
  };
  const view: SequenceView = {
    ready: show(first),
    describe: (options) => viewer.describe(options, true),
    update: (next) => (isOver ? show(first) : show(read(next))),
    dispose() {
      if (isOver) return;
      isOver = true;
      viewer.retire();
      giveBack();
    },
  };
  return view;
}
