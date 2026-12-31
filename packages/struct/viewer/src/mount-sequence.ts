/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { listen } from '@molstar/core/reactive';
import { importWords } from '@molstar/struct-plugin';
import { isSeqSpec, markElement, readLetters, takeElement } from '@molstar/seq-viewer/sequence-call';
import type { SequenceResult, SequenceScene, SequenceView } from '@molstar/seq-viewer/mount-sequence';
import { elementOf, endWithView, type View } from './mount.js';
import { loadSequenceBand, mountSequenceBand, sequenceBandShown, sequenceOf } from './views/sequence/sequence-band.js';

// A sequence in a page's element: a view's structure's, linked with it, or letters and SeqViewSpecs (Seq*'s own
// `mountSequence`, loaded then).

export type { SequenceIssue, SequenceResult, SequenceScene, SequenceView } from '@molstar/seq-viewer/mount-sequence';

const refuse = (code: string, message: string) => Object.assign(new Error(message), { code: `struct.mount.${code}` });
const failed = (code: string, message: string): SequenceResult => ({
  ok: false,
  issues: [{ code: `struct.mount.${code}`, message }],
});

const Disposed = failed('disposed', 'The view was disposed, or could not be made');

/**
 * `mountSequence('letters', mount('app', structure('1cbs')))`: the structure's sequence, one with the picture in hover,
 * selection and focus, until either is disposed. `mountSequence('letters', 'MPNFSGNWK')`: letters of one's own.
 */
export function mountSequence(target: string | HTMLElement, what: View<never> | SequenceScene): SequenceView {
  const element = elementOf(target);
  const offs: (() => void)[] = [];
  let isOver = false;
  let over = () => {};
  const isEnded = new Promise<undefined>((r) => (over = () => r(undefined)));
  // (run at once for a view already disposed)
  const end = () => {
    isOver = true;
    for (const off of offs.splice(0).reverse()) off();
    over();
  };
  const forget = endWithView(what, end);
  if (!forget) return lettersOf(element, what as SequenceScene);
  const view = what as View<never>;
  if (!isOver) {
    try {
      offs.push(takeElement(element));
      // a view's plugin has one sequence viewer, which a second band would take from the first
      if (WithSequence.has(view))
        throw refuse(
          'sequence-taken',
          'This view has its sequence in another element: `dispose()` that one first, or mount a second view',
        );
    } catch (e) {
      forget();
      end();
      throw e;
    }
    WithSequence.add(view);
    offs.push(
      () => WithSequence.delete(view),
      markElement(
        element,
        () => sequence,
        (options) => sequence.describe(options),
      ),
    );
  }
  const sequence: SequenceView = {
    ready: showOf(view, element, offs, isEnded, () => isOver),
    update() {
      throw refuse('sequence-of-view', "This sequence is a view's: change the view, view.update(…), and it follows");
    },
    // (it is a part of the view, which says what is selected in both)
    describe: (options) => view.describe(options),
    dispose() {
      forget();
      end();
    },
  };
  return sequence;
}

const WithSequence = new WeakSet<object>();

/** The band in `element` while the view has a sequence to show; what the first scene came to. */
async function showOf(
  view: View<never>,
  element: HTMLElement,
  offs: (() => void)[],
  isEnded: Promise<undefined>,
  isOver: () => boolean,
): Promise<SequenceResult> {
  const plugin = await Promise.race([view.plugin, isEnded]);
  if (!plugin || isOver()) return Disposed;
  const model = sequenceOf(plugin);
  if (!model) {
    const line = importWords('Sequence', '@molstar/struct-plugin/default');
    return failed(
      'no-sequence',
      `This view's mount has not the feature Sequence. Make one that has: createMount([Parts, MolViewSpec], { features: [Sequence] }), after ${line}`,
    );
  }
  // (a mount's waits for this: its code is loaded for a page that shows it)
  const wanted = model.want();
  const shown = sequenceBandShown(plugin);
  let band: { dispose(): void } | undefined;
  const follow = () => {
    if (!!band === shown.value) return;
    band?.dispose();
    band = shown.value ? mountSequenceBand(plugin, element) : undefined;
  };
  offs.push(listen(shown, follow), () => band?.dispose());
  follow();
  const said = await Promise.race([view.ready, isEnded]);
  await Promise.race([wanted, isEnded]);
  if (said && !shown.value) await Promise.race([plugin.settle(), isEnded]);
  if (!said || isOver()) return Disposed;
  if (shown.value) {
    // (its code comes with the first one: one that does not load says so in the element, and here)
    const why = await loadSequenceBand().then(
      () => undefined,
      (e: Error) => e.message,
    );
    return why === undefined ? { ok: true, issues: [] } : failed('sequence-not-loaded', why);
  }
  const none = failed('no-sequence-shown', 'The view shows no structure with a chain that has a sequence');
  return { ok: false, issues: [...(said.ok ? [] : said.issues), ...none.issues] };
}

function checkSequence(what: unknown): void {
  if (typeof what === 'string') readLetters(what);
  else if (!isSeqSpec(what))
    throw refuse(
      'not-a-sequence',
      "This is no sequence. A structure's is had of its view: mountSequence(element, mount('app', structure('1cbs'))). One of your own: its letters, mountSequence(element, 'MPNFSGNWK'), or a SeqViewSpec",
    );
}

function lettersOf(element: HTMLElement, what: SequenceScene): SequenceView {
  checkSequence(what);
  const giveBack = takeElement(element);
  const unmark = markElement(
    element,
    () => sequence,
    (options) => sequence.describe(options),
  );
  let made: SequenceView | undefined;
  let last = what;
  let isOver = false;
  const over = failed('disposed', 'It was disposed before this was shown');
  const ready = (async (): Promise<SequenceResult> => {
    const { mountSequence: mount } = await import('@molstar/seq-viewer/mount-sequence');
    if (isOver) return over;
    try {
      // (Seq*'s own takes the element for itself: nothing runs between)
      giveBack();
      made = mount(element, last);
    } catch (e) {
      const { code = 'struct.mount.failed', message } = e as { code?: string; message: string };
      console.warn(`[molstar] ${message}`);
      return { ok: false, issues: [{ code, message }] };
    }
    return made.ready;
  })();
  const sequence: SequenceView = {
    ready,
    update(next) {
      checkSequence(next);
      if (made) return made.update(next);
      last = next;
      return isOver ? Promise.resolve(over) : ready;
    },
    async describe(options) {
      if (isOver) return over.issues[0].message;
      const { issues } = await ready;
      return made ? made.describe(options) : issues.map((i) => `problem: ${i.message}`).join('\n');
    },
    dispose() {
      unmark();
      if (!isOver && !made) giveBack();
      isOver = true;
      made?.dispose();
    },
  };
  return sequence;
}
