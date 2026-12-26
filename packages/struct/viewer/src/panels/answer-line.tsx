/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The line of the answers and a file's question (viewer › Hosts › Panels alone, Answers): one of a page's mounted parts
// shows it, its own element's where there is one, else the part pressed last.

import { derive, State } from '@molstar/core/reactive';
import type { StructPlugin } from '@molstar/struct-plugin';
import { type Child, onCleanup, Show } from '@molstar/ui/dom';
import { LoadOnce } from '@molstar/ui/load-once';
import { StatusLine } from '@molstar/ui/status/status-line';
import type { StatusModel } from '@molstar/ui/status/status-model';
import { type hostsPromptOf, onScreen } from '../hosts-request.js';

export interface AnswerLine {
  /** A part mounted; `own`: the line's own element, which has it while it is there. Returns what takes the part away. */
  add(id: string, own?: boolean): () => void;
  /** A part pressed: the line goes to it. */
  pressed(id: string): void;
  /** The line and the question, while they are in the part `id`. */
  view(id: string): Child;
}

export function answerLine(
  plugin: StructPlugin,
  status: StatusModel,
  prompt: ReturnType<typeof hostsPromptOf>,
): AnswerLine {
  const parts = new Map<string, boolean>();
  const at = new State<string | undefined>(undefined);
  const place = (pressed?: string) => {
    const own = [...parts].find(([, is]) => is)?.[0];
    const now = at.value;
    at.set(own ?? pressed ?? (now !== undefined && parts.has(now) ? now : [...parts.keys()][0]));
  };
  // few files ask: what draws the question (a toolbar) comes with the first that does
  const asking = new LoadOnce(() => import('../hosts-prompt.js'));
  const Question = ({ of }: { of: NonNullable<typeof prompt> }) => (
    <Show when={derive(asking.state, () => asking.value)}>
      {({ HostsPrompt }) => <HostsPrompt prompt={of} asks={() => !of.followed} />}
    </Show>
  );
  const Line = () => {
    const el = (
      <div data-panel-status="">
        {prompt ? <Question of={prompt} /> : null}
        <StatusLine status={status} source={plugin.commands} />
      </div>
    ) as HTMLElement;
    if (prompt) {
      const drawn = () => prompt.drawn(() => onScreen(el));
      let gone = drawn();
      const ask = async (r: unknown) => {
        if (!r || prompt.followed) return;
        try {
          await asking.load();
          // an open waits for the answer: the question is brought into the window
          queueMicrotask(() => el.scrollIntoView?.({ block: 'nearest' }));
        } catch {
          // it cannot be asked: what waits is answered no
          gone();
          prompt.left();
          gone = drawn();
        }
      };
      const seen = prompt.shown.subscribe((r) => void ask(r));
      onCleanup(() => {
        gone();
        seen.unsubscribe();
        // one that moves is asked again in its next place
        queueMicrotask(() => prompt.left());
      });
    }
    return el;
  };
  return {
    add(id, own = false) {
      parts.set(id, own);
      place();
      return () => {
        parts.delete(id);
        place();
      };
    },
    pressed: place,
    view: (id) => <Show when={derive(at, (now) => now === id)}>{() => <Line />}</Show>,
  };
}
