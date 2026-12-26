/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The unknown-hosts prompt (viewer › Stage › Hosts; plugin › Security › Files): opening a file (a session, a story)
// whose locations name hosts outside the list asks once, before anything changes, in the stage's bottom row: each host
// and what it serves, Allow once or Cancel (`plugin.models.hostsPrompt`'s pending request). It stays until answered:
// the open waits for it.

import { derive } from '@molstar/core/reactive';
import { Toolbar, type ToolbarGroup } from '@molstar/ui/components/toolbar/toolbar';
import { type Child, Show } from '@molstar/ui/dom';
import type { StageModel } from '@molstar/ui/stage/stage-model';
import type { StructPlugin } from '@molstar/struct-plugin';
import { framePiece } from './frame.js';
import { hostsPromptOf, onScreen, type Prompt } from './hosts-request.js';
import type { StructViewer } from './viewer.js';

export interface HostsPromptChrome {
  /** The stage's bottom-row slot `hosts`. */
  readonly row: Readonly<Record<string, () => Child>>;
  dispose(): void;
}

/** The prompt's groups for a request: Allow once (naming the hosts and what each serves) and Cancel. */
export function hostsPromptGroups(
  request: { readonly id: number; readonly summary: string },
  answer: (id: number, a: 'allow' | 'cancel') => void,
): ToolbarGroup[] {
  return [
    {
      id: 'hosts',
      label: `This file reads from hosts not on the list: ${request.summary}`,
      items: [
        {
          id: 'allow',
          icon: 'shield',
          caption: `Allow once: ${request.summary}`,
          // what the person allows: read whole, never cut, wrapping on a narrow stage (a cut caption is whole only on
          // hover, never on touch)
          captionWhole: true,
          // its name holds its caption whole (label in name), so a name read as caption then label never says the hosts twice
          label: `Allow once: ${request.summary} (these hosts, for this file)`,
          run: () => answer(request.id, 'allow'),
        },
        {
          id: 'cancel',
          icon: 'x',
          caption: 'Cancel',
          label: 'Cancel: nothing of the file opens',
          run: () => answer(request.id, 'cancel'),
        },
      ],
    },
  ];
}

/** The request on show, its two answers; `asks`: whether it is asked here (default yes). */
export function HostsPrompt(props: { prompt: Prompt; asks?: () => boolean }) {
  const { prompt } = props;
  const answer = (id: number, a: 'allow' | 'cancel') => void prompt.answer(id, a);
  return (
    <Show when={derive(prompt.shown, (r) => (props.asks?.() === false ? undefined : r))}>
      {(r) => (
        <Toolbar
          groups={hostsPromptGroups(r, answer)}
          elevated
          grouping="separators"
          menuSide="above"
          aria-label="Unknown hosts"
        />
      )}
    </Show>
  );
}

/** The prompt on a stage; none without the security feature's prompt (a headless or embedded plugin refuses per read). */
export function hostsPromptChrome(plugin: StructPlugin, stage: StageModel, viewer?: StructViewer): HostsPromptChrome {
  const prompt = hostsPromptOf(plugin);
  if (!prompt) return { row: {}, dispose() {} };
  const sub = prompt.shown.subscribe((r) => stage.showInRow('hosts', r !== undefined));
  const gone = prompt.drawn(() => !viewer || onScreen(viewer.root));
  const own = () => <HostsPrompt prompt={prompt} />;
  return {
    row: {
      hosts: () => (
        <div data-hosts-prompt="">{viewer ? framePiece(viewer, 'core.frame.hosts-prompt', prompt, own) : own()}</div>
      ),
    },
    dispose() {
      sub.unsubscribe();
      stage.showInRow('hosts', false);
      gone();
      // nobody left to ask
      prompt.left();
    },
  };
}
