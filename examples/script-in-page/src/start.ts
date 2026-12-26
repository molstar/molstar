/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { mount, pymol, run, type ViewResult } from '@molstar/command-language-extension/mount';
import { Begin, Count, Exercises } from './practical.js';

/** The picture follows what is written; what does not read is said by its line, and the picture stays. */
export async function start(file = '../../../data/examples/1cbs_full.bcif') {
  const element = <T extends HTMLElement>(id: string) => document.getElementById(id) as T;
  const text = element<HTMLTextAreaElement>('commands');
  const said = element('said');
  // the course's own copy, by the name the commands have for it
  const files = [{ name: '1cbs.bcif', data: new Uint8Array(await (await fetch(file)).arrayBuffer()) }];
  const picture = () => pymol(text.value, { files });

  const tell = ({ issues, overtaken }: ViewResult) => {
    if (!overtaken) said.textContent = issues.map((i) => [i.message, i.hint].filter(Boolean).join('\n')).join('\n');
  };
  text.value = Begin;
  const view = mount('picture', picture(), { name: 'Retinoic acid in its carrier protein' });
  void view.ready.then(tell);
  const show = async () => tell(await view.update(picture()));

  let typing: ReturnType<typeof setTimeout> | undefined;
  text.addEventListener('input', () => {
    clearTimeout(typing);
    typing = setTimeout(show, 400);
  });
  for (const button of document.querySelectorAll<HTMLButtonElement>('button[value]'))
    button.addEventListener('click', () => {
      text.value = `${text.value.trimEnd()}\n${Exercises[button.value]}`;
      text.scrollTop = text.scrollHeight;
      void show();
    });

  const count = async () => {
    const { outputs, issues } = await run(view, pymol(Count));
    const answer = outputs.find((o) => o.kind === 'value')?.text ?? issues[0]?.message;
    element('answer').textContent = answer ?? '';
  };
  element('count').addEventListener('click', count);
  return { view, show, count };
}
