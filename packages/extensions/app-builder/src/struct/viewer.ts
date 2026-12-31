/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The section Export › Web page (the package's `_spec`, From the viewer), a chunk: the form, what is in the package
// once it is made, and Save. Written with the JSX runtime's `jsx` (a `.ts` module).

import { derive } from '@molstar/core/reactive';
import type { StructPanelContext } from '@molstar/struct-viewer';
import { browserPorts } from '@molstar/struct-viewer/browser-ports';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Pending } from '@molstar/ui/components/button/pending';
import { FactList, FactRow } from '@molstar/ui/components/field/fact-row';
import { ViewHeading, ViewNote, ViewStack } from '@molstar/ui/components/view/blocks';
import { domView, onCleanup, Show } from '@molstar/ui/dom';
import { jsx } from '@molstar/ui/dom/jsx-runtime';
import { ParamsForm } from '@molstar/ui/forms/params/params-form';
import { AppModel, type AppPorts, sizeWord } from './app-model.js';
import type { AppItem, AppPackage } from './types.js';

const factOf = ({ name, size, isOwn, keys }: AppItem) =>
  jsx(FactRow, {
    label: name,
    value: [
      sizeWord(size),
      ...(isOwn ? ['your own file'] : []),
      ...(keys ? [`its address has a key (${keys.join(', ')})`] : []),
    ].join(', '),
  });

const contents = ({ items, gaps, steps }: AppPackage) =>
  jsx(ViewStack, {
    children: [
      jsx(ViewHeading, { children: steps ? `In the page, a story of ${steps} steps` : 'In the page' }),
      jsx(FactList, { label: 'In the page', children: items.map(factOf) }),
      ...(gaps.length
        ? [
            jsx(ViewHeading, { children: 'Not in the page' }),
            ...gaps.map(({ what, why }) => jsx(ViewNote, { children: `${what}: ${why}` })),
          ]
        : []),
      jsx(ViewNote, { children: 'Whoever has the page can take out all that is in it.' }),
    ],
  });

export const appSectionView = (ports?: AppPorts) =>
  domView<StructPanelContext>(({ ctx }) => {
    const model = new AppModel(ctx.plugin, ports ?? browserPorts());
    onCleanup(() => model.dispose());
    const say = (f: () => Promise<string>) => async () => {
      const text = await f();
      if (text) ctx.viewer.status.post(text);
    };
    const pending = new Pending();
    const make = pending.action('make', { label: 'Make the page', reason: model.reason, run: say(() => model.make()) });
    const save = pending.action('save', { label: 'Save', run: say(() => model.save()) });
    return jsx(ViewStack, {
      children: [
        jsx(ParamsForm, { form: model.form }),
        jsx(Show, {
          when: derive(model.made, (m) => !m),
          children: () =>
            jsx(ViewStack, {
              children: [
                jsx(ViewNote, {
                  children:
                    'A web page of this scene that needs no network, its snapshots told as a story. A start: its words, its look and its script are yours to change, by hand or by an agent.',
                }),
                jsx(ActionFooter, { action: make }),
              ],
            }),
        }),
        jsx(Show, {
          when: model.made,
          // what is in it and Save come below the form: into view
          children: (made: AppPackage) =>
            jsx('div', {
              ref: (el: HTMLElement) => queueMicrotask(() => el.scrollIntoView?.({ block: 'nearest' })),
              children: jsx(ViewStack, {
                children: [
                  contents(made),
                  jsx(ActionFooter, {
                    action: save,
                    info: `${made.file.name}, ${sizeWord(made.file.bytes.length)}`,
                    dismiss: { label: 'Make it again', onClick: () => model.clear() },
                  }),
                ],
              }),
            }),
        }),
      ],
    });
  });

export const AppSectionView = appSectionView();
