/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Help view (viewer › Help): a fill view, its search in a `ViewToolbar` over the scroll, then `@molstar/ui`'s
// `HelpView` over the model: the Basics, the clicks on the canvas by mode, the camera's gestures, the keys that work
// everywhere, the command keys by area and scope with Change keys. What a change of keys said goes to the status line
// too. A chunk of its own (`help-tab.ts`).

import { derive } from '@molstar/core/reactive';
import { HelpView } from '@molstar/ui/commands/help-view';
import { formatChord } from '@molstar/ui/keys/keys';
import type { InputBinding } from '@molstar/ui/commands/keys-model';
import { Button } from '@molstar/ui/components/button/button';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { domView, For, onCleanup, watch } from '@molstar/ui/dom';
import { PinnedHeader } from '@molstar/ui/components/view/pinned-header';
import { ViewHeading, ViewToolbar } from '@molstar/ui/components/view/blocks';
import type { BuiltInViewContext as StructViewContext } from '../../spec.js';
import { StatusBadge } from '../status-badge.js';
import { type HelpBasic, HelpModel, type HelpReaders } from './help-model.js';

/** The keys that work everywhere in the viewer (its Escape ladder, the focus's Tab). */
const Everywhere: readonly InputBinding[] = [
  { action: 'Close what is on top: a field, the tool, a menu, a panel', input: ['Esc'] },
  { action: 'Next control', input: ['Tab'], or: ['Shift', 'Tab'] },
];

function Basic(props: { model: HelpModel; basic: HelpBasic }) {
  const { model, basic: b } = props;
  const keys = derive(model.keys.manager.keymap.layers, () =>
    model
      .basicKeys(b)
      .map((k) => formatChord(k))
      .join(', '),
  );
  return (
    <div
      class="msui-block"
      data-help-basic={b.id}
      style="display: flex; flex-wrap: wrap; align-items: baseline; gap: var(--msui-space-1) var(--msui-space-2); min-width: 0;"
    >
      <div style="flex: 1 1 12em; min-width: 0; overflow-wrap: anywhere;">
        <strong>{b.title}</strong> {b.text}
        <span class="msui-muted" hidden={derive(keys, (k) => !k)}>
          {' ('}
          <span dir="ltr">{keys}</span>)
        </span>
      </div>
      {b.action && model.offers(b.action.command, b.action.args) ? (
        <Button size="xs" variant="ghost" onClick={() => void model.run(b.action!.command, b.action!.args ?? {})}>
          {b.action.label}
        </Button>
      ) : null}
    </div>
  );
}

/** A key scope in the viewer's words: the canvas, a panel by its id. */
const keyScope = (scope: string) =>
  scope === 'global' ? undefined : scope === 'canvas' ? 'on the canvas' : `in ${scope.replace(/^panel:/, '')}`;

/** The panel over the engine's and the plugin's readers (`help-tab.ts` hands them in). */
export const helpPanel = (readers: HelpReaders) =>
  domView<StructViewContext>(({ ctx }) => {
    const { plugin, viewer } = ctx;
    const model = new HelpModel(plugin, (id, args) => viewer.run(id, args ?? {}), readers);
    onCleanup(() => model.dispose());
    // what a change of keys said, also as a status line, shown and not said: the help view says it (one path speaks)
    let said = '';
    watch([model.keys.said], () => {
      const text = model.keys.said.value;
      if (text && text !== said) viewer.status.post(text.trim(), 'info', { spoken: false });
      said = text;
    });
    return (
      <div style="display: flex; flex-direction: column; height: 100%; min-height: 0;" data-help-panel="">
        {/* the search stays while the keys scroll (a fill view: `ViewToolbar` over its scroll, styles §8.4) */}
        <PinnedHeader
          header={
            <ViewToolbar label="Help">
              <TextInput
                search
                aria-label="Search keys and help"
                placeholder="Search keys and help"
                value={model.keys.query}
                onInput={(v: string) => model.keys.query.set(v)}
              />
            </ViewToolbar>
          }
        >
          <HelpView
            keys={model.keys}
            tables={model.clicks}
            bindings={[model.camera]}
            global={Everywhere}
            labels={{ scope: keyScope }}
            introMatches={derive(model.basics, (b) => b.length > 0)}
            intro={() => (
              <section aria-label="Basics">
                {viewer.spec.badge ? (
                  <div class="msui-block" data-help-badge="">
                    <StatusBadge text={viewer.spec.badge} /> Struct* is new and still being tested: feedback is welcome,
                    and Mol*’s v5 viewer stays available.
                  </div>
                ) : null}
                <ViewHeading>Basics</ViewHeading>
                <For each={model.basics} by={(b) => b.id}>
                  {(b) => <Basic model={model} basic={b} />}
                </For>
              </section>
            )}
          />
        </PinnedHeader>
      </div>
    );
  });
