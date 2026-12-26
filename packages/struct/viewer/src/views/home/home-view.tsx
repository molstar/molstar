/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Home as a rail tab (viewer › Home): the session line while something is loaded, one well per load action of the
// composition (its form through `ParamsForm`, its one action in the well's footer), the extensions' import sections,
// and a footer to the command menu. All state is `HomeModel`'s; this only draws it.

import { derive, State } from '@molstar/core/reactive';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Button } from '@molstar/ui/components/button/button';
import { formatChord } from '@molstar/ui/keys/keys';
import { CutText } from '@molstar/ui/components/cut-text/cut-text';
import { Expandable, ExpandableList } from '@molstar/ui/components/expandable/expandable';
import { Icon } from '@molstar/ui/components/icon/icon';
import type { ContentState } from '@molstar/ui/components/content/content-state';
import { ViewContent } from '@molstar/ui/components/content/view-content';
import { ParamsForm } from '@molstar/ui/forms/params/params-form';
import { domView, dropTarget, For, onCleanup, Show } from '@molstar/ui/dom';
import { leadsTo } from '../leads.js';
import { SectionList } from '@molstar/ui/shell/section-list';
import { ViewFooter, ViewStack, ViewToolbar } from '@molstar/ui/components/view/blocks';
import { ViewRow } from '@molstar/ui/components/view/row';
import { commandKey } from '../../keys.js';
import { loadingWords } from '../../loading-words.js';
import { focusedIn } from '../../root.js';
import type { BuiltInViewContext as StructViewContext } from '../../spec.js';
import { cannotRead } from '../read-files.js';
import { type HomeModel, type HomeWell, HomeModel as Model } from './home-model.js';

/**
 * One load action as a well: its title (its description the header's tooltip: a header has no room for it), opened its
 * description a short muted line over its form, then its action. Open files takes drops.
 */
function Well(props: { model: HomeModel; well: HomeWell; focus: () => boolean }) {
  const { model, well } = props;
  const form = well.form;
  const open = new State(well.open);
  const el = (
    <Expandable
      title={
        <span
          data-tip={
            well.files
              ? `${well.action.description} Readable: ${model.formats()}.`
              : well.action.description || undefined
          }
        >
          <CutText text={well.action.title} part />
        </span>
      }
      fixedTitle
      onToggle={(o) => well.setOpen(o)}
      open={open}
      footer={well.load ? () => <ActionFooter action={well.load} /> : undefined}
    >
      {() => (
        <ViewStack>
          {well.action.description ? (
            <p class="msui-muted msui-block" data-home-description="">
              {well.action.description}
            </p>
          ) : null}
          {form ? <ParamsForm form={form} /> : null}
          {/* its files are its action, so the well has no footer to show it at work */}
          {well.files ? (
            <For each={model.opening}>
              {(files) => (
                <ViewContent
                  state={derive(
                    model.opening,
                    ([first]): ContentState<never> => ({
                      state: 'loading',
                      what: files === first ? `Opening ${files.what}…` : `Waiting: ${files.what}`,
                      cancel: files.cancel,
                    }),
                  )}
                >
                  {() => null}
                </ViewContent>
              )}
            </For>
          ) : null}
        </ViewStack>
      )}
    </Expandable>
  ) as HTMLElement;
  // Open files: a drop on the well opens the files (one step for all of them)
  if (well.files)
    dropTarget(el, {
      onDrop: (files) => {
        // open, to show them on their way
        open.set(true);
        well.setOpen(true);
        void model.openFiles(files);
      },
    });
  el.setAttribute('data-well', well.action.command);
  // an empty viewer: the first well's field has the focus, so opening an entry is two steps (viewer › Home)
  if (props.well.open)
    queueMicrotask(() => {
      if (props.focus())
        el.querySelector<HTMLElement>('input:not([type="file"]), textarea')?.focus({ preventScroll: true });
    });
  return el;
}

/** The default Home (a `rail-tab` part's view). */
export const HomeView = domView<StructViewContext>(({ ctx }) => {
  const model = new Model({
    plugin: ctx.plugin,
    shows: () => ctx.around.inFront(),
    cannotRead: cannotRead(ctx.viewer),
    openScene: () => void (leadsTo(ctx.plugin, 'scene') && ctx.viewer.run('view.open', { view: 'scene' })),
  });
  onCleanup(() => model.dispose());
  const commands = ctx.around.commands;
  const loading = loadingWords(ctx.plugin);
  const menuKey = commandKey(ctx.plugin, 'view.open-commands');
  const empty = () => ctx.plugin.models.scene.roots.value.length === 0 && ctx.around.inFront();
  // never from the page: the focus is in the viewer already, or nowhere on a page that is the viewer's
  const mayFocus = () => {
    const at = focusedIn(ctx.viewer.root);
    if (at && at !== document.body) return ctx.viewer.root.contains(at);
    return ctx.viewer.spec.autofocus === true;
  };
  return (
    <>
      <ViewStack gap="sections">
        {model.hasSession ? (
          <div data-home-session="">
            <ViewRow
              icon="box"
              label={derive([model.session, loading], (s, what) => s?.text ?? what ?? 'Nothing loaded')}
              description={derive([model.session, loading], (s, what) =>
                s || what ? '' : 'Load an entry, or drop a file here',
              )}
              trailing={
                <Show when={derive(model.session, (s) => !!s)}>
                  {() => (
                    <Button
                      variant="ghost"
                      size="xs"
                      rowState
                      title="Remove everything loaded (Undo brings it back)"
                      onClick={() => void model.clear()}
                    >
                      Clear
                    </Button>
                  )}
                </Show>
              }
            />
          </div>
        ) : null}
        <ExpandableList>
          <For each={model.wells} by={(w) => w.id}>
            {(well) => <Well model={model} well={well} focus={() => empty() && mayFocus()} />}
          </For>
        </ExpandableList>
        <SectionList shell={ctx.shell} slot="home-import" ctx={ctx} collapsed />
      </ViewStack>
      <Show when={commands}>
        {(item) => (
          <ViewFooter>
            <ViewToolbar label="Commands">
              <Button
                variant="ghost"
                icon={<Icon name="command" />}
                title="Open the command menu"
                action={item}
                source={ctx.plugin.commands}
              >
                Search every command
                {/* the key a hint (styles §10): the menu's caps (its footer module) stay out of the app's start */}
                <span
                  aria-hidden="true"
                  data-home-key=""
                  data-key-hint={derive(menuKey, (k) => (k ? formatChord(k) : undefined))}
                />
              </Button>
            </ViewToolbar>
          </ViewFooter>
        )}
      </Show>
    </>
  );
});
