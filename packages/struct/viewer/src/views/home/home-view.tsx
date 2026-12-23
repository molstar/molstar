/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Home as a rail tab (viewer › Home): the session line while something is loaded, one well per load action of the
// composition (its form through `ParamsForm`, its one action in the well's footer), the extensions' import sections,
// and a footer to the command menu. All state is `HomeModel`'s; this only draws it.

import { derive } from '@molstar/core/reactive';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Button } from '@molstar/ui/components/button/button';
import { ariaKeyShortcut, formatChord } from '@molstar/ui/keys/keys';
import { Expandable, ExpandableList } from '@molstar/ui/components/expandable/expandable';
import { Icon } from '@molstar/ui/components/icon/icon';
import { ParamsForm } from '@molstar/ui/forms/params/params-form';
import { domView, dropTarget, For, onCleanup, Show } from '@molstar/ui/dom';
import { findView } from '@molstar/ui/shell/layout';
import { SectionList } from '@molstar/ui/shell/section-list';
import { ViewFooter, ViewStack, ViewToolbar } from '@molstar/ui/components/view/blocks';
import { ViewRow } from '@molstar/ui/components/view/row';
import { commandKey } from '../../keys.js';
import type { StructViewContext } from '../../spec.js';
import { type HomeModel, type HomeWell, HomeModel as Model } from './home-model.js';

/**
 * One load action as a well: its title (its description the header's tooltip: a header has no room for it), opened its
 * description a short muted line over its form, then its action. Open files takes drops.
 */
function Well(props: { model: HomeModel; well: HomeWell; focus: () => boolean }) {
  const { model, well } = props;
  const form = well.form;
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
          {well.action.title}
        </span>
      }
      fixedTitle
      onToggle={(o) => well.setOpen(o)}
      open={well.open}
      footer={
        well.label
          ? () => <ActionFooter label={well.label} busy={well.busy} onApply={() => void well.run()} />
          : undefined
      }
    >
      {() => (
        <ViewStack>
          {well.action.description ? (
            <p class="msui-muted msui-block" data-home-description="">
              {well.action.description}
            </p>
          ) : null}
          {form ? <ParamsForm form={form} /> : null}
        </ViewStack>
      )}
    </Expandable>
  ) as HTMLElement;
  // Open files: a drop on the well opens the files (one step for all of them)
  if (well.files) dropTarget(el, { onDrop: (files) => void model.openFiles(files) });
  el.setAttribute('data-well', well.action.command);
  // an empty viewer: the first well's field has the focus, so opening an entry is two steps
  if (props.well.open)
    queueMicrotask(() => {
      if (props.focus())
        el.querySelector<HTMLElement>('input:not([type="file"]), textarea')?.focus({ preventScroll: true });
    });
  return el;
}

/** Whether Home is the view the person is looking at: the active tab of its group, not folded. */
function shows(ctx: StructViewContext): boolean {
  const found = findView(ctx.shell.layout.value, ctx.ref);
  return !!found && found.group.active === ctx.ref && !found.group.fold;
}

/** The default Home (a `rail-tab` part's view). */
export const HomeView = domView<StructViewContext>(({ ctx }) => {
  const model = new Model({
    plugin: ctx.plugin,
    shows: () => shows(ctx),
    openScene: () => void ctx.viewer.run('view.open', { view: 'scene' }),
  });
  onCleanup(() => model.dispose());
  const commands = derive(ctx.shell.railItems, (items) => items.find((i) => i.id === 'core.rail.commands'));
  const menuKey = commandKey(ctx.plugin, 'view.open-commands');
  const empty = () => ctx.plugin.models.scene.roots.value.length === 0 && shows(ctx);
  return (
    <>
      <ViewStack gap="sections">
        <Show when={model.session}>
          {(session) => (
            <div data-home-session="">
              <ViewRow
                icon="box"
                label={session.text}
                trailing={
                  <Button
                    variant="ghost"
                    size="xs"
                    rowState
                    title="Remove everything loaded (Undo brings it back)"
                    onClick={() => void model.clear()}
                  >
                    Clear
                  </Button>
                }
              />
            </div>
          )}
        </Show>
        <ExpandableList>
          <For each={model.wells} by={(w) => w.id}>
            {(well) => <Well model={model} well={well} focus={empty} />}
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
                // its key, beside it as text: the button's shortcut (ui's styles §10)
                aria-keyshortcuts={derive(menuKey, (k) => k && ariaKeyShortcut(k))}
                onClick={(e: MouseEvent) => item.run?.(e.currentTarget as Element)}
              >
                Search every command
              </Button>
              {/* the key as text: the menu's caps (its footer module) stay out of the app's start */}
              <span>{derive(menuKey, (k) => (k ? formatChord(k) : ''))}</span>
            </ViewToolbar>
          </ViewFooter>
        )}
      </Show>
    </>
  );
});
