/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Settings mock's two views: the Settings page (preferences by area, a search, extensions' sections, the Storage
// view; views.md, Settings) and the Canvas settings card (the look by section, then "This device"; canvas.md, The look
// and the device). Every section is a well with its "N changed" meta and, in its footer, Set defaults. Every edit runs
// a command: `settings.set` (a preference, no undo step) or `canvas.set` (the look, one undo step).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Button } from '@molstar/ui/components/button/button';
import { Expandable, ExpandableList } from '@molstar/ui/components/expandable/expandable';
import type { IconName } from '@molstar/ui/components/icon/icon';
import { ParamsForm, searchParams } from '@molstar/ui/components/params/params-form';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { type Child, domView, For, onCleanup, Show, watch } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ShellModel, type ShellViewDef } from '@molstar/ui/shell/shell-model';
import { ViewEmpty, ViewFrame, ViewRow, ViewStack, ViewToolbar } from '@molstar/ui/shell/view-frame';
import { type Area, changedKeys, deviceCardKeys, lookSections, pick, prefAreas } from './settings-params.js';
import { ageText, bytesText, type SettingsMock, type StoreItem } from './settings-model.js';

type Scope = 'prefs' | 'look';

/** A form over some of an area's params, bound to the mock's state: its edits are the mock's, it follows the rest. */
function areaForm(mock: SettingsMock, scope: Scope, area: Area, keys?: readonly string[]) {
  const state = scope === 'prefs' ? mock.prefs : mock.look;
  const params = (keys ? pick(area.params, keys) : area.params) as PD.Params;
  const valuesOf = () => (keys ? pick(state.value[area.id], keys) : state.value[area.id]);
  const form = new ParamsFormModel(params, valuesOf() as any, {
    onChange: (values: any, changed) => mock.edit(scope, area.id, changed, values[changed]),
  });
  // The form follows the state when it changes elsewhere (an undo, another view, a command), never mid-edit (EC-42).
  watch([state], () => {
    if (!mock.editing(scope, area.id)) form.load(valuesOf() as any);
  });
  return { form, params };
}

const changedMeta = (form: ParamsFormModel<any>, params: PD.Params) =>
  derive(form.values, (v) => {
    const n = changedKeys(params, v).length;
    return n ? `${n} changed` : '';
  });

/**
 * One section as a well (visual-language B7): its title, "N changed" muted on the trailing side, the form, and in its
 * footer the one action, Set defaults (a setting applies as it is made, so it has no Apply).
 */
function AreaWell(props: {
  mock: SettingsMock;
  scope: Scope;
  area: Area;
  form: ParamsFormModel<any>;
  params: PD.Params;
  open: State<boolean> | ReadonlyState<boolean>;
  onToggle?(open: boolean): void;
  search?: ReadonlyState<ReturnType<typeof searchParams>>;
  info?: string;
}) {
  const { mock, scope, area, form, params } = props;
  const none = derive(form.values, (v) => changedKeys(params, v).length === 0);
  return (
    <Expandable
      title={area.title}
      open={props.open}
      onToggle={props.onToggle}
      trailing={changedMeta(form, params)}
      footer={() => (
        <ActionFooter
          label="Set defaults"
          info={props.info}
          disabled={none}
          onApply={() => mock.setDefaults(scope, { ...area, params })}
        />
      )}
    >
      {() => <ParamsForm form={form} search={props.search} units={area.units} />}
    </Expandable>
  );
}

// --- The Settings page ---

const storeIcon: Record<StoreItem['id'], IconName> = {
  settings: 'settings',
  keymap: 'keyboard',
  layout: 'panel-right',
  recents: 'history',
  presets: 'sliders-horizontal',
  sessions: 'save',
};

function StoreRow(props: { mock: SettingsMock; item: StoreItem }) {
  const { mock, item } = props;
  const facts = [
    item.count === undefined ? undefined : `${item.count} ${item.count === 1 ? 'item' : 'items'}`,
    bytesText(item.bytes),
    ageText(item.at),
  ]
    .filter(Boolean)
    .join(' · ');
  return (
    <ViewRow
      icon={storeIcon[item.id]}
      label={item.label}
      description={facts}
      trailing={
        <Button
          size="xs"
          variant="ghost"
          title={`Forget ${item.label.toLowerCase()}: what this browser keeps of it`}
          onClick={() => mock.forget(item.id)}
        >
          {derive(mock.confirming, (c) => (c === item.id ? 'Confirm' : 'Forget'))}
        </Button>
      }
    />
  );
}

/** What this browser keeps (F-STORE-3): each store with its size and age, Forget, Forget everything. */
function StorageWell(props: { mock: SettingsMock; open: State<boolean> }) {
  const { mock } = props;
  const total = derive([mock.hasStore, mock.storage], (has, items) =>
    has && items.length ? bytesText(items.reduce((n, s) => n + s.bytes, 0)) : '',
  );
  return (
    <Expandable
      title="Storage"
      open={props.open}
      trailing={total}
      footer={() => (
        <Show when={mock.hasStore}>
          {() => (
            <ActionFooter
              label={derive(mock.confirming, (c) => (c === 'all' ? 'Confirm' : 'Forget everything'))}
              info={derive(mock.confirming, (c) => (c ? 'This cannot be undone' : ''))}
              disabled={derive(mock.storage, (s) => s.length === 0)}
              onApply={() => mock.forget('all')}
            />
          )}
        </Show>
      )}
    >
      {() => (
        <Show when={mock.hasStore} fallback={() => <ViewEmpty>This viewer keeps nothing between visits.</ViewEmpty>}>
          {() => (
            <Show
              when={derive(mock.storage, (s) => s.length > 0)}
              fallback={() => <ViewEmpty>Nothing is kept yet. Your changes will be kept here.</ViewEmpty>}
            >
              {() => (
                <div class="msui-list" data-mock="storage">
                  <For each={mock.storage} by={(s) => `${s.id}:${s.bytes}:${s.at}`}>
                    {(item) => <StoreRow mock={mock} item={item} />}
                  </For>
                </div>
              )}
            </Show>
          )}
        </Show>
      )}
    </Expandable>
  );
}

/** The page's body: a search, the areas as wells (the first open), extensions' sections, then Storage. */
export function SettingsPage(props: { mock: SettingsMock; query: State<string>; open?: readonly string[] }) {
  const { mock, query } = props;
  const open = new Set(props.open ?? [prefAreas[0].id]);
  const searching = derive(query, (t) => t.trim().length > 0);
  const hiddens: ReadonlyState<boolean>[] = [];

  const wells = prefAreas.map((area) => {
    const { form, params } = areaForm(mock, 'prefs', area);
    // One walk per query and values; the area's title takes the words it contains (a search for "camera" shows it whole).
    const search = derive([query, form.values], (t, values) =>
      searchParams(area.params, t, { values, scope: area.title }),
    );
    const hidden = derive(search, (s) => !!s && !s.any);
    hiddens.push(hidden);
    const own = new State(open.has(area.id));
    // The person's own fold, which a search opens over and lets go back to after.
    const shown = derive([own, searching], (o, s) => o || s);
    return (
      <div hidden={hidden} data-settings-area={area.id}>
        <AreaWell
          mock={mock}
          scope="prefs"
          area={area}
          form={form}
          params={params}
          open={shown}
          onToggle={(o) => own.set(o)}
          search={search}
          info={area.extension ? 'An extension’s setting' : undefined}
        />
      </div>
    );
  });

  const storageOpen = new State(open.has('storage'));
  const storageHidden = derive(
    query,
    (t) =>
      !!t.trim() &&
      !t
        .toLowerCase()
        .trim()
        .split(/\s+/)
        .every((w) => 'storage'.includes(w)),
  );
  hiddens.push(storageHidden);
  const noMatch = derive(hiddens as never, (...h: boolean[]) => h.every(Boolean));

  return (
    <ViewStack>
      <ViewToolbar label="Settings">
        <TextInput
          search
          aria-label="Search settings"
          placeholder="Search settings"
          value={query}
          onInput={(v) => query.set(v)}
        />
      </ViewToolbar>
      <ExpandableList>
        {wells}
        <div hidden={storageHidden} data-settings-area="storage">
          <StorageWell mock={mock} open={storageOpen} />
        </div>
      </ExpandableList>
      <Show when={noMatch}>
        {() => <ViewEmpty>{derive(query, (q) => `No setting matches “${q.trim()}”.`)}</ViewEmpty>}
      </Show>
    </ViewStack>
  );
}

// --- The Canvas settings card ---

/** The card's sections: the look (background, lighting and effects, camera, clipping), then "This device" folded. */
export function CanvasCard(props: { mock: SettingsMock }) {
  const { mock } = props;
  const sections = lookSections.map((section) => {
    const { form, params } = areaForm(mock, 'look', section);
    return (
      <AreaWell
        mock={mock}
        scope="look"
        area={section}
        form={form}
        params={params}
        open={new State(section.id === 'background' || section.id === 'lighting')}
      />
    );
  });
  // The device's settings are preferences: the same state as Settings' Performance, never in the session, no undo.
  const renderer = prefAreas.find((a) => a.id === 'renderer') as Area;
  const device = areaForm(mock, 'prefs', renderer, deviceCardKeys);
  return (
    <ViewStack gap="sections">
      {sections}
      <AreaWell
        mock={mock}
        scope="prefs"
        area={{ ...renderer, title: 'This device' }}
        form={device.form}
        params={device.params}
        open={new State(false)}
        info="Kept in this browser"
      />
    </ViewStack>
  );
}

// --- The panel: a view in a docked group's place ---

/** A view frame in its own shell, in the panel's place (as every view), at the given width. */
export function Panel(props: {
  id: string;
  title: string;
  kind?: string;
  width: string;
  body: () => Child;
  onClose?: () => void;
}) {
  const shell = new ShellModel();
  const def: ShellViewDef = {
    id: props.id,
    title: props.title,
    kind: props.kind,
    icon: 'settings',
    render: domView(props.body),
  };
  shell.registerViews([def]);
  return (
    <div
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      data-mock={props.id}
      data-tip-edge="left"
      style={`display: flex; flex-direction: column; flex: none; width: ${props.width}; max-width: 100%; min-height: 0; background: var(--msui-surface); color: var(--msui-text); box-shadow: -1px 0 0 var(--msui-line);`}
    >
      <ViewFrame shell={shell} ref={props.id} def={def} placement="docked" onClose={props.onClose} />
    </div>
  );
}
