/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Settings view (viewer › Settings): a search over everything, then the preferences' groups (Appearance, Camera,
// Performance, Advanced; the device's marked "This device"), Behaviors by category, extensions' `settings-section`
// parts, and Storage. While searching, only what matches shows and its sections open. A group of one row draws no
// heading (styles §8): the row stands alone. A chunk of its own (`settings-tab.ts`).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { Expandable, ExpandableList } from '@molstar/ui/components/expandable/expandable';
import { FormGroup, FormGroupSection, ParamsForm, shownRows } from '@molstar/ui/components/params/params-form';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { domView, For, onCleanup, Show } from '@molstar/ui/dom';
import { SectionList } from '@molstar/ui/shell/section-list';
import { SwitchRow, ViewEmpty, ViewHeading, ViewRow, ViewStack, ViewToolbar } from '@molstar/ui/shell/view-frame';
import type { ParamsFormModel } from '@molstar/ui/forms/params-form';
import type { StoredRow } from '@molstar/struct-plugin/persistence/stores';
import type { StructViewContext } from '../../spec.js';
import { lookFocus } from '../looks/canvas-card-model.js';
import {
  type BehaviorGroup,
  type BehaviorRow,
  type LookMatch,
  type SettingsFormGroup,
  SettingsViewModel,
} from './settings-model.js';

/** A section open by the person, and while searching. */
function opened(own: boolean, searching: ReadonlyState<boolean>) {
  const state = new State(own);
  return { open: derive([state, searching], (o, s) => o || s), onToggle: (o: boolean) => state.set(o) };
}

function SettingsSection(props: { model: SettingsViewModel; group: SettingsFormGroup; first: boolean }) {
  const { model, group } = props;
  const search = model.groupSearch(group);
  const hidden = derive(search, (s) => !!s && !s.any);
  const searching = derive(model.query, (q) => q.trim().length > 0);
  // the device's note in either form (one row or a section); the branch follows the rows a `hideIf` shows or hides
  const note = () =>
    group.area === 'device' ? (
      <p class="msui-muted msui-block" data-settings-note="">
        This device: neither undone nor saved in a session.
      </p>
    ) : null;
  const single = derive(group.form.values, (v) => shownRows(group.form.params, v as Record<string, unknown>) <= 1);
  const o = opened(props.first, searching);
  return (
    <div hidden={hidden} data-settings-group={group.id}>
      {/* one row: no heading over it, the row's own label names it (styles §8.4) */}
      <Show
        when={single}
        fallback={() => (
          <Expandable title={group.title} open={o.open} onToggle={o.onToggle}>
            {() => (
              <ViewStack>
                {note()}
                <ParamsForm form={group.form} search={search} />
              </ViewStack>
            )}
          </Expandable>
        )}
      >
        {() => (
          <>
            {note()}
            <ParamsForm form={group.form} search={search} />
          </>
        )}
      </Show>
    </div>
  );
}

function Behavior(props: { model: SettingsViewModel; group: BehaviorGroup; row: BehaviorRow; say(t: string): void }) {
  const { model, row } = props;
  const shown = model.behaviorShown(props.group, row);
  const params = new State<ParamsFormModel | 'none' | { readonly failed: string } | undefined>(undefined);
  const unfolded = new State(false);
  const read = () => {
    params.set(undefined);
    void model.paramsOf(row.id).then((f) => params.set(f ?? 'none'));
  };
  const unfold = () => {
    unfolded.set(!unfolded.value);
    if (params.value === undefined || (typeof params.value === 'object' && 'failed' in params.value)) read();
  };
  return (
    <FormGroupSection
      label={row.info.value.label}
      hidden={derive(shown, (s) => !s)}
      data={{ 'settings-behavior': row.id }}
    >
      {/* one row (styles §8.5): the label the row's width, what it runs on after it, Reset and Options, the switch last */}
      <SwitchRow
        data-settings-behavior-row=""
        label={derive(row.info, (i) => i.label)}
        description={derive(row.info, (i) =>
          i.state === 'failed'
            ? `Failed: ${i.issue?.message ?? 'it failed'}; switch it on to try again`
            : row.runsOn
              ? `Runs on ${row.runsOn}`
              : 'Runs when asked',
        )}
        on={derive(row.switch.values, (v) => !!(v as { on?: boolean }).on)}
        onChange={(on) => row.switch.set('on', on)}
        trailing={
          <>
            <Show when={derive(row.info, (i) => model.changed(i))}>
              {() => (
                <Button
                  size="xs"
                  variant="ghost"
                  icon="rotate-ccw"
                  title="Reset"
                  rowState={true}
                  onClick={() => void model.reset(row.id).then((r) => props.say(r.ok ? 'Reset' : r.message))}
                />
              )}
            </Show>
            <Button
              size="xs"
              variant="ghost"
              icon="sliders-horizontal"
              title="Options"
              pressed={unfolded}
              rowState={unfolded}
              onClick={unfold}
            />
          </>
        }
      />
      <Show when={unfolded}>
        {() => (
          <Show when={params} fallback={() => <p class="msui-muted msui-block">Reading its options…</p>}>
            {(form) =>
              form === 'none' ? (
                <p class="msui-muted msui-block" data-settings-note="">
                  No options.
                </p>
              ) : 'failed' in form ? (
                <div class="msui-block" data-settings-behavior-params-failed="">
                  <span class="msui-muted">{`Its options could not be read: ${form.failed}`}</span>
                  <Button size="xs" onClick={read}>
                    Try again
                  </Button>
                </div>
              ) : (
                <ParamsForm form={form} />
              )
            }
          </Show>
        )}
      </Show>
    </FormGroupSection>
  );
}

function Behaviors(props: { model: SettingsViewModel; say(t: string): void }) {
  const { model } = props;
  const searching = derive(model.query, (q) => q.trim().length > 0);
  const o = opened(false, searching);
  return (
    <div hidden={derive(model.behaviorsShown, (s) => !s)} data-settings-group="behaviors">
      <Expandable title="Behaviors" open={o.open} onToggle={o.onToggle}>
        {() => (
          // one grid for every behavior's forms (their switches and options share one value column, L2)
          <FormGroup>
            <For each={model.behaviors} by={(g) => g.id}>
              {(group) => (
                <>
                  {/* a category of one behavior: no heading, the row names itself */}
                  {/* a category with nothing the search shows: no heading either */}
                  <Show when={derive([group.rows, model.groupShown(group)], (r, n) => r.length > 1 && n > 0)}>
                    {() => <ViewHeading>{group.title}</ViewHeading>}
                  </Show>
                  <For each={group.rows} by={(r) => r.id}>
                    {(row) => <Behavior model={model} group={group} row={row} say={props.say} />}
                  </For>
                </>
              )}
            </For>
          </FormGroup>
        )}
      </Expandable>
    </div>
  );
}

const size = (bytes: number) => (bytes < 1024 ? `${bytes} B` : `${Math.round(bytes / 1024)} kB`);

function Storage(props: { model: SettingsViewModel; say(t: string): void }) {
  const { model } = props;
  void model.refreshStorage();
  const searching = derive(model.query, (q) => q.trim().length > 0);
  const o = opened(false, searching);
  // folded, Forget everything's question is withdrawn
  const toggle = (open: boolean) => {
    o.onToggle(open);
    if (!open) model.cancelForget();
  };
  // a list of facts (styles §8.5): the store and its size on the text column, Forget trailing
  const row = (r: StoredRow) => (
    <ViewRow
      plain
      data-settings-stored={`${r.store}${r.id ? `/${r.id}` : ''}`}
      label={r.id ? `${r.store}: ${r.id}` : r.store}
      description={size(r.bytes)}
      trailing={
        <Button size="xs" onClick={() => void model.forget(r).then(props.say)}>
          Forget
        </Button>
      }
    />
  );
  return (
    <div hidden={derive(model.storageShown, (s) => !s)} data-settings-group="storage">
      <Expandable title="Storage" open={o.open} onToggle={toggle}>
        {() => (
          <ViewStack>
            <Show when={derive(model.storage, (r) => r === 'none')}>
              {() => <ViewEmpty>This viewer keeps nothing between visits.</ViewEmpty>}
            </Show>
            <Show when={derive(model.storage, (r) => Array.isArray(r) && r.length === 0)}>
              {() => <ViewEmpty>Nothing is kept yet.</ViewEmpty>}
            </Show>
            <Show when={derive(model.storage, (r) => Array.isArray(r) && r.length > 0)}>
              {() => (
                <>
                  <For
                    each={derive(model.storage, (r) => (Array.isArray(r) ? r : []))}
                    by={(r) => `${r.store}/${r.id ?? ''}`}
                  >
                    {(r) => row(r)}
                  </For>
                  <div class="msui-block" data-settings-forget-all="">
                    <Button size="sm" onClick={() => void model.forgetEverything().then((t) => t && props.say(t))}>
                      {derive(model.confirming, (c) => (c ? 'Forget everything: sure?' : 'Forget everything'))}
                    </Button>
                    <Show when={model.confirming}>
                      {() => (
                        <Button size="sm" onClick={() => model.cancelForget()}>
                          Keep
                        </Button>
                      )}
                    </Show>
                  </div>
                </>
              )}
            </Show>
          </ViewStack>
        )}
      </Expandable>
    </div>
  );
}

/**
 * The canvas card's rows a search finds (viewer › Settings › The look): under their own heading, each with where it is
 * and Open, the card opened at its section with its search set to the row (the same search: the card shows that row).
 */
function LookRows(props: { model: SettingsViewModel; open(m: LookMatch): void }) {
  const { model } = props;
  return (
    <div hidden={derive(model.lookMatches, (m) => !m.length)} data-settings-group="look">
      <ViewHeading>Canvas settings</ViewHeading>
      <For each={model.lookMatches} by={(m) => `${m.form}/${m.label}`}>
        {(m) => (
          <ViewRow
            plain
            data-settings-look={`${m.form}/${m.label}`}
            label={m.label}
            description={m.where}
            trailing={
              <Button size="xs" variant="ghost" rowState={true} onClick={() => props.open(m)}>
                Open
              </Button>
            }
          />
        )}
      </For>
    </div>
  );
}

export const SettingsPanel = domView<StructViewContext>(({ ctx }) => {
  const { plugin, viewer } = ctx;
  const first = viewer.spec.settings?.behaviorsFirst;
  const model = new SettingsViewModel(plugin, first ? { behaviorsFirst: first } : {});
  onCleanup(() => model.dispose());
  const say = (t: string) => viewer.status.post(t);
  return (
    <ViewStack>
      <ViewToolbar label="Settings">
        <TextInput
          search
          aria-label="Search settings"
          placeholder="Search settings"
          value={model.query}
          onInput={(v: string) => model.query.set(v)}
        />
      </ViewToolbar>
      <ExpandableList>
        {model.groups.map((g, i) => (
          <SettingsSection model={model} group={g} first={i === 0} />
        ))}
        <LookRows
          model={model}
          open={(m) =>
            void viewer.run('view.open', { view: 'core.card.canvas', section: lookFocus(m.section, m.label) })
          }
        />
        <Behaviors model={model} say={say} />
        <SectionList shell={ctx.shell} slot="settings-section" ctx={ctx} collapsed />
        <Storage model={model} say={say} />
      </ExpandableList>
    </ViewStack>
  );
});
