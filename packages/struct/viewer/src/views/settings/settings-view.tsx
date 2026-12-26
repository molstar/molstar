/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Settings view (viewer › Settings): one search over everything, then two parts. The canvas first (Background,
// Lighting and effects, Marking, Camera, Clipping, extensions' `canvas-section` parts), marked as part of the scene
// (saved in snapshots and sessions); then the preferences (kept per person): Appearance, the device's groups (marked
// "This device"), Behaviors by category, extensions' `settings-section` parts, and Storage. While searching, only what
// matches shows and its sections open. A group of one row draws no heading (styles §8): the row stands alone. Opened at
// `canvas` (the canvas toolbar's Canvas settings) or a canvas section, it shows the canvas's part. A chunk of its own
// (`settings-tab.ts`).

import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { derive, type ReadonlyState, State, switchMap, toState } from '@molstar/core/reactive';
import { LegendView } from '@molstar/ui/components/legend/color-legend';
import { Button } from '@molstar/ui/components/button/button';
import { Expandable, ExpandableList } from '@molstar/ui/components/expandable/expandable';
import { FormGroup, FormGroupSection } from '@molstar/ui/components/field/row';
import { ParamsForm, shownRows } from '@molstar/ui/forms/params/params-form';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { domView, flush, For, onCleanup, Show } from '@molstar/ui/dom';
import { SectionList } from '@molstar/ui/shell/section-list';
import { SwitchRow } from '@molstar/ui/components/view/switch-row';
import { ViewEmpty, ViewHeading, ViewStack, ViewToolbar } from '@molstar/ui/components/view/blocks';
import { ViewRow } from '@molstar/ui/components/view/row';
import type { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { focusedIn } from '../../root.js';
import type { StoredRow } from '@molstar/struct-plugin/persistence/stores';
import type { BuiltInViewContext as StructViewContext } from '../../spec.js';
import { CanvasSections, canvasShown } from '../looks/canvas-card.js';
import { CanvasCardLayout, CanvasCardModel, readLookFocus } from '../looks/canvas-card-model.js';
import {
  type BehaviorGroup,
  type BehaviorRow,
  type KeptItem,
  type SettingsFormGroup,
  SettingsViewModel,
} from './settings-model.js';

/** A section open by the person, and while searching. */
function opened(own: boolean, searching: ReadonlyState<boolean>) {
  const state = new State(own);
  return { open: derive([state, searching], (o, s) => o || s), onToggle: (o: boolean) => state.set(o) };
}

function SettingsSection(props: { model: SettingsViewModel; group: SettingsFormGroup }) {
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
  // the display range's status, followed in place (a screen change replaces no form)
  const help = (path: string, param: PD.Any) => model.help(path, param);
  const single = derive(group.form.values, (v) => shownRows(group.form.params, v as Record<string, unknown>) <= 1);
  const o = opened(false, searching);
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
                <ParamsForm form={group.form} search={search} help={help} />
              </ViewStack>
            )}
          </Expandable>
        )}
      >
        {() => (
          <>
            {note()}
            <ParamsForm form={group.form} search={search} help={help} />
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
                  onClick={() => void model.reset(row.id).then((r) => r.ok && props.say('Reset'))}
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
                <ParamsForm form={form} legend={LegendView} />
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
  let section: HTMLElement | undefined;
  /**
   * A Forget took its row (and the focused button) away: the focus goes to the Forget of the row now in its place, else
   * the last one, else Forget everything, else the section's own toggle (dom § 7). Moved elsewhere meanwhile, or the
   * row still there (nothing forgotten), it stays.
   */
  const forgot = (from: HTMLElement, index: number, text: string) => {
    props.say(text);
    flush();
    const active = section && focusedIn(section);
    if (from.isConnected || (active && active !== document.body && !section?.contains(active))) return;
    const forgets = [...(section?.querySelectorAll<HTMLElement>('[data-settings-forget]') ?? [])];
    const next =
      forgets[Math.min(index, forgets.length - 1)] ??
      section?.querySelector<HTMLElement>('[data-settings-forget-all] button') ??
      section?.querySelector<HTMLElement>('button');
    next?.focus();
  };
  /** A Forget's press: its place among the Forget buttons (the page's rows first, then the stores'), then `forget`. */
  const press = (e: MouseEvent, forget: () => Promise<string>) => {
    const from = e.currentTarget as HTMLElement;
    const at = [...(section?.querySelectorAll('[data-settings-forget]') ?? [])].indexOf(from);
    void forget().then((t) => forgot(from, at, t));
  };
  // a list of facts (styles §8.5): the store and its size on the text column, Forget trailing
  const row = (r: StoredRow) => (
    <ViewRow
      plain
      data-settings-stored={`${r.store}${r.id ? `/${r.id}` : ''}`}
      label={r.id ? `${r.store}: ${r.id}` : r.store}
      description={size(r.bytes)}
      trailing={
        <Button size="xs" data-settings-forget="" onClick={(e: MouseEvent) => press(e, () => model.forget(r))}>
          Forget
        </Button>
      }
    />
  );
  // what the page keeps (the app's theme): its name and value, Forget trailing
  const keptRow = (k: KeptItem) => (
    <ViewRow
      plain
      data-settings-kept={k.name}
      label={`${k.name} · ${k.value}`}
      description="this browser"
      trailing={
        <Button size="xs" data-settings-forget="" onClick={(e: MouseEvent) => press(e, () => model.forgetKept(k))}>
          Forget
        </Button>
      }
    />
  );
  const stored = derive(model.storage, (r) => (Array.isArray(r) ? r : []));
  const any = derive([stored, model.kept], (r, k) => r.length + k.length > 0);
  return (
    <div
      hidden={derive(model.storageShown, (s) => !s)}
      data-settings-group="storage"
      ref={(el: HTMLElement) => (section = el)}
    >
      <Expandable title="Storage" open={o.open} onToggle={toggle}>
        {() => (
          <ViewStack>
            <Show when={model.keepsNothing}>
              {() => <ViewEmpty>This viewer keeps nothing between visits.</ViewEmpty>}
            </Show>
            <Show
              when={derive([model.storage, model.kept], (r, k) => Array.isArray(r) && r.length === 0 && k.length === 0)}
            >
              {() => <ViewEmpty>Nothing is kept yet.</ViewEmpty>}
            </Show>
            <For each={model.kept} by={(k) => k.name}>
              {(k) => keptRow(k)}
            </For>
            <For each={stored} by={(r) => `${r.store}/${r.id ?? ''}`}>
              {(r) => row(r)}
            </For>
            <Show when={any}>
              {() => (
                <div class="msui-block" data-settings-forget-all="">
                  <Button
                    size="sm"
                    title={model.forgetsAll}
                    aria-description={model.forgetsAll}
                    onClick={(e: MouseEvent) => {
                      const from = e.currentTarget as HTMLElement;
                      // emptied, the list takes the button: the focus goes to Storage's toggle (`forgot`)
                      void model.forgetEverything().then((t) => t && forgot(from, 0, t));
                    }}
                  >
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
              )}
            </Show>
          </ViewStack>
        )}
      </Expandable>
    </div>
  );
}

/** A part's heading and what it means for the person (scene or preference): hidden while nothing in it shows. */
function PartHeading(props: { id: string; title: string; note: string; shown: ReadonlyState<boolean> }) {
  return (
    <div hidden={derive(props.shown, (s) => !s)} data-settings-part={props.id}>
      <ViewHeading>{props.title}</ViewHeading>
      <p class="msui-muted msui-block" data-settings-note="">
        {props.note}
      </p>
    </div>
  );
}

export const SettingsPanel = domView<StructViewContext>(({ ctx }) => {
  const { plugin, viewer } = ctx;
  const first = viewer.spec.settings?.behaviorsFirst;
  const model = new SettingsViewModel(plugin, { ...(first ? { behaviorsFirst: first } : {}), kept: viewer.kept });
  const canvas = new CanvasCardModel(plugin);
  onCleanup(() => {
    model.dispose();
    canvas.dispose();
  });
  const say = (t: string) => t && viewer.status.post(t);
  // opened at `canvas` or a canvas section (`view.open { section }`, `lookFocus`'s words set the search): that part shows
  const opened = new State<string | undefined>(undefined);
  let canvasHead: HTMLElement | undefined;
  const focus = ctx.focus.subscribe((f) => {
    if (!f) return;
    const { section, words } = readLookFocus(f);
    if (section !== 'canvas' && !CanvasCardLayout.some((s) => s.id === section)) return;
    opened.set(section);
    if (words !== undefined) model.query.set(words);
    queueMicrotask(() => canvasHead?.scrollIntoView?.({ block: 'start' }));
  });
  onCleanup(() => focus.unsubscribe());
  const searching = derive(model.query, (q) => q.trim().length > 0);
  // the groups followed (made again as what the canvas draws changes their rows)
  const prefsShown = toState(
    model.groupList.pipe(
      switchMap((groups) =>
        derive(
          [searching, ...groups.map((g) => model.groupSearch(g)), model.behaviorsShown, model.storageShown],
          (on, ...rest) => !on || rest.some((r) => (typeof r === 'boolean' ? r : !r || r.any)),
        ),
      ),
    ),
    true,
  );
  const canvasPart = canvasShown(canvas, model.query);
  onCleanup(() => {
    prefsShown.dispose();
    canvasPart.dispose();
  });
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
        <div ref={(el: HTMLElement) => (canvasHead = el)}>
          <PartHeading
            id="canvas"
            title="Canvas"
            note="Part of the scene: undone step by step, saved in snapshots and sessions."
            shown={canvasPart}
          />
        </div>
        <CanvasSections ctx={ctx} model={canvas} query={model.query} opened={opened} />
        <PartHeading
          id="preferences"
          title="Preferences"
          note={
            ctx.plugin.models.settings.keepsAll
              ? 'Yours: kept between visits, never in a snapshot or a session.'
              : 'Yours: never in a snapshot or a session.'
          }
          shown={prefsShown}
        />
        {/* by the group itself: a device group is made again when what the canvas draws changes its rows */}
        <For each={model.groupList}>{(g) => <SettingsSection model={model} group={g} />}</For>
        <Behaviors model={model} say={say} />
        <SectionList shell={ctx.shell} slot="settings-section" ctx={ctx} collapsed />
        <Storage model={model} say={say} />
      </ExpandableList>
    </ViewStack>
  );
});
