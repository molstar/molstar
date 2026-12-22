/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Selection as a rail tab (viewer › Selection): the summary on top (Focus, Clear, its menu), the empty hint by mode,
// then the action sections in order, each with its form and one Apply on the selection, greyed with the reason; the
// extensions' sections after. All state is `SelectionPanelModel`'s; this only draws it, and every action is a command.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { ActionToolbar, Button, type ToolbarAction } from '@molstar/ui/components/button/button';
import { type ContextMenuItem, openMenuBelow } from '@molstar/ui/components/context-menu/context-menu';
import { Expandable, ExpandableList } from '@molstar/ui/components/expandable/expandable';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { LayerList } from '../../parts/layer-row/layer-row.js';
import { FormGroup } from '@molstar/ui/components/field/row';
import { ParamsForm } from '@molstar/ui/forms/params/params-form';
import { Swatches } from '@molstar/ui/components/swatches/swatches';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { type Child, domView, onCleanup, Show } from '@molstar/ui/dom';
import { SectionList } from '@molstar/ui/shell/section-list';
import { ViewEmpty, ViewStack, ViewToolbar } from '@molstar/ui/components/view/blocks';
import { ViewRow } from '@molstar/ui/components/view/row';
import type { StructResult } from '@molstar/struct-plugin';
import type { StructViewContext } from '../../spec.js';
import { RepresentationsWords } from './clipping-model.js';
import { ClippingBody } from './clipping-view.js';
import { ChoiceRow } from '@molstar/ui/components/field/choice-row';
import { Row } from '@molstar/ui/components/field/row';
import type { MoveBody as MoveBodyFn } from './move-view.js';
import { MeasureBody } from './measure-view.js';
import type { SuperposeBody as SuperposeBodyFn } from './superpose-view.js';
import {
  LayerColors,
  type LayerKind,
  LayerKinds,
  SectionTitles,
  type SelectionPanelModel,
  SelectionPanelModel as Model,
  type SelectionSectionId,
  ShowTypes,
} from './selection-model.js';
import { hexOf as hex } from '../volume/volume-words.js';

/** Color's kinds as icons (the strip's; their names in its heading and tooltips). */
const LayerKindIcons: Readonly<Record<LayerKind, IconName>> = {
  color: 'palette',
  transparency: 'squares-intersect',
  emissive: 'lightbulb',
  substance: 'sparkles',
};

/** Show as's Action: where the type goes (a select: three choices read whole at 280 px, mocks › Show as). */
const ShowActions: readonly (readonly [string, string])[] = [
  ['add', 'Add'],
  ['replace', 'Replace'],
  ['component', 'New component'],
];
/** Its Apply names what happens. */
const ShowActionApply: Readonly<Record<'add' | 'replace' | 'component', string>> = {
  add: 'Add',
  replace: 'Replace',
  component: 'Make component',
};

/** Selection's own place in the rail. */
export const SelectionId = 'core.tab.selection';

/** A menu opened under the button pressed (its items read at the press; the button its anchor: `aria-expanded`). */
function openMenuAt(e: MouseEvent, items: ContextMenuItem[]) {
  const el = e.currentTarget as HTMLElement;
  openMenuBelow(el.closest<HTMLElement>('.msui-root') ?? document.body, el, items);
}

/** A button that opens a menu (`aria-haspopup`). */
function menuTrigger(button: Child): HTMLElement {
  const el = button as HTMLElement;
  el.setAttribute('aria-haspopup', 'menu');
  return el;
}

/**
 * The summary's actions (viewer › Selection › Panel; styles §8.5, actions vs content): one toolbar row: Focus and
 * Clear, then Select all and Invert as icon buttons named by their verb, then Expand to and Around as menu buttons;
 * each that needs a selection greyed with the reason, still focusable.
 */
function SummaryActions(props: { model: SelectionPanelModel }) {
  const { model } = props;
  const needs = model.needsSelection;
  const of = (id: string) => model.actions().find((i) => i.id === id)!;
  const press = (id: string) => (e: MouseEvent) => {
    const now = of(id);
    if (now.disabled) return;
    if (now.items) openMenuAt(e, [...(typeof now.items === 'function' ? now.items() : now.items)]);
    else now.run();
  };
  const actions: ToolbarAction[] = [
    {
      id: 'focus',
      label: 'Focus',
      icon: 'focus',
      reason: needs,
      tip: 'Frame the selection',
      run: () => void model.focus(),
    },
    {
      id: 'clear',
      label: 'Clear',
      icon: 'square-dashed-x',
      reason: needs,
      tip: 'Clear the selection',
      run: () => void model.clear(),
    },
    ...model.actions().map(
      (a): ToolbarAction => ({
        id: a.id,
        label: a.label,
        short: a.id === 'expand' ? 'Expand' : undefined,
        icon: a.icon ?? 'circle',
        menu: a.items !== undefined,
        groupStart: a.id === 'all' || a.id === 'expand',
        reason: a.items !== undefined ? needs : undefined,
        run: press(a.id),
      }),
    ),
  ];
  return <ActionToolbar label="Selection actions" actions={actions} />;
}

/** The summary block: the count, a line per structure, Focus, Clear and the menu (…); empty, the hint by mode. */
function Summary(props: { model: SelectionPanelModel }) {
  const { model } = props;
  const menuButton = () =>
    menuTrigger(
      <Button
        variant="ghost"
        size="xs"
        icon={<Icon name="ellipsis" />}
        title="More"
        rowState
        onClick={(e) => openMenuAt(e, model.menu())}
      />,
    );
  return (
    <div data-selection-summary="">
      <Show when={model.hint}>
        {(hint) => (
          <ViewEmpty
            action={
              hint.selectOnCanvas ? (
                <Button
                  icon={<Icon name="mouse-pointer-click" />}
                  title="Clicks on the structure then pick atoms and residues"
                  onClick={() => void model.selectOnCanvas()}
                >
                  Switch to Select
                </Button>
              ) : (
                menuButton()
              )
            }
          >
            <strong>Nothing selected</strong> {hint.text}
          </ViewEmpty>
        )}
      </Show>
      <Show when={derive(model.summary, (s) => (s.empty ? undefined : s))}>
        {(s) => (
          <div>
            <ViewRow icon="mouse-pointer-click" label={s.label} trailing={menuButton()} />
            {s.lines.map((line) => (
              <ViewRow plain label={line} />
            ))}
            {s.more ? <ViewRow plain label={`and ${s.more} more structure${s.more === 1 ? '' : 's'}`} /> : null}
          </div>
        )}
      </Show>
      <SummaryActions model={model} />
      <Show when={model.saving}>
        {(name) => (
          <ViewToolbar label="Save the selection">
            <TextInput
              value={name}
              aria-label="Name"
              onInput={(v) => model.saving.set(v)}
              onSubmit={() => void model.saveAs()}
            />
            <Button variant="primary" size="sm" onClick={() => void model.saveAs()}>
              Save
            </Button>
            <Button variant="ghost" size="sm" onClick={() => model.saving.set(undefined)}>
              Cancel
            </Button>
          </ViewToolbar>
        )}
      </Show>
    </div>
  );
}

/**
 * A section: its title, its form, one Apply on the selection, greyed with the reason (viewer › Selection); without
 * `apply`, its body is its actions (Measure's kinds).
 */
function Section(props: {
  model: SelectionPanelModel;
  id: SelectionSectionId;
  label?: ReadonlyState<string> | string;
  apply?: () => Promise<StructResult | undefined | void>;
  trailing?: Child;
  secondary?: { label: string; onClick(): void; reason?: ReadonlyState<string | undefined> };
  /** A lazy body's state: its footer shows with the body, never alone while the body loads. */
  ready?: ReadonlyState<boolean>;
  children: () => Child;
}) {
  const { model, id } = props;
  const reason = model.reason[id];
  // what a section that reads atoms uses beside other kinds (viewer › Selection, a selection of any kind)
  const uses = model.uses[id];
  const open = derive(model.open, (o) => o.includes(id));
  const el = (
    <Expandable
      title={SectionTitles[id]}
      open={open}
      onToggle={(o) => model.toggle(id, o)}
      trailing={props.trailing}
      {...(props.apply
        ? {
            footer: () => {
              const footer = () => (
                <ActionFooter
                  label={props.label ?? 'Apply'}
                  disabled={derive(reason, (r) => r !== undefined)}
                  reason={reason}
                  onApply={() => void props.apply?.()}
                  {...(props.secondary ? { secondary: props.secondary } : {})}
                />
              );
              return props.ready ? <Show when={props.ready}>{footer}</Show> : footer();
            },
          }
        : {})}
    >
      {() => (
        <ViewStack>
          {uses ? (
            <Show when={uses}>
              {(text) => (
                <p class="msui-muted" data-uses="">
                  {text}
                </p>
              )}
            </Show>
          ) : null}
          {props.children()}
        </ViewStack>
      )}
    </Expandable>
  ) as HTMLElement;
  el.setAttribute('data-section', id);
  return el;
}

const count = (n: ReadonlyState<readonly unknown[]>) =>
  derive(n, (l) => (l.length ? <span class="msui-muted">{l.length}</span> : null));

/** Color, transparency, glow: the kind's strip, its value, Apply; the layers applied below. */
function ColorSection(props: { model: SelectionPanelModel }) {
  const { model } = props;
  const options = LayerColors.map(([value, label]) => ({ value, label, colors: [hex(value)] }));
  return (
    <Section
      model={model}
      id="color"
      label="Apply"
      apply={() => model.applyLayer()}
      // no Reset (it added an entry): each entry its own ✕, Clear all at the footer's start (the author, 2026-11-30)
      secondary={{
        label: 'Clear all',
        onClick: () => void model.clearLayers(),
        reason: derive(model.layers, (l) =>
          l.length ? undefined : 'Nothing to clear: no color, transparency or glow here',
        ),
      }}
      trailing={count(model.layers)}
    >
      {() => (
        <>
          {/* the kind a strip of icons, its name in the heading and each tooltip (ui styles §5: four names, one long,
              wrap as a strip; four icons fit), as Scene's Type: the one icon-strip size (ui styles §10) */}
          <Segmented
            label="Kind"
            options={LayerKinds.map(([value, label]) => ({ value, label, icon: LayerKindIcons[value] }))}
            iconOnly
            size="lg"
            value={model.layerKind}
            valueLabel={derive(model.layerKind, (k) => LayerKinds.find(([v]) => v === k)?.[1] ?? '')}
            onChange={(k) => model.layerKind.set(k)}
            class="msui-block"
          />
          {/* one label column for the kind's forms (L2) */}
          <FormGroup>
            <Show when={derive(model.layerKind, (k) => k)}>
              {(kind) =>
                kind === 'color' ? (
                  <Swatches
                    options={[...options, { value: -1, label: 'Custom', colors: [hex(model.color.value)], dot: true }]}
                    // the Custom tile is `@molstar/ui`'s Uniform tile: a first press picks it, a second opens its picker
                    value={derive([model.color, model.customColor], (c, custom) =>
                      custom || !LayerColors.some(([v]) => v === c) ? -1 : c,
                    )}
                    onChange={(v) => {
                      model.customColor.set(v < 0);
                      if (v >= 0) model.color.set(v);
                    }}
                    color={{ value: model.color, onChange: (c) => model.color.set(c) }}
                    label="Color"
                    valueLabel={derive(model.color, (c) => LayerColors.find(([v]) => v === c)?.[1] ?? hex(c))}
                    class="msui-block"
                  />
                ) : kind === 'substance' ? (
                  <ParamsForm form={model.material} />
                ) : (
                  <ParamsForm form={model.amount} />
                )
              }
            </Show>
            <Show when={model.layerOn}>{(form) => <ParamsForm form={form} labels={RepresentationsWords} />}</Show>
          </FormGroup>
          {/* v5's erase on the selection, its own action, named so (a `clear` layer of the kind on what is selected) */}
          <ActionToolbar
            label="Color actions"
            actions={[
              {
                id: 'erase',
                label: derive(
                  model.layerKind,
                  (k) => `Clear ${LayerKinds.find(([v]) => v === k)?.[1].toLowerCase() ?? k} on the selection`,
                ),
                icon: 'squares-subtract',
                labelled: true,
                tip: 'Erase this kind on the selected atoms: an entry that clears what the ones above put there',
                run: () => void model.resetLayer(),
              },
            ]}
          />
          <LayerList model={model.layerList} clearAll={false} />
        </>
      )}
    </Section>
  );
}

/** Move's body, its model and view loaded the first time the section opens (their own chunk). */
function LazyMove(props: { model: SelectionPanelModel }) {
  type Loaded = { model: Awaited<ReturnType<SelectionPanelModel['moveSection']>>; Body: typeof MoveBodyFn };
  const loaded = new State<Loaded | undefined>(undefined);
  void Promise.all([props.model.moveSection(), import('./move-view.js')]).then(([model, { MoveBody }]) =>
    loaded.set({ model, Body: MoveBody }),
  );
  // made in the region's scope once loaded (an element made after an await has no scope)
  return <Show when={loaded}>{(l) => <l.Body model={l.model} />}</Show>;
}

/** Superpose's body, its model and view loaded the first time the section opens (their own chunk). */
function LazySuperpose(props: { model: SelectionPanelModel; ready: State<boolean> }) {
  type Loaded = { model: Awaited<ReturnType<SelectionPanelModel['superposeSection']>>; Body: typeof SuperposeBodyFn };
  const loaded = new State<Loaded | undefined>(undefined);
  void Promise.all([props.model.superposeSection(), import('./superpose-view.js')]).then(
    ([model, { SuperposeBody }]) => {
      loaded.set({ model, Body: SuperposeBody });
      props.ready.set(true);
    },
  );
  return <Show when={loaded}>{(l) => <l.Body model={l.model} />}</Show>;
}

/** The panel's sections in order: each its form and Apply. */
function Sections(props: { model: SelectionPanelModel }) {
  const { model } = props;
  // Superpose's body is loaded the first time it opens: its footer waits for it
  const superposeReady = new State(false);
  return (
    <ExpandableList>
      <ColorSection model={model} />
      <Section
        model={model}
        id="show-as"
        label={derive(model.showAction, (a) => ShowActionApply[a])}
        apply={() => model.showAs()}
      >
        {() => (
          <>
            {/* one card (mocks › Show as): the type, where it goes, a New component's name; one Apply */}
            <FormGroup>
              <Show when={derive(model.showAction, (a) => (a === 'component' ? 'none' : 'types'))}>
                {(which) => (
                  <ChoiceRow
                    inset
                    label="Type"
                    options={which === 'none' ? [['none', 'None'], ...ShowTypes] : ShowTypes}
                    value={model.showType}
                    onChange={(v) => model.showType.set(v)}
                  />
                )}
              </Show>
              <ChoiceRow
                inset
                label="Action"
                options={ShowActions}
                value={model.showAction}
                onChange={(v) => model.showAction.set(v as typeof model.showAction.value)}
              />
              <Show when={derive(model.showAction, (a) => a === 'component' || undefined)}>
                {() => (
                  <Row inset head="Name">
                    <TextInput
                      value={model.componentName}
                      placeholder={model.componentPlaceholder}
                      aria-label="Name"
                      onInput={(v) => model.typeName(v)}
                    />
                  </Row>
                )}
              </Show>
            </FormGroup>
            {/* a removal is Scene's: its row's ⋯ (mocks › Show as) */}
            <p class="msui-muted msui-block" data-show-as-hint="">
              A representation is removed from its row in Scene.
            </p>
            <ActionToolbar
              label="Show as actions"
              actions={[
                { id: 'scene', label: 'Open Scene', icon: 'layers', labelled: true, run: () => void model.openScene() },
              ]}
            />
          </>
        )}
      </Section>
      <Section model={model} id="measure" trailing={count(model.measure.added)}>
        {() => <MeasureBody model={model.measure} />}
      </Section>
      {/* no Apply: its kinds are its actions (Measure's shape) */}
      <Section model={model} id="clipping" trailing={count(model.clipping.cuts)}>
        {() => <ClippingBody model={model.clipping} selected={derive(model.summary, (s) => !s.empty)} />}
      </Section>
      <Section model={model} id="move">
        {() => <LazyMove model={model} />}
      </Section>
      <Section
        model={model}
        id="superpose"
        label="Superpose"
        apply={() => model.superpose()}
        trailing={count(model.superposed)}
        ready={superposeReady}
      >
        {() => <LazySuperpose model={model} ready={superposeReady} />}
      </Section>
      {/* no Focus card (decided): the header's Focus is the way in, Scene's Focus row the place to keep it */}
    </ExpandableList>
  );
}

/** The default Selection (a `rail-tab` part's view). */
export const SelectionView = domView<StructViewContext>(({ ctx }) => {
  const model = new Model({ plugin: ctx.plugin, run: ctx.viewer.run }, ctx.viewer.spec.selection);
  onCleanup(() => void model.dispose());
  // the bar's Color, "Measure…", "Clip…" open their section here (`view.show-section`)
  const focus = ctx.focus.subscribe((s) => model.show(s));
  onCleanup(() => focus.unsubscribe());
  void model.refresh();
  void model.readTypes();
  return (
    <ViewStack gap="sections">
      <Summary model={model} />
      <Sections model={model} />
      <SectionList shell={ctx.shell} slot="selection-section" ctx={ctx} collapsed />
    </ViewStack>
  );
});
