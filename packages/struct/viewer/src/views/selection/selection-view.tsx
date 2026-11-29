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
import { Button } from '@molstar/ui/components/button/button';
import { type ContextMenuItem, openContextMenu } from '@molstar/ui/components/context-menu/context-menu';
import { Expandable, ExpandableList } from '@molstar/ui/components/expandable/expandable';
import { Icon } from '@molstar/ui/components/icon/icon';
import { LayerList } from '@molstar/ui/components/layer-row/layer-row';
import { FormGroup, ParamsForm } from '@molstar/ui/components/params/params-form';
import { Swatches } from '@molstar/ui/components/swatches/swatches';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { type Child, domView, onCleanup, Show } from '@molstar/ui/dom';
import { SectionList } from '@molstar/ui/shell/section-list';
import { ViewEmpty, ViewRow, ViewStack, ViewToolbar } from '@molstar/ui/shell/view-frame';
import type { StructResult } from '@molstar/struct-plugin';
import type { StructViewContext } from '../../spec.js';
import { RepresentationsWords } from './clipping-model.js';
import { ClippingBody } from './clipping-view.js';
import { Choice, FieldRow } from '../field-row.js';
import type { MoveBody as MoveBodyFn } from './move-view.js';
import { MeasureBody } from './measure-view.js';
import type { SuperposeBody as SuperposeBodyFn } from './superpose-view.js';
import {
  LayerColors,
  LayerKinds,
  SectionTitles,
  type SelectionPanelModel,
  SelectionPanelModel as Model,
  type SelectionSectionId,
  ShowTypes,
} from './selection-model.js';
import { hexOf as hex } from '../volume/volume-words.js';

/** Selection's own place in the rail. */
export const SelectionId = 'core.tab.selection';

/** A menu opened under the button pressed (its items read at the press). */
function openMenuAt(e: MouseEvent, items: ContextMenuItem[]) {
  const el = e.currentTarget as HTMLElement;
  const r = el.getBoundingClientRect();
  openContextMenu(el.closest<HTMLElement>('.msui-root') ?? document.body, { x: r.left, y: r.bottom }, items);
}

/** A button that opens a menu (`aria-haspopup`: the layout check opens it too). */
function menuTrigger(button: Child): HTMLElement {
  const el = button as HTMLElement;
  el.setAttribute('aria-haspopup', 'menu');
  return el;
}

/**
 * The summary's row (viewer › Selection › Panel): Select all, Invert, Expand to ▾, Around ▾, each a button; the two
 * that need a selection greyed with the reason while nothing is selected.
 */
function SummaryActions(props: { model: SelectionPanelModel }) {
  const { model } = props;
  return (
    <ViewToolbar label="Selection actions">
      {model.actions().map((item) => {
        const needs = item.items !== undefined;
        const press = (e: MouseEvent) => {
          const now = model.actions().find((i) => i.id === item.id)!;
          if (now.disabled) return;
          if (now.items) openMenuAt(e, [...now.items]);
          else now.run();
        };
        const button = (
          <Button
            variant="ghost"
            size="xs"
            disabled={needs ? derive(model.needsSelection, (r) => r !== undefined) : undefined}
            title={needs ? model.needsSelection : undefined}
            onClick={press}
          >
            {item.label}
            {needs ? <Icon name="chevron-down" /> : null}
          </Button>
        );
        return needs ? menuTrigger(button) : button;
      })}
    </ViewToolbar>
  );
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
          <div class="msui-list">
            <ViewRow
              icon="mouse-pointer-click"
              label={s.label}
              trailing={
                <>
                  <Button variant="ghost" size="xs" rowState onClick={() => void model.focus()}>
                    Focus
                  </Button>
                  <Button variant="ghost" size="xs" rowState onClick={() => void model.clear()}>
                    Clear
                  </Button>
                  {menuButton()}
                </>
              }
            />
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
  secondary?: { label: string; onClick(): void };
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
      secondary={{ label: 'Reset', onClick: () => void model.resetLayer() }}
      trailing={count(model.layers)}
    >
      {() => (
        <>
          {/* one label column for the kind and its forms (L2); the kind a select: four names, one long, wrapped as a
              strip (ui styles §5, when a strip fits) */}
          <FormGroup>
            <Choice
              label="Kind"
              options={LayerKinds}
              value={model.layerKind}
              onChange={(k) => model.layerKind.set(k as typeof model.layerKind.value)}
            />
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
          <LayerList model={model.layerList} />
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
      <Section model={model} id="show-as" label="Apply" apply={() => model.showAs()}>
        {() => (
          <>
            <FormGroup>
              <Choice
                label="Type"
                options={ShowTypes}
                value={model.showType}
                onChange={(v) => model.showType.set(v as typeof model.showType.value)}
              />
              {/* Replace: a boolean, a switch (ui styles §5, when a strip fits) */}
              <ParamsForm form={model.showOptions} />
            </FormGroup>
          </>
        )}
      </Section>
      <Section model={model} id="component" label="Add" apply={() => model.addComponent()}>
        {() => {
          model.suggestName();
          return (
            <>
              <FormGroup>
                <FieldRow label="Name">
                  <TextInput
                    value={model.componentName}
                    aria-label="Name"
                    onInput={(v) => model.componentName.set(v)}
                  />
                </FieldRow>
                <Choice
                  label="Show as"
                  options={[['none', 'None'], ...ShowTypes]}
                  value={model.componentType}
                  onChange={(v) => model.componentType.set(v as typeof model.componentType.value)}
                />
              </FormGroup>
            </>
          );
        }}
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
      <Section
        model={model}
        id="focus"
        label="Focus"
        apply={() => model.focus()}
        secondary={{ label: 'Keep this view', onClick: () => void model.keepView() }}
      >
        {() => (
          <ViewRow
            plain
            label="Its surroundings shown, the camera on it; the options are Scene's Focus group."
            trailing={
              <Button variant="ghost" size="xs" onClick={() => void model.focusOptions()}>
                Focus in Scene
              </Button>
            }
          />
        )}
      </Section>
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
