/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Selection as a rail tab (viewer › Selection): the summary on top (Focus, Clear, its menu), the empty hint by mode,
// then the action sections in order, each with its form and one Apply on the selection, greyed with the reason; the
// extensions' sections after. All state is `SelectionPanelModel`'s; this only draws it, and every action is a command.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Button } from '@molstar/ui/components/button/button';
import { type ContextMenuItem, openContextMenu } from '@molstar/ui/components/context-menu/context-menu';
import { Expandable, ExpandableList } from '@molstar/ui/components/expandable/expandable';
import { Icon } from '@molstar/ui/components/icon/icon';
import { LayerList } from '@molstar/ui/components/layer-row/layer-row';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { reorderRows } from '@molstar/ui/components/reorder/drag-to-reorder';
import { ReorderGrip } from '@molstar/ui/components/reorder/reorder-grip';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { Swatches } from '@molstar/ui/components/swatches/swatches';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { type Child, domView, For, onCleanup, Show } from '@molstar/ui/dom';
import { SectionList } from '@molstar/ui/shell/section-list';
import { ViewEmpty, ViewRow, ViewStack, ViewToolbar } from '@molstar/ui/shell/view-frame';
import type { StructResult } from '@molstar/struct-plugin';
import type { StructViewContext } from '../../spec.js';
import { ClippingBody } from './clipping-view.js';
import {
  LayerColors,
  LayerKinds,
  MeasureKinds,
  SectionTitles,
  type SelectionPanelModel,
  SelectionPanelModel as Model,
  type SelectionSectionId,
  ShowTypes,
  SuperposeListed,
  SuperposeMethods,
} from './selection-model.js';

/** Selection's own place in the rail. */
export const SelectionId = 'core.tab.selection';

const hex = (c: number) => `#${c.toString(16).padStart(6, '0')}`;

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

/** A section: its title, its form, one Apply on the selection, greyed with the reason (viewer › Selection). */
function Section(props: {
  model: SelectionPanelModel;
  id: SelectionSectionId;
  label: ReadonlyState<string> | string;
  apply: () => Promise<StructResult | undefined | void>;
  trailing?: Child;
  secondary?: { label: string; onClick(): void };
  children: () => Child;
}) {
  const { model, id } = props;
  const reason = model.reason[id];
  const open = derive(model.open, (o) => o.includes(id));
  const el = (
    <Expandable
      title={SectionTitles[id]}
      open={open}
      onToggle={(o) => model.toggle(id, o)}
      trailing={props.trailing}
      footer={() => (
        <ActionFooter
          label={props.label}
          disabled={derive(reason, (r) => r !== undefined)}
          reason={reason}
          onApply={() => void props.apply()}
          {...(props.secondary ? { secondary: props.secondary } : {})}
        />
      )}
    >
      {() => <ViewStack>{props.children()}</ViewStack>}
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
          <Segmented
            options={LayerKinds.map(([value, label]) => ({ value, label }))}
            value={model.layerKind}
            aria-label="What to apply"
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
                />
              ) : kind === 'substance' ? (
                <ParamsForm form={model.material} />
              ) : (
                <ParamsForm form={model.amount} />
              )
            }
          </Show>
          <Show when={model.layerOn}>{(form) => <ParamsForm form={form} />}</Show>
          <LayerList model={model.layerList} />
        </>
      )}
    </Section>
  );
}

/**
 * The parts picked for a measurement, in the order added (the last ones are measured): each its words, its grip (drag,
 * or the arrows on it: viewer › Visual language, a list that can be reordered is dragged) and Remove.
 */
function PickedParts(props: { model: SelectionPanelModel }) {
  const { model } = props;
  return (
    <div class="msui-list" data-picked="">
      <ViewRow
        plain
        label={derive(model.picked, (n) =>
          n === 0 ? 'Nothing picked yet: pick on the canvas or in the sequence' : `${n} picked, in the order added`,
        )}
      />
      <div
        class="msui-list"
        data-picks=""
        ref={(el: HTMLElement) => reorderRows(el, '[data-grip]', (id, to) => void model.movePick(Number(id), to))}
      >
        <For each={derive(model.pickedParts, (l) => l.map((p) => p.index))} by={(i) => i}>
          {(index) => {
            const part = derive(model.pickedParts, (l) => l[index]);
            const step = (delta: -1 | 1) => {
              const to = index + delta;
              if (to < 0 || to >= model.pickedParts.value.length) return false;
              void model.movePick(index, to);
              return String(to);
            };
            return (
              <ViewRow
                data-id={String(index)}
                icon="mouse-pointer-click"
                label={derive(part, (p) => `${index + 1}. ${p?.label ?? ''}`)}
                description={derive(part, (p) => (p?.measured ? 'measured' : ''))}
                trailing={
                  <>
                    <ReorderGrip label={derive(part, (p) => `Move ${p?.label ?? ''}`)} onStep={step} />
                    <Button
                      variant="ghost"
                      size="xs"
                      icon={<Icon name="x" />}
                      title="Remove"
                      onClick={() => void model.removePick(index)}
                    />
                  </>
                }
              />
            );
          }}
        </For>
      </div>
    </div>
  );
}

/** The panel's sections in order: each its form and Apply. */
function Sections(props: { model: SelectionPanelModel }) {
  const { model } = props;
  return (
    <ExpandableList>
      <ColorSection model={model} />
      <Section model={model} id="show-as" label="Apply" apply={() => model.showAs()}>
        {() => (
          <>
            <Segmented
              options={ShowTypes.map(([value, label]) => ({ value, label }))}
              value={model.showType}
              label="Type"
            />
            <Segmented
              options={[
                { value: 'add', label: 'Add' },
                { value: 'replace', label: 'Replace' },
              ]}
              value={model.showMode}
              aria-label="Beside the others or in their place"
            />
          </>
        )}
      </Section>
      <Section model={model} id="component" label="Add" apply={() => model.addComponent()}>
        {() => {
          model.suggestName();
          return (
            <>
              <TextInput value={model.componentName} aria-label="Name" onInput={(v) => model.componentName.set(v)} />
              <Segmented
                options={[{ value: 'none', label: 'None' }, ...ShowTypes.map(([value, label]) => ({ value, label }))]}
                value={model.componentType}
                label="Show as"
              />
            </>
          );
        }}
      </Section>
      <Section
        model={model}
        id="measure"
        label="Add"
        apply={() => model.measure()}
        trailing={count(model.measurements)}
      >
        {() => (
          <>
            <Segmented
              options={MeasureKinds.map(([value, label]) => ({ value, label }))}
              value={model.measureKind}
              label="Measure"
            />
            <Show when={model.measureWhy}>{(why) => <ViewRow plain label={why} />}</Show>
            <PickedParts model={model} />
            <div class="msui-block">
              {/* the next step while a measurement cannot be added yet: the measure tool, so clicks on the structure pick
                  atoms; named for what happens next (viewer › Visual language, Words); one button, so the focus stays
                  when that changes */}
              <Button
                variant={derive(model.measureWhy, (w) => (w ? 'primary' : 'default'))}
                icon={<Icon name="ruler" />}
                title="Clicks on the structure pick atoms for the measurement · Esc stops"
                onClick={() => void model.measureOnCanvas()}
              >
                {model.measureNext}
              </Button>
            </div>
            <ParamsForm form={model.measureOptions} />
            <div class="msui-list" data-measurements="">
              <For each={model.measurements} by={(m) => m.ref}>
                {(m) => (
                  <ViewRow
                    icon="ruler"
                    label={m.label}
                    trailing={
                      <Button
                        variant="ghost"
                        size="xs"
                        icon={<Icon name="x" />}
                        title="Remove"
                        onClick={() => void model.removeMeasurement(m.ref)}
                      />
                    }
                  />
                )}
              </For>
            </div>
          </>
        )}
      </Section>
      <Section
        model={model}
        id="clipping"
        label="Add a cut"
        apply={() => model.clipping.add()}
        trailing={count(model.clipping.cuts)}
      >
        {() => <ClippingBody model={model.clipping} selected={derive(model.summary, (s) => !s.empty)} />}
      </Section>
      <Section
        model={model}
        id="superpose"
        label="Superpose"
        apply={() => model.superpose()}
        trailing={count(model.superposed)}
      >
        {() => <Superpose model={model} />}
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

/** Superpose: the method, each structure's contribution (the reference first, a press makes one the reference). */
function Superpose(props: { model: SelectionPanelModel }) {
  const { model } = props;
  return (
    <>
      <Segmented
        options={SuperposeMethods.map(([value, label]) => ({ value, label }))}
        value={model.method}
        label="Method"
      />
      <Show when={derive(model.method, (m) => m === 'by-chains' || m === 'by-tm-align' || m === 'by-database')}>
        {() => (
          <Segmented
            options={[
              { value: true, label: 'C-alpha trace' },
              { value: false, label: 'All atoms' },
            ]}
            value={model.traceOnly}
            label="Atoms"
          />
        )}
      </Show>
      <div class="msui-list" data-superpose="">
        <For
          each={derive([model.superposeRows, model.showAllStructures], (rows, all) =>
            all ? rows : rows.slice(0, SuperposeListed),
          )}
          by={(r) => `${r.ref}:${r.role}:${r.why}`}
        >
          {(row) => (
            <ViewRow
              icon="box"
              label={row.label}
              description={`${row.role === 'reference' ? 'reference' : row.role === 'moves' ? 'moves onto it' : 'left out'} · ${row.why}`}
              trailing={
                row.role === 'moves' ? (
                  <Button variant="ghost" size="xs" rowState onClick={() => model.reference.set(row.ref)}>
                    Reference
                  </Button>
                ) : undefined
              }
            />
          )}
        </For>
        <Show
          when={derive([model.superposeRows, model.showAllStructures], (rows, all) =>
            !all && rows.length > SuperposeListed ? rows.length : undefined,
          )}
        >
          {(n) => (
            <Button variant="ghost" size="xs" onClick={() => model.showAllStructures.set(true)}>
              {`Show all (${n})`}
            </Button>
          )}
        </Show>
        <For each={model.superposed} by={(s) => s.structure}>
          {(s) => (
            <ViewRow
              icon="superpose"
              label={model.label(s.structure)}
              description={`RMSD ${s.rmsd.toFixed(2)} Å`}
              trailing={
                <Button variant="ghost" size="xs" onClick={() => void model.unsuperpose(s.structure)}>
                  Put back
                </Button>
              }
            />
          )}
        </For>
      </div>
    </>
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
