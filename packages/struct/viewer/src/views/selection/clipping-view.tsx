/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Clipping section's body (viewer › Selection › Clipping): the kinds (Front away, Slab, Around it: the core tasks,
// a press each, Measure's rows), New cuts (Representations: what they go through; Keep whole), the cuts (a row each:
// its shape and name opening its editor, what it cuts, drawn in the scene, remove), the active cut's editor (the shape
// strip, the flip, its one size, Representations: what it cuts through, Kept whole, Position and size, In the scene)
// and the Settings fold. Its model is `ClippingSectionModel`; every press runs a `clipping.*` command. A list of
// representations is the one field (`@molstar/ui`'s multi-select checklist, params §3).

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { Expandable } from '@molstar/ui/components/expandable/expandable';
import { Icon } from '@molstar/ui/components/icon/icon';
import { FormGroup, ParamsForm } from '@molstar/ui/components/params/params-form';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { type Child, For, onActive, onCleanup, Show } from '@molstar/ui/dom';
import { ViewHeading, ViewRow, ViewStack, ViewToolbar } from '@molstar/ui/shell/view-frame';
import type { CutInfo } from '@molstar/struct-plugin/default';
import {
  type ClippingSectionModel,
  type CutKindRow,
  CutShapeIcons,
  CutShapeLabels,
  CutShapeList,
  cutsWhat,
  RepresentationsWords,
  settingsMeta,
} from './clipping-model.js';

/** A fold closed at first, its meta after the title. */
function Fold(props: { title: string; meta?: ReadonlyState<string>; children: () => Child }) {
  return (
    <Expandable
      title={props.title}
      variant="flat"
      trailing={props.meta ? <span class="msui-muted">{props.meta}</span> : undefined}
    >
      {props.children}
    </Expandable>
  );
}

/** A kind: a row that adds it on a press (Enter, Space), saying what it does; greyed with why it cannot. */
function KindRow(props: { model: ClippingSectionModel; index: number }) {
  const { model, index } = props;
  const row = derive(model.kinds, (k) => k[index] as CutKindRow);
  const press = () => void model.add(row.value.kind);
  return (
    <ViewRow
      role="button"
      tabIndex={0}
      data-kind={row.value.kind}
      aria-disabled={derive(row, (r) => (r.disabled ? 'true' : undefined))}
      aria-description={derive(row, (r) => r.disabled)}
      data-tip={derive(row, (r) => (r.disabled ? `${r.label} ${r.disabled}` : r.hint))}
      icon={row.value.icon}
      label={row.value.label}
      description={derive(row, (r) => r.disabled ?? r.hint)}
      onClick={press}
      onKeyDown={(e: KeyboardEvent) => {
        if (e.key !== 'Enter' && e.key !== ' ') return;
        e.preventDefault();
        press();
      }}
    />
  );
}

/** New cuts: the representation types they go through (the selection's, by their names); Keep whole. */
function AddOptions(props: { model: ClippingSectionModel; selected: ReadonlyState<boolean> }) {
  const { model } = props;
  return (
    <Show when={props.selected}>
      {() => (
        <Fold
          title="New cuts"
          meta={derive([model.keepNew, model.types, model.chosen], (k, t, c) =>
            [c.length < t.length ? `${c.length}/${t.length} types` : '', k ? 'selection whole' : '']
              .filter(Boolean)
              .join(' · '),
          )}
        >
          {() => (
            <FormGroup>
              <Show when={model.through}>{(f) => <ParamsForm form={f} labels={RepresentationsWords} />}</Show>
              <ParamsForm form={model.newCutsForm} />
            </FormGroup>
          )}
        </Fold>
      )}
    </Show>
  );
}

/** The active cut's editor: its forms the model's, made once per cut and loaded in place (a drag keeps its slider). */
function CutEditor(props: { model: ClippingSectionModel; cut: ReadonlyState<CutInfo> }) {
  const { model, cut } = props;
  const plane = derive(cut, (c) => c.shape === 'plane');
  return (
    <ViewStack class="msui-cut-editor">
      <Segmented
        options={CutShapeList.map((s) => ({ value: s, label: CutShapeLabels[s] }))}
        value={derive(cut, (c) => c.shape)}
        onChange={(s) => void model.shape(cut.value.ref, s)}
        aria-label="Shape"
      />
      <Button
        size="xs"
        variant="ghost"
        block
        pressed={derive(cut, (c) => c.invert)}
        icon={<Icon name="flip-vertical-2" />}
        title={derive(plane, (p) => (p ? 'Which side it cuts away' : 'Its inside cut away, or its outside'))}
        onClick={() => void model.flip(cut.value)}
      >
        {derive(plane, (p) => (p ? 'Cut away the other side' : 'Cut away the outside instead'))}
      </Button>
      {/* its one size and what it cuts through, on one label column */}
      <FormGroup>
        <Show when={derive(model.editor, (e) => e?.size)}>{(size) => <ParamsForm form={size} />}</Show>
        <Show when={model.cutsThrough}>{(f) => <ParamsForm form={f} labels={RepresentationsWords} />}</Show>
      </FormGroup>
      <Fold title="Kept whole" meta={derive(cut, (c) => (c.kept ? `${c.kept} atoms` : 'nothing'))}>
        {() => (
          <ViewToolbar label="Kept whole">
            <Button
              size="xs"
              variant="ghost"
              title="The selected atoms left whole by this cut"
              onClick={() => void model.keep(cut.value.ref)}
            >
              Keep the selection whole
            </Button>
            <Show when={derive(cut, (c) => c.kept > 0)}>
              {() => (
                <Button
                  size="xs"
                  variant="ghost"
                  title="Cut these atoms again"
                  onClick={() => void model.release(cut.value.ref)}
                >
                  Cut them again
                </Button>
              )}
            </Show>
          </ViewToolbar>
        )}
      </Fold>
      <Show when={model.editor}>
        {(e) => (
          <>
            <Fold title="Position and size">{() => <ParamsForm form={e.form} />}</Fold>
            <Show when={derive(cut, (c) => c.drawn)}>
              {() => <Fold title="In the scene">{() => <ParamsForm form={e.drawing} />}</Fold>}
            </Show>
          </>
        )}
      </Show>
    </ViewStack>
  );
}

/** A cut's row, keyed by its ref: its icon and name open its editor; what it cuts; drawn in the scene; remove. */
function CutRow(props: { model: ClippingSectionModel; cut: ReadonlyState<CutInfo> }) {
  const { model, cut } = props;
  const ref = cut.value.ref;
  const open = derive(model.active, (a) => a === ref);
  const drawn = derive(cut, (c) => c.drawn);
  return (
    <div data-cut={ref}>
      <ViewRow
        icon={<Show when={derive(cut, (c) => c.shape)}>{(s) => <Icon name={CutShapeIcons[s] as never} />}</Show>}
        label={derive(cut, (c) => `${CutShapeLabels[c.shape]} ${c.index}`)}
        description={derive([model.names, cut], (n, c) => cutsWhat(c, n))}
        // the row opens and closes its editor; its buttons are their own
        onClick={(e: MouseEvent) => {
          if (!(e.target as Element).closest('button')) void model.open(ref, !open.value);
        }}
        aria-expanded={derive(open, (o) => String(o))}
        trailing={
          <>
            <Button
              variant="ghost"
              size="xs"
              icon={<Icon name="scan" />}
              pressed={drawn}
              title={derive(drawn, (d) => (d ? 'Drawn in the scene: hide it' : 'Draw it in the scene'))}
              onClick={() => void model.draw(cut.value)}
            />
            <Button
              variant="ghost"
              size="xs"
              icon={<Icon name="trash-2" />}
              title="Remove the cut"
              onClick={() => void model.remove(ref)}
            />
          </>
        }
      />
      <Show when={open}>{() => <CutEditor model={model} cut={cut} />}</Show>
    </div>
  );
}

export function ClippingBody(props: { model: ClippingSectionModel; selected: ReadonlyState<boolean> }) {
  const { model } = props;
  // the handles live while the body is shown: folded, another section, another tab, the panel closed end them (the
  // section's activity), the cut staying; shown again, the active cut's come back
  onActive((active) => void model.setShown(active));
  onCleanup(() => void model.setShown(false));
  return (
    <>
      <ViewHeading>Cut</ViewHeading>
      <div class="msui-list" data-kinds="">
        {model.kinds.value.map((_, index) => (
          <KindRow model={model} index={index} />
        ))}
      </div>
      <AddOptions model={model} selected={props.selected} />
      <Show when={derive(model.cuts, (c) => c.length > 0)}>{() => <ViewHeading>Cuts</ViewHeading>}</Show>
      <div class="msui-list" data-cuts="">
        {/* a row per cut, keyed by its ref (nothing that holds a control is keyed by a value it edits): a drag, a
            flip, a shape changed keep the row, its editor and its slider */}
        <For each={model.refs}>{(ref) => <CutRow model={model} cut={model.cut(ref)} />}</For>
      </div>
      <Fold title="Settings" meta={derive(model.settings, settingsMeta)}>
        {() => <ParamsForm form={model.settingsForm} />}
      </Fold>
    </>
  );
}
