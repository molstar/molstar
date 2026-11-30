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
import { ActionToolbar, Button } from '@molstar/ui/components/button/button';
import { Expandable } from '@molstar/ui/components/expandable/expandable';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { FormGroup, ParamsForm } from '@molstar/ui/components/params/params-form';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { type Child, For, onActive, onCleanup, Show, uniqueId } from '@molstar/ui/dom';
import { RowOptions, ViewHeading, ViewRow, ViewStack } from '@molstar/ui/shell/view-frame';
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

/** A form (or forms) whose press is a gesture until its release (a slider's drag: one undo step), as the canvas card's. */
function Form(props: {
  model: ClippingSectionModel;
  form?: Parameters<typeof ParamsForm>[0]['form'];
  children?: Child;
}) {
  const { model } = props;
  const begin = () => {
    model.beginGesture();
    const end = () => {
      window.removeEventListener('pointerup', end, true);
      window.removeEventListener('pointercancel', end, true);
      model.endGesture();
    };
    window.addEventListener('pointerup', end, true);
    window.addEventListener('pointercancel', end, true);
  };
  return (
    <div onPointerDown={begin} data-clip-form="">
      {props.form ? <ParamsForm form={props.form} /> : props.children}
    </div>
  );
}

/** A fold closed at first, its meta after the title. */
function Fold(props: { title: string; meta?: ReadonlyState<string>; children: () => Child }) {
  return (
    <Expandable
      title={props.title}
      variant="concise"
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

/** The active cut's editor. */
function CutEditor(props: { model: ClippingSectionModel; cut: CutInfo }) {
  const { model, cut } = props;
  return (
    <ViewStack class="msui-cut-editor">
      <Segmented
        options={CutShapeList.map((s) => ({ value: s, label: CutShapeLabels[s], icon: CutShapeIcons[s] as IconName }))}
        iconOnly
        value={cut.shape}
        onChange={(s) => void model.shape(cut.ref, s)}
        aria-label="Shape"
      />
      <ActionToolbar
        label="Cut"
        actions={[
          {
            id: 'flip',
            label: cut.shape === 'plane' ? 'Cut away the other side' : 'Cut away the outside instead',
            icon: 'flip-vertical-2',
            labelled: true,
            pressed: cut.invert,
            tip: cut.shape === 'plane' ? 'Which side it cuts away' : 'Its inside cut away, or its outside',
            run: () => void model.flip(cut),
          },
        ]}
      />
      {/* its one size and what it cuts through, on one label column */}
      <Form model={model}>
        <FormGroup>
          <Show when={derive(model.editor, (e) => e?.size)}>{(size) => <ParamsForm form={size} />}</Show>
          <Show when={model.cutsThrough}>{(f) => <ParamsForm form={f} labels={RepresentationsWords} />}</Show>
        </FormGroup>
      </Form>
      <Fold title="Kept whole" meta={derive(model.cuts, () => (cut.kept ? `${cut.kept} atoms` : 'nothing'))}>
        {() => (
          <ActionToolbar
            label="Kept whole"
            actions={[
              {
                id: 'keep',
                label: 'Keep the selection whole',
                icon: 'shield',
                labelled: true,
                tip: 'The selected atoms left whole by this cut',
                run: () => void model.keep(cut.ref),
              },
              {
                id: 'release',
                label: 'Cut them again',
                icon: 'scissors',
                labelled: true,
                tip: 'Cut these atoms again',
                reason: derive(model.cuts, () => (cut.kept > 0 ? undefined : 'Nothing is kept whole')),
                run: () => void model.release(cut.ref),
              },
            ]}
          />
        )}
      </Fold>
      <Show when={model.editor}>
        {(e) => (
          <>
            <Fold title="Position and size">{() => <Form model={model} form={e.form} />}</Fold>
            {cut.drawn ? <Fold title="In the scene">{() => <Form model={model} form={e.drawing} />}</Fold> : null}
          </>
        )}
      </Show>
    </ViewStack>
  );
}

/** A cut's row: its icon and name open its editor; what it cuts; drawn in the scene; remove. */
function CutRow(props: { model: ClippingSectionModel; cut: CutInfo }) {
  const { model, cut } = props;
  const open = derive(model.active, (a) => a === cut.ref);
  // the options toggle is a disclosure of the well under the row (aria-expanded, aria-controls)
  const optionsId = uniqueId('row-options');
  return (
    <div data-cut={cut.ref}>
      <ViewRow
        icon={CutShapeIcons[cut.shape]}
        label={`${CutShapeLabels[cut.shape]} ${cut.index}`}
        description={derive([model.names, model.cuts], (n, cs) =>
          cutsWhat(cs.find((c) => c.ref === cut.ref) ?? cut, n),
        )}
        // the row opens and closes its editor; its buttons are their own
        onClick={(e: MouseEvent) => {
          if (!(e.target as Element).closest('button')) void model.open(cut.ref, !open.value);
        }}
        aria-expanded={derive(open, (o) => String(o))}
        trailing={
          <>
            <Button
              variant="ghost"
              size="xs"
              icon="sliders-horizontal"
              title="Options"
              aria-expanded={open}
              aria-controls={optionsId}
              rowState={open}
              onClick={() => void model.open(cut.ref, !open.value)}
            />
            <Button
              variant="ghost"
              size="xs"
              icon={<Icon name="scan" />}
              pressed={cut.drawn}
              title={cut.drawn ? 'Drawn in the scene: hide it' : 'Draw it in the scene'}
              onClick={() => void model.draw(cut)}
            />
            <Button
              variant="ghost"
              size="xs"
              icon={<Icon name="trash-2" />}
              title="Remove the cut"
              onClick={() => void model.remove(cut.ref)}
            />
          </>
        }
      />
      <Show when={open}>
        {() => (
          <RowOptions label="Options" id={optionsId}>
            <CutEditor model={model} cut={cut} />
          </RowOptions>
        )}
      </Show>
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
        {/* a row per cut, made again when the cut changes but for what it cuts through (its editor's forms are the
            model's, kept; its Representations checklist stays open while picked) */}
        <For each={model.cuts} by={(c) => JSON.stringify({ ...c, representations: 0 })}>
          {(c) => <CutRow model={model} cut={c} />}
        </For>
      </div>
      <Fold title="Settings" meta={derive(model.settings, settingsMeta)}>
        {() => <Form model={model} form={model.settingsForm} />}
      </Fold>
    </>
  );
}
