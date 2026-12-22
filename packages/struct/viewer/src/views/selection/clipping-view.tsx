/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Clipping section's body (viewer › Selection › Clipping): Cut (the shape strip chosen once, then Through the
// middle, Around the selection, Draw), New cuts (Representations: what they go through; Keep whole), the cuts (a row
// each: its shape and name opening its editor, what it cuts, Options, remove), the active cut's editor (the flip, its one
// size, Representations: what it cuts through, Kept whole, Position and size, Show the plane and In the scene; its shape
// kept)
// and the Settings fold. Its model is `ClippingSectionModel`; every press runs a `clipping.*` command. A list of
// representations is the one field (`@molstar/ui`'s multi-select checklist, params §3).

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { ActionToolbar, Button } from '@molstar/ui/components/button/button';
import { Expandable } from '@molstar/ui/components/expandable/expandable';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { FormGroup } from '@molstar/ui/components/field/row';
import { ParamsForm } from '@molstar/ui/forms/params/params-form';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { type Child, For, onActive, onCleanup, Show, uniqueId } from '@molstar/ui/dom';
import { RowOptions, ViewRow } from '@molstar/ui/components/view/row';
import { SwitchRow } from '@molstar/ui/components/view/switch-row';
import { ViewHeading, ViewStack } from '@molstar/ui/components/view/blocks';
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
      variant="concise"
      trailing={props.meta ? <span class="msui-muted">{props.meta}</span> : undefined}
    >
      {props.children}
    </Expandable>
  );
}

/**
 * Cut: the shape chosen once (the strip), then where it goes as actions (Through the middle, Around the selection, Draw:
 * pressed while armed), each greyed with why it cannot and saying what it makes for the shape.
 */
function CutActions(props: { model: ClippingSectionModel }) {
  const { model } = props;
  const row = (index: number) => derive(model.kinds, (k) => k[index] as CutKindRow);
  return (
    <>
      <Segmented
        options={CutShapeList.map((s) => ({ value: s, label: CutShapeLabels[s], icon: CutShapeIcons[s] as IconName }))}
        iconOnly
        size="lg"
        value={model.shape}
        onChange={(s) => model.shape.set(s)}
        aria-label="Shape"
      />
      <ActionToolbar
        label="Cut"
        actions={model.kinds.value.map((k, index) => {
          const r = row(index);
          return {
            id: k.kind,
            label: k.label,
            icon: k.icon,
            labelled: true,
            tip: derive(r, (x) => x.hint),
            reason: derive(r, (x) => (x.disabled ? `${x.label} ${x.disabled}` : undefined)),
            ...(k.kind === 'draw' ? { pressed: model.drawing } : {}),
            run: () => void model.add(k.kind),
          };
        })}
      />
    </>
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
  const drawn = derive(cut, (c) => c.drawn);
  return (
    <ViewStack>
      <ActionToolbar
        label="This cut"
        actions={[
          {
            id: 'flip',
            label: derive(plane, (p) => (p ? 'Cut away the other side' : 'Cut away the outside instead')),
            icon: 'flip-vertical-2',
            labelled: true,
            pressed: derive(cut, (c) => c.invert),
            tip: derive(plane, (p) => (p ? 'Which side it cuts away' : 'Its inside cut away, or its outside')),
            run: () => void model.flip(cut.value),
          },
        ]}
      />
      {/* its one size and what it cuts through, on one label column */}
      <FormGroup>
        <Show when={derive(model.editor, (e) => e?.size)}>{(size) => <ParamsForm form={size} />}</Show>
        <Show when={model.cutsThrough}>{(f) => <ParamsForm form={f} labels={RepresentationsWords} />}</Show>
      </FormGroup>
      <Fold title="Kept whole" meta={derive(cut, (c) => (c.kept ? `${c.kept} atoms` : 'nothing'))}>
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
                run: () => void model.keep(cut.value.ref),
              },
              {
                id: 'release',
                label: 'Cut them again',
                icon: 'scissors',
                labelled: true,
                tip: 'Cut these atoms again',
                reason: derive(cut, (c) => (c.kept > 0 ? undefined : 'Nothing is kept whole')),
                run: () => void model.release(cut.value.ref),
              },
            ]}
          />
        )}
      </Fold>
      <Show when={model.editor}>
        {(e) => (
          <>
            <Fold title="Position and size">{() => <ParamsForm form={e.form} />}</Fold>
            {/* drawn in the scene: a labelled switch here, not a row icon (the author: "the 'draw it in the scene'
                control to be option in the options instead so it's more obvious?"); its look folded under it */}
            <SwitchRow
              label={derive(cut, (c) => `Show the ${CutShapeLabels[c.shape].toLowerCase()}`)}
              description="Drawn in the scene"
              on={drawn}
              onChange={() => void model.draw(cut.value)}
            />
            <Show when={drawn}>{() => <Fold title="In the scene">{() => <ParamsForm form={e.drawing} />}</Fold>}</Show>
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
  // the options toggle is a disclosure of the well under the row (aria-expanded, aria-controls)
  const optionsId = uniqueId('row-options');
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
              icon="sliders-horizontal"
              title="Options"
              aria-expanded={open}
              aria-controls={optionsId}
              rowState={open}
              onClick={() => void model.open(ref, !open.value)}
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
      {/* the strip and the actions straight in the section's stack: at its inset (a strip is a block, styles §8.3) */}
      <CutActions model={model} />
      <AddOptions model={model} selected={props.selected} />
      <Show when={derive(model.cuts, (c) => c.length > 0)}>{() => <ViewHeading>Cuts</ViewHeading>}</Show>
      <div data-cuts="">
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
