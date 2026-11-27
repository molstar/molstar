/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Clipping section's body (viewer › Selection › Clipping): the kinds (Front away, Slab, Around it: the core tasks,
// a press each, Measure's rows), New cuts (Through, Keep the selection whole), the cuts (a row each: its shape and name
// opening its editor, what it cuts, drawn in the scene, remove), the active cut's editor (the shape strip, the flip,
// its one size, Cuts through, Kept whole, Position and size, In the scene) and the Settings fold. Its model is
// `ClippingSectionModel`; every press runs a `clipping.*` command.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { Expandable } from '@molstar/ui/components/expandable/expandable';
import { Icon } from '@molstar/ui/components/icon/icon';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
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
  settingsMeta,
} from './clipping-model.js';

/** A form whose press is a gesture until its release (a slider's drag: one undo step), as the canvas card's. */
function Form(props: { model: ClippingSectionModel; form: Parameters<typeof ParamsForm>[0]['form'] }) {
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
      <ParamsForm form={props.form} />
    </div>
  );
}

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

/** New cuts: Through (the types the selection is drawn as, each in or out of what a kind cuts); Keep the selection whole. */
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
            <>
              <Show when={derive(model.types, (t) => t.length > 1)}>
                {() => (
                  <ViewToolbar label="New cuts through these representation types">
                    <span class="msui-muted">Through</span>
                    <For each={model.types}>
                      {(t) => {
                        const on = derive(model.chosen, (c) => c.includes(t));
                        return (
                          <Button
                            size="xs"
                            variant="ghost"
                            pressed={on}
                            title={derive(on, (v) => (v ? `Leave the ${t} whole` : `Cut through the ${t} too`))}
                            onClick={() => model.toggleType(t)}
                          >
                            {t}
                          </Button>
                        );
                      }}
                    </For>
                  </ViewToolbar>
                )}
              </Show>
              <Button
                size="xs"
                variant="ghost"
                block
                pressed={model.keepNew}
                title="A cut added keeps the selected atoms whole: it goes around them"
                onClick={() => model.keepNew.set(!model.keepNew.value)}
              >
                Keep the selection whole
              </Button>
            </>
          )}
        </Fold>
      )}
    </Show>
  );
}

/** Cuts through: the representations it is on first, each on or off (never the last off). */
function CutTargets(props: { model: ClippingSectionModel; cut: CutInfo }) {
  const { model, cut } = props;
  const rows = derive(model.representations, (rs) =>
    [...rs].sort((a, b) => Number(cut.representations.includes(b.ref)) - Number(cut.representations.includes(a.ref))),
  );
  return (
    <div class="msui-list" role="group" aria-label="The representations it cuts" data-cut-targets="">
      <For each={rows} by={(r) => r.ref}>
        {(r) => {
          const on = cut.representations.includes(r.ref);
          return (
            <Button
              size="xs"
              variant="ghost"
              block
              pressed={on}
              title={on ? `Leave ${r.label} whole` : `Cut ${r.label} too`}
              onClick={() => void model.apply(cut.ref, [r.ref], !on)}
            >
              {r.label}
            </Button>
          );
        }}
      </For>
    </div>
  );
}

/** The active cut's editor. */
function CutEditor(props: { model: ClippingSectionModel; cut: CutInfo }) {
  const { model, cut } = props;
  return (
    <ViewStack class="msui-cut-editor">
      <Segmented
        options={CutShapeList.map((s) => ({ value: s, label: CutShapeLabels[s] }))}
        value={cut.shape}
        onChange={(s) => void model.shape(cut.ref, s)}
        aria-label="Shape"
      />
      <Button
        size="xs"
        variant="ghost"
        block
        pressed={cut.invert}
        icon={<Icon name="flip-vertical-2" />}
        title={cut.shape === 'plane' ? 'Which side it cuts away' : 'Its inside cut away, or its outside'}
        onClick={() => void model.flip(cut)}
      >
        {cut.shape === 'plane' ? 'Cut away the other side' : 'Cut away the outside instead'}
      </Button>
      <Show when={derive(model.editor, (e) => e?.size)}>{(size) => <Form model={model} form={size} />}</Show>
      <Fold
        title="Cuts through"
        meta={derive(model.representations, (rs) => `${cut.representations.length}/${rs.length}`)}
      >
        {() => <CutTargets model={model} cut={cut} />}
      </Fold>
      <Fold title="Kept whole" meta={derive(model.cuts, () => (cut.kept ? `${cut.kept} atoms` : 'nothing'))}>
        {() => (
          <ViewToolbar label="Kept whole">
            <Button
              size="xs"
              variant="ghost"
              title="The selected atoms left whole by this cut"
              onClick={() => void model.keep(cut.ref)}
            >
              Keep the selection whole
            </Button>
            <Show when={derive(model.cuts, () => cut.kept > 0)}>
              {() => (
                <Button
                  size="xs"
                  variant="ghost"
                  title="Cut these atoms again"
                  onClick={() => void model.release(cut.ref)}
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
  return (
    <div data-cut={cut.ref}>
      <ViewRow
        icon={CutShapeIcons[cut.shape]}
        label={`${CutShapeLabels[cut.shape]} ${cut.index}`}
        description={derive(model.names, (n) => cutsWhat(cut, n))}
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
        {/* a row per cut, made again when the cut changes (its editor's forms are the model's, kept) */}
        <For each={model.cuts} by={(c) => JSON.stringify(c)}>
          {(c) => <CutRow model={model} cut={c} />}
        </For>
      </div>
      <Fold title="Settings" meta={derive(model.settings, settingsMeta)}>
        {() => <Form model={model} form={model.settingsForm} />}
      </Fold>
    </>
  );
}
