/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Measure and label's body (viewer › Selection › Panel, Measure and label): the points (numbered, named, dragged by
// their grips) with the measure tool's toggle in their header; the kinds, a toolbar of actions saying what each
// takes, a press adds it; the measurements made, each its value and points, its "…" (Options, Show or Hide, Focus, Select its points, Remove); the
// options for every measurement in a fold. All state is `MeasureSectionModel`'s.

import { derive } from '@molstar/core/reactive';
import { ActionToolbar, Button, type ToolbarAction } from '@molstar/ui/components/button/button';
import { openContextMenu } from '@molstar/ui/components/context-menu/context-menu';
import { Expandable } from '@molstar/ui/components/expandable/expandable';
import { Icon } from '@molstar/ui/components/icon/icon';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { reorderRows } from '@molstar/ui/components/reorder/drag-to-reorder';
import { ReorderGrip } from '@molstar/ui/components/reorder/reorder-grip';
import { type Child, For, Show, uniqueId } from '@molstar/ui/dom';
import { RowOptions, ViewHeading, ViewRow } from '@molstar/ui/shell/view-frame';
import type { MeasurementInfo } from '@molstar/struct-plugin/default';
import { MeasureKinds, type MeasureKindRow, type MeasureSectionModel } from './measure-model.js';

/** A form whose press is a gesture until its release (a slider's drag: one undo step). */
function GestureForm(props: { model: MeasureSectionModel; children: Child }) {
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
    <div onPointerDown={begin} data-measure-form="">
      {props.children}
    </div>
  );
}

/** The points: numbered in the order picked, each its name and structure, its grip and Remove. */
function Points(props: { model: MeasureSectionModel }) {
  const { model } = props;
  const toggle = (
    <Button
      variant="ghost"
      size="xs"
      icon={<Icon name="mouse-pointer-click" />}
      title="Pick points on the canvas · Esc stops"
      pressed={model.toolOn}
      onClick={() => void model.toggleTool()}
    />
  ) as HTMLElement;
  toggle.setAttribute('aria-keyshortcuts', 'M');
  return (
    <div class="msui-list" data-picked="">
      <ViewRow
        plain
        label="Points"
        description={derive(model.picks, (p) =>
          p.length === 0 ? 'none picked' : `${p.length} in the order picked · the last ones measured`,
        )}
        trailing={toggle}
      />
      <Show when={derive(model.picks, (p) => p.length === 0)}>
        {() => (
          <ViewRow
            plain
            label="Pick atoms or residues on the canvas or in the sequence (Select, Shift adds)"
            data-picks-hint=""
          />
        )}
      </Show>
      <div
        class="msui-list"
        data-picks=""
        ref={(el: HTMLElement) => reorderRows(el, '[data-grip]', (id, to) => void model.movePick(Number(id), to))}
      >
        <For each={derive(model.picks, (l) => l.map((p) => p.index))} by={(i) => i}>
          {(index) => {
            const pick = derive(model.picks, (l) => l[index]);
            const step = (delta: -1 | 1) => {
              const to = index + delta;
              if (to < 0 || to >= model.picks.value.length) return false;
              void model.movePick(index, to);
              return String(to);
            };
            return (
              <ViewRow
                data-id={String(index)}
                icon={<span data-point-number="">{String(index + 1)}</span>}
                label={derive(pick, (p) => p?.name ?? '')}
                description={derive(pick, (p) => p?.structure ?? '')}
                trailing={
                  <>
                    <ReorderGrip label={derive(pick, (p) => `Move ${p?.name ?? ''}`)} onStep={step} />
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

/**
 * The kinds as actions (styles §8.5, actions vs content): one toolbar of icon buttons, each named by its kind and
 * saying what it takes; a press adds it; greyed with why it cannot yet, still focusable.
 */
function Kinds(props: { model: MeasureSectionModel }) {
  const { model } = props;
  const actions = model.kinds.value.map((first, index): ToolbarAction => {
    const row = derive(model.kinds, (k) => k[index] as MeasureKindRow);
    return {
      id: first.kind,
      label: first.label,
      icon: first.icon,
      reason: derive(row, (r) => (r.disabled ? `A ${r.label.toLowerCase()} ${r.disabled}` : undefined)),
      tip: derive(row, (r) => `Add a ${r.label.toLowerCase()} (${r.hint})`),
      run: () => void model.add(row.value.kind),
    };
  });
  return <ActionToolbar label="Measure" actions={actions} />;
}

/** A measurement made: its kind's icon, its value, its points; shown or hidden; its "…"; its options under it. */
function AddedRow(props: { model: MeasureSectionModel; measurement: string }) {
  const { model } = props;
  const m = derive(model.added, (l) => l.find((x) => x.ref === props.measurement));
  const kind = (x: MeasurementInfo | undefined) => MeasureKinds.find((k) => k[0] === x?.kind);
  const open = derive(model.editing, (e) => e?.ref === props.measurement);
  // the options toggle is a disclosure of the well under the row (aria-expanded, aria-controls)
  const optionsId = uniqueId('row-options');
  const more = (
    <Button
      variant="ghost"
      size="xs"
      icon={<Icon name="ellipsis" />}
      title="More: hide, focus, select, remove"
      onClick={(e: MouseEvent) => {
        const now = m.value;
        if (!now) return;
        const el = e.currentTarget as HTMLElement;
        const r = el.getBoundingClientRect();
        openContextMenu(
          el.closest<HTMLElement>('.msui-root') ?? document.body,
          { x: r.left, y: r.bottom },
          // its options are the row's own toggle (styles §8.5, the row pattern)
          model.menu(now).filter((i) => i.id !== 'options'),
        );
      }}
    />
  ) as HTMLElement;
  more.setAttribute('aria-haspopup', 'menu');
  return (
    <div data-measurement={props.measurement}>
      <ViewRow
        icon={kind(m.value)?.[2] ?? 'ruler'}
        label={derive(m, (x) => (x ? `${kind(x)?.[1] ?? x.label}${x.value ? ` ${x.value}` : ''}` : ''))}
        description={derive(m, (x) => (x ? x.points.map((p) => p.name).join(' – ') : ''))}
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
              reason={derive(m, (x) => (x && !Object.keys(x.style.params).length ? 'It has no options' : undefined))}
              onClick={() => model.edit(open.value ? undefined : m.value)}
            />
            <Button
              variant="ghost"
              size="xs"
              rowState={derive(m, (x) => x?.visible === false)}
              icon={
                <Show when={derive(m, (x) => x?.visible === false)} fallback={() => <Icon name="eye" />}>
                  {() => <Icon name="eye-off" />}
                </Show>
              }
              title={derive(m, (x) => (x?.visible === false ? 'Hidden: show it' : 'Hide it'))}
              onClick={() => {
                const now = m.value;
                if (now) void model.setVisible(now, !now.visible);
              }}
            />
            {more}
          </>
        }
      />
      <Show when={derive(model.editing, (e) => (e?.ref === props.measurement ? e.form : undefined))}>
        {(form) => (
          <RowOptions label="Options" id={optionsId}>
            <GestureForm model={model}>
              <ParamsForm form={form} />
            </GestureForm>
          </RowOptions>
        )}
      </Show>
    </div>
  );
}

export function MeasureBody(props: { model: MeasureSectionModel }) {
  const { model } = props;
  return (
    <>
      <Points model={model} />
      <ViewHeading>Measure</ViewHeading>
      <div data-kinds="">
        <Kinds model={model} />
      </div>
      <Show when={derive(model.added, (a) => a.length > 0)}>
        {() => (
          <>
            <ViewHeading>Added</ViewHeading>
            <div class="msui-list" data-measurements="">
              <For each={derive(model.added, (l) => l.map((m) => m.ref))} by={(r) => r}>
                {(ref) => <AddedRow model={model} measurement={ref} />}
              </For>
            </div>
          </>
        )}
      </Show>
      <Expandable title="Options for every measurement" variant="concise">
        {() => (
          <GestureForm model={model}>
            <ParamsForm form={model.options} />
          </GestureForm>
        )}
      </Expandable>
    </>
  );
}
