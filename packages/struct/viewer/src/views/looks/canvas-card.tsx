/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canvas settings (viewer › Settings › The canvas): `CanvasCardModel`'s look sections as expandable wells, each look
// section the one form of its params, then extensions' `canvas-section` parts; drawn by Settings, which holds the one
// search (its `query`). The device's rows are Settings' own groups (the same settings), so its section is not drawn.

import { derive, type FedState, type ReadonlyState, State, switchMap, toState } from '@molstar/core/reactive';
import { For, onCleanup, Show } from '@molstar/ui/dom';
import { Expandable } from '@molstar/ui/components/expandable/expandable';
import { FormGroup } from '@molstar/ui/components/field/row';
import { formSearch, ParamsForm, type ParamsSearch, shownRows } from '@molstar/ui/forms/params/params-form';
import { ParamsEditors } from '@molstar/ui/forms/params/params-editors';
import { SectionList } from '@molstar/ui/shell/section-list';
import { ViewHeading } from '@molstar/ui/components/view/blocks';
import type { BuiltInViewContext as StructViewContext } from '../../spec.js';
import type { CanvasCardForm, CanvasCardModel, CanvasCardSection } from './canvas-card-model.js';
import { EffectOrderList, effectOrderParts } from './effect-order-view.js';

/** One search per form (styles §8.4): made once per section, read by the section's visibility and the form alike. */
type FormSearches = ReadonlyMap<CanvasCardForm, ReadonlyState<ParamsSearch | undefined>>;

function Forms(props: { model: CanvasCardModel; section: CanvasCardSection; searches: FormSearches }) {
  // each row's edit is a transaction of its own (a slider's drag: one step); what comes from elsewhere loads in place
  // a section's forms on one pair of columns (viewer › Visual language › Layout, L2), each titled by ui's heading on the
  // text column (L1) where the section has several
  // a form of one row draws no heading (styles §8): the row's own label names it (Occlusion, Fog)
  const one = (f: CanvasCardForm, titled: boolean) => {
    const search = props.searches.get(f)!;
    // derived: a `hideIf` that adds or removes a row adds or removes the heading
    const heading = derive(
      [search, f.form.values],
      (q, v) => titled && shownRows(f.form.params, v as Record<string, unknown>) > 1 && (!q || q.any),
    );
    // the forms stay the group's children (one grid, L2): a form with no match shows no row, its heading hides with it
    if (f.order) return <EffectOrder form={f} search={search} />;
    return (
      <>
        <Show when={heading}>{() => <ViewHeading>{f.title}</ViewHeading>}</Show>
        <ParamsForm form={f.form} search={search} />
      </>
    );
  };

  return (
    <div>
      <FormGroup>{props.section.forms.map((f) => one(f, props.section.forms.length > 1))}</FormGroup>
    </div>
  );
}

/**
 * The effects' order: its one row (its control the list's disclosure, `effectOrderParts`), the list under it while open
 * and the row shows (the search). Across both columns, as any child of the group that is not a form.
 */
function EffectOrder(props: { form: CanvasCardForm; search: ReadonlyState<ParamsSearch | undefined> }) {
  const order = props.form.order!;
  const parts = effectOrderParts(order);
  const editors = new ParamsEditors();
  editors.register({ provider: 'effect-order' }, parts.editor);
  const shown = derive([parts.open, props.search], (o, q) => o && (!q || q.any));
  return (
    <>
      <ParamsForm
        form={props.form.form}
        search={props.search}
        editors={editors}
        describe={() => ({ provider: 'effect-order' })}
      />
      <Show when={shown}>{() => <EffectOrderList id={parts.listId} model={order} />}</Show>
    </>
  );
}

/**
 * The canvas's sections in Settings (viewer › Settings): a section with no match hides, one that matches opens; `opened`
 * (a section's id) opens one. The model is the caller's (made and disposed with the panel).
 */
export function CanvasSections(props: {
  ctx: StructViewContext;
  model: CanvasCardModel;
  query: ReadonlyState<string>;
  opened: ReadonlyState<string | undefined>;
}) {
  const { model, query, opened } = props;
  const searching = derive(query, (q) => q.trim().length > 0);
  const searchesOf = (section: CanvasCardSection): FormSearches =>
    new Map(section.forms.map((f) => [f, formSearch(f.form, query, `${section.title} ${f.title}`)]));
  const shown = (searches: FormSearches) =>
    derive([...searches.values()], (...all) => all.every((s) => !s) || all.some((s) => s?.any));
  return (
    <>
      {/* by the section itself: the background's is made again when the offered styles change */}
      <For each={derive(model.sectionList, (l) => l.filter((s) => !s.device))}>
        {(section) => {
          const own = new State(section.open || opened.value === section.id);
          const sub = opened.subscribe((id) => id === section.id && own.set(true));
          onCleanup(() => sub.unsubscribe());
          const searches = searchesOf(section);
          return (
            <div hidden={derive(shown(searches), (s) => !s)} data-canvas-section={section.id}>
              <Expandable
                title={section.title}
                open={derive([own, searching], (o, s) => o || s)}
                onToggle={(o: boolean) => own.set(o)}
              >
                {() => <Forms model={model} section={section} searches={searches} />}
              </Expandable>
            </div>
          );
        }}
      </For>
      <SectionList shell={props.ctx.shell} slot="canvas-section" ctx={props.ctx} collapsed />
    </>
  );
}

/**
 * Whether any canvas section shows under the search (none: the canvas's heading goes too), the sections followed (made
 * again as styles and what the canvas draws change). The caller disposes it.
 */
export function canvasShown(model: CanvasCardModel, query: ReadonlyState<string>): FedState<boolean> {
  const shown = (sections: readonly CanvasCardSection[]) =>
    derive(
      sections
        .filter((s) => !s.device)
        .flatMap((s) => s.forms.map((f) => formSearch(f.form, query, `${s.title} ${f.title}`))),
      (...q) => q.every((x) => !x) || q.some((x) => x?.any),
    );
  return toState(model.sectionList.pipe(switchMap(shown)), true);
}
