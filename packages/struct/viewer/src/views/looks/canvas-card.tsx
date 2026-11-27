/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canvas settings card (viewer › Looks › Canvas settings): `CanvasCardModel`'s sections as expandable wells, each
// look section the one form of its params; This device folded, marked (a preference: no undo, not saved); extensions'
// `canvas-section` parts after. The shell's card chrome holds the title, Close and Back. A chunk of its own, loaded at
// the card's first open (`canvas-card-view.ts`): the app's start carries none of it.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { For, onCleanup, domView, Show } from '@molstar/ui/dom';
import { Expandable, ExpandableList } from '@molstar/ui/components/expandable/expandable';
import {
  FormGroup,
  formSearch,
  ParamsForm,
  type ParamsSearch,
  shownRows,
} from '@molstar/ui/components/params/params-form';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { SectionList } from '@molstar/ui/shell/section-list';
import { ViewHeading, ViewStack, ViewToolbar } from '@molstar/ui/shell/view-frame';
import type { StructViewContext } from '../../spec.js';
import { type CanvasCardForm, CanvasCardModel, type CanvasCardSection, readLookFocus } from './canvas-card-model.js';

/** One search per form (styles §8.4): made once per section, read by the section's visibility and the form alike. */
type FormSearches = ReadonlyMap<CanvasCardForm, ReadonlyState<ParamsSearch | undefined>>;

function Forms(props: { model: CanvasCardModel; section: CanvasCardSection; searches: FormSearches }) {
  const { model } = props;
  // a press is a gesture until its release (a slider's drag: one undo step); the focus in a form holds what comes
  // from elsewhere (EC-42)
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
    return (
      <>
        <Show when={heading}>{() => <ViewHeading>{f.title}</ViewHeading>}</Show>
        <ParamsForm form={f.form} search={search} />
      </>
    );
  };

  return (
    <div
      onPointerDown={begin}
      onFocusIn={() => model.setEditing(true)}
      onFocusOut={(e: FocusEvent) => {
        if (!(e.currentTarget as HTMLElement).contains(e.relatedTarget as Node | null)) model.setEditing(false);
      }}
    >
      <FormGroup>
        {props.section.device ? (
          <div class="msui-block" data-canvas-device-note="">
            This device: neither undone nor saved in a session.
          </div>
        ) : null}
        {props.section.forms.map((f) => one(f, props.section.forms.length > 1))}
      </FormGroup>
    </div>
  );
}

/** The card's view, drawn: a chunk of its own (`CanvasCardView` loads it at the card's first open). */
export const CanvasCard = domView<StructViewContext>(({ ctx }) => {
  const model = new CanvasCardModel(ctx.plugin);
  onCleanup(() => model.dispose());
  // the card's search (ui's long-form pattern, styles §8): rows by label and description, a section's and a form's title
  // taking their words first; a section with no match hides, one that matches opens
  const query = new State('');
  const searching = derive(query, (q) => q.trim().length > 0);
  // opened at a section (`view.open { section }`): it opens; with words (Settings' way to a row), the search shows them
  const opened = new State<string | undefined>(undefined);
  const focus = ctx.focus.subscribe((f) => {
    if (!f) return;
    const { section, words } = readLookFocus(f);
    opened.set(section);
    if (words !== undefined) query.set(words);
  });
  onCleanup(() => focus.unsubscribe());
  const searchesOf = (section: CanvasCardSection): FormSearches =>
    new Map(section.forms.map((f) => [f, formSearch(f.form, query, `${section.title} ${f.title}`)]));
  const shown = (searches: FormSearches) =>
    derive([...searches.values()], (...all) => all.every((s) => !s) || all.some((s) => s?.any));
  return (
    <ViewStack>
      <ViewToolbar label="Canvas settings">
        <TextInput
          search
          aria-label="Search canvas settings"
          placeholder="Search canvas settings"
          value={query}
          onInput={(v: string) => query.set(v)}
        />
      </ViewToolbar>
      <ExpandableList>
        <For each={model.sections} by={(s) => s.id}>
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
                  trailing={
                    section.device ? (
                      <span data-canvas-device="" title="This device" aria-label="This device">
                        ⌁
                      </span>
                    ) : undefined
                  }
                >
                  {() => <Forms model={model} section={section} searches={searches} />}
                </Expandable>
              </div>
            );
          }}
        </For>
      </ExpandableList>
      <SectionList shell={ctx.shell} slot="canvas-section" ctx={ctx} collapsed />
    </ViewStack>
  );
});
