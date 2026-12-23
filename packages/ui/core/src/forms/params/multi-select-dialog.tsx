/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A multi-select's dialog (`MultiSelectRow`'s, params §3): its search, All and None, its options as a checklist. Loaded
// at its first open (a dynamic import), so a form's start carries the row only: the app's start chunk has none of it.

import type { ReadonlyState, State } from '@molstar/core/reactive';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { activeElement, flush, focusables, frame, onCleanup, setAttr, setText, watch } from '../../dom/index.js';
import { state } from '../../state.js';
import { Button } from '../../components/button/button.js';
import { Icon } from '../../components/icon/icon.js';
import { dismissable } from '../../components/popover/dismiss.js';
import { ScrollArea } from '../../components/scroll-area/scroll-area.js';
import { classes as select } from '../../components/select/_generated/select.module.css.js';
import { Floating } from '../../components/popover/floating.js';
import { TextInput } from '../../components/text-input/text-input.js';
import { checklistMatches, ChecklistSearchPast } from './checklist.js';
import { classes } from './_generated/extra-controls.module.css.js';
import type { FieldBinding } from '../../components/field/field-binding.js';
import type { ParamsFormLabels } from './labels.js';

export function MultiSelectDialog(props: {
  label: string;
  param: PD.MultiSelect<any>;
  binding: FieldBinding;
  labels: ParamsFormLabels;
  disabled?: ReadonlyState<ReadonlyMap<unknown, string> | undefined>;
  open: State<boolean>;
  anchor: HTMLElement;
}) {
  const { param, binding, labels, open, anchor } = props;
  const options = param.options;
  const value = () => (binding.value.value ?? []) as readonly unknown[];
  // One edit from open to close (params §3): the choices between are allowed (None mid-choice), the close
  // commits and is judged there.
  binding.gesture?.begin();
  if (binding.gesture) onCleanup(() => binding.gesture?.commit());
  const query = state('');
  const off = (o: unknown) => props.disabled?.value?.get(o);
  // All and None set what can be picked; a choice that cannot keeps its state
  const every = (on: boolean) =>
    binding.set([
      ...value().filter((x) => off(x) !== undefined || !options.some(([o]) => o === x)),
      ...(on ? options.map(([o]) => o).filter((o) => off(o) === undefined) : []),
    ]);
  let layer!: HTMLElement;
  let list!: HTMLElement;
  const input = () => layer.querySelector('input') ?? undefined;
  const buttons = options.map(([o, label]) => {
    const reason = document.createTextNode('');
    const line = (<span class={select.optionReason}>{reason}</span>) as HTMLElement;
    const button = (
      <button
        type="button"
        role="option"
        tabIndex={-1}
        class={select.option}
        onClick={() => {
          if (off(o) !== undefined) return;
          const v = value();
          binding.set(v.includes(o) ? v.filter((x) => x !== o) : [...v, o]);
        }}
      >
        <span class={select.optionText}>
          <span class={select.optionLabel}>{label}</span>
          {line}
        </span>
        <Icon name="check" class={select.check} />
      </button>
    ) as HTMLElement;
    return { o, label, button, line, reason };
  });
  const navigable = () => buttons.filter((b) => !b.button.hidden && off(b.o) === undefined).map((b) => b.button);
  const focus = (i: number) => {
    const all = navigable();
    const at = all[Math.max(0, Math.min(all.length - 1, i))];
    if (!at) return;
    for (const b of buttons) b.button.tabIndex = b.button === at ? 0 : -1;
    at.focus();
  };
  const close = () => {
    open.set(false);
    flush();
  };
  dismissable({ layer: () => layer, anchor, close });
  watch([binding.value, query, ...(props.disabled ? [props.disabled] : [])], () => {
    const v = value();
    for (const b of buttons) {
      const why = off(b.o);
      setAttr(b.button, 'aria-selected', String(v.includes(b.o)));
      setAttr(b.button, 'aria-disabled', why !== undefined ? 'true' : false);
      setAttr(b.button, 'data-tip', why ?? false);
      setText(b.reason, why ?? '');
      b.line.hidden = why === undefined;
      b.button.hidden = !checklistMatches(b.label, query.value);
    }
    // one Tab stop in the list: the focused option, else the first that can be picked
    if (!buttons.some((b) => b.button.tabIndex === 0 && !b.button.hidden)) {
      const first = navigable()[0];
      for (const b of buttons) b.button.tabIndex = b.button === first ? 0 : -1;
    }
  });
  const el = (
    <Floating anchor={anchor} placement="below" onGone={close}>
      <div
        role="dialog"
        aria-label={props.label}
        class={select.list}
        style="display:flex;flex-direction:column"
        ref={(e: HTMLElement) => (layer = e)}
        onKeyDown={(e: KeyboardEvent) => {
          if (e.key === 'Tab') {
            // past its ends: closed, the Tab going on from the field
            const all = focusables(layer).filter((x) => x.tabIndex >= 0);
            const at = activeElement(layer);
            if (at !== (e.shiftKey ? all[0] : all[all.length - 1])) return;
            close();
            anchor.focus();
            return;
          }
          const all = navigable();
          const i = all.indexOf(activeElement(list) as HTMLElement);
          if (e.key === 'ArrowDown') focus(i + 1);
          else if (e.key === 'ArrowUp') i > 0 ? focus(i - 1) : input()?.focus();
          else if (e.key === 'Home' && i >= 0) focus(0);
          else if (e.key === 'End' && i >= 0) focus(all.length - 1);
          else return;
          e.preventDefault();
          e.stopPropagation();
        }}
      >
        <div class={classes.panel}>
          {options.length > ChecklistSearchPast ? (
            <TextInput
              size="sm"
              search
              value={query}
              onInput={(t) => query.set(t)}
              placeholder={labels.search}
              aria-label={labels.search}
            />
          ) : null}
          <div style="display:flex;gap:var(--msui-space-1)">
            <Button size="xs" aria-label={labels.selectAll} onClick={() => every(true)}>
              {labels.all}
            </Button>
            <Button size="xs" aria-label={labels.selectNone} onClick={() => every(false)}>
              {labels.none}
            </Button>
          </div>
        </div>
        <ScrollArea
          contentClass={select.listContent}
          role="listbox"
          aria-label={props.label}
          aria-multiselectable="true"
          ref={(e: HTMLElement) => (list = e)}
        >
          {buttons.map((b) => b.button)}
        </ScrollArea>
      </div>
    </Floating>
  );
  // the focus moves in once it shows (the popover opens on the next microtask): the search, else an option
  frame(() => {
    const i = input();
    if (i) i.focus();
    else focus(0);
  });
  return el;
}
