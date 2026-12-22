/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// What the active field takes (commands §5.3): the line above the list (an error, a hint, the assistant's state), a
// slider's range, and the choices as options of a listbox. Always the active field's.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { CommandInvocation } from '../invocation.js';
import type { FieldChoice, FieldChoices } from '../sentence.js';
import { For, Show, setAttr, setShown, setText, watch } from '../../dom/index.js';
import { Icon } from '../../components/icon/icon.js';
import { ScrollArea } from '../../components/scroll-area/scroll-area.js';
import { Select } from '../../components/select/select.js';
import { classes as menu } from './_generated/command-menu.module.css.js';
import { classes } from './_generated/sentence.module.css.js';

/**
 * One line above the list: the field's error (an alert; a `not-found` one a warning: the text reads, it names nothing),
 * else what the assistant is doing or could do, its note, or a format's hint; then the format's second control while
 * it applies (commands §2.2). Hidden when there is nothing to say.
 */
export function FieldLine(props: {
  invocation: CommandInvocation<any>;
  choices: ReadonlyState<FieldChoices | undefined>;
}) {
  const { invocation } = props;
  const s = invocation.state;
  const error = derive(s, (x) => x.error);
  const info = derive([s, props.choices], (x, c) => {
    if (x.error) return '';
    const words = x.text.trim();
    if (x.status === 'resolving') return `Reading “${words}”…`;
    if (x.canAssist) return `Tab: the assistant reads “${words}”`;
    if (x.note) return x.note;
    return c?.hint ?? '';
  });
  const text = document.createTextNode('');
  const line = (<p class={classes.line}>{text}</p>) as HTMLElement;
  watch([info], () => {
    setText(text, info.value);
    setShown(line, !!info.value);
  });
  return (
    <>
      <Show when={error}>
        {(e) => (
          <p class={classes.line} data-tone={e.kind === 'not-found' ? 'warning' : 'error'} role="alert">
            {e.message}
            {e.hint ? <span class={classes.lineHint}> {e.hint}</span> : null}
          </p>
        )}
      </Show>
      {line}
      <Show when={invocation.control}>
        {(c) => {
          let control: HTMLElement | undefined;
          return (
            <div
              ref={(el: HTMLElement) => {
                control = el;
              }}
              class={classes.control}
              onMouseDown={(e: MouseEvent) => e.preventDefault()}
            >
              {/* a language picked once per query: a select, the registry's every one (styles §5, when a strip fits) */}
              <span class={classes.controlLabel}>{c.label}</span>
              <Select
                size="sm"
                options={c.options}
                value={derive(invocation.control, (x) => x?.value ?? '')}
                onChange={(v: string) => invocation.setControl(v)}
                aria-label={c.label}
                // closed (a pick, Escape), the focus back in the input: the menu keeps the keyboard (commands §5.3)
                refocus={() => inputOf(control)}
              />
            </div>
          );
        }}
      </Show>
    </>
  );
}

/** The menu's input around an element of the sentence (the first ancestor holding one). */
function inputOf(el: Element | undefined): HTMLElement | null {
  for (let a = el?.parentElement; a; a = a.parentElement) {
    const input = a.querySelector<HTMLElement>('input[role=combobox]');
    if (input) return input;
  }
  return null;
}

/**
 * The highlighted choice's explanation (a query read back), under the list, wrapped: what a one-line `detail` cannot
 * say (commands §5.3). Hidden when it has none.
 */
export function Explanation(props: {
  invocation: CommandInvocation<any>;
  items: ReadonlyState<readonly FieldChoice[]>;
}) {
  const text = derive([props.invocation.state, props.items], (s, items) => items[s.pick]?.explanation ?? '');
  const node = document.createTextNode('');
  const el = (<p class={classes.explanation}>{node}</p>) as HTMLElement;
  watch([text], () => {
    setText(node, text.value);
    setShown(el, !!text.value);
  });
  return el;
}

/** A slider's range (a number with min and max): drag sets the value and keeps the field active. */
export function RangeRow(props: { invocation: CommandInvocation<any> }) {
  const { invocation } = props;
  // Keyed by the layer's range (the same object while the field and its bounds are): a value set while dragging keeps
  // the input under the pointer.
  return (
    <Show when={invocation.range}>
      {(r) => {
        const field = invocation.sentence.value.find((f) => f.id === r.field);
        // in positions: the value's, or its logarithm's on a log scale (`PD.getNumericSlider`)
        const track = PD.getNumericSlider({
          type: 'number',
          defaultValue: r.min,
          min: r.min,
          max: r.max,
          step: r.step,
          scale: r.scale,
        })!;
        const input = (
          <input
            class={classes.range}
            type="range"
            min={String(track.min)}
            max={String(track.max)}
            step={track.step === undefined ? 'any' : String(track.step)}
            aria-label={field?.label ?? r.field}
            onInput={(e) => invocation.set(r.field, track.value(Number(e.currentTarget.value)), { stay: true })}
          />
        ) as HTMLInputElement;
        const shown = document.createTextNode('');
        const value = derive(invocation.sentence, (all) => {
          const f = all.find((x) => x.id === r.field);
          return f ? (f.value ?? f.defaultValue) : undefined;
        });
        watch([value], () => {
          const v = typeof value.value === 'number' ? value.value : r.min;
          const position = track.position(v);
          if (input.valueAsNumber !== position) input.value = String(position);
          setText(shown, String(v));
        });
        return (
          <div class={classes.rangeRow}>
            <span class={`${classes.rangeEnd} msui-num`}>{String(r.min)}</span>
            {input}
            <span class={`${classes.rangeEnd} msui-num`}>{String(r.max)}</span>
            <span class={`${classes.rangeValue} msui-num`}>{shown}</span>
          </div>
        );
      }}
    </Show>
  );
}

/**
 * The active field's choices as a listbox (the input owns it: `aria-controls`, `aria-activedescendant`): the current
 * value checked in the icon slot, the label, its detail. A click takes it; the pointer highlights it. A press keeps the
 * focus in the input.
 */
export function ChoiceList(props: {
  invocation: CommandInvocation<any>;
  items: ReadonlyState<readonly FieldChoice[]>;
  id: string;
  optionId(i: number): string;
  onTaken(): void;
}) {
  const { invocation } = props;
  const pick = derive(invocation.state, (s) => s.pick);
  return (
    <ScrollArea
      class={menu.list}
      contentClass={menu.listContent}
      id={props.id}
      role="listbox"
      aria-label="Choices"
      onPointerDown={(e: PointerEvent) => e.preventDefault()}
      onMouseDown={(e: MouseEvent) => e.preventDefault()}
    >
      <For each={props.items}>
        {(c, i) => {
          const option = (
            <div
              class={menu.row}
              role="option"
              onClick={() => {
                invocation.accept(i.value);
                props.onTaken();
              }}
              onPointerMove={() => invocation.point(i.value)}
            >
              <span class={menu.rowSlot}>{c.current ? <Icon name="check" /> : null}</span>
              <span class={menu.rowTitle} data-current={c.current ? '' : undefined}>
                {c.label}
              </span>
              <span class={menu.rowMeta} title={c.detail || undefined}>
                {c.detail ?? ''}
              </span>
              <span />
            </div>
          ) as HTMLElement;
          // Its place and whether it is the pick: only a move of the pick or of the row wakes it, not a keystroke.
          watch([pick, i], () => {
            setAttr(option, 'id', props.optionId(i.value));
            setAttr(option, 'aria-selected', String(pick.value === i.value));
            if (pick.value === i.value) queueMicrotask(() => option.scrollIntoView?.({ block: 'nearest' }));
          });
          return option;
        }}
      </For>
    </ScrollArea>
  );
}
