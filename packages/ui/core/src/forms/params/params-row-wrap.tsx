/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type Child, onCleanup, setAttr, setText, watch } from '../../dom/index.js';
import { classes as field } from '../../components/field/_generated/field.module.css.js';
import { workingLook } from '../../components/working/working.js';
import { classes } from './_generated/params-form.module.css.js';
import type { ParamEditor, ParamEditorContext } from './params-editors.js';
import { describeBy } from '../../components/field/row.js';
import { disabledId, type Place } from './params-place.js';

/** An editor's control: none (undefined) when it throws (one warning, as the form's log), so the row draws its own. */
export function drawEditor(editor: ParamEditor, context: ParamEditorContext): Child | undefined {
  try {
    return editor(context);
  } catch (e) {
    console.warn(`The editor of '${context.path}' failed; its generic control is drawn.`, e);
    return undefined;
  }
}

/**
 * A row disabled (`ParamsFormModel.disable`: its own, a group's above it, the form's): its controls disabled, the row
 * marked (`data-disabled`), and the reason in a line under the row that disabled it, which every control it disables is
 * described by (`aria-describedby`). A group's (`controls` false) leaves its rows to theirs: each is disabled by it.
 */
export function withDisabled(el: HTMLElement, place: Place, controls = true): HTMLElement {
  const path = place.path.slice(1);
  const by = place.form.disabledBy(path);
  const formId = place.options.formId;
  let line: HTMLElement | undefined;
  let text: Text | undefined;
  let described: string | undefined;
  let observer: MutationObserver | undefined;
  onCleanup(() => observer?.disconnect());
  // The row's controls (and its changed mark) as the reason says now: disabled, described by the line that says why.
  const apply = () => {
    const d = by.value;
    const next = d && disabledId(formId, d.path);
    for (const c of el.querySelectorAll<HTMLButtonElement>(
      `.${field.control} :is(button, input, textarea, select), .${classes.changedMark}`,
    )) {
      c.disabled = !!d;
      describeBy(c, described, false);
      describeBy(c, next, true);
    }
    described = next;
  };
  watch([by], () => {
    const d = by.value;
    const own = d && d.path === path ? d : undefined;
    if (own && !line) {
      text = document.createTextNode('');
      line = (
        <div class={field.fieldNote} id={disabledId(formId, path)}>
          {text}
        </div>
      ) as HTMLElement;
      el.firstElementChild?.after(line);
    }
    if (line && text) {
      setText(text, own?.reason ?? '');
      setAttr(line, 'hidden', !own);
    }
    setAttr(el, 'data-disabled', !!d);
    if (!controls) return;
    apply();
    // While disabled, controls drawn later (a choice's params, a changed mark, an item's form) are disabled as they come.
    if (d && !observer && typeof MutationObserver !== 'undefined') {
      observer = new MutationObserver(apply);
      observer.observe(el, { childList: true, subtree: true });
    } else if (!d && observer) {
      observer.disconnect();
      observer = undefined;
    }
  });
  return el;
}

/** A row's note (`ParamsFormModel.note`): one line under it, a polite status, its controls as they are. */
export function withNote(el: HTMLElement, place: Place): HTMLElement {
  const note = place.form.noteAt(place.path.slice(1));
  let line: HTMLElement | undefined;
  let text: Text | undefined;
  watch([note], () => {
    if (note.value && !line) {
      text = document.createTextNode('');
      line = (
        <div class={field.fieldNote} role="status">
          {text}
        </div>
      ) as HTMLElement;
      el.firstElementChild?.after(line);
    }
    if (!line || !text) return;
    setText(text, note.value ?? '');
    setAttr(line, 'hidden', !note.value);
  });
  return el;
}

/** A row whose edit is on its way (`ParamsFormModel.sending`, action §5): marked, its control as it is, a spinner after its label. */
export function withSending(el: HTMLElement, place: Place): HTMLElement {
  // only where the edits are sent: nothing is made for a form that applies as it is edited
  if (!place.form.options.transactions) return el;
  const after = el.querySelector<HTMLElement>(`.${field.label}`) ?? undefined;
  workingLook(el, { busy: place.form.sending(place.path.slice(1)), ...(after ? { after } : {}) });
  return el;
}

/**
 * A field's error (visual-language B9; `ParamsFormModel.setError`, by the row's path): one line under its row, and its
 * control (what the label names) `aria-invalid` and described by that line. The line is made at the first error.
 */
export function withError(el: HTMLElement, place: Place, labelId: string): HTMLElement {
  const error = place.form.error(place.path.slice(1));
  let line: HTMLElement | undefined;
  let text: Text | undefined;
  // While an error is set, a control drawn again (a choice's params, a list's items) is marked too: one observer of the
  // field's subtree, only then.
  let observer: MutationObserver | undefined;
  const mark = () => {
    const message = error.value;
    for (const c of el.querySelectorAll(`[aria-labelledby~="${labelId}"]`)) {
      setAttr(c, 'aria-invalid', message ? 'true' : undefined);
      describeBy(c, line?.id, !!message);
    }
  };
  onCleanup(() => observer?.disconnect());
  watch([error], () => {
    const message = error.value;
    if (message && !line) {
      text = document.createTextNode('');
      line = (
        <div class={field.fieldError} id={`${labelId}-error`}>
          {text}
        </div>
      ) as HTMLElement;
      el.firstElementChild?.after(line);
    }
    if (!line || !text) return;
    setText(text, message ?? '');
    setAttr(line, 'hidden', !message);
    mark();
    if (message && !observer && typeof MutationObserver !== 'undefined') {
      observer = new MutationObserver(mark);
      observer.observe(el, { childList: true, subtree: true });
    } else if (!message && observer) {
      observer.disconnect();
      observer = undefined;
    }
  });
  return el;
}
