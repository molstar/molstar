/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, listen, type ReadonlyState } from '@molstar/core/reactive';
import { type Child, type MaybeReactive, onCleanup, Show } from '../../dom/index.js';
import { deepActiveElement, focusables } from '../../dom/focus.js';
import { held } from '../../state.js';
import type { Action, ActionSource } from '../action/action.js';
import { Button } from '../button/button.js';
import { Loading } from '../skeleton/skeleton.js';
import { ViewEmpty, ViewError } from '../view/blocks.js';
import { type ContentState, type ContentWords, DefaultContentWords } from './content-state.js';

export interface ViewContentProps<T> {
  state: MaybeReactive<ContentState<T>>;
  /** What is shown once ready: made once, the value followed while it stays ready. */
  children: (value: ReadonlyState<T>) => Child;
  /** Shapes of what loads (`SkeletonRows`), said with the state's words; none: the words. */
  placeholder?: () => Child;
  /** Reads the actions that name a command (action §2). */
  source?: ActionSource;
  words?: ContentWords;
}

/**
 * What a view, a section or an inspector shows of a `ContentState` (styles §8.6): the content once it is ready, else why
 * it is not there and what to do, each in its one look. It adds no box of its own (`display: contents`).
 */
export function ViewContent<T>(props: ViewContentProps<T>) {
  const words = props.words ?? DefaultContentWords;
  const state = held(props.state, { state: 'loading' }) as ReadonlyState<ContentState<T>>;
  const kind = derive(state, (s) => s.state);
  // the last value: what is shown until its place is taken
  let last: T;
  const value = derive(state, (s) => (s.state === 'ready' ? (last = s.value) : last));
  const said = (f: (s: ContentState<T>) => string | undefined) => derive(state, (s) => f(s) ?? '');
  const act = (f: (s: ContentState<T>) => Action | undefined) => (
    <Show when={derive(state, f)}>{(action) => <Button action={action} source={props.source} labelled />}</Show>
  );
  const drawn = (now: ContentState<T>['state']): Child => {
    switch (now) {
      case 'ready':
        return props.children(value);
      case 'loading': {
        const what = said((s) => (s.state === 'loading' ? (s.what ?? words.loading) : ''));
        const cancel = (s: ContentState<T>) => (s.state === 'loading' ? s.cancel : undefined);
        const line = () => (
          <ViewEmpty action={act(cancel)}>
            <span aria-hidden="true">{what}</span>
          </ViewEmpty>
        );
        // the shapes say it alone, unless it can be stopped
        return (
          <Loading label={what}>
            {props.placeholder ? (
              <>
                {props.placeholder()}
                <Show when={derive(state, (s) => !!cancel(s))}>{line}</Show>
              </>
            ) : (
              line()
            )}
          </Loading>
        );
      }
      case 'failed':
        return (
          <ViewError
            quiet
            action={[
              act((s) => (s.state === 'failed' ? s.retry : undefined)),
              act((s) => (s.state === 'failed' ? s.reload : undefined)),
            ]}
          >
            {said((s) => (s.state === 'failed' ? s.message : ''))}
          </ViewError>
        );
      default:
        return (
          <ViewEmpty action={act((s) => (s.state === 'off' || s.state === 'empty' ? s.action : undefined))}>
            {said((s) =>
              s.state === 'off'
                ? (s.offer ?? words.off)
                : s.state === 'empty' || s.state === 'unavailable'
                  ? s.why
                  : '',
            )}
          </ViewEmpty>
        );
    }
  };
  let el: HTMLElement | undefined;
  // the focus on what goes (its Retry) passes to what comes
  let had = false;
  onCleanup(
    listen(kind, () => {
      const active = deepActiveElement();
      had = !!active && !!el?.contains(active);
    }),
  );
  return (
    <div
      ref={(e: HTMLElement) => (el = e)}
      style="display: contents"
      data-content={kind}
      aria-busy={derive(kind, (k) => (k === 'loading' ? 'true' : undefined))}
    >
      <Show when={kind}>
        {(now) => {
          if (had)
            queueMicrotask(() => !deepActiveElement() && el && focusables(el)[0]?.focus({ preventScroll: true }));
          had = false;
          return drawn(now);
        }}
      </Show>
    </div>
  );
}
