/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A contributed view in an element (shell §2, Lazy views), apart from the shell's frame around one (`view-frame.tsx`: a
// header, menus): who mounts a view with no shell loads none of that.

import { State } from '@molstar/core/reactive';
import { codeFailed, type ContentState, DefaultContentWords } from '../components/content/content-state.js';
import { ViewContent } from '../components/content/view-content.js';
import { onCleanup, render, requireScope, type ViewRenderer } from '../dom/index.js';
import { LoadOnce } from '../load-once.js';
import { classes } from './_generated/view.module.css.js';
import type { ShellLabels } from './shell-labels.js';
import type { ShellViewContext } from './shell-model.js';

/**
 * Mounts a contributed view (a `ViewRenderer`: this runtime's, a custom element, React's) into an element of its own,
 * in a child scope of the current one: paused with it (a folded section, a covered view), disposed with it.
 */
export function ViewHost<C>(props: { renderer: ViewRenderer<C>; ctx: C; class?: string }) {
  const owner = requireScope('ViewHost');
  const scope = owner.child();
  const host = document.createElement('div');
  host.className = props.class ? `${classes.host} ${props.class}` : classes.host;
  const dispose = props.renderer.mount(host, props.ctx, scope);
  onCleanup(() => {
    dispose();
    scope.dispose();
  });
  return host;
}

/**
 * A renderer loaded on its first show (shell §2, Lazy views): `load` is asked when it is first mounted, once (what it
 * gave is kept). A load that fails draws one line in the view, "<what> could not load", with a Retry that asks again;
 * the app goes on (one gone since the page was opened: a Reload). `labels` default to the shell's own (`ShellLabels.loadFailed`, `retry`), without a shell to `DefaultContentWords`.
 */
export function lazyView<C extends object>(
  load: () => Promise<ViewRenderer<C>>,
  options: { what: string; labels?: Partial<Pick<ShellLabels, 'loadFailed' | 'retry' | 'pageUpdated' | 'reload'>> },
): ViewRenderer<C> {
  const code = new LoadOnce(load);
  return {
    mount(host, ctx, scope) {
      let stopped = false;
      let leave: (() => void) | undefined;
      // a host that mounts a view by itself may have no shell: the words by default then
      const own = (ctx as Partial<ShellViewContext>).shell?.labels;
      const labels = { ...own, ...options.labels };
      const words = {
        couldNotLoad: labels.loadFailed ?? DefaultContentWords.couldNotLoad,
        pageUpdated: labels.pageUpdated ?? DefaultContentWords.pageUpdated,
        reload: labels.reload ?? DefaultContentWords.reload,
      };
      const again = labels.retry ?? DefaultContentWords.retry;
      // said until the renderer has the host, and again where it could not take it
      const trying = new State(true);
      const retry = { label: again, busy: trying, run: () => attempt() };
      const said = new State<ContentState<never>>({ state: 'loading' });
      let saying: (() => void) | undefined;
      const say = () => {
        saying ??= render(() => ViewContent({ state: said, children: () => null }), host, scope);
      };
      const quiet = () => {
        saying?.();
        saying = undefined;
      };
      const attempt = () => {
        trying.set(true);
        code
          .load()
          .then((renderer) => {
            if (stopped) return;
            quiet();
            leave = renderer.mount(host, ctx, scope);
          })
          .catch(() => {
            // a load that failed, or a renderer that threw as it mounted (asked for again at Retry)
            const isGone = code.isGone || (code.isPerhapsGone && 'perhaps');
            code.reset();
            trying.set(false);
            if (stopped) return;
            if (!saying) host.replaceChildren();
            said.set(codeFailed(options.what, isGone, retry, words));
            say();
          });
      };
      if (!code.value) say();
      attempt();
      return () => {
        stopped = true;
        quiet();
        leave?.();
      };
    },
  };
}
