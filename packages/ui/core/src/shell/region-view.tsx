/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import { on, setAttr, watch } from '../dom/index.js';
import { classes } from './_generated/shell.module.css.js';
import { findGroup, layoutIndex, mainNode } from './layout.js';
import { type ShellModel } from './shell-model.js';
import { DockTree } from './dock-tree.js';
import { holds, activeOf } from './view-helpers.js';
import { ViewBodies } from './view-bodies.js';

/**
 * The main area's region (shell §2.1): the app's content and the views docked beside it, one tree of the same groups,
 * splits and splitters as the shell's. Its panes: the pane a person works in is the shell's active pane (a press, the
 * focus), marked while there are several; a maximized pane shows alone, the rest away and paused, Escape back.
 */
export function Region(props: {
  shell: ShellModel;
  bodies: ViewBodies;
  content: HTMLElement;
  /** Which panes are peers for the active pane's mark; none: no mark. */
  mark: ((pane: string) => boolean) | undefined;
}) {
  const { shell, bodies } = props;
  // The region's node shown alone: the maximized pane's, when it is the region's (a window's comes out over it
  // instead).
  const alone = (): string | undefined => {
    const m = shell.maximized.value;
    return m && shell.paneNode(m);
  };
  // Several panes shown (the model's: of the panes that show; a maximized one shows alone, no mark of being active).
  const several = derive(shell.paneStatus('content'), (s) => s.several);
  const marked = derive([shell.activePane, shell.layout], (p) => shell.paneNode(p));
  // The shell's own mark of the active pane (several panes); what a pane shows on its status is the pane's (`ctx.pane`).
  // Written as either changes and after each rebuild (the panes' wrappers are new then).
  const peer = props.mark;
  const paneIdOf = (el: Element): string | undefined => {
    const id = el.getAttribute('data-pane')!;
    return id === 'content' ? id : activeOf(shell, findGroup(shell.layout.value, id)?.group);
  };
  const mark = (host: HTMLElement) => {
    const els = [...host.querySelectorAll<HTMLElement>('[data-pane]')];
    // The peers on screen (a node away while one is maximized, or hidden, is not); the mark while two or more show.
    const peers = peer && several.value ? els.filter((el) => !el.closest('[hidden]') && peer(paneIdOf(el) ?? '')) : [];
    const on = peers.length >= 2;
    for (const el of els)
      setAttr(el, 'data-active', on && peers.includes(el) && el.getAttribute('data-pane') === marked.value);
  };
  // Docking `over` (shell §2.1): the content on a ground filling the main area, never resized; the region's tree in the
  // free rectangle over it, the content's leaf an empty slot (its share, `contentRect`), so a pane beside the content
  // never lies under a column or the rail. `beside`: the content is the tree's leaf, the tree the whole main area.
  const over = shell.docking === 'over';
  const slot = over ? ((<div class={classes.regionSlot} data-msui-content-slot="" />) as HTMLElement) : undefined;
  const tree = DockTree({
    shell,
    bodies,
    leaf: 'content',
    leafEl: slot ?? props.content,
    rootOf: (l) => mainNode(l).root ?? { kind: 'content', id: 'content' },
    // Maximized (shell §2.1): only that pane and what holds it.
    away: (l, n) => {
      const m = alone();
      return !!m && !!mainNode(l).root && !holds(layoutIndex(l), n, m);
    },
    sources: [shell.maximized],
    motion: false,
    onBuild: mark,
  });
  const ground = over ? ((<div class={classes.regionGround} data-msui-content-ground="" />) as HTMLElement) : undefined;
  if (ground) ground.append(props.content);
  const host = ground ? ((<div class={classes.region} />) as HTMLElement) : tree;
  if (ground) {
    tree.classList.add(classes.regionTree);
    host.append(ground, tree);
    // Another pane maximized: the content away under it, as its node is in `beside`.
    watch([shell.maximized, shell.layout], () => setAttr(ground, 'hidden', (alone() ?? 'content') !== 'content'));
  } else tree.classList.add(classes.region);
  watch([several], () => setAttr(host, 'data-panes', several.value));
  // The pane under a press or the focus is the active one.
  const paneOf = (target: EventTarget | null): string | undefined => {
    // A splitter is the layout's, not the pane's it sits in: pressing, focusing or hovering it changes no pane.
    if ((target as Element | null)?.closest?.('[role="separator"]')) return undefined;
    // The content on its ground (`over`): its pane, as its slot in the tree would be.
    if (ground?.contains(target as Node | null)) return 'content';
    const node = (target as Element | null)?.closest?.('[data-pane]');
    if (!node || !tree.contains(node)) return undefined;
    const id = node.getAttribute('data-pane')!;
    if (id === 'content') return id;
    return activeOf(shell, findGroup(shell.layout.value, id)?.group);
  };
  const activate = (e: Event) => {
    const pane = paneOf(e.target);
    if (pane) shell.setActivePane(pane);
  };
  on(host, 'pointerdown', activate, { capture: true });
  // The pane's status (shell §2.1): the view feeds the model where the pointer and the focus are.
  on(host, 'focusin', (e: Event) => {
    activate(e);
    shell.setPaneFocused(paneOf(e.target));
  });
  on(host, 'focusout', (e: FocusEvent) => {
    if (!paneOf(e.relatedTarget)) shell.setPaneFocused(undefined);
  });
  on(host, 'pointerover', (e: Event) => shell.setPaneHovered(paneOf(e.target)));
  on(host, 'pointerleave', () => shell.setPaneHovered(undefined));
  watch([marked, several], () => mark(tree));
  return host;
}
