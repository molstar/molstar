/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Icon } from '../components/icon/icon.js';
import { rovingFocus, Show } from '../dom/index.js';
import { classes } from './_generated/shell.module.css.js';
import { Badge, type BadgeValue, badgeCount, badgedLabel, ChangedMark, markedLabel } from './badge.js';
import { containerFolded } from './folds.js';
import { edgeNodes, type GroupNode, type Home, type LayoutNode, railGroup, type ViewRef } from './layout.js';
import type { ShellModel } from './shell-model.js';
import { hasShown, shownViews } from './view-helpers.js';

/** The person's act (docking L1): every press here is theirs. */
const P = { by: 'person' } as const;

/** An edge container's groups that show a view, in order, and their views: what its folded part draws. */
interface FoldedPart {
  readonly head: GroupNode;
  readonly groups: readonly { readonly id: string; readonly views: readonly ViewRef[] }[];
}

/**
 * The edge container at `home`, a new value only when its node does (a window's move or a drag elsewhere keeps it), and
 * its groups in order with their head (the first toward the shell's edge, `containerFolded`'s).
 */
export function edgeContainer(shell: ShellModel, home: Home): ReadonlyState<LayoutNode | undefined> {
  return derive(shell.layout, (l) => edgeNodes(l.root)[home]);
}

/** A container's groups in order. */
export function groupsIn(c: LayoutNode | undefined): GroupNode[] {
  if (!c) return [];
  return c.kind === 'group' ? [c] : c.kind === 'split' ? c.children.flatMap(groupsIn) : [];
}

/** The edge container at `home` when it is folded whole and has a view to show (shell §3.3), else undefined. */
export function foldedPart(shell: ShellModel, home: Home): ReadonlyState<FoldedPart | undefined> {
  return derive(
    [edgeContainer(shell, home), shell.absent, shell.views, shell.hiddenViews],
    (c: LayoutNode | undefined) => {
      const all = groupsIn(c);
      const head = home === 'right' && c?.kind === 'split' && c.dir === 'row' ? all.at(-1) : all[0];
      const open = (g: GroupNode) => !g.fold && hasShown(shell, g);
      if (!head || (home === 'bottom' ? !head.fold : !containerFolded(c, home, open))) return undefined;
      const groups = all.map((g) => ({ id: g.id, views: shownViews(shell, g) })).filter((g) => g.views.length > 0);
      return groups.length ? { head, groups } : undefined;
    },
    (a, b) =>
      a === b ||
      (!!a &&
        !!b &&
        a.head === b.head &&
        a.groups.length === b.groups.length &&
        a.groups.every((g, i) => g.id === b.groups[i].id && g.views.join() === b.groups[i].views.join())),
  );
}

/**
 * The left column folded to its edge (shell §3.3): a strip `--msui-shell-edge` wide at the shell's left, a vertical
 * toolbar of its views' icon buttons (its lower groups' too, a hairline between groups), each titled by its tip. A press
 * on a button unfolds the column on that view, on the strip's own part unfolds it.
 */
export function LeftEdge(props: { shell: ShellModel; expanded: ReadonlyState<boolean> }) {
  const { shell } = props;
  const part = foldedPart(shell, 'left');
  const shown = derive([part, props.expanded], (p, e) => (e ? undefined : p));
  return (
    <Show when={shown}>
      {(p) => {
        const strip = (
          <div
            class={classes.edge}
            role="toolbar"
            aria-orientation="vertical"
            aria-label={shell.labels.foldedViews}
            data-edge="left"
            data-msui-region=""
            onClick={(e: MouseEvent) => {
              if (!(e.target as Element).closest('button')) shell.unfold(p.head.id, undefined, P);
            }}
          >
            {p.groups.map((g) => (
              <div class={classes.edgeGroup} data-edge-group={g.id}>
                {g.views.map((ref) => (
                  <EdgeButton shell={shell} ref={ref} onPress={() => shell.unfold(g.id, ref, P)} />
                ))}
              </div>
            ))}
          </div>
        ) as HTMLElement;
        rovingFocus(strip, { items: '[data-edge-button]', axis: 'vertical' });
        return strip;
      }}
    </Show>
  );
}

/** A folded view's icon button (the rail's button at the edge's size), its title the tip, its badge on it. */
function EdgeButton(props: { shell: ShellModel; ref: ViewRef; onPress: () => void }) {
  const def = props.shell.view(props.ref);
  if (!def) return null;
  const marked = props.shell.changedViews.marked(props.ref);
  return (
    <button
      type="button"
      class={`${classes.railButton} ${classes.edgeButton}`}
      data-edge-button=""
      data-ref={props.ref}
      data-tip-side="right"
      aria-label={markedLabel(props.shell.labels, badgedLabel(props.shell.labels, def.title, def.badge), marked)}
      data-tip={def.title}
      onClick={props.onPress}
    >
      <Icon name={def.icon} />
      <ChangedMark marked={marked} />
      <Badge value={def.badge} />
    </button>
  );
}

/**
 * The folded bottom group's one button (shell §3.3): its icon (`panel-bottom`, or its one view's), the sum of its views'
 * badges (a mark counts 1), their titles in its tip and name ("Notes · Output, 5"); a press unfolds it on the view it
 * showed last.
 */
export function BottomFoldButton(props: { shell: ShellModel; part: FoldedPart; class?: string }) {
  const { shell, part } = props;
  const defs = part.groups.flatMap((g) => g.views.map((r) => shell.view(r)!));
  const titles = defs.map((d) => d.title).join(' · ');
  const badges = defs.flatMap((d) => (d.badge ? [d.badge] : []));
  const sum: ReadonlyState<number> = badges.length
    ? derive(badges, (...values: BadgeValue[]) => values.reduce<number>((n, v) => n + badgeCount(v), 0))
    : new State(0);
  const name = derive(sum, (n) => (n ? shell.labels.badged(titles, n) : titles));
  // one of its views changed out of sight (shell §3.2): the mark on it, read in its name
  const marked = shell.changedViews.anyMarked(part.groups.flatMap((g) => g.views));
  return (
    <button
      type="button"
      class={props.class ? `${classes.railButton} ${props.class}` : classes.railButton}
      data-bottom-fold=""
      data-tip-side="left"
      aria-label={markedLabel(shell.labels, name, marked)}
      data-tip={name}
      onClick={() => shell.unfold(part.head.id, undefined, P)}
    >
      <Icon name={defs.length === 1 ? defs[0].icon : 'panel-bottom'} />
      <ChangedMark marked={marked} />
      <Badge value={sum} />
    </button>
  );
}

/**
 * The folded bottom group's button at the main area's bottom edge (`bottomFold: 'handle'`, or the rail not shown): a
 * small tab 8 px in from the group's start, raised as the stage's pills.
 */
export function BottomHandle(props: { shell: ShellModel }) {
  const { shell } = props;
  const part = foldedPart(shell, 'bottom');
  const rail = derive(shell.layout, (l) => !!railGroup(l) && l.rail);
  const shown = derive([part, rail, shell.expanded], (p, r, e) =>
    p && !e && (shell.folds.bottomFold === 'handle' || !r) ? p : undefined,
  );
  return (
    <Show when={shown}>
      {(p) => (
        <div class={classes.bottomHandle} data-bottom-handle="" data-msui-region="">
          <BottomFoldButton shell={shell} part={p} class={classes.edgeButton} />
        </div>
      )}
    </Show>
  );
}
