/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Icon } from '../components/icon/icon.js';
import { rovingFocus, Show } from '../dom/index.js';
import { classes } from './_generated/shell.module.css.js';
import { edgeHead } from './folds.js';
import { dockedGroups, type GroupNode, homeOf, type Home, type ShellLayout, type ViewRef } from './layout.js';
import type { ShellModel } from './shell-model.js';
import { shownViews } from './view-helpers.js';

/** The person's act (docking L1): every press here is theirs. */
const P = { by: 'person' } as const;

/** An edge container's groups that show a view, in order, and their views: what its folded part draws. */
interface FoldedPart {
  readonly head: GroupNode;
  readonly groups: readonly { readonly id: string; readonly views: readonly ViewRef[] }[];
}

/** The edge container at `home` when it is folded whole and has a view to show (shell §3.3), else undefined. */
export function foldedPart(shell: ShellModel, home: Home): ReadonlyState<FoldedPart | undefined> {
  return derive(
    [shell.layout, shell.absent, shell.views, shell.hiddenViews],
    (l: ShellLayout) => {
      const head = edgeHead(l, home);
      if (!head?.fold) return undefined;
      const groups = dockedGroups(l)
        .filter((g) => homeOf(l, g.id) === home)
        .map((g) => ({ id: g.id, views: shownViews(shell, g) }))
        .filter((g) => g.views.length > 0);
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

/** A folded view's icon button (the rail's button at the edge's size), its title the tip. */
function EdgeButton(props: { shell: ShellModel; ref: ViewRef; onPress: () => void }) {
  const def = props.shell.view(props.ref);
  if (!def) return null;
  return (
    <button
      type="button"
      class={`${classes.railButton} ${classes.edgeButton}`}
      data-edge-button=""
      data-tip-side="right"
      aria-label={def.title}
      data-tip={def.title}
      onClick={props.onPress}
    >
      <Icon name={def.icon} />
    </button>
  );
}
