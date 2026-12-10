/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `groups` behavior (_spec/README.md "Behaviors", Groups): a section's track groups folded as session state, the
// clade folds' model. This is its door: the commands listed, their bodies (`groups-body.ts`) loaded the first time a
// spec holds a section with a group, as render's groups chunk (core's `withViewKind`: the model waits for both). Why
// lazy: groups are rare; a viewer that never shows one pays for little of them. `layer.lanes` acts on any ranges
// layer, grouped or not: its `when` here, its patch in the body (loaded at its first run).

import type { Node } from '@molstar/core/repr/tree';
import type { CommandDefinition } from '@molstar/ui/commands/types';
import type { SpecModel, ViewModel } from '@molstar/seq-viewer/models';
import type { EditOrigin } from '@molstar/seq-viewer/ports';
import type { BehaviorProvider } from '@molstar/seq-viewer/viewer-spec';
import type { SeqViewer } from '@molstar/seq-viewer/viewer';
import { loadGroups } from '@molstar/seq-core/render';
import { withViewKind } from '@molstar/seq-core/resolve';
import { holdsGroup } from '@molstar/seq-core/view';

/** What a groups command is given: a group's address (`toggle`), a section's (`collapseAll`, `expandAll`, `keep`). */
export interface GroupsContext {
  readonly address?: string;
  readonly section?: string;
  readonly origin?: EditOrigin;
  /** `layer.lanes`: a ranges layer's lanes, `packed` or `one` (its `address` the layer's). */
  readonly lanes?: 'packed' | 'one';
  /** `section.fold`: folded to one line (true) or opened (false); absent, the other of what it is. */
  readonly folded?: boolean;
}

export const GroupsCommandIds = {
  toggle: 'groups.toggle',
  collapseAll: 'groups.collapseAll',
  expandAll: 'groups.expandAll',
  keep: 'groups.keep',
  lanes: 'layer.lanes',
  fold: 'section.fold',
} as const;

export interface GroupsBehavior {
  readonly commands: readonly CommandDefinition<GroupsContext>[];
  /** The viewer composed: the announcer's notice for a fold. */
  composed?(viewer: SeqViewer): void;
  /** Opens the folded groups holding these tracks (a reveal landing on an item only they draw): no step of its own. */
  open(tracks: readonly string[]): boolean;
  dispose(): void;
}

let Body: typeof import('./groups-body.js') | undefined;
let loading: Promise<unknown> | undefined;
/** Loads the commands' bodies. */
const loadBody = () =>
  (loading ??= import('./groups-body.js').then(
    (m) => {
      Body = m;
    },
    () => {
      loading = undefined;
    },
  ));

withViewKind('section', loadBody, holdsGroup);

const Commands: readonly (readonly [string, string, string])[] = [
  [GroupsCommandIds.toggle, 'Fold or open a group of tracks', 'No group there'],
  [GroupsCommandIds.collapseAll, 'Collapse all groups', 'No groups there'],
  [GroupsCommandIds.expandAll, 'Expand all groups', 'No groups there'],
  [GroupsCommandIds.keep, 'Keep these folds as the opening state', 'No groups there'],
];

export function groupsBehavior(spec: SpecModel, view: ViewModel): GroupsBehavior {
  let disposed = false;
  let body: GroupsBehavior | undefined;
  let viewer: SeqViewer | undefined;
  const say = (text: string) => viewer?.notify(text);
  // the body made once its chunk landed (the model that needed it is the next one): it reads the folds from then on
  const live = () => (body ??= !disposed && Body ? Body.groupsBody(spec, view, say) : undefined);
  live();
  const stop = spec.model.listen(() => void live());
  const of = (id: string) => live()?.commands.find((c) => c.id === id);

  const commands: CommandDefinition<GroupsContext>[] = Commands.map(
    ([id, title, none]): CommandDefinition<GroupsContext> => ({
      id,
      title,
      category: 'Groups',
      when: (ctx: GroupsContext) => (disposed ? 'The viewer is retired' : (of(id)?.when?.(ctx) ?? none)),
      run: (args, ctx, signal) => of(id)!.run(args, ctx, signal),
    }),
  );
  commands.push({
    // a ranges layer in one lane (labels off) or packed: the figure's look, one patch (the layer's `lanes`)
    id: GroupsCommandIds.lanes,
    title: 'Lay a ranges layer in one lane or packed',
    category: 'Groups',
    when: (ctx) => {
      if (disposed) return 'The viewer is retired';
      if (ctx.address === undefined || (ctx.lanes !== 'one' && ctx.lanes !== 'packed')) return 'No ranges layer there';
      let n: Node | undefined = spec.root.value;
      for (const id of ctx.address.split('/').filter(Boolean)) n = n?.children?.find((c) => c.id === id);
      return n?.kind === 'layer' && n.params?.type === 'ranges' ? true : 'No ranges layer there';
    },
    // its patch in the body (loaded at its first run when no group loaded it before)
    run: (args, ctx, signal) =>
      loadBody().then(() => {
        const c = of(GroupsCommandIds.lanes);
        return c ? c.run(args, ctx, signal) : { message: 'The viewer is retired' };
      }),
  });

  // a section folded to one line or opened (session state, a hand's move): its line drawn by render's groups chunk,
  // loaded first (a spec with no group and no `folded` has not loaded it)
  const foldable = (address: string | undefined) =>
    view.resolved.value?.sections.find(
      (s) => s.address === address && !s.blocks && (s.layout === 'tracks' || s.layout === 'text'),
    );
  commands.push({
    id: GroupsCommandIds.fold,
    title: 'Fold a section to one line or open it',
    category: 'Groups',
    when: (ctx) => (disposed ? 'The viewer is retired' : foldable(ctx.section) ? true : 'No section to fold there'),
    run: (_, ctx) =>
      loadGroups().then(() => {
        const s = foldable(ctx.section);
        if (disposed || !s) return { message: 'No section to fold there' };
        const now = view.isSectionFolded(s.address);
        const want = ctx.folded ?? !now;
        if (want === now) return { message: 'Already so' };
        view.setSectionFolded(s.address, want);
        const name = s.address.slice(s.address.lastIndexOf('/') + 1);
        say(`section ${name}, ${want ? 'folded' : 'opened'}`);
        return { message: want ? `${name} folded` : `${name} opened` };
      }),
  });

  return {
    commands,
    composed(v) {
      viewer = v;
    },
    open: (tracks) => live()?.open(tracks) ?? false,
    dispose() {
      disposed = true;
      stop();
      body?.dispose();
    },
  };
}

/** A section's track groups folded and opened (_spec/README.md "Behaviors", Groups). */
export const GroupsProvider: BehaviorProvider<undefined, GroupsBehavior> = {
  name: 'groups',
  create: ({ spec, view }) => groupsBehavior(spec, view),
};
