/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Scene tree (views.md, Scene): rows with an icon, a label, facts, the eye and "…"; lazy groups with a Loading row;
// "Show all (N)" past `viewerSpec.scene.showAllAfter`; same names told apart; long names cut with the full name in the
// tooltip (the row primitive's). The tree is @molstar/ui's `Tree` (tree §1): a node opened or closed by hand folds.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { type ContextMenuItem, openContextMenu } from '@molstar/ui/components/context-menu/context-menu';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { Tree, type TreeRowView } from '@molstar/ui/components/tree/tree';
import { keepRows } from '@molstar/ui/components/virtual-list/virtual-list';
import { Show } from '@molstar/ui/dom';
import { ViewEmpty } from '@molstar/ui/shell/view-frame';
import { type SceneNode, themeLabel } from '../../support/fake-plugin.js';
import { type SceneCtx, presets } from './context.js';

/** One row of the flat list the tree draws (a node's open state is `ctx.expanded`'s, not the row's: the row is kept). */
export interface RowDesc {
  key: string;
  type: 'node' | 'show-all' | 'loading';
  id?: string;
  level: number;
  hasKids?: boolean;
  count?: number;
}

const sameRow = (a: RowDesc, b: RowDesc) =>
  a.type === b.type && a.level === b.level && a.hasKids === b.hasKids && a.count === b.count;

/** The visible rows: the tree flattened by what is open, lazy and shown in full; or the matches of a search. */
export function rowsOf(ctx: SceneCtx): ReadonlyState<readonly RowDesc[]> {
  const keep = keepRows<RowDesc>((r) => r.key, sameRow);
  return derive(
    [ctx.nodes, ctx.expanded, ctx.loaded, ctx.loading, ctx.showAll, ctx.query],
    (nodes, expanded, loaded, loading, showAll, query): readonly RowDesc[] => {
      const q = query.trim().toLowerCase();
      if (q) {
        // A search reaches into lazy contents (EC-36).
        const hits = nodes.filter(
          (n) => n.label.toLowerCase().includes(q) || (n.facts ?? '').toLowerCase().includes(q),
        );
        return keep(hits.map((n) => ({ key: `q:${n.id}`, type: 'node', id: n.id, level: 0 })));
      }
      const kids = new Map<string | undefined, SceneNode[]>();
      for (const n of nodes) {
        const list = kids.get(n.parent) ?? [];
        list.push(n);
        kids.set(n.parent, list);
      }
      const out: RowDesc[] = [];
      const visit = (parent: string | undefined, level: number) => {
        const list = kids.get(parent) ?? [];
        // Roots are never cut; a long list shows its first few (EC-35).
        const limit = parent && !showAll.has(parent) ? ctx.showAllAfter : list.length;
        for (const n of list.slice(0, limit)) {
          const open = expanded.has(n.id);
          const hasKids = !!n.lazy || (kids.get(n.id)?.length ?? 0) > 0;
          out.push({ key: n.id, type: 'node', id: n.id, level, hasKids });
          if (!open) continue;
          if (n.lazy && !loaded.has(n.id)) {
            out.push({ key: `${n.id}:loading`, type: 'loading', level: level + 1 });
            if (loading.has(n.id)) continue;
          } else visit(n.id, level + 1);
        }
        if (parent && list.length > limit) {
          out.push({ key: `${parent}:all`, type: 'show-all', id: parent, level, count: list.length });
        }
      };
      visit(undefined, 0);
      return keep(out);
    },
  );
}

const kindIcon = (n: SceneNode): IconName => {
  if (n.repr) {
    return (
      (
        {
          cartoon: 'cartoon',
          'ball-and-stick': 'ball-and-stick',
          spacefill: 'spacefill',
          'molecular-surface': 'surface',
        } as Record<string, IconName>
      )[n.repr.type] ?? 'box'
    );
  }
  switch (n.kind) {
    case 'structure':
      return 'structure';
    case 'group':
      return 'folder-open';
    case 'measurement':
      return 'measure-distance';
    case 'volume':
      return 'volume';
    case 'component':
      return 'box';
    default:
      return 'box';
  }
};

/** A person's own look: a representation with params beyond opacity (the dot of the row). */
const ownLook = (n: SceneNode) => !!n.repr && Object.keys(n.repr.params).some((k) => k !== 'opacity');

/** A mark that is not a button (a state: its own look), always shown, its meaning in its tooltip (the Panel pattern's). */
function Mark(props: { icon: 'palette' | 'loader-circle'; tip: string }) {
  return (
    <span data-tip={props.tip}>
      <Icon name={props.icon} size={12} label={props.tip} />
    </span>
  );
}

function EyeButton(props: { visible: ReadonlyState<boolean>; label: string; onClick(): void }) {
  return (
    <Button
      variant="ghost"
      size="xs"
      title={props.label}
      rowState={derive(props.visible, (v) => !v)}
      onClick={(e) => (e.stopPropagation(), props.onClick())}
      icon={
        <Show when={props.visible} fallback={() => <Icon name="eye-off" />}>
          {() => <Icon name="eye" />}
        </Show>
      }
    />
  );
}

/** The structure menu (views.md): Preset (the registry by group), Assembly, Save look as preset, Remove. */
function structureMenu(ctx: SceneCtx, n: SceneNode): ContextMenuItem[] {
  const hasOwn = ctx.nodes.value.some(
    (c) => c.kind === 'component' && c.tags.length === 0 && ctx.node(c.parent ?? '').value?.parent === n.id,
  );
  let mode: 'replace' | 'keep-mine' = 'replace';
  let timer: ReturnType<typeof setTimeout> | undefined;
  const groups = [...new Set(presets.map((p) => p.group))];
  const presetItems: ContextMenuItem[] = groups.flatMap((g) =>
    presets
      .filter((p) => p.group === g)
      .map(
        (p, i): ContextMenuItem => ({
          id: `preset-${p.id}`,
          label: p.title,
          separated: i === 0 && g !== groups[0],
          disabled: p.unavailable,
          // The description is the tooltip here; the menu has no painted thumbnail (a gap, in the notes).
          shortcut: p.wrapped ? 'engine' : undefined,
          run: () => ctx.run('structure.apply-preset', { node: n.id, preset: p.id, mode }),
          // A pure preset previews after the browse delay; a wrapped one has no preview (EC-343).
          onActive: () => {
            clearTimeout(timer);
            if (p.wrapped || p.unavailable) return;
            timer = setTimeout(() => ctx.run('structure.preview-preset', { node: n.id, preset: p.id }), 250);
          },
        }),
      ),
  );
  if (hasOwn) {
    presetItems.push(
      {
        id: 'mode-replace',
        label: 'Replace everything',
        checked: true,
        separated: true,
        run: () => (mode = 'replace'),
      },
      { id: 'mode-keep', label: 'Keep my components', checked: false, run: () => (mode = 'keep-mine') },
    );
  }
  return [
    { id: 'preset', label: 'Preset', icon: 'sparkles', run: () => {}, items: presetItems },
    {
      id: 'assembly',
      label: 'Assembly',
      icon: 'layers',
      run: () => {},
      items: ['1', '2'].map((a) => ({
        id: `asm-${a}`,
        label: `Assembly ${a}`,
        run: () => ctx.run('structure.set-assembly', { node: n.id, assembly: a }),
      })),
    },
    { id: 'symmetry', label: 'Crystal symmetry', disabled: 'Not a crystal structure.', run: () => {} },
    {
      id: 'save-look',
      label: 'Save look as preset',
      separated: true,
      run: () => ctx.run('look.save-as-preset', { node: n.id }),
    },
    {
      id: 'remove',
      label: 'Remove',
      icon: 'trash-2',
      separated: true,
      run: () => ctx.run('scene.remove', { node: n.id }),
    },
  ];
}

function rowMenu(ctx: SceneCtx, n: SceneNode): ContextMenuItem[] {
  if (n.kind === 'structure') return structureMenu(ctx, n);
  return [
    {
      id: 'focus',
      label: 'Focus',
      icon: 'focus',
      run: () => ctx.run('focus.set', { target: n.target }),
      disabled: n.target ? undefined : 'Nothing to focus.',
    },
    {
      id: 'rename',
      label: 'Rename',
      run: () => ctx.run('component.rename', { node: n.id }),
      disabled: n.kind === 'component' ? undefined : 'Only components are renamed.',
    },
    {
      id: 'remove',
      label: 'Remove',
      icon: 'trash-2',
      separated: true,
      run: () => ctx.run('scene.remove', { node: n.id }),
    },
  ];
}

/** A node's row: its kind icon (a leaf's: a node that opens shows its chevron), label, facts, the eye and "…". */
function nodeView(ctx: SceneCtx, desc: RowDesc): TreeRowView {
  const id = desc.id!;
  const node = ctx.node(id);
  const n0 = node.value!;
  const label = derive(ctx.labels, (m) => m.get(id) ?? '');
  // A representation's row says its theme (its type is the label); the inspector says both.
  const facts = derive(node, (n) => (n?.repr ? themeLabel(n.repr.theme) : (n?.facts ?? '')));
  const visible = derive(node, (n) => !!n?.visible);
  const isGroupEye = n0.kind === 'group' && n0.label === 'Components';
  // A group's eye hides the shown ones and restores exactly those (F-SCENE-2).
  const hiddenByGroup: string[] = [];
  const groupVisible = derive(ctx.nodes, (nodes) => nodes.some((x) => x.parent === id && x.visible));
  const eye = () => {
    if (!isGroupEye) return ctx.run('scene.set-visibility', { node: id, visible: !visible.value });
    if (groupVisible.value) {
      hiddenByGroup.length = 0;
      for (const c of ctx.nodes.value.filter((x) => x.parent === id && x.visible)) {
        hiddenByGroup.push(c.id);
        ctx.run('scene.set-visibility', { node: c.id, visible: false });
      }
    } else for (const c of hiddenByGroup) ctx.run('scene.set-visibility', { node: c, visible: true });
  };
  const opensPae = n0.id === 'x-pae';
  return {
    icon: kindIcon(n0),
    label,
    description: facts,
    muted: derive(visible, (v) => !v),
    trailing: (
      <>
        {n0.state === 'pending' ? <Mark icon="loader-circle" tip="Loading" /> : null}
        {ownLook(n0) ? <Mark icon="palette" tip="Has its own look" /> : null}
        {opensPae && n0.state !== 'pending' ? (
          <Button
            variant="ghost"
            size="xs"
            title="Open the PAE plot"
            icon={<Icon name="chart-gantt" />}
            onClick={(e) => (e.stopPropagation(), ctx.run('stage-pane.open', { id: 'pae' }))}
          />
        ) : null}
        {n0.kind !== 'group' || isGroupEye ? (
          <EyeButton visible={isGroupEye ? groupVisible : visible} label={`Show or hide ${n0.label}`} onClick={eye} />
        ) : null}
        <Button
          variant="ghost"
          size="xs"
          title={`More for ${n0.label}`}
          icon={<Icon name="ellipsis" />}
          onClick={(e) => {
            e.stopPropagation();
            const r = (e.currentTarget as HTMLElement).getBoundingClientRect();
            openMenu(ctx, id, e.currentTarget as HTMLElement, { x: r.left, y: r.bottom });
          }}
        />
      </>
    ),
  };
}

function openMenu(ctx: SceneCtx, id: string, anchor: HTMLElement, at: { x: number; y: number }) {
  const n = ctx.node(id).value;
  if (n) openContextMenu(anchor.closest<HTMLElement>('.msui-root') ?? document.body, at, rowMenu(ctx, n));
}

export function SceneTree(props: { ctx: SceneCtx }) {
  const { ctx } = props;
  const rows = rowsOf(ctx);
  // A row with a view of its own (the PAE plot, once loaded) opens it: Enter, a double-click.
  const activate = (r: RowDesc) => {
    if (r.id === 'x-pae' && ctx.node(r.id).value?.state === 'ok') ctx.run('stage-pane.open', { id: 'pae' });
    else if (r.type === 'node') ctx.run('scene.inspect', { node: r.id });
    else if (r.type === 'show-all') ctx.toggle(ctx.showAll, r.id!, true);
  };
  const tree = () => (
    <Tree
      rows={rows}
      rowKey={(r) => r.key}
      level={(r) => r.level}
      expandable={(r) => !!r.hasKids}
      expanded={ctx.expanded}
      onToggle={(r, open) => ctx.setOpen(ctx.node(r.id!).value!, open)}
      selected={derive([ctx.picked, ctx.query], (p, q) => (q.trim() && p ? `q:${p}` : p))}
      onPick={(r) => {
        if (r.type === 'node') ctx.run('scene.inspect', { node: r.id });
        else if (r.type === 'show-all') ctx.toggle(ctx.showAll, r.id!, true);
      }}
      onActivate={activate}
      onMenu={(r, at, anchor) => r.type === 'node' && openMenu(ctx, r.id!, anchor, at)}
      aria-label="Scene"
      edge
      render={(r) => {
        if (r.type === 'node') return nodeView(ctx, r);
        // The Loading row: a quiet line in place (EC-36, EC-223).
        if (r.type === 'loading') return { icon: 'loader-circle', label: 'Loading…', busy: true };
        return { label: `Show all (${r.count})` };
      }}
    />
  );
  return (
    <Show when={derive([rows, ctx.nodes], (r, n) => (n.length === 0 ? 'empty' : r.length === 0 ? 'no-match' : 'tree'))}>
      {(what) =>
        what === 'tree' ? (
          tree()
        ) : what === 'no-match' ? (
          <ViewEmpty action={<Button onClick={() => ctx.query.set('')}>Clear</Button>}>
            Nothing matches '{ctx.query.value}'.
          </ViewEmpty>
        ) : (
          <ViewEmpty
            action={
              <Button variant="primary" onClick={() => ctx.run('view.open', { view: 'home' })}>
                Open Home
              </Button>
            }
          >
            Nothing loaded. Open Home or drop a file here.
          </ViewEmpty>
        )
      }
    </Show>
  );
}
