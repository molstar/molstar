/** @jsxImportSource @molstar/ui/dom */
// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import { afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { codedError, type StructPlugin } from '@molstar/struct-plugin';
import { domView, flush } from '@molstar/ui/dom';
import {
  type ActionContext,
  DefaultParts,
  type StructPartId,
  type StructPieceId,
  type StructViewer,
  type StructViewerSpec,
} from '../index.js';
import { PiecePlaces, Pieces } from '../pieces.js';
import { SceneRowActions } from '../views/scene/row-action-parts.js';
import { SceneTreeModel } from '../views/scene/scene-tree.js';
import { SelectionBarModel } from '../views/selection/selection-bar.js';
import { defaultPlugin, holdStyles, load1cbs, microtasks, mountViewer } from './fixture.js';

// The pieces (viewer › Composition, Pieces; Places, Dead controls): each left out in turn, one override in every place
// that offers it, a host's view in a piece's spot.

holdStyles();
let plugin: StructPlugin;
let m: Awaited<ReturnType<typeof mountViewer>> | undefined;
beforeAll(async () => {
  plugin = await defaultPlugin();
  await load1cbs(plugin);
  await plugin.commands.run('selection.set', { target: 'resi 10' } as never);
  return () => plugin.dispose();
});
afterEach(async () => {
  vi.restoreAllMocks();
  await m?.close();
  m = undefined;
});
const open = async (overrides: StructViewerSpec['overrides']) => {
  m = await mountViewer(plugin, { overrides });
  await microtasks();
  return m.viewer;
};
const words = (v: StructViewer) => v.root.textContent ?? '';

/** The models of a viewer's menus: its canvas's, its bar's, its tree's. */
function menus(v: StructViewer) {
  const { pieces } = v.places;
  const bar = new SelectionBarModel({ plugin, run: v.run, pieces });
  const tree = new SceneTreeModel({ plugin, run: v.run, pieces });
  return { bar, tree, dispose: () => (bar.dispose(), tree.dispose()) };
}

/**
 * Presses everything the viewer offers with the commands answered and not run, and returns those that lead to a view
 * that is not there.
 */
async function deadControls(
  v: StructViewer,
  tabs: readonly string[] = v.places.tabs.map((t) => t.id),
): Promise<string[]> {
  const asked: [id: string, args: Record<string, unknown>][] = [];
  const note = (id: string, args: object = {}) => void asked.push([id, args as Record<string, unknown>]);
  vi.spyOn(plugin.commands, 'run').mockImplementation(((id: string, args: object) => {
    note(id, args);
    return Promise.resolve({ ok: false, error: codedError('test.not-run', 'Not run.') });
  }) as never);
  vi.spyOn(plugin.commands as unknown as { press(id: string, args?: object): void }, 'press').mockImplementation(note);
  const { bar, tree, dispose } = menus(v);
  const press = (rows: readonly { command?: string; run?(): void }[]) => {
    // as the menu draws it: a row whose command leads nowhere is none
    for (const r of rows) plugin.commands.resolve(r as { command: string })?.run?.() ?? r.run?.();
  };
  press([...bar.menu(), ...bar.buttons(), ...bar.menus.canvas(), ...bar.menus.selection()].map(rowOf));
  for (const row of tree.rows.value) press(tree.menu(row).map(rowOf));
  for (const id of tabs) {
    v.shell.show(id);
    flush();
    await microtasks();
    for (const b of v.root.querySelectorAll<HTMLButtonElement>('[role="tabpanel"] button, [data-msui-stage] button'))
      if (b.isConnected) b.click();
    flush();
    await microtasks();
  }
  dispose();
  return asked
    .filter(([id]) => ['view.open', 'view.show-section', 'view.export', 'help.show', 'view.legends'].includes(id))
    .filter(([id, args]) => !plugin.commands.offers(id as never, args))
    .map(([id, args]) => `${id} ${JSON.stringify(args)}`);
}
const rowOf = (r: object) => {
  const x = r as { command?: string; values?: object; run?(): void };
  return x.command === undefined ? { command: '', run: () => x.run?.() } : { command: x.command, values: x.values };
};

describe('every id', () => {
  it('the actions’ table and the pieces’ list name the same rows', () => {
    const ids = SceneRowActions.map((p) => p.id);
    const listed = Object.keys(PiecePlaces).filter((id) =>
      /^core\.(node|focus|density|sequence|scene|place)\./.test(id),
    );
    expect(ids.slice().sort()).toEqual(listed.sort());
  });

  it('all as they come: nothing leads nowhere', async () => {
    expect(await deadControls(await open({}))).toEqual([]);
  });

  it('Selection and Scene left out: no control leads to them', async () => {
    expect(await deadControls(await open({ 'core.tab.selection': null, 'core.tab.scene': null }))).toEqual([]);
  });

  it('an action left out is in no menu', () => {
    const actions = Object.keys(PiecePlaces).filter((id) => PiecePlaces[id as StructPieceId] === 'action');
    const seen = new Set<string>();
    const idsWith = (pieces: Pieces) => {
      const bar = new SelectionBarModel({ plugin, run: vi.fn() as never, pieces });
      const tree = new SceneTreeModel({ plugin, run: vi.fn() as never, pieces });
      const ids = [
        ...tree.rows.value.flatMap((r) => tree.menu(r).map((x) => x.id)),
        ...bar.menu().map((r) => `core.selection.${r.id}`),
        ...bar.menus.atom({ kind: 'atom', target: 'resi 10' as never, label: '' }).map((r) => `core.atom.${r.id}`),
        ...bar.menus.canvas().map((r) => `core.canvas.${r.id}`),
      ];
      bar.dispose();
      tree.dispose();
      return ids;
    };
    for (const id of idsWith(new Pieces({}))) seen.add(id);
    for (const id of actions) expect(idsWith(new Pieces({ [id]: null })), id).not.toContain(id);
    // the check is not of empty menus
    expect(actions.filter((id) => seen.has(id)).length).toBeGreaterThan(25);
  });

  const Ids = [...DefaultParts().map((p) => p.id), ...Object.keys(PiecePlaces)] as StructPartId[];
  const Views = Ids.filter((id) => id !== 'core.frame.hosts-prompt' && PiecePlaces[id as StructPieceId] !== 'action');
  it.each(Views)('%s left out: nothing throws, nothing leads nowhere', { tags: ['medium'] }, async (id) => {
    const error = vi.spyOn(console, 'error');
    const v = await open({ [id]: null });
    // what no tab leads to is pressed for on the stage, not in every tab again
    const stageOnly = /^core\.(toolbar|rail|frame|other)\./.test(id);
    expect(await deadControls(v, stageOnly ? ['core.tab.home'] : undefined)).toEqual([]);
    expect(error).not.toHaveBeenCalled();
    expect(plugin.models.log.entries.value.filter((e) => e.code?.startsWith('struct.place.'))).toEqual([]);
  });
});

describe('an action', () => {
  it('changed once is changed in every place that offers it', async () => {
    const ran: ActionContext[] = [];
    const v = await open({ 'core.node.focus': { label: 'Zoom here', run: (on) => void ran.push(on) } });
    const { tree, dispose } = menus(v);
    const row = tree.rows.value.find((r) => r.kind === 'component')!;
    expect(tree.menu(row).filter((r) => r.label === 'Zoom here')).toHaveLength(1);
    expect(tree.bar(row).value.some((r) => r.label === 'Zoom here')).toBe(true);
    tree.action(row, 'core.node.focus')!.run!();
    // by field: a matcher walks the whole plugin
    const { target, row: of, node } = ran[0];
    expect([target, of?.kind, node?.id]).toEqual([`@${row.id}`, 'component', row.id]);
    dispose();
  });

  it('left out of the bar only, or shown only where the host says', () => {
    const pieces = new Pieces({
      'core.node.focus': { common: false },
      'core.node.select': { when: (on: ActionContext) => on.node?.kind === 'component' },
    });
    const tree = new SceneTreeModel({ plugin, run: vi.fn() as never, pieces });
    const at = (kind: string) => tree.rows.value.find((r) => r.kind === kind)!;
    const ids = (kind: string) => tree.menu(at(kind)).map((r) => r.id);
    expect(ids('component')).toEqual(expect.arrayContaining(['core.node.focus', 'core.node.select']));
    expect(ids('structure')).not.toContain('core.node.select');
    expect(tree.bar(at('component')).value.map((r) => r.id)).not.toContain('core.node.focus');
    tree.dispose();
  });

  it('a host’s own row of the canvas’s menu, no command of its own', async () => {
    const ran = vi.fn();
    m = await mountViewer(plugin, { add: [{ place: 'canvas-menu', id: 'my.row', label: 'Mine', run: ran }] });
    const { menuRows } = await import('../menu-rows.js');
    menuRows(m.viewer, 'canvas-menu', {})[0].run!();
    expect(ran.mock.calls[0][0].plugin === plugin).toBe(true);
  });
});

describe('a piece of the frame', () => {
  it('a host’s view in its spot, given what it shows', async () => {
    const v = await open({
      'core.frame.status': { view: domView(({ ctx }) => <b>{ctx.model.current.value?.text ?? 'My status'}</b>) },
      'core.frame.hover-label': {
        view: domView(({ ctx }) => <i data-mine="">{derive(ctx.model.lines, (l) => String(l[0]))}</i>),
      },
      'core.frame.selection-bar': {
        view: domView(({ ctx }) => <u onClick={() => void ctx.model.clear()}>{ctx.model.summary.value.label}</u>),
      },
    });
    expect(v.root.querySelector('[data-struct-frame="core.frame.status"]')?.textContent).toBe('My status');
    expect(v.root.querySelector('[data-struct-frame="core.frame.selection-bar"] u')?.textContent).toContain('ILE 10');
    expect(v.root.querySelector('[data-selection-bar]')).toBeNull();
    v.stage.setHover(['LEU 10']);
    await new Promise((r) => setTimeout(r, 0));
    flush();
    expect(v.root.querySelector('[data-mine]')?.textContent).toBe('LEU 10');
  });

  it('one whose view throws draws nothing and is said', async () => {
    const v = await open({
      'core.frame.status': {
        view: {
          mount() {
            throw codedError('x', 'no');
          },
        },
      },
    });
    expect(v.root.querySelector('[data-struct-frame="core.frame.status"]')?.childNodes).toHaveLength(0);
    const said = plugin.models.log.latest('The place entry "core.frame.status" draws nothing: its view failed: no');
    expect(said?.code).toBe('struct.place.view-threw');
    plugin.models.log.clear();
  });

  it('the hosts’ question is the host’s to ask, never left out', async () => {
    const v = await open({
      'core.frame.hosts-prompt': {
        view: domView(({ ctx }) => (
          <button type="button" data-yes="" onClick={() => ctx.model.answer(ctx.model.pending.value!.id, 'allow')} />
        )),
      },
    });
    const answer = plugin.models.hostsPrompt.ask([{ host: 'example.org', reads: [{ what: 'structure', count: 1 }] }]);
    flush();
    v.root.querySelector<HTMLElement>('[data-yes]')!.click();
    expect(await answer).toBeTruthy();
    await expect(mountViewer(plugin, { overrides: { 'core.frame.hosts-prompt': null } as never })).rejects.toThrow(
      'can be replaced, not left out',
    );
  });
});

describe('sections and the inspector’s form', () => {
  it('Selection’s in a host’s order, less one', async () => {
    const v = await open({ 'core.selection-section.move': { order: 5 }, 'core.selection-section.superpose': null });
    v.shell.show('core.tab.selection');
    flush();
    await microtasks();
    const ids = [...v.root.querySelectorAll('[data-section]')].map((e) => e.getAttribute('data-section'));
    expect(ids).toEqual(['move', 'color', 'show-as', 'measure', 'clipping']);
  });

  it('the form of one kind of node is the host’s, the others the viewer’s', async () => {
    const v = await open({
      'core.inspector.form': {
        kinds: ['component'],
        view: domView(({ ctx }) => <b data-form="">My form of {ctx.model.node.value.label}</b>),
      },
    });
    v.shell.show('core.tab.scene');
    flush();
    await microtasks();
    const pick = async (label: string) => {
      const row = [...v.root.querySelectorAll<HTMLElement>('[role="treeitem"]')].find((e) =>
        e.textContent?.includes(label),
      )!;
      row.click();
      flush();
      await plugin.settle();
      await microtasks();
      flush();
    };
    await pick('Polymer');
    expect(v.root.querySelector('[data-form]')?.textContent).toContain('My form of Polymer');
    expect(words(v)).not.toContain('Ignore Hydrogens');
  });
});
