/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { describe, expect, it } from 'vitest';
import { CommandManager } from '../manager.js';
import type { CommandDefinition, CommandOutcome } from '../types.js';
import type { KeyChord } from '../../keys/keys.js';

// Key contexts (commands §6.2): a command's key works only while its context is active; among the commands on one key
// element scopes come first, then the contexts (the last entered first), then global; one that cannot run refuses the
// key unless it yields.

type Ctx = { hasTake: boolean; hasItem: boolean };

const Space: KeyChord = { key: ' ' };
const Left: KeyChord = { key: 'ArrowLeft' };
const Right: KeyChord = { key: 'ArrowRight' };

function setup() {
  const context = new State<Ctx>({ hasTake: false, hasItem: false });
  const m = new CommandManager<Ctx>({ context: context.asReadonly, formats: { get: () => undefined } });
  const ran: string[] = [];
  const outcomes: CommandOutcome<Ctx>[] = [];
  m.outcomes.subscribe((o) => outcomes.push(o));
  const cmd = (
    id: string,
    shortcut: KeyChord,
    extra: Partial<CommandDefinition<Ctx>> = {},
  ): CommandDefinition<Ctx> => ({
    id,
    title: id,
    category: 'Test',
    shortcut,
    run: () => {
      ran.push(id);
      return {};
    },
    ...extra,
  });
  const take = (c: Ctx) => c.hasTake || 'Nothing is recorded yet';
  const item = (c: Ctx) => c.hasItem || 'No item is picked';
  m.register([
    cmd('play', Space),
    cmd('previous', Left),
    cmd('next', Right),
    cmd('rec.mark', Space, { context: 'recording' }),
    cmd('rec.back', Left, { context: 'recording', yields: true, when: take }),
    cmd('rec.forward', Right, { context: 'recording', when: take }),
    cmd('rec.save', { key: 's', mod: true }, { context: 'recording', when: take }),
    cmd('save', { key: 's', mod: true }),
    cmd('edit.toggle', Space, { context: 'editing' }),
    cmd('edit.nudge', Right, { context: 'editing', when: item }),
    cmd('log.clear', { key: 'l' }),
  ]);
  /** The command a key ran (its run is queued: the next microtask), or what came of it. */
  const press = async (key: string, init: { metaKey?: boolean; target?: unknown } = {}) => {
    const before = ran.length;
    const took = m.handleKey({ key, ...init }, true);
    await new Promise((r) => setTimeout(r, 0));
    return { took, ran: ran.slice(before) };
  };
  return { m, context, ran, outcomes, press };
}

describe('key contexts', () => {
  it('resolves by the last context entered first, then global', async () => {
    const { m, press } = setup();
    expect((await press(' ')).ran).toEqual(['play']);
    const leaveRec = m.contexts.enter('recording');
    m.contexts.enter('editing');
    expect(m.contexts.active.value).toEqual(['editing', 'recording']);
    expect((await press(' ')).ran).toEqual(['edit.toggle']);
    leaveRec();
    expect((await press(' ')).ran).toEqual(['edit.toggle']);
    expect(m.contexts.active.value).toEqual(['editing']);
  });

  it('a context entered twice is active once, and leaves at its last undo', async () => {
    const { m, press } = setup();
    const a = m.contexts.enter('recording');
    const b = m.contexts.enter('recording');
    expect(m.contexts.active.value).toEqual(['recording']);
    a();
    a();
    expect(m.contexts.active.value).toEqual(['recording']);
    expect((await press(' ')).ran).toEqual(['rec.mark']);
    b();
    expect(m.contexts.active.value).toEqual([]);
    expect((await press(' ')).ran).toEqual(['play']);
  });

  it('refuses a context command that cannot run, and lets a yielding one pass', async () => {
    const { m, context, outcomes, press } = setup();
    m.contexts.enter('recording');
    // no take: forward (a plain key) is refused, left to the page, the global command not run
    expect(await press('ArrowRight')).toEqual({ took: false, ran: [] });
    // back yields to the global command
    expect((await press('ArrowLeft')).ran).toEqual(['previous']);
    // a refused chord is taken, a blocked outcome naming the context's command
    expect(await press('s', { metaKey: true })).toEqual({ took: true, ran: [] });
    expect(outcomes.at(-1)).toMatchObject({
      kind: 'blocked',
      command: { id: 'rec.save' },
      message: 'Nothing is recorded yet',
    });
    context.set({ hasTake: true, hasItem: false });
    expect((await press('ArrowRight')).ran).toEqual(['rec.forward']);
    expect((await press('ArrowLeft')).ran).toEqual(['rec.back']);
  });

  it('runs a key no context has as before, and ignores a context that is not active', async () => {
    const { m, press } = setup();
    expect((await press('l')).ran).toEqual(['log.clear']);
    // editing's nudge (refusing, not yielding) is not active: the global next runs
    expect((await press('ArrowRight')).ran).toEqual(['next']);
    m.contexts.enter('recording');
    expect((await press('l')).ran).toEqual(['log.clear']);
  });

  it('an element scope comes before a context', async () => {
    const { m, press } = setup();
    const ran: string[] = [];
    m.register([
      {
        id: 'panel.space',
        title: 'Panel space',
        category: 'Test',
        shortcut: Space,
        scope: 'panel',
        run: () => {
          ran.push('panel.space');
          return {};
        },
      },
    ]);
    m.contexts.enter('recording');
    const panel = { tagName: 'DIV', getAttribute: (n: string) => (n === 'data-msui-scope' ? 'panel' : null) };
    await press(' ', { target: panel });
    expect(ran).toEqual(['panel.space']);
    expect((await press(' ')).ran).toEqual(['rec.mark']);
  });

  it('inside one context, a refusing command hands the key to a runnable one of the same context', async () => {
    const { m, context, press } = setup();
    const ran: string[] = [];
    m.register([
      {
        id: 'rec.forward.alt',
        title: 'Forward always',
        category: 'Test',
        shortcut: { key: 'ArrowRight' },
        context: 'recording',
        run: () => {
          ran.push('rec.forward.alt');
          return {};
        },
      },
    ]);
    m.contexts.enter('recording');
    // rec.forward (registered first) refuses without a take: the second of its context runs, not the global next
    expect((await press('ArrowRight')).took).toBe(true);
    expect(ran).toEqual(['rec.forward.alt']);
    context.set({ hasTake: true, hasItem: false });
    expect((await press('ArrowRight')).ran).toEqual(['rec.forward']);
  });
});
