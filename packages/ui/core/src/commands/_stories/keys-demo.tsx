/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The keys stories' demos (commands §6.2, §6.6, §6.7; shell §4): two contexts over a real `CommandManager`, an Escape
// ladder, and an app's root with its keys.

import { derive, State } from '@molstar/core/reactive';
import { Button } from '../../components/button/button.js';
import { dismissable } from '../../components/popover/dismiss.js';
import { TextInput } from '../../components/text-input/text-input.js';
import { For, on, onCleanup, Show } from '../../dom/index.js';
import { CommandMenu } from '../command-menu/command-menu.js';
import { type EscapeRung, escapeLadder } from '../escape.js';
import { HelpView } from '../help-view.js';
import { KeysModel } from '../keys-model.js';
import { CommandManager } from '../manager.js';
import { rootKeys } from '../root-keys.js';
import type { CommandDefinition } from '../types.js';
import type { KeyChord } from '../../keys/keys.js';

const box = 'display: grid; gap: var(--msui-space-2); padding: var(--msui-space-3); width: 360px;';
const pad = 'padding: var(--msui-space-3); border-radius: var(--msui-radius-md, 4px); outline-offset: 2px;';
const row = 'display: flex; gap: var(--msui-space-1); flex-wrap: wrap; align-items: center;';

interface Demo {
  hasTake: boolean;
}

/** How long the demo's nudge takes: longer than a held key's repeat, so repeats in between are dropped. */
const NudgeMs = 120;

/**
 * The demo's commands: Space and ← in two contexts and globally; Recording's ← yields, its → refuses without a take. ↑
 * repeats while held and is kept out of a command menu.
 */
export function keysDemo() {
  const context = new State<Demo>({ hasTake: false });
  const manager = new CommandManager<Demo>({ context: context.asReadonly, formats: { get: () => undefined } });
  const log = new State<readonly string[]>([]);
  const nudged = new State(0);
  const say = (line: string) => log.set([line, ...log.value].slice(0, 10));
  const cmd = (
    id: string,
    title: string,
    category: string,
    shortcut: KeyChord,
    extra: Partial<CommandDefinition<Demo>> = {},
  ): CommandDefinition<Demo> => ({ id, title, category, shortcut, run: () => ({}), ...extra });
  const take = (c: Demo) => c.hasTake || 'Nothing is recorded yet';
  manager.register([
    cmd('play', 'Play', 'Playback', { key: ' ' }),
    cmd('previous', 'Previous item', 'Playback', { key: 'ArrowLeft' }),
    cmd('next', 'Next item', 'Playback', { key: 'ArrowRight' }),
    cmd(
      'nudge',
      'Nudge up',
      'Editing',
      { key: 'ArrowUp' },
      {
        repeats: true,
        listed: false,
        effect: 'view',
        run: () => new Promise((r) => setTimeout(() => (nudged.set(nudged.value + 1), r({})), NudgeMs)),
      },
    ),
    cmd('rec.mark', 'Mark the take', 'Recording', { key: ' ' }, { context: 'recording' }),
    cmd(
      'rec.back',
      'Skip back in the take',
      'Recording',
      { key: 'ArrowLeft' },
      { context: 'recording', yields: true, when: take },
    ),
    cmd(
      'rec.forward',
      'Skip forward in the take',
      'Recording',
      { key: 'ArrowRight' },
      { context: 'recording', when: take },
    ),
    cmd('edit.toggle', 'Toggle the item', 'Editing', { key: ' ' }, { context: 'editing' }),
  ]);
  manager.contexts.register([
    { id: 'recording', title: 'Recording', caption: 'On while a take is being made' },
    { id: 'editing', title: 'Editing', caption: 'On while an item is open for changes' },
  ]);
  manager.outcomes.subscribe((o) => {
    if (o.command.id === 'nudge') return; // counted under the pad
    say(o.kind === 'blocked' ? `${o.command.title}: ${o.message}` : `${o.command.title} (${o.kind})`);
  });
  return { manager, context, log, nudged };
}

/** A context's switch: on enters it, off runs the leave `enter` gave. */
function ContextSwitch(props: { manager: CommandManager<Demo>; id: string; title: string }) {
  let leave: (() => void) | undefined;
  const active = derive(props.manager.contexts.active, (a) => a.includes(props.id));
  return (
    <Button
      size="sm"
      pressed={active}
      onClick={() => {
        if (leave) {
          leave();
          leave = undefined;
        } else leave = props.manager.contexts.enter(props.id);
      }}
    >
      {props.title}
    </Button>
  );
}

/** Contexts: their switches, a pad whose keys go to the manager (`handleKey`), the log of what ran, Help. */
export function ContextsView(props: { demo: ReturnType<typeof keysDemo> }) {
  const { manager, context, log, nudged } = props.demo;
  const hasTake = derive(context, (c) => c.hasTake);
  return (
    <div style={box}>
      <div style={row}>
        <span>Contexts:</span>
        <ContextSwitch manager={manager} id="recording" title="Recording" />
        <ContextSwitch manager={manager} id="editing" title="Editing" />
        <Button size="sm" pressed={hasTake} onClick={() => context.set({ hasTake: !context.value.hasTake })}>
          Take has frames
        </Button>
      </div>
      <div
        tabIndex={0}
        role="group"
        aria-label="Key pad"
        style={pad}
        ref={(el: HTMLElement) =>
          on<KeyboardEvent>(el, 'keydown', (e) => {
            if (manager.handleKey(e)) e.preventDefault();
          })
        }
      >
        Focus here, press Space, ← or →; hold ↑.
      </div>
      <div>Nudged up: {derive(nudged, String)}</div>
      <ol aria-label="Log" style="margin: 0; padding-left: var(--msui-space-4); min-height: 8em;">
        <For each={log} by={(l) => l}>
          {(line) => <li>{line}</li>}
        </For>
      </ol>
      <div class="msui-surface" style="padding: var(--msui-space-1) 6px 6px;">
        <HelpView keys={new KeysModel(manager)} />
      </div>
    </div>
  );
}

/** The ladder's demo: three rungs the switches turn on, a menu (the dismissal rule first), a search field. */
export function LadderView() {
  const on3 = { draft: new State(false), tool: new State(false), selection: new State(false) };
  const titles = { draft: 'Draft', tool: 'Tool', selection: 'Selection' } as const;
  const rungs: EscapeRung[] = (['draft', 'tool', 'selection'] as const).map((id) => ({
    id,
    title: titles[id],
    active: () => on3[id].value,
    run: () => on3[id].set(false),
  }));
  const open = new State(false);
  let anchor: HTMLElement | undefined;
  const root = (<div tabIndex={0} role="group" aria-label="Escape ladder" style={`${box} ${pad}`} />) as HTMLElement;
  const ladder = escapeLadder(root, rungs);
  onCleanup(() => ladder.dispose());
  const state = (r: EscapeRung) => on3[r.id as keyof typeof on3];
  root.append(
    (
      <>
        <div style={row}>
          <span>Turn on:</span>
          {rungs.map((r) => (
            <Button size="sm" pressed={state(r)} onClick={() => state(r).set(!state(r).value)}>
              {r.title}
            </Button>
          ))}
        </div>
        <ol aria-label="Rungs" style="margin: 0; padding-left: var(--msui-space-4);">
          {rungs.map((r) => (
            <li
              data-rung={r.id}
              data-lit={derive(ladder.ran, (id) => (id === r.id ? 'true' : 'false'))}
              style={derive([state(r), ladder.ran], (a, id) =>
                id === r.id
                  ? 'font-weight: 600; background: var(--msui-control-hover);'
                  : a
                    ? 'font-weight: 600;'
                    : 'color: var(--msui-text-muted);',
              )}
            >
              {r.title} {derive(state(r), (a) => (a ? '(active)' : '(off)'))}
            </li>
          ))}
        </ol>
        <div style={row}>
          <Button
            size="sm"
            aria-expanded={open}
            onClick={(e: MouseEvent) => {
              anchor = e.currentTarget as HTMLElement;
              open.set(!open.value);
            }}
          >
            Menu
          </Button>
          <Show when={open}>{() => <Menu anchor={() => anchor} close={() => open.set(false)} />}</Show>
          <TextInput search size="sm" aria-label="Search" placeholder="Type, then Escape" />
        </div>
        <div role="status">{derive(ladder.say, (s) => (s ? `Escape ran: ${s}` : 'Nothing run yet'))}</div>
      </>
    ) as Node,
  );
  return root;
}

function Menu(props: { anchor: () => HTMLElement | undefined; close: () => void }) {
  let layer: HTMLElement | undefined;
  dismissable({ layer: () => layer, anchor: props.anchor, close: props.close });
  return (
    <div role="menu" class="msui-surface" style="padding: var(--msui-space-1);" ref={(el: HTMLElement) => (layer = el)}>
      <div role="menuitem">Open</div>
      <div role="menuitem">Rename</div>
    </div>
  );
}

/**
 * An app with every key of its root routed (`rootKeys`, commands §6.7): N counts, T turns its tool on, L cannot run (it
 * is said), mod+K opens its menu; the drawing reads its own keys.
 */
export function RootKeysView(props: { name: string }) {
  const count = new State(0);
  const tool = new State(false);
  const menu = new State(false);
  const manager = new CommandManager<object>({
    context: new State({}).asReadonly,
    formats: { get: () => undefined },
  });
  const refused = new State(0);
  const outcomes = manager.outcomes.subscribe((o) => void (o.kind === 'blocked' && refused.set(refused.value + 1)));
  onCleanup(() => outcomes.unsubscribe());
  const act = (id: string, title: string, shortcut: KeyChord, does: () => void): CommandDefinition<object> => ({
    id,
    title,
    category: 'App',
    shortcut,
    effect: 'view',
    run: () => (does(), {}),
  });
  manager.register([
    act('count', 'Count', { key: 'n' }, () => count.set(count.value + 1)),
    act('tool', 'Turn the tool on', { key: 't' }, () => tool.set(true)),
    { ...act('last', 'Go to the last', { key: 'l' }, () => {}), when: () => 'There is no last one yet' },
    act('menu', 'Search commands', { key: 'k', mod: true }, () => menu.set(true)),
  ]);
  const root = (
    <div
      tabIndex={-1}
      role="group"
      aria-label={props.name}
      style={`${box} ${pad} position: relative; height: 320px;`}
    />
  ) as HTMLElement;
  const keys = rootKeys(root, {
    commands: manager,
    rungs: [{ id: 'tool', title: 'Tool', active: () => tool.value, run: () => tool.set(false) }],
    menu: { open: menu, close: () => menu.set(false), command: 'menu' },
    content: '[data-drawing]',
    listen: on,
  });
  onCleanup(() => keys.dispose());
  root.append(
    (
      <>
        <p style="margin: 0;">
          {props.name}: counted {derive(count, String)}, tool {derive(tool, (t) => (t ? 'on' : 'off'))}, refused{' '}
          {derive(refused, String)}
        </p>
        <TextInput size="sm" aria-label={`${props.name}, a name`} placeholder="N types here" />
        <div data-drawing="" style="height: 80px; background: var(--msui-surface-sunken);">
          The drawing: its keys are its own
        </div>
        <div role="status">{derive(keys.say, (s) => (s ? `Escape ran: ${s}` : 'Nothing run yet'))}</div>
        <Show when={menu}>{() => <CommandMenu manager={manager} onClose={() => menu.set(false)} passThrough />}</Show>
      </>
    ) as Node,
  );
  return root;
}
