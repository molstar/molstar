/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Button } from '../../../../components/button/button.js';
import { dismissable } from '../../../../components/popover/dismiss.js';
import { HelpView, type InputBindingGroup } from '../../../../commands/help-view.js';
import { KeysModel } from '../../../../commands/keys-model.js';
import { For, on, Show } from '../../../../dom/index.js';
import { ContextCaptions, ContextKeys, ContextTitles, keyName } from './contexts-model.js';
import { EscapeLadder } from './ladder-model.js';

// The mock's views (the keys draft, K1 and K2): plain DOM and the package's Button and HelpView; no styling work.

const box = 'display: grid; gap: var(--msui-space-2); padding: var(--msui-space-3); width: 340px;';
const pad =
  'padding: var(--msui-space-3); border: 1px dashed var(--msui-border); border-radius: var(--msui-radius-md, 4px); outline-offset: 2px;';

function Toggle(props: { label: string; on: State<boolean> | ReadonlyState<boolean>; flip: () => void }) {
  return (
    <Button size="sm" pressed={props.on} onClick={props.flip}>
      {props.label}
    </Button>
  );
}

/** Turns a context on and off from a switch; `entered` holds its undo. */
function contextSwitch(keys: ContextKeys, id: string) {
  let undo: (() => void) | undefined;
  const on = derive(keys.active, (a) => a.includes(id));
  return (
    <Toggle
      label={ContextTitles[id]!}
      on={on}
      flip={() => {
        if (undo) {
          undo();
          undo = undefined;
        } else undo = keys.enter(id);
      }}
    />
  );
}

/** Contexts: switches for the contexts and for what their keys check, a pad that takes keys, the log. */
export function ContextsDemo(props: { keys: ContextKeys }) {
  const keys = props.keys;
  const flipTake = () => keys.hasTake.set(!keys.hasTake.value);
  const flipItem = () => keys.hasItem.set(!keys.hasItem.value);
  return (
    <div style={box}>
      <div style="display: flex; gap: var(--msui-space-1); flex-wrap: wrap; align-items: center;">
        <span>Contexts:</span>
        {contextSwitch(keys, 'recording')}
        {contextSwitch(keys, 'editing')}
      </div>
      <div style="display: flex; gap: var(--msui-space-1); flex-wrap: wrap; align-items: center;">
        <span>Checks:</span>
        <Toggle label="Take has frames" on={keys.hasTake} flip={flipTake} />
        <Toggle label="Item picked" on={keys.hasItem} flip={flipItem} />
      </div>
      <div
        tabIndex={0}
        role="group"
        aria-label="Key pad"
        style={pad}
        ref={(el: HTMLElement) => on(el, 'keydown', (e) => void keys.handleKey(e as KeyboardEvent))}
      >
        Focus here, press Space, ← or → (L clears the log).
      </div>
      <div style="color: var(--msui-text-muted);">
        Active:{' '}
        <Show when={derive(keys.active, (a) => a.length > 0)} fallback={() => <>none</>}>
          {() => <>{derive(keys.active, (a) => a.map((c) => ContextTitles[c]).join(', '))}</>}
        </Show>
      </div>
      <ol aria-label="Log" style="margin: 0; padding-left: var(--msui-space-4); min-height: 12em;">
        <For each={keys.log} by={(l) => l}>
          {(line) => <li>{line}</li>}
        </For>
      </ol>
    </div>
  );
}

/** Help's rows: a key once, with each context's command (the draft's "Space: Play · in Recording: …"). */
export function helpGroups(keys: ContextKeys): InputBindingGroup[] {
  const byKey = new Map<string, (typeof keys.keys)[number][]>();
  for (const k of keys.keys) byKey.set(keyName(k.chord), [...(byKey.get(keyName(k.chord)) ?? []), k]);
  return [
    {
      title: 'Keys by context',
      bindings: [...byKey].map(([name, list]) => ({
        action: [
          ...list.filter((k) => !k.context).map((k) => k.title),
          ...list.filter((k) => k.context).map((k) => `in ${ContextTitles[k.context!]}: ${k.title}`),
        ].join(' · '),
        input: [name],
      })),
    },
    {
      title: 'Contexts',
      bindings: Object.entries(ContextTitles).map(([id, title]) => ({ action: ContextCaptions[id]!, input: [title] })),
    },
  ];
}

export function HelpDemo(props: { keys: ContextKeys }) {
  return (
    <div class="msui-surface" style="width: 340px; padding: var(--msui-space-1) 6px 6px;">
      <HelpView keys={new KeysModel(props.keys.manager)} bindings={helpGroups(props.keys)} />
    </div>
  );
}

/** The ladder: rungs as a list lighting the one run, a menu, a field; an Escape goes to the first that takes it. */
export function LadderDemo(props: { ladder: EscapeLadder }) {
  const ladder = props.ladder;
  return (
    <div
      tabIndex={0}
      role="group"
      aria-label="Escape ladder"
      style={`${box} ${pad}`}
      ref={(el: HTMLElement) => on(el, 'keydown', (e) => void ladder.handleKey(e as KeyboardEvent))}
    >
      <div style="display: flex; gap: var(--msui-space-1); flex-wrap: wrap; align-items: center;">
        <span>Turn on:</span>
        <For each={ladder.rungs} by={(r) => r.id}>
          {(r) => <Toggle label={r.title} on={r.active} flip={() => r.active.set(!r.active.value)} />}
        </For>
      </div>
      <ol aria-label="Rungs" style="margin: 0; padding-left: var(--msui-space-4);">
        <For each={ladder.rungs} by={(r) => r.id}>
          {(r) => (
            <li
              data-rung={r.id}
              data-lit={derive(ladder.lit, (l) => (l === r.id ? 'true' : 'false'))}
              style={derive([r.active, ladder.lit], (a, l) =>
                l === r.id
                  ? 'background: var(--msui-bg-selected, rgba(120, 120, 255, 0.3)); font-weight: 600;'
                  : a
                    ? 'font-weight: 600;'
                    : 'color: var(--msui-text-muted);',
              )}
            >
              {r.title} {derive(r.active, (a) => (a ? '(active)' : '(off)'))}
            </li>
          )}
        </For>
      </ol>
      <MenuAndField />
      <div role="status">{ladder.said}</div>
    </div>
  );
}

/** An open menu takes the Escape first (the dismissal rule); a field with text keeps its own. */
function MenuAndField() {
  const open = new State(false);
  let anchor: HTMLElement | undefined;
  return (
    <div style="display: grid; gap: var(--msui-space-2);">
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
      <input
        type="text"
        aria-label="Field"
        placeholder="A field: type text, then Escape"
        ref={(el: HTMLInputElement) =>
          on(el, 'keydown', (e) => {
            // The field's own Escape: it empties itself and the key is its (the ladder skips a field with text).
            if ((e as KeyboardEvent).key === 'Escape' && el.value) {
              el.value = '';
              e.preventDefault();
            }
          })
        }
      />
    </div>
  );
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
