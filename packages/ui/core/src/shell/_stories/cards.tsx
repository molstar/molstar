/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The cards' composition (shell §3.6): a card opened from another shows Back to it; a view's title follows a state (a
// step's name). Shared by the Cards stories and their test, so the test drives what the story shows.

import { derive, State } from '@molstar/core/reactive';
import { Button } from '../../components/button/button.js';
import { TextInput } from '../../components/text-input/text-input.js';
import { domView, onCleanup } from '../../dom/index.js';
import { CommandManager } from '../../commands/manager.js';
import { shellCommands } from '../shell-commands.js';
import { ShellModel, type ShellOptions, type ShellViewDef } from '../shell-model.js';
import { ShellView } from '../shell-view.js';
import { ViewEmpty, ViewStack } from '../../components/view/blocks.js';
import { standardParts } from '../standard-parts.js';

/** What the cards show: a step's name, renamed in its card. */
export interface CardsModel {
  readonly name: State<string>;
}

/** A button that opens a view from where it was pressed (its anchor: the focus goes back there). */
function OpenButton(props: { shell: ShellModel; view: string; children: string }) {
  return (
    <Button onClick={(e) => props.shell.show(props.view, { anchor: e.currentTarget as Element })}>
      {props.children}
    </Button>
  );
}

export function cardViews(model: CardsModel): ShellViewDef[] {
  return [
    {
      id: 'home',
      title: 'Home',
      icon: 'house',
      render: domView(({ ctx }) => (
        <ViewStack>
          <ViewEmpty action={<OpenButton shell={ctx.shell} view="snapshots" children="Snapshots" />}>
            Open the snapshots card; from it, a step's card; from that, the canvas settings.
          </ViewEmpty>
        </ViewStack>
      )),
    },
    {
      id: 'snapshots',
      title: 'Snapshots',
      icon: 'images',
      home: 'card',
      render: domView(({ ctx }) => (
        <ViewStack>
          <ViewEmpty action={<OpenButton shell={ctx.shell} view="step" children="Open the step" />}>
            One step: {model.name}
          </ViewEmpty>
        </ViewStack>
      )),
    },
    {
      id: 'step',
      title: 'Step',
      icon: 'image',
      home: 'card',
      render: domView(({ ctx }) => {
        // The title follows the step's name, in place (shell §2.1, a reactive title); the undo when the view goes.
        onCleanup(ctx.pane.setTitle(derive(model.name, (n) => n.trim() || 'Untitled step')));
        return (
          <ViewStack>
            <TextInput aria-label="Name" value={model.name} onInput={(v) => model.name.set(v)} />
            <ViewEmpty action={<OpenButton shell={ctx.shell} view="canvas" children="Canvas settings" />}>
              Rename the step: the card's title follows.
            </ViewEmpty>
          </ViewStack>
        );
      }),
    },
    {
      id: 'canvas',
      title: 'Canvas settings',
      icon: 'settings',
      home: 'card',
      render: domView(() => (
        <ViewStack>
          <ViewEmpty>
            Back (or Alt+←, the story's key for it) returns to the step; ✕ or Escape closes the cards.
          </ViewEmpty>
        </ViewStack>
      )),
    },
  ];
}

/**
 * A shell with the cards, the step named `name`; `setup` puts it in a state. As a host does, it registers the shell's
 * commands with a command manager and binds Back's key through its keymap (Alt+←: the shell binds none), forwarding
 * the shell's keydowns to it (a text field keeps Alt chords: `keymap.ts`).
 */
export function CardsShell(props: {
  model?: CardsModel;
  options?: ShellOptions;
  setup?(shell: ShellModel): void;
  /** Hands the shell out (a test drives it). */
  shellRef?(shell: ShellModel): void;
  height?: string;
}) {
  const model = props.model ?? { name: new State('Contact site') };
  const shell = new ShellModel({ parts: standardParts(), ...props.options });
  shell.registerViews(cardViews(model));
  shell.show('home');
  props.setup?.(shell);
  props.shellRef?.(shell);
  const commands = new CommandManager<unknown>({
    context: new State<unknown>({}).asReadonly,
    formats: { get: () => undefined },
    keymap: { app: { 'view.back': { key: 'ArrowLeft', alt: true } } },
  });
  onCleanup(commands.register(shellCommands(shell)));
  onCleanup(() => commands.retire());
  return (
    <div
      style={`position: relative; height: ${props.height ?? '480px'};`}
      onKeyDown={(e: KeyboardEvent) => {
        if (commands.handleKey(e)) e.preventDefault();
      }}
    >
      <ShellView shell={shell} main={() => <div data-app-main="">scene</div>} />
    </div>
  );
}
