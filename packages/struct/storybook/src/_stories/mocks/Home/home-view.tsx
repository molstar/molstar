/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Home as a view of the docked shell, and the shell around it (the rail, the stage with the glass mark, the status
// line, the shell's whole-area file drop). Home's parts: the session line and its buttons (Open…, Save, Clear), the
// one well per load action of the registry. Every action runs a command through `plugin.commands.run`.

import { derive, State } from '@molstar/core/reactive';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Button } from '@molstar/ui/components/button/button';
import { Keys } from '@molstar/ui/components/command-menu/footer';
import { Expandable } from '@molstar/ui/components/expandable/expandable';
import { Icon } from '@molstar/ui/components/icon/icon';
import { GlassWordmark } from '@molstar/ui/components/logo/glass-wordmark';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { Select } from '@molstar/ui/components/select/select';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { domView, onCleanup, Show } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { findView } from '@molstar/ui/shell/layout';
import { ShellModel, type ShellViewDef } from '@molstar/ui/shell/shell-model';
import { ShellView } from '@molstar/ui/shell/shell-view';
import { ViewEmpty, ViewError, ViewFooter, ViewRow, ViewStack, ViewToolbar } from '@molstar/ui/shell/view-frame';
import { GlassEmptyMark } from '@molstar/ui/stage/glass-empty-mark';
import { Stage } from '@molstar/ui/stage/stage';
import { StageModel } from '@molstar/ui/stage/stage-model';
import { StatusChips, StatusLine } from '@molstar/ui/status/status-line';
import { StatusModel } from '@molstar/ui/status/status-model';
import { type ActionState, actionRegistry, formatList, type HomeMock } from './home-model.js';

/** The viewer's drafted compact width (views.md, Configuration: `viewerSpec.layout.compactBelowPx`). */
const CompactBelowPx = 720;

/** One load action as a well: its title with its description muted, its form, its failure, its one footer action. */
function ActionWell(props: { mock: HomeMock; state: ActionState; open: boolean }) {
  const { mock, state } = props;
  const { def } = state;
  const form = new ParamsFormModel(def.params, state.values.value, {
    onChange: (v) => mock.setValues(def.id, v as Record<string, any>),
  });
  const files = def.id === 'open-files';
  return (
    <Expandable
      title={def.title}
      trailing={<span class="msui-muted">{def.description}</span>}
      open={props.open}
      footer={() => (
        <ActionFooter
          label={def.label}
          busy={state.busy}
          onApply={() => (files ? mock.pickFiles() : mock.run(def.id))}
        />
      )}
    >
      {() => (
        <ViewStack>
          {files ? (
            <ViewEmpty>Drop files anywhere on the viewer, or choose them.</ViewEmpty>
          ) : (
            <ParamsForm form={form} />
          )}
          {/* A check on what is typed (an empty id) stays at the form; a failed run goes to the status line (B9). */}
          <Show when={state.invalid}>
            {(e) => (
              <ViewError>
                {e.message} {e.hint}
              </ViewError>
            )}
          </Show>
        </ViewStack>
      )}
    </Expandable>
  );
}

/** Home's body: the session line, then every load action of the registry, the first open. */
function HomeBody(props: { mock: HomeMock }) {
  const { mock } = props;
  const empty = derive(mock.summary, (s) => s.empty);
  return (
    <>
      <ViewStack gap="sections">
        <ViewStack>
          {/* Nothing loaded says nothing: the load actions below are the empty state (the author). */}
          <Show when={derive(empty, (e) => !e)}>
            {() => (
              <div class="msui-list">
                <ViewRow
                  icon="box"
                  label={derive(mock.summary, (s) => s.label)}
                  description={derive(mock.summary, (s) => `${s.atoms.toLocaleString('en-US')} atoms`)}
                  trailing={
                    <Button
                      variant="ghost"
                      size="xs"
                      title="Remove everything loaded (Undo brings it back)"
                      onClick={() => mock.clear()}
                    >
                      Clear
                    </Button>
                  }
                />
              </div>
            )}
          </Show>
        </ViewStack>
        {actionRegistry.map((def, i) => (
          <ActionWell mock={mock} state={mock.action(def.id)} open={i === 0} />
        ))}
      </ViewStack>
      <ViewFooter>
        <ViewToolbar label="Commands">
          <Button
            variant="ghost"
            icon={<Icon name="command" />}
            title="Open the command menu"
            onClick={() => mock.plugin.commands.run('view.open', { view: 'commands' })}
          >
            Search every command
          </Button>
          <Keys keys="⌘K" />
        </ViewToolbar>
      </ViewFooter>
    </>
  );
}

export interface HomeShellProps {
  mock: HomeMock;
  /** Below this the shell is the sheet; 380 px wide is the narrow story. */
  narrow?: boolean;
  /** The drag is held over the shell from the start (the overlay is showing). */
  dragOver?: boolean;
}

const files = ['1cbs.cif', 'sample.g3d', 'notes.txt', '1cbs.cif + notes.txt', 'session.molsx'];

const bytes = (name: string) => new File(['data'], name);

/** A stand-in for the 3D canvas: chain-colored discs (data colors; the stage's own placeholder is not public). */
function CanvasPlaceholder() {
  const colors = ['#5fae8b', '#c98a4b', '#7b74c9'];
  const discs: SVGElement[] = [];
  for (let i = 0; i < 120; i++) {
    const a = i * 2.399;
    const r = 6 * Math.sqrt(i);
    discs.push(
      (
        <circle
          cx={(60 + r * Math.cos(a)).toFixed(1)}
          cy={(50 + r * 0.7 * Math.sin(a)).toFixed(1)}
          r="4"
          fill={colors[i % 3]}
          opacity="0.85"
        />
      ) as SVGElement,
    );
  }
  return (
    <svg
      viewBox="-20 -10 160 120"
      preserveAspectRatio="xMidYMid meet"
      style="position: absolute; inset: 0; width: 100%; height: 100%;"
      data-msui-stage-canvas=""
    >
      {discs}
    </svg>
  );
}

/** The shell with Home in it, the stage (glass mark while empty) and the mock's own controls under it. */
export function HomeShell(props: HomeShellProps) {
  const { mock } = props;
  const shell = new ShellModel({
    mode: 'auto',
    compactWidth: CompactBelowPx,
    labels: { dropFiles: 'Drop to open' },
  });
  const stage = new StageModel({ empty: mock.structures.value.length === 0 });
  const status = new StatusModel();
  let root: HTMLElement | undefined;
  const dragging = new State(false);
  let undoTimer: ReturnType<typeof setTimeout> | undefined;
  onCleanup(() => {
    stage.dispose();
    status.retire();
    mock.dispose();
    clearTimeout(undoTimer);
  });

  // Wires the mock to the shell: the toast, the tasks, Scene after a person's load (F-HOME-3).
  mock.say = (text, kind = 'info', options) => {
    status.post(text, kind, options);
  };
  mock.task = (id, label, abort) => {
    status.putTask({ id, label, abort });
    return () => status.removeTask(id);
  };
  mock.setStageEmpty = (e) => stage.setEmpty(e);
  mock.homeShows = () => !!findView(shell.layout.value, 'home');
  mock.onPersonLoad = () => {
    // Only while Home is still open: a person who went elsewhere stays there.
    if (mock.homeShows()) mock.plugin.commands.run('view.open', { view: 'scene' });
  };
  mock.offerUndo = (run) => {
    const clear = () => status.setChips([]);
    status.setChips([
      {
        id: 'undo',
        label: 'Undo',
        activate: () => {
          run();
          clear();
        },
        dismiss: clear,
      },
    ]);
    clearTimeout(undoTimer);
    undoTimer = setTimeout(clear, 8000);
  };
  mock.plugin.register('view.open', (a: { view: string }) => {
    shell.show(a.view);
    return { ok: true, changed: true };
  });
  // The failures the story opens with go to the status line, now wired (B9).
  mock.postOpening();

  const stub = (
    id: string,
    title: string,
    icon: 'layers' | 'mouse-pointer-click' | 'camera' | 'history' | 'settings' | 'circle-help',
    place?: 'foot',
  ) =>
    ({
      id,
      title,
      icon,
      place,
      compactBar: !place,
      render: domView(() => (
        <ViewStack>
          <ViewEmpty>{`${title}: its own mock.`}</ViewEmpty>
        </ViewStack>
      )),
    }) satisfies ShellViewDef;

  shell.registerViews([
    {
      id: 'home',
      title: 'Home',
      // The small glass wordmark is Home's identity: its header (assembles each time Home shows).
      heading: () => <GlassWordmark />,
      icon: 'molstar',
      place: 'head',
      order: 0,
      compactBar: true,
      render: domView(() => <HomeBody mock={mock} />),
    },
    { ...stub('scene', 'Scene', 'layers'), order: 1 },
    { ...stub('selection', 'Selection', 'mouse-pointer-click'), order: 2 },
    { ...stub('snapshots', 'Snapshots', 'camera'), order: 3 },
    { ...stub('history', 'History', 'history', 'foot'), order: 10 },
    { ...stub('settings', 'Settings', 'settings', 'foot'), order: 11 },
    { ...stub('help', 'Help', 'circle-help', 'foot'), order: 12 },
  ]);
  shell.show('home');

  // A drag over the shell, as a browser makes one (the shell's own overlay reacts to a drag carrying files).
  const target = () => root?.querySelector('[data-msui-stage-canvas]') ?? root;
  const transfer = (names: string[]) => {
    const dt = new DataTransfer();
    for (const n of names) dt.items.add(bytes(n));
    return dt;
  };
  const names = () => mock.pickedFile.value.split(' + ');
  const fire = (type: string) =>
    target()?.dispatchEvent(new DragEvent(type, { bubbles: true, cancelable: true, dataTransfer: transfer(names()) }));
  const setDragging = (on: boolean) => {
    if (on === dragging.value) return;
    dragging.set(on);
    fire(on ? 'dragenter' : 'dragleave');
  };
  const drop = () => {
    dragging.set(false);
    fire('drop');
  };
  if (props.dragOver) {
    let frames = 0;
    let raf = 0;
    const start = () => {
      if (target() && target() !== root) setDragging(true);
      else if (++frames < 120) raf = requestAnimationFrame(start);
    };
    raf = requestAnimationFrame(start);
    onCleanup(() => cancelAnimationFrame(raf));
  }

  const main = (m: { pane: { id: string; insets: never } }) => (
    <Stage
      model={stage}
      emptyMark={GlassEmptyMark}
      canvas={
        <Show when={stage.empty} fallback={() => <CanvasPlaceholder />}>
          {() => <div data-msui-stage-canvas="" style="position: absolute; inset: 0;" />}
        </Show>
      }
      status={<StatusLine status={status} scope={{ id: m.pane.id, rest: true }} />}
      chips={<StatusChips status={status} />}
      insets={m.pane.insets}
    />
  );

  return (
    <div style="flex: 1; min-width: 0; display: flex; flex-direction: column;">
      <div
        ref={(el: HTMLElement) => {
          root = el;
          onCleanup(installTooltips(el));
        }}
        style="flex: 1; min-height: 0; display: flex; background: var(--msui-bg); color: var(--msui-text);"
      >
        <ShellView
          shell={shell}
          main={(m) => main(m as never)}
          onDropFiles={(f) => mock.openFiles(f.map((x) => x.name))}
          dropFormats={`${formatList(false)}. A session replaces what is loaded.`}
        />
      </div>
      <div
        data-mock="controls"
        style="display: flex; align-items: center; gap: var(--msui-space-2); flex-wrap: wrap; padding: var(--msui-space-2) var(--msui-space-3); font-size: var(--msui-text-xs);"
      >
        <strong>Mock controls</strong>
        <span>The picker and the drop hand over</span>
        <Select
          size="sm"
          options={files.map((f) => [f, f] as [string, string])}
          value={mock.pickedFile}
          onChange={(v) => mock.pickedFile.set(v)}
          aria-label="File handed over"
        />
        <Button size="xs" pressed={dragging} onClick={() => setDragging(!dragging.value)}>
          Drag over the shell
        </Button>
        <Button size="xs" onClick={drop}>
          Drop
        </Button>
        <Button
          size="xs"
          title="The page opened with ?pdb=1cbs: loads with origin url; Home stays as it is (F-HOME-3)"
          onClick={() => {
            mock.openFromUrl('1cbs');
          }}
        >
          Open with ?pdb=1cbs
        </Button>
      </div>
    </div>
  );
}
