/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Note, page, story } from '../../_stories/support.js';
import { Button } from '../../components/button/button.js';
import { Icon } from '../../components/icon/icon.js';
import { installTooltips } from '../../components/tooltip/tooltip.js';
import { type Child, onCleanup, restartable, Show } from '../../dom/index.js';
import { LogView } from '../../log/log-view.js';
import { state } from '../../state.js';
import { StatusLine as Line, StatusPill as Pill } from '../status-line.js';
import { StatusModel } from '../status-model.js';
import { TaskList } from '../task-list.js';

const meta: Meta = { title: 'Stage/Status' };
export default meta;

/**
 * A stage's place (a placeholder canvas): the status line sits at its bottom left, the chips at its bottom right. The
 * box takes the focus a dismissed message gives back (its children get it as the line's `returnFocus`).
 */
function Stage(props: { children: (box: () => HTMLElement | undefined) => Child; corner?: Child }) {
  let box: HTMLElement | undefined;
  return (
    <div
      tabIndex={-1}
      ref={(el: HTMLElement) => {
        box = el;
        onCleanup(installTooltips(el));
      }}
      style="position: relative; display: flex; align-items: flex-end; justify-content: space-between; gap: var(--msui-space-4); height: 240px; padding: var(--msui-space-3); border-radius: var(--msui-radius-lg); background: radial-gradient(circle at 60% 40%, var(--msui-surface-raised), var(--msui-surface-sunken) 70%); overflow: hidden;"
    >
      {props.children(() => box)}
      {props.corner ?? null}
    </div>
  );
}

const row = 'display: flex; flex-wrap: wrap; gap: var(--msui-space-2);';

/** The status line: a message (it fades), an error (it stays, opens the log at the problems), and the log beside. */
export const StatusLine: StoryObj = {
  render: () =>
    story(() => {
      const status = new StatusModel();
      onCleanup(() => status.retire());
      status.post('Opened notes from the archive', 'success', { detail: '640 ms' });
      return (
        <div style={page}>
          <Stage>
            {(box) => (
              <Line status={status} onOpenLog={() => status.announce('The log shows the problems')} returnFocus={box} />
            )}
          </Stage>
          <div style={row}>
            <Button onClick={() => status.post('Colored the layer by name', 'info', { detail: '12 ms' })}>Info</Button>
            <Button onClick={() => status.post('Saved the session', 'success')}>Success</Button>
            <Button onClick={() => status.post('No such layer: B', 'warning')}>Warning</Button>
            <Button variant="danger" onClick={() => status.post('Volume streaming failed: 503', 'error')}>
              Error
            </Button>
          </div>
          <div class="msui-surface" style="display: flex; flex-direction: column; width: 340px; height: 220px;">
            <LogView log={status.log} />
          </div>
          <Note>A message fades after 4 s; an error stays until its ✕. Each is said once by the polite region.</Note>
        </div>
      );
    }),
};

/**
 * A command that failed (status §1): its error in the status line with its hint muted after it and what it offers (Retry,
 * Show); never a line in the form it came from, so the form keeps its height.
 */
export const FailedCommand: StoryObj = {
  name: 'A failed command',
  render: () =>
    story(() => {
      const status = new StatusModel();
      onCleanup(() => status.retire());
      const ids = state('nope-9');
      const busy = state(false);
      let timer: ReturnType<typeof setTimeout> | undefined;
      onCleanup(() => clearTimeout(timer));
      const load = () => {
        busy.set(true);
        clearTimeout(timer);
        timer = setTimeout(() => {
          busy.set(false);
          const id = ids.value.trim().toUpperCase();
          if (id.startsWith('nope')) {
            status.post(`No entry ${id} in the index.`, 'error', {
              detail: 'Check the id, or try another source.',
              actions: [
                { label: 'Retry', run: load },
                { label: 'Show', run: () => status.announce('Showed the Download file form') },
              ],
            });
          } else status.post(`Loaded ${id}`, 'success');
        }, 600);
      };
      load();
      return (
        <div style={page}>
          <Stage>
            {(box) => (
              <Line status={status} onOpenLog={() => status.announce('The log shows the problems')} returnFocus={box} />
            )}
          </Stage>
          <div style={row}>
            <Button onClick={() => ids.set(ids.value.startsWith('nope') ? 'ok-1' : 'nope-9')}>
              {/* The next load fails or not. */}
              Next id: <span>{ids}</span>
            </Button>
            <Button variant="primary" disabled={busy} onClick={load}>
              Load
            </Button>
          </div>
          <Note>
            The error stays until its ✕; Retry runs the load again (the message goes, and comes back if it fails again);
            Tab reaches the message, Retry, Show, then the ✕. Switch the id to abc1 and Retry: it loads.
          </Note>
        </div>
      );
    }),
};

/**
 * A message that offers something to read and answer (status §1, its own time): it stays 20 s, its ring as slow, held
 * while hovered or focused; beside it a routine one, with an Undo, that goes after 3 s.
 */
export const MessageOffer: StoryObj = {
  render: () =>
    story(() => {
      const status = new StatusModel();
      onCleanup(() => status.retire());
      const offer = () =>
        status.post('A newer copy of the notes is in the archive', 'info', {
          ms: 20000,
          actions: [
            { label: 'Open it', run: () => status.post('Opened the newer copy', 'success') },
            { label: 'Compare', run: () => status.post('Showed what changed', 'success') },
          ],
        });
      offer();
      return (
        <div style={page}>
          <Stage>{(box) => <Line status={status} onOpenLog={() => {}} returnFocus={box} />}</Stage>
          <div style={row}>
            <Button onClick={offer}>Offer</Button>
            <Button
              onClick={() =>
                status.post('Renamed the layer', 'success', {
                  actions: [{ label: 'Undo', icon: 'undo-2', run: () => status.post('Undone') }],
                })
              }
            >
              Routine
            </Button>
          </div>
          <Note>The offer stays 20 s, the routine one 3 s; hover either: its ring and its time hold.</Note>
        </div>
      );
    }),
};

/**
 * A message with two actions in a narrow line (status §2, One line): the actions with an icon drop their words first
 * (their label their tip), then the message is cut; widen the box and the words come back.
 */
export const PillActionsNarrow: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <div style="width: 320px; resize: horizontal; overflow: hidden; border: 1px dashed var(--msui-line); padding: 4px;">
          <Pill
            icon={<Icon name="circle-check" />}
            text="Added the second map"
            kind="success"
            actions={[
              { label: 'Open it', icon: 'eye', run: () => {} },
              { label: 'Compare', icon: 'repeat', run: () => {} },
            ]}
            onDismiss={() => {}}
          />
        </div>
        <Note>Drag the box's corner: the actions' words go first, then the message is cut.</Note>
      </div>
    )),
};

/** A line of its own: dismissed after its time, a ring around its ✕ counting it down, held while hovered. */
export const StatusPill: StoryObj = {
  render: () =>
    story(() => {
      const shown = state(true);
      const error = state(true);
      return (
        <div style={page}>
          <Stage>
            {() => (
              <div style="display: flex; flex-direction: column; align-items: flex-start;">
                <Show when={shown}>
                  {() => (
                    <Pill
                      icon={<Icon name="circle-check" />}
                      text="The assistant finished its turn"
                      kind="success"
                      tip="Show the turn"
                      onClick={() => {}}
                      onDismiss={() => shown.set(false)}
                      autoDismiss={8000}
                    />
                  )}
                </Show>
                <Show when={error}>
                  {() => (
                    <Pill
                      icon={<Icon name="circle-alert" />}
                      text="The file could not load"
                      kind="error"
                      onDismiss={() => error.set(false)}
                    />
                  )}
                </Show>
              </div>
            )}
          </Stage>
          <div style={row}>
            <Button
              onClick={() => {
                shown.set(true);
                error.set(true);
              }}
            >
              Show again
            </Button>
          </div>
          <Note>The first goes after 8 s (hover it: the ring and the time hold). The error stays until its ✕.</Note>
        </div>
      );
    }),
};

/** Running tasks: a pill each, made once and written on progress; Cancel while it can be. */
export const TaskPills: StoryObj = {
  render: () =>
    story(() => {
      const status = new StatusModel();
      onCleanup(() => status.retire());
      let progress = 0;
      const tick = restartable(() => {
        progress = progress >= 1 ? 0 : progress + 0.05;
        status.setTasks([
          {
            id: 'download',
            label: 'Downloading notes',
            progress,
            abort: () => status.post('Download cancelled', 'warning'),
          },
          { id: 'compute', label: 'Computing the summary' },
        ]);
        tick.start(400);
      });
      tick.start(0);
      status.putTask({ id: 'extension', label: 'Loading the video export' });
      return (
        <div style={page}>
          <Stage>{(box) => <Line status={status} returnFocus={box} />}</Stage>
          <div style={row}>
            <Button onClick={() => status.removeTask('extension')}>Finish the extension’s task</Button>
          </div>
          <Note>
            The download’s pill keeps its spinner and Cancel while its progress moves (one pill per id). A task put by
            one writer stays when the mirrored ones change.
          </Note>
        </div>
      );
    }),
};

/**
 * A task's two lines (status §2): its label, under it what it does now. A long label is cut in its middle, whole in its
 * tip; nothing is cut mid-glyph by the line's clip.
 */
export const TaskPillsNarrow: StoryObj = {
  render: () =>
    story(() => {
      const status = new StatusModel();
      onCleanup(() => status.retire());
      status.setTasks([
        {
          id: 'download',
          label: 'Loading the archive of notes',
          progress: 0.4,
          detail: 'Downloading 1.2 of 3.4 MB',
          abort() {},
        },
        {
          id: 'long',
          label: 'Loading the_notes_of_the_second_expedition_2026_final.txt',
          detail: 'Building',
          abort() {},
        },
        { id: 'save', label: 'Saving the summary', progress: 0.25 },
      ]);
      return (
        <div style={page}>
          {[360, 240, 200].map((width) => (
            <div style={`width: ${width}px;`}>
              <Stage>{(box) => <Line status={status} returnFocus={box} />}</Stage>
            </div>
          ))}
          <Note>Three widths: a long label is cut in its middle; what it does, under it, ends in an ellipsis.</Note>
        </div>
      );
    }),
};

/**
 * A task shows once it lasted (status §1, A task's wait: half a second here); its pill, pressed by mouse, touch or
 * keyboard, opens what runs (`onTask`).
 */
export const TaskWait: StoryObj = {
  name: 'A task’s wait and its press',
  render: () =>
    story(() => {
      const status = new StatusModel({ taskWaitMs: 500 });
      onCleanup(() => status.retire());
      const listed = state(false);
      let n = 0;
      const run = (ms: number) => {
        const id = `run-${n++}`;
        status.putTask({ id, label: `Reading ${ms / 1000} s of notes` });
        const end = restartable(() => status.removeTask(id));
        end.start(ms);
      };
      return (
        <div style={page}>
          <Stage>{(box) => <Line status={status} onTask={() => listed.set(true)} returnFocus={box} />}</Stage>
          <div style={row}>
            <Button onClick={() => run(300)}>A short run (0.3 s)</Button>
            <Button onClick={() => run(8000)}>A long run (8 s)</Button>
          </div>
          <Show when={listed}>{() => <TaskList status={status} />}</Show>
          <Note>The short run never shows. The long one shows after half a second; press it for the list.</Note>
        </div>
      );
    }),
};

/**
 * A message in a narrow line (status §2, One line): cut after a whole word, whole in its tip and in the log. The last
 * is what a server may answer: line breaks, a long address, thousands of characters; still one line.
 */
export const MessageNarrow: StoryObj = {
  render: () =>
    story(() => {
      const status = new StatusModel();
      onCleanup(() => status.retire());
      status.post('The archive has no entry under this name', 'error', {
        detail: 'Try its older id, or search by title',
      });
      const broken = new StatusModel();
      onCleanup(() => broken.retire());
      broken.post(
        `Could not read the answer:\n<html>\n<body>\n${'at https://example.org/a/b?c=d\n'.repeat(300)}`,
        'error',
        {
          actions: [{ label: 'Retry', icon: 'refresh-cw', run: () => {} }],
        },
      );
      return (
        <div style={page}>
          {[560, 280].map((width) => (
            <div style={`width: ${width}px;`}>
              <Stage>{(box) => <Line status={status} onOpenLog={() => {}} returnFocus={box} />}</Stage>
            </div>
          ))}
          <div style="width: 560px;">
            <Stage>{(box) => <Line status={broken} onOpenLog={() => {}} returnFocus={box} />}</Stage>
          </div>
          <Note>Whole, cut, and a server's broken answer: one line each (hover them).</Note>
        </div>
      );
    }),
};
