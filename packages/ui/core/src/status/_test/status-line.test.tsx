/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import fs from 'node:fs';
import path from 'node:path';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { stageCanvas } from '../../stage/stage-canvas.js';
import { type Child, flush, onCleanup, render } from '../../dom/index.js';
import { flushAnnouncements } from '../../dom/announce.js';
import { announcerRegion } from '../../testing/announcer.js';
import { DefaultStatusLabels, StatusLine, StatusPill } from '../status-line.js';
import { TaskList } from '../task-list.js';
import { Stage } from '../../stage/stage.js';
import { StageModel } from '../../stage/stage-model.js';
import { messageMs, StatusModel } from '../status-model.js';
import { axeViolations } from '../../testing/axe.js';
import { installTooltips } from '../../components/tooltip/tooltip.js';
import { applyGeneratedSheet } from '../../testing/sheet.js';
import { hover } from '../../testing/gestures.js';

// The status column's lines (status §2): a finished one goes on its own, held while hovered (a ring around its first
// action counts it down, no bar); an error stays until its ✕; a task's pill is made once and follows its progress.

beforeEach(() => vi.useFakeTimers());
afterEach(() => {
  // what a test said is said before its document goes (the announcer's words go to the body, dom §7)
  flushAnnouncements();
  vi.useRealTimers();
  document.body.innerHTML = '';
});

/** What the announcer said since the last read (dom §7): its messages, a line each; read, the region is emptied. */
function said(): string[] {
  flushAnnouncements();
  const region = announcerRegion();
  const out = [...(region?.children ?? [])].map((c) => c.textContent ?? '');
  region?.replaceChildren();
  return out;
}

function mount(child: () => Child) {
  const host = document.createElement('div');
  document.body.append(host);
  render(child, host);
  return host;
}

describe('StatusPill', () => {
  it('dismisses a line on its own after its time, held while the pointer is over it', () => {
    const dismissed = vi.fn();
    const host = mount(() => <StatusPill icon={null} text="load notes" onDismiss={dismissed} autoDismiss={1000} />);
    // no action: no ring, and no bar (the time still runs)
    expect(host.querySelector('svg[class*="ring"]')).toBeNull();
    vi.advanceTimersByTime(600);
    const line = host.firstElementChild as HTMLElement;
    hover(line);
    vi.advanceTimersByTime(2000);
    expect(dismissed).not.toHaveBeenCalled();
    line.dispatchEvent(new Event('pointerleave'));
    vi.advanceTimersByTime(300);
    expect(dismissed).not.toHaveBeenCalled();
    vi.advanceTimersByTime(200);
    expect(dismissed).toHaveBeenCalledTimes(1);
  });

  it('comes under a resting pointer: not held, until the pointer moves (input §1)', () => {
    const at = { clientX: 20, clientY: 20 };
    const status = new StatusModel();
    const host = mount(() => <StatusLine status={status} />);
    const pill = () => host.querySelector<HTMLElement>('[data-kind]')!;
    const enter = () => {
      pill().dispatchEvent(new PointerEvent('pointerover', { bubbles: true, ...at }));
      pill().dispatchEvent(new PointerEvent('pointerenter', at));
    };
    hover(document.body, at);
    status.post('Saved', 'success');
    flush();
    enter();
    vi.advanceTimersByTime(3000);
    flush();
    expect(pill()).toBeNull();
    hover(document.body, at);
    status.post('Saved', 'success');
    flush();
    enter();
    pill().dispatchEvent(new PointerEvent('pointermove', { bubbles: true, clientX: 21, clientY: 20 }));
    vi.advanceTimersByTime(10000);
    flush();
    expect(pill()).not.toBeNull();
  });

  it('is held while the focus is in it', () => {
    const dismissed = vi.fn();
    const host = mount(() => (
      <StatusPill icon={null} text="done" onClick={() => {}} onDismiss={dismissed} autoDismiss={1000} />
    ));
    const button = host.querySelector('button') as HTMLButtonElement;
    button.dispatchEvent(new FocusEvent('focusin', { bubbles: true }));
    vi.advanceTimersByTime(5000);
    expect(dismissed).not.toHaveBeenCalled();
    button.dispatchEvent(new FocusEvent('focusout', { bubbles: true }));
    vi.advanceTimersByTime(1000);
    expect(dismissed).toHaveBeenCalledTimes(1);
  });
});

describe('StatusLine', () => {
  it('says each message by the announcer, a repeat again, and shows it until it fades', () => {
    const status = new StatusModel();
    const host = mount(() => <StatusLine status={status} />);
    status.post('Loaded notes', 'success');
    flush();
    // no region of its own: the announcer's (dom §7)
    expect(host.querySelector('[role=status], [aria-live]')).toBeNull();
    expect(said()).toEqual(['Loaded notes']);
    status.post('Loaded notes', 'success');
    flush();
    // said again (a new node), the model's no-break space trimmed
    expect(said()).toEqual(['Loaded notes']);
    expect(host.querySelector('[data-kind="success"]')?.textContent).toContain('Loaded notes');
    // 3 s by default (a setting)
    vi.advanceTimersByTime(2900);
    flush();
    expect(host.querySelector('[data-kind="success"]')).not.toBeNull();
    vi.advanceTimersByTime(100);
    flush();
    expect(host.querySelector('[data-kind="success"]')).toBeNull();
  });

  it('the toast and the selection bar’s Restore: the time a ring around the first action, held while hovered; no bar', () => {
    const removeSheet = applyGeneratedSheet(
      path.resolve(import.meta.dirname, '../_generated/status-line.module.css.ts'),
    );
    const status = new StatusModel({ fadeMs: 1000 });
    const held: boolean[] = [];
    const host = mount(() => (
      <>
        <StatusLine status={status} />
        {/* the selection bar's Restore: its owner keeps the timer */}
        <StatusPill
          icon={null}
          text="Selection cleared"
          actions={[{ label: 'Restore', icon: 'undo-2', run: () => {} }]}
          countdown={8000}
          onHold={(on) => held.push(on)}
        />
      </>
    ));
    status.post('Placed NOTES', 'success', { actions: [{ label: 'Undo', icon: 'undo-2', run: () => {} }] });
    flush();
    const line = () => host.querySelector<HTMLElement>('[data-kind="success"]');
    const restore = [...host.querySelectorAll<HTMLElement>('.msui-status-status-line-pill')].find((p) =>
      p.textContent?.includes('Selection cleared'),
    )!;
    for (const [pill, label, ms] of [
      [line()!, 'Undo', '1000ms'],
      [restore, 'Restore', '8000ms'],
    ] as const) {
      // the ring runs around the first action, over the message's time; no band under the message
      const ring = pill.querySelector<SVGElement>('svg[class*="ring"]')!;
      expect(ring.parentElement!.querySelector('button')!.textContent).toBe(label);
      expect(ring.style.getPropertyValue('--msui-countdown')).toBe(ms);
      expect(pill.querySelector('[class*="band"]')).toBeNull();
      // paused by the same state as the timer (`data-held`), not by CSS's :hover (sticky after a touch)
      const rect = ring.querySelector('rect')!;
      const playState = () => getComputedStyle(rect).getPropertyValue('animation-play-state');
      expect(playState()).not.toBe('paused');
      hover(pill);
      expect(pill.hasAttribute('data-held')).toBe(true);
      expect(playState()).toBe('paused');
      pill.dispatchEvent(new Event('pointerleave'));
      expect(playState()).not.toBe('paused');
    }
    expect(held).toEqual([true, false]);
    removeSheet();
    // the toast's time held, then on from where it was
    vi.advanceTimersByTime(600);
    hover(line()!);
    vi.advanceTimersByTime(3000);
    flush();
    expect(line()).not.toBeNull();
    line()!.dispatchEvent(new Event('pointerleave'));
    vi.advanceTimersByTime(300);
    flush();
    expect(line()).not.toBeNull();
    vi.advanceTimersByTime(200);
    flush();
    expect(line()).toBeNull();
    // an error stays: no ring
    status.post('No entry 9XYZ', 'error', { actions: [{ label: 'Retry', run: () => {} }] });
    flush();
    expect(host.querySelector('[data-kind="error"] svg[class*="ring"]')).toBeNull();
  });

  it('a message’s time: about 3 s, longer for a long message or a costly step, at most three times the setting', () => {
    expect(new StatusModel().fadeMs).toBe(3000);
    expect(messageMs(3000, 'Body shown as Outline')).toBe(3000);
    expect(messageMs(3000, 'Loaded NOTES', true)).toBe(6000);
    expect(messageMs(3000, 'x'.repeat(100))).toBe(3000 + 40 * 40);
    expect(messageMs(3000, 'x'.repeat(400), true)).toBe(9000);
    const status = new StatusModel();
    expect(status.post('Loaded NOTES', 'success', { costly: true }).ms).toBe(6000);
    status.setFadeMs(2000);
    expect(status.post('Hidden', 'info').ms).toBe(2000);
    expect(status.post('Failed', 'error').ms).toBeUndefined();
  });

  it('a message’s own time (`ms`): past the cap, scaled by the setting; not an error’s; held and resumed; ignored unfit', () => {
    const status = new StatusModel();
    const offer = { ms: 20000, costly: true, actions: [{ label: 'Open', run: () => {} }] };
    const host = mount(() => <StatusLine status={status} />);
    const on = () => status.current.value?.text;
    // neither costly nor its length adds to it; the ring runs as long
    const long = 'x'.repeat(200);
    expect(status.post(long, 'info', offer).ms).toBe(20000);
    flush();
    expect(host.querySelector('svg[class*="ring"]')!.getAttribute('style')).toContain('20000ms');
    vi.advanceTimersByTime(19999);
    expect(on()).toBe(long);
    vi.advanceTimersByTime(1);
    expect(on()).toBeUndefined();
    // the person's setting twice the default: twice as long
    status.setFadeMs(6000);
    const scaled = status.post('A newer copy', 'info', offer);
    vi.advanceTimersByTime(30000);
    status.hold(scaled.id, true);
    vi.advanceTimersByTime(60000);
    status.hold(scaled.id, false);
    vi.advanceTimersByTime(9999);
    expect(on()).toBe('A newer copy');
    vi.advanceTimersByTime(1);
    expect(on()).toBeUndefined();
    status.setFadeMs(3000);
    // a newer message takes its place, with its own time
    status.post('A newer copy', 'info', offer);
    status.post('Saved', 'success');
    vi.advanceTimersByTime(3000);
    expect(on()).toBeUndefined();
    for (const ms of [0, -5, Number.NaN, Number.POSITIVE_INFINITY])
      expect(status.post('Saved', 'info', { ms }).ms).toBe(3000);
    // routine: an action alone gives no more time
    expect(status.post('Renamed', 'success', { actions: offer.actions }).ms).toBe(3000);
    expect(status.post('Failed', 'error', offer).ms).toBeUndefined();
    vi.advanceTimersByTime(100000);
    expect(on()).toBe('Failed');
    status.retire();
  });

  it('keeps an error until its ✕', () => {
    const status = new StatusModel();
    const host = mount(() => <StatusLine status={status} />);
    status.post('state could not load', 'error');
    vi.advanceTimersByTime(60_000);
    flush();
    const line = () => host.querySelector('[data-kind="error"]');
    expect(line()?.textContent).toContain('state could not load');
    (host.querySelector('button[aria-label="Dismiss"]') as HTMLButtonElement).click();
    expect(line()).toBeNull();
  });

  it('opens the log at the problems from an error, at everything from another message', () => {
    const status = new StatusModel();
    const opened = vi.fn();
    const host = mount(() => <StatusLine status={status} onOpenLog={opened} />);
    status.post('volume streaming failed', 'error');
    flush();
    (host.querySelector('button[data-tip="Show the problems in the log"]') as HTMLButtonElement).click();
    expect(opened).toHaveBeenCalledWith('error');
    expect(status.log.filter.value).toEqual({ kinds: ['warning', 'error'] });
    status.post('loaded s-106', 'info');
    flush();
    (host.querySelector('button[data-tip="Show the log"]') as HTMLButtonElement).click();
    expect(opened).toHaveBeenCalledTimes(2);
    expect(status.log.filter.value).toEqual({});
  });

  it('keeps each task pill while its task progresses: the spinner, the bar and Cancel stay', () => {
    const status = new StatusModel();
    const host = mount(() => <StatusLine status={status} />);
    const aborted: number[] = [];
    // As an app mirrors its tasks: every task a new object on every progress event.
    const tasks = (i: number) => [
      { id: '1', label: `Loading ${i}`, progress: i / 10, abort: () => aborted.push(i) },
      { id: '2', label: 'Computing' },
    ];
    status.setTasks(tasks(0));
    flush();
    // (the line grows upward: the first is at its foot)
    const pills = () => [...host.querySelectorAll('[data-task]')].reverse();
    const cancel = () => host.querySelectorAll<HTMLButtonElement>('button[aria-label^="Cancel"]:not([hidden])');
    const first = pills();
    const button = cancel()[0];
    expect(first).toHaveLength(2);
    expect(cancel()).toHaveLength(1);
    for (let i = 1; i <= 5; i++) {
      status.setTasks(tasks(i));
      flush();
    }
    expect(pills()).toEqual(first);
    expect(cancel()[0]).toBe(button);
    // Named after its task (two running tasks are told apart), following its label.
    expect(button.getAttribute('aria-label')).toBe('Cancel Loading 5');
    expect(host.textContent).toContain('Loading 5');
    const bar = first[0].querySelector('[role=progressbar]') as HTMLElement;
    expect(bar.getAttribute('aria-valuenow')).toBe('50');
    expect((bar.firstElementChild as HTMLElement).style.width).toBe('50%');
    expect((first[1].querySelector('[role=progressbar]') as HTMLElement).style.display).toBe('none');
    button.click();
    expect(aborted).toEqual([5]);
    status.setTasks([tasks(6)[1]]);
    flush();
    expect(cancel()).toHaveLength(0);
    expect(host.textContent).not.toContain('Loading');
  });
});

describe('a task’s progress in words', () => {
  it('its detail beside the label, else the share done; nothing while indeterminate; a spinner and a bar follow it', () => {
    const status = new StatusModel();
    status.setTasks([{ id: 'load', label: 'Download file', progress: 0.35, detail: '1.2 of 3.4 MB' }]);
    const host = mount(() => <StatusLine status={status} />);
    flush();
    const pill = host.querySelector<HTMLElement>('[data-task]')!;
    expect(pill.textContent).toContain('Download file');
    expect(pill.textContent).toContain('1.2 of 3.4 MB');
    expect(pill.querySelector('[role="progressbar"]')?.getAttribute('aria-valuenow')).toBe('35');
    status.setTasks([{ id: 'load', label: 'Download file', progress: 0.42 }]);
    flush();
    expect(pill.textContent).toContain('42 %');
    expect(pill.textContent).not.toContain('MB');
    status.setTasks([{ id: 'load', label: 'Download file', detail: '1.20 MB' }]);
    flush();
    expect(pill.textContent).toBe('Download file1.20 MB');
    expect(pill.querySelector<HTMLElement>('[role="progressbar"]')?.style.display).toBe('none');
    status.setTasks([{ id: 'load', label: 'Download file' }]);
    flush();
    expect(pill.textContent).toBe('Download file');
  });
});

describe('a pill’s parts and words', () => {
  it('a `listOnly` part is the list’s, not the pill’s; the words are their own element, never cut with the label', () => {
    const status = new StatusModel();
    status.setTasks([
      { id: 'load', label: 'Download file', progress: 0.5, detail: '12.0 of 18.0 MB' },
      { id: 'part', label: 'Update Tree', parent: 'load', progress: 0.5, listOnly: true },
    ]);
    const host = mount(() => <StatusLine status={status} />);
    flush();
    const pill = host.querySelector<HTMLElement>('[data-task]')!;
    expect(pill.textContent).toContain('12.0 of 18.0 MB');
    expect(pill.textContent).not.toContain('Update Tree');
    const words = [...pill.querySelectorAll('span')].find((e) => e.textContent === '12.0 of 18.0 MB')!;
    const text = [...pill.querySelectorAll('span')].find((e) => e.textContent === 'Download file')!;
    expect(words.className).not.toBe(text.className);
    expect(words.contains(text)).toBe(false);
    expect(status.parts('load').value).toBeUndefined();
    expect(status.taskTree.value.map((r) => r.id)).toEqual(['load', 'part']);
  });
});

describe('tasks with parts (status §1, §2)', () => {
  function tree() {
    const status = new StatusModel();
    const aborted: string[] = [];
    status.setTasks([
      { id: 'load', label: 'Loading archive', progress: 0.25, abort: () => aborted.push('load') },
      { id: 'dl', label: 'Downloading', parent: 'load', progress: 0.5 },
      { id: 'parse', label: 'Parsing', parent: 'load' },
      { id: 'other', label: 'Computing totals', abort: () => aborted.push('other') },
    ]);
    return { status, aborted };
  }

  it('the line shows a pill a root task, its parts in it, and its Cancel', () => {
    const { status, aborted } = tree();
    const host = mount(() => <StatusLine status={status} />);
    flush();
    const pills = [...host.querySelectorAll<HTMLElement>('[data-task]')].reverse();
    expect(pills).toHaveLength(2);
    expect(pills[0].textContent).toContain('Loading archive');
    expect(pills[0].textContent).toContain('Downloading 50 %');
    expect(pills[0].textContent).toContain('Parsing');
    // a part's progress follows its record, the pill stays
    status.setTasks([
      { id: 'load', label: 'Loading archive', progress: 0.5, abort: () => aborted.push('load') },
      { id: 'dl', label: 'Downloading', parent: 'load', progress: 1 },
      { id: 'parse', label: 'Parsing', parent: 'load', progress: 0.1 },
    ]);
    flush();
    const now = host.querySelector<HTMLElement>('[data-task]')!;
    expect(now).toBe(pills[0]);
    expect(now.textContent).toContain('Downloading 100 %');
    expect(now.textContent).toContain('Parsing 10 %');
    (now.querySelector('button[aria-label="Cancel Loading archive"]') as HTMLButtonElement).click();
    expect(aborted).toEqual(['load']);
  });

  it('the tasks view lists every task and its parts a level in; a part’s Cancel cancels its task', () => {
    const { status, aborted } = tree();
    expect(status.taskIds.value).toEqual(['load', 'other']);
    expect(status.parts('load').value).toEqual(['dl', 'parse']);
    expect(status.taskTree.value).toEqual([
      { id: 'load', level: 0 },
      { id: 'dl', level: 1 },
      { id: 'parse', level: 1 },
      { id: 'other', level: 0 },
    ]);
    const host = mount(() => <TaskList status={status} />);
    flush();
    const rows = [...host.querySelectorAll<HTMLElement>('[data-task-row]')];
    expect(rows.map((r) => r.getAttribute('data-task-row'))).toEqual(['load', 'dl', 'parse', 'other']);
    expect(rows[1].textContent).toContain('50 %');
    expect(rows[2].textContent).toContain('Running');
    (rows[2].querySelector('button[aria-label="Cancel Parsing"]') as HTMLButtonElement).click();
    (rows[3].querySelector('button[aria-label="Cancel Computing totals"]') as HTMLButtonElement).click();
    expect(aborted).toEqual(['load', 'other']);
    // a part's Cancel follows its task's abort: none above it, greyed; back, enabled
    // the part's record stays the same object: only its task's changes
    const part = { id: 'parse', label: 'Parsing', parent: 'load' };
    status.setTasks([{ id: 'load', label: 'Loading archive' }, part]);
    flush();
    const parse = () => host.querySelector<HTMLButtonElement>('button[aria-label="Cancel Parsing"]')!;
    expect(parse().disabled).toBe(true);
    status.setTasks([{ id: 'load', label: 'Loading archive', abort: () => aborted.push('again') }, part]);
    flush();
    expect(parse().disabled).toBe(false);
    status.setTasks([]);
    flush();
    expect(host.querySelectorAll('[data-task-row]')).toHaveLength(0);
    expect(host.textContent).toContain('Nothing is running.');
  });
});

describe('StatusLine actions (a failed command: status §1, §2)', () => {
  it('shows the detail muted after the text, and the actions as buttons between the body and the ✕', () => {
    const status = new StatusModel();
    const host = mount(() => <StatusLine status={status} onOpenLog={() => {}} />);
    status.post('No entry 9XYZ in the index.', 'error', {
      detail: 'Check the id, or try another source.',
      actions: [
        { label: 'Retry', run: () => {} },
        { label: 'Show', run: () => {} },
      ],
    });
    flush();
    const pill = host.querySelector('[data-kind="error"]')!;
    expect(pill.textContent).toContain('No entry 9XYZ in the index.');
    expect(pill.querySelector('[class*="detail"]')?.textContent).toBe('Check the id, or try another source.');
    // Focus order: the body (opens the log), the actions, the ✕; no button inside another.
    const buttons = [...pill.querySelectorAll('button')];
    expect(buttons.map((b) => b.getAttribute('aria-label') ?? b.textContent)).toEqual([
      'No entry 9XYZ in the index. Check the id, or try another source.',
      'Retry',
      'Show',
      'Dismiss',
    ]);
    expect(pill.querySelector('button button')).toBeNull();
    // The announcer says the message once, not the buttons.
    expect(said()).toEqual(['No entry 9XYZ in the index.']);
    status.retire();
  });

  it('a press runs the action and dismisses the message', () => {
    const status = new StatusModel();
    const retried = vi.fn();
    const host = mount(() => <StatusLine status={status} />);
    status.post('Could not stream the field', 'error', { actions: [{ label: 'Retry', run: retried }] });
    flush();
    const retry = [...host.querySelectorAll('button')].find((b) => b.textContent === 'Retry')!;
    retry.click();
    flush();
    expect(retried).toHaveBeenCalledTimes(1);
    expect(host.querySelector('[data-kind]')).toBeNull();
    expect(status.current.value).toBeUndefined();
  });

  it('a run that posts again keeps its new message (a Retry failing anew)', () => {
    const status = new StatusModel();
    const host = mount(() => <StatusLine status={status} />);
    const fail = (attempt: number) =>
      status.post(`Failed (attempt ${attempt})`, 'error', {
        actions: [{ label: 'Retry', run: () => fail(attempt + 1) }],
      });
    fail(1);
    flush();
    [...host.querySelectorAll('button')].find((b) => b.textContent === 'Retry')!.click();
    flush();
    expect(host.querySelector('[data-kind="error"]')?.textContent).toContain('Failed (attempt 2)');
  });

  it('a message with an action has a ✕ after its actions (a press elsewhere keeps it); a plain one has none', () => {
    const status = new StatusModel();
    const host = mount(() => <StatusLine status={status} onOpenLog={() => {}} />);
    status.post('Removed 3 items', 'success', { actions: [{ label: 'Undo', run: () => {} }] });
    flush();
    const pill = () => host.querySelector('[data-kind="success"]');
    const buttons = [...pill()!.querySelectorAll('button')];
    expect(buttons.map((b) => b.getAttribute('aria-label') ?? b.textContent).slice(1)).toEqual(['Undo', 'Dismiss']);
    // a click on its words opens the log, never dismisses it
    buttons[0].click();
    flush();
    expect(pill()).not.toBeNull();
    (pill()!.querySelector('button[aria-label="Dismiss"]') as HTMLButtonElement).click();
    flush();
    expect(pill()).toBeNull();
    expect(status.current.value).toBeUndefined();
    // a plain message: no ✕, it fades
    status.post('Saved', 'info');
    flush();
    expect(host.querySelector('[data-kind="info"]')).not.toBeNull();
    expect(host.querySelector('button[aria-label="Dismiss"]')).toBeNull();
    status.retire();
  });

  it("a keyboard ✕ keeps the focus: to the line's returnFocus, else its next focusable part, never the body", async () => {
    const status = new StatusModel();
    const canvas = document.createElement('div');
    canvas.tabIndex = -1;
    document.body.append(canvas);
    const host = mount(() => <StatusLine status={status} returnFocus={() => canvas} />);
    status.post('Export failed', 'error', { actions: [{ label: 'Retry', run: () => {} }] });
    flush();
    const x = host.querySelector('button[aria-label="Dismiss"]') as HTMLButtonElement;
    x.focus();
    x.click();
    flush();
    await Promise.resolve();
    expect(host.querySelector('[data-kind]')).toBeNull();
    expect(document.activeElement).toBe(canvas);
    // an action that dismisses the message keeps it too
    status.post('Removed 3 items', 'success', { actions: [{ label: 'Undo', run: () => {} }] });
    flush();
    const undo = [...host.querySelectorAll('button')].find((b) => b.textContent === 'Undo')!;
    undo.focus();
    undo.click();
    flush();
    await Promise.resolve();
    expect(document.activeElement).toBe(canvas);
    status.retire();
  });

  it("without returnFocus a ✕ gives the focus to the line's next part (a task's Cancel)", async () => {
    const status = new StatusModel();
    const host = mount(() => <StatusLine status={status} />);
    status.putTask({ id: 't', label: 'Loading the file', abort: () => {} });
    status.post('Export failed', 'error', { actions: [{ label: 'Retry', run: () => {} }] });
    flush();
    const x = host.querySelector('button[aria-label="Dismiss"]') as HTMLButtonElement;
    x.focus();
    x.click();
    flush();
    await Promise.resolve();
    expect(document.activeElement?.getAttribute('aria-label')).toBe('Cancel Loading the file');
    status.retire();
  });

  it("in a stage, by `stageCanvas`: the ✕ gives the focus to the stage's canvas box", async () => {
    const status = new StatusModel();
    const stage = new StageModel({ empty: false });
    const host = mount(() => (
      <Stage
        model={stage}
        canvas={<div />}
        canvasLabel="Stand-in view"
        status={<StatusLine status={status} returnFocus={stageCanvas} />}
      />
    ));
    status.post('Export failed', 'error', { actions: [{ label: 'Retry', run: () => {} }] });
    flush();
    const x = host.querySelector('button[aria-label="Dismiss"]') as HTMLButtonElement;
    x.focus();
    x.click();
    flush();
    await Promise.resolve();
    expect(document.activeElement).toBe(host.querySelector('[data-msui-stage-canvas]'));
    status.retire();
    stage.dispose();
  });

  it("a message replaced while its action has the focus (a Retry failing anew): the new message's action takes it", async () => {
    const status = new StatusModel();
    const canvas = document.createElement('div');
    canvas.tabIndex = -1;
    document.body.append(canvas);
    const host = mount(() => <StatusLine status={status} returnFocus={() => canvas} />);
    const fail = (attempt: number) =>
      status.post(`Failed (attempt ${attempt})`, 'error', {
        actions: [{ label: 'Retry', run: () => fail(attempt + 1) }],
      });
    fail(1);
    flush();
    const retry = () => [...host.querySelectorAll<HTMLElement>('button')].find((b) => b.textContent === 'Retry')!;
    const first = retry();
    first.focus();
    first.click();
    flush();
    await Promise.resolve();
    expect(host.querySelector('[data-kind="error"]')?.textContent).toContain('Failed (attempt 2)');
    expect(retry()).not.toBe(first);
    expect(document.activeElement).toBe(retry());
    status.retire();
  });

  it('a focus moved elsewhere before the message goes stays there', async () => {
    const status = new StatusModel();
    const canvas = document.createElement('div');
    canvas.tabIndex = -1;
    const other = document.createElement('button');
    document.body.append(canvas, other);
    const host = mount(() => <StatusLine status={status} returnFocus={() => canvas} />);
    status.post('Export failed', 'error', { actions: [{ label: 'Retry', run: () => {} }] });
    flush();
    (host.querySelector('button[aria-label="Dismiss"]') as HTMLButtonElement).focus();
    other.focus();
    status.dismiss(status.current.value!.id);
    flush();
    await Promise.resolve();
    expect(document.activeElement).toBe(other);
    status.retire();
  });

  it('an error with actions still stays until dismissed', () => {
    const status = new StatusModel();
    const host = mount(() => <StatusLine status={status} />);
    status.post('Export failed', 'error', { actions: [{ label: 'Retry', run: () => {} }] });
    vi.advanceTimersByTime(60_000);
    flush();
    expect(host.querySelector('[data-kind="error"]')).not.toBeNull();
    (host.querySelector('button[aria-label="Dismiss"]') as HTMLButtonElement).click();
    flush();
    expect(host.querySelector('[data-kind="error"]')).toBeNull();
  });

  it('runs an action from the keyboard: its button takes the focus and Enter presses it', () => {
    const status = new StatusModel();
    const run = vi.fn();
    const host = mount(() => <StatusLine status={status} />);
    status.post('Export failed', 'error', { actions: [{ label: 'Retry', run }] });
    flush();
    const retry = [...host.querySelectorAll('button')].find((b) => b.textContent === 'Retry')!;
    expect(retry.type).toBe('button');
    expect(retry.tabIndex).toBe(0);
    retry.focus();
    expect(document.activeElement).toBe(retry);
    // A native button: Enter and Space press it (jsdom does not synthesize the click, so the click stands in).
    retry.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 0 }));
    expect(run).toHaveBeenCalledTimes(1);
  });

  it('is accessible (axe): an error with its detail and actions', async () => {
    vi.useRealTimers();
    const status = new StatusModel();
    const host = mount(() => <StatusLine status={status} onOpenLog={() => {}} />);
    status.post('No entry 9XYZ in the index.', 'error', {
      detail: 'Check the id.',
      actions: [{ label: 'Retry', run: () => {} }],
    });
    flush();
    expect(await axeViolations(host)).toBe('');
    status.retire();
  });
});

describe('a message cut on the line (status §2, styles §10)', () => {
  /** The tip shown over the message's body, its text laid out `cut` or whole (jsdom lays nothing out). */
  const tipOf = (cut: boolean, onOpenLog?: () => void) => {
    const status = new StatusModel();
    const host = mount(() => (
      <div ref={(el: HTMLElement) => onCleanup(installTooltips(el))}>
        <StatusLine status={status} onOpenLog={onOpenLog} />
      </div>
    ));
    status.post('The archive has no such entry', 'error', { detail: 'Try its older id' });
    flush();
    const text = host.querySelector('[data-kind] [data-tip-part]')!;
    Object.defineProperty(text, 'scrollWidth', { value: 300 });
    Object.defineProperty(text, 'clientWidth', { value: cut ? 100 : 300 });
    hover(text);
    vi.advanceTimersByTime(1000);
    const tip = host.querySelector<HTMLElement>('[role="tooltip"]')!;
    return tip.hidden ? undefined : tip.textContent;
  };

  it('is whole in its tip, its detail too, then what a press does; uncut, what a press does alone', () => {
    const log = DefaultStatusLabels.showProblems;
    expect(tipOf(true, () => {})).toBe(`The archive has no such entry Try its older id · ${log}`);
    expect(tipOf(false, () => {})).toBe(log);
    // a message that is no button: its words while cut, else no tip
    expect(tipOf(true)).toBe('The archive has no such entry Try its older id');
    expect(tipOf(false)).toBeUndefined();
  });
});

describe('StatusLine labels', () => {
  it('takes its text from `labels` (the rest English): the log tips, the ✕, each task’s Cancel', () => {
    const status = new StatusModel();
    const host = mount(() => (
      <div>
        <StatusLine
          status={status}
          onOpenLog={() => {}}
          labels={{ showProblems: 'Probleme', dismiss: 'Schließen', cancel: (t) => `${t} abbrechen` }}
        />
      </div>
    ));
    status.post('Kaputt', 'error');
    status.setTasks([
      { id: '1', label: 'Laden', abort: () => {} },
      { id: '2', label: 'Rechnen', abort: () => {} },
    ]);
    flush();
    expect(host.querySelector('button[data-tip="Probleme"]')).not.toBeNull();
    expect(host.querySelector('button[aria-label="Schließen"]')).not.toBeNull();
    const cancels = [...host.querySelectorAll('[data-task] button')].map((b) => b.getAttribute('aria-label'));
    expect(cancels).toEqual(['Rechnen abbrechen', 'Laden abbrechen']);
    status.retire();
  });

  it('a pill on its own takes its ✕’s name from `labels`', () => {
    const host = mount(() => (
      <StatusPill icon={null} text="Fertig" onDismiss={() => {}} labels={{ dismiss: 'Ausblenden' }} />
    ));
    const x = host.querySelector('button')!;
    expect([x.getAttribute('aria-label'), x.getAttribute('data-tip')]).toEqual(['Ausblenden', 'Ausblenden']);
  });

  it('names each task’s Cancel after its task by default', () => {
    const status = new StatusModel();
    const host = mount(() => <StatusLine status={status} onOpenLog={() => {}} />);
    status.post('Broken', 'error');
    status.setTasks([{ id: '1', label: 'Loading', abort: () => {} }]);
    flush();
    expect(host.querySelector('button[data-tip="Show the problems in the log"]')).not.toBeNull();
    expect(host.querySelector('[data-task] button')?.getAttribute('aria-label')).toBe('Cancel Loading');
    status.retire();
  });
});

describe('StatusLine scopes (a line a pane, say)', () => {
  it('a scope’s line shows its messages; the line taking the rest shows the others, the tasks, and speaks', () => {
    const status = new StatusModel();
    const host = mount(() => (
      <div>
        <div data-line="b">
          <StatusLine status={status} scope={{ id: 'b' }} />
        </div>
        <div data-line="rest">
          <StatusLine status={status} scope={{ rest: true }} />
        </div>
      </div>
    ));
    const line = (id: string) => host.querySelector(`[data-line="${id}"]`)!;
    status.post('Camera reset: Stage B', 'info', { scope: 'b' });
    flush();
    expect(line('b').textContent).toContain('Camera reset: Stage B');
    expect(line('rest').querySelector('[data-kind]')).toBeNull();
    // said once, by the line taking the rest (a scope's message too: nothing said twice)
    expect(said()).toEqual(['Camera reset: Stage B']);
    status.post('Saved the session');
    flush();
    expect(line('b').querySelector('[data-kind]')).toBeNull();
    expect(line('rest').querySelector('[data-kind]')?.textContent).toContain('Saved the session');
    expect(said()).toEqual(['Saved the session']);
    // the tasks in the line taking the rest
    status.setTasks([{ id: '1', label: 'Loading' }]);
    flush();
    expect(line('rest').querySelector('[data-task]')).not.toBeNull();
    expect(line('b').querySelector('[data-task]')).toBeNull();
  });
});

describe('StatusLine, accessible', () => {
  it('is accessible (axe): a message, an error and a task', async () => {
    vi.useRealTimers();
    const status = new StatusModel();
    const host = mount(() => (
      <div>
        <StatusLine status={status} onOpenLog={() => {}} />
      </div>
    ));
    status.post('Loaded notes', 'success');
    status.post('No such file', 'error');
    status.setTasks([{ id: '1', label: 'Loading', progress: 0.4, abort: () => {} }]);
    flush();
    expect(await axeViolations(host)).toBe('');
  });
});

describe('default count words', () => {
  it('writes a count with the locale separators and the plural', () => {
    expect(DefaultStatusLabels.count(1)).toBe('1 item');
    expect(DefaultStatusLabels.count(24512)).toBe('24,512 items');
  });

  it('a press on a message opens its entry whole in the log; one shown only finds what logged it (log §3)', () => {
    const status = new StatusModel();
    const host = mount(() => <StatusLine status={status} onOpenLog={() => {}} />);
    const press = () => {
      flush();
      host.querySelector<HTMLButtonElement>('[data-kind] button')!.click();
      return status.log.reading.value?.id;
    };
    const m = status.post('Loaded notes');
    status.log.setQuery('something else');
    status.log.flush();
    expect(press()).toBe(m.id);
    expect(status.log.query.value).toBe('');
    const failed = status.log.write({ text: 'Could not load', kind: 'error', code: 'x' });
    status.post('Could not load', 'error', { log: false });
    expect(press()).toBe(failed.id);
    status.post('Cancelled', 'info', { log: false });
    expect(press()).toBeUndefined();
  });

  it('a message is one line whatever it holds; cut, its tip has it whole, by pointer and by keyboard', () => {
    const status = new StatusModel();
    const host = mount(() => (
      <>
        <StatusLine status={status} onOpenLog={() => {}} />
        <StatusLine status={status} />
      </>
    ));
    status.post('A long message', 'info', { detail: 'and what to do' });
    flush();
    const css = fs.readFileSync(path.resolve(import.meta.dirname, '../status-line.module.css'), 'utf8');
    expect(css).toMatch(/\.message \{[^}]*-webkit-line-clamp: 1;/);
    const [words, alone] = host.querySelectorAll<HTMLElement>('[data-kind] [data-tip-part]');
    const body = words.closest('button')!;
    expect(body.getAttribute('data-tip')).toBe('Show the log');
    const cut = (el: HTMLElement, by: number) => {
      Object.defineProperty(el, 'scrollHeight', { configurable: true, value: 16 + by });
      Object.defineProperty(el, 'clientHeight', { configurable: true, value: 16 });
      el.dispatchEvent(new PointerEvent('pointerover', { bubbles: true }));
    };
    cut(words, 16);
    expect(body.getAttribute('data-tip')).toBe('A long message and what to do · Show the log');
    // with no press the tip is the words alone, and none while they are whole
    cut(alone, 16);
    expect(alone.parentElement!.getAttribute('data-tip')).toBe('A long message and what to do');
    cut(alone, 0);
    expect(alone.parentElement!.hasAttribute('data-tip')).toBe(false);
    Object.defineProperty(words, 'scrollHeight', { configurable: true, value: 16 });
    body.focus();
    expect(body.getAttribute('data-tip')).toBe('Show the log');
  });

  it('a message from elsewhere: its line breaks and unseen characters gone, cut at 400; whole in the log', () => {
    const status = new StatusModel();
    const host = mount(() => <StatusLine status={status} onOpenLog={() => {}} />);
    const text = `Bad answer:\n\n<html>\u202e\n${'x '.repeat(5000)}`;
    status.post(text, 'error');
    flush();
    const shown = host.querySelector('[data-kind] [data-tip-part]')!.textContent!;
    expect(shown).toMatch(/^Bad answer: <html> x x .*…$/);
    expect(shown.length).toBeLessThanOrEqual(400);
    expect(status.log.latest(text)?.text).toBe(text);
  });

  it('a task’s pill is a button with `onTask`, told its id; its name does not change with its progress', async () => {
    const status = new StatusModel();
    const pressed: string[] = [];
    const host = mount(() => (
      <StatusLine status={status} onTask={(id, at) => pressed.push(`${id} ${at.dataset.task}`)} />
    ));
    const abort = () => pressed.push('cancelled');
    status.setTasks([{ id: 'load', label: 'Loading notes', progress: 0.1, abort }]);
    flush();
    const pill = host.querySelector<HTMLElement>('[data-task]')!;
    expect(pill.dataset.task).toBe('load');
    const [open, cancel] = pill.querySelectorAll('button');
    const names: (string | null)[] = [];
    for (let i = 1; i < 5; i++) {
      status.setTasks([{ id: 'load', label: 'Loading notes', progress: i / 10, abort }]);
      flush();
      names.push(open.getAttribute('aria-label'));
    }
    expect(new Set(names)).toEqual(new Set(['Loading notes']));
    expect(pill.textContent).toContain('40 %');
    // the bar is read as a part of its own: not inside the button
    const bar = pill.querySelector('[role="progressbar"]')!;
    expect(bar.getAttribute('aria-valuenow')).toBe('40');
    expect(open.contains(bar)).toBe(false);
    // by keyboard (its button), and anywhere on its body
    open.click();
    pill.querySelector<HTMLElement>('[data-tip-part]')!.click();
    cancel.click();
    expect(pressed).toEqual(['load load', 'load load', 'cancelled']);
    vi.useRealTimers();
    expect(await axeViolations(host)).toBe('');
  });

  describe('a task asked for in the list (`showTask`)', () => {
    // the line asks for the row and the way back; the app is only told
    const told: string[] = [];
    const both = () => {
      const status = new StatusModel();
      const host = mount(() => (
        <>
          <StatusLine
            status={status}
            onTask={(id) => told.push(id)}
            returnFocus={() => host.querySelector<HTMLElement>('[data-canvas]')}
          />
          <button type="button" data-canvas="" />
          <TaskList status={status} />
        </>
      ));
      status.setTasks([
        { id: 'a', label: 'Reading' },
        { id: 'b', label: 'Loading' },
      ]);
      flush();
      const open = (id: string) => host.querySelector<HTMLElement>(`[data-task="${id}"] button`)!;
      const row = (id: string) => host.querySelector<HTMLElement>(`[data-task-row="${id}"]`)!;
      const press = (id: string) => {
        open(id).focus();
        open(id).click();
        flush();
        vi.advanceTimersByTime(50);
      };
      return { status, host, open, row, press };
    };

    it('its row has the focus, again at each press; Escape gives it back to the pill', () => {
      const t = both();
      for (let i = 0; i < 2; i++) {
        t.press('b');
        expect(document.activeElement).toBe(t.row('b'));
        const e = new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true });
        document.activeElement!.dispatchEvent(e);
        expect(e.defaultPrevented).toBe(true);
        expect(document.activeElement).toBe(t.open('b'));
      }
      expect(t.status.asked.value).toBeUndefined();
    });

    it('the task ends: from its row the focus goes to another, from its pill to where the line gives it', async () => {
      const t = both();
      t.press('b');
      t.status.setTasks([{ id: 'a', label: 'Reading' }]);
      flush();
      await Promise.resolve();
      expect(document.activeElement).toBe(t.row('a'));
      t.open('a').focus();
      t.status.setTasks([]);
      flush();
      await Promise.resolve();
      expect(document.activeElement).toBe(t.host.querySelector('[data-canvas]'));
    });

    it('one that ended before a list came is forgotten', () => {
      const status = new StatusModel();
      status.setTasks([{ id: 'a', label: 'Reading' }]);
      status.showTask('a');
      status.setTasks([]);
      expect(status.asked.value).toBeUndefined();
    });
  });

  it('a pill’s ✕ stays through its task, its place until it ends', () => {
    const status = new StatusModel();
    const host = mount(() => <StatusLine status={status} />);
    const task = (id: string, label = id) => ({ id, label, abort: () => {} });
    const show = (...tasks: { id: string; label: string; abort?(): void }[]) => {
      status.setTasks(tasks);
      flush();
      // from the foot up, as the line grows
      const line = host.querySelector('[data-task]')?.parentElement;
      return [...(line?.children ?? [])].map((e) => e.getAttribute('data-task') ?? '').reverse();
    };
    expect(show(task('a'), task('b'), task('c'))).toEqual(['a', 'b', 'c']);
    expect(show(task('b'), task('c'))).toEqual(['', 'b', 'c']);
    expect(show(task('b'), task('c'), task('d'))).toEqual(['d', 'b', 'c']);
    expect(show(task('d'))).toEqual(['d']);
    expect(show()).toEqual([]);
    show(task('e', 'Loading'));
    const cancel = host.querySelector<HTMLButtonElement>('button[aria-label="Cancel Loading"]')!;
    cancel.focus();
    show({ id: 'e', label: 'Stopping…' });
    expect(cancel.hidden).toBe(false);
    expect(cancel.getAttribute('aria-disabled')).toBe('true');
    expect(cancel.getAttribute('aria-label')).toBe('Cancel Loading');
    expect(document.activeElement).toBe(cancel);
  });

  it('without `onTask` a pill is no button', () => {
    const status = new StatusModel();
    const host = mount(() => <StatusLine status={status} />);
    status.setTasks([{ id: 'load', label: 'Loading' }]);
    flush();
    expect(host.querySelector('[data-task] button:not([hidden])')).toBeNull();
  });
});
