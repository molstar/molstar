/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A story's frame around the real plugin: its canvas on the left, a panel on the right (the story's steps, or the
// scene's roots), the commands the plugin ran under it and the story's notes. The plugin is made once the stage is in
// the document (the canvas measures it) and disposed with the story. Its views read `plugin.models` and run commands
// through `plugin.commands`, never the engine (the story and its headless twin differ in ports only).

import { derive, State } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { Markdown } from '@molstar/ui/components/markdown/markdown';
import { headingRepeatsTitle } from '@molstar/ui/components/playback/stepper-model';
import { type Child, For, observeResize, onCleanup, Show } from '@molstar/ui/dom';
import { Docked } from './docked.js';
import { DesignNotes } from './mock-frame.js';
import { createRealPlugin, followLink, type RealPlugin, type RealPluginOptions } from './real-plugin.js';
import { StoryAudioBar } from './story-audio.js';

/** What a story does once its plugin is there: load, step, set up. A failure is shown on the stage. */
export type RealSetup = (real: RealPlugin, isGone: () => boolean) => Promise<void>;

export interface RealStageProps extends Omit<RealPluginOptions, 'stage'> {
  /** After the plugin is made and the canvas attached. */
  setup?: RealSetup;
  /** The right-hand panel. */
  panel?: (real: RealPlugin) => Child;
  /** The stage's bottom row, centered over the canvas. */
  chips?: (real: RealPlugin) => Child;
  /** The stage's top-left corner (the playback bar when it is not in the Story card). */
  lead?: (real: RealPlugin) => Child;
  notes?: readonly string[];
  height?: string;
  /** The frame's width under which the panel stacks under the canvas (px); none: always beside it. */
  stackBelowPx?: number;
}

/** The phone width the MolViewSpec stories stack at: the panel under the canvas, not 95 % of the row. */
export const StackBelowPx = 600;

/** The frame stacks its panel under the canvas when it is narrower than `belowPx` (none: never). */
export function isStacked(width: number, belowPx: number | undefined): boolean {
  return belowPx !== undefined && width > 0 && width < belowPx;
}

/** The bottom row's middle, as the stage's: clear of the edges, taking no pointer but its content's. */
const chips =
  'position: absolute; left: var(--msui-space-3); right: var(--msui-space-3); bottom: var(--msui-space-3); display: flex; justify-content: center; pointer-events: none; z-index: 1;';

/** The top left, as the stage's `lead`: 12 px in, never wider than the stage less its insets. */
const lead =
  'position: absolute; left: var(--msui-space-3); top: var(--msui-space-3); max-width: calc(100% - 2 * var(--msui-space-3)); display: grid; grid-template-columns: minmax(0, auto); justify-items: start; z-index: 1;';

const strip =
  'display: grid; gap: var(--msui-space-1); padding: var(--msui-space-3) var(--msui-space-4); border-top: 1px solid var(--msui-line); font-size: var(--msui-text-xs); line-height: var(--msui-leading-xs); color: var(--msui-text-muted); min-width: 0; overflow-wrap: anywhere;';

/** The commands the real plugin ran, newest last (its `events.command`): every action here is a command. */
export function RealRanStrip(props: { real: RealPlugin }) {
  return (
    <div style={strip} data-real="ran">
      <strong style="color: var(--msui-text);">Commands run</strong>
      <For each={props.real.surface.runs} by={(run) => run.seq} fallback={() => <span>None yet.</span>}>
        {(run) => (
          <code>
            {run.id} {JSON.stringify(run.args).slice(0, 120)} [{run.origin}] → {run.summary}
          </code>
        )}
      </For>
    </div>
  );
}

/** The frame: the stage fills the left, the panel the right, the strips below. The real plugin shows up when made. */
export function RealStage(props: RealStageProps) {
  const real = new State<RealPlugin | undefined>(undefined);
  const status = new State<{ kind: 'loading' | 'ready' | 'failed'; text: string }>({
    kind: 'loading',
    text: 'Creating the plugin…',
  });
  const stacked = new State(false);
  let made: RealPlugin | undefined;
  let gone = false;
  onCleanup(() => {
    gone = true;
    void made?.dispose();
  });

  const stage = (
    <div
      ref={(el: HTMLElement) => {
        // Mounted first (the canvas measures its stage), then made.
        queueMicrotask(async () => {
          try {
            const r = await createRealPlugin({ ...props, stage: el });
            if (gone) return void r.dispose();
            made = r;
            real.set(r);
            status.set({ kind: 'loading', text: 'Loading…' });
            // Never load into a plugin that is disposing: the setup's own steps check `gone` too (`isGone`).
            if (gone) return;
            await props.setup?.(r, () => gone);
            if (!gone) status.set({ kind: 'ready', text: '' });
          } catch (e) {
            console.error(e);
            if (!gone) status.set({ kind: 'failed', text: e instanceof Error ? e.message : String(e) });
          }
        });
      }}
      data-real="stage"
      style={derive(
        stacked,
        (s) =>
          `position: relative; min-width: 0; background: var(--msui-bg); ${s ? 'flex: none; height: 60vh; min-height: 280px;' : 'flex: 1;'}`,
      )}
    >
      <Show when={derive(status, (s) => s.kind !== 'ready')}>
        {() => (
          <div
            role="status"
            data-real="status"
            style="position: absolute; left: var(--msui-space-3); bottom: var(--msui-space-3); max-width: 80%; padding: var(--msui-space-2) var(--msui-space-3); background: var(--msui-surface); color: var(--msui-text); border: 1px solid var(--msui-line); border-radius: var(--msui-radius-md); font-size: var(--msui-text-xs);"
          >
            {derive(status, (s) => (s.kind === 'failed' ? `Failed: ${s.text}` : s.text))}
          </div>
        )}
      </Show>
      {props.chips ? (
        <Show when={real}>
          {(r) => (
            <div data-real="chips" style={chips}>
              <div style="display: flex; justify-content: center; max-width: 100%; pointer-events: auto;">
                {props.chips!(r)}
              </div>
            </div>
          )}
        </Show>
      ) : null}
      {props.lead ? (
        <Show when={real}>
          {(r) => (
            <div data-real="lead" style={lead}>
              {props.lead!(r)}
            </div>
          )}
        </Show>
      ) : null}
    </div>
  );

  return (
    <div style="display: grid; align-content: start;">
      <div
        data-real="frame"
        ref={(el: HTMLElement) => {
          if (props.stackBelowPx === undefined) return;
          const measure = (width: number) => stacked.set(isStacked(width, props.stackBelowPx));
          measure(el.clientWidth);
          observeResize(el, (entries) => measure(entries[0]?.contentRect.width ?? el.clientWidth));
        }}
        style={derive(
          stacked,
          (s) =>
            `display: flex; border-bottom: 1px solid var(--msui-line); ${s ? 'flex-direction: column;' : `height: ${props.height ?? '720px'}; overflow: hidden;`}`,
        )}
      >
        {stage}
        {props.panel ? (
          <div
            data-real="panel"
            style={derive(
              stacked,
              (s) =>
                `display: flex; flex: none; ${s ? 'width: 100%; height: 420px;' : 'width: 360px; max-width: 100%;'}`,
            )}
          >
            <Docked width="100%">
              <Show when={real} fallback={() => <span style="padding: var(--msui-space-3);">…</span>}>
                {(r) => props.panel!(r)}
              </Show>
            </Docked>
          </div>
        ) : null}
      </div>
      <Show when={real}>{(r) => <RealRanStrip real={r} />}</Show>
      {props.notes?.length ? <DesignNotes notes={props.notes} /> : null}
    </div>
  );
}

/**
 * The story's steps beside the canvas (the Story card's stand-in): the current step's title and its markdown, its step
 * row, a link `#key` to a step (`snapshot.apply`), a command link `!…` its commands (`followLink`: the plugin's link
 * table, origin `link`). The step row is `bar` (the playback bar, `inline`) where the bar is the card's; `null` none
 * (the bar is in the stage's corner); else Previous and Next (`snapshot.previous`, `snapshot.next`). Its footer: the
 * audio bar, while a link opened audio.
 */
export function StepsPanel(props: { real: RealPlugin; bar?: (() => Child) | null }) {
  const { plugin, surface } = props.real;
  const snaps = plugin.models.snapshots;
  const index = derive([snaps.steps, snaps.current], (steps, key) => steps.findIndex((s) => s.key === key));
  const step = derive([snaps.steps, index], (steps, i) => steps[i]);
  const press = (id: 'snapshot.previous' | 'snapshot.next') => () => void surface.commands.run(id, {});
  // what a link did not do, on the panel's status line: blocked, or a command that rejected (never unhandled)
  const linkStatus = new State('');
  const onLink = (href: string) => {
    linkStatus.set('');
    followLink(plugin, href)
      .then((r) => {
        if (r.kind === 'blocked') linkStatus.set(`The link ${href} is blocked: ${r.reason}`);
      })
      .catch((e: unknown) => linkStatus.set(`The link ${href} failed: ${e instanceof Error ? e.message : String(e)}`));
  };
  return (
    <div style="display: flex; flex-direction: column; min-height: 0; flex: 1;">
      {props.bar ? (
        <div
          data-real="step-row"
          style="padding: var(--msui-space-2) var(--msui-space-3); border-bottom: 1px solid var(--msui-line);"
        >
          {props.bar()}
        </div>
      ) : props.bar === null ? null : (
        <div style="display: flex; align-items: center; gap: var(--msui-space-2); padding: var(--msui-space-3); border-bottom: 1px solid var(--msui-line);">
          <Button
            size="sm"
            data-real="previous"
            disabled={derive(index, (i) => i <= 0)}
            onClick={press('snapshot.previous')}
          >
            Previous
          </Button>
          <Button
            size="sm"
            variant="primary"
            data-real="next"
            disabled={derive([snaps.steps, index], (steps, i) => i < 0 || i >= steps.length - 1)}
            onClick={press('snapshot.next')}
          >
            Next
          </Button>
          <span
            data-real="position"
            style="margin-left: auto; color: var(--msui-text-muted); font-size: var(--msui-text-xs);"
          >
            {derive([snaps.steps, index], (steps, i) => (steps.length ? `${i + 1} / ${steps.length}` : 'No steps'))}
          </span>
        </div>
      )}
      <Show when={derive(linkStatus, (t) => t !== '')}>
        {() => (
          <div
            role="status"
            data-real="link-status"
            style="padding: var(--msui-space-2) var(--msui-space-3); border-bottom: 1px solid var(--msui-line); color: var(--msui-text-muted); font-size: var(--msui-text-xs);"
          >
            {linkStatus}
          </div>
        )}
      </Show>
      <div data-real="step" style="flex: 1; min-height: 0; overflow: auto; padding: var(--msui-space-3);">
        <Show when={step} fallback={() => <span style="color: var(--msui-text-muted);">No step is shown.</span>}>
          {(s) => (
            <div>
              {/* a first heading that repeats the title: the title goes, the heading stays */}
              {headingRepeatsTitle(s.description, s.title) ? null : (
                <strong data-real="title" style="display: block; margin-bottom: var(--msui-space-2);">
                  {s.title || `#${s.key}`}
                </strong>
              )}
              {Markdown({ source: s.description, onLink })}
            </div>
          )}
        </Show>
      </div>
      <StoryAudioBar real={props.real} />
    </div>
  );
}
