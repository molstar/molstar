/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Pattern: States (README.md). Empty, loading, an error in place and a finished action as a toast, each in a panel
// whose controls stay where they are when the state changes (B9).

import { State } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Button } from '@molstar/ui/components/button/button';
import { Icon } from '@molstar/ui/components/icon/icon';
import { Loaded, SkeletonRows } from '@molstar/ui/components/skeleton/skeleton';
import { Show, onCleanup } from '@molstar/ui/dom';
import { ViewEmpty, ViewError, ViewFooter, ViewToolbar } from '@molstar/ui/components/view/blocks';
import { ViewRow } from '@molstar/ui/components/view/row';
import { StatusLine } from '@molstar/ui/status/status-line';
import { StatusModel } from '@molstar/ui/status/status-model';
import { Snapshots } from './data.js';
import { Docked, Page, Place, pattern, View } from './support.js';

const meta: Meta = { title: 'Viewer/Design/Patterns/States', parameters: { layout: 'fullscreen' } };
export default meta;
type Story = StoryObj;

const rules = [
  'styles §8.4, B9: empty says what goes here and how to get it: one muted line and its action, at the inset (ViewEmpty), not centred in a void.',
  'styles §5 (placeholders), B9: loading is a skeleton in place on the rows’ columns, after 300 ms; the content crossfades in its cell (Loaded); nothing moves when it arrives.',
  'styles §8.4, B9: an error is a line in the content in the danger color with a 12 px icon and what to do (ViewError, role alert) and its Retry; never a toast.',
  'B9: a finished action (Copy, Download) is said in the stage’s status line (StatusModel.post: it fades, is logged and spoken), never a row in the panel.',
  'B9: a state never moves the controls: the toolbar and the footer stay where they are while the content between them changes.',
  'styles §8.4: a view’s own action is in its ViewFooter, under the scroll, at the view’s width.',
];

/** Rows that load: the placeholder rows, then the list; Reload runs it again. */
function Loading(props: { ms: number }) {
  const data = new State<readonly string[] | undefined>(undefined);
  let timer: ReturnType<typeof setTimeout> | undefined;
  const load = () => {
    data.set(undefined);
    clearTimeout(timer);
    timer = setTimeout(() => data.set(Snapshots.map((s) => s.title)), props.ms);
  };
  load();
  onCleanup(() => clearTimeout(timer));
  return (
    <>
      <ViewToolbar label="Snapshots">
        <Button variant="ghost" size="sm" icon={<Icon name="refresh-cw" />} onClick={load}>
          Reload
        </Button>
      </ViewToolbar>
      <Loaded when={data} label="Loading the snapshots" placeholder={() => <SkeletonRows count={4} />}>
        {(list) => (
          <div>
            {list.map((t) => (
              <ViewRow icon="image" label={t} description="1CBS" />
            ))}
          </div>
        )}
      </Loaded>
    </>
  );
}

/** An error in place, with Retry: the line goes, the rows come, the toolbar stays. */
function Failing() {
  const state = new State<'error' | 'loading' | 'done'>('error');
  const retry = () => {
    state.set('loading');
    setTimeout(() => state.set('done'), 900);
  };
  return (
    <>
      <ViewToolbar label="Density">
        <Button variant="ghost" size="sm" icon={<Icon name="cloud" />}>
          Server
        </Button>
      </ViewToolbar>
      <Show when={state}>
        {(s) =>
          s === 'error' ? (
            <ViewError
              action={
                <Button size="xs" variant="ghost" icon={<Icon name="refresh-cw" />} onClick={retry}>
                  Retry
                </Button>
              }
            >
              The server did not answer (503).
            </ViewError>
          ) : (
            <Loaded
              when={s === 'done' ? true : undefined}
              label="Loading the density"
              placeholder={() => <SkeletonRows count={2} />}
            >
              {() => (
                <div>
                  <ViewRow icon="volume" label="2Fo-Fc" description="1.5 σ" />
                  <ViewRow icon="volume" label="Fo-Fc" description="±3 σ" />
                </div>
              )}
            </Loaded>
          )
        }
      </Show>
    </>
  );
}

/** Nothing yet: what goes here and how to get it, with its action. */
function Empty() {
  const taken = new State(false);
  return (
    <>
      <ViewToolbar label="Snapshots">
        <Button variant="ghost" size="sm" icon={<Icon name="camera" />} onClick={() => taken.set(true)}>
          Take
        </Button>
      </ViewToolbar>
      <Show
        when={taken}
        fallback={() => (
          <ViewEmpty
            action={
              <Button variant="primary" icon={<Icon name="camera" />} onClick={() => taken.set(true)}>
                Take a snapshot
              </Button>
            }
          >
            No snapshots yet. Take one to tell a story.
          </ViewEmpty>
        )}
      >
        {() => <ViewRow icon="image" label="1. Overview" description="1CBS" />}
      </Show>
    </>
  );
}

/** A card whose action finishes at once: the stage's status line says so (a toast), the card stays as it was. */
function Finished(props: { status: StatusModel }) {
  return (
    <>
      <ViewRow plain label="Size" description="1,280 × 960 px · PNG" />
      <ViewRow plain label="Background" description="Transparent" />
      <ViewFooter>
        <ActionFooter
          action={{
            label: 'Download',
            run: () => props.status.post('Downloaded 1cbs.png', 'success', { detail: '1,280 × 960 px' }),
          }}
          secondary={{ label: 'Copy', run: () => props.status.post('Copied the image', 'success') }}
        />
      </ViewFooter>
    </>
  );
}

/** The stage beside the card: the canvas's place with its status line at the bottom left. */
function StageWithStatus(props: { status: StatusModel }) {
  return (
    <div
      data-pattern-stage=""
      style="position: relative; width: 320px; height: 240px; background: var(--msui-surface-sunken); box-shadow: inset 0 0 0 1px var(--msui-line);"
    >
      <div style="position: absolute; left: var(--msui-space-3); bottom: var(--msui-space-3);">
        <StatusLine status={props.status} />
      </div>
    </div>
  );
}

export const AllStates: Story = {
  name: 'States',
  render: () =>
    pattern(() => (
      <Page rules={rules}>
        {() => {
          const status = new StatusModel();
          onCleanup(() => status.retire());
          status.post('Downloaded 1cbs.png', 'success', { detail: '1,280 × 960 px' });
          return (
            <>
              <Place label="Empty">
                <Docked height={240}>
                  <View title="Snapshots" view={() => <Empty />} />
                </Docked>
              </Place>
              <Place label="Loading (Reload plays it again)">
                <Docked height={240}>
                  <View title="Snapshots" view={() => <Loading ms={2500} />} />
                </Docked>
              </Place>
              <Place label="Error in place (Retry)">
                <Docked height={240}>
                  <View title="Density" kind="Streaming" view={() => <Failing />} />
                </Docked>
              </Place>
              <Place label="Finished: a toast on the stage">
                <div style="display: flex;">
                  <StageWithStatus status={status} />
                  <Docked height={240}>
                    <View title="Export" view={() => <Finished status={status} />} />
                  </Docked>
                </div>
              </Place>
            </>
          );
        }}
      </Page>
    )),
};
