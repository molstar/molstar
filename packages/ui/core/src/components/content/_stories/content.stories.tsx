/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Heading, Note, page, story, ThemePair } from '../../../_stories/support.js';
import { LoadOnce } from '../../../load-once.js';
import { SkeletonRows } from '../../skeleton/skeleton.js';
import { ViewRow } from '../../view/row.js';
import { type ContentState, contentLine } from '../content-state.js';
import { LazyPart } from '../lazy-part.js';
import { ViewContent } from '../view-content.js';

const meta: Meta = { title: 'Components/Content' };
export default meta;

const none = () => {};
const Cases: readonly ContentState<string>[] = [
  { state: 'off', offer: 'The map around the ligand, from the server.', action: { label: 'Turn on', run: none } },
  { state: 'loading', what: 'Fetching the map…', cancel: { label: 'Cancel', run: none } },
  { state: 'empty', why: 'No waters in this structure.', action: { label: 'Show ions', run: none } },
  { state: 'unavailable', why: 'the file has no unit cell' },
  { state: 'failed', message: 'No connection to the server.', retry: { label: 'Retry', run: none } },
  { state: 'ready', value: 'Three waters.' },
];

/** Each state (styles §8.6) as a row's line and as what its view shows under it. */
export const States: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Heading>A row's line, and its view</Heading>
        <ThemePair>
          {() =>
            Cases.map((c) => (
              <div class="msui-surface" style="width: 320px;">
                <ViewRow icon="layers" label={c.state} description={contentLine(c) ?? '3 waters'} />
                <ViewContent state={c}>{(v) => <ViewRow plain label={v} />}</ViewContent>
              </div>
            ))
          }
        </ThemePair>
        <Note>Loading with shapes in place of the words.</Note>
        <div class="msui-surface" style="width: 320px;">
          <ViewContent
            state={new State<ContentState<string>>({ state: 'loading' })}
            placeholder={() => <SkeletonRows />}
          >
            {() => null}
          </ViewContent>
        </div>
      </div>
    )),
};

/** A part whose code fails to load the first time: Retry works in its place, then the part is there. */
export const LazyPartRetried: StoryObj = {
  render: () =>
    story(() => {
      let asked = 0;
      const code = new LoadOnce(async () => {
        await new Promise((r) => setTimeout(r, 1200));
        if (!asked++) throw new Error('offline');
        return { words: 'Loaded.' };
      });
      return (
        <div style={page}>
          <div class="msui-surface" style="width: 320px;">
            <LazyPart code={code} what="The plot" placeholder={() => <SkeletonRows />}>
              {(m) => <ViewRow plain label={m.words} />}
            </LazyPart>
          </div>
        </div>
      );
    }),
};
