/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import type { StructMediaPlayer, StructMediaPort, StructMediaSource, StructMediaState } from '../../../engine/ports.js';
import type { StructPlugin, StructPluginInternals } from '../../../plugin.js';
import { testStructPlugin } from '../../../testing.js';
import { readLink } from '../../snapshots/links.js';
import { Snapshots } from '../../snapshots/index.js';
import { Audio } from '../index.js';

// The audio feature (plugin › Models › Audio): `audio.*` over a fake media port, the policy's reads, headless.

interface FakePlayer extends StructMediaPlayer {
  readonly source: StructMediaSource;
  /** With `deferred`: the pending `play()`s resolved (a browser's start that takes a while). */
  started(): void;
  readonly calls: string[];
  emit(state: StructMediaState): void;
  disposed: boolean;
}

/** A media port whose players record their calls; `refuse` makes `play` reject (a host's autoplay rule). */
function fakeMedia(options: { refuse?: string; named?: string; deferred?: boolean } = {}) {
  const players: FakePlayer[] = [];
  // the `play()` calls so far, and who waits for the nth (a test that acts while the port starts)
  let plays = 0;
  const waiting: { n: number; resolve: () => void }[] = [];
  const played = (n: number) =>
    new Promise<void>((resolve) => {
      if (plays >= n) resolve();
      else waiting.push({ n, resolve });
    });
  const port: StructMediaPort = {
    open(source) {
      const listeners = new Set<(s: StructMediaState) => void>();
      const calls: string[] = [];
      let pending: (() => void)[] = [];
      const p: FakePlayer = {
        source,
        calls,
        disposed: false,
        async play() {
          calls.push('play');
          plays++;
          for (const w of waiting.filter((x) => x.n <= plays)) {
            waiting.splice(waiting.indexOf(w), 1);
            w.resolve();
          }
          if (options.refuse)
            throw Object.assign(new Error(options.refuse), options.named ? { name: options.named } : {});
          if (options.deferred) await new Promise<void>((r) => pending.push(r));
        },
        started() {
          const all = pending;
          pending = [];
          for (const r of all) r();
        },
        pause: () => void calls.push('pause'),
        seek: (t) => void calls.push(`seek ${t}`),
        onState(l) {
          listeners.add(l);
          return () => listeners.delete(l);
        },
        dispose() {
          calls.push('dispose');
          p.disposed = true;
        },
        emit: (s) => {
          for (const l of listeners) l(s);
        },
      };
      players.push(p);
      return p;
    },
  };
  return { port, players, played };
}

const Mp3 = 'AudioMOM1_C.mp3';
const Mp3B = 'AudioMOM1_D.mp3';

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

async function make(media?: StructMediaPort, config?: Parameters<typeof testStructPlugin>[0]['config']) {
  plugin = await testStructPlugin({
    features: [Snapshots, Audio],
    fixtures: [`audio/${Mp3}`, `audio/${Mp3B}`],
    ...(media ? { media } : {}),
    ...(config ? { config } : {}),
  });
  return plugin;
}

/** Resolves once the audio's state is `state` (a run in flight reaches it after its lazy player loads). */
const until = (p: StructPlugin, state: string) =>
  new Promise<void>((resolve) => {
    const check = () => {
      if (p.models.audio.state.value !== state) return false;
      resolve();
      return true;
    };
    if (check()) return;
    const sub = p.models.audio.state.subscribe(() => {
      if (check()) sub.unsubscribe();
    });
  });

const snapshot = (p: StructPlugin) => {
  const a = p.models.audio;
  return { src: a.src.value, state: a.state.value, time: a.time.value, duration: a.duration.value };
};

describe('audio over a fake media port', () => {
  it('plays, pauses, resumes, stops and closes; the model follows each', async () => {
    const { port, players } = fakeMedia();
    const p = await make(port);
    expect(snapshot(p)).toEqual({ src: undefined, state: 'idle', time: 0, duration: 0 });

    const played = await p.api.audio.play({ src: `fixture:${Mp3}` });
    expect(played.ok).toBe(true);
    expect(players).toHaveLength(1);
    expect(players[0].source.name).toBe(`fixture:${Mp3}`);
    expect(players[0].source.bytes.length).toBe(72719);
    expect(snapshot(p)).toMatchObject({ src: `fixture:${Mp3}`, state: 'playing' });

    players[0].emit({ time: 1.5, duration: 9, ended: false });
    expect(snapshot(p)).toMatchObject({ time: 1.5, duration: 9, state: 'playing' });

    // the same source again: already playing, nothing read again
    const again = await p.api.audio.play({ src: `fixture:${Mp3}` });
    expect(again.ok && again.result.changed).toBe(false);
    expect(players).toHaveLength(1);

    expect((await p.api.audio.pause()).ok).toBe(true);
    expect(snapshot(p).state).toBe('paused');
    const twice = await p.api.audio.pause();
    expect(twice.ok && twice.result.changed).toBe(false);

    await p.api.audio.play({ src: `fixture:${Mp3}` });
    expect(snapshot(p).state).toBe('playing');
    expect(players).toHaveLength(1);

    await p.api.audio.stop();
    expect(snapshot(p)).toMatchObject({ state: 'idle', time: 0, src: `fixture:${Mp3}` });
    expect(players[0].calls).toEqual(['play', 'pause', 'play', 'pause', 'seek 0']);

    await p.api.audio.close();
    expect(snapshot(p)).toEqual({ src: undefined, state: 'idle', time: 0, duration: 0 });
    expect(players[0].disposed).toBe(true);
    const closed = await p.api.audio.close();
    expect(closed.ok && closed.result.changed).toBe(false);
  });

  it('another source replaces the one playing: one player at a time', async () => {
    const { port, players } = fakeMedia();
    const p = await make(port);
    await p.api.audio.play({ src: `fixture:${Mp3}` });
    await p.api.audio.play({ src: `fixture:${Mp3B}` });
    expect(players).toHaveLength(2);
    expect(players[0].disposed).toBe(true);
    expect(snapshot(p)).toMatchObject({ src: `fixture:${Mp3B}`, state: 'playing' });
    // a report from the replaced player changes nothing
    players[0].emit({ time: 3, duration: 5, ended: false });
    expect(snapshot(p).time).toBe(0);
  });

  it('toggle: with a src plays it, without one pauses and resumes, with nothing open fails', async () => {
    const { port, players } = fakeMedia();
    const p = await make(port);
    const nothing = await p.api.audio.toggle({});
    expect(nothing.ok).toBe(false);
    if (!nothing.ok) expect(nothing.detail?.code).toBe('struct.audio.no-source');

    await p.api.audio.toggle({ src: `fixture:${Mp3}` });
    expect(snapshot(p).state).toBe('playing');
    await p.api.audio.toggle({});
    expect(snapshot(p).state).toBe('paused');
    await p.api.audio.toggle({});
    expect(snapshot(p).state).toBe('playing');
    // the same src toggles too
    await p.api.audio.toggle({ src: `fixture:${Mp3}` });
    expect(snapshot(p).state).toBe('paused');
    expect(players).toHaveLength(1);
  });

  it('the end of the source: idle, at the start again', async () => {
    const { port, players } = fakeMedia();
    const p = await make(port);
    await p.api.audio.play({ src: `fixture:${Mp3}` });
    players[0].emit({ time: 9, duration: 9, ended: true });
    expect(snapshot(p)).toMatchObject({ state: 'idle', time: 0, duration: 9 });
    expect(players[0].calls.at(-1)).toBe('seek 0');
  });

  it('a host that refuses to play: failed, the bar says so', async () => {
    const { port } = fakeMedia({ refuse: 'play() needs a gesture' });
    const p = await make(port);
    const r = await p.api.audio.play({ src: `fixture:${Mp3}` });
    expect(r.ok).toBe(false);
    if (!r.ok) expect(r.detail?.code).toBe('struct.audio.failed');
    expect(snapshot(p).state).toBe('failed');
  });

  it("a player's error while playing: failed", async () => {
    const { port, players } = fakeMedia();
    const p = await make(port);
    await p.api.audio.play({ src: `fixture:${Mp3}` });
    players[0].emit({ time: 2, duration: 9, ended: false, error: 'decode' });
    expect(snapshot(p).state).toBe('failed');
  });

  it('a failing source and an unlisted host: refused through the policy as `file`, never opened', async () => {
    const { port, players } = fakeMedia();
    const p = await make(port);
    const missing = await p.api.audio.play({ src: 'fixture:no-such.mp3' });
    expect(missing.ok).toBe(false);
    expect(snapshot(p).state).toBe('failed');

    const remote = await p.api.audio.play({ src: 'https://audio.example.org/a.mp3' });
    expect(remote.ok).toBe(false);
    if (!remote.ok) expect(remote.detail?.code).toMatch(/^struct\.security\./);
    expect(p.issues.value.some((i) => i.code.startsWith('struct.security.'))).toBe(true);
    expect(players).toHaveLength(0);
    expect(snapshot(p).state).toBe('failed');
  });

  it('`config.markdown.maxAudioBytes` bounds the read', async () => {
    const { port, players } = fakeMedia();
    const p = await make(port, { markdown: { maxAudioBytes: 1000 } });
    const r = await p.api.audio.play({ src: `fixture:${Mp3}` });
    expect(r.ok).toBe(false);
    if (!r.ok) expect(r.detail?.code).toBe('struct.security.bound-exceeded');
    expect(players).toHaveLength(0);
  });

  it("an archive's entry: resolved by the engine's URI resolvers, never read through the policy", async () => {
    const { port, players } = fakeMedia();
    const p = (await make(port)) as StructPluginInternals;
    const md = p.host.engine.managers.markdownExtensions;
    md.registerUriResolver('test-archive', (_, uri) =>
      uri === 'narration.mp3' ? 'data:audio/mpeg;base64,AAEC' : undefined,
    );
    try {
      await p.api.audio.play({ src: 'narration.mp3' });
      expect(players[0].source).toEqual({
        name: 'narration.mp3',
        bytes: new Uint8Array([0, 1, 2]),
        type: 'audio/mpeg',
      });
    } finally {
      md.removeUriResolver('test-archive');
    }
  });

  it("a resolver's malformed data URI: `struct.audio.failed`, never a bare URIError", async () => {
    const { port, players } = fakeMedia();
    const p = (await make(port)) as StructPluginInternals;
    const md = p.host.engine.managers.markdownExtensions;
    md.registerUriResolver('test-bad', (_, uri) => (uri === 'bad.mp3' ? 'data:audio/mpeg,%E0%A4%A' : undefined));
    try {
      const r = await p.api.audio.play({ src: 'bad.mp3' });
      expect(r.ok).toBe(false);
      if (!r.ok) expect(r.detail?.code).toBe('struct.audio.failed');
      expect(players).toHaveLength(0);
      expect(snapshot(p).state).toBe('failed');
    } finally {
      md.removeUriResolver('test-bad');
    }
  });

  it('a pause while the source is read: opened paused', async () => {
    const { port, players } = fakeMedia();
    const p = await make(port);
    const playing = p.api.audio.play({ src: `fixture:${Mp3}` });
    await until(p, 'loading');
    await p.api.audio.pause();
    await playing;
    expect(snapshot(p).state).toBe('paused');
    expect(players[0].calls).toEqual([]);
  });

  it('`audio.open`: read and ready, paused; a press while it is read plays it once it is', async () => {
    const { port, players } = fakeMedia();
    const p = await make(port);
    expect((await p.api.audio.open({ src: `fixture:${Mp3}` })).ok).toBe(true);
    expect(snapshot(p)).toMatchObject({ state: 'paused', src: `fixture:${Mp3}` });
    expect(players[0].calls).toEqual([]);
    const again = await p.api.audio.open({ src: `fixture:${Mp3}` });
    expect(again.ok && again.result.changed).toBe(false);
    await p.api.audio.toggle({});
    expect(snapshot(p).state).toBe('playing');
    // ready is not `loading`: nothing is on its way that a pause would stop
    const states: string[] = [];
    const sub = p.models.audio.state.subscribe((s) => states.push(s));
    const opening = p.api.audio.open({ src: `fixture:${Mp3B}` });
    await until(p, 'paused');
    await p.api.audio.toggle({});
    await opening;
    expect(states.slice(-3)).toEqual(['paused', 'loading', 'playing']);
    sub.unsubscribe();
    expect(players[1].calls).toEqual(['play']);
  });

  it('a stop while the source is read: nothing opens', async () => {
    const { port, players } = fakeMedia();
    const p = await make(port);
    const playing = p.api.audio.play({ src: `fixture:${Mp3}` });
    await until(p, 'loading');
    await p.api.audio.stop();
    await playing;
    expect(players).toHaveLength(0);
    expect(snapshot(p)).toMatchObject({ state: 'idle', src: `fixture:${Mp3}` });
  });

  it('dispose closes the player', async () => {
    const { port, players } = fakeMedia();
    const p = await make(port);
    await p.api.audio.play({ src: `fixture:${Mp3}` });
    await p.dispose();
    plugin = undefined;
    expect(players[0].disposed).toBe(true);
  });

  it('the audio links run as `link`: every audio command is safe', async () => {
    const { port } = fakeMedia();
    const p = await make(port);
    const ctx = { commands: p.commands, linkCommands: p.config.security.linkCommands };
    for (const href of ['!play-audio=a.mp3', '!toggle-audio', '!pause-audio', '!stop-audio', '!dispose-audio'])
      expect(readLink(href, ctx).kind).toBe('command');
    const r = await p.commands.run('audio.play', { src: `fixture:${Mp3}` }, { origin: 'link' });
    expect(r.ok).toBe(true);
  });
});

describe("a pause or stop while the port starts playing (the browser's `play()` pending)", () => {
  /** A run that waits for the port's `play()`: started once the state is `loading` with a player open. */
  async function starting(media: ReturnType<typeof fakeMedia>, before?: (p: StructPlugin) => Promise<void>) {
    const p = await make(media.port);
    await before?.(p);
    const run = p.api.audio.play({ src: `fixture:${Mp3}` });
    await media.played(1);
    expect(snapshot(p).state).toBe('loading');
    return { p, run };
  }

  it('a double click (toggle, toggle): paused once the start resolves, never `playing`', async () => {
    const media = fakeMedia({ deferred: true });
    const { players } = media;
    const { p, run } = await starting(media);
    const second = await p.api.audio.toggle({});
    expect(second.ok && second.result.changed).toBe(true);
    players[0].started();
    await run;
    expect(snapshot(p).state).toBe('paused');
    expect(players[0].calls).toEqual(['play', 'pause']);
  });

  it('a stop mid-start (the stop-on-step behavior on a step shown): idle at the start', async () => {
    const media = fakeMedia({ deferred: true });
    const { players } = media;
    const { p, run } = await starting(media, async (q) => {
      for (const title of ['one', 'two']) await q.commands.run('snapshot.add', { title });
      await q.behaviors.setEnabled('audio.behavior.stop-on-step', true);
    });
    await p.api.snapshot.apply({ key: 'one' });
    // the behavior's `audio.stop` runs beside the step
    await until(p, 'idle');
    players[0].started();
    await run;
    expect(snapshot(p)).toMatchObject({ state: 'idle', time: 0, src: `fixture:${Mp3}` });
    expect(players[0].calls).toEqual(['play', 'pause', 'seek 0']);
  });

  it('resuming from paused: a pause before the start resolves keeps it paused', async () => {
    const media = fakeMedia({ deferred: true });
    const { players } = media;
    const { p, run } = await starting(media);
    players[0].started();
    await run;
    await p.api.audio.pause();
    const resume = p.api.audio.toggle({});
    await media.played(2);
    expect(snapshot(p).state).toBe('loading');
    await p.api.audio.pause();
    players[0].started();
    await resume;
    expect(snapshot(p).state).toBe('paused');
  });
});

describe('audio in a browser that plays no sound before a press', () => {
  it('is ready and paused, no failure; a press plays it', async () => {
    const options: { refuse?: string; named?: string } = { refuse: 'interact first', named: 'NotAllowedError' };
    const { port, players } = fakeMedia(options);
    const p = await make(port);
    const r = await p.api.audio.play({ src: `fixture:${Mp3}` });
    expect(r.ok && r.message).toMatch(/after a press/);
    expect(snapshot(p).state).toBe('paused');
    options.refuse = undefined;
    expect((await p.api.audio.toggle({})).ok).toBe(true);
    expect(snapshot(p).state).toBe('playing');
    expect(players).toHaveLength(1);
  });
});

describe('audio.seek', () => {
  it('moves the narration within its length, playing or paused; with none open it is refused', async () => {
    const { port, players } = fakeMedia();
    const p = await make(port);
    const none = await p.api.audio.seek({ time: 1 });
    expect(none.ok).toBe(false);
    if (!none.ok) expect(none.detail?.code).toBe('struct.audio.no-source');
    await p.api.audio.play({ src: `fixture:${Mp3}` });
    players[0].emit({ time: 0, duration: 9, ended: false });
    expect((await p.api.audio.seek({ time: 4 })).ok).toBe(true);
    expect(snapshot(p)).toMatchObject({ time: 4, state: 'playing' });
    await p.api.audio.pause();
    await p.api.audio.seek({ time: 99 });
    expect(snapshot(p)).toMatchObject({ time: 9, state: 'paused' });
    expect(players[0].calls).toEqual(['play', 'seek 4', 'pause', 'seek 9']);
  });
});

describe('audio headless', () => {
  it('no media port: every `audio.*` is unsupported, the model untouched', async () => {
    const p = await make();
    for (const run of [
      () => p.api.audio.play({ src: `fixture:${Mp3}` }),
      () => p.api.audio.toggle({}),
      () => p.api.audio.pause(),
      () => p.api.audio.stop(),
      () => p.api.audio.seek({ time: 1 }),
      () => p.api.audio.close(),
    ]) {
      const r = await run();
      expect(r.ok).toBe(false);
      if (!r.ok) expect(r.detail?.code ?? r.code).toBe('struct.audio.unsupported');
    }
    expect(snapshot(p)).toEqual({ src: undefined, state: 'idle', time: 0, duration: 0 });
  });
});

describe('audio.behavior.stop-on-step', () => {
  async function story() {
    const { port, players } = fakeMedia();
    const p = await make(port);
    for (const title of ['one', 'two']) await p.commands.run('snapshot.add', { title });
    await p.api.audio.play({ src: `fixture:${Mp3}` });
    return { p, players };
  }

  it('off by default: a step shown keeps the narration playing', async () => {
    const { p } = await story();
    expect(p.behaviors.enabled('audio.behavior.stop-on-step')).toBe(false);
    await p.api.snapshot.apply({ key: 'two' });
    await p.settle({ frames: false });
    expect(snapshot(p).state).toBe('playing');
  });

  it('on: an edit of the story while it plays (a step added, retaken, moved) stops nothing', async () => {
    const { p } = await story();
    await p.behaviors.setEnabled('audio.behavior.stop-on-step', true);
    await p.commands.run('snapshot.add', { title: 'three' });
    await p.commands.run('snapshot.retake', { key: 'three' });
    await p.commands.run('snapshot.move', { key: 'three', to: 0 });
    await p.settle({ frames: false });
    expect(snapshot(p).state).toBe('playing');
  });

  it('on: a step shown stops it, whichever path showed it', async () => {
    const { p, players } = await story();
    await p.behaviors.setEnabled('audio.behavior.stop-on-step', true);
    await p.api.snapshot.apply({ key: 'two' });
    await p.settle({ frames: false });
    expect(snapshot(p)).toMatchObject({ state: 'idle', src: `fixture:${Mp3}` });
    await p.api.audio.play({ src: `fixture:${Mp3}` });
    await (p as StructPluginInternals).host.engine.managers.snapshot.applyKey('one');
    await p.settle({ frames: false });
    expect(snapshot(p).state).toBe('idle');
    expect(players).toHaveLength(1);
  });
});
