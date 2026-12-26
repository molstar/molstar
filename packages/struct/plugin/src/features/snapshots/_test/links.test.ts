/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import type { SceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { sessionTestPlugin } from '../../../session/_test/fixture.js';
import { readLink, readLinkEvents, readOnLoad } from '../links.js';

// The descriptions' links (plugin › Markdown): one dialect, every link a command of the table, run as `link`.
describe('readLink over the link table', () => {
  it('reads every engine action into its events and commands', () => {
    const c = (href: string) => {
      const r = readLinkEvents(href);
      return r.kind === 'command' ? r.events : r;
    };
    expect(c('!apply-snapshot=site')).toEqual({ click: [{ id: 'snapshot.apply', args: { key: 'site' } }] });
    expect(c('!next-snapshot=1')).toEqual({ click: [{ id: 'snapshot.next', args: {} }] });
    expect(c('!next-snapshot=-1')).toEqual({ click: [{ id: 'snapshot.previous', args: {} }] });
    expect(c('!play-snapshots')).toEqual({ click: [{ id: 'snapshot.play', args: { restart: true } }] });
    expect(c('!stop-animation')).toEqual({ click: [{ id: 'snapshot.stop', args: {} }] });
    expect(c('!play-transition')).toEqual({ click: [{ id: 'snapshot.play-transition', args: {} }] });
    expect(c('!center-camera')).toEqual({ click: [{ id: 'camera.reset', args: {} }] });
    const target = { select: { combine: 'union', of: [{ node: 'lig' }, { node: 'pocket' }] } };
    expect(c('!focus-refs=lig,pocket')).toEqual({ click: [{ id: 'focus.set', args: { target } }] });
    expect(c('!highlight-refs=lig,pocket')).toEqual({
      enter: [{ id: 'highlight.set', args: { channel: 'link', target } }],
      leave: [{ id: 'highlight.clear', args: { channel: 'link' } }],
    });
    // both: a hover lights them, a press goes there
    expect(c('!highlight-refs=lig,pocket&focus-refs=lig,pocket')).toEqual({
      enter: [{ id: 'highlight.set', args: { channel: 'link', target } }],
      leave: [{ id: 'highlight.clear', args: { channel: 'link' } }],
      click: [{ id: 'focus.set', args: { target } }],
    });
    const q = { select: { query: 'resn HEM', language: 'pymol' } };
    expect(c('!query=resn%20HEM&lang=pymol&action=highlight,focus')).toEqual({
      enter: [{ id: 'highlight.set', args: { channel: 'link', target: q } }],
      leave: [{ id: 'highlight.clear', args: { channel: 'link' } }],
      click: [{ id: 'focus.set', args: { target: q, radius: 3 } }],
    });
    // the documented meaning: `action=highlight` (the default) lights on enter, and focuses on nothing
    expect(Object.keys(c('!query=x') as object)).toEqual(['enter', 'leave']);
    expect(c('!play-audio=a.mp3')).toEqual({ click: [{ id: 'audio.play', args: { src: 'a.mp3' } }] });
    // a link encoded whole (a story's `encodeURIComponent`): read as the engine reads it
    const url = 'https://example.org/a.mp3?x=1';
    expect(c(encodeURIComponent(`!play-audio=${url}`))).toEqual({ click: [{ id: 'audio.play', args: { src: url } }] });
    expect(c('!toggle-audio')).toEqual({ click: [{ id: 'audio.toggle', args: {} }] });
    expect(c('!pause-audio')).toEqual({ click: [{ id: 'audio.pause', args: {} }] });
    expect(c('!stop-audio')).toEqual({ click: [{ id: 'audio.stop', args: {} }] });
    expect(c('!dispose-audio')).toEqual({ click: [{ id: 'audio.close', args: {} }] });
    expect(c('!cmd=camera.frame&target=A%3A12-40')).toEqual({
      click: [{ id: 'camera.frame', args: { target: 'A:12-40' } }],
    });
  });

  it('#key, https: and http:, unknown keys and malformed escapes', () => {
    expect(readLink('#site')).toEqual({ kind: 'snapshot', key: 'site' });
    expect(readLink('https://example.org/x')).toEqual({ kind: 'web', url: 'https://example.org/x' });
    expect(readLink('http://doi.org/10.1/x')).toEqual({ kind: 'web', url: 'http://doi.org/10.1/x' });
    expect(readLink('!teleport=1')).toEqual({ kind: 'unknown', key: 'teleport' });
    expect(readLink('!focus-refs=%E0%A4%A')).toEqual({ kind: 'unknown', key: 'malformed' });
    expect(readLink('javascript:alert(1)')).toEqual({ kind: 'unknown', key: 'javascript' });
  });

  it('without the commands to judge by, a command link fails closed', () => {
    expect(readLink('!apply-snapshot=a')).toEqual({
      kind: 'blocked',
      command: 'snapshot.apply',
      reason: 'runs `snapshot.apply`: no commands to judge it by',
    });
    expect(readOnLoad({ 'apply-snapshot': 'a' })).toEqual([]);
  });
});

describe('links against a plugin: only safe commands run (EC-284)', () => {
  let p: SceneTestPlugin;
  beforeAll(async () => {
    p = await sessionTestPlugin();
  });
  afterAll(() => p.dispose());
  const ctx = () => ({ commands: p.plugin.commands, linkCommands: p.plugin.config.security.linkCommands });

  it('a snapshot’s on-load commands read through the same table, judged the same', () => {
    expect(readOnLoad({ 'apply-snapshot': 'a' }, ctx())).toEqual([{ id: 'snapshot.apply', args: { key: 'a' } }]);
    expect(readOnLoad({ teleport: 1 }, ctx())).toEqual([]);
    expect(readOnLoad({ cmd: 'nobody.has-it' }, ctx())).toEqual([]);
    // (without the Focus feature a place is the camera's)
    expect(readOnLoad({ 'focus-refs': 'lig' }, ctx()).map((c) => c.id)).toEqual(['camera.frame']);
  });

  it('a safe command is a command; an unsafe or missing one is blocked, naming it', () => {
    expect(readLink('!apply-snapshot=a', ctx()).kind).toBe('command');
    expect(readLink('!cmd=camera.frame', ctx()).kind).toBe('command');
    expect(readLink('!cmd=session.clear&confirm=true', ctx())).toEqual({
      kind: 'blocked',
      command: 'session.clear',
      reason: 'runs `session.clear`: not allowed from a description',
    });
    expect(readLink('!cmd=snapshot.remove&key=a', ctx()).kind).toBe('blocked');
    expect(readLink('!cmd=nothing.here', ctx())).toMatchObject({
      kind: 'blocked',
      reason: 'runs `nothing.here`: no such command',
    });
  });

  it('a link run as `link` is refused by the plugin for an unsafe command whatever reads it', async () => {
    const r = await p.plugin.commands.run('snapshot.clear', { confirm: true }, { origin: 'link' });
    expect(r.ok ? undefined : r.detail?.code).toBe('struct.security.link-refused');
    const ok = await p.plugin.commands.run('snapshot.stop', {}, { origin: 'link' });
    expect(ok.ok).toBe(true);
  });
});
