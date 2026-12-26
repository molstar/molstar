/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { createSecurity } from '../../features/security/index.js';
import { SecurityConfigDefaults } from '../config.js';
import { describeHosts, HostsPromptModel, unconfirmedHosts } from '../hosts-prompt.js';
import { appSecurityDefaults, readPolicy } from '../policy.js';

// The unknown-hosts prompt's model, headless: a pending request a host answers (F-SEC-2, EC-282).

const app = appSecurityDefaults();
const listed = readPolicy({ ...app, file: { ...app.file, hosts: ['files.rcsb.org'] } });

/** The model with somebody to ask: what draws its request follows it. */
const asked = (m: HostsPromptModel) => {
  m.pending.subscribe(() => {});
  return m;
};

const locations = [
  { location: 'https://files.rcsb.org/1cbs.cif', what: 'structure' },
  { location: 'https://models.example.org/a.cif', what: 'structure' },
  { location: 'https://models.example.org/b.cif', what: 'structure' },
  { location: 'https://maps.example.org/emd.map', what: 'volume' },
  { location: 'https://localhost/x.cif', what: 'structure' },
];

describe('F-SEC-2: the hosts a file names', () => {
  it('EC-282: hosts outside the list, grouped with what each serves; listed hosts and the private network (refused) are not asked', () => {
    const hosts = unconfirmedHosts(locations, (l, s) => listed.judge(l, s));
    expect(hosts).toEqual([
      { host: 'models.example.org', reads: [{ what: 'structure', count: 2 }] },
      { host: 'maps.example.org', reads: [{ what: 'volume', count: 1 }] },
    ]);
    expect(describeHosts(hosts)).toBe('models.example.org: 2 structures; maps.example.org: 1 volume');
  });

  it('with any host allowed (the app default) there is nothing to ask', () => {
    expect(unconfirmedHosts(locations, (l, s) => readPolicy(app).judge(l, s))).toEqual([]);
  });
});

describe('F-SEC-2: the prompt model', () => {
  const hosts = [{ host: 'models.example.org', reads: [{ what: 'structure', count: 2 }] }];

  it('EC-282: asks once for the whole file; Allow once allows its hosts for this open', async () => {
    const m = asked(new HostsPromptModel());
    const answer = m.ask(hosts, { file: 'https://example.org/s.molx' });
    const pending = m.pending.value!;
    expect(pending).toMatchObject({ file: 'https://example.org/s.molx', summary: 'models.example.org: 2 structures' });
    expect(m.answer(pending.id, 'allow')).toBe(true);
    expect(await answer).toEqual({ allowed: new Set(['models.example.org']) });
    expect(m.pending.value).toBeUndefined();
    const allowed = (await answer) as { allowed: ReadonlySet<string> };
    expect(
      listed.judge('https://models.example.org/a.cif', { origin: 'file', allowedHosts: allowed.allowed }).allowed,
    ).toBe(true);
  });

  it('EC-282: Cancel opens nothing', async () => {
    const m = asked(new HostsPromptModel());
    const answer = m.ask(hosts);
    m.answer(m.pending.value!.id, 'cancel');
    expect(await answer).toEqual({ cancelled: true });
  });

  it('requests wait in order; a stale answer does nothing', async () => {
    const m = asked(new HostsPromptModel());
    const a = m.ask(hosts, { file: 'a' });
    const b = m.ask(hosts, { file: 'b' });
    expect(m.pending.value?.file).toBe('a');
    const first = m.pending.value!.id;
    m.answer(first, 'cancel');
    expect(m.answer(first, 'allow')).toBe(false);
    expect(m.pending.value?.file).toBe('b');
    m.answer(m.pending.value!.id, 'allow');
    expect(await a).toEqual({ cancelled: true });
    expect(await b).toMatchObject({ allowed: expect.any(Set) });
  });

  it('a settled request lets go of its signal listener', async () => {
    const m = asked(new HostsPromptModel());
    const ac = new AbortController();
    let listeners = 0;
    const add = ac.signal.addEventListener.bind(ac.signal);
    const remove = ac.signal.removeEventListener.bind(ac.signal);
    ac.signal.addEventListener = ((...x: Parameters<typeof add>) => (listeners++, add(...x))) as typeof add;
    ac.signal.removeEventListener = ((...x: Parameters<typeof remove>) => (listeners--, remove(...x))) as typeof remove;
    const answer = m.ask(hosts, { signal: ac.signal });
    expect(listeners).toBe(1);
    m.answer(m.pending.value!.id, 'allow');
    await answer;
    expect(listeners).toBe(0);
  });

  it('nothing to ask resolves at once; an aborted open and disposal cancel', async () => {
    const m = asked(new HostsPromptModel());
    expect(await m.ask([])).toEqual({ allowed: new Set() });
    const ac = new AbortController();
    const a = m.ask(hosts, { signal: ac.signal });
    ac.abort();
    expect(await a).toEqual({ cancelled: true });
    const b = m.ask(hosts);
    m.dispose();
    expect(await b).toEqual({ cancelled: true });
    expect(m.pending.value).toBeUndefined();
  });
});

describe('F-SEC-2: with nobody to ask', () => {
  const hosts = [{ host: 'models.example.org', reads: [{ what: 'structure', count: 2 }] }];

  it('the answer is no, at once; no too for what waits as the last prompt goes', async () => {
    const m = new HostsPromptModel();
    expect(await m.ask(hosts)).toEqual({ cancelled: true, unasked: true });
    const prompts = [m.pending.subscribe(() => {}), m.pending.subscribe(() => {})];
    const waits = m.ask(hosts);
    prompts[0].unsubscribe();
    m.left();
    expect(m.pending.value).toBeDefined();
    prompts[1].unsubscribe();
    m.left();
    expect(await waits).toEqual({ cancelled: true, unasked: true });
    expect(m.pending.value).toBeUndefined();
  });

  it('who asked in its own way stops: a prompt on the screen takes it over, else it is answered no', async () => {
    const m = new HostsPromptModel();
    let visible = true;
    m.drawn(() => visible);
    const shown = vi.fn();
    m.shown.listen(shown);
    const stop = m.pending.listen(() => {});
    const over = m.ask(hosts);
    expect(shown).toHaveBeenCalledTimes(1);
    stop();
    await vi.waitFor(() => expect(shown).toHaveBeenCalledTimes(2));
    m.answer(m.shown.value!.id, 'allow');
    expect(await over).toMatchObject({ allowed: expect.any(Set) });
    // one that follows it in its place, and an answer given as it stopped, come first
    visible = false;
    const first = m.pending.subscribe(() => {});
    const waits = m.ask(hosts);
    first.unsubscribe();
    const next = m.pending.subscribe(() => {});
    await new Promise((r) => setTimeout(r, 5));
    expect(m.pending.value).toBeDefined();
    next.unsubscribe();
    expect(await waits).toEqual({ cancelled: true, unasked: true });
  });

  it('it names the hosts and the option that allows them', async () => {
    const config = SecurityConfigDefaults().security;
    const part = createSecurity({
      config: { ...config, host: 'app', app: { ...app, file: { ...app.file, hosts: ['files.rcsb.org'] } } },
    });
    await expect(part.fileScope(locations)).rejects.toMatchObject({
      code: 'struct.security.host-unconfirmed',
      message:
        'Nothing opened: the file reads from models.example.org, maps.example.org, and nobody is here to ask (allowed by listing models.example.org, maps.example.org in config.security.app.file.hosts, or ' +
        "config.security.app.file.hosts: 'any', or config.security.app.file.unknownHosts: 'allow')",
    });
    part.dispose();
  });
});

describe('F-SEC-2: an open asks before anything changes', () => {
  it('EC-282: fileScope asks once for the file hosts and returns the scope its reads run in', async () => {
    const config = SecurityConfigDefaults().security;
    const part = createSecurity({
      config: { ...config, host: 'app', app: { ...app, file: { ...app.file, hosts: ['files.rcsb.org'] } } },
    });
    asked(part.hostsPrompt);
    const scope = part.fileScope(locations, { file: 'https://example.org/s.molx?sig=1' });
    const pending = part.hostsPrompt.pending.value!;
    expect(pending.file).toBe('https://example.org/s.molx?…');
    part.hostsPrompt.answer(pending.id, 'allow');
    const s = await scope;
    expect(s).toEqual({ origin: 'file', allowedHosts: new Set(['models.example.org', 'maps.example.org']) });
    expect(part.wrap({} as never).forScope({ origin: 'file' })).toBeDefined();
    part.dispose();
  });
});
