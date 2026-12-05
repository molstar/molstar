# Lane SECSTORE: the read policy, bounds, plain text; the stores and preferences

**Model**: strong (the plugin's untrusted-input boundary). **Base**: `struct-viewer` (`git reset --hard struct-viewer`
first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop otherwise). Branch
`struct/secstore`. Beside CORE and SCENE; your merge waits for CORE's (you register through its spec).

**Why**: stage A ([plan](../plan.md)); every load, link and session open reads through this
([security.md](../../../design/security.md); [persistence.md](../../../design/persistence.md), models). Rows F-SEC-\*,
F-STORE-1…3, 5…7, F-SET-1…3, plugin part ([slicing.md](../../foundations/slicing.md), slice-1).

**Read first**: security.md whole (its reads that bypass the asset manager, from slice-0's spike); persistence.md
(The port and the default implementation, The stores, Failures, Privacy, Commands); `@molstar/core`'s
`util/assets-policy` and `data/archive` (slice-0's CORE-POLICY) and their spec; the code mocks
`code/api/{security,persistence}.ts`.

**Items**, a commit at each:

1. **The read policy** over `@molstar/core/util/assets-policy`: every read has an origin; `check(location, origin)`
   answers before a press without reading; ENGINE's assets port wrapped. Proof: `security/_test/policy.test.ts`.
2. **Bounds** on everything a file sizes, through `@molstar/core/data/archive`'s limits; refusals coded. Proof: tests
   naming each bound.
3. **Text from data is plain text**; redaction; safe links (`config.security.linkCommands`, the commands' `safe` flag).
   Proof: tests, EC ids from security.md in titles.
4. **The unknown-hosts prompt's model** (headless: a pending request a host answers). Proof: a test.
5. **The stores on memory storage**: preferences, sessions kept, the keyed namespace (`options.persistKey`), failures
   tolerated; `settings.*` commands, never undone (F-SET-1…3). Proof: `persistence/_test/stores.test.ts`.
6. **Spec sections**: security's and persistence's rows in the plugin `_spec`. Proof: the sections.

**How**: host neutral (storage and network are ports; the browser adapter is slice-2's); reuse core's policy, never a
copy; probes for typed commands; every bound a configuration item.

**Where**: a worktree on `struct/secstore`. Touches `src/security/`, `src/persistence/`,
`src/features/{security,settings}/`. Hot files never touched; `spec.ts` lines in your report. Never touch the network.

**Checks**: `pnpm test:unit packages/struct/plugin`; `npx tsc -b`; `pnpm lint`; `pnpm format:check`;
`node packages/struct/_measure/sizes.mjs`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused.

**Report** (under 500 words): commits; each item with its proof; checks; `spec.ts` lines; the bypassing reads each
lane must route (for the plan's later briefs); drift and followups.
