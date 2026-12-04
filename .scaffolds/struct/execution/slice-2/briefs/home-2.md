# Lane HOME-2: Home's wells as v5 and Prism have them

**Model**: strong. **Owner**: QA-FIDELITY's agent, resumed (you ran every Home action against v5's). **Base**:
`struct-viewer` (`git reset --hard struct-viewer` first, then `git log --oneline -1` shows the head commit your launch
names, or a later one; stop otherwise). Branch `struct/home-2`. Beside you: the lane named at launch.

**Why**: the author's look, 2026-11-26, at Home beside Prism's wells: "maybe the panel descriptions should be
right-aligned?"; "the 'data' help is missing padding (again!)" (the help under Download's Data sits full-bleed, past
the card's inset); "what the hell is that download panel? when you compare this to prism or even v5 ...." (our
"Download" well is `data.load-data`, pasted text or base64; v5's and Prism's Download is the `Download` transformer:
Url, Label, As Response, Decompress); "periodic box ui together with file imports doesn't make sense. how did that get
in?" (Load trajectory's Options show "Periodic box URL" with Source = File: slice-1's DATA lane put the box on the
trajectory load, HOME's well kept it, neither checked it against v5's LoadTrajectory per source).
[fixes.md](../fixes.md) Open.

**Read first**: v5's `packages/plugin/core/src/state/actions/` (LoadTrajectory per source, the `Download` transformer
and where v5 exposes it, DownloadFile), Prism's Home wells (their titles, descriptions, fields); the plugin's
`features/data-loads/` (`data.load-data`, `data.load-url`, `data.load-trajectory`), `load/`; the viewer's Home
(`views/home/`, `home-forms.ts`) and `home-fidelity`/`home-runs` tests; ui's params form help (the `?` toggle's
panel) and `Expandable`'s trailing description; QA-LAYOUT's check (`packages/struct/viewer/_layout/`).

**Items**, a commit at each, a test each that fails on the parent:

1. **Download is v5's Download**: the well named Download runs the `Download` transformer's params (Url, Label, As
   Response, Decompress, v5's defaults and example), through a command (added if missing); pasted data, if kept, is its
   own well with its own honest name ("Paste data"), or goes. Proof: `home-fidelity` against v5's params; `home-runs`
   on a recorded fetch.
2. **Each load's params per source, as v5**: Load trajectory's options follow the source (a file source takes files,
   a URL source URLs; the periodic box only where v5 has it, in the source's kind); the same sweep over every well's
   conditional params (a field that makes no sense for the chosen source is hidden). Proof: a table test per source
   from v5's definitions.
3. **The help's padding, a pattern**: the params help panel sits on the section's inset (L1), in ui, for every help;
   the layout check opens help toggles (`?`) and fails on this break (a fixture). Proof: the fixture fails on the
   parent; the check green.
4. **Descriptions right-aligned** in a well's header (the author's suggestion): decide with the layout rules (the
   title left, the description right and muted, ellipsis with its title, never under the chevron); applied in ui's
   `Expandable` for every well; the rule in visual-language and ui's styles spec. Proof: jsdom tests; the check.

5. **A fold restored open doesn't animate** (the author, 2026-11-26: "the 'download file' panel, when i keep it open
   change leave and go back to the home tab, it animates on open.... looks weird"): in ui's `Expandable` (and every
   fold), the open animation plays only on a person's toggle, never when a view mounts or restores a kept open state;
   the rule in ui's styles spec (motion). Proof: a jsdom test (no transition on mount open, one on a toggle), every
   fold using it.

**How**: v5 and Prism as the bar, run not tabled; headless first; commands for every action; the layout rules; nothing
new in the minimal spec; code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/home-2`. Touches the plugin's `features/data-loads/`, `load/`, the viewer's Home,
ui's params help and `Expandable`, the layout check, their tests and specs. Headers, hot files, stash, network, pane:
as every brief (never staged: the lockfile, manifests, configs, the work folder, `.v6/`, `packages/struct/TODO.md`;
never `git stash`; no network; no browser pane; leave nothing running).

**Checks**: as EXPORT's brief (`briefs/export.md` › Checks), `pnpm check:layout` alone at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system.

**Report** (under 400 words): commits; how the periodic box got there and what else the per-source sweep found; each
item with its proof; checks; the changelog text; what to look at in the pane.
