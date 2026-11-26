# Fold-back: what slice-2 taught (draft, for the author)

<!-- Started early (the author, 2026-11-26: "make sure to include the agent reuse rule in the foldback.md (maybe start
     it now?)"): lessons are added as they are learned, with their evidence; A, C, the self-check and the questions
     are written at the close. Nothing here is applied outside this folder before the author's line at the end. -->

Slice-2 builds Struct*'s viewer views on the stage-A foundations (PUBLIC, CMDS, FORMS, SHELL, ENGINE2), then stage B's
view lanes (HOME, SCENE, MENU, FIDELITY, SELECTION, HOVER, LOOKS, LAYERS), a quality pass (QA-LAYOUT, QA-FIDELITY)
called by the author mid-slice, and the rest. The first slice to run lanes against v5's fidelity, and the first to
reuse lane agents: the loop's cost became a design input (which agent, when, in what order, so its context is still
cached), not only the work's correctness.

Each proposed change is one item the author decides: "Proposed: … Why: … Where: …". Codes: **P** principles, **D** a
design, **S** a package `_spec`, **C** a check, **L** the next loop file (and `_method/`).

## A. What each gate, lane and use found, by kind

(At the close, from `findings.md` and `fixes.md`.)

## B. What this work taught

1. **Related work resumes the agent that built the area, while its cache is warm, back to back.** (L)
   - Proposed: a lane for an area someone built goes to that lane's agent, resumed with a new brief, a new worktree
     and branch, reset to the integration branch first, **only while warm**: its last turn within the cache's life
     (about an hour) or its context small. A cold owner with a large context gets a fresh agent briefed from the
     owner's records (its findings row, report, the files it touched): resending a long history uncached costs more
     than reading the few files a lane needs. To keep owners warm, the queue runs an owner's lanes back to back and an
     area's follow-ups right after it. A fresh agent also for an area nobody built or an owner too large to steer;
     reviews stay fresh. The state file keeps the owner map (area → agent, last active).
   - Why: the author, 2026-11-26, three steps: "we are not reusing subagent context effectively enough and rebuilding
     it too much. we should be able to reuse agent for related functionality to build stuff"; "preferably schedule
     related work after each other to keep the cache warm"; "reusing the agent lane prolly makes sense only if the
     cache is warm -- otherwise it could actually be worse on token usage". Before it, every stage-B lane began fresh
     and re-read what the lane before it had read (CLIPPING, MOVE, SUPERPOSE after SELECTION and LAYERS built the
     panel, `tool.set` and the picks list); after it, INTERACT resumed HOVER's agent hours cold, the case the third
     step rules out.
   - Where: `_method/loop.md` (lanes; the queue's order), `_method/state.md` (the owner map with last active);
     slice-2's `loop.md` › Lanes reuse their owner's context, Related work back to back (in force from 2026-11-26).
2. **Layout is checked in a browser; jsdom proves structure, not looks.** (C, L, D)
   - Proposed: a view's look items are proven by a layout check in a real browser over every story at two widths and
     both themes (clipped text, overflow, inset alignment, a lone wrapped segment), a gate at every merge; the layout
     rules written as rules in the visual-language design.
   - Why: the author's looks at the merged Selection panel ("broken UI on all (paddings, overflows, ...)", "show as
     also broken", "seems like we need better rules for these in general"); every lane's tests passed in jsdom, which
     has no layout.
   - Where: `_method/loop.md` (gates), the visual-language design; QA-LAYOUT's check.
3. **Fidelity is run, not tabled.** (C, L)
   - Proposed: a v5 action replaced is run from the new view with v5's defaults, the URL it builds compared with v5's
     own builder; a lane's "v5 → where now" table is a map, never the proof.
   - Why: Home's Download density lost v5's example id and was refused by the stories' security before any request
     (the author: "the download doesn't work afterwards", "seems like we have a lot of gaps in general"), behind a
     FIDELITY table that listed it reachable.
   - Where: `_method/loop.md` (gates); QA-FIDELITY's sweep.
4. **The orchestrator's look walks the core tasks, not the lane's gestures.** (L)
   - Proposed: at each merge the look runs the product's core tasks in the app with live data, beside the lane's
     stories.
   - Why: looks scoped to a lane's named gestures passed SELECTION while its other sections were broken.
   - Where: `_method/loop.md` (the look).
5. **A look bug is a shared pattern's.** (P, L)
   - Proposed: a layout or chrome bug is fixed once in the UI library's pattern and every view takes it; a brief
     names the pattern, not the view.
   - Why: the author, twice in one day ("a common pattern in the packages/ui and applied consistently", "again a
     'common' rule").
   - Where: principles (ui), `_method/brief.md`.
6. **A rebuilt view keeps the old one's details.** (P, D)
   - Proposed: a view that replaces a v5 control keeps every parameter, option, default and example reachable, and
     the more capable sibling (Prism's clipping and move) is the bar where one exists.
   - Why: the author: "we should not lose 'fidelity' of the details that already worked well in V5"; "clipping was
     also a lot more sophisticated in Prism"; "the move section also needs the same treatment".
   - Where: principles (ui), the design's view rules.
7. **Defaults allow; options restrict.** (D, S)
   - Proposed: a browser viewer reads any public host by default; restricting is an option a host sets; the private
     network and the server's reads stay strict.
   - Why: the author, 2026-11-26: "allow things by default, and leave options for people who care about these".
   - Where: the plugin's security spec.
8. **Nothing is left running.** (L)
   - Proposed: a server started for a look is stopped when the look is done, and a worktree's server before the
     worktree goes; one look server at a time, re-pointed rather than another started; at each merge, a sweep for
     stray dev servers and watchers (a lane's included). A tab of the author's left on a stopped server is the
     lesser cost.
   - Why: the author, 2026-11-26: "that's fine, stop it. the converse is we create too many processes in the
     background, which is even worse" (after the loader error a stopped LAYERS Storybook caused in the author's tab);
     the sweep found a Storybook from an old agent worktree running for four days.
   - Where: `_method/loop.md` (the look; the merge).

## C. The earlier fold-backs' rules, checked against this work

(At the close.)

## D. Not proposed

(At the close.)

## Self-check (§self-check), on the claim "these proposals make the loop truer to what was built"

(At the close.)

## Questions for the author left by this close

## Decided by the author
