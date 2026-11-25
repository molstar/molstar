# foundations: the designs of the Struct\* viewer (2026-11-24 to 2026-11-25)

## Asked

- Start Struct\*: a headless plugin, its default UI, the app; "the whole plugin should work headlessly with UI being a
  thin layer"; command-driven; MolViewSpec and SeqViewSpec; parity with the current viewer's features as invariants
  (2026-11-24).
- The UX principles before more mocks; the mocks under `Struct*/Viewer/Design/Mocks`, `@molstar/ui` only; "you know all
  these UX rules, so you should apply them" (2026-11-24, 2026-11-25).
- A tree component in `@molstar/ui`; actions on hover, states always; errors in the notification area; panels docked on
  the right; no duplicate information; a quick section of the controls used most, the full form below.
- Two extension mocks "to get the basic pattern" (Model Archive and AlphaFold DB's PAE, the command language), then
  "promote the designs and write the slice plans" (2026-11-25).
- The code mocks on the designs; particles, missing from the mocks; label lines with inline HTML and Markdown; v5's
  `runTask`; slices batched more effectively.

## Decided

- Review 1's A1–A5, as recommended (2026-11-24): the engine's state tree the truth for `data`; rxjs moved off after the
  replaced viewer; docked panels, cards in the panel's place, the stage pane; a selection history.
- Gate 0: "ok, go as recommended and we amend as needed once this actually runs. when in doubt, generally go with
  "configurable" route." (2026-11-25): 115 items, the drafts amended and promoted into `design/`.
- The mocks are outside the module-size bound: "we don't need to split mocks."
- A label line says its format (`text`, `html` through an allowlist parser, `markdown`): interaction.md.
- `plugin.runTask` in two forms (a core `Task`, an async function): reporting.md, plugin-context.md.
- Particles designed as recommended (eight questions): views, scene-model, formats, features, edge cases; a snapshot
  keeps each trajectory's and particle list's frame: session.md.
- The slicing plan batched by layer (five slices), three lanes at once (the author: "Three at once").
- The fold-back merged whole: "Merge all".

## Delivered

| Lane | What | Commits | Verified by |
|---|---|---|---|
| drafts and review 1 | 24 drafts, the review's decisions applied | `bb794791a`, `dd32059f4` | the scaffold's checks |
| mocks, batch 1 and 2 | the storybook package, 15 view mocks, the visual language page | `9387ffb25`, `424e432bb` | the alignment sweep, the author's play |
| patterns and the review | 8 pattern pages, the 10-step checklist, the sweep | `424e432bb`, `c2bf076f3` | the sweep empty over every mock and pattern |
| `@molstar/ui` round | tree, status actions, color tile and picker, row sizes and content, docked rhythm, multi-line toolbar field | `f67d78feb`, `ccefac8d2`, `023a1c836` | the ui tests, the styles check |
| extension mocks | Model Archive (PAE, confidence), Command language (Console) | `1d01ce3f2`, `870ae089e` | the sweep in light and dark, the author's play |
| Gate 0 | the sheet, the four amend lanes, the code mocks, the promotion | `7f2f01782`, `3affbcac4`, `fc304f8a2`, `bfebd54eb`, `7c0bd5ca2` | `tsc` over the code mocks, every scaffold check |
| after the gate | label formats, `runTask`, particles, the slicing plan | `942736971`, `7654f9ab2`, `6ea44f505`, `59329f594`, `7394b9459`, `f8f6d0ec9` | `tsc`, the sweep, the scaffold's checks |

## Learned

The fold-back's seven lessons, merged: patterns before view mocks; code mocks compile before a design gate; a remark on
a mock becomes a rule and a check; one gate sheet; lanes never stage on a shared checkout; promotion as a checked step;
configurable when in doubt. They are in the instance's Adaptations, `_method/loop.md` (Lanes at once, Gates: a design
gate) and the plan template.

## Left open

- The names the code mocks invented (`TargetInput`, `CommandManagerRun`, `PlaceContext`, `SceneComponent`,
  `ManualClock`, …): reviewed at slice-0's gate.
- The other extensions' mocks and the "Extension places" mock: built from the pattern in slice-3 and slice-2's PLACES
  lane.
- packages.md's slice column still names the old slices: rewritten at slice-0's close.
- `visual-language.stories.tsx` past the module-size bound (1,286 lines): split or kept with a reason.
- The dark theme's stage canvas in the mocks stays white.
- The next work: `slice-0` (the spike and the API freeze), from the slicing plan.

## Self-check

The work added instance rules. Claim: the rules make the next works truer to what is built. Integrated: measurement and
the compiler for the mechanical, the author's play at every gate for the rest. Carried as a standing tension: the
author's use is the only source of missing designs (particles, `runTask`, label formats were found that way).
