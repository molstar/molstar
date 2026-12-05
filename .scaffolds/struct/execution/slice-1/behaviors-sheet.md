# Behaviors: the decision sheet

**Answered** (the author, 2026-11-25): "As recommended".

The BEHAVIORS design (the behaviors drift note (resolved: composition.md, Behaviors)) and its strong review. The review's two blocking issues
and its should-fix items follow from the design's own rules and the security design, and are in the lane's fix round,
not here: a state-triggered run takes the origin of the run that changed the state (never `host` for a link's change);
behaviors inside a `group` run only after it commits; only a person's changes are kept as preferences (a host's last
the run); the restore point has its own `safe` command; clearing a focus on gone atoms is the model's, the behavior
only re-resolves. **Answer with "as recommended, except B-n: …"**.

| # | Question | Recommended |
|---|---|---|
| B-1 | A session's `behaviors` level | Holds the engine's behaviors only; a v5 session's bindings are dropped with one issue (a session never switches the person's behaviors) |
| B-2 | Override keys | A closed set: built-in feature ids, `*.command.*`, the behavior ids; an unknown key fails creation |
| B-3 | Animation stopping on a commit | Stays a rule of the runner (it acts before the commit lands; a behavior runs only after an occurrence) |
| B-4 | The background following the UI theme | A `view` effect: no undo step for an OS theme flip (off by default) |
| B-5 | A host's gesture behavior beside the bindings | Both run, the conflict reported; a host that wants a click to do only its own thing replaces the bindings behavior. Keys: the first taker in the nearest scope wins, the shadowed one reported |
| B-6 | `models.settings.uiTheme` | Added; the viewer writes it, a host may |
| B-7 | Remapping clicks in Help | Not in v6: a person remaps keys; clicks are a host's (the bindings behavior's params) |
| B-8 | A scripted show that needs a behavior off | Through data on the load, snapshot or MVS file (as `LoadEvent.camera`), never by the session switching behaviors: a rejected alternative recorded |

**Where each answer goes**: composition.md's Tensions (the lane, in its fix round), then the code lane that turns the
built reactions into behaviors.
