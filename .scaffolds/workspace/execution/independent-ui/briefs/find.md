# Lane FIND: one search box; status and log finished

**Size**: normal. **Base**: the head the orchestrator gives (ACTION, FLOAT merged), on `upstream/find`, in a worktree of its own.

**Goal**: a person finds things and commands in one box that says what it found, and can follow a run and read an error whole.

**Read first**: `reports/ui-b` needs 6 to 10, 17 and decisions 6 and 7; the design's menus and status; `findings.md`, faults named FIND.

**Items**, a commit each, red test first:

1. **One box** for list and find: field, arrows, highlight, spoken count. True counts, "nothing found" on screen, rows that come
   late, the mode a state an app sets, every word a label, a stand-in field while its code loads.
2. The menu's last row is whole.
3. **Status**: a waiting time before a task shows (Struct\*'s own goes), a pill that can be pressed (`onTask`), lines that wrap.
4. **The footer's second action** works while the first is busy, by its own reason.
5. **Log**: a row carries its entry's id; an entry is read whole by mouse, touch and keyboard; details clear of "Retry".

**Files**: `packages/ui/core/src/{commands,status,log}/`, `components/action-footer`; Struct\*'s menu view and status.
**Checks**: touched tests; `check edit` for ui and struct; by script: keyboard alone through find, a slow source, a source that
fails; pictures. **Rules**: the loop, Always.
**Report**, under 300 words: items with proof, what a user sees differently, what left Struct\*, the changelog text.
