# Arm 3 — Blockers, gaps and workarounds

Append-only. Newest at the bottom. Every entry says what was needed, what was
tried, and what was done instead.

---

## 2026-10-09T02:12:50Z  SETUP — headless CLI authentication expired

`claude -p` returned:

```
Failed to authenticate. API Error: 401 OAuth access token has expired.
```

Credentials live in the macOS keychain (`Claude Code-credentials`, account
`aaylab`), not in a file. Re-authentication needs an interactive browser flow,
so it cannot be automated.

**Required before the run starts:** a human runs `claude login` in a terminal.

Until then every scheduled wake-up would produce nothing. `network/wake.sh` now
detects this specific failure, appends an entry here, commits and exits non-zero,
so it can never fail silently again.

---

## 2026-10-09T02:12:50Z  SETUP — gfortran library path broken (RESOLVED)

`igraph`, `Hmisc` and therefore `WGCNA` all failed to link:

```
ld: warning: search path '/usr/local/gfortran/lib' not found
ld: library 'gfortran' not found
```

R 4.2's `Makeconf` hard-codes `FLIBS` to CRAN's gfortran 8.2.0 at
`/usr/local/gfortran`, which is not installed. This machine has Homebrew
GCC 14.2.0 instead.

**Fix:** `~/.R/Makevars` overrides `FLIBS` to
`-L/usr/local/opt/gcc/lib/gcc/current -lgfortran -lquadmath -lm`.
The `opt` path is Homebrew's version-stable symlink, so a gcc upgrade will not
re-break it. This is a user-level R config outside the repository; nothing in
`Implementation/` was modified.

---

## 2026-10-09T02:12:50Z  SCOPE — index rebuild restricted, not banned

`MASTER_PROMPT.md` Phase 4 step 4 says to run `python index/build_index.py`. A bare run
rewrites `INDEX.db` and `INDEX.csv` **at the repository root**, outside the `network/`
scope, so it is not permitted.

`build_index.py --query "..."` is read-only and IS permitted — `IMAC_README.md` §7 names
it as the first discovery step, so banning it outright (as an earlier draft of
`RESUME_PROMPT.md` did) would have broken the prescribed workflow. The distinction is now
explicit in the prompt. The index will go stale for files added under `network/`; a human
should rebuild it after the run.

---
## 2026-10-09T02:47:51Z  MALFORMED AUTH TOKEN
`/Users/Aaylab/.arm3_token` is 50 bytes; a real token is ~108 and starts sk-ant-.
Most likely a paste truncated at a line break. Re-store the FULL token.

## 2026-10-09T22:16:26Z  base-001  hit 10800s cap; partial results kept; +21 new checkpoints (attempt refunded)
```
     ..Working with set 1 as reference set
[2026-10-09T18:05:38] draw 16/20 done: Zsummary range [4.57, 20.3]
[2026-10-09T18:05:38] draw 17/20: subsampling bp_lith (n=74 from 152) ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-10-09T18:10:01] draw 17/20 done: Zsummary range [5.58, 24.37]
[2026-10-09T18:10:01] draw 18/20: subsampling bp_lith (n=74 from 152) ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-10-09T18:14:22] draw 18/20 done: Zsummary range [3.53, 21.6]
[2026-10-09T18:14:22] draw 19/20: subsampling bp_lith (n=74 from 152) ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
CAP EXCEEDED after 10800s
```

## 2026-10-10T01:36:01Z  PULL --REBASE FAILED (rc=1), ABORTED
Local commits are intact on main and unpushed. A human must reconcile.
```
fatal: unable to access 'https://github.com/AliAbdullah12347/Project-CompBio.git/': Could not resolve host: github.com
```

## 2026-10-14T22:14:58Z  base-001  hit 10800s cap; partial results kept; +5 new checkpoints (attempt refunded)
```
     ..Working with set 1 as reference set
[2026-10-14T17:38:20] draw 1/20 done: Zsummary range [5.43, 34.07]
[2026-10-14T17:38:20] draw 2/20: subsampling bp_lith (n=74 from 152) ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-10-14T17:50:31] draw 2/20 done: Zsummary range [5.48, 30.02]
[2026-10-14T17:50:31] draw 3/20: subsampling bp_lith (n=74 from 152) ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-10-14T18:02:43] draw 3/20 done: Zsummary range [4.76, 31.38]
[2026-10-14T18:02:44] draw 4/20: subsampling bp_lith (n=74 from 152) ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
CAP EXCEEDED after 10800s
```

## 2026-10-14T22:15:00Z  PULL --REBASE FAILED (rc=1), ABORTED
Local commits are intact on main and unpushed. A human must reconcile.
```
fatal: unable to access 'https://github.com/AliAbdullah12347/Project-CompBio.git/': Could not resolve host: github.com
```

## 2026-10-15T09:08:10Z  NO PROGRESS IN 3 CONSECUTIVE SESSIONS
DONE count has been stuck at 1 across 3 wake-ups (~15 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-10-15T14:08:03Z  NO PROGRESS IN 4 CONSECUTIVE SESSIONS
DONE count has been stuck at 1 across 4 wake-ups (~20 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-10-15T19:08:07Z  NO PROGRESS IN 5 CONSECUTIVE SESSIONS
DONE count has been stuck at 1 across 5 wake-ups (~25 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-10-15T20:40Z  ROOT CAUSE IDENTIFIED AND RESOLVED (session 6)

The "no progress" entries above were caused by two compounding failures:

1. **2026-10-14T22:15Z**: `git push` failed (`Could not resolve host: github.com`) after
   base-001 hit its cap and the driver tried to sync. The pull --rebase also failed.
   The queue was left with base-001=PARTIAL and 3 lith draws saved, but unpushed.

2. **2026-10-15T14:05Z and 19:05Z**: Daemon sessions started but the Claude CLI
   immediately exited with `API Error: Unable to connect to API (FailedToOpenSocket)`.
   Both sessions hit the same connectivity failure (~5-min window each time), so no
   work was done and no progress.jsonl entries were written.

3. **2026-10-15T09:08Z**: A session ran but hit the pull --rebase failure again
   (github.com still unreachable).

**Current status (20:40Z):** Network restored. Session 6 is running. base-001 is now
actively computing lith draws (draw 4 done at 20:37:56Z; draws 5–15 in progress).
Queue is RUNNING. The missing ~25 hours was a network outage, not a science or
infrastructure failure.

## 2026-10-15T20:57:34Z  NO PROGRESS IN 6 CONSECUTIVE SESSIONS
DONE count has been stuck at 1 across 6 wake-ups (~30 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-10-16T00:08:05Z  NO PROGRESS IN 7 CONSECUTIVE SESSIONS
DONE count has been stuck at 1 across 7 wake-ups (~35 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-10-16T04:08:03Z  NO PROGRESS IN 8 CONSECUTIVE SESSIONS
DONE count has been stuck at 1 across 8 wake-ups (~40 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-10-16T09:08:01Z  NO PROGRESS IN 9 CONSECUTIVE SESSIONS
DONE count has been stuck at 1 across 9 wake-ups (~45 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-10-16T14:08:00Z  NO PROGRESS IN 10 CONSECUTIVE SESSIONS
DONE count has been stuck at 1 across 10 wake-ups (~50 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-10-16T19:08:06Z  NO PROGRESS IN 11 CONSECUTIVE SESSIONS
DONE count has been stuck at 1 across 11 wake-ups (~55 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-10-17T00:08:11Z  NO PROGRESS IN 12 CONSECUTIVE SESSIONS
DONE count has been stuck at 1 across 12 wake-ups (~60 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-10-17T04:08:06Z  NO PROGRESS IN 13 CONSECUTIVE SESSIONS
DONE count has been stuck at 1 across 13 wake-ups (~65 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-10-17T09:08:08Z  NO PROGRESS IN 14 CONSECUTIVE SESSIONS
DONE count has been stuck at 1 across 14 wake-ups (~70 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-10-17T14:08:00Z  NO PROGRESS IN 15 CONSECUTIVE SESSIONS
DONE count has been stuck at 1 across 15 wake-ups (~75 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-10-17T19:08:04Z  NO PROGRESS IN 16 CONSECUTIVE SESSIONS
DONE count has been stuck at 1 across 16 wake-ups (~80 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-10-18T00:08:08Z  NO PROGRESS IN 17 CONSECUTIVE SESSIONS
DONE count has been stuck at 1 across 17 wake-ups (~85 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-10-18T04:08:04Z  NO PROGRESS IN 18 CONSECUTIVE SESSIONS
DONE count has been stuck at 1 across 18 wake-ups (~90 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-10-18T09:08:03Z  NO PROGRESS IN 19 CONSECUTIVE SESSIONS
DONE count has been stuck at 1 across 19 wake-ups (~95 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-10-18T14:08:01Z  NO PROGRESS IN 20 CONSECUTIVE SESSIONS
DONE count has been stuck at 1 across 20 wake-ups (~100 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-10-18T19:07:57Z  NO PROGRESS IN 21 CONSECUTIVE SESSIONS
DONE count has been stuck at 1 across 21 wake-ups (~105 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-10-18T21:38:32Z  base-001  exit 1 after 0s; see log.txt
```
[2026-10-18T17:38:31] === base-001 starting ===
Error in paste0(CACHE_KEY, EXPR_TAG) : object 'EXPR_TAG' not found
Execution halted
```

## 2026-10-19T00:16:58Z  NO PROGRESS IN 22 CONSECUTIVE SESSIONS
DONE count has been stuck at 1 across 22 wake-ups (~110 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-10-19T00:39:44Z  base-001  hit 10800s cap; partial results kept; +7 new checkpoints (attempt refunded)
```
     ..Working with set 1 as reference set
[2026-10-18T20:09:30] draw 2/20 done: Zsummary range [-0.69, 30.35]
[2026-10-18T20:09:30] draw 3/20: subsampling bp_lith (n=74 from 152) ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-10-18T20:21:55] draw 3/20 done: Zsummary range [-0.55, 30.24]
[2026-10-18T20:21:55] draw 4/20: subsampling bp_lith (n=74 from 152) ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-10-18T20:36:34] draw 4/20 done: Zsummary range [-1.14, 25.89]
[2026-10-18T20:36:34] draw 5/20: subsampling bp_lith (n=74 from 152) ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
CAP EXCEEDED after 10800s
```

## 2026-10-19T04:33:20Z  base-001  hit 10800s cap; partial results kept; +15 new checkpoints (attempt refunded)
```
     ..Working with set 1 as reference set
[2026-10-19T00:06:42] draw 17/20 done: Zsummary range [-1.2, 26.59]
[2026-10-19T00:06:43] draw 18/20: subsampling bp_lith (n=74 from 152) ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-10-19T00:18:27] draw 18/20 done: Zsummary range [-1.69, 27.1]
[2026-10-19T00:18:27] draw 19/20: subsampling bp_lith (n=74 from 152) ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-10-19T00:30:12] draw 19/20 done: Zsummary range [-1.91, 22.72]
[2026-10-19T00:30:12] draw 20/20: subsampling bp_lith (n=74 from 152) ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
CAP EXCEEDED after 10800s
```

## 2026-10-19T04:33:21Z  PULL --REBASE FAILED (rc=1), ABORTED
Local commits are intact on main and unpushed. A human must reconcile.
```
fatal: unable to access 'https://github.com/AliAbdullah12347/Project-CompBio.git/': Could not resolve host: github.com
```

## 2026-10-22T23:06:19Z  base-002-ceil  hit 10800s cap; partial results kept; +4 new checkpoints (attempt refunded)
```
       Calculating new MEs...
[2026-10-22T16:49:03] reference: 36 modules
           used  (Mb) gc trigger  (Mb) limit (Mb)  max used   (Mb)
Ncells  2431991 129.9    4380007 234.0         NA   4380007  234.0
Vcells 16068794 122.6   62814927 479.3      16384 480940418 3669.3
[2026-10-22T16:49:03] CEILING: 74 control preservation (500 perms) ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-10-22T18:21:19] ceiling done: Zsummary range [9.44, 35.46]
           used  (Mb) gc trigger  (Mb) limit (Mb)  max used   (Mb)
Ncells  2455443 131.2    4380007 234.0         NA   4380007  234.0
Vcells 18111401 138.2   62814927 479.3      16384 480940418 3669.3
[2026-10-22T18:21:19] bp_nolith preservation (500 perms) ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
CAP EXCEEDED after 10800s
```

## 2026-10-22T23:06:21Z  PULL --REBASE FAILED (rc=1), ABORTED
Local commits are intact on main and unpushed. A human must reconcile.
```
fatal: unable to access 'https://github.com/AliAbdullah12347/Project-CompBio.git/': Could not resolve host: github.com
```

## 2026-10-23T02:06:24Z  base-002-ceil  hit 10800s cap; partial results kept; +10 new checkpoints (attempt refunded)
```
     ..Working with set 1 as reference set
[2026-10-22T21:39:27] draw 7 done: Zsummary range [2.92, 32.02]
[2026-10-22T21:39:28] draw 8/20: subsampling bp_lith ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-10-22T21:48:32] draw 8 done: Zsummary range [5.05, 29.64]
[2026-10-22T21:48:32] draw 9/20: subsampling bp_lith ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-10-22T21:57:38] draw 9 done: Zsummary range [6.64, 34.22]
[2026-10-22T21:57:38] draw 10/20: subsampling bp_lith ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
CAP EXCEEDED after 10800s
```

## 2026-10-23T02:06:25Z  PULL --REBASE FAILED (rc=1), ABORTED
Local commits are intact on main and unpushed. A human must reconcile.
```
fatal: unable to access 'https://github.com/AliAbdullah12347/Project-CompBio.git/': Could not resolve host: github.com
```

## 2026-10-23T03:46:46Z  PULL --REBASE FAILED (rc=1), ABORTED
Local commits are intact on main and unpushed. A human must reconcile.
```
fatal: unable to access 'https://github.com/AliAbdullah12347/Project-CompBio.git/': Could not resolve host: github.com
```

## 2026-10-23T06:46:50Z  inp-022  hit 10800s cap; partial results kept; +7 new checkpoints (attempt refunded)
```
     ..Working with set 1 as reference set
[2026-10-23T02:13:49] draw 2 done: Zsummary [10, 75]
[2026-10-23T02:13:49] draw 3/20: subsampling residualised bp_lith ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-10-23T02:25:04] draw 3 done: Zsummary [10.86, 81.51]
[2026-10-23T02:25:04] draw 4/20: subsampling residualised bp_lith ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-10-23T02:36:19] draw 4 done: Zsummary [13.32, 85.58]
[2026-10-23T02:36:19] draw 5/20: subsampling residualised bp_lith ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
CAP EXCEEDED after 10800s
```

## 2026-10-23T06:46:51Z  PULL --REBASE FAILED (rc=1), ABORTED
Local commits are intact on main and unpushed. A human must reconcile.
```
fatal: unable to access 'https://github.com/AliAbdullah12347/Project-CompBio.git/': Could not resolve host: github.com
```

## 2026-10-23T09:46:54Z  inp-022  hit 10800s cap; partial results kept; +15 new checkpoints (attempt refunded)
```
     ..Working with set 1 as reference set
[2026-10-23T05:14:53] draw 17 done: Zsummary [12.91, 61.2]
[2026-10-23T05:14:53] draw 18/20: subsampling residualised bp_lith ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-10-23T05:26:07] draw 18 done: Zsummary [7.8, 73.02]
[2026-10-23T05:26:08] draw 19/20: subsampling residualised bp_lith ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-10-23T05:37:23] draw 19 done: Zsummary [10.4, 71.38]
[2026-10-23T05:37:23] draw 20/20: subsampling residualised bp_lith ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
CAP EXCEEDED after 10800s
```

## 2026-10-23T09:46:54Z  PULL --REBASE FAILED (rc=1), ABORTED
Local commits are intact on main and unpushed. A human must reconcile.
```
fatal: unable to access 'https://github.com/AliAbdullah12347/Project-CompBio.git/': Could not resolve host: github.com
```

## 2026-10-24T07:08:58Z  inp-023  hit 10800s cap; partial results kept; +5 new checkpoints (attempt refunded)
```
     ..Working with set 1 as reference set
[2026-10-24T02:41:18] draw 1 done: Zsummary [7.75, 82.51]
[2026-10-24T02:41:18] draw 2/20 ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-10-24T02:53:15] draw 2 done: Zsummary [7.67, 78.86]
[2026-10-24T02:53:15] draw 3/20 ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-10-24T03:05:13] draw 3 done: Zsummary [8.99, 82.61]
[2026-10-24T03:05:13] draw 4/20 ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
CAP EXCEEDED after 10800s
```

## 2026-10-24T07:09:00Z  PULL --REBASE FAILED (rc=1), ABORTED
Local commits are intact on main and unpushed. A human must reconcile.
```
fatal: unable to access 'https://github.com/AliAbdullah12347/Project-CompBio.git/': Could not resolve host: github.com
```

## 2026-10-24T21:35:05Z  SCHEDULER STALL DETECTED AND RECOVERED
No wake recorded for 17h (last: 2026-10-24T04:05:00Z) and no session, driver or experiment running.
The watchdog kickstarted `com.aaylab.networkarm`. If this entry repeats, the scheduler is not
firing on its own and the launchd configuration needs a human.

## 2026-10-24T22:35:00Z  SCHEDULER STALL DETECTED AND RECOVERED
No wake recorded for 18h (last: 2026-10-24T04:05:00Z) and no session, driver or experiment running.
The watchdog kickstarted `com.aaylab.networkarm`. If this entry repeats, the scheduler is not
firing on its own and the launchd configuration needs a human.

## 2026-10-24T23:35:00Z  SCHEDULER STALL DETECTED AND RECOVERED
No wake recorded for 19h (last: 2026-10-24T04:05:00Z) and no session, driver or experiment running.
The watchdog kickstarted `com.aaylab.networkarm`. If this entry repeats, the scheduler is not
firing on its own and the launchd configuration needs a human.

## 2026-10-25T00:35:00Z  SCHEDULER STALL DETECTED AND RECOVERED
No wake recorded for 20h (last: 2026-10-24T04:05:00Z) and no session, driver or experiment running.
The watchdog kickstarted `com.aaylab.networkarm`. If this entry repeats, the scheduler is not
firing on its own and the launchd configuration needs a human.

## 2026-10-25T23:17:03Z  base-001  hit 10800s cap; partial results kept; +16 new checkpoints (attempt refunded)
```
     ..Working with set 1 as reference set
[2026-10-25T18:52:44] draw 13/20 done: Zsummary range [8.72, 84.78]
[2026-10-25T18:52:44] draw 14/20: subsampling bp_lith (n=74 from 152) ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-10-25T19:04:41] draw 14/20 done: Zsummary range [7.78, 67.55]
[2026-10-25T19:04:41] draw 15/20: subsampling bp_lith (n=74 from 152) ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-10-25T19:16:36] draw 15/20 done: Zsummary range [10.31, 81.41]
[2026-10-25T19:16:36] draw 16/20: subsampling bp_lith (n=74 from 152) ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
CAP EXCEEDED after 10800s
```

## 2026-10-26T03:17:21Z  base-002-ceil  hit 10800s cap; partial results kept; +4 new checkpoints (attempt refunded)
```
       Calculating new MEs...
[2026-10-25T20:30:21] reference: 67 modules
           used  (Mb) gc trigger  (Mb) limit (Mb)  max used   (Mb)
Ncells  2432801 130.0    4385325 234.3         NA   4385325  234.3
Vcells 16070876 122.7   62815239 479.3      16384 480942441 3669.3
[2026-10-25T20:30:21] CEILING: 74 control preservation (500 perms) ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-10-25T21:57:51] ceiling done: Zsummary range [7.91, 65.08]
           used  (Mb) gc trigger  (Mb) limit (Mb)  max used   (Mb)
Ncells  2456176 131.2    4385325 234.3         NA   4385325  234.3
Vcells 18113526 138.2   65622723 500.7      16384 480942441 3669.3
[2026-10-25T21:57:51] bp_nolith preservation (500 perms) ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
CAP EXCEEDED after 10800s
```

## 2026-10-26T06:17:25Z  base-002-ceil  hit 10800s cap; partial results kept; +11 new checkpoints (attempt refunded)
```
     ..Working with set 1 as reference set
[2026-10-26T01:57:04] draw 8 done: Zsummary range [9.08, 77.33]
[2026-10-26T01:57:04] draw 9/20: subsampling bp_lith ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-10-26T02:05:56] draw 9 done: Zsummary range [11.04, 84.43]
[2026-10-26T02:05:56] draw 10/20: subsampling bp_lith ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-10-26T02:14:49] draw 10 done: Zsummary range [9.65, 65.8]
[2026-10-26T02:14:50] draw 11/20: subsampling bp_lith ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
CAP EXCEEDED after 10800s
```

## 2026-10-26T09:11:00Z  inp-023  exit 1 after 5s; see log.txt
```
[2026-10-26T05:10:55] === inp-023 starting ===
Allowing parallel execution with up to 3 working processes.
load_project: reusing cache /Users/Aaylab/Project-CompBio/network/cache/project.rds
ref_cache_ok: QUARANTINED ref_control_all_bicor_signed_p12_technical_ilr_age_sex_rin_b1b4_ds4_mch00_offsetrm.rds - no expr_mode stamp (pre-2026-10-25, unverifiable)
  moved to network/cache/quarantine/ref_control_all_bicor_signed_p12_technical_ilr_age_sex_rin_b1b4_ds4_mch00_offsetrm.rds.20261026T051100Z.rds; it will be rebuilt.
[2026-10-26T05:11:00] building reference network (doubly residualised, power 12) ...
Error in assert_expr_mode(tmp_ref, d, EXPR_MODE, "inp-023 reference") : 
  assert_expr_mode: inp-023 reference does NOT match mode 'offset_removed' (max abs deviation 15.2). It looks like: neither.
  This is the 2026-10-25 failure mode - see network/lint_expr.sh and
  findings/2026-10-25-raw-test-matrices-bypassed-normalisation.md
Execution halted
```

## 2026-10-26T16:15:23Z  gene-027  hit 7200s cap; partial results kept; +3 new checkpoints (attempt refunded)
```
  ..reassigning 1 genes from module 58 to modules with higher KME.
  ..reassigning 1 genes from module 59 to modules with higher KME.
  ..reassigning 5 genes from module 60 to modules with higher KME.
  ..reassigning 1 genes from module 61 to modules with higher KME.
 ..merging modules that are too close..
     mergeCloseModules: Merging modules whose distance is less than 0
       Calculating new MEs...
[2026-10-26T10:27:42] 65 modules detected
           used  (Mb) gc trigger  (Mb) limit (Mb)  max used   (Mb)
Ncells  2432572 130.0    4388124 234.4         NA   4388124  234.4
Vcells 16082236 122.7   74880000 571.3      16384 457846405 3493.1
           used  (Mb) gc trigger  (Mb) limit (Mb)  max used   (Mb)
Ncells  2432425 130.0    4388124 234.4         NA   4388124  234.4
Vcells 20745555 158.3   59904000 457.1      16384 457846405 3493.1
[2026-10-26T10:27:43] bp_nolith (non-LM22, 500 perms) ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
CAP EXCEEDED after 7200s
```

## 2026-10-26T19:19:14Z  gene-027  exit 143 after 516s; see log.txt
```
[2026-10-26T15:10:38] === gene-027 starting ===
Allowing parallel execution with up to 3 working processes.
load_project: reusing cache /Users/Aaylab/Project-CompBio/network/cache/project.rds
[2026-10-26T15:10:42] LM22 genes: 547 symbols | matched to 350 Ensembl IDs in our set | kept: 12018 genes
[2026-10-26T15:10:42] loading cached reference: network/cache/ref_control_noLM22_12018_bicor_signed_p12_ds4_mch00_offsetrm.rds
[2026-10-26T15:10:42] 65 modules (non-LM22 genes)
           used  (Mb) gc trigger  (Mb) limit (Mb) max used  (Mb)
Ncells  2373693 126.8    4446265 237.5         NA  3076347 164.3
Vcells 20610994 157.3   33910325 258.8      16384 28268592 215.7
[2026-10-26T15:10:43] bp_nolith (non-LM22, 500 perms) ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
```

## 2026-10-26T20:29:18Z  NO PROGRESS IN 3 CONSECUTIVE SESSIONS
DONE count has been stuck at 7 across 3 wake-ups (~15 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

**RESOLVED 2026-10-26T23:15Z:** gene-027 completed (14093s, 20/20 lith draws). Root cause
was cap too low for initial attempts (7200s → raised to 10800s → raised to 18000s for
nolith 50-perm + 20 lith draws). DONE count now 8. inp-021 started automatically at
2026-10-27T00:08Z.

## 2026-10-27T00:45Z  PUSH FAILED — no GitHub credentials in interactive session

git push failed: "could not read Username for 'https://github.com'" and SSH key
permission denied. The CLAUDE_CODE_OAUTH_TOKEN in ~/.arm3_token is for Claude, not GitHub.
osxkeychain shows no stored GitHub credentials in this session.

**Workaround:** Commits are local. The LaunchDaemon's sync_up() will push all queued
commits when it next wakes. Local commits: ec4c312, 30602f7 (gene-027 docs + inp-021 SFT
note). No work is lost — only unpushed.

**RESOLVED 2026-10-27T00:45Z:** LaunchDaemon sync_up() pushed all commits successfully.
`git log origin/main..HEAD` confirms HEAD==origin/main as of session 15 (2026-10-27T00:40Z).

## 2026-10-27T07:07:16Z  inp-021  hit 10800s cap; partial results kept; +15 new checkpoints (attempt refunded)
```
     ..Working with set 1 as reference set
[2026-10-27T02:38:31] draw 14 done: Zsummary [11.14, 78.92]
[2026-10-27T02:38:31] draw 15/20
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-10-27T02:50:04] draw 15 done: Zsummary [11.83, 80.08]
[2026-10-27T02:50:04] draw 16/20
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-10-27T03:01:38] draw 16 done: Zsummary [11.62, 97.7]
[2026-10-27T03:01:38] draw 17/20
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
CAP EXCEEDED after 10800s
```

## 2026-10-27T09:09:49Z  NO PROGRESS IN 3 CONSECUTIVE SESSIONS
DONE count has been stuck at 8 across 3 wake-ups (~15 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-10-27T09:17:37Z  NO PROGRESS IN 4 CONSECUTIVE SESSIONS
DONE count has been stuck at 8 across 4 wake-ups (~20 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-10-27T14:25:54Z  NO PROGRESS IN 5 CONSECUTIVE SESSIONS
DONE count has been stuck at 8 across 5 wake-ups (~25 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-10-27T14:39:21Z  NO PROGRESS IN 6 CONSECUTIVE SESSIONS
DONE count has been stuck at 8 across 6 wake-ups (~30 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-10-27T19:29:52Z  NO PROGRESS IN 7 CONSECUTIVE SESSIONS
DONE count has been stuck at 8 across 7 wake-ups (~35 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-10-27T19:39:31Z  NO PROGRESS IN 8 CONSECUTIVE SESSIONS
DONE count has been stuck at 8 across 8 wake-ups (~40 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-10-27T22:06:27Z  perm-031  hit 10800s cap; partial results kept; +14 new checkpoints (attempt refunded)
```
     ..Working with set 1 as reference set
[2026-10-27T17:31:40] draw 12 done: Z[8.61, 74.3]
[2026-10-27T17:31:40] permuted draw 13/20
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-10-27T17:43:37] draw 13 done: Z[9.51, 74.28]
[2026-10-27T17:43:37] permuted draw 14/20
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-10-27T17:55:32] draw 14 done: Z[10.67, 72.85]
[2026-10-27T17:55:33] permuted draw 15/20
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
CAP EXCEEDED after 10800s
```

## 2026-10-27T22:06:29Z  PULL --REBASE FAILED (rc=1), ABORTED
Local commits are intact on main and unpushed. A human must reconcile.
```
fatal: unable to access 'https://github.com/AliAbdullah12347/Project-CompBio.git/': Could not resolve host: github.com
```

## 2026-10-31T19:31:44Z  NO PROGRESS IN 9 CONSECUTIVE SESSIONS
DONE count has been stuck at 8 across 9 wake-ups (~45 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.


## 2026-10-31T19:44Z  inp-021 draw 20 OOM kill

R process (PID 89840) and driver (PID 89768) killed during inp-021 draw 20. 
System memory: 16 GB total, only ~37 MB free (Pages free: 9118 × 4096). 
Draw 19 completed in 992s (vs expected 697-720s — 40% slower, consistent with heavy swapping).
Draw 20 started at 19:22:51Z, R died at ~19:44:30Z (21 min, ~1260s) without writing checkpoint.

19/20 draws saved (lith_draw_001-019.rds all present).
Plan: requeue inp-021 and retry draw 20 with fresh R session (only 1 draw needed).
Note: JamfDaemon at 92.2% CPU contributing to memory/CPU pressure; beyond our control.

## 2026-10-31T23:05Z  GIT PUSH STILL FAILING (persistent)

Git push continues to fail due to no stored HTTPS credentials and no network access
from the automated session. As of session 23, the repository is 9 commits ahead of
origin/main (sessions 20-23 commits local only). A human must run:
  git push
from a terminal with GitHub credentials. No action needed from the automated session;
commits are safely local.
## 2026-11-01T03:05:20Z  pres-030  hit 10800s cap; partial results kept; +14 new checkpoints (attempt refunded)
```
     ..Working with set 1 as reference set
[2026-10-31T22:31:40] draw 14 done
[2026-10-31T22:31:40] draw 15/20
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-10-31T22:43:32] draw 15 done
[2026-10-31T22:43:32] draw 16/20
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-10-31T22:55:26] draw 16 done
[2026-10-31T22:55:26] draw 17/20
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
CAP EXCEEDED after 10800s
```

## 2026-11-01T03:05:21Z  PULL --REBASE FAILED (rc=1), ABORTED
Local commits are intact on main and unpushed. A human must reconcile.
```
fatal: unable to access 'https://github.com/AliAbdullah12347/Project-CompBio.git/': Could not resolve host: github.com
```

## 2026-11-01T21:35:00Z  SCHEDULER STALL DETECTED AND RECOVERED
No wake recorded for 21h (last: 2026-11-01T00:05:00Z) and no session, driver or experiment running.
The watchdog kickstarted `com.aaylab.networkarm`. If this entry repeats, the scheduler is not
firing on its own and the launchd configuration needs a human.


- 2026-11-02T03:05:18Z: git push fails (no credentials on this machine: "could not read Username for https://github.com"). Commits are local only until push auth is configured. Not worked around.

## 2026-11-02 session note
- ref-002 marked BLOCKED by the driver ("dead RUNNING after 3 attempts, no progress"), although 10 ctrl draws + nolith checkpoint exist in network/runs/ref-002. Two of the three attempts were cut short by tool/background limits (one by my own default 10-min timeout), not by script failure. Needs a requeue (PARTIAL/PENDING) to resume from checkpoints; not done by hand to avoid editing queue state.
- ref-003 started 05:31Z in the same driver call and was stopped at the 2h background limit; it is left RUNNING (stale) with checkpoints in network/runs/ref-003; the next run_next.sh requeues it.
## 2026-11-02T10:34:30Z  NO PROGRESS IN 3 CONSECUTIVE SESSIONS
DONE count has been stuck at 17 across 3 wake-ups (~15 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-11-03T08:26:16Z  ref-004  hit 10800s cap; partial results kept; +3 new checkpoints (attempt refunded)
```
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-11-03T03:04:04] bp_nolith done: Zsummary [10.5, 90.81]
           used  (Mb) gc trigger  (Mb) limit (Mb) max used  (Mb)
Ncells  2408071 128.7    4385348 234.3         NA  4041220 215.9
Vcells 18920659 144.4   56545818 431.5      16384 73544033 561.1
[2026-11-03T03:04:04] lith draw 1/20: subsampling bp_lith ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-11-03T03:16:09] lith draw 1 done: Zsummary [9.2, 83.06]
[2026-11-03T03:16:09] lith draw 2/20: subsampling bp_lith ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
CAP EXCEEDED after 10800s
```

## 2026-11-03T08:26:18Z  PULL --REBASE FAILED (rc=1), ABORTED
Local commits are intact on main and unpushed. A human must reconcile.
```
fatal: unable to access 'https://github.com/AliAbdullah12347/Project-CompBio.git/': Could not resolve host: github.com
```

## 2026-11-04T21:35:00Z  SCHEDULER STALL DETECTED AND RECOVERED
No wake recorded for 40h (last: 2026-11-03T05:26:04Z) and no session, driver or experiment running.
The watchdog kickstarted `com.aaylab.networkarm`. If this entry repeats, the scheduler is not
firing on its own and the launchd configuration needs a human.

## 2026-11-04T21:36:13Z  NO PROGRESS IN 3 CONSECUTIVE SESSIONS
DONE count has been stuck at 18 across 3 wake-ups (~15 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-11-05T00:35:13Z  ref-004  hit 10800s cap; partial results kept; +15 new checkpoints (attempt refunded)
```
[2026-11-04T16:35:10] === ref-004 starting ===
Allowing parallel execution with up to 3 working processes.
[2026-11-04T16:35:15] WGCNA 1.74 loaded; threads enabled
load_project: reusing cache /Users/Aaylab/Project-CompBio/network/cache/project.rds
[2026-11-04T16:35:16] loading cached consensus modules: network/cache/ref_consensus_all3_bicor_signed_p12_ds4_mch00_offsetrm.rds
[2026-11-04T16:35:16] 81 consensus modules loaded
[2026-11-04T16:35:16] control preservation checkpoint exists, skipping
[2026-11-04T16:35:16] bp_nolith checkpoint exists, skipping
[2026-11-04T16:35:16] lith draw 1 exists, skipping
[2026-11-04T16:35:16] lith draw 2/20: subsampling bp_lith ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
CAP EXCEEDED after 10800s
```

## 2026-11-05T00:35:15Z  PULL --REBASE FAILED (rc=1), ABORTED
Local commits are intact on main and unpushed. A human must reconcile.
```
fatal: unable to access 'https://github.com/AliAbdullah12347/Project-CompBio.git/': Could not resolve host: github.com
```

## 2026-11-05T03:35:00Z  SCHEDULER STALL DETECTED AND RECOVERED
No wake recorded for 6h (last: 2026-11-04T21:35:00Z) and no session, driver or experiment running.
The watchdog kickstarted `com.aaylab.networkarm`. If this entry repeats, the scheduler is not
firing on its own and the launchd configuration needs a human.

## 2026-11-05T03:55:40Z  corr-005  exit 1 after 3s; see log.txt
```
[2026-11-04T22:55:37] === corr-005 starting ===
[2026-11-04T22:55:37] config written: network/config/corr-005.json
Allowing parallel execution with up to 3 working processes.
[2026-11-04T22:55:39] WGCNA 1.74 loaded; threads enabled
load_project: reusing cache /Users/Aaylab/Project-CompBio/network/cache/project.rds
[2026-11-04T22:55:39] pickSoftThreshold scan (powers 1:20) ...
Error in get(as.character(FUN), mode = "function", envir = envir) : 
  object 'pearson' of mode 'function' was not found
Calls: pickSoftThreshold -> match.fun -> get
Execution halted
```


## 2026-11-05 — ref-004 marked BLOCKED by driver
Driver: "dead RUNNING after 3 attempts, no progress". Cause: a foreground tool timeout killed the run mid-attempt, which counted as a dead attempt; ref-004 had earlier hit the 10800 s cap twice (checkpoints kept in network/runs/ref-004). Not a scientific failure. Revisit by resetting the row if time allows.
## 2026-11-05T06:56:31Z  corr-005  hit 10800s cap; partial results kept; +14 new checkpoints (attempt refunded)
```
     ..Working with set 1 as reference set
[2026-11-05T01:29:32] draw 9/20 done: Zsummary range [12.77, 80.86]
[2026-11-05T01:29:32] draw 10/20: subsampling bp_lith (n=74 from 152) ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-11-05T01:40:29] draw 10/20 done: Zsummary range [10.02, 83.24]
[2026-11-05T01:40:29] draw 11/20: subsampling bp_lith (n=74 from 152) ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
[2026-11-05T01:51:27] draw 11/20 done: Zsummary range [11.36, 69.3]
[2026-11-05T01:51:27] draw 12/20: subsampling bp_lith (n=74 from 152) ...
      ..checking data for excessive amounts of missing data..
      ..calculating observed preservation values
      ..calculating permutation Z scores
     ..Working with set 1 as reference set
CAP EXCEEDED after 10800s
```

## 2026-11-05T07:35:01Z  NO PROGRESS IN 4 CONSECUTIVE SESSIONS
DONE count has been stuck at 18 across 4 wake-ups (~20 h).
The scheduler and sessions are running, but nothing is completing.
Check the newest entries above and `network/RUNLOG/progress.jsonl`.

## 2026-11-05T09:35:00Z  SCHEDULER STALL DETECTED AND RECOVERED
No wake recorded for 6h (last: 2026-11-05T03:35:00Z) and no session, driver or experiment running.
The watchdog kickstarted `com.aaylab.networkarm`. If this entry repeats, the scheduler is not
firing on its own and the launchd configuration needs a human.

## 2026-11-05T09:35:15Z  corr-006  exit 1 after 5s; see log.txt
```
[2026-11-05T04:35:10] === corr-006 starting ===
[2026-11-05T04:35:10] config written: network/config/corr-006.json
Allowing parallel execution with up to 3 working processes.
[2026-11-05T04:35:14] WGCNA 1.74 loaded; threads enabled
load_project: reusing cache /Users/Aaylab/Project-CompBio/network/cache/project.rds
[2026-11-05T04:35:14] pickSoftThreshold scan (powers 1:20) ...
Error in get(as.character(FUN), mode = "function", envir = envir) : 
  object 'spearman' of mode 'function' was not found
Calls: pickSoftThreshold -> match.fun -> get
Execution halted
```


## 2026-12-05  iMac checkout was stale; local driver duplicated cluster work (resolved)
After the 26-day network outage the iMac resumed ref-002 from Nov-5 checkpoints, while `origin/main`
already had all 67 rows DONE from the cluster. Stopped the run and reset to `origin/main`; nothing was
pushed. **Needs a human (optional):** add a `git fetch` + "behind origin?" guard to `run_next.sh`,
or disable the iMac LaunchDaemon now that compute lives on the cluster. Also, the cluster's ann-044
committed no `network/config/ann-044.json`.
